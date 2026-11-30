#pragma once

#include "api.h"
#include "common_ops.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

inline constexpr uint32_t kExactNogoodMaxSize = 8;
inline constexpr std::size_t kForceReplaceAfterNoReplaceCount = 2;

inline bool GetMSB_Index(const Mask& mask, uint32_t& index) {
    return mask.msb_index(index);
}

class CandidatesBuffer {
public:
    uint32_t* pos{nullptr};
    uint32_t* tot{nullptr};
    VertexID* embedding{nullptr};
    uint32_t* idx_embedding{nullptr};
    uint32_t* temp_buffer{nullptr};
    uint32_t** valid_candidate_idx{nullptr};
    bool* vis{nullptr};
    uint32_t* qv_depth{nullptr};
    PreviousNeb* prevNeb{nullptr};
    uint32_t* reverse_embeddings_deps{nullptr};

    void allocate(const Graph& data, const Query& query, const Order& order, const Config& cfg) {
        const uint32_t qn = query.getVertexCnt();
        const uint32_t dn = data.getVertexCnt();
        uint32_t max_candidates = 0;
        for (VertexID u = 0; u < qn; ++u) {
            max_candidates = std::max(max_candidates, cfg.can->candidates_count[u]);
        }

        query_vertex_count_ = qn;
        qv_depth = new uint32_t[qn];
        for (uint32_t depth = 0; depth < qn; ++depth) qv_depth[order[depth]] = depth;

        prevNeb = new PreviousNeb[qn];
        GetPreviousNeb(query, order, prevNeb);
        reverse_embeddings_deps = new uint32_t[dn];
        std::fill(reverse_embeddings_deps, reverse_embeddings_deps + dn, INVALID);
        pos = new uint32_t[qn]{};
        tot = new uint32_t[qn]{};
        embedding = new VertexID[qn];
        idx_embedding = new uint32_t[qn];
        std::fill(embedding, embedding + qn, INVALID);
        std::fill(idx_embedding, idx_embedding + qn, INVALID);
        vis = new bool[dn]{};
        temp_buffer = new uint32_t[std::max<uint32_t>(1, data.getMaxDgree())];
        valid_candidate_idx = new uint32_t*[qn];
        for (uint32_t depth = 0; depth < qn; ++depth) {
            valid_candidate_idx[depth] = new uint32_t[std::max<uint32_t>(1, max_candidates)];
        }
    }

    void release() {
        delete[] pos;
        delete[] tot;
        delete[] embedding;
        delete[] idx_embedding;
        delete[] vis;
        delete[] prevNeb;
        delete[] temp_buffer;
        delete[] qv_depth;
        delete[] reverse_embeddings_deps;
        for (uint32_t depth = 0; depth < query_vertex_count_; ++depth) {
            delete[] valid_candidate_idx[depth];
        }
        delete[] valid_candidate_idx;
    }

    void getNextDataVertex(uint32_t depth, VertexID u, const Config& cfg,
                           VertexID& v, uint32_t& v_idx) const {
        v_idx = valid_candidate_idx[depth][pos[depth]];
        v = cfg.can->candidates[u][v_idx];
    }

private:
    uint32_t query_vertex_count_{0};
};

struct IntersectCachePlan {
    Order adjusted_order;
    std::vector<std::vector<uint32_t>> intersect_pos_by_depth;
    std::vector<std::vector<uint32_t>> invalidate_targets_by_depth;
    std::vector<int32_t> max_backward_depth;
    std::vector<Mask> backward_depth_mask;
};

struct IntersectCacheRuntime {
    std::vector<uint8_t> cache_valid;
    std::vector<std::vector<uint32_t>> invalidate_targets_by_depth;

    void Init(const IntersectCachePlan& plan) {
        cache_valid.assign(plan.adjusted_order.size(), 0);
        invalidate_targets_by_depth = plan.invalidate_targets_by_depth;
    }

    void InvalidateByDepth(uint32_t changed_depth) {
        for (uint32_t target_depth : invalidate_targets_by_depth[changed_depth]) {
            cache_valid[target_depth] = 0;
        }
    }
};

inline IntersectCachePlan BuildIntersectCachePlan(const Query& query, const Order& order) {
    IntersectCachePlan plan;
    const uint32_t qn = query.getVertexCnt();
    plan.adjusted_order = order;
    plan.intersect_pos_by_depth.assign(qn, {});
    plan.invalidate_targets_by_depth.assign(qn, {});
    plan.max_backward_depth.assign(qn, -1);
    plan.backward_depth_mask.assign(qn, Mask());
    if (qn <= 1) return plan;

    std::vector<uint32_t> depth_of(qn, 0);
    for (uint32_t depth = 0; depth < qn; ++depth) depth_of[order[depth]] = depth;
    std::vector<PreviousNeb> previous_neighbors(qn);
    GetPreviousNeb(query, order, previous_neighbors.data());

    for (uint32_t target_depth = 1; target_depth < qn; ++target_depth) {
        const VertexID u = order[target_depth];
        Mask backward_mask;
        backward_mask.reset();
        int32_t max_depth = -1;
        for (VertexID previous : previous_neighbors[u]) {
            const uint32_t previous_depth = depth_of[previous];
            backward_mask.set(previous_depth);
            plan.invalidate_targets_by_depth[previous_depth].push_back(target_depth);
            max_depth = std::max(max_depth, static_cast<int32_t>(previous_depth));
        }
        plan.backward_depth_mask[target_depth] = backward_mask;
        plan.max_backward_depth[target_depth] = max_depth;
        if (max_depth >= 0) {
            plan.intersect_pos_by_depth[static_cast<uint32_t>(max_depth)].push_back(target_depth);
        }
    }
    return plan;
}

struct ExactMaskState {
    bool use_mask{true};
    Mask mask;

    ExactMaskState() { mask.set(); }
    void setUse() { use_mask = true; mask.set(); }
    void setNoUse() { use_mask = false; mask.reset(); }
};

struct ExactInterResult {
    bool use_mask{false};
    Mask mask;
    bool allow_materialize_nogood{true};

    ExactInterResult() { mask.reset(); }
    void setNoUse() { use_mask = false; mask.reset(); allow_materialize_nogood = true; }
    void setMask(const Mask& new_mask, bool allow_materialize = true) {
        use_mask = true;
        mask = new_mask;
        allow_materialize_nogood = allow_materialize;
    }
};

struct ExactNogood {
    Mask fail_u_mask;
    std::pair<VertexID, VertexID>* assignments{nullptr};
    VertexID deepest_value{0};
    uint16_t prefix_size{0};
    uint32_t mask_size{0};
    int32_t support_depth{-1};
    std::size_t not_replace_count{0};
    bool has_value{false};
};

class ExactNogoodPruner {
public:
    ExactNogoodPruner() = default;
    ExactNogoodPruner(const ExactNogoodPruner&) = delete;
    ExactNogoodPruner& operator=(const ExactNogoodPruner&) = delete;

    std::vector<Mask> bounding;
    ExactInterResult inter_result;

    void Init(const Query& query, const Order& order, const Config& cfg) {
        query_vertex_count_ = query.getVertexCnt();
        exact_nogood_max_size_ = kExactNogoodMaxSize;
        depth_of_.assign(query_vertex_count_, 0);
        for (uint32_t depth = 0; depth < order.size(); ++depth) depth_of_[order[depth]] = depth;

        nogoods_.assign(query_vertex_count_, {});
        assignment_storage_.resize(query_vertex_count_);
        deadend_mask_.assign(query_vertex_count_, ExactMaskState());
        for (VertexID u = 0; u < query_vertex_count_; ++u) {
            const uint32_t depth = depth_of_[u];
            nogoods_[depth].resize(cfg.can->candidates_count[u]);
            const std::size_t capacity = std::min(query_vertex_count_, exact_nogood_max_size_);
            auto& storage = assignment_storage_[depth];
            storage.resize(nogoods_[depth].size() * capacity);
            for (std::size_t i = 0; capacity && i < nogoods_[depth].size(); ++i) {
                nogoods_[depth][i].assignments = storage.data() + i * capacity;
            }
            deadend_mask_[depth].setUse();
        }
        inter_result.setNoUse();

        bounding.assign(query_vertex_count_, Mask());
        for (auto& mask : bounding) mask.reset();
        bounding_backup_.assign(query_vertex_count_, std::vector<Mask>(query_vertex_count_));

        std::vector<FollowingNeb> following_neighbors(query_vertex_count_);
        GetFollowingNeb(query, order, following_neighbors.data());
        following_depths_.assign(query_vertex_count_, {});
        for (uint32_t depth = 0; depth < query_vertex_count_; ++depth) {
            for (VertexID next : following_neighbors[order[depth]]) {
                following_depths_[depth].push_back(depth_of_[next]);
            }
            std::sort(following_depths_[depth].begin(), following_depths_[depth].end());
        }
    }

    void UpdateBounding(uint32_t depth, uint32_t bound_depth) { bounding[depth].set(bound_depth); }
    void ExtendIndex(uint32_t depth) {
        inter_result.setNoUse();
        if (depth + 1 < query_vertex_count_) deadend_mask_[depth + 1].setUse();
    }
    void ReduceIndex(uint32_t, VertexID) const noexcept {}

    bool Check(uint32_t depth, uint32_t candidate_idx,
               const VertexID* embedding, const Order& order) {
        ExactNogood& nogood = nogoods_[depth][candidate_idx];
        if (!nogood.has_value) return false;
        if (nogood.mask_size && embedding[order[nogood.support_depth]] != nogood.deepest_value) return false;
        for (uint32_t i = nogood.mask_size; i > 1; --i) {
            const auto& [u, v] = nogood.assignments[i - 2];
            if (embedding[u] != v) return false;
        }
        inter_result.use_mask = true;
        inter_result.mask = nogood.fail_u_mask;
        inter_result.mask.set(depth);
        inter_result.allow_materialize_nogood = true;
        nogood.not_replace_count = 0;
        return true;
    }

    void SuccessMatch() { inter_result.use_mask = false; }
    bool NoCandidatesConflictCheck(uint32_t count, uint32_t depth) {
        if (count != 0) return false;
        inter_result.setMask(bounding[depth], true);
        return true;
    }
    void InjectiveConflict(uint32_t depth, uint32_t conflict_depth) {
        Mask mask;
        mask.reset();
        mask.set(depth);
        mask.set(conflict_depth);
        inter_result.setMask(mask, false);
    }

    bool Update(uint32_t depth, uint32_t candidate_idx,
                const VertexID* embedding, const Order& order) {
        if (!inter_result.use_mask) {
            deadend_mask_[depth].setNoUse();
            return false;
        }

        Mask support_mask = inter_result.mask;
        support_mask.reset(depth);
        if (inter_result.allow_materialize_nogood) {
            const auto size = static_cast<uint32_t>(support_mask.count());
            if (size <= exact_nogood_max_size_ && size != depth) {
                auto& nogood = nogoods_[depth][candidate_idx];
                const int32_t deepest = GetSupportDepth(support_mask);
                if (!nogood.has_value || ShouldReplace(nogood, deepest, size, embedding)) {
                    nogood.fail_u_mask = support_mask;
                    nogood.mask_size = size;
                    nogood.support_depth = deepest;
                    nogood.deepest_value = size ? embedding[order[deepest]] : 0;
                    nogood.prefix_size = 0;
                    nogood.not_replace_count = 0;
                    nogood.has_value = true;
                    while (nogood.prefix_size < size && support_mask.test(nogood.prefix_size)) {
                        ++nogood.prefix_size;
                    }
                    uint32_t pos = size, d = 0;
                    while (GetMSB_Index(support_mask, d)) {
                        support_mask.reset(d);
                        const VertexID u = order[d];
                        nogood.assignments[--pos] = {u, embedding[u]};
                    }
                } else {
                    ++nogood.not_replace_count;
                }
            }
        }

        UpdateMaskState(inter_result.mask, deadend_mask_[depth]);
        return !inter_result.mask.test(depth);
    }

    void FinalReturn(uint32_t depth) {
        if (!deadend_mask_[depth].use_mask) {
            inter_result.setNoUse();
            return;
        }
        if (deadend_mask_[depth].mask.test(depth)) {
            deadend_mask_[depth].mask.reset(depth);
            deadend_mask_[depth].mask |= bounding[depth];
        }
        inter_result.setMask(deadend_mask_[depth].mask, true);
    }

    void BackupBounding(uint32_t depth) {
        for (uint32_t next_depth : following_depths_[depth]) {
            bounding_backup_[depth][next_depth] = bounding[next_depth];
        }
    }
    void RestoreBounding(uint32_t depth) {
        for (uint32_t next_depth : following_depths_[depth]) {
            bounding[next_depth] = bounding_backup_[depth][next_depth];
        }
    }

private:
    int32_t GetSupportDepth(const Mask& mask) const {
        uint32_t depth = 0;
        return GetMSB_Index(mask, depth) ? static_cast<int32_t>(depth) : -1;
    }
    bool ShouldReplace(const ExactNogood& old_nogood, int32_t support_depth,
                       uint32_t mask_size, const VertexID* embedding) const {
        if (old_nogood.not_replace_count >= kForceReplaceAfterNoReplaceCount) return true;
        for (uint32_t i = 0; i < old_nogood.prefix_size; ++i) {
            const auto& [u, v] = old_nogood.assignments[i];
            if (embedding[u] != v) return true;
        }
        if (old_nogood.support_depth != support_depth) return support_depth < old_nogood.support_depth;
        if (old_nogood.mask_size != mask_size) return mask_size < old_nogood.mask_size;
        return true;
    }
    void UpdateMaskState(const Mask& mask, ExactMaskState& state) const {
        if (!state.use_mask) return;
        uint32_t state_top = 0;
        uint32_t mask_top = 0;
        if (!GetMSB_Index(mask, mask_top)) {
            state.setNoUse();
            return;
        }
        if (!GetMSB_Index(state.mask, state_top)) {
            throw std::logic_error("active exact-nogood mask is empty");
        }
        if (mask_top < state_top) state.mask = mask;
        else if (mask_top == state_top) state.mask |= mask;
    }

    uint32_t query_vertex_count_{0};
    uint32_t exact_nogood_max_size_{kExactNogoodMaxSize};
    std::vector<uint32_t> depth_of_;
    std::vector<std::vector<ExactNogood>> nogoods_;
    std::vector<std::vector<std::pair<VertexID, VertexID>>> assignment_storage_;
    std::vector<ExactMaskState> deadend_mask_;
    std::vector<std::vector<Mask>> bounding_backup_;
    std::vector<std::vector<uint32_t>> following_depths_;
};

class SearchPruner {
public:
    ExactNogoodPruner nogood;

    void Init(const Query& query, const Order& order, const Config& cfg) { nogood.Init(query, order, cfg); }
    void PruneStatusBackUp(uint32_t depth) { nogood.BackupBounding(depth); }
    void ExtendIndex(uint32_t depth) { nogood.ExtendIndex(depth); }
    void ReduceIndex(uint32_t depth, VertexID vertex) { nogood.ReduceIndex(depth, vertex); }
    void BacktrackCleanUp(uint32_t depth) { nogood.RestoreBounding(depth); }
    [[gnu::always_inline]] bool BacktrackingPrune(uint32_t depth, uint32_t candidate_idx,
                           const VertexID* embedding, const Order& order) {
        return nogood.Update(depth, candidate_idx, embedding, order);
    }
    void SuccessMatch() { nogood.SuccessMatch(); }
    void FinalReturn(uint32_t depth) { nogood.FinalReturn(depth); }
    bool NoCandidatesPruneCheck(uint32_t count, uint32_t depth) {
        return nogood.NoCandidatesConflictCheck(count, depth);
    }
    void InjectiveConflict(uint32_t depth, uint32_t conflict_depth) {
        nogood.InjectiveConflict(depth, conflict_depth);
    }
    bool ForwardPrune(uint32_t depth, uint32_t candidate_idx,
                      const CandidatesBuffer& buffer, const Order& order) {
        const bool hit = nogood.Check(depth, candidate_idx, buffer.embedding, order);
        if (!hit) nogood.inter_result.setNoUse();
        return hit;
    }
};

[[gnu::always_inline]] inline bool ComputeCandidates(uint32_t depth, const Order& order, const Config& cfg,
                              CandidatesBuffer& buffer, ExactNogoodPruner& pruner) {
    CandidateParam& candidates = *cfg.can;
    const VertexID u = order[depth];
    const VertexID first_previous = buffer.prevNeb[u][0];
    const uint32_t first_embedding_idx = buffer.idx_embedding[first_previous];
    uint32_t valid_count = 0;
    const Edges& first_edge = *candidates.edge_matrix[first_previous][u];
    const uint32_t* first_candidates = first_edge.getNeb(first_embedding_idx, valid_count);
    std::memcpy(buffer.valid_candidate_idx[depth], first_candidates,
                sizeof(uint32_t) * valid_count);
    pruner.UpdateBounding(depth, buffer.qv_depth[first_previous]);
    if (valid_count == 0) {
        buffer.tot[depth] = 0;
        return false;
    }

    for (std::size_t i = 1; i < buffer.prevNeb[u].size(); ++i) {
        const VertexID previous = buffer.prevNeb[u][i];
        const uint32_t previous_embedding_idx = buffer.idx_embedding[previous];
        const Edges& edge = *candidates.edge_matrix[previous][u];
        uint32_t current_count = 0;
        const uint32_t* current = edge.getNeb(previous_embedding_idx, current_count);
        uint32_t intersected_count = 0;
        Intersection(current, current_count, buffer.valid_candidate_idx[depth], valid_count,
                     buffer.temp_buffer, intersected_count);
        if (valid_count != intersected_count) {
            pruner.UpdateBounding(depth, buffer.qv_depth[previous]);
        }
        std::swap(buffer.temp_buffer, buffer.valid_candidate_idx[depth]);
        valid_count = intersected_count;
        if (valid_count == 0) break;
    }
    buffer.tot[depth] = valid_count;
    return valid_count != 0;
}

inline bool ComputeCandidatesCached(uint32_t depth, const Order& order, const Config& cfg,
                                    CandidatesBuffer& buffer, SearchPruner& pruner,
                                    IntersectCacheRuntime& cache) {
    if (cache.cache_valid[depth]) return buffer.tot[depth] != 0;
    const bool nonempty = ComputeCandidates(depth, order, cfg, buffer, pruner.nogood);
    cache.cache_valid[depth] = 1;
    return nonempty;
}

inline int32_t PopulateCandidateCache(uint32_t current_depth, const IntersectCachePlan& plan,
                                      const Order& order, const Config& cfg,
                                      CandidatesBuffer& buffer, SearchPruner& pruner,
                                      IntersectCacheRuntime& cache) {
    for (uint32_t target_depth : plan.intersect_pos_by_depth[current_depth]) {
        if (!ComputeCandidatesCached(target_depth, order, cfg, buffer, pruner, cache)) {
            return static_cast<int32_t>(target_depth);
        }
    }
    return -1;
}

inline void EnumerateRecursive(const Query& query, const Order& order, const Config& cfg,
                               const IntersectCachePlan& plan, CandidatesBuffer& buffer,
                               SearchPruner& pruner, IntersectCacheRuntime& cache,
                               uint32_t depth, std::size_t& match_count,
                               std::atomic<bool>& stop, uint64_t output_limit) {
    const VertexID u = order[depth];
    ComputeCandidatesCached(depth, order, cfg, buffer, pruner, cache);
    if (pruner.NoCandidatesPruneCheck(buffer.tot[depth], depth) || buffer.tot[depth] == 0) return;
    pruner.PruneStatusBackUp(depth);

    for (buffer.pos[depth] = 0; buffer.pos[depth] < buffer.tot[depth]; ++buffer.pos[depth]) {
        VertexID v = INVALID;
        uint32_t candidate_idx = INVALID;
        buffer.getNextDataVertex(depth, u, cfg, v, candidate_idx);

        if (buffer.vis[v]) {
            pruner.InjectiveConflict(depth, buffer.reverse_embeddings_deps[v]);
            goto pruning_update;
        }
        if (pruner.ForwardPrune(depth, candidate_idx, buffer, order)) goto pruning_update;

        buffer.embedding[u] = v;
        buffer.idx_embedding[u] = candidate_idx;
        buffer.reverse_embeddings_deps[v] = depth;
        buffer.vis[v] = true;
        pruner.ExtendIndex(depth);

        if (depth + 1 == query.getVertexCnt()) {
            ++match_count;
            pruner.SuccessMatch();
            if (match_count >= output_limit) {
                stop.store(true);
                return;
            }
        } else {
            const int32_t empty_depth = PopulateCandidateCache(depth, plan, order, cfg,
                                                               buffer, pruner, cache);
            if (empty_depth >= 0) {
                pruner.NoCandidatesPruneCheck(0, static_cast<uint32_t>(empty_depth));
            } else {
                EnumerateRecursive(query, order, cfg, plan, buffer, pruner, cache,
                                   depth + 1, match_count, stop, output_limit);
                if (stop.load()) return;
            }
            buffer.vis[v] = false;
            pruner.BacktrackCleanUp(depth);
            cache.InvalidateByDepth(depth);
            pruner.ReduceIndex(depth, v);
        }

        buffer.vis[v] = false;
pruning_update:
        if (pruner.BacktrackingPrune(depth, candidate_idx, buffer.embedding, order)) {
            buffer.pos[depth] = buffer.tot[depth];
        }
    }
    pruner.FinalReturn(depth);
}

inline double Enumerate(const Graph& data, const Query& query,
                        const IntersectCachePlan& plan, const Config& cfg,
                        std::size_t& match_count, std::atomic<bool>& stop,
                        uint64_t output_limit) {
    const Order& order = plan.adjusted_order;
    CandidatesBuffer buffer;
    buffer.allocate(data, query, order, cfg);
    const uint32_t root_depth = 0;
    const VertexID root = order[root_depth];
    buffer.tot[root_depth] = cfg.can->candidates_count[root];
    for (uint32_t i = 0; i < buffer.tot[root_depth]; ++i) buffer.valid_candidate_idx[root_depth][i] = i;

    IntersectCacheRuntime cache;
    cache.Init(plan);
    cache.cache_valid[root_depth] = 1;
    SearchPruner pruner;
    pruner.Init(query, order, cfg);
    pruner.PruneStatusBackUp(root_depth);

    const auto start = std::chrono::steady_clock::now();
    for (buffer.pos[root_depth] = 0;
         buffer.pos[root_depth] < buffer.tot[root_depth];
         ++buffer.pos[root_depth]) {
        VertexID v = INVALID;
        uint32_t candidate_idx = INVALID;
        buffer.getNextDataVertex(root_depth, root, cfg, v, candidate_idx);
        if (pruner.ForwardPrune(root_depth, candidate_idx, buffer, order)) goto root_pruning_update;

        buffer.embedding[root] = v;
        buffer.idx_embedding[root] = candidate_idx;
        buffer.vis[v] = true;
        buffer.reverse_embeddings_deps[v] = root_depth;
        pruner.ExtendIndex(root_depth);

        if (query.getVertexCnt() == 1) {
            ++match_count;
            pruner.SuccessMatch();
            if (match_count >= output_limit) {
                stop.store(true);
                break;
            }
        } else {
            const int32_t empty_depth = PopulateCandidateCache(root_depth, plan, order, cfg,
                                                               buffer, pruner, cache);
            if (empty_depth >= 0) {
                pruner.NoCandidatesPruneCheck(0, static_cast<uint32_t>(empty_depth));
            } else {
                EnumerateRecursive(query, order, cfg, plan, buffer, pruner, cache,
                                   root_depth + 1, match_count, stop, output_limit);
                if (stop.load()) break;
            }
            buffer.vis[v] = false;
            pruner.BacktrackCleanUp(root_depth);
            cache.InvalidateByDepth(root_depth);
            pruner.ReduceIndex(root_depth, v);
        }

        buffer.vis[v] = false;
root_pruning_update:
        if (pruner.BacktrackingPrune(root_depth, candidate_idx, buffer.embedding, order)) {
            buffer.pos[root_depth] = buffer.tot[root_depth];
        }
    }
    const auto end = std::chrono::steady_clock::now();
    buffer.release();
    return std::chrono::duration<double, std::milli>(end - start).count();
}
struct WhiteCountGroupPlan {
    LabelID label{0};
    std::vector<uint32_t> depths;
    bool label_only{false};
};

struct BlackWhitePlan {
    std::vector<uint8_t> is_white_depth;
    std::vector<uint32_t> white_depths;
    std::vector<WhiteCountGroupPlan> white_count_groups;
    std::vector<uint32_t> label_only_depths;
    std::vector<WhiteCountGroupPlan> conflict_white_groups;
    uint32_t last_black_depth{INVALID};
    uint32_t add_embedding_start_depth{0};
};

struct BlackWhiteRuntime {
    std::vector<uint8_t> white_fixed;
    std::vector<uint8_t> white_delayed;
    std::vector<VertexID> fixed_vertex;
    std::vector<uint32_t> fixed_v_idx;
    std::vector<std::vector<uint32_t>> delayed_candidate_idx;
    std::vector<std::vector<VertexID>> delayed_candidate_vertices;
    std::vector<uint32_t> delayed_candidate_count;
    std::vector<Mask> filtered_conflict_mask;
    std::vector<Mask> delayed_support_mask;
    std::vector<uint8_t> has_filtered_conflict;
    Mask valid_depth_mask;
    Mask active_delayed_white_mask;
    std::vector<uint32_t> active_count_depths;
    std::vector<uint32_t> count_begin;
    std::vector<uint32_t> count_end;
    std::vector<uint32_t> count_selected_pos;
    std::vector<uint8_t> count_choice_active;
    std::vector<const VertexID*> count_candidate_ptr;

    void Init(uint32_t qvcnt) {
        white_fixed.assign(qvcnt, 0);
        white_delayed.assign(qvcnt, 0);
        fixed_vertex.assign(qvcnt, INVALID);
        fixed_v_idx.assign(qvcnt, INVALID);
        delayed_candidate_idx.assign(qvcnt, {});
        delayed_candidate_vertices.assign(qvcnt, {});
        delayed_candidate_count.assign(qvcnt, 0);
        filtered_conflict_mask.assign(qvcnt, Mask());
        delayed_support_mask.assign(qvcnt, Mask());
        has_filtered_conflict.assign(qvcnt, 0);
        valid_depth_mask.reset();
        active_delayed_white_mask.reset();
        for (uint32_t depth = 0; depth < qvcnt; ++depth) {
            valid_depth_mask.set(depth);
        }
        for (auto& mask : filtered_conflict_mask) {
            mask.reset();
        }
        for (auto& mask : delayed_support_mask) {
            mask.reset();
        }
        active_count_depths.assign(qvcnt, 0);
        count_begin.assign(qvcnt, 0);
        count_end.assign(qvcnt, 0);
        count_selected_pos.assign(qvcnt, 0);
        count_choice_active.assign(qvcnt, 0);
        count_candidate_ptr.assign(qvcnt, nullptr);
    }

    void MarkWhiteDelayed(uint32_t depth) {
        white_delayed[depth] = 1;
        if (!white_fixed[depth]) {
            active_delayed_white_mask.set(depth);
        }
    }

    void ClearWhiteDelayed(uint32_t depth) {
        white_delayed[depth] = 0;
        active_delayed_white_mask.reset(depth);
        delayed_candidate_count[depth] = 0;
    }

    void MarkWhiteFixed(uint32_t depth) {
        white_fixed[depth] = 1;
        active_delayed_white_mask.reset(depth);
    }

    void ClearWhiteFixed(uint32_t depth) {
        white_fixed[depth] = 0;
        if (white_delayed[depth]) {
            active_delayed_white_mask.set(depth);
        }
    }

    void ReserveDelayedCandidates(const BlackWhitePlan& plan,
                                  const Order& order,
                                  const Config& cfg) {
        for (uint32_t depth : plan.white_depths) {
            VertexID u = order[depth];
            delayed_candidate_idx[depth].reserve(cfg.can->candidates_count[u]);
            delayed_candidate_vertices[depth].reserve(cfg.can->candidates_count[u]);
        }
    }
};

BlackWhitePlan build_black_white_plan(const Query& query,
                                      const Order& order,
                                      const std::vector<uint8_t>* allowed_white_vertices) {
    const uint32_t qvcnt = query.getVertexCnt();
    BlackWhitePlan plan;
    plan.is_white_depth.assign(qvcnt, 0);
    if (allowed_white_vertices != nullptr && allowed_white_vertices->size() != qvcnt) {
        throw std::runtime_error("build_black_white_plan received a mismatched allowed-white mask");
    }
    if (qvcnt == 0) {
        return plan;
    }

    std::vector<uint32_t> depth_of(qvcnt, 0);
    for (uint32_t depth = 0; depth < qvcnt; ++depth) {
        depth_of[order[depth]] = depth;
    }
    for (uint32_t depth = 0; depth < qvcnt; ++depth) {
        VertexID u = order[depth];
        uint32_t neighbor_count = 0;
        const VertexID* neighbors = query.getNeb(u, neighbor_count);
        uint32_t forward_count = 0;
        for (uint32_t idx = 0; idx < neighbor_count; ++idx) {
            VertexID nbr = neighbors[idx];
            if (depth_of[nbr] > depth) {
                ++forward_count;
            }
        }
        const bool allowed_white =
            allowed_white_vertices == nullptr || (*allowed_white_vertices)[u] != 0;
        if (forward_count == 0 && allowed_white) {
            plan.is_white_depth[depth] = 1;
            plan.white_depths.push_back(depth);
        } else {
            plan.last_black_depth = depth;
        }
    }

    plan.white_count_groups.reserve(plan.white_depths.size());
    for (uint32_t depth : plan.white_depths) {
        const LabelID label = query.getVertexLabel(order[depth]);
        auto it = std::find_if(plan.white_count_groups.begin(),
                               plan.white_count_groups.end(),
                               [label](const WhiteCountGroupPlan& group) {
                                   return group.label == label;
                               });
        if (it == plan.white_count_groups.end()) {
            plan.white_count_groups.push_back({label, {depth}, false});
        } else {
            it->depths.push_back(depth);
        }
    }
    for (WhiteCountGroupPlan& group : plan.white_count_groups) {
        if (group.depths.size() == 1) {
            const uint32_t white_depth = group.depths[0];
            bool has_later_black_same_label = false;
            for (uint32_t depth = white_depth + 1; depth < qvcnt; ++depth) {
                if (!plan.is_white_depth[depth] &&
                    query.getVertexLabel(order[depth]) == group.label) {
                    has_later_black_same_label = true;
                    break;
                }
            }
            group.label_only = !has_later_black_same_label;
        }
    }

    plan.label_only_depths.reserve(plan.white_depths.size());
    plan.conflict_white_groups.reserve(plan.white_count_groups.size());
    for (const WhiteCountGroupPlan& group : plan.white_count_groups) {
        if (group.label_only) {
            plan.label_only_depths.push_back(group.depths[0]);
        } else {
            plan.conflict_white_groups.push_back(group);
        }
    }

    plan.add_embedding_start_depth =
        (plan.last_black_depth == INVALID) ? 0 : plan.last_black_depth + 1;

    return plan;
}

BlackWhitePlan build_black_white_plan(const Query& query, const Order& order) {
    return build_black_white_plan(query, order, nullptr);
}

bool compute_current_candidates_black_white(
    uint32_t depth,
    const Order& order,
    const Config& cfg,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    IntersectCacheRuntime* cache_runtime
) {
    if (depth == 0) {
        return buffer->tot[0] != 0;
    }
    return ComputeCandidatesCached(depth, order, cfg, *buffer, *prune, *cache_runtime);
}

int32_t populate_intersect_cache_after_extend_black_white(
    uint32_t cur_depth,
    const IntersectCachePlan& plan,
    const Order& order,
    const Config& cfg,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    IntersectCacheRuntime* cache_runtime
) {
    for (uint32_t target_depth : plan.intersect_pos_by_depth[cur_depth]) {
        if (!ComputeCandidatesCached(target_depth, order, cfg, *buffer, *prune, *cache_runtime)) {
            return static_cast<int32_t>(target_depth);
        }
    }
    return -1;
}

bool collect_white_candidates_without_conflict(
    uint32_t depth,
    VertexID u,
    const Config& cfg,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    BlackWhiteRuntime* runtime,
    std::vector<uint32_t>& out_candidates,
    std::vector<VertexID>& out_vertices
) {
    runtime->delayed_candidate_count[depth] = 0;
    uint32_t write_count = 0;
    if (runtime->has_filtered_conflict[depth]) {
        runtime->filtered_conflict_mask[depth].reset();
    }
    runtime->has_filtered_conflict[depth] = 0;

    const VertexID* candidates_u = cfg.can->candidates[u];
    bool saw_conflict = false;
    Mask& support_mask = runtime->delayed_support_mask[depth];
    support_mask = prune->nogood.bounding[depth];

    if (buffer->tot[depth] != 0) {
        for (uint32_t pos = 0; pos < buffer->tot[depth]; ++pos) {
            uint32_t v_idx = buffer->valid_candidate_idx[depth][pos];
            VertexID v = candidates_u[v_idx];
            if (buffer->vis[v]) {
                saw_conflict = true;
                uint32_t conf_depth = buffer->reverse_embeddings_deps[v];
                if (conf_depth != INVALID) {
                    support_mask.set(conf_depth);
                    runtime->filtered_conflict_mask[depth].set(conf_depth);
                    runtime->has_filtered_conflict[depth] = 1;
                }
                continue;
            }
            if (write_count < out_candidates.size()) {
                out_candidates[write_count] = v_idx;
                out_vertices[write_count] = v;
            } else {
                out_candidates.push_back(v_idx);
                out_vertices.push_back(v);
            }
            ++write_count;
        }
    }

    if (write_count != 0) {
        out_candidates.resize(write_count);
        out_vertices.resize(write_count);
        runtime->delayed_candidate_count[depth] = write_count;
        return true;
    }

    out_candidates.resize(0);
    out_vertices.resize(0);

    if (saw_conflict) {
        prune->nogood.inter_result.setMask(support_mask, false);
    } else {
        prune->NoCandidatesPruneCheck(0, depth);
    }
    return false;
}

void merge_singleton_white_filtered_conflicts(
    uint32_t depth,
    SearchPruner* prune,
    BlackWhiteRuntime* runtime
) {
    if (!runtime->has_filtered_conflict[depth] || !prune->nogood.inter_result.use_mask) {
        return;
    }

    prune->nogood.inter_result.mask |= runtime->filtered_conflict_mask[depth];
}

void propagate_singleton_white_result(
    uint32_t depth,
    SearchPruner* prune
) {
    if (!prune->nogood.inter_result.use_mask) {
        prune->nogood.inter_result.use_mask = false;
        return;
    }

    Mask& mask = prune->nogood.inter_result.mask;
    if (mask.test(depth)) {
        mask.reset(depth);
        mask |= prune->nogood.bounding[depth];
    }
}

void set_fixed_white(uint32_t depth,
                     VertexID u,
                     VertexID v,
                     uint32_t v_idx,
                     CandidatesBuffer* buffer,
                     BlackWhiteRuntime* runtime) {
    runtime->MarkWhiteFixed(depth);
    runtime->fixed_vertex[depth] = v;
    runtime->fixed_v_idx[depth] = v_idx;
    buffer->embedding[u] = v;
    buffer->idx_embedding[u] = v_idx;
    buffer->reverse_embeddings_deps[v] = depth;
    buffer->vis[v] = true;
}

void clear_fixed_white(uint32_t depth,
                       VertexID u,
                       CandidatesBuffer* buffer,
                       BlackWhiteRuntime* runtime) {
    VertexID v = runtime->fixed_vertex[depth];
    if (v != INVALID) {
        buffer->vis[v] = false;
        buffer->reverse_embeddings_deps[v] = INVALID;
    }
    buffer->embedding[u] = INVALID;
    buffer->idx_embedding[u] = INVALID;
    runtime->ClearWhiteFixed(depth);
    runtime->fixed_vertex[depth] = INVALID;
    runtime->fixed_v_idx[depth] = INVALID;
}

uint64_t count_single_white_depth(uint32_t depth,
                                  CandidatesBuffer* buffer,
                                  BlackWhiteRuntime* runtime,
                                  uint64_t needed) {
    const uint32_t candidate_count = runtime->delayed_candidate_count[depth];
    const VertexID* delayed_vertices = runtime->delayed_candidate_vertices[depth].data();
    const bool* vis = buffer->vis;
    uint64_t count = 0;

    for (uint32_t pos = 0; pos < candidate_count; ++pos) {
        VertexID v = delayed_vertices[pos];
        if (vis[v]) {
            continue;
        }
        ++count;
        if (count >= needed) {
            return count;
        }
    }
    return count;
}

uint64_t count_label_only_white_depth(uint32_t depth,
                                      const BlackWhiteRuntime* runtime,
                                      uint64_t needed) {
    const uint64_t candidate_count = runtime->delayed_candidate_count[depth];
    const uint64_t count = std::min(candidate_count, needed);
    return count;
}

void build_conservative_delayed_failure_mask(
    const Query& query,
    const Order& order,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    BlackWhiteRuntime* runtime,
    Mask& failure_mask
) {
    // A delayed-white deadend at addEmbeddingNum drives exact-nogood
    // backtracking conservatively.  At this terminal point every
    // non-delayed depth is already assigned; delayed white candidate blocks are
    // functions of earlier assigned backward-neighbor depths, and any data
    // vertex conflict is likewise with an already assigned depth.  Therefore
    // the full assigned-depth set is a safe (possibly larger) support mask and
    // avoids rescanning all delayed candidate blocks on the failure path.
    (void)prune;
    (void)runtime;
    for (uint32_t depth = 0; depth < query.getVertexCnt(); ++depth) {
        if (buffer->embedding[order[depth]] != INVALID) {
            failure_mask.set(depth);
        }
    }
}

uint64_t count_white_label_group_assignments(const uint32_t* group_depths,
                                             uint32_t group_size,
                                             CandidatesBuffer* buffer,
                                             BlackWhiteRuntime* runtime,
                                             uint64_t needed) {
    if (group_size == 0) {
        return 1;
    }
    if (needed == 0) {
        return 0;
    }
    if (group_size == 1) {
        return count_single_white_depth(group_depths[0], buffer, runtime, needed);
    }

    uint32_t* begin = runtime->count_begin.data();
    uint32_t* end = runtime->count_end.data();
    uint32_t* selected_pos = runtime->count_selected_pos.data();
    uint8_t* choice_active = runtime->count_choice_active.data();
    const VertexID** candidate_ptr = runtime->count_candidate_ptr.data();
    for (uint32_t idx = 0; idx < group_size; ++idx) {
        const uint32_t depth = group_depths[idx];
        begin[idx] = 0;
        end[idx] = runtime->delayed_candidate_count[depth];
        selected_pos[idx] = 0;
        choice_active[idx] = 0;
        candidate_ptr[idx] = runtime->delayed_candidate_vertices[depth].data();
    }

    uint64_t count = 0;
    int level = 0;
    bool* vis = buffer->vis;

    while (level >= 0) {
        if (begin[level] < end[level]) {
            const uint32_t cur_pos = begin[level];
            VertexID v = candidate_ptr[level][cur_pos];

            if (vis[v]) {
                ++begin[level];
                continue;
            }

            vis[v] = true;
            selected_pos[level] = cur_pos;
            choice_active[level] = 1;

            ++level;
            if (level == static_cast<int>(group_size)) {
                ++count;
                --level;
                vis[v] = false;
                choice_active[level] = 0;
                ++begin[level];
                if (count >= needed) {
                    break;
                }
            } else {
                begin[level] = 0;
            }
        } else {
            begin[level] = 0;
            --level;
            if (level >= 0 && choice_active[level]) {
                VertexID v = candidate_ptr[level][selected_pos[level]];
                vis[v] = false;
                choice_active[level] = 0;
                ++begin[level];
            }
        }
    }

    for (int idx = static_cast<int>(group_size) - 1; idx >= 0; --idx) {
        if (choice_active[idx]) {
            VertexID v = candidate_ptr[idx][selected_pos[idx]];
            vis[v] = false;
            choice_active[idx] = 0;
        }
    }
    return count;
}

uint64_t needed_group_count(uint64_t remaining, uint64_t current_num) {
    if (current_num == 0 || current_num >= remaining) {
        return 1;
    }
    if (current_num == 1) {
        return remaining;
    }
    uint64_t needed = remaining / current_num;
    if ((remaining % current_num) != 0) {
        ++needed;
    }
    return std::max<uint64_t>(needed, 1);
}

void multiply_count_with_cap(uint64_t& num,
                             uint64_t group_count,
                             uint64_t remaining) {
    if (group_count == 0) {
        num = 0;
        return;
    }
    if (num >= remaining) {
        num = remaining;
        return;
    }
    uint64_t product = 0;
#if defined(__GNUC__) || defined(__clang__)
    if (__builtin_mul_overflow(num, group_count, &product) || product >= remaining) {
        num = remaining;
    } else {
        num = product;
    }
#else
    if (num > remaining / group_count) {
        num = remaining;
    } else {
        product = num * group_count;
        num = (product >= remaining) ? remaining : product;
    }
#endif
}

uint32_t build_active_conflict_depths_sorted(const WhiteCountGroupPlan& group,
                                             BlackWhiteRuntime* runtime) {
    if (runtime->active_count_depths.size() < group.depths.size()) {
        runtime->active_count_depths.resize(group.depths.size());
    }

    uint32_t* active_depths = runtime->active_count_depths.data();
    uint32_t active_count = 0;
    for (uint32_t depth : group.depths) {
        if (!runtime->white_delayed[depth] || runtime->white_fixed[depth]) {
            continue;
        }

        const uint32_t candidate_count = runtime->delayed_candidate_count[depth];
        uint32_t insert_pos = active_count++;
        while (insert_pos > 0) {
            const uint32_t prev_depth = active_depths[insert_pos - 1];
            const uint32_t prev_count = runtime->delayed_candidate_count[prev_depth];
            if (prev_count < candidate_count ||
                (prev_count == candidate_count && prev_depth <= depth)) {
                break;
            }
            active_depths[insert_pos] = prev_depth;
            --insert_pos;
        }
        active_depths[insert_pos] = depth;
    }
    return active_count;
}

bool add_embedding_num_black_white_bulk(
    const Query& query,
    const Order& order,
    const Config& cfg,
    const BlackWhitePlan& white_plan,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    BlackWhiteRuntime* runtime,
    std::size_t& ans,
    std::atomic<bool>& stop_flag,
    uint64_t output_limit
) {
    (void)cfg;
    if (ans >= output_limit) {
        stop_flag.store(true);
        prune->nogood.inter_result.use_mask = false;
        return true;
    }

    uint64_t remaining = output_limit - static_cast<uint64_t>(ans);
    uint64_t num = 1;

    for (uint32_t depth : white_plan.label_only_depths) {
        if (!runtime->white_delayed[depth] || runtime->white_fixed[depth]) {
            continue;
        }

        const uint64_t needed = needed_group_count(remaining, num);
        const uint64_t group_count = count_label_only_white_depth(depth, runtime, needed);

        if (group_count == 0) {
            Mask failure_mask;
            failure_mask.reset();
            build_conservative_delayed_failure_mask(query, order, buffer, prune, runtime, failure_mask);
            prune->nogood.inter_result.setMask(failure_mask, true);
            return false;
        }

        multiply_count_with_cap(num, group_count, remaining);
    }

    for (const WhiteCountGroupPlan& group : white_plan.conflict_white_groups) {
        const uint32_t active_count = build_active_conflict_depths_sorted(group, runtime);
        if (active_count == 0) {
            continue;
        }

        const uint64_t needed = needed_group_count(remaining, num);
        const uint64_t group_count = count_white_label_group_assignments(
            runtime->active_count_depths.data(), active_count, buffer, runtime, needed);

        if (group_count == 0) {
            Mask failure_mask;
            failure_mask.reset();
            build_conservative_delayed_failure_mask(query, order, buffer, prune, runtime, failure_mask);
            prune->nogood.inter_result.setMask(failure_mask, true);
            return false;
        }

        multiply_count_with_cap(num, group_count, remaining);
    }

    ans += static_cast<std::size_t>(num);
    prune->nogood.inter_result.use_mask = false;
    if (ans >= output_limit) {
        stop_flag.store(true);
    }
    return num > 0;
}

void explore_recur_no_encoding_intersect_cache_black_white(
    const Graph& data,
    const Query& query,
    const Order& order,
    const Config& cfg,
    const IntersectCachePlan& plan,
    const BlackWhitePlan& white_plan,
    CandidatesBuffer* buffer,
    SearchPruner* prune,
    IntersectCacheRuntime* cache_runtime,
    BlackWhiteRuntime* bw_runtime,
    uint32_t cur_dep,
    std::size_t& ans,
    std::atomic<bool>& stop_flag,
    uint64_t output_limit
) {
    const uint32_t qvcnt = query.getVertexCnt();
    if (cur_dep >= qvcnt) {
        add_embedding_num_black_white_bulk(
            query, order, cfg, white_plan, buffer, prune, bw_runtime,
            ans, stop_flag, output_limit);
        return;
    }

    VertexID u = order[cur_dep];
    compute_current_candidates_black_white(
        cur_dep, order, cfg, buffer, prune, cache_runtime);


    if (white_plan.is_white_depth[cur_dep]) {
        auto& white_candidates = bw_runtime->delayed_candidate_idx[cur_dep];
        auto& white_candidate_vertices = bw_runtime->delayed_candidate_vertices[cur_dep];
        if (!collect_white_candidates_without_conflict(
                cur_dep, u, cfg, buffer, prune, bw_runtime, white_candidates, white_candidate_vertices)) {
            return;
        }


        if (white_candidates.size() != 1) {
            bw_runtime->MarkWhiteDelayed(cur_dep);
            // Delayed white does not bind a data vertex, but it still enters a
            // fresh child search node.  Keep the exact-nogood node
            // lifecycle consistent with ordinary extensions: clear stale
            // inter_result and reset the child's deadend_mask before the next
            // depth starts accumulating failures.
            prune->ExtendIndex(cur_dep);
            explore_recur_no_encoding_intersect_cache_black_white(
                data, query, order, cfg, plan, white_plan, buffer, prune, cache_runtime,
                bw_runtime,
                cur_dep + 1, ans, stop_flag, output_limit);
            bw_runtime->ClearWhiteDelayed(cur_dep);
            bw_runtime->delayed_candidate_idx[cur_dep].clear();
            bw_runtime->delayed_candidate_vertices[cur_dep].clear();
            bw_runtime->filtered_conflict_mask[cur_dep].reset();
            bw_runtime->delayed_support_mask[cur_dep].reset();
            bw_runtime->has_filtered_conflict[cur_dep] = 0;
            return;
        }

        uint32_t v_idx = white_candidates[0];
        VertexID v = cfg.can->candidates[u][v_idx];
        std::size_t ans_before = ans;


        prune->PruneStatusBackUp(cur_dep);
        bool singleton_extended = false;

        bool singleton_forward_pruned = prune->ForwardPrune(cur_dep, v_idx, *buffer, order);
        if (singleton_forward_pruned) {
            goto singleton_pruning_update;
        }

        set_fixed_white(cur_dep, u, v, v_idx, buffer, bw_runtime);
        singleton_extended = true;
        prune->ExtendIndex(cur_dep);

        {
            int32_t empty_depth = populate_intersect_cache_after_extend_black_white(
                cur_dep, plan, order, cfg, buffer, prune, cache_runtime);
            if (empty_depth >= 0) {
                prune->NoCandidatesPruneCheck(0, static_cast<uint32_t>(empty_depth));
            } else {
                explore_recur_no_encoding_intersect_cache_black_white(
                    data, query, order, cfg, plan, white_plan, buffer, prune, cache_runtime,
                    bw_runtime,
                    cur_dep + 1, ans, stop_flag, output_limit);
            }
        }

        if (ans > ans_before) {
            prune->nogood.inter_result.use_mask = false;
        }
        if (stop_flag.load()) {
            return;
        }

        buffer->vis[v] = false;
        buffer->reverse_embeddings_deps[v] = INVALID;
        prune->BacktrackCleanUp(cur_dep);
        cache_runtime->InvalidateByDepth(cur_dep);
        prune->ReduceIndex(cur_dep, v);

singleton_pruning_update:
        merge_singleton_white_filtered_conflicts(
            cur_dep, prune, bw_runtime);
        propagate_singleton_white_result(
            cur_dep, prune);
        if (singleton_extended) {
            clear_fixed_white(cur_dep, u, buffer, bw_runtime);
        }
        white_candidates.clear();
        white_candidate_vertices.clear();
        bw_runtime->delayed_candidate_count[cur_dep] = 0;
        return;
    }

    if (prune->NoCandidatesPruneCheck(buffer->tot[cur_dep], cur_dep)) {
        return;
    }
    if (buffer->tot[cur_dep] == 0) {
        return;
    }

    prune->PruneStatusBackUp(cur_dep);

    for (buffer->pos[cur_dep] = 0; buffer->pos[cur_dep] < buffer->tot[cur_dep]; ++buffer->pos[cur_dep]) {
        VertexID v;
        uint32_t v_idx;
        std::size_t ans_before = ans;
        buffer->getNextDataVertex(cur_dep, u, cfg, v, v_idx);

        bool black_forward_pruned = false;
        if (buffer->vis[v]) {
            uint32_t conf_depth = buffer->reverse_embeddings_deps[v];
            prune->InjectiveConflict(cur_dep, conf_depth);
            goto pruning_update;
        }

        black_forward_pruned = prune->ForwardPrune(cur_dep, v_idx, *buffer, order);
        if (black_forward_pruned) {
            if (ans >= output_limit) {
                stop_flag.store(true);
                return;
            }
            goto pruning_update;
        }

        buffer->embedding[u] = v;
        buffer->idx_embedding[u] = v_idx;
        buffer->reverse_embeddings_deps[v] = cur_dep;
        buffer->vis[v] = true;
        prune->ExtendIndex(cur_dep);

        {
            int32_t empty_depth = populate_intersect_cache_after_extend_black_white(
                cur_dep, plan, order, cfg, buffer, prune, cache_runtime);
            if (empty_depth >= 0) {
                prune->NoCandidatesPruneCheck(0, static_cast<uint32_t>(empty_depth));
            } else {
                explore_recur_no_encoding_intersect_cache_black_white(
                    data, query, order, cfg, plan, white_plan, buffer, prune, cache_runtime,
                    bw_runtime,
                    cur_dep + 1, ans, stop_flag, output_limit);
            }
        }

        if (ans > ans_before) {
            prune->nogood.inter_result.use_mask = false;
        }
        if (stop_flag.load()) {
            return;
        }

        buffer->vis[v] = false;
        buffer->reverse_embeddings_deps[v] = INVALID;
        buffer->embedding[u] = INVALID;
        buffer->idx_embedding[u] = INVALID;
        prune->BacktrackCleanUp(cur_dep);
        cache_runtime->InvalidateByDepth(cur_dep);
        prune->ReduceIndex(cur_dep, v);

pruning_update:
        {
            bool should_backjump =
                prune->BacktrackingPrune(cur_dep, v_idx, buffer->embedding, order);
            if (should_backjump) {
                buffer->pos[cur_dep] = buffer->tot[cur_dep];
            }
        }
    }

    prune->FinalReturn(cur_dep);
}

void explore_intersection_no_encoding_intersect_cache_black_white(
    const Graph& data,
    const Query& query,
    const IntersectCachePlan& plan,
    const BlackWhitePlan& white_plan,
    const Config& cfg,
    double& time_ms,
    std::size_t& ans,
    std::atomic<bool>& stop_flag,
    uint64_t output_limit
) {
    const Order& order = plan.adjusted_order;

    CandidatesBuffer buffer;
    buffer.allocate(data, query, order, cfg);
    std::fill(buffer.embedding, buffer.embedding + query.getVertexCnt(), INVALID);
    std::fill(buffer.idx_embedding, buffer.idx_embedding + query.getVertexCnt(), INVALID);

    const uint32_t cur_depth = 0;
    VertexID u0 = order[cur_depth];
    buffer.pos[cur_depth] = 0;
    buffer.tot[cur_depth] = cfg.can->candidates_count[u0];
    for (uint32_t i = 0; i < buffer.tot[cur_depth]; ++i) {
        buffer.valid_candidate_idx[cur_depth][i] = i;
    }

    IntersectCacheRuntime cache_runtime;
    cache_runtime.Init(plan);
    cache_runtime.cache_valid[cur_depth] = 1;

    BlackWhiteRuntime bw_runtime;
    bw_runtime.Init(query.getVertexCnt());
    bw_runtime.ReserveDelayedCandidates(white_plan, order, cfg);

    SearchPruner prune;
    prune.Init(query, order, cfg);
    prune.PruneStatusBackUp(cur_depth);

    auto start = std::chrono::high_resolution_clock::now();

    explore_recur_no_encoding_intersect_cache_black_white(
        data, query, order, cfg, plan, white_plan, &buffer, &prune, &cache_runtime,
        &bw_runtime,
        cur_depth, ans, stop_flag, output_limit);

    auto end = std::chrono::high_resolution_clock::now();
    time_ms = std::chrono::duration<double, std::milli>(end - start).count();

    buffer.release();
}
