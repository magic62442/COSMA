#include "utility/query_graph_algorithms.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <numeric>

namespace maxclique {
namespace {

class Bitset256 {
public:
    static constexpr int kWords = 4;

    void set(VertexID v) {
        words_[v >> 6] |= (uint64_t(1) << (v & 63));
    }

    bool test(VertexID v) const {
        return (words_[v >> 6] >> (v & 63)) & uint64_t(1);
    }

private:
    std::array<uint64_t, kWords> words_{};
};

class MaximumCliqueSolver {
public:
    explicit MaximumCliqueSolver(const Query &query)
        : query_(query),
          n_(static_cast<int>(query.getVertexCnt())),
          degree_(n_, 0),
          core_(n_, 0),
          active_vertices_(),
          best_clique_(),
          target_size_(0),
          enumeration_limit_(0),
          enumerated_cliques_() {
        if (n_ > 256) {
            throw std::runtime_error("MaximumCliqueSolver only supports query graphs with at most 256 vertices");
        }
        buildAdjacency();
        computeCoreNumbers();
        active_vertices_ = initialVertexOrder();
    }

    int solveMaximumCliqueSize() {
        if (n_ == 0) {
            best_clique_.clear();
            return 0;
        }

        best_clique_.clear();
        best_clique_.reserve(n_);

        std::vector<VertexID> greedy = greedyInitialClique();
        if (greedy.size() > best_clique_.size()) {
            best_clique_ = greedy;
        }

        std::vector<VertexID> current;
        current.reserve(n_);
        expandMaximum(active_vertices_, current);
        return static_cast<int>(best_clique_.size());
    }

    std::vector<std::vector<VertexID>> enumerateMaximumCliques(std::size_t limit) {
        if (best_clique_.empty() && n_ > 0) {
            solveMaximumCliqueSize();
        }
        enumerated_cliques_.clear();
        enumeration_limit_ = limit;
        target_size_ = static_cast<int>(best_clique_.size());

        if (limit == 0 || target_size_ == 0) {
            return enumerated_cliques_;
        }

        std::vector<VertexID> current;
        current.reserve(target_size_);
        expandEnumerate(active_vertices_, current);
        return enumerated_cliques_;
    }

private:
    void buildAdjacency() {
        for (int u = 0; u < n_; ++u) {
            degree_[u] = static_cast<int>(query_.getVertexDegree(static_cast<VertexID>(u)));
            uint32_t count = 0;
            const VertexID *neighbors = query_.getNeb(static_cast<VertexID>(u), count);
            for (uint32_t i = 0; i < count; ++i) {
                adj_[u].set(neighbors[i]);
            }
        }
    }

    void computeCoreNumbers() {
        std::vector<int> residual_degree = degree_;
        std::vector<bool> removed(n_, false);
        int current_core = 0;

        for (int iter = 0; iter < n_; ++iter) {
            int best = -1;
            int best_degree = std::numeric_limits<int>::max();
            for (int u = 0; u < n_; ++u) {
                if (!removed[u] && residual_degree[u] < best_degree) {
                    best_degree = residual_degree[u];
                    best = u;
                }
            }
            if (best == -1) {
                break;
            }

            current_core = std::max(current_core, best_degree);
            core_[best] = current_core;
            removed[best] = true;

            uint32_t count = 0;
            const VertexID *neighbors = query_.getNeb(static_cast<VertexID>(best), count);
            for (uint32_t i = 0; i < count; ++i) {
                int v = static_cast<int>(neighbors[i]);
                if (!removed[v]) {
                    residual_degree[v] -= 1;
                }
            }
        }
    }

    std::vector<VertexID> initialVertexOrder() const {
        std::vector<VertexID> order(n_);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [this](VertexID lhs, VertexID rhs) {
            if (core_[lhs] != core_[rhs]) {
                return core_[lhs] > core_[rhs];
            }
            if (degree_[lhs] != degree_[rhs]) {
                return degree_[lhs] > degree_[rhs];
            }
            return lhs < rhs;
        });
        return order;
    }

    std::vector<VertexID> greedyInitialClique() const {
        std::vector<VertexID> best;
        best.reserve(n_);

        for (VertexID seed : active_vertices_) {
            std::vector<VertexID> clique{seed};
            std::vector<VertexID> candidates;
            candidates.reserve(n_);
            for (VertexID v : active_vertices_) {
                if (v != seed && adj_[seed].test(v)) {
                    candidates.push_back(v);
                }
            }

            while (!candidates.empty()) {
                auto it = std::max_element(candidates.begin(), candidates.end(), [this](VertexID lhs, VertexID rhs) {
                    if (core_[lhs] != core_[rhs]) {
                        return core_[lhs] < core_[rhs];
                    }
                    if (degree_[lhs] != degree_[rhs]) {
                        return degree_[lhs] < degree_[rhs];
                    }
                    return lhs > rhs;
                });
                VertexID chosen = *it;
                clique.push_back(chosen);

                std::vector<VertexID> next;
                next.reserve(candidates.size());
                for (VertexID v : candidates) {
                    if (v != chosen && adj_[chosen].test(v)) {
                        next.push_back(v);
                    }
                }
                candidates.swap(next);
            }

            if (clique.size() > best.size()) {
                best = std::move(clique);
            }
        }

        return best;
    }

    std::vector<VertexID> reorderCandidates(const std::vector<VertexID> &candidates) const {
        std::vector<VertexID> ordered = candidates;
        std::sort(ordered.begin(), ordered.end(), [this](VertexID lhs, VertexID rhs) {
            if (core_[lhs] != core_[rhs]) {
                return core_[lhs] > core_[rhs];
            }
            if (degree_[lhs] != degree_[rhs]) {
                return degree_[lhs] > degree_[rhs];
            }
            return lhs < rhs;
        });
        return ordered;
    }

    void colorSort(const std::vector<VertexID> &candidates,
                   std::vector<VertexID> &ordered,
                   std::vector<int> &colors) const {
        ordered.clear();
        colors.clear();

        std::vector<VertexID> remaining = reorderCandidates(candidates);
        int color = 0;

        while (!remaining.empty()) {
            ++color;
            std::vector<VertexID> color_class;
            std::vector<VertexID> next_remaining;
            color_class.reserve(remaining.size());
            next_remaining.reserve(remaining.size());

            for (VertexID v : remaining) {
                bool fits_color = true;
                for (VertexID chosen : color_class) {
                    if (adj_[v].test(chosen)) {
                        fits_color = false;
                        break;
                    }
                }
                if (fits_color) {
                    color_class.push_back(v);
                    ordered.push_back(v);
                    colors.push_back(color);
                } else {
                    next_remaining.push_back(v);
                }
            }
            remaining.swap(next_remaining);
        }
    }

    std::vector<VertexID> intersectPrefixWithNeighbors(const std::vector<VertexID> &ordered,
                                                       int exclusive_upper,
                                                       VertexID pivot) const {
        std::vector<VertexID> result;
        result.reserve(exclusive_upper);
        for (int i = 0; i < exclusive_upper; ++i) {
            VertexID u = ordered[i];
            if (adj_[pivot].test(u)) {
                result.push_back(u);
            }
        }
        return result;
    }

    void expandMaximum(const std::vector<VertexID> &candidates, std::vector<VertexID> &current) {
        if (current.size() + candidates.size() <= best_clique_.size()) {
            return;
        }

        std::vector<VertexID> ordered;
        std::vector<int> colors;
        colorSort(candidates, ordered, colors);

        for (int i = static_cast<int>(ordered.size()) - 1; i >= 0; --i) {
            if (current.size() + static_cast<std::size_t>(colors[i]) <= best_clique_.size()) {
                return;
            }

            VertexID v = ordered[i];
            current.push_back(v);

            std::vector<VertexID> next = intersectPrefixWithNeighbors(ordered, i, v);
            if (next.empty()) {
                if (current.size() > best_clique_.size()) {
                    best_clique_ = current;
                }
            } else if (current.size() + next.size() > best_clique_.size()) {
                expandMaximum(next, current);
            }

            current.pop_back();
        }
    }

    void expandEnumerate(const std::vector<VertexID> &candidates, std::vector<VertexID> &current) {
        if (enumerated_cliques_.size() >= enumeration_limit_) {
            return;
        }
        if (current.size() + candidates.size() < static_cast<std::size_t>(target_size_)) {
            return;
        }

        std::vector<VertexID> ordered;
        std::vector<int> colors;
        colorSort(candidates, ordered, colors);

        for (int i = static_cast<int>(ordered.size()) - 1; i >= 0; --i) {
            if (enumerated_cliques_.size() >= enumeration_limit_) {
                return;
            }
            if (current.size() + static_cast<std::size_t>(colors[i]) < static_cast<std::size_t>(target_size_)) {
                return;
            }

            VertexID v = ordered[i];
            current.push_back(v);

            if (static_cast<int>(current.size()) == target_size_) {
                enumerated_cliques_.push_back(current);
                current.pop_back();
                continue;
            }

            std::vector<VertexID> next = intersectPrefixWithNeighbors(ordered, i, v);
            if (current.size() + next.size() >= static_cast<std::size_t>(target_size_)) {
                expandEnumerate(next, current);
            }
            current.pop_back();
        }
    }

private:
    const Query &query_;
    int n_;
    std::array<Bitset256, 256> adj_{};
    std::vector<int> degree_;
    std::vector<int> core_;
    std::vector<VertexID> active_vertices_;
    std::vector<VertexID> best_clique_;
    int target_size_;
    std::size_t enumeration_limit_;
    std::vector<std::vector<VertexID>> enumerated_cliques_;
};

} // namespace

std::vector<std::vector<VertexID>> enumerate_maximum_cliques(const Query &query, std::size_t limit) {
    MaximumCliqueSolver solver(query);
    return solver.enumerateMaximumCliques(limit);
}

} // namespace maxclique
