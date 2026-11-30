#pragma once

#include "orbit.h"
#include <limits>
#include <queue>

namespace cfl {

// CFL chooses among the three lowest label-frequency/degree ratios in the
// 2-core, or among all vertices when the query is a tree.
inline VertexID SelectRoot(const Graph& data, const Query& query, CandidateParam& candidates) {
    const auto n = query.getVertexCnt();
    if (n == 1) return 0;
    std::vector<uint32_t> degree(n);
    std::queue<VertexID> leaves;
    for (VertexID u = 0; u < n; ++u) {
        degree[u] = query.getVertexDegree(u);
        if (degree[u] == 1) leaves.push(u);
    }
    while (!leaves.empty()) {
        const auto u = leaves.front();
        leaves.pop();
        degree[u] = 0;
        uint32_t count;
        const auto* neighbors = query.getNeb(u, count);
        for (uint32_t i = 0; i < count; ++i) {
            auto& d = degree[neighbors[i]];
            if (d > 1 && --d == 1) leaves.push(neighbors[i]);
        }
    }
    const bool has_core = std::any_of(degree.begin(), degree.end(), [](auto d) { return d > 1; });
    using Rank = std::pair<VertexID, double>;
    auto less = [](const Rank& a, const Rank& b) { return a.second < b.second; };
    std::priority_queue<Rank, std::vector<Rank>, decltype(less)> ranks(less);
    for (VertexID u = 0; u < n; ++u) {
        if (has_core && degree[u] < 2) continue;
        uint32_t frequency;
        data.getVertexByLabel(query.getVertexLabel(u), frequency);
        ranks.emplace(u, double(frequency) / query.getVertexDegree(u));
    }
    while (ranks.size() > 3) ranks.pop();
    double best = std::numeric_limits<double>::infinity();
    VertexID root = 0;
    while (!ranks.empty()) {
        auto u = ranks.top().first;
        ranks.pop();
        orbit::InitializeCandidatesByNLF(data, query, u, candidates);
        const double score = double(candidates.candidates_count[u]) / query.getVertexDegree(u);
        if (score < best) { best = score; root = u; }
    }
    return root;
}

inline bool Filter(const Graph& data, const Query& query, CandidateParam& candidates) {
    const auto n = query.getVertexCnt();
    const VertexID root = SelectRoot(data, query, candidates);
    std::vector<VertexID> order{root};
    std::vector<uint32_t> level(n, INVALID), position(n);
    level[root] = 0;
    for (std::size_t i = 0; i < order.size(); ++i) {
        VertexID u = order[i];
        position[u] = i;
        uint32_t count;
        const auto* neighbors = query.getNeb(u, count);
        for (uint32_t j = 0; j < count; ++j) {
            const auto v = neighbors[j];
            if (level[v] == INVALID) {
                level[v] = level[u] + 1;
                order.push_back(v);
            }
        }
    }
    if (order.size() != n) throw std::runtime_error("CFL requires a connected query");
    orbit::InitializeCandidatesByNLF(data, query, root, candidates);
    std::vector<uint32_t> marks(data.getVertexCnt());
    std::vector<VertexID> touched;

    // Count distinct pivot sets supporting each data vertex. Only vertices
    // touched by the first pivot need to be visited or reset afterwards.
    auto refine = [&](VertexID u, bool generate, auto is_pivot) {
        uint32_t query_degree;
        const auto* neighbors = query.getNeb(u, query_degree);
        uint32_t pivots = 0;
        touched.clear();
        for (uint32_t j = 0; j < query_degree; ++j) {
            const auto pivot = neighbors[j];
            if (!is_pivot(pivot)) continue;
            for (uint32_t i = 0; i < candidates.candidates_count[pivot]; ++i) {
                uint32_t degree;
                const auto* adjacent = data.getNeb(candidates.candidates[pivot][i], degree);
                for (uint32_t k = 0; k < degree; ++k) {
                    const auto v = adjacent[k];
                    if (marks[v] != pivots || data.getVertexLabel(v) != query.getVertexLabel(u)
                        || data.getVertexDegree(v) < query_degree) continue;
                    if (pivots == 0) touched.push_back(v);
                    ++marks[v];
                }
            }
            ++pivots;
        }
        auto& count = candidates.candidates_count[u];
        auto* values = candidates.candidates[u];
        if (pivots && generate) {
            count = 0;
            for (auto v : touched) {
                if (marks[v] == pivots && orbit::CoversNLF(data, v, query, u)) values[count++] = v;
            }
        } else if (pivots) {
            count = std::remove_if(values, values + count,
                [&](VertexID v) { return marks[v] != pivots; }) - values;
        }
        for (auto v : touched) marks[v] = 0;
        return count != 0;
    };
    for (std::size_t first = 0; first < n;) {
        auto end = first;
        while (end < n && level[order[end]] == level[order[first]]) {
            auto u = order[end++];
            if (!refine(u, true, [&](VertexID v) { return position[v] < position[u]; })) return false;
        }
        for (auto i = end; i > first;) {
            auto u = order[--i];
            if (!refine(u, false, [&](VertexID v) {
                return level[v] == level[u] && position[v] > position[u];
            })) return false;
        }
        first = end;
    }
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        auto u = *it;
        if (!refine(u, false, [&](VertexID v) { return level[v] > level[u]; })) return false;
    }
    return true;
}
} // namespace cfl
