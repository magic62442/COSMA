#pragma once
#include "graph.h"
#include "utility/query_graph_algorithms.h"
#include <array>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include "api.h"
enum class OrbitPathStateKind {
    Empty,
    Disconnected,
    Path
};
struct OrbitPathState {
    OrbitPathStateKind kind{OrbitPathStateKind::Disconnected};
    std::vector<VertexID> path; // [internal..., endpoint_1]
};
inline bool orbitHasRemovedEdge(VertexID u, VertexID v, bool removeEdge, VertexID removedU, VertexID removedV) {
    return removeEdge && ((u == removedU && v == removedV) || (u == removedV && v == removedU));
}
inline uint64_t orbitSubgraphCanonValue(const Graph &query,
                                        const std::vector<VertexID> &vertices,
                                        bool removeEdge = false,
                                        VertexID removedU = INVALID,
                                        VertexID removedV = INVALID) {
    const std::size_t n = vertices.size();
    if (n < 1 || n > 5) {
        throw std::runtime_error("orbitSubgraphCanonValue only supports 1 to 5 vertices");
    }

    std::array<std::size_t, 5> permutation{0, 1, 2, 3, 4};
    std::uint64_t maximum_code = 0;
    do {
        std::uint64_t code = 0;
        std::uint32_t bit = 0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (i == j) continue;
                const VertexID u = vertices[permutation[i]];
                const VertexID v = vertices[permutation[j]];
                if (!orbitHasRemovedEdge(u, v, removeEdge, removedU, removedV) &&
                    query.hasEdge(u, v)) {
                    code |= std::uint64_t{1} << bit;
                }
                ++bit;
            }
        }
        maximum_code = std::max(maximum_code, code);
    } while (std::next_permutation(permutation.begin(), permutation.begin() + n));

    // The offline files retain the canonical identifiers used in the paper's
    // experiments.  For five exceptional 5-vertex graphlets, that identifier
    // differs from the maximum adjacency code used above.
    if (n == 5) {
        switch (maximum_code) {
            case 829762: return 416900;
            case 956548: return 771208;
            case 956806: return 486600;
            case 978370: return 913000;
            case 956823: return 490700;
            default: break;
        }
    }
    return maximum_code;
}
inline bool orbitIsConnectedInducedSubgraph(const Graph &query,
                                            const std::vector<VertexID> &vertices,
                                            bool removeEdge = false,
                                            VertexID removedU = INVALID,
                                            VertexID removedV = INVALID) {
    if (vertices.empty()) {
        return false;
    }
    if (vertices.size() == 1) {
        return true;
    }

    std::vector<VertexID> stack{vertices[0]};
    std::vector<bool> visited(vertices.size(), false);
    visited[0] = true;
    size_t visitedCount = 1;

    while (!stack.empty()) {
        VertexID u = stack.back();
        stack.pop_back();
        for (size_t i = 0; i < vertices.size(); ++i) {
            VertexID v = vertices[i];
            if (u == v || visited[i]) {
                continue;
            }
            if (orbitHasRemovedEdge(u, v, removeEdge, removedU, removedV)) {
                continue;
            }
            if (query.hasEdge(u, v)) {
                visited[i] = true;
                ++visitedCount;
                stack.push_back(v);
            }
        }
    }
    return visitedCount == vertices.size();
}
inline orbit::Count orbitConnectedSubgraphCardinality(const Graph &data,
                                                      const Graph &query,
                                                      const std::vector<VertexID> &vertices,
                                                      bool removeEdge = false,
                                                      VertexID removedU = INVALID,
                                                      VertexID removedV = INVALID) {
    if (vertices.empty()) {
        throw std::runtime_error("orbitConnectedSubgraphCardinality received an empty vertex set");
    }
    if (!orbitIsConnectedInducedSubgraph(query, vertices, removeEdge, removedU, removedV)) {
        throw std::runtime_error("orbitConnectedSubgraphCardinality expects a connected induced subgraph");
    }

    if (vertices.size() == 1) {
        return static_cast<orbit::Count>(data.getVertexCnt());
    }
    if (vertices.size() == 2) {
        VertexID u = vertices[0];
        VertexID v = vertices[1];
        if (orbitHasRemovedEdge(u, v, removeEdge, removedU, removedV) || !query.hasEdge(u, v)) {
            throw std::runtime_error("2-vertex connected subgraph must contain the unique edge");
        }
        return static_cast<orbit::Count>(data.getEdgeCnt()) * 2;
    }
    if (vertices.size() > 5) {
        throw std::runtime_error("orbitConnectedSubgraphCardinality only supports up to 5 vertices");
    }

    const uint64_t canonValue = orbitSubgraphCanonValue(query, vertices, removeEdge, removedU, removedV);
    return orbit::g_GlobalCountMap.at(canonValue);
}
inline void orbitValidateGlobalCountMap() {
    if (orbit::g_GlobalCountMap.empty()) {
        throw std::runtime_error("Orbit_Order requires orbit::g_GlobalCountMap to be loaded");
    }
}
inline double orbitSafeRatio(orbit::Count numerator, orbit::Count denominator) {
    orbit::Count safeDenominator = denominator;
    if (safeDenominator == 0) {
        std::cout << "Error: Orbit_Order encountered zero denominator, replacing it with 1." << std::endl;
        safeDenominator = 1;
    }
    return static_cast<double>(numerator) / static_cast<double>(safeDenominator);
}
inline bool orbitScoreStrictlyLess(double lhs, double rhs) {
    double scale = std::max(1.0, std::max(std::abs(lhs), std::abs(rhs)));
    return lhs < rhs - 1e-12 * scale;
}
inline bool orbitScoreEqual(double lhs, double rhs) {
    double scale = std::max(1.0, std::max(std::abs(lhs), std::abs(rhs)));
    return std::abs(lhs - rhs) <= 1e-12 * scale;
}
inline bool orbitScoreStrictlyGreater(double lhs, double rhs) {
    if (std::isinf(lhs) || std::isinf(rhs)) {
        return lhs > rhs;
    }
    double scale = std::max(1.0, std::max(std::abs(lhs), std::abs(rhs)));
    return lhs > rhs + 1e-12 * scale;
}
inline bool orbitScoreEqualWithInfinity(double lhs, double rhs) {
    if (std::isinf(lhs) || std::isinf(rhs)) {
        return lhs == rhs;
    }
    return orbitScoreEqual(lhs, rhs);
}
inline OrbitPathState orbitComputePathState(const Query &query,
                                            VertexID w,
                                            const std::vector<VertexID> &backwardNeighbors,
                                            size_t position,
                                            const std::vector<bool> &ordered) {
    if (position == 0) {
        return {OrbitPathStateKind::Empty, {}};
    }

    for (size_t i = 0; i < position; ++i) {
        if (query.hasEdge(w, backwardNeighbors[i])) {
            return {OrbitPathStateKind::Empty, {}};
        }
    }

    for (size_t i = 0; i < position; ++i) {
        VertexID endpoint = backwardNeighbors[i];
        const auto &info = query.getShortestPathInfoWithinThreeHops(w, endpoint);
        for (VertexID middle : info.middleVertices) {
            if (ordered[middle]) {
                return {OrbitPathStateKind::Path, {middle, endpoint}};
            }
        }
    }

    for (size_t i = 0; i < position; ++i) {
        VertexID endpoint = backwardNeighbors[i];
        const auto &info = query.getShortestPathInfoWithinThreeHops(w, endpoint);
        for (const auto &[middle1, middle2] : info.middleVertexPairs) {
            if (ordered[middle1] && ordered[middle2]) {
                return {OrbitPathStateKind::Path, {middle1, middle2, endpoint}};
            }
        }
    }

    return {OrbitPathStateKind::Disconnected, {}};
}
inline size_t orbitCountOrderedLengthTwoPaths(const Query &query,
                                              VertexID source,
                                              VertexID target,
                                              const std::vector<bool> &ordered,
                                              size_t stopAfter = std::numeric_limits<size_t>::max()) {
    size_t count = 0;
    const auto &info = query.getShortestPathInfoWithinThreeHops(source, target);
    for (VertexID middle : info.middleVertices) {
        if (middle < ordered.size() && ordered[middle]) {
            ++count;
            if (count >= stopAfter) {
                return count;
            }
        }
    }
    return count;
}
inline size_t orbitCountOrderedLengthThreePaths(const Query &query,
                                                VertexID source,
                                                VertexID target,
                                                const std::vector<bool> &ordered,
                                                size_t stopAfter = std::numeric_limits<size_t>::max()) {
    size_t count = 0;
    const auto &info = query.getShortestPathInfoWithinThreeHops(source, target);
    for (const auto &[middle1, middle2] : info.middleVertexPairs) {
        if (middle1 < ordered.size() && middle2 < ordered.size() &&
            ordered[middle1] && ordered[middle2]) {
            ++count;
            if (count >= stopAfter) {
                return count;
            }
        }
    }
    return count;
}
inline bool orbitSelectedPathSchemeUniqueAtSameLength(const Query &query,
                                                      VertexID source,
                                                      const OrbitPathState &state,
                                                      const std::vector<bool> &ordered) {
    if (state.kind != OrbitPathStateKind::Path || state.path.empty()) {
        return false;
    }

    const VertexID endpoint = state.path.back();
    if (state.path.size() == 2) {
        return orbitCountOrderedLengthTwoPaths(query, source, endpoint, ordered, 2) == 1;
    }
    if (state.path.size() == 3) {
        return orbitCountOrderedLengthThreePaths(query, source, endpoint, ordered, 2) == 1;
    }
    return false;
}
inline double orbitEstimateScore(const Graph &data,
                                 const Query &query,
                                 VertexID candidate,
                                 const std::vector<VertexID> &backwardNeighbors,
                                 const std::vector<bool> &ordered,
                                 std::vector<VertexID> *bridgeVertices = nullptr) {
    if (bridgeVertices != nullptr) {
        bridgeVertices->clear();
    }
    if (backwardNeighbors.empty()) {
        return 1.0;
    }

    std::vector<uint8_t> isDirectCandidateNeighbor(query.getVertexCnt(), 0);
    if (bridgeVertices != nullptr) {
        for (VertexID w : backwardNeighbors) {
            if (w < isDirectCandidateNeighbor.size()) {
                isDirectCandidateNeighbor[w] = 1;
            }
        }
    }
    auto recordPathBridgeVertices = [&](VertexID source, const OrbitPathState &state) {
        if (bridgeVertices == nullptr || state.kind != OrbitPathStateKind::Path) {
            return;
        }
        if (!orbitSelectedPathSchemeUniqueAtSameLength(query, source, state, ordered)) {
            return;
        }
        for (VertexID v : state.path) {
            if (v == candidate || v >= isDirectCandidateNeighbor.size() ||
                isDirectCandidateNeighbor[v]) {
                continue;
            }
            if (std::find(bridgeVertices->begin(), bridgeVertices->end(), v) ==
                bridgeVertices->end()) {
                bridgeVertices->push_back(v);
            }
        }
    };

    std::vector<OrbitPathState> states(backwardNeighbors.size());
    for (size_t j = 0; j < backwardNeighbors.size(); ++j) {
        states[j] = orbitComputePathState(query, backwardNeighbors[j], backwardNeighbors, j, ordered);
        recordPathBridgeVertices(backwardNeighbors[j], states[j]);
    }

    std::vector<bool> inSet(query.getVertexCnt(), false);
    std::vector<VertexID> currentSet;
    std::vector<VertexID> lastValidSet;
    size_t lastValidIndex = std::numeric_limits<size_t>::max();

    for (size_t j = 0; j < backwardNeighbors.size(); ++j) {
        if (states[j].kind == OrbitPathStateKind::Disconnected) {
            break;
        }

        std::vector<VertexID> trialSet = currentSet;
        auto addVertex = [&trialSet](VertexID v) {
            if (std::find(trialSet.begin(), trialSet.end(), v) == trialSet.end()) {
                trialSet.push_back(v);
            }
        };

        addVertex(backwardNeighbors[j]);
        for (VertexID v : states[j].path) {
            addVertex(v);
        }

        if (trialSet.size() > 4) {
            break;
        }

        currentSet = std::move(trialSet);
        lastValidSet = currentSet;
        lastValidIndex = j;
    }

    if (lastValidIndex == std::numeric_limits<size_t>::max()) {
        throw std::runtime_error("Orbit_Order failed to initialize a valid prefix set");
    }

    orbit::Count cardL = orbitConnectedSubgraphCardinality(data, query, lastValidSet);
    std::vector<VertexID> lastValidPlusCandidate = lastValidSet;
    lastValidPlusCandidate.push_back(candidate);
    orbit::Count cardL1 = orbitConnectedSubgraphCardinality(data, query, lastValidPlusCandidate);
    double score = orbitSafeRatio(cardL1, cardL);

    const uint32_t n = data.getVertexCnt();
    const uint32_t m = data.getEdgeCnt() * 2;
    const double p = n <= 1 ? 0.0 : static_cast<double>(m) /
                                       (static_cast<double>(n - 1) * static_cast<double>(n));

    for (size_t j = lastValidIndex + 1; j < backwardNeighbors.size(); ++j) {
        VertexID wj = backwardNeighbors[j];
        const OrbitPathState &state = states[j];

        if (state.kind == OrbitPathStateKind::Disconnected) {
            score *= p;
            continue;
        }

        if (state.kind == OrbitPathStateKind::Empty) {
            std::vector<VertexID> incoming;
            for (size_t t = 0; t < j; ++t) {
                if (query.hasEdge(wj, backwardNeighbors[t])) {
                    incoming.push_back(backwardNeighbors[t]);
                }
            }

            for (size_t begin = 0; begin < incoming.size(); begin += 3) {
                std::vector<VertexID> s1;
                for (size_t idx = begin; idx < std::min(begin + size_t(3), incoming.size()); ++idx) {
                    s1.push_back(incoming[idx]);
                }
                s1.push_back(wj);
                s1.push_back(candidate);

                orbit::Count cardS1 = orbitConnectedSubgraphCardinality(data, query, s1);
                orbit::Count cardS2 = orbitConnectedSubgraphCardinality(data, query, s1, true, wj, candidate);
                score *= orbitSafeRatio(cardS1, cardS2);
            }
            continue;
        }

        std::vector<VertexID> s1 = state.path;
        s1.push_back(wj);
        s1.push_back(candidate);
        orbit::Count cardS1 = orbitConnectedSubgraphCardinality(data, query, s1);
        orbit::Count cardS2 = orbitConnectedSubgraphCardinality(data, query, s1, true, wj, candidate);
        score *= orbitSafeRatio(cardS1, cardS2);
    }

    return score;
}
inline uint32_t densityOrbitBackwardNeighborCount(const Query &query,
                                                  const Order &partialOrder,
                                                  VertexID candidate) {
    uint32_t count = 0;
    for (VertexID u : partialOrder) {
        if (query.hasEdge(candidate, u)) {
            ++count;
        }
    }
    return count;
}
inline std::vector<VertexID> densityOrbitBackwardNeighbors(const Query &query,
                                                           const Order &partialOrder,
                                                           VertexID candidate,
                                                           size_t prefixLength = std::numeric_limits<size_t>::max()) {
    std::vector<VertexID> result;
    const size_t usablePrefixLength = std::min(prefixLength, partialOrder.size());
    result.reserve(usablePrefixLength);
    for (size_t i = 0; i < usablePrefixLength; ++i) {
        VertexID u = partialOrder[i];
        if (query.hasEdge(candidate, u)) {
            result.push_back(u);
        }
    }
    return result;
}
struct DensityOrbitPotentialNext {
    Order extended_order;
    VertexID added_vertex{0};
    uint32_t backward_neighbor_count{0};
    uint32_t ri_tiebreak_2{0};
    uint32_t ri_tiebreak_3{0};
};

inline bool densityOrbitPotentialNextBetter(const DensityOrbitPotentialNext &lhs,
                                            const DensityOrbitPotentialNext &rhs) {
    if (lhs.backward_neighbor_count != rhs.backward_neighbor_count) {
        return lhs.backward_neighbor_count > rhs.backward_neighbor_count;
    }
    if (lhs.ri_tiebreak_2 != rhs.ri_tiebreak_2) {
        return lhs.ri_tiebreak_2 > rhs.ri_tiebreak_2;
    }
    if (lhs.ri_tiebreak_3 != rhs.ri_tiebreak_3) {
        return lhs.ri_tiebreak_3 > rhs.ri_tiebreak_3;
    }
    if (lhs.added_vertex != rhs.added_vertex) {
        return lhs.added_vertex < rhs.added_vertex;
    }
    return lhs.extended_order < rhs.extended_order;
}
inline std::pair<uint32_t, uint32_t> densityOrbitRITieBreakCounts(const Query &query,
                                                                  const Order &partialOrder,
                                                                  VertexID candidate) {
    std::vector<bool> used(query.getVertexCnt(), false);
    for (VertexID u : partialOrder) {
        used[u] = true;
    }

    std::vector<VertexID> future_neighbors;
    uint32_t un_count = 0;
    const uint32_t *un = query.getNeb(candidate, un_count);
    for (uint32_t j = 0; j < un_count; ++j) {
        if (!used[un[j]]) {
            future_neighbors.push_back(un[j]);
        }
    }

    uint32_t criterion2 = 0;
    for (VertexID uu : partialOrder) {
        bool has_common = false;
        for (VertexID future : future_neighbors) {
            if (query.hasEdge(uu, future)) {
                has_common = true;
                break;
            }
        }
        if (has_common) {
            criterion2 += 1;
        }
    }

    uint32_t criterion3 = 0;
    for (VertexID future : future_neighbors) {
        bool valid = true;
        for (VertexID uu : partialOrder) {
            if (query.hasEdge(future, uu)) {
                valid = false;
                break;
            }
        }
        if (valid) {
            criterion3 += 1;
        }
    }

    return {criterion2, criterion3};
}
inline std::vector<size_t> DensityOrbitNoCase34WhiteDepths(const Query &query, const Order &order) {
    const uint32_t queryVerticesNum = query.getVertexCnt();
    if (order.size() != queryVerticesNum) {
        throw std::runtime_error("DensityOrbitNoCase34WhiteDepths received an order with mismatched size");
    }

    std::vector<uint32_t> position(queryVerticesNum, 0);
    for (uint32_t depth = 0; depth < queryVerticesNum; ++depth) {
        position[order[depth]] = depth;
    }

    std::vector<size_t> whiteDepths;
    for (uint32_t depth = 0; depth < queryVerticesNum; ++depth) {
        VertexID u = order[depth];
        uint32_t neighborCount = 0;
        const VertexID *neighbors = query.getNeb(u, neighborCount);
        uint32_t backwardCount = 0;
        uint32_t forwardCount = 0;
        for (uint32_t idx = 0; idx < neighborCount; ++idx) {
            VertexID v = neighbors[idx];
            if (position[v] < depth) {
                ++backwardCount;
            } else if (position[v] > depth) {
                ++forwardCount;
            }
        }
        if (backwardCount > 0 && forwardCount == 0) {
            whiteDepths.push_back(depth);
        }
    }
    return whiteDepths;
}
inline size_t DensityOrbitNoCase34WhiteCount(const Query &query, const Order &order) {
    return DensityOrbitNoCase34WhiteDepths(query, order).size();
}
inline double DensityOrbitWhiteVertexOrbitScore(const Graph &data,
                                                const Query &query,
                                                const Order &order,
                                                size_t depth) {
    const uint32_t queryVerticesNum = query.getVertexCnt();
    if (order.size() != queryVerticesNum || depth >= order.size()) {
        throw std::runtime_error("DensityOrbitWhiteVertexOrbitScore received an invalid order/depth");
    }

    std::vector<bool> ordered(queryVerticesNum, false);
    for (size_t prefixPos = 0; prefixPos < depth; ++prefixPos) {
        ordered[order[prefixPos]] = true;
    }

    VertexID u = order[depth];
    std::vector<VertexID> backwardNeighbors =
        densityOrbitBackwardNeighbors(query, order, u, depth);
    if (backwardNeighbors.empty()) {
        return 1.0;
    }

    double score = orbitEstimateScore(data, query, u, backwardNeighbors, ordered);
    if (std::isnan(score)) {
        throw std::runtime_error("DensityOrbitWhiteVertexOrbitScore encountered NaN orbit score");
    }
    return std::max(1.0, score);
}
inline double DensityOrbitWhiteOrbitProductScoreLog(const Graph &data,
                                                    const Query &query,
                                                    const Order &order) {
    double logScore = 0.0;
    const std::vector<size_t> whiteDepths = DensityOrbitNoCase34WhiteDepths(query, order);
    for (size_t depth : whiteDepths) {
        const double whiteScore = DensityOrbitWhiteVertexOrbitScore(data, query, order, depth);
        logScore += std::log(whiteScore);
    }
    return logScore;
}
inline void DensityOrbitOrderWhiteOrbitProduct(const Graph &data,
                                               const Query &query,
                                               const CandidateParam &canParam,
                                               Order &order,
                                               size_t B) {
    orbitValidateGlobalCountMap();
    if (B == 0) {
        throw std::runtime_error("DensityOrbitOrderWhiteOrbitProduct requires B >= 1");
    }

    const uint32_t queryVerticesNum = query.getVertexCnt();
    order.clear();
    if (queryVerticesNum == 0) {
        return;
    }

    std::vector<std::vector<VertexID>> maximumCliques = maxclique::enumerate_maximum_cliques(query, B);
    if (maximumCliques.empty()) {
        throw std::runtime_error("DensityOrbitOrderWhiteOrbitProduct failed to enumerate any maximum clique");
    }

    for (auto &clique : maximumCliques) {
        std::sort(clique.begin(), clique.end(), [&canParam](VertexID lhs, VertexID rhs) {
            if (canParam.candidates_count[lhs] != canParam.candidates_count[rhs]) {
                return canParam.candidates_count[lhs] < canParam.candidates_count[rhs];
            }
            return lhs < rhs;
        });
    }

    std::vector<Order> beam;
    beam.reserve(std::min(B, maximumCliques.size()));
    for (const auto &clique : maximumCliques) {
        beam.push_back(clique);
        if (beam.size() >= B) {
            break;
        }
    }

    const size_t cliqueSize = beam.front().size();
    if (cliqueSize == queryVerticesNum) {
        order = beam.front();
        return;
    }

    while (!beam.empty() && beam.front().size() < queryVerticesNum) {
        uint32_t globalMaxBackwardNeighborCount = 0;

        for (const Order &partialOrder : beam) {
            for (VertexID candidate = 0; candidate < queryVerticesNum; ++candidate) {
                if (std::find(partialOrder.begin(), partialOrder.end(), candidate) != partialOrder.end()) {
                    continue;
                }
                uint32_t backwardNeighborCount =
                    densityOrbitBackwardNeighborCount(query, partialOrder, candidate);
                globalMaxBackwardNeighborCount =
                    std::max(globalMaxBackwardNeighborCount, backwardNeighborCount);
            }
        }

        if (globalMaxBackwardNeighborCount == 0) {
            throw std::runtime_error(
                "DensityOrbitOrderWhiteOrbitProduct encountered no positive backward-neighbor extension");
        }

        std::vector<Order> nextBeam;
        nextBeam.reserve(B);

        for (const Order &partialOrder : beam) {
            std::vector<DensityOrbitPotentialNext> localPotentialNext;
            for (VertexID candidate = 0; candidate < queryVerticesNum; ++candidate) {
                if (std::find(partialOrder.begin(), partialOrder.end(), candidate) != partialOrder.end()) {
                    continue;
                }
                uint32_t backwardNeighborCount =
                    densityOrbitBackwardNeighborCount(query, partialOrder, candidate);
                if (backwardNeighborCount != globalMaxBackwardNeighborCount) {
                    continue;
                }

                DensityOrbitPotentialNext state;
                state.extended_order = partialOrder;
                state.extended_order.push_back(candidate);
                state.added_vertex = candidate;
                state.backward_neighbor_count = backwardNeighborCount;
                const auto [criterion2, criterion3] =
                    densityOrbitRITieBreakCounts(query, partialOrder, candidate);
                state.ri_tiebreak_2 = criterion2;
                state.ri_tiebreak_3 = criterion3;
                localPotentialNext.push_back(std::move(state));
            }

            std::sort(localPotentialNext.begin(), localPotentialNext.end(), densityOrbitPotentialNextBetter);

            for (auto &state : localPotentialNext) {
                nextBeam.push_back(std::move(state.extended_order));
                if (nextBeam.size() >= B) {
                    break;
                }
            }
            if (nextBeam.size() >= B) {
                break;
            }
        }

        if (nextBeam.empty()) {
            throw std::runtime_error(
                "DensityOrbitOrderWhiteOrbitProduct failed to generate any next beam state");
        }
        beam.swap(nextBeam);
    }

    double bestProductLogScore = -std::numeric_limits<double>::infinity();
    std::vector<size_t> survivors;
    survivors.reserve(beam.size());
    for (size_t idx = 0; idx < beam.size(); ++idx) {
        const double productLogScore =
            DensityOrbitWhiteOrbitProductScoreLog(data, query, beam[idx]);
        if (survivors.empty() ||
            orbitScoreStrictlyGreater(productLogScore, bestProductLogScore)) {
            survivors.clear();
            survivors.push_back(idx);
            bestProductLogScore = productLogScore;
        } else if (orbitScoreEqualWithInfinity(productLogScore, bestProductLogScore)) {
            survivors.push_back(idx);
        }
    }

    constexpr uint32_t kDisableWhiteCountTieBreakMinQueryVertices = 64;
    if (queryVerticesNum < kDisableWhiteCountTieBreakMinQueryVertices && survivors.size() > 1) {
        size_t bestWhiteCount = 0;
        std::vector<size_t> nextSurvivors;
        nextSurvivors.reserve(survivors.size());

        for (size_t idx : survivors) {
            const size_t whiteCount = DensityOrbitNoCase34WhiteCount(query, beam[idx]);
            if (nextSurvivors.empty() || whiteCount > bestWhiteCount) {
                nextSurvivors.clear();
                nextSurvivors.push_back(idx);
                bestWhiteCount = whiteCount;
            } else if (whiteCount == bestWhiteCount) {
                nextSurvivors.push_back(idx);
            }
        }

        survivors.swap(nextSurvivors);
    }

    for (size_t pos = cliqueSize; pos < queryVerticesNum && survivors.size() > 1; ++pos) {
        double bestScore = std::numeric_limits<double>::infinity();
        std::vector<size_t> nextSurvivors;

        for (size_t idx : survivors) {
            const Order &candidateOrder = beam[idx];
            std::vector<bool> ordered(queryVerticesNum, false);
            for (size_t prefixPos = 0; prefixPos < pos; ++prefixPos) {
                ordered[candidateOrder[prefixPos]] = true;
            }

            VertexID u = candidateOrder[pos];
            std::vector<VertexID> backwardNeighbors =
                densityOrbitBackwardNeighbors(query, candidateOrder, u, pos);
            double score = orbitEstimateScore(data, query, u, backwardNeighbors, ordered);

            if (nextSurvivors.empty() || orbitScoreStrictlyLess(score, bestScore)) {
                nextSurvivors.clear();
                nextSurvivors.push_back(idx);
                bestScore = score;
            } else if (orbitScoreEqual(score, bestScore)) {
                nextSurvivors.push_back(idx);
            }
        }

        survivors.swap(nextSurvivors);
    }

    order = beam[survivors.front()];
}
inline void Order_DensityOrbitWhiteOrbitProduct(const Graph &data,
                                                const Query &query,
                                                const CandidateParam &canParam,
                                                Order &order,
                                                size_t B) {
    DensityOrbitOrderWhiteOrbitProduct(data, query, canParam, order, B);
}
