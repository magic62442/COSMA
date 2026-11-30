#ifndef ORCOST_EOC_SUPPORT_H
#define ORCOST_EOC_SUPPORT_H

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using ui = std::uint32_t;
using VertexID = std::uint32_t;
using EdgeID = std::uint32_t;
using Count = std::int64_t;
using HashTable = Count*;
using CanonType = std::uint64_t;
using Edge = std::pair<VertexID, VertexID>;

class DataGraph {
public:
    DataGraph() = default;
    DataGraph(ui vertex_count, ui) : vertex_count_(vertex_count) {}

    void loadDataGraph(const std::string& path) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("cannot open data graph: " + path);

        std::string first;
        input >> first;
        if (!input) throw std::runtime_error("empty data graph: " + path);

        std::vector<Edge> undirected_edges;
        if (first == "t") {
            ui edge_count = 0;
            input >> vertex_count_ >> edge_count;
            if (!input) throw std::runtime_error("invalid graph header: " + path);
            undirected_edges.reserve(edge_count);
            char record = 0;
            while (input >> record) {
                if (record == 'v') {
                    VertexID id = 0;
                    ui label = 0;
                    ui degree = 0;
                    input >> id >> label >> degree;
                } else if (record == 'e') {
                    VertexID u = 0;
                    VertexID v = 0;
                    input >> u >> v;
                    undirected_edges.emplace_back(u, v);
                } else {
                    throw std::runtime_error("unknown graph record in: " + path);
                }
                if (!input) throw std::runtime_error("invalid graph record in: " + path);
            }
            if (undirected_edges.size() != edge_count) {
                throw std::runtime_error("edge count does not match graph header: " + path);
            }
        } else {
            std::size_t consumed = 0;
            const unsigned long parsed_vertices = std::stoul(first, &consumed);
            if (consumed != first.size() || parsed_vertices > UINT32_MAX) {
                throw std::runtime_error("invalid graph header: " + path);
            }
            vertex_count_ = static_cast<ui>(parsed_vertices);
            ui edge_count = 0;
            input >> edge_count;
            if (!input) throw std::runtime_error("invalid graph header: " + path);
            undirected_edges.reserve(edge_count);
            for (ui i = 0; i < edge_count; ++i) {
                VertexID u = 0;
                VertexID v = 0;
                input >> u >> v;
                if (!input) throw std::runtime_error("too few edges in: " + path);
                undirected_edges.emplace_back(u, v);
            }
        }

        std::vector<Edge> directed_edges;
        directed_edges.reserve(undirected_edges.size() * 2);
        for (const auto& [u, v] : undirected_edges) {
            if (u >= vertex_count_ || v >= vertex_count_ || u == v) {
                throw std::runtime_error("invalid edge in: " + path);
            }
            directed_edges.emplace_back(u, v);
            directed_edges.emplace_back(v, u);
        }
        addDirectedEdges(directed_edges.data(), static_cast<ui>(directed_edges.size()));
        buildLargerOffset();
    }

    void addDirectedEdges(const Edge* edges, ui count) {
        offsets_.assign(static_cast<std::size_t>(vertex_count_) + 1, 0);
        for (ui i = 0; i < count; ++i) {
            if (edges[i].first >= vertex_count_ || edges[i].second >= vertex_count_) {
                throw std::runtime_error("edge endpoint is outside the graph");
            }
            ++offsets_[edges[i].first + 1];
        }
        for (ui u = 0; u < vertex_count_; ++u) offsets_[u + 1] += offsets_[u];
        neighbors_.assign(count, 0);
        std::vector<EdgeID> next = offsets_;
        for (ui i = 0; i < count; ++i) neighbors_[next[edges[i].first]++] = edges[i].second;
        for (ui u = 0; u < vertex_count_; ++u) {
            auto begin = neighbors_.begin() + offsets_[u];
            auto end = neighbors_.begin() + offsets_[u + 1];
            std::sort(begin, end);
            if (std::adjacent_find(begin, end) != end) {
                throw std::runtime_error("parallel edges are not supported");
            }
        }
    }

    void buildLargerOffset() {
        larger_offsets_.resize(vertex_count_);
        for (VertexID u = 0; u < vertex_count_; ++u) {
            const auto begin = neighbors_.begin() + offsets_[u];
            const auto end = neighbors_.begin() + offsets_[u + 1];
            larger_offsets_[u] = static_cast<EdgeID>(std::upper_bound(begin, end, u) - begin);
        }
    }

    ui getNumVertices() const { return vertex_count_; }
    ui getNumEdges() const { return static_cast<ui>(neighbors_.size()); }
    ui degree(VertexID u) const { return offsets_[u + 1] - offsets_[u]; }
    const EdgeID* getOffsets() const { return offsets_.data(); }
    const VertexID* getNbors() const { return neighbors_.data(); }


    VertexID* getNeighborsLargerID(VertexID u, ui& count) const {
        const EdgeID begin = offsets_[u] + larger_offsets_[u];
        count = offsets_[u + 1] - begin;
        return const_cast<VertexID*>(neighbors_.data() + begin);
    }

    int getEdgeID(VertexID u, VertexID v) const {
        if (u > v) std::swap(u, v);
        const auto begin = neighbors_.begin() + offsets_[u];
        const auto end = neighbors_.begin() + offsets_[u + 1];
        const auto position = std::lower_bound(begin, end, v);
        return position != end && *position == v
                   ? static_cast<int>(position - neighbors_.begin())
                   : -1;
    }

    int getUndirectedEID(VertexID u, VertexID v) const {
        const auto begin = neighbors_.begin() + offsets_[u];
        const auto end = neighbors_.begin() + offsets_[u + 1];
        const auto position = std::lower_bound(begin, end, v);
        return position != end && *position == v
                   ? static_cast<int>(position - neighbors_.begin())
                   : -1;
    }

private:
    ui vertex_count_{0};
    std::vector<EdgeID> offsets_;
    std::vector<VertexID> neighbors_;
    std::vector<EdgeID> larger_offsets_;
};

DataGraph constructDirectedDataGraph(const DataGraph& graph, bool outgoing);
EdgeID* buildInID2OutID(const DataGraph& incoming, const DataGraph& outgoing);
EdgeID* buildUnID2OutID(const DataGraph& undirected, const DataGraph& outgoing);
std::pair<EdgeID, EdgeID>* buildOutID2UnID(const DataGraph& outgoing,
                                           const DataGraph& undirected);
EdgeID* buildReverseUnID(const DataGraph& undirected);

class Triangle {
public:
    void EnumTriangle(const DataGraph& incoming, const DataGraph& outgoing);
    VertexID* getTriend(EdgeID& edge, int type, ui& count) const;

private:
    std::vector<VertexID> triends_;
    std::vector<EdgeID> offset1_;
    std::vector<EdgeID> offset2_;
    std::vector<EdgeID> offset3_;
};

class ComputeSetIntersection {
public:
    static void ComputeCandidates(const VertexID* left, ui left_count,
                                  const VertexID* right, ui right_count,
                                  VertexID* output, ui& output_count);
};

inline Count choosec(Count n, int k) {
    if (n < 0 || k > n) return 0;
    if (k == 0) return 1;
    Count numerator = n;
    Count denominator = 1;
    for (int i = 1; i < k; ++i) {
        numerator *= n - i;
        denominator *= i + 1;
    }
    return numerator / denominator;
}

inline ui firstPosGreaterThan(const ui* values, ui begin, ui end, ui target) {
    return static_cast<ui>(std::upper_bound(values + begin, values + end, target) - values);
}

#endif
