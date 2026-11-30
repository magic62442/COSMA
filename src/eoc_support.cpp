#include "eoc_support.h"

#include <cstring>
#include <limits>

DataGraph constructDirectedDataGraph(const DataGraph& graph, bool outgoing) {
    const VertexID n = graph.getNumVertices();
    const EdgeID m = graph.getNumEdges();
    DataGraph directed(n, m / 2);
    std::vector<Edge> edges;
    edges.reserve(m / 2);
    for (VertexID u = 0; u < n; ++u) {
        ui count = 0;
        VertexID* neighbors = graph.getNeighborsLargerID(u, count);
        for (ui i = 0; i < count; ++i) {
            const VertexID v = neighbors[i];
            edges.emplace_back(outgoing ? Edge{u, v} : Edge{v, u});
        }
    }
    directed.addDirectedEdges(edges.data(), static_cast<ui>(edges.size()));
    directed.buildLargerOffset();
    return directed;
}

EdgeID* buildInID2OutID(const DataGraph& incoming, const DataGraph& outgoing) {
    auto* result = new EdgeID[incoming.getNumEdges()];
    const EdgeID* offsets = incoming.getOffsets();
    const VertexID* neighbors = incoming.getNbors();
    for (VertexID u = 0; u < incoming.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            result[edge] = static_cast<EdgeID>(outgoing.getEdgeID(neighbors[edge], u));
        }
    }
    return result;
}

EdgeID* buildUnID2OutID(const DataGraph& undirected, const DataGraph& outgoing) {
    auto* result = new EdgeID[undirected.getNumEdges()];
    const EdgeID* offsets = undirected.getOffsets();
    const VertexID* neighbors = undirected.getNbors();
    for (VertexID u = 0; u < undirected.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            result[edge] = static_cast<EdgeID>(outgoing.getEdgeID(u, neighbors[edge]));
        }
    }
    return result;
}

std::pair<EdgeID, EdgeID>* buildOutID2UnID(const DataGraph& outgoing,
                                           const DataGraph& undirected) {
    auto* result = new std::pair<EdgeID, EdgeID>[outgoing.getNumEdges()];
    const EdgeID* offsets = outgoing.getOffsets();
    const VertexID* neighbors = outgoing.getNbors();
    for (VertexID u = 0; u < outgoing.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            const VertexID v = neighbors[edge];
            result[edge] = {static_cast<EdgeID>(undirected.getUndirectedEID(u, v)),
                            static_cast<EdgeID>(undirected.getUndirectedEID(v, u))};
        }
    }
    return result;
}

EdgeID* buildReverseUnID(const DataGraph& undirected) {
    auto* result = new EdgeID[undirected.getNumEdges()];
    const EdgeID* offsets = undirected.getOffsets();
    const VertexID* neighbors = undirected.getNbors();
    for (VertexID u = 0; u < undirected.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            const VertexID v = neighbors[edge];
            if (v < u) continue;
            const EdgeID reverse = static_cast<EdgeID>(undirected.getUndirectedEID(v, u));
            result[edge] = reverse;
            result[reverse] = edge;
        }
    }
    return result;
}

void Triangle::EnumTriangle(const DataGraph& incoming, const DataGraph& outgoing) {
    const ui n = outgoing.getNumVertices();
    const ui m = outgoing.getNumEdges();
    const EdgeID* in_offsets = incoming.getOffsets();
    const VertexID* in_neighbors = incoming.getNbors();
    const EdgeID* out_offsets = outgoing.getOffsets();
    const VertexID* out_neighbors = outgoing.getNbors();

    std::vector<Count> edge1_count(m, 0);
    std::vector<Count> edge2_count(m, 0);
    std::vector<Count> edge3_count(m, 0);
    for (VertexID v1 = 0; v1 < n; ++v1) {
        for (EdgeID e12 = out_offsets[v1]; e12 < out_offsets[v1 + 1]; ++e12) {
            const VertexID v2 = out_neighbors[e12];
            for (EdgeID e23 = out_offsets[v2]; e23 < out_offsets[v2 + 1]; ++e23) {
                const VertexID v3 = out_neighbors[e23];
                const int e13 = outgoing.getEdgeID(v1, v3);
                if (e13 == -1) continue;
                ++edge1_count[e23];
                ++edge2_count[static_cast<EdgeID>(e13)];
                ++edge3_count[e12];
            }
        }
    }

    offset1_.assign(static_cast<std::size_t>(m) + 1, 0);
    offset2_.assign(static_cast<std::size_t>(m) + 1, 0);
    offset3_.assign(static_cast<std::size_t>(m) + 1, 0);
    for (EdgeID edge = 0; edge < m; ++edge) {
        offset2_[edge] = offset1_[edge] + static_cast<EdgeID>(edge1_count[edge]);
        offset3_[edge] = offset2_[edge] + static_cast<EdgeID>(edge2_count[edge]);
        offset1_[edge + 1] = offset3_[edge] + static_cast<EdgeID>(edge3_count[edge]);
    }
    offset2_[m] = offset1_[m];
    offset3_[m] = offset1_[m];
    triends_.assign(offset1_[m], 0);

    for (VertexID v1 = 0; v1 < n; ++v1) {
        for (EdgeID e12 = out_offsets[v1]; e12 < out_offsets[v1 + 1]; ++e12) {
            const VertexID v2 = out_neighbors[e12];
            EdgeID position = offset1_[e12];
            for (EdgeID e23 = in_offsets[v2]; e23 < in_offsets[v2 + 1]; ++e23) {
                const VertexID v3 = in_neighbors[e23];
                if (v1 != v3 && outgoing.getEdgeID(v1, v3) != -1) {
                    triends_[position++] = v3;
                }
            }
            for (EdgeID e23 = out_offsets[v2]; e23 < out_offsets[v2 + 1]; ++e23) {
                const VertexID v3 = out_neighbors[e23];
                if (outgoing.getEdgeID(v1, v3) != -1) triends_[position++] = v3;
            }
        }
    }
}

VertexID* Triangle::getTriend(EdgeID& edge, int type, ui& count) const {
    EdgeID begin = offset1_[edge];
    EdgeID end = offset1_[edge + 1];
    if (type == 1) end = offset2_[edge];
    else if (type == 2) {
        begin = offset2_[edge];
        end = offset3_[edge];
    } else if (type == 3) begin = offset3_[edge];
    count = end - begin;
    return const_cast<VertexID*>(triends_.data() + begin);
}

void ComputeSetIntersection::ComputeCandidates(const VertexID* left, ui left_count,
                                               const VertexID* right, ui right_count,
                                               VertexID* output, ui& output_count) {
    output_count = 0;
    ui i = 0;
    ui j = 0;
    while (i < left_count && j < right_count) {
        if (left[i] < right[j]) ++i;
        else if (right[j] < left[i]) ++j;
        else {
            output[output_count++] = left[i];
            ++i;
            ++j;
        }
    }
}
