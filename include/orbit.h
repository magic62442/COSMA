#pragma once

#include "api.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef __GLIBC__
#include <malloc.h>
#endif

namespace orbit {

using ui = std::uint32_t;
using EdgeID = std::uint32_t;
using Count = std::int64_t;
using HashTable = Count*;
using Edge = std::pair<VertexID, VertexID>;

inline constexpr ui kEdgeOrbitCount = 68;
inline constexpr ui kVertexOrbitCount = 73;
inline constexpr char kEdgeOrbitBinaryMagic[8] = {'5', 'E', 'O', 'C', 'B', 'I', 'N', '1'};
inline constexpr char kGlobalCountTrailerMagic[8] = {'E', 'O', 'C', 'G', 'L', 'B', '0', '2'};
inline std::map<std::uint64_t, Count> g_GlobalCountMap;

using DenseEdgeOrbitCount = std::array<Count, kEdgeOrbitCount>;

class DenseEdgeOrbitTable {
public:
    void resize(std::size_t edge_count) {
        rows_.resize(edge_count);
        for (auto& row : rows_) row.fill(0);
    }
    std::size_t size() const { return rows_.size(); }
    DenseEdgeOrbitCount& operator[](std::size_t edge) { return rows_[edge]; }
    const DenseEdgeOrbitCount& operator[](std::size_t edge) const { return rows_[edge]; }

private:
    std::vector<DenseEdgeOrbitCount> rows_;
};

struct EdgeOrbitStore {
    DenseEdgeOrbitTable counts;
    std::size_t size() const { return counts.size(); }
};

struct PreparedEdgeDominanceReq {
    std::vector<std::uint16_t> positions;
    std::vector<Count> minValues;
};

class DataGraph {
public:
    DataGraph() = default;
    DataGraph(ui vertex_count, ui edge_count)
        : vertex_count_(vertex_count), edge_count_(edge_count),
          offsets_(static_cast<std::size_t>(vertex_count) + 1, 0),
          neighbors_(edge_count, 0), larger_offsets_(vertex_count, 0) {}

    static DataGraph FromGraph(const Graph& graph) {
        DataGraph result(graph.getVertexCnt(), graph.getEdgeCnt() * 2);
        EdgeID cursor = 0;
        for (VertexID u = 0; u < graph.getVertexCnt(); ++u) {
            ui count = 0;
            const VertexID* neighbors = graph.getNeb(u, count);
            std::copy(neighbors, neighbors + count, result.neighbors_.begin() + cursor);
            cursor += count;
            result.offsets_[u + 1] = cursor;
        }
        result.buildLargerOffset();
        return result;
    }

    ui getNumVertices() const { return vertex_count_; }
    ui getNumEdges() const { return edge_count_; }
    const EdgeID* getOffsets() const { return offsets_.data(); }
    const VertexID* getNbors() const { return neighbors_.data(); }
    const VertexID* getNeighborsLargerID(VertexID u, ui& count) const {
        const EdgeID begin = offsets_[u] + larger_offsets_[u];
        count = offsets_[u + 1] - begin;
        return neighbors_.data() + begin;
    }

    ui degree(VertexID u) const { return offsets_[u + 1] - offsets_[u]; }

    int getUndirectedEID(VertexID u, VertexID v) const {
        const auto begin = neighbors_.begin() + offsets_[u];
        const auto end = neighbors_.begin() + offsets_[u + 1];
        const auto position = std::lower_bound(begin, end, v);
        return position != end && *position == v
                   ? static_cast<int>(position - neighbors_.begin())
                   : -1;
    }

    int getEdgeID(VertexID u, VertexID v) const {
        if (u > v) std::swap(u, v);
        return getUndirectedEID(u, v);
    }

    void addDirectedEdges(const Edge* edges, ui edge_count) {
        edge_count_ = edge_count;
        offsets_.assign(static_cast<std::size_t>(vertex_count_) + 1, 0);
        for (ui i = 0; i < edge_count; ++i) ++offsets_[edges[i].first + 1];
        for (ui u = 0; u < vertex_count_; ++u) offsets_[u + 1] += offsets_[u];
        neighbors_.assign(edge_count, 0);
        std::vector<EdgeID> next = offsets_;
        for (ui i = 0; i < edge_count; ++i) neighbors_[next[edges[i].first]++] = edges[i].second;
        for (ui u = 0; u < vertex_count_; ++u) {
            std::sort(neighbors_.begin() + offsets_[u], neighbors_.begin() + offsets_[u + 1]);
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

private:
    ui vertex_count_{0};
    ui edge_count_{0};
    std::vector<EdgeID> offsets_;
    std::vector<VertexID> neighbors_;
    std::vector<EdgeID> larger_offsets_;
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

inline void IntersectSorted(const VertexID* left, ui left_count,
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

inline DataGraph constructDirectedDataGraph(const DataGraph& graph, bool outgoing) {
    DataGraph result(graph.getNumVertices(), graph.getNumEdges() / 2);
    std::vector<Edge> edges;
    edges.reserve(graph.getNumEdges() / 2);
    for (VertexID u = 0; u < graph.getNumVertices(); ++u) {
        ui count = 0;
        const VertexID* neighbors = graph.getNeighborsLargerID(u, count);
        for (ui i = 0; i < count; ++i) {
            const VertexID v = neighbors[i];
            edges.emplace_back(outgoing ? Edge{u, v} : Edge{v, u});
        }
    }
    result.addDirectedEdges(edges.data(), static_cast<ui>(edges.size()));
    result.buildLargerOffset();
    return result;
}

inline EdgeID* buildInID2OutID(const DataGraph& incoming, const DataGraph& outgoing) {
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

inline EdgeID* buildUnID2OutID(const DataGraph& undirected, const DataGraph& outgoing) {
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

inline std::pair<EdgeID, EdgeID>* buildOutID2UnID(const DataGraph& outgoing,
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

inline EdgeID* buildReverseUnID(const DataGraph& graph) {
    auto* result = new EdgeID[graph.getNumEdges()];
    const EdgeID* offsets = graph.getOffsets();
    const VertexID* neighbors = graph.getNbors();
    for (VertexID u = 0; u < graph.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            result[edge] = static_cast<EdgeID>(graph.getUndirectedEID(neighbors[edge], u));
        }
    }
    return result;
}

namespace detail {

struct Triangle {
    Count triangleCnt{0};
    VertexID *triend{nullptr};
    EdgeID *offset1{nullptr};
    EdgeID *offset2{nullptr};
    EdgeID *offset3{nullptr};
    Count *vertex1Cnt{nullptr};
    Count *vertex2Cnt{nullptr};
    Count *vertex3Cnt{nullptr};
    Count *edge1Cnt{nullptr};
    Count *edge2Cnt{nullptr};
    Count *edge3Cnt{nullptr};

    void EnumTriangle(const DataGraph &din, const DataGraph &dout) {
        const ui n = dout.getNumVertices();
        const ui m = dout.getNumEdges();
        const EdgeID *inOffset = din.getOffsets();
        const VertexID *inNbors = din.getNbors();
        const EdgeID *outOffset = dout.getOffsets();
        const VertexID *outNbors = dout.getNbors();

        vertex1Cnt = new Count[n]();
        vertex2Cnt = new Count[n]();
        vertex3Cnt = new Count[n]();
        edge1Cnt = new Count[m]();
        edge2Cnt = new Count[m]();
        edge3Cnt = new Count[m]();

        for (VertexID v1 = 0; v1 < dout.getNumVertices(); ++v1) {
            for (EdgeID e12 = outOffset[v1]; e12 < outOffset[v1 + 1]; ++e12) {
                const VertexID v2 = outNbors[e12];
                for (EdgeID e23 = outOffset[v2]; e23 < outOffset[v2 + 1]; ++e23) {
                    const VertexID v3 = outNbors[e23];
                    const EdgeID e13 = dout.getEdgeID(v1, v3);
                    if (e13 > m) {
                        continue;
                    }
                    ++vertex1Cnt[v2];
                    ++vertex2Cnt[v3];
                    ++vertex3Cnt[v1];
                    ++edge1Cnt[e23];
                    ++edge2Cnt[e13];
                    ++edge3Cnt[e12];
                }
            }
        }

        offset1 = new EdgeID[m + 1];
        offset2 = new EdgeID[m + 1];
        offset3 = new EdgeID[m + 1];
        offset1[0] = 0;
        triangleCnt = 0;
        for (ui i = 0; i < m; ++i) {
            triangleCnt += edge1Cnt[i];
            triangleCnt += edge2Cnt[i];
            triangleCnt += edge3Cnt[i];
        }
        for (ui i = 0; i < m; ++i) {
            offset2[i] = offset1[i] + edge1Cnt[i];
            offset3[i] = offset2[i] + edge2Cnt[i];
            offset1[i + 1] = offset3[i] + edge3Cnt[i];
        }
        offset1[m] = triangleCnt;
        offset2[m] = triangleCnt;
        offset3[m] = triangleCnt;
        triend = new VertexID[triangleCnt];

        for (VertexID v1 = 0; v1 < dout.getNumVertices(); ++v1) {
            for (EdgeID e12 = outOffset[v1]; e12 < outOffset[v1 + 1]; ++e12) {
                const VertexID v2 = outNbors[e12];
                VertexID pos = offset1[e12];
                for (EdgeID e23 = inOffset[v2]; e23 < inOffset[v2 + 1]; ++e23) {
                    const VertexID v3 = inNbors[e23];
                    if (v1 == v3) {
                        continue;
                    }
                    if (dout.getEdgeID(v1, v3) != -1) {
                        triend[pos++] = v3;
                    }
                }
                for (EdgeID e23 = outOffset[v2]; e23 < outOffset[v2 + 1]; ++e23) {
                    const VertexID v3 = outNbors[e23];
                    if (dout.getEdgeID(v1, v3) != -1) {
                        triend[pos++] = v3;
                    }
                }
            }
        }
    }

    VertexID *getTriend(EdgeID e, int type, ui &cnt) const {
        if (type == 1) {
            cnt = offset2[e] - offset1[e];
            return triend + offset1[e];
        }
        if (type == 2) {
            cnt = offset3[e] - offset2[e];
            return triend + offset2[e];
        }
        if (type == 3) {
            cnt = offset1[e + 1] - offset3[e];
            return triend + offset3[e];
        }
        cnt = offset1[e + 1] - offset1[e];
        return triend + offset1[e];
    }
};

inline void ReleaseTriangleMemory(Triangle &triangle) {
    delete[] triangle.triend;
    delete[] triangle.offset1;
    delete[] triangle.offset2;
    delete[] triangle.offset3;
    delete[] triangle.vertex1Cnt;
    delete[] triangle.vertex2Cnt;
    delete[] triangle.vertex3Cnt;
    delete[] triangle.edge1Cnt;
    delete[] triangle.edge2Cnt;
    delete[] triangle.edge3Cnt;
    triangle = Triangle();
}

inline void ComputeCandidates(const VertexID *lhs, ui lhsCount,
                              const VertexID *rhs, ui rhsCount,
                              VertexID *out, ui &outCount) {
    IntersectSorted(lhs, lhsCount, rhs, rhsCount, out, outCount);
}

} // namespace detail

namespace detail {

inline void ReleaseHashTables(std::vector<HashTable> &tables) {
    for (auto &table : tables) {
        delete[] table;
        table = nullptr;
    }
}

inline std::vector<HashTable> AllocateHashTables(ui tableCount, ui rowCount) {
    std::vector<HashTable> tables(tableCount, nullptr);
    for (ui i = 0; i < tableCount; ++i) {
        tables[i] = new Count[rowCount]();
    }
    return tables;
}

inline void EdgeOrbitOtherFourOrbit(const DataGraph &dun, const DataGraph &dout,
                                    std::vector<HashTable> &vTables, std::vector<HashTable> &eTables,
                                    std::pair<EdgeID, EdgeID> *out2Un, EdgeID *reverseID) {
    const ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();

    for (VertexID i = 0; i < n; ++i) {
        vTables[5][i] = vTables[1][i] * (vTables[0][i] - 1) - 2 * vTables[3][i];
        vTables[7][i] = choosec(vTables[0][i], 3);
        vTables[11][i] = vTables[3][i] * (vTables[0][i] - 2);
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            for (EdgeID ik = ij + 1; ik < outOffset[i + 1]; ++ik) {
                const VertexID k = outNbors[ik];
                const int jk = dout.getEdgeID(j, k);
                if (jk != -1) {
                    vTables[12][i] += eTables[1][out2Un[jk].first] - 1;
                    vTables[12][j] += eTables[1][out2Un[ik].first] - 1;
                    vTables[12][k] += eTables[1][out2Un[ij].first] - 1;
                    eTables[7][out2Un[ij].first] += vTables[0][k] - 2;
                    eTables[7][out2Un[ij].second] += vTables[0][k] - 2;
                    eTables[7][out2Un[ik].first] += vTables[0][j] - 2;
                    eTables[7][out2Un[ik].second] += vTables[0][j] - 2;
                    eTables[7][out2Un[jk].first] += vTables[0][i] - 2;
                    eTables[7][out2Un[jk].second] += vTables[0][i] - 2;
                    eTables[9][out2Un[ij].second] += eTables[1][out2Un[ik].first] - 1;
                    eTables[9][out2Un[ij].first] += eTables[1][out2Un[jk].first] - 1;
                    eTables[9][out2Un[ik].second] += eTables[1][out2Un[ij].first] - 1;
                    eTables[9][out2Un[ik].first] += eTables[1][out2Un[jk].first] - 1;
                    eTables[9][out2Un[jk].second] += eTables[1][out2Un[ij].first] - 1;
                    eTables[9][out2Un[jk].first] += eTables[1][out2Un[ik].first] - 1;
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            vTables[9][i] += vTables[3][j] - eTables[1][ij];
            vTables[10][i] += eTables[1][ij] * (vTables[0][j] - 2);
            vTables[13][i] += choosec(eTables[1][ij], 2);
            const ui degJ = vTables[0][j];
            vTables[4][i] += vTables[1][j];
            vTables[6][i] += choosec(degJ - 1, 2);
            const EdgeID ji = reverseID[ij];
            eTables[2][ij] = vTables[1][j] - eTables[0][ji] - eTables[1][ij];
            eTables[3][ij] = (vTables[0][i] - 1) * (vTables[0][j] - 1) - eTables[1][ij];
            eTables[4][ij] = choosec(degJ - 1, 2);
            eTables[6][ij] = vTables[3][j] - eTables[1][ij];
            eTables[8][ij] = eTables[1][ij] * (vTables[0][j] - 2);
            eTables[10][ij] = choosec(eTables[1][ij], 2);
        }
        vTables[4][i] -= 2 * vTables[2][i] + 2 * vTables[3][i];
    }
}

inline void EdgeOrbitFourCycle(const DataGraph &dun, const DataGraph &din, const DataGraph &dout,
                               std::vector<HashTable> &vTables, std::vector<HashTable> &eTables,
                               EdgeID *outID, std::pair<EdgeID, EdgeID> *out2Un) {
    const ui n = dun.getNumVertices();
    const EdgeID *inOffset = din.getOffsets();
    const VertexID *inNbors = din.getNbors();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    HashTable wedgeCount = new Count[n]();

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (k >= i) {
                    continue;
                }
                ++wedgeCount[k];
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                ++wedgeCount[inNbors[jk]];
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            const EdgeID ji = outID[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (k >= i) {
                    continue;
                }
                const Count delta = std::max(Count(0), wedgeCount[k] - 1);
                vTables[8][j] += delta;
                eTables[5][out2Un[ji].first] += delta;
                eTables[5][out2Un[ji].second] += delta;
                eTables[5][out2Un[jk].first] += delta;
                eTables[5][out2Un[jk].second] += delta;
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                const VertexID k = inNbors[jk];
                const EdgeID kj = outID[jk];
                const Count delta = std::max(Count(0), wedgeCount[k] - 1);
                vTables[8][j] += delta;
                eTables[5][out2Un[ji].first] += delta;
                eTables[5][out2Un[ji].second] += delta;
                eTables[5][out2Un[kj].first] += delta;
                eTables[5][out2Un[kj].second] += delta;
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (k >= i) {
                    continue;
                }
                vTables[8][i] += choosec(wedgeCount[k], 2);
                vTables[8][k] += choosec(wedgeCount[k], 2);
                wedgeCount[k] = 0;
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                const VertexID k = inNbors[jk];
                vTables[8][i] += choosec(wedgeCount[k], 2);
                vTables[8][k] += choosec(wedgeCount[k], 2);
                wedgeCount[k] = 0;
            }
        }
    }

    delete[] wedgeCount;
}

inline void EdgeOrbitFourClique(const DataGraph &dun, const DataGraph &dout,
                                std::vector<HashTable> &vTables, std::vector<HashTable> &eTables,
                                std::pair<EdgeID, EdgeID> *out2Un) {
    const ui n = dun.getNumVertices();
    VertexID *triends = new VertexID[n];
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    EdgeID *edgePosITriend = new EdgeID[n];
    EdgeID *edgePosJTriend = new EdgeID[n];

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i + 1]; ++posj) {
            const VertexID j = outNbors[posj];
            const EdgeID edgePosIJ = posj;
            VertexID count = 0;
            for (EdgeID posk = posj + 1; posk < outOffset[i + 1]; ++posk) {
                const VertexID k = outNbors[posk];
                const EdgeID edgePosJK = dout.getEdgeID(j, k);
                if (edgePosJK != static_cast<EdgeID>(-1)) {
                    triends[count] = k;
                    edgePosITriend[count] = posk;
                    edgePosJTriend[count] = edgePosJK;
                    ++count;
                }
            }
            for (EdgeID posk = 0; posk < count; ++posk) {
                const VertexID k = triends[posk];
                const EdgeID edgePosIK = edgePosITriend[posk];
                const EdgeID edgePosJK = edgePosJTriend[posk];
                for (VertexID posell = posk + 1; posell < count; ++posell) {
                    const VertexID ell = triends[posell];
                    const EdgeID edgePosIL = edgePosITriend[posell];
                    const EdgeID edgePosJL = edgePosJTriend[posell];
                    const EdgeID edgePosKL = dout.getEdgeID(k, ell);
                    if (edgePosKL != static_cast<EdgeID>(-1)) {
                        ++vTables[14][i];
                        ++vTables[14][j];
                        ++vTables[14][k];
                        ++vTables[14][ell];
                        ++eTables[11][out2Un[edgePosIJ].first];
                        ++eTables[11][out2Un[edgePosIJ].second];
                        ++eTables[11][out2Un[edgePosIK].first];
                        ++eTables[11][out2Un[edgePosIK].second];
                        ++eTables[11][out2Un[edgePosIL].first];
                        ++eTables[11][out2Un[edgePosIL].second];
                        ++eTables[11][out2Un[edgePosJK].first];
                        ++eTables[11][out2Un[edgePosJK].second];
                        ++eTables[11][out2Un[edgePosJL].first];
                        ++eTables[11][out2Un[edgePosJL].second];
                        ++eTables[11][out2Un[edgePosKL].first];
                        ++eTables[11][out2Un[edgePosKL].second];
                    }
                }
            }
        }
    }

    delete[] triends;
    delete[] edgePosITriend;
    delete[] edgePosJTriend;
}

inline void EdgeOrbitFiveTree(const DataGraph &dun, std::vector<HashTable> &vTables,
                              std::vector<HashTable> &eTables, EdgeID *reverse) {
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();

    for (VertexID i = 0; i < dun.getNumVertices(); ++i) {
        vTables[16][i] = vTables[4][i] * (vTables[0][i] - 1) - vTables[10][i] - 2 * vTables[8][i];
        vTables[17][i] = choosec(vTables[1][i], 2) - vTables[3][i] - vTables[6][i] - vTables[8][i] - vTables[10][i];
        vTables[23][i] = choosec(vTables[0][i], 4);
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            const EdgeID ji = reverse[ij];
            eTables[12][ij] = vTables[4][j] - eTables[2][ji] - eTables[8][ji] - eTables[5][ij];
            eTables[13][ij] = (vTables[0][i] - 1) * vTables[1][j] - eTables[8][ji] - eTables[5][ij] -
                              2 * eTables[4][ji] - eTables[0][ji] - eTables[1][ij] - eTables[7][ij];
            eTables[14][ij] = vTables[6][j] - eTables[4][ji] - eTables[7][ij];
            eTables[15][ij] = vTables[5][j] - eTables[2][ij] - eTables[3][ij] - eTables[8][ij];
            eTables[16][ij] = (vTables[0][i] - 1) * vTables[2][j] - eTables[8][ij] - eTables[3][ij] - eTables[1][ij];
            eTables[17][ij] = choosec(vTables[0][j] - 1, 3);
        }
    }
}

inline void EdgeOrbitTriangleFiveOrbits(const DataGraph &dun, const DataGraph &dout,
                                        std::vector<HashTable> &vTables, std::vector<HashTable> &eTables,
                                        std::pair<EdgeID, EdgeID> *out2Un, EdgeID *reverse) {
    const ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *unOffset = dun.getOffsets();
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i + 1]; ++posj) {
            const VertexID j = outNbors[posj];
            const EdgeID ij = out2Un[posj].first;
            const EdgeID ji = out2Un[posj].second;
            eTables[18][ij] = vTables[10][j];
            eTables[18][ji] = vTables[10][i];
            eTables[21][ij] = vTables[9][j];
            eTables[21][ji] = vTables[9][i];
            eTables[22][ij] = (vTables[0][i] - 1) * vTables[3][j];
            eTables[22][ji] = (vTables[0][j] - 1) * vTables[3][i];
            eTables[24][ij] = eTables[1][ij] * vTables[1][j];
            eTables[24][ji] = eTables[1][ji] * vTables[1][i];
            eTables[25][ij] = (vTables[0][j] - 1) * vTables[3][j];
            eTables[25][ji] = (vTables[0][i] - 1) * vTables[3][i];
            eTables[29][ij] = vTables[8][j];
            eTables[29][ji] = vTables[8][i];
            eTables[32][ij] = vTables[13][j];
            eTables[32][ji] = vTables[13][i];
            eTables[34][ij] = eTables[9][ij] * (vTables[0][j] - 3);
            eTables[34][ji] = eTables[9][ji] * (vTables[0][i] - 3);
            eTables[35][ij] = eTables[10][ij] * (vTables[0][j] - 3);
            eTables[35][ji] = eTables[10][ji] * (vTables[0][i] - 3);
            eTables[37][ij] = eTables[1][ij] * (vTables[3][j] - 1);
            eTables[37][ji] = eTables[1][ji] * (vTables[3][i] - 1);
            eTables[38][ij] = vTables[12][j];
            eTables[38][ji] = vTables[12][i];
            eTables[40][ij] = eTables[9][ij] * (vTables[0][i] - 2);
            eTables[40][ji] = eTables[9][ji] * (vTables[0][j] - 2);
            eTables[46][ij] = eTables[1][ij] * eTables[5][ij];
            eTables[46][ji] = eTables[1][ji] * eTables[5][ji];
            eTables[48][ij] = choosec(eTables[1][ij], 3);
            eTables[48][ji] = choosec(eTables[1][ji], 3);
            eTables[49][ij] = vTables[14][j];
            eTables[49][ji] = vTables[14][i];
            eTables[51][ij] = eTables[11][ij] * (vTables[0][j] - 3);
            eTables[51][ji] = eTables[11][ji] * (vTables[0][i] - 3);
            eTables[55][ij] = eTables[9][ij] * (eTables[1][ij] - 1);
            eTables[55][ji] = eTables[9][ji] * (eTables[1][ji] - 1);
            eTables[62][ij] = eTables[11][ij] * (eTables[1][ij] - 2);
            eTables[62][ji] = eTables[11][ji] * (eTables[1][ji] - 2);

            for (EdgeID posk = posj + 1; posk < outOffset[i + 1]; ++posk) {
                const VertexID k = outNbors[posk];
                const EdgeID jkOut = dout.getEdgeID(j, k);
                if (jkOut == static_cast<EdgeID>(-1)) {
                    continue;
                }
                const EdgeID ik = out2Un[posk].first;
                const EdgeID ki = out2Un[posk].second;
                const EdgeID jk = out2Un[jkOut].first;
                const EdgeID kj = out2Un[jkOut].second;

                eTables[19][ki] += (vTables[0][i] - 2) * (vTables[0][j] - 2);
                eTables[19][kj] += (vTables[0][i] - 2) * (vTables[0][j] - 2);
                eTables[20][ij] += (vTables[0][i] - 2) * (vTables[0][j] - 2);
                eTables[20][ji] += (vTables[0][i] - 2) * (vTables[0][j] - 2);
                eTables[19][ij] += (vTables[0][j] - 2) * (vTables[0][k] - 2);
                eTables[19][ik] += (vTables[0][j] - 2) * (vTables[0][k] - 2);
                eTables[20][jk] += (vTables[0][j] - 2) * (vTables[0][k] - 2);
                eTables[20][kj] += (vTables[0][j] - 2) * (vTables[0][k] - 2);
                eTables[19][jk] += (vTables[0][k] - 2) * (vTables[0][i] - 2);
                eTables[19][ji] += (vTables[0][k] - 2) * (vTables[0][i] - 2);
                eTables[20][ki] += (vTables[0][k] - 2) * (vTables[0][i] - 2);
                eTables[20][ik] += (vTables[0][k] - 2) * (vTables[0][i] - 2);
                eTables[23][ij] += vTables[1][k];
                eTables[23][ji] += vTables[1][k];
                eTables[23][ik] += vTables[1][j];
                eTables[23][ki] += vTables[1][j];
                eTables[23][jk] += vTables[1][i];
                eTables[23][kj] += vTables[1][i];
                eTables[26][ij] += choosec(vTables[0][k] - 2, 2);
                eTables[26][ji] += choosec(vTables[0][k] - 2, 2);
                eTables[27][ik] += choosec(vTables[0][k] - 2, 2);
                eTables[27][jk] += choosec(vTables[0][k] - 2, 2);
                eTables[26][ik] += choosec(vTables[0][j] - 2, 2);
                eTables[26][ki] += choosec(vTables[0][j] - 2, 2);
                eTables[27][ij] += choosec(vTables[0][j] - 2, 2);
                eTables[27][kj] += choosec(vTables[0][j] - 2, 2);
                eTables[26][jk] += choosec(vTables[0][i] - 2, 2);
                eTables[26][kj] += choosec(vTables[0][i] - 2, 2);
                eTables[27][ji] += choosec(vTables[0][i] - 2, 2);
                eTables[27][ki] += choosec(vTables[0][i] - 2, 2);
                eTables[33][ij] += (eTables[1][jk] - 1) * (vTables[0][k] - 3);
                eTables[33][ji] += (eTables[1][ik] - 1) * (vTables[0][k] - 3);
                eTables[33][ik] += (eTables[1][kj] - 1) * (vTables[0][j] - 3);
                eTables[33][ki] += (eTables[1][ij] - 1) * (vTables[0][j] - 3);
                eTables[33][jk] += (eTables[1][ki] - 1) * (vTables[0][i] - 3);
                eTables[33][kj] += (eTables[1][ji] - 1) * (vTables[0][i] - 3);
                eTables[36][ij] += vTables[3][k] - 1;
                eTables[36][ji] += vTables[3][k] - 1;
                eTables[36][ik] += vTables[3][j] - 1;
                eTables[36][ki] += vTables[3][j] - 1;
                eTables[36][jk] += vTables[3][i] - 1;
                eTables[36][kj] += vTables[3][i] - 1;
                eTables[39][ij] += eTables[7][jk];
                eTables[39][ik] += eTables[7][jk];
                eTables[39][ji] += eTables[7][ik];
                eTables[39][jk] += eTables[7][ik];
                eTables[39][ki] += eTables[7][ij];
                eTables[39][kj] += eTables[7][ij];
                eTables[41][ij] += (eTables[1][ij] - 1) * (vTables[0][k] - 2);
                eTables[41][ji] += (eTables[1][ij] - 1) * (vTables[0][k] - 2);
                eTables[41][ik] += (eTables[1][ik] - 1) * (vTables[0][j] - 2);
                eTables[41][ki] += (eTables[1][ik] - 1) * (vTables[0][j] - 2);
                eTables[41][jk] += (eTables[1][jk] - 1) * (vTables[0][i] - 2);
                eTables[41][kj] += (eTables[1][jk] - 1) * (vTables[0][i] - 2);
                eTables[45][ij] += eTables[5][jk];
                eTables[45][ik] += eTables[5][jk];
                eTables[45][ji] += eTables[5][ik];
                eTables[45][jk] += eTables[5][ik];
                eTables[45][ki] += eTables[5][ij];
                eTables[45][kj] += eTables[5][ij];
                eTables[47][ij] += choosec(eTables[1][jk] - 1, 2);
                eTables[47][ik] += choosec(eTables[1][jk] - 1, 2);
                eTables[47][ji] += choosec(eTables[1][ik] - 1, 2);
                eTables[47][jk] += choosec(eTables[1][ik] - 1, 2);
                eTables[47][ki] += choosec(eTables[1][ij] - 1, 2);
                eTables[47][kj] += choosec(eTables[1][ij] - 1, 2);
                eTables[54][ij] += (eTables[1][ik] - 1) * (eTables[1][jk] - 1);
                eTables[54][ji] += (eTables[1][ik] - 1) * (eTables[1][jk] - 1);
                eTables[54][ik] += (eTables[1][ji] - 1) * (eTables[1][jk] - 1);
                eTables[54][ki] += (eTables[1][ji] - 1) * (eTables[1][jk] - 1);
                eTables[54][jk] += (eTables[1][ij] - 1) * (eTables[1][ik] - 1);
                eTables[54][kj] += (eTables[1][ij] - 1) * (eTables[1][ik] - 1);
                eTables[52][ik] += eTables[9][kj];
                eTables[53][ij] += eTables[9][kj];
                eTables[52][jk] += eTables[9][ki];
                eTables[53][ji] += eTables[9][ki];
                eTables[52][ij] += eTables[9][jk];
                eTables[53][ik] += eTables[9][jk];
                eTables[52][kj] += eTables[9][ji];
                eTables[53][ki] += eTables[9][ji];
                eTables[52][ji] += eTables[9][ik];
                eTables[53][jk] += eTables[9][ik];
                eTables[52][ki] += eTables[9][ij];
                eTables[53][kj] += eTables[9][ij];
                eTables[59][ki] += eTables[11][ij];
                eTables[59][kj] += eTables[11][ij];
                eTables[59][ji] += eTables[11][ik];
                eTables[59][jk] += eTables[11][ik];
                eTables[59][ij] += eTables[11][jk];
                eTables[59][ik] += eTables[11][jk];
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const EdgeID ji = reverse[ij];
            eTables[18][ij] -= eTables[7][ij] + eTables[8][ji] + eTables[9][ij];
            eTables[19][ij] -= eTables[9][ij];
            eTables[20][ij] -= 2 * eTables[10][ij];
            eTables[21][ij] -= eTables[6][ji] + eTables[9][ji];
            eTables[22][ij] -= eTables[9][ij] + eTables[8][ji] + eTables[1][ij];
            eTables[23][ij] -= eTables[9][ij] + eTables[9][ji] + eTables[8][ij] + eTables[8][ji] + 2 * eTables[1][ij];
            eTables[24][ij] -= eTables[9][ij] + 2 * eTables[10][ij] + eTables[7][ij] + eTables[8][ji] + 2 * eTables[1][ij];
            eTables[25][ij] -= eTables[8][ij] + 2 * eTables[6][ij] + eTables[1][ij];
            eTables[29][ij] -= eTables[5][ij] + eTables[10][ij];
            eTables[32][ij] -= eTables[10][ij] + eTables[9][ij];
            eTables[36][ij] -= eTables[9][ij] + eTables[9][ji];
            eTables[37][ij] -= eTables[9][ij] + 2 * eTables[10][ij];
            eTables[38][ij] -= eTables[9][ji] + eTables[11][ij];
            eTables[39][ij] -= eTables[8][ji] + 2 * eTables[11][ij];
            eTables[40][ij] -= 2 * eTables[11][ij];
            eTables[41][ij] -= 2 * eTables[11][ij];
            eTables[45][ij] -= eTables[9][ji] + 2 * eTables[10][ij];
            eTables[46][ij] -= eTables[9][ij] + eTables[9][ji];
            eTables[49][ij] -= eTables[11][ij];
            eTables[52][ij] -= eTables[9][ji] + 2 * eTables[11][ij];
            eTables[53][ij] -= 2 * eTables[10][ij] + 2 * eTables[11][ij];
            eTables[54][ij] -= 2 * eTables[11][ij];
            eTables[55][ij] -= 2 * eTables[11][ij];
            eTables[59][ij] -= 2 * eTables[11][ij];
        }
    }
}

inline void EdgeOrbitFiveCycle(const DataGraph &dun, const DataGraph &din, const DataGraph &dout,
                               std::vector<HashTable> &eTables, const Triangle &tri,
                               EdgeID *in2Out, std::pair<EdgeID, EdgeID> *out2Un) {
    const ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *inOffset = din.getOffsets();
    const VertexID *inNbors = din.getNbors();
    HashTable wedgeCount = new Count[n]();
    HashTable pathCount = new Count[n]();
    HashTable outEdgeCount = new Count[dout.getNumEdges()]();
    ui *keyPos = new ui[n / 8 + 1];
    ui keyPosSize = 0;

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                ++wedgeCount[inNbors[jk]];
            }
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (k != i) {
                    ++wedgeCount[k];
                }
            }
        }
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                ++wedgeCount[outNbors[jk]];
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (k == i) {
                    continue;
                }
                for (EdgeID kl = outOffset[k]; kl < outOffset[k + 1]; ++kl) {
                    const VertexID l = outNbors[kl];
                    if (l == i) {
                        continue;
                    }
                    ++pathCount[l];
                    if (keyPosSize < n / 8) {
                        keyPos[keyPosSize++] = l;
                    }
                    outEdgeCount[in2Out[ij]] += wedgeCount[l];
                    outEdgeCount[jk] += wedgeCount[l];
                    outEdgeCount[kl] += wedgeCount[l];
                }
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                const VertexID k = inNbors[jk];
                outEdgeCount[in2Out[ij]] += pathCount[k];
                outEdgeCount[in2Out[jk]] += pathCount[k];
                wedgeCount[k] = 0;
            }
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                if (i == k) {
                    continue;
                }
                outEdgeCount[in2Out[ij]] += pathCount[k];
                outEdgeCount[jk] += pathCount[k];
                wedgeCount[k] = 0;
            }
        }
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                const VertexID k = outNbors[jk];
                outEdgeCount[ij] += pathCount[k];
                outEdgeCount[jk] += pathCount[k];
                wedgeCount[k] = 0;
            }
        }
        if (keyPosSize == n / 8) {
            std::memset(pathCount, 0, sizeof(Count) * n);
        } else {
            for (ui pos = 0; pos < keyPosSize; ++pos) {
                pathCount[keyPos[pos]] = 0;
            }
        }
        keyPosSize = 0;
    }

    Count *vertexTriCnt = new Count[n]();
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            ui cntK = 0;
            VertexID *candidateK = tri.getTriend(ij, 1, cntK);
            for (ui pos = 0; pos < cntK; ++pos) {
                const VertexID k = candidateK[pos];
                const EdgeID ik = dout.getEdgeID(i, k);
                const EdgeID jk = dout.getEdgeID(j, k);
                outEdgeCount[ij] += 5;
                outEdgeCount[ik] += 5;
                outEdgeCount[jk] += 5;
                ++vertexTriCnt[k];
                ++vertexTriCnt[i];
                ++vertexTriCnt[j];
            }
        }
    }
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            outEdgeCount[ij] -= 2 * vertexTriCnt[i];
        }
    }
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            ui cntK = 0;
            VertexID *candidateK = tri.getTriend(ij, 1, cntK);
            const Count cnt = outOffset[i + 1] - outOffset[i];
            for (ui pos = 0; pos < cntK; ++pos) {
                const VertexID k = candidateK[pos];
                const EdgeID jk = dout.getEdgeID(j, k);
                const EdgeID ik = dout.getEdgeID(i, k);
                outEdgeCount[ij] -= cnt;
                outEdgeCount[ik] -= cnt;
                outEdgeCount[jk] -= cnt;
            }
            candidateK = tri.getTriend(ij, 3, cntK);
            for (ui pos = 0; pos < cntK; ++pos) {
                const VertexID k = candidateK[pos];
                const EdgeID ki = dout.getEdgeID(k, i);
                const EdgeID kj = dout.getEdgeID(k, j);
                outEdgeCount[ij] -= cnt;
                outEdgeCount[ki] -= cnt;
                outEdgeCount[kj] -= cnt;
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            const VertexID j = inNbors[ij];
            const EdgeID ji = in2Out[ij];
            ui cntK = 0;
            VertexID *candidateK = tri.getTriend(ji, 2, cntK);
            const Count cnt = outOffset[i + 1] - outOffset[i];
            for (ui pos = 0; pos < cntK; ++pos) {
                const VertexID k = candidateK[pos];
                const EdgeID jk = dout.getEdgeID(j, k);
                const EdgeID ki = dout.getEdgeID(k, i);
                outEdgeCount[ji] -= cnt;
                outEdgeCount[jk] -= cnt;
                outEdgeCount[ki] -= cnt;
            }
        }
    }
    for (EdgeID e = 0; e < dout.getNumEdges(); ++e) {
        eTables[28][out2Un[e].first] = outEdgeCount[e];
        eTables[28][out2Un[e].second] = outEdgeCount[e];
    }

    delete[] wedgeCount;
    delete[] pathCount;
    delete[] keyPos;
    delete[] vertexTriCnt;
    delete[] outEdgeCount;
}

inline void EdgeOrbitWedge(const DataGraph &dun, std::vector<HashTable> &eTables, EdgeID *reverse) {
    const ui n = dun.getNumVertices();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    Count *wedgeCount = new Count[n]();
    Count *ttCount = new Count[n]();
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                const VertexID k = unNbors[jk];
                if (i == k) {
                    continue;
                }
                ++wedgeCount[k];
                const EdgeID ik = dun.getUndirectedEID(i, k);
                ttCount[k] += eTables[1][jk];
                if (ik != static_cast<EdgeID>(-1)) {
                    --ttCount[k];
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            const EdgeID ji = reverse[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                const VertexID k = unNbors[jk];
                if (i == k) {
                    continue;
                }
                eTables[30][ij] += (wedgeCount[k] - 1) * (dun.degree(k) - 2);
                eTables[31][jk] += (wedgeCount[k] - 1) * (dun.degree(k) - 2);
                eTables[42][ji] += choosec(wedgeCount[k] - 1, 2);
                eTables[43][ij] += ttCount[k];
                eTables[44][jk] += ttCount[k];
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            eTables[30][ij] -= eTables[9][reverse[ij]];
            eTables[31][ij] -= eTables[9][ij];
            eTables[43][ij] -= 2 * eTables[6][ij] + eTables[9][ij];
            eTables[44][ij] -= eTables[8][reverse[ij]] + eTables[9][reverse[ij]];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                const VertexID k = unNbors[jk];
                wedgeCount[k] = 0;
                ttCount[k] = 0;
            }
        }
    }
    delete[] wedgeCount;
    delete[] ttCount;
}

inline void EdgeOrbit6061(const DataGraph &dout, std::vector<HashTable> &eTables,
                         std::pair<EdgeID, EdgeID> *out2Un) {
    const ui n = dout.getNumVertices();
    VertexID *triends = new VertexID[n];
    VertexID *edgePosITriend = new VertexID[n];
    VertexID *edgePosJTriend = new VertexID[n];
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();

    for (VertexID i = 0; i < n; ++i) {
        for (VertexID posj = outOffset[i]; posj < outOffset[i + 1]; ++posj) {
            const VertexID j = outNbors[posj];
            const EdgeID edgePosIJ = posj;
            VertexID count = 0;
            for (VertexID posk = posj + 1; posk < outOffset[i + 1]; ++posk) {
                const VertexID k = outNbors[posk];
                const EdgeID edgePosJK = dout.getEdgeID(j, k);
                if (edgePosJK != static_cast<EdgeID>(-1)) {
                    triends[count] = k;
                    edgePosITriend[count] = posk;
                    edgePosJTriend[count] = edgePosJK;
                    ++count;
                }
            }
            for (VertexID posk = 0; posk < count; ++posk) {
                const VertexID k = triends[posk];
                const EdgeID edgePosIK = edgePosITriend[posk];
                const EdgeID edgePosJK = edgePosJTriend[posk];
                for (VertexID posell = posk + 1; posell < count; ++posell) {
                    const VertexID ell = triends[posell];
                    const EdgeID edgePosIL = edgePosITriend[posell];
                    const EdgeID edgePosJL = edgePosJTriend[posell];
                    const EdgeID edgePosKL = dout.getEdgeID(k, ell);
                    if (edgePosKL == static_cast<EdgeID>(-1)) {
                        continue;
                    }
                    const EdgeID ij = out2Un[edgePosIJ].first;
                    const EdgeID ji = out2Un[edgePosIJ].second;
                    const EdgeID ik = out2Un[edgePosIK].first;
                    const EdgeID ki = out2Un[edgePosIK].second;
                    const EdgeID il = out2Un[edgePosIL].first;
                    const EdgeID li = out2Un[edgePosIL].second;
                    const EdgeID jk = out2Un[edgePosJK].first;
                    const EdgeID kj = out2Un[edgePosJK].second;
                    const EdgeID jl = out2Un[edgePosJL].first;
                    const EdgeID lj = out2Un[edgePosJL].second;
                    const EdgeID kl = out2Un[edgePosKL].first;
                    const EdgeID lk = out2Un[edgePosKL].second;

                    eTables[60][ij] += eTables[1][kl] - 2;
                    eTables[60][ji] += eTables[1][kl] - 2;
                    eTables[60][ik] += eTables[1][jl] - 2;
                    eTables[60][ki] += eTables[1][jl] - 2;
                    eTables[60][il] += eTables[1][jk] - 2;
                    eTables[60][li] += eTables[1][jk] - 2;
                    eTables[60][jk] += eTables[1][il] - 2;
                    eTables[60][kj] += eTables[1][il] - 2;
                    eTables[60][jl] += eTables[1][ik] - 2;
                    eTables[60][lj] += eTables[1][ik] - 2;
                    eTables[60][kl] += eTables[1][ij] - 2;
                    eTables[60][lk] += eTables[1][ij] - 2;

                    eTables[61][ij] += eTables[1][jk] - 2;
                    eTables[61][ij] += eTables[1][jl] - 2;
                    eTables[61][ji] += eTables[1][ik] - 2;
                    eTables[61][ji] += eTables[1][il] - 2;
                    eTables[61][ik] += eTables[1][kj] - 2;
                    eTables[61][ik] += eTables[1][kl] - 2;
                    eTables[61][ki] += eTables[1][ij] - 2;
                    eTables[61][ki] += eTables[1][il] - 2;
                    eTables[61][il] += eTables[1][lj] - 2;
                    eTables[61][il] += eTables[1][lk] - 2;
                    eTables[61][li] += eTables[1][ij] - 2;
                    eTables[61][li] += eTables[1][ik] - 2;
                    eTables[61][jk] += eTables[1][ki] - 2;
                    eTables[61][jk] += eTables[1][kl] - 2;
                    eTables[61][kj] += eTables[1][ji] - 2;
                    eTables[61][kj] += eTables[1][jl] - 2;
                    eTables[61][jl] += eTables[1][li] - 2;
                    eTables[61][jl] += eTables[1][lk] - 2;
                    eTables[61][lj] += eTables[1][ji] - 2;
                    eTables[61][lj] += eTables[1][jk] - 2;
                    eTables[61][kl] += eTables[1][li] - 2;
                    eTables[61][kl] += eTables[1][lj] - 2;
                    eTables[61][lk] += eTables[1][ki] - 2;
                    eTables[61][lk] += eTables[1][kj] - 2;
                }
            }
        }
    }

    delete[] triends;
    delete[] edgePosITriend;
    delete[] edgePosJTriend;
}

inline void EdgeOrbitChordalWedge(const DataGraph &dun, const DataGraph &dout,
                                  std::vector<HashTable> &eTables, const Triangle &tri,
                                  EdgeID *unID, std::pair<EdgeID, EdgeID> *out2Un,
                                  EdgeID *reverse, EdgeID *un2Out) {
    const ui n = dun.getNumVertices();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    Count *wedgeCount = new Count[n]();
    Count *diamondCount = new Count[n]();
    Count *diamondCountCopy = new Count[n]();
    Count *diamondCountI = new Count[n]();
    ui *keyPos1 = new ui[n / 8 + 1];
    ui *keyPos2 = new ui[n / 8 + 1];
    ui keyPosSize1 = 0;
    ui keyPosSize2 = 0;

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                const VertexID k = unNbors[jk];
                if (k <= i) {
                    continue;
                }
                ++wedgeCount[k];
                if (keyPosSize1 < n / 8) {
                    keyPos1[keyPosSize1++] = k;
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            ui cntK = 0;
            VertexID *candidateK = tri.getTriend(unID[ij], 4, cntK);
            for (ui posK = 0; posK < cntK; ++posK) {
                const VertexID k = candidateK[posK];
                const EdgeID jk = dout.getEdgeID(j, k);
                const EdgeID ik = dun.getUndirectedEID(i, k);
                ui cntL = 0;
                VertexID *candidateL = tri.getTriend(jk, 4, cntL);
                const ui startPosL = firstPosGreaterThan(candidateL, 0, cntL, i);
                for (ui posL = startPosL; posL < cntL; ++posL) {
                    const VertexID l = candidateL[posL];
                    ++diamondCount[l];
                    diamondCountCopy[l] = diamondCount[l];
                    if (j < k) {
                        ++diamondCountI[l];
                        const EdgeID lj = dun.getUndirectedEID(l, j);
                        const EdgeID lk = dun.getUndirectedEID(l, k);
                        if (keyPosSize2 < n / 8) {
                            keyPos2[keyPosSize2++] = l;
                        }
                        eTables[57][ij] += wedgeCount[l] - 2;
                        eTables[57][ik] += wedgeCount[l] - 2;
                        eTables[57][lj] += wedgeCount[l] - 2;
                        eTables[57][lk] += wedgeCount[l] - 2;
                        eTables[58][out2Un[jk].first] += wedgeCount[l] - 2;
                        eTables[58][out2Un[jk].second] += wedgeCount[l] - 2;
                    }
                }
            }
            for (ui posK = 0; posK < cntK; ++posK) {
                const VertexID k = candidateK[posK];
                const EdgeID kj = dun.getUndirectedEID(k, j);
                const EdgeID ik = dun.getUndirectedEID(i, k);
                ui cntL = 0;
                VertexID *candidateL = tri.getTriend(un2Out[kj], 4, cntL);
                const ui startPosL = firstPosGreaterThan(candidateL, 0, cntL, i);
                for (ui posL = startPosL; posL < cntL; ++posL) {
                    const VertexID l = candidateL[posL];
                    const EdgeID lj = dun.getUndirectedEID(l, j);
                    const EdgeID kl = dun.getUndirectedEID(k, l);
                    eTables[63][ik] += diamondCountCopy[l] - 1;
                    eTables[63][reverse[ik]] += diamondCountCopy[l] - 1;
                    eTables[63][kl] += diamondCountCopy[l] - 1;
                    eTables[63][reverse[kl]] += diamondCountCopy[l] - 1;
                    eTables[64][kj] += diamondCountCopy[l] - 1;
                    eTables[64][ij] += choosec(diamondCount[l], 2);
                    eTables[64][lj] += choosec(diamondCount[l], 2);
                    diamondCount[l] = 0;
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                const VertexID k = unNbors[jk];
                if (k <= i) {
                    continue;
                }
                eTables[56][reverse[ij]] += diamondCountI[k];
                eTables[56][jk] += diamondCountI[k];
            }
        }
        if (keyPosSize1 == n / 8) {
            std::memset(wedgeCount, 0, sizeof(Count) * n);
        } else {
            for (ui pos = 0; pos < keyPosSize1; ++pos) {
                wedgeCount[keyPos1[pos]] = 0;
            }
        }
        if (keyPosSize2 == n / 8) {
            std::memset(diamondCountI, 0, sizeof(Count) * n);
        } else {
            for (ui pos = 0; pos < keyPosSize2; ++pos) {
                diamondCountI[keyPos2[pos]] = 0;
            }
        }
        keyPosSize1 = 0;
        keyPosSize2 = 0;
    }
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            eTables[63][ij] /= 2;
            eTables[64][ij] /= 2;
            eTables[56][ij] -= eTables[9][reverse[ij]];
        }
    }
    delete[] wedgeCount;
    delete[] diamondCount;
    delete[] diamondCountCopy;
    delete[] diamondCountI;
    delete[] keyPos1;
    delete[] keyPos2;
}

inline void EdgeOrbitAlmostFiveClique(const DataGraph &dun, const DataGraph &dout,
                                      std::vector<HashTable> &vTables, std::vector<HashTable> &eTables,
                                      const Triangle &tri, std::pair<EdgeID, EdgeID> *out2Un,
                                      EdgeID *reverse) {
    const ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    VertexID *candidateL = new VertexID[n];

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            const VertexID j = outNbors[ij];
            ui candCount = 0;
            VertexID *candidateK = tri.getTriend(ij, 3, candCount);
            for (ui pos = 0; pos < candCount; ++pos) {
                const VertexID k = candidateK[pos];
                const EdgeID ik = dout.getEdgeID(i, k);
                const EdgeID jk = dout.getEdgeID(j, k);
                ui cnt1 = 0;
                ui cnt2 = 0;
                ui fourClique = 0;
                VertexID *triangle1 = tri.getTriend(ik, 4, cnt1);
                VertexID *triangle2 = tri.getTriend(jk, 4, cnt2);
                ComputeCandidates(triangle1, cnt1, triangle2, cnt2, candidateL, fourClique);
                Count delta = choosec(fourClique, 2);
                eTables[66][out2Un[ij].first] += delta;
                eTables[66][out2Un[ij].second] += delta;
                eTables[66][out2Un[ik].first] += delta;
                eTables[66][out2Un[ik].second] += delta;
                eTables[66][out2Un[jk].first] += delta;
                eTables[66][out2Un[jk].second] += delta;
                for (ui pos2 = 0; pos2 < fourClique; ++pos2) {
                    const VertexID l = candidateL[pos2];
                    const EdgeID li = dun.getUndirectedEID(l, i);
                    const EdgeID lj = dun.getUndirectedEID(l, j);
                    const EdgeID lk = dun.getUndirectedEID(l, k);
                    eTables[65][li] += fourClique - 1;
                    eTables[65][lj] += fourClique - 1;
                    eTables[65][lk] += fourClique - 1;
                    if (l < i || l < j || l < k) {
                        continue;
                    }
                    delta = vTables[0][l] - 3;
                    eTables[50][out2Un[ij].first] += delta;
                    eTables[50][out2Un[ij].second] += delta;
                    eTables[50][out2Un[ik].first] += delta;
                    eTables[50][out2Un[ik].second] += delta;
                    eTables[50][out2Un[jk].first] += delta;
                    eTables[50][out2Un[jk].second] += delta;
                    delta = vTables[0][k] - 3;
                    eTables[50][out2Un[ij].first] += delta;
                    eTables[50][out2Un[ij].second] += delta;
                    eTables[50][li] += delta;
                    eTables[50][reverse[li]] += delta;
                    eTables[50][lj] += delta;
                    eTables[50][reverse[lj]] += delta;
                    delta = vTables[0][j] - 3;
                    eTables[50][out2Un[ik].first] += delta;
                    eTables[50][out2Un[ik].second] += delta;
                    eTables[50][li] += delta;
                    eTables[50][reverse[li]] += delta;
                    eTables[50][lk] += delta;
                    eTables[50][reverse[lk]] += delta;
                    delta = vTables[0][i] - 3;
                    eTables[50][out2Un[jk].first] += delta;
                    eTables[50][out2Un[jk].second] += delta;
                    eTables[50][lj] += delta;
                    eTables[50][reverse[lj]] += delta;
                    eTables[50][lk] += delta;
                    eTables[50][reverse[lk]] += delta;
                }
            }
        }
    }

    delete[] candidateL;
}

inline void EdgeOrbitFiveClique(const DataGraph &dout, std::vector<HashTable> &eTables,
                                std::pair<EdgeID, EdgeID> *out2Un) {
    const ui n = dout.getNumVertices();
    VertexID *triends = new VertexID[n];
    EdgeID *edgePosITriend = new EdgeID[n];
    EdgeID *edgePosJTriend = new EdgeID[n];
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();

    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i + 1]; ++posj) {
            const VertexID j = outNbors[posj];
            const EdgeID edgePosIJ = posj;
            VertexID count = 0;
            for (EdgeID posk = posj + 1; posk < outOffset[i + 1]; ++posk) {
                const VertexID k = outNbors[posk];
                const EdgeID edgePosJK = dout.getEdgeID(j, k);
                if (edgePosJK != static_cast<EdgeID>(-1)) {
                    triends[count] = k;
                    edgePosITriend[count] = posk;
                    edgePosJTriend[count] = edgePosJK;
                    ++count;
                }
            }
            for (EdgeID posk = 0; posk < count; ++posk) {
                const VertexID k = triends[posk];
                const EdgeID edgePosIK = edgePosITriend[posk];
                const EdgeID edgePosJK = edgePosJTriend[posk];
                for (VertexID posell = posk + 1; posell < count; ++posell) {
                    const VertexID ell = triends[posell];
                    const EdgeID edgePosIL = edgePosITriend[posell];
                    const EdgeID edgePosJL = edgePosJTriend[posell];
                    const EdgeID edgePosKL = dout.getEdgeID(k, ell);
                    if (edgePosKL == static_cast<EdgeID>(-1)) {
                        continue;
                    }
                    for (VertexID posm = posell + 1; posm < count; ++posm) {
                        const VertexID m = triends[posm];
                        const EdgeID edgePosIM = edgePosITriend[posm];
                        const EdgeID edgePosJM = edgePosJTriend[posm];
                        const EdgeID edgePosKM = dout.getEdgeID(k, m);
                        if (edgePosKM == static_cast<EdgeID>(-1)) {
                            continue;
                        }
                        const EdgeID edgePosLM = dout.getEdgeID(ell, m);
                        if (edgePosLM == static_cast<EdgeID>(-1)) {
                            continue;
                        }
                        ++eTables[67][out2Un[edgePosIJ].first];
                        ++eTables[67][out2Un[edgePosIJ].second];
                        ++eTables[67][out2Un[edgePosIK].first];
                        ++eTables[67][out2Un[edgePosIK].second];
                        ++eTables[67][out2Un[edgePosIL].first];
                        ++eTables[67][out2Un[edgePosIL].second];
                        ++eTables[67][out2Un[edgePosIM].first];
                        ++eTables[67][out2Un[edgePosIM].second];
                        ++eTables[67][out2Un[edgePosJK].first];
                        ++eTables[67][out2Un[edgePosJK].second];
                        ++eTables[67][out2Un[edgePosJL].first];
                        ++eTables[67][out2Un[edgePosJL].second];
                        ++eTables[67][out2Un[edgePosJM].first];
                        ++eTables[67][out2Un[edgePosJM].second];
                        ++eTables[67][out2Un[edgePosKL].first];
                        ++eTables[67][out2Un[edgePosKL].second];
                        ++eTables[67][out2Un[edgePosKM].first];
                        ++eTables[67][out2Un[edgePosKM].second];
                        ++eTables[67][out2Un[edgePosLM].first];
                        ++eTables[67][out2Un[edgePosLM].second];
                    }
                }
            }
        }
    }

    delete[] triends;
    delete[] edgePosITriend;
    delete[] edgePosJTriend;
}

} // namespace detail

inline EdgeOrbitStore ComputeQueryEdgeOrbitStore(const Query &query) {
    const DataGraph dun = DataGraph::FromGraph(query);
    const DataGraph din = constructDirectedDataGraph(dun, false);
    const DataGraph dout = constructDirectedDataGraph(dun, true);

    const ui n = dun.getNumVertices();
    const ui m = dun.getNumEdges();
    detail::Triangle triangle;
    triangle.EnumTriangle(din, dout);

    EdgeID *outID = buildInID2OutID(din, dout);
    EdgeID *unID = buildUnID2OutID(dun, dout);
    std::pair<EdgeID, EdgeID> *out2Un = buildOutID2UnID(dout, dun);
    EdgeID *reverseID = buildReverseUnID(dun);

    std::vector<HashTable> vTables = detail::AllocateHashTables(kVertexOrbitCount, n);
    std::vector<HashTable> eTables = detail::AllocateHashTables(kEdgeOrbitCount, m);

    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    for (VertexID i = 0; i < n; ++i) {
        const Count degree = unOffset[i + 1] - unOffset[i];
        vTables[0][i] = degree;
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            const VertexID j = unNbors[ij];
            const Count degJ = unOffset[j + 1] - unOffset[j];
            vTables[1][i] += degJ - 1;
            eTables[0][ij] += degJ - 1;
            ui cnt = 0;
            VertexID *triend = triangle.getTriend(unID[ij], 4, cnt);
            const ui startPos = firstPosGreaterThan(triend, 0, cnt, j);
            vTables[3][i] += cnt - startPos;
            eTables[1][ij] = cnt;
            eTables[1][reverseID[ij]] = cnt;
        }
        vTables[2][i] = choosec(degree, 2);
    }

    detail::EdgeOrbitOtherFourOrbit(dun, dout, vTables, eTables, out2Un, reverseID);
    detail::EdgeOrbitFourCycle(dun, din, dout, vTables, eTables, outID, out2Un);
    detail::EdgeOrbitFourClique(dun, dout, vTables, eTables, out2Un);
    detail::EdgeOrbitFiveTree(dun, vTables, eTables, reverseID);
    detail::EdgeOrbitTriangleFiveOrbits(dun, dout, vTables, eTables, out2Un, reverseID);
    detail::EdgeOrbitFiveCycle(dun, din, dout, eTables, triangle, outID, out2Un);
    detail::EdgeOrbitWedge(dun, eTables, reverseID);
    detail::EdgeOrbit6061(dout, eTables, out2Un);
    detail::EdgeOrbitChordalWedge(dun, dout, eTables, triangle, unID, out2Un, reverseID, unID);
    detail::EdgeOrbitAlmostFiveClique(dun, dout, vTables, eTables, triangle, out2Un, reverseID);
    detail::EdgeOrbitFiveClique(dout, eTables, out2Un);

    EdgeOrbitStore store;
    store.counts.resize(m);
    for (EdgeID edge = 0; edge < m; ++edge) {
        store.counts[edge].fill(0);
        for (ui orbit = 0; orbit < kEdgeOrbitCount; ++orbit) {
            store.counts[edge][orbit] = eTables[orbit][edge];
        }
    }
    detail::ReleaseHashTables(vTables);
    detail::ReleaseHashTables(eTables);
    detail::ReleaseTriangleMemory(triangle);
    delete[] outID;
    delete[] unID;
    delete[] out2Un;
    delete[] reverseID;

    return store;
}


inline void ReadGlobalCounts(std::istream& input, const std::string& path) {
    std::uint64_t count = 0;
    input.read(reinterpret_cast<char*>(&count), sizeof(count));
    if (!input) throw std::runtime_error("cannot read global-count trailer: " + path);
    for (std::uint64_t i = 0; i < count; ++i) {
        std::uint64_t canon = 0;
        Count value = 0;
        input.read(reinterpret_cast<char*>(&canon), sizeof(canon));
        input.read(reinterpret_cast<char*>(&value), sizeof(value));
        if (!input || !g_GlobalCountMap.emplace(canon, value).second) {
            throw std::runtime_error("invalid global-count entry in: " + path);
        }
    }
}

inline EdgeOrbitStore LoadEdgeOrbitStore(const std::string& path, bool counts_only,
                                        EdgeID expected_edges) {
    g_GlobalCountMap.clear();
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open EOC file: " + path);

    char magic[8]{};
    input.read(magic, sizeof(magic));
    if (!input || std::memcmp(magic, kEdgeOrbitBinaryMagic, sizeof(magic)) != 0) {
        throw std::runtime_error("invalid EOC file: " + path);
    }
    EdgeID edge_count = 0;
    ui orbit_count = 0;
    input.read(reinterpret_cast<char*>(&edge_count), sizeof(edge_count));
    input.read(reinterpret_cast<char*>(&orbit_count), sizeof(orbit_count));
    if (!input || orbit_count != kEdgeOrbitCount) {
        throw std::runtime_error("invalid orbit count in EOC file: " + path);
    }

    EdgeOrbitStore store;
    if (edge_count != expected_edges) {
        throw std::runtime_error("EOC edge count does not match the data graph: " + path);
    }
    if (counts_only) {
        const std::streamoff row_bytes = sizeof(EdgeID) + sizeof(Count) * kEdgeOrbitCount;
        input.seekg(row_bytes * edge_count, std::ios::cur);
    } else {
        store.counts.resize(edge_count);
        for (EdgeID expected = 0; expected < edge_count; ++expected) {
            EdgeID edge = 0;
            input.read(reinterpret_cast<char*>(&edge), sizeof(edge));
            if (!input || edge != expected) throw std::runtime_error("invalid edge row in EOC file: " + path);
            input.read(reinterpret_cast<char*>(store.counts[edge].data()),
                       sizeof(Count) * kEdgeOrbitCount);
            if (!input) throw std::runtime_error("truncated EOC file: " + path);
        }
    }

    char trailer[8]{};
    input.read(trailer, sizeof(trailer));
    if (input && std::memcmp(trailer, "EOCGLB01", 8) == 0) {
        throw std::runtime_error("legacy global counts: regenerate the EOC file with eoc_preprocess");
    }
    if (!input || std::memcmp(trailer, kGlobalCountTrailerMagic, sizeof(trailer)) != 0) {
        throw std::runtime_error("EOC file has no global-count trailer: " + path);
    }
    ReadGlobalCounts(input, path);
    return store;
}

inline PreparedEdgeDominanceReq PrepareEdgeDominanceReq(const DenseEdgeOrbitCount& query_counts) {
    PreparedEdgeDominanceReq requirement;
    for (std::uint16_t orbit = 0; orbit < kEdgeOrbitCount; ++orbit) {
        if (query_counts[orbit] != 0) {
            requirement.positions.push_back(orbit);
            requirement.minValues.push_back(query_counts[orbit]);
        }
    }
    return requirement;
}

struct PreparedOrbitResources {
    EdgeOrbitStore edgeOrbit;
};

inline void ReleaseOrbitResources(PreparedOrbitResources& resources) {
    resources.edgeOrbit = EdgeOrbitStore{};
#ifdef __GLIBC__
    malloc_trim(0);
#endif
}

struct QueryOrbitResources {
    EdgeOrbitStore edgeOrbit;
    std::vector<EdgeID> reverseEdgeId;
    std::vector<PreparedEdgeDominanceReq> edgeDominanceReqs;
};

inline std::vector<EdgeID> BuildReverseEdgeId(const DataGraph& graph) {
    std::vector<EdgeID> reverse(graph.getNumEdges());
    const EdgeID* offsets = graph.getOffsets();
    const VertexID* neighbors = graph.getNbors();
    for (VertexID u = 0; u < graph.getNumVertices(); ++u) {
        for (EdgeID edge = offsets[u]; edge < offsets[u + 1]; ++edge) {
            reverse[edge] = static_cast<EdgeID>(graph.getUndirectedEID(neighbors[edge], u));
        }
    }
    return reverse;
}

inline bool CoversNLF(const Graph& data, VertexID v, const Graph& query, VertexID u) {
    const auto& available = *data.getVertexNLF(v);
    for (const auto& [label, required] : *query.getVertexNLF(u)) {
        const auto found = available.find(label);
        if (found == available.end() || found->second < required) return false;
    }
    return true;
}

inline void InitializeCandidatesByNLF(const Graph& data, const Query& query,
                                      VertexID query_vertex, CandidateParam& candidates) {
    const LabelID label = query.getVertexLabel(query_vertex);
    const ui degree = query.getVertexDegree(query_vertex);
    bool* exists = candidates.candidates_exsist[query_vertex];
    std::memset(exists, 0, sizeof(bool) * data.getVertexCnt());
    candidates.candidates_count[query_vertex] = 0;

    ui data_vertex_count = 0;
    const VertexID* data_vertices = data.getVertexByLabel(label, data_vertex_count);
    for (ui i = 0; i < data_vertex_count; ++i) {
        const VertexID data_vertex = data_vertices[i];
        if (data.getVertexDegree(data_vertex) < degree) continue;
        if (CoversNLF(data, data_vertex, query, query_vertex)) {
            candidates.candidates[query_vertex][candidates.candidates_count[query_vertex]++] = data_vertex;
            exists[data_vertex] = true;
        }
    }
}

struct EdgeOrbitPassBits {
    std::vector<std::uint64_t> bits;
    std::size_t wordsPerDataEdge{0};
    std::size_t queryEdgeCount{0};
};

inline bool TestEdgeOrbitPassBit(const EdgeOrbitPassBits& pass_bits,
                                 EdgeID data_edge, EdgeID query_edge) {
    const std::size_t word = static_cast<std::size_t>(query_edge) >> 6;
    const std::size_t bit = static_cast<std::size_t>(query_edge) & 63ULL;
    const std::size_t index = static_cast<std::size_t>(data_edge) * pass_bits.wordsPerDataEdge + word;
    return (pass_bits.bits[index] & (std::uint64_t{1} << bit)) != 0;
}

inline std::vector<EdgeID> CollectCandidateSpaceDirectedDataEdges(
    const Query& query, const CandidateParam& candidates, const DataGraph& data_graph,
    const std::vector<EdgeID>& reverse_edge) {
    const ui data_vertex_count = data_graph.getNumVertices();
    const EdgeID* offsets = data_graph.getOffsets();
    const VertexID* neighbors = data_graph.getNbors();
    std::vector<ui> stamp(data_vertex_count, 0);
    ui current_stamp = 0;
    std::vector<std::uint8_t> selected(data_graph.getNumEdges(), 0);
    std::vector<EdgeID> result;

    auto select = [&](EdgeID edge) {
        if (!selected[edge]) {
            selected[edge] = 1;
            result.push_back(edge);
        }
    };
    for (VertexID u = 0; u < query.getVertexCnt(); ++u) {
        ui neighbor_count = 0;
        const VertexID* query_neighbors = query.getNeb(u, neighbor_count);
        for (ui i = 0; i < neighbor_count; ++i) {
            const VertexID neighbor = query_neighbors[i];
            if (u >= neighbor) continue;
            VertexID mark = u;
            VertexID scan = neighbor;
            if (candidates.candidates_count[mark] > candidates.candidates_count[scan]) {
                std::swap(mark, scan);
            }
            if (++current_stamp == 0) {
                std::fill(stamp.begin(), stamp.end(), 0);
                current_stamp = 1;
            }
            for (ui j = 0; j < candidates.candidates_count[mark]; ++j) {
                stamp[candidates.candidates[mark][j]] = current_stamp;
            }
            for (ui j = 0; j < candidates.candidates_count[scan]; ++j) {
                const VertexID source = candidates.candidates[scan][j];
                for (EdgeID edge = offsets[source]; edge < offsets[source + 1]; ++edge) {
                    if (stamp[neighbors[edge]] == current_stamp) {
                        select(edge);
                        select(reverse_edge[edge]);
                    }
                }
            }
        }
    }
    return result;
}

inline EdgeOrbitPassBits BuildEdgeOrbitPassBits(
    const EdgeOrbitStore& data_store, const QueryOrbitResources& query_resources,
    const std::vector<EdgeID>* edges_to_scan) {
    struct Requirement { Count count; EdgeID query_edge; };
    struct FailureMask { Count count; std::vector<std::uint64_t> mask; };

    EdgeOrbitPassBits result;
    result.queryEdgeCount = query_resources.edgeDominanceReqs.size();
    result.wordsPerDataEdge = (result.queryEdgeCount + 63) / 64;
    result.bits.assign(data_store.counts.size() * result.wordsPerDataEdge, ~std::uint64_t{0});
    if (result.wordsPerDataEdge == 0) return result;

    const std::size_t remainder = result.queryEdgeCount & 63ULL;
    if (remainder != 0) {
        const std::uint64_t mask = (std::uint64_t{1} << remainder) - 1;
        for (std::size_t edge = 0; edge < data_store.counts.size(); ++edge) {
            result.bits[edge * result.wordsPerDataEdge + result.wordsPerDataEdge - 1] &= mask;
        }
    }

    std::array<std::vector<Requirement>, kEdgeOrbitCount> rows;
    for (EdgeID query_edge = 0; query_edge < query_resources.edgeDominanceReqs.size(); ++query_edge) {
        const auto& requirement = query_resources.edgeDominanceReqs[query_edge];
        for (std::size_t i = 0; i < requirement.positions.size(); ++i) {
            rows[requirement.positions[i]].push_back({requirement.minValues[i], query_edge});
        }
    }
    std::array<std::vector<FailureMask>, kEdgeOrbitCount> failure_masks;
    for (std::uint16_t orbit = 0; orbit < kEdgeOrbitCount; ++orbit) {
        auto& row = rows[orbit];
        std::sort(row.begin(), row.end(), [](const Requirement& left, const Requirement& right) {
            return left.count != right.count ? left.count > right.count
                                             : left.query_edge < right.query_edge;
        });
        std::vector<std::uint64_t> prefix(result.wordsPerDataEdge, 0);
        for (std::size_t begin = 0; begin < row.size();) {
            const Count count = row[begin].count;
            std::size_t end = begin;
            while (end < row.size() && row[end].count == count) {
                prefix[row[end].query_edge >> 6] |= std::uint64_t{1} << (row[end].query_edge & 63U);
                ++end;
            }
            failure_masks[orbit].push_back({count, prefix});
            begin = end;
        }
    }

    auto apply = [&](EdgeID data_edge) {
        const std::size_t base = static_cast<std::size_t>(data_edge) * result.wordsPerDataEdge;
        const auto& counts = data_store.counts[data_edge];
        for (std::uint16_t orbit = 0; orbit < kEdgeOrbitCount; ++orbit) {
            const FailureMask* failed = nullptr;
            for (const FailureMask& candidate : failure_masks[orbit]) {
                if (candidate.count <= counts[orbit]) break;
                failed = &candidate;
            }
            if (failed != nullptr) {
                for (std::size_t word = 0; word < result.wordsPerDataEdge; ++word) {
                    result.bits[base + word] &= ~failed->mask[word];
                }
            }
        }
    };
    if (edges_to_scan != nullptr) {
        for (EdgeID edge : *edges_to_scan) apply(edge);
    } else {
        for (EdgeID edge = 0; edge < data_store.counts.size(); ++edge) apply(edge);
    }
    return result;
}

inline bool FilterCandidatesByEdgeSupport(
    const Graph& data, const Query& query, CandidateParam& candidates,
    const QueryOrbitResources& query_resources, const DataGraph& data_graph,
    const std::vector<EdgeID>& reverse_data_edge, const EdgeOrbitPassBits& pass_bits) {
    const DataGraph query_graph = DataGraph::FromGraph(query);
    const EdgeID* data_offsets = data_graph.getOffsets();
    const VertexID* data_neighbors = data_graph.getNbors();
    const EdgeID* query_offsets = query_graph.getOffsets();
    const VertexID* query_neighbors = query_graph.getNbors();
    bool valid = true;

    for (VertexID u = 0; u < query.getVertexCnt(); ++u) {
        bool* source_exists = candidates.candidates_exsist[u];
        ui write = 0;
        const ui before = candidates.candidates_count[u];
        for (ui i = 0; i < before; ++i) {
            const VertexID source = candidates.candidates[u][i];
            bool all_supported = true;
            for (EdgeID query_edge = query_offsets[u]; query_edge < query_offsets[u + 1]; ++query_edge) {
                const VertexID query_neighbor = query_neighbors[query_edge];
                const bool* target_exists = candidates.candidates_exsist[query_neighbor];
                bool supported = false;
                for (EdgeID data_edge = data_offsets[source]; data_edge < data_offsets[source + 1]; ++data_edge) {
                    const VertexID target = data_neighbors[data_edge];
                    if (target_exists[target] &&
                        TestEdgeOrbitPassBit(pass_bits, data_edge, query_edge) &&
                        TestEdgeOrbitPassBit(pass_bits, reverse_data_edge[data_edge],
                                             query_resources.reverseEdgeId[query_edge])) {
                        supported = true;
                        break;
                    }
                }
                if (!supported) {
                    all_supported = false;
                    break;
                }
            }
            if (all_supported) candidates.candidates[u][write++] = source;
            else source_exists[source] = false;
        }
        candidates.candidates_count[u] = write;
        valid = valid && write != 0;
    }
    (void)data;
    return valid;
}

inline bool FilterOrbitBitsetPreparedReleaseEOC(
    const Graph& data, const Query& query, CandidateParam& candidates,
    PreparedOrbitResources& data_resources, const QueryOrbitResources& query_resources,
    const std::vector<EdgeID>& reverse_data_edge, const DataGraph* prepared_data_graph,
    EdgeOrbitPassBits* output_pass_bits) {
    const DataGraph local_data_graph = prepared_data_graph == nullptr ? DataGraph::FromGraph(data) : DataGraph{};
    const DataGraph& data_graph = prepared_data_graph == nullptr ? local_data_graph : *prepared_data_graph;
    if (data_resources.edgeOrbit.counts.size() != data_graph.getNumEdges()) {
        throw std::runtime_error("EOC file does not match data graph");
    }
    for (VertexID u = 0; u < query.getVertexCnt(); ++u) {
        InitializeCandidatesByNLF(data, query, u, candidates);
    }

    std::vector<EdgeID> candidate_edges;
    const std::vector<EdgeID>* scanned_edges = nullptr;
    if (data.getLabelCnt() > 1) {
        candidate_edges = CollectCandidateSpaceDirectedDataEdges(
            query, candidates, data_graph, reverse_data_edge);
        scanned_edges = &candidate_edges;
    }
    EdgeOrbitPassBits pass_bits = BuildEdgeOrbitPassBits(
        data_resources.edgeOrbit, query_resources, scanned_edges);
    ReleaseOrbitResources(data_resources);
    const bool valid = FilterCandidatesByEdgeSupport(
        data, query, candidates, query_resources, data_graph, reverse_data_edge, pass_bits);
    if (output_pass_bits != nullptr) *output_pass_bits = std::move(pass_bits);
    return valid;
}

inline void ClearCandidateEdgeMatrix(CandidateParam& candidates, ui query_vertex_count) {
    for (VertexID u = 0; u < query_vertex_count; ++u) {
        for (VertexID v = 0; v < query_vertex_count; ++v) {
            delete candidates.edge_matrix[u][v];
            candidates.edge_matrix[u][v] = nullptr;
        }
    }
}

inline EdgeID FindDirectedQueryEdgeId(const DataGraph& query_graph,
                                      VertexID source, VertexID target) {
    const EdgeID* offsets = query_graph.getOffsets();
    const VertexID* neighbors = query_graph.getNbors();
    for (EdgeID edge = offsets[source]; edge < offsets[source + 1]; ++edge) {
        if (neighbors[edge] == target) return edge;
    }
    throw std::runtime_error("query edge is missing");
}

inline void BuildCandidateEdges(
    const Graph& data, const Query& query, CandidateParam& candidates,
    const DataGraph& data_graph, const EdgeOrbitPassBits* pass_bits = nullptr) {
    const ui query_vertex_count = query.getVertexCnt();
    for (VertexID u = 0; u < query_vertex_count; ++u) {
        std::sort(candidates.candidates[u],
                  candidates.candidates[u] + candidates.candidates_count[u]);
        std::memset(candidates.candidates_exsist[u], 0, sizeof(bool) * data.getVertexCnt());
        for (ui i = 0; i < candidates.candidates_count[u]; ++i) {
            candidates.candidates_exsist[u][candidates.candidates[u][i]] = true;
        }
    }
    ClearCandidateEdgeMatrix(candidates, query_vertex_count);
    const DataGraph query_graph = DataGraph::FromGraph(query);
    if (pass_bits && pass_bits->queryEdgeCount != query_graph.getNumEdges()) {
        throw std::runtime_error("query EOC resources do not match query graph");
    }

    const EdgeID* data_offsets = data_graph.getOffsets();
    const VertexID* data_neighbors = data_graph.getNbors();
    std::vector<ui> target_index(data.getVertexCnt(), 0);
    std::vector<VertexID> touched;
    std::vector<ui> local_edges;

    for (VertexID u = 0; u < query_vertex_count; ++u) {
        ui neighbor_count = 0;
        const VertexID* query_neighbors = query.getNeb(u, neighbor_count);
        for (ui i = 0; i < neighbor_count; ++i) {
            const VertexID query_neighbor = query_neighbors[i];
            const EdgeID query_edge = FindDirectedQueryEdgeId(query_graph, u, query_neighbor);
            touched.clear();
            for (ui j = 0; j < candidates.candidates_count[query_neighbor]; ++j) {
                const VertexID target = candidates.candidates[query_neighbor][j];
                target_index[target] = j + 1;
                touched.push_back(target);
            }

            auto* edge = new Edges;
            edge->_v_cnt = candidates.candidates_count[u];
            edge->_offset = new ui[static_cast<std::size_t>(edge->_v_cnt) + 1];
            local_edges.clear();
            ui maximum_degree = 0;
            for (ui source_index = 0; source_index < edge->_v_cnt; ++source_index) {
                edge->_offset[source_index] = local_edges.size();
                const VertexID source = candidates.candidates[u][source_index];
                ui degree = 0;
                for (EdgeID data_edge = data_offsets[source]; data_edge < data_offsets[source + 1]; ++data_edge) {
                    const ui index = target_index[data_neighbors[data_edge]];
                    if (index != 0 && (!pass_bits || TestEdgeOrbitPassBit(*pass_bits, data_edge, query_edge))) {
                        local_edges.push_back(index - 1);
                        ++degree;
                    }
                }
                maximum_degree = std::max(maximum_degree, degree);
            }
            edge->_offset[edge->_v_cnt] = local_edges.size();
            edge->_e_cnt = local_edges.size();
            edge->_max_degree = maximum_degree;
            edge->_edge = new ui[edge->_e_cnt];
            std::copy(local_edges.begin(), local_edges.end(), edge->_edge);
            candidates.edge_matrix[u][query_neighbor] = edge;
            for (VertexID target : touched) target_index[target] = 0;
        }
    }
}

inline QueryOrbitResources PrepareQueryOrbitResources(const Query& query) {
    QueryOrbitResources resources;
    const DataGraph query_graph = DataGraph::FromGraph(query);
    resources.edgeOrbit = ComputeQueryEdgeOrbitStore(query);
    resources.reverseEdgeId = BuildReverseEdgeId(query_graph);
    resources.edgeDominanceReqs.resize(query_graph.getNumEdges());
    for (EdgeID edge = 0; edge < query_graph.getNumEdges(); ++edge) {
        resources.edgeDominanceReqs[edge] = PrepareEdgeDominanceReq(resources.edgeOrbit.counts[edge]);
    }
    return resources;
}

} // namespace orbit
