// Exact edge orbit counting for graphlets with up to five vertices.

#include "eoc_support.h"

#include <array>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

bool saveEdgeOrbitCountsBinary(const std::string &resultPath, const std::vector<HashTable> &eTables, EdgeID numEdges) {
    std::ofstream outFile(resultPath, std::ios::binary);
    if (!outFile.is_open()) {
        std::cerr << "Error: Cannot open file " << resultPath << " for writing" << std::endl;
        return false;
    }

    const char magic[8] = {'5', 'E', 'O', 'C', 'B', 'I', 'N', '1'};
    const ui orbitCount = static_cast<ui>(eTables.size());
    outFile.write(magic, sizeof(magic));
    outFile.write(reinterpret_cast<const char *>(&numEdges), sizeof(numEdges));
    outFile.write(reinterpret_cast<const char *>(&orbitCount), sizeof(orbitCount));

    for (EdgeID edge = 0; edge < numEdges; ++edge) {
        outFile.write(reinterpret_cast<const char *>(&edge), sizeof(edge));
        for (ui orbit = 0; orbit < orbitCount; ++orbit) {
            outFile.write(reinterpret_cast<const char *>(&eTables[orbit][edge]), sizeof(Count));
        }
    }

    return true;
}



struct GlobalPatternSource {
    ui orbit;
    int mapping_factor;
    CanonType canon;
};

constexpr std::array<GlobalPatternSource, 29> kGlobalPatternSources{{
    {0, 1, 58}, {1, 1, 63}, {2, 1, 3426}, {4, 2, 3876},
    {5, 1, 3435}, {6, 2, 4020}, {9, 1, 4086}, {11, 2, 4095},
    {12, 1, 416900}, {14, 2, 771208}, {17, 6, 1017992},
    {18, 1, 973956}, {21, 2, 969873}, {25, 2, 1035400},
    {28, 1, 829779}, {29, 2, 486600}, {32, 2, 1043656},
    {36, 2, 1035417}, {38, 2, 913000}, {42, 2, 490700},
    {43, 1, 973973}, {47, 2, 1047756}, {49, 6, 1044200},
    {52, 1, 1043914}, {56, 2, 978387}, {59, 2, 1048300},
    {63, 1, 1043931}, {65, 2, 1048558}, {67, 6, 1048575}
}};

bool appendGlobalPatternCounts(const std::string& result_path,
                               const std::vector<HashTable>& edge_orbits,
                               EdgeID edge_count) {
    std::map<CanonType, Count> global_counts;
    for (const GlobalPatternSource& source : kGlobalPatternSources) {
        __int128 sum = 0;
        for (EdgeID edge = 0; edge < edge_count; ++edge) {
            sum += edge_orbits[source.orbit][edge];
        }
        sum *= source.mapping_factor;
        if (sum < std::numeric_limits<Count>::min() ||
            sum > std::numeric_limits<Count>::max()) {
            throw std::overflow_error("global mapping count exceeds 64 bits");
        }
        global_counts[source.canon] = static_cast<Count>(sum);
    }

    std::ofstream output(result_path, std::ios::binary | std::ios::app);
    if (!output) return false;
    constexpr std::array<char, 8> magic{{'E', 'O', 'C', 'G', 'L', 'B', '0', '2'}};
    output.write(magic.data(), static_cast<std::streamsize>(magic.size()));
    const std::uint64_t entry_count = global_counts.size();
    output.write(reinterpret_cast<const char*>(&entry_count), sizeof(entry_count));
    for (const auto& [canon, count] : global_counts) {
        output.write(reinterpret_cast<const char*>(&canon), sizeof(canon));
        output.write(reinterpret_cast<const char*>(&count), sizeof(count));
    }
    return static_cast<bool>(output);
}

}

void fourCycle(const DataGraph &dun, const DataGraph &din, const DataGraph &dout, std::vector<HashTable> &vTables,
               std::vector<HashTable> &eTables, EdgeID *outID, std::pair<EdgeID, EdgeID> *out2Un) {
    ui n = dun.getNumVertices();
    const EdgeID *inOffset = din.getOffsets();
    const VertexID *inNbors = din.getNbors();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    HashTable wedgeCount = new Count[n];
    memset(wedgeCount, 0, sizeof(Count) * n);
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (k >= i) continue;
                ++wedgeCount[k];
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                VertexID k = inNbors[jk];
                ++wedgeCount[k];
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            EdgeID ji = outID[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (k >= i) continue;
                // i <- j -> k
                vTables[8][j] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[ji].first] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[ji].second] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[jk].first] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[jk].second] += std::max((Count)0, wedgeCount[k] - 1);
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                VertexID k = inNbors[jk];
                EdgeID kj = outID[jk];
                // i <- j <- k
                vTables[8][j] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[ji].first] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[ji].second] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[kj].first] += std::max((Count)0, wedgeCount[k] - 1);
                eTables[5][out2Un[kj].second] += std::max((Count)0, wedgeCount[k] - 1);
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (k >= i) continue;
                // i <- j -> k
                vTables[8][i] += choosec(wedgeCount[k], 2);
                vTables[8][k] += choosec(wedgeCount[k], 2);
                wedgeCount[k] = 0;
            }
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                VertexID k = inNbors[jk];
                // i <- j <- k
                vTables[8][i] += choosec(wedgeCount[k], 2);
                vTables[8][k] += choosec(wedgeCount[k], 2);
                wedgeCount[k] = 0;
            }
        }
    }

    delete[] wedgeCount;
}

void otherFourOrbit(const DataGraph &dun, const DataGraph &dout, std::vector<HashTable> &vTables,
                    std::vector<HashTable> &eTables, std::pair<EdgeID, EdgeID> *out2Un, EdgeID *reverseID) {
    ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbrs = dun.getNbors();
    for (VertexID i = 0; i < n; ++i) {
        vTables[5][i] = vTables[1][i] * (vTables[0][i] - 1) - 2 * vTables[3][i];
        vTables[7][i] = choosec(vTables[0][i], 3);
        vTables[11][i] = vTables[3][i] * (vTables[0][i] - 2);
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            for (EdgeID ik = ij + 1; ik < outOffset[i + 1]; ++ik) {
                VertexID k = outNbors[ik];
                int jk = dout.getEdgeID(j, k);
                if (jk != -1) {
                    vTables[12][i] += eTables[1][out2Un[jk].first] - 1;
                    vTables[12][j] += eTables[1][out2Un[ik].first] - 1;
                    vTables[12][k] += eTables[1][out2Un[ij].first] - 1;
                    eTables[7][out2Un[ij].first] += vTables[0][k]-2;
                    eTables[7][out2Un[ij].second] += vTables[0][k]-2;
                    eTables[7][out2Un[ik].first] += vTables[0][j]-2;
                    eTables[7][out2Un[ik].second] += vTables[0][j]-2;
                    eTables[7][out2Un[jk].first] += vTables[0][i]-2;
                    eTables[7][out2Un[jk].second] += vTables[0][i]-2;
                    eTables[9][out2Un[ij].second] += eTables[1][out2Un[ik].first] - 1;
                    eTables[9][out2Un[ij].first] += eTables[1][out2Un[jk].first] - 1;
                    eTables[9][out2Un[ik].second] += eTables[1][out2Un[ij].first] - 1;
                    eTables[9][out2Un[ik].first] += eTables[1][out2Un[jk].first] - 1;
                    eTables[9][out2Un[jk].second] += eTables[1][out2Un[ij].first] - 1;
                    eTables[9][out2Un[jk].first] += eTables[1][out2Un[ik].first] - 1;
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i+1]; ++ij) {
            VertexID j = unNbrs[ij];
            vTables[9][i] += vTables[3][j] - eTables[1][ij];
            vTables[10][i] += eTables[1][ij] * (vTables[0][j] - 2);
            vTables[13][i] += choosec(eTables[1][ij], 2);
            ui degJ = vTables[0][j];
            vTables[4][i] += vTables[1][j];
            vTables[6][i] += choosec(degJ - 1, 2);
            EdgeID ji = reverseID[ij];
            eTables[2][ij] = vTables[1][j] - eTables[0][ji] - eTables[1][ij];
            eTables[3][ij] = (vTables[0][i] - 1) * (vTables[0][j] - 1) - eTables[1][ij];
            eTables[4][ij] = choosec(degJ - 1, 2);
            eTables[6][ij] = vTables[3][j] - eTables[1][ij];
            eTables[8][ij] = eTables[1][ij] * (vTables[0][j] - 2);
            eTables[10][ij] = choosec(eTables[1][ij], 2);;
        }
        vTables[4][i] -= 2 * vTables[2][i] + 2 * vTables[3][i];
    }
}

void fourCliqueOrbit(const DataGraph &dun, const DataGraph &dout, std::vector<HashTable> &vTables,
                     std::vector<HashTable> &eTables, std::pair<EdgeID, EdgeID> *out2Un) {
    ui n = dun.getNumVertices();
    VertexID *triends = new VertexID[n]; // array to store triangle ends
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    EdgeID *edge_pos_i_triend = new EdgeID[n]; // array to store triangle ends
    EdgeID *edge_pos_j_triend = new EdgeID[n]; // array to store triangle ends
    EdgeID edge_pos_ij, edge_pos_ik, edge_pos_il, edge_pos_jk, edge_pos_jl, edge_pos_kl;

    for (VertexID i = 0; i < n; ++i) // loop over vertices
    {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i+1]; ++posj) // loop over out-neighbors of i
        {
            VertexID j = outNbors[posj]; // j is current out-neighbor
            edge_pos_ij = posj;

            VertexID count = 0;
            for (EdgeID posk = posj+1; posk < outOffset[i+1]; ++posk) // loop over another out-neighbor of i, that is "ahead" of j in list of out-neighbors
            {
                VertexID k = outNbors[posk]; // k is next out-neighbor
                edge_pos_jk = dout.getEdgeID(j, k);
                if (edge_pos_jk != static_cast<EdgeID>(-1)) // check if edge (j,k) is present
                {
                    triends[count] = k;  // so (i,j,k) form a triangle. we store the fact that k forms a triangle with edge (i,j) in digraph gout
                    edge_pos_i_triend[count] = posk;
                    edge_pos_j_triend[count] = edge_pos_jk;

                    ++count;
                }
            }
            for (EdgeID posk = 0; posk < count; ++posk) // loop over all pairs of triangles formed by (i,j)
            {
                VertexID k = triends[posk]; // k is vertex as index posk in triends
                edge_pos_ik = edge_pos_i_triend[posk];
                edge_pos_jk = edge_pos_j_triend[posk];
                for (VertexID posell = posk+1; posell < count; ++posell)
                {
                    VertexID ell = triends[posell];

                    edge_pos_il = edge_pos_i_triend[posell];
                    edge_pos_jl = edge_pos_j_triend[posell];
                    edge_pos_kl = dout.getEdgeID(k, ell);
                    if (edge_pos_kl != static_cast<EdgeID>(-1)) // (k,ell) is an end, thus (i,j,k,ell) form a 4-clique
                    {
                        vTables[14][i]++;
                        vTables[14][j]++;
                        vTables[14][k]++;
                        vTables[14][ell]++;
                        eTables[11][out2Un[edge_pos_ij].first]++;
                        eTables[11][out2Un[edge_pos_ij].second]++;
                        eTables[11][out2Un[edge_pos_ik].first]++;
                        eTables[11][out2Un[edge_pos_ik].second]++;
                        eTables[11][out2Un[edge_pos_il].first]++;
                        eTables[11][out2Un[edge_pos_il].second]++;
                        eTables[11][out2Un[edge_pos_jk].first]++;
                        eTables[11][out2Un[edge_pos_jk].second]++;
                        eTables[11][out2Un[edge_pos_jl].first]++;
                        eTables[11][out2Un[edge_pos_jl].second]++;
                        eTables[11][out2Un[edge_pos_kl].first]++;
                        eTables[11][out2Un[edge_pos_kl].second]++;
                    }
                }
            }
        }
    }
    delete[] triends;
    delete[] edge_pos_i_triend;
    delete[] edge_pos_j_triend;
}

void fiveTree(const DataGraph &dun, std::vector<HashTable> &vTables,
              std::vector<HashTable> &eTables, EdgeID *reverse) {
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    for (VertexID i=0; i < dun.getNumVertices(); i++) // loop over vertices
    {
        vTables[16][i] = vTables[4][i] * (vTables[0][i]-1) - vTables[10][i] - 2 * vTables[8][i];
        vTables[17][i] = choosec(vTables[1][i], 2) - vTables[3][i] - vTables[6][i] - vTables[8][i] - vTables[10][i];
        vTables[23][i] = choosec(vTables[0][i], 4);
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            EdgeID ji = reverse[ij];
            eTables[12][ij] = vTables[4][j] - eTables[2][ji] - eTables[8][ji] - eTables[5][ij];
            eTables[13][ij] = (vTables[0][i] - 1) * vTables[1][j] - eTables[8][ji] - eTables[5][ij] - 2 * eTables[4][ji] - eTables[0][ji] - eTables[1][ij] - eTables[7][ij];
            eTables[14][ij] = vTables[6][j] - eTables[4][ji] - eTables[7][ij];
            eTables[15][ij] = vTables[5][j] - eTables[2][ij] - eTables[3][ij] - eTables[8][ij];
            eTables[16][ij] = (vTables[0][i] - 1) * (vTables[2][j]) - eTables[8][ij] - eTables[3][ij] - eTables[1][ij];
            eTables[17][ij] = choosec(vTables[0][j] - 1, 3);
        }
    }
}

void triangleFiveOrbits(const DataGraph &dun, const DataGraph &dout, std::vector<HashTable> &vTables,
                     std::vector<HashTable> &eTables, std::pair<EdgeID, EdgeID> *out2Un, EdgeID *reverse) {
    ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *unOffset = dun.getOffsets();
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i+1]; posj++) // loop over out-neighbors of i
        {
            VertexID j = outNbors[posj];
            EdgeID ij = out2Un[posj].first, ji = out2Un[posj].second;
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
            for (EdgeID posk = posj+1; posk < outOffset[i+1]; posk++) // loop over another out-neighbor of i, that is "ahead" of j in list of out-neighbors
            {
                VertexID k = outNbors[posk];
                EdgeID jkOut = dout.getEdgeID(j,k);
                if (jkOut != static_cast<EdgeID>(-1))
                {
                    EdgeID ik = out2Un[posk].first, ki = out2Un[posk].second;
                    EdgeID jk = out2Un[jkOut].first, kj = out2Un[jkOut].second;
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
                    eTables[26][ij] += choosec(vTables[0][k]-2, 2);
                    eTables[26][ji] += choosec(vTables[0][k]-2, 2);
                    eTables[27][ik] += choosec(vTables[0][k]-2, 2);
                    eTables[27][jk] += choosec(vTables[0][k]-2, 2);
                    eTables[26][ik] += choosec(vTables[0][j]-2, 2);
                    eTables[26][ki] += choosec(vTables[0][j]-2, 2);
                    eTables[27][ij] += choosec(vTables[0][j]-2, 2);
                    eTables[27][kj] += choosec(vTables[0][j]-2, 2);
                    eTables[26][jk] += choosec(vTables[0][i]-2, 2);
                    eTables[26][kj] += choosec(vTables[0][i]-2, 2);
                    eTables[27][ji] += choosec(vTables[0][i]-2, 2);
                    eTables[27][ki] += choosec(vTables[0][i]-2, 2);
                    eTables[33][ij] += (eTables[1][jk]-1) * (vTables[0][k]-3);
                    eTables[33][ji] += (eTables[1][ik]-1) * (vTables[0][k]-3);
                    eTables[33][ik] += (eTables[1][kj]-1) * (vTables[0][j]-3);
                    eTables[33][ki] += (eTables[1][ij]-1) * (vTables[0][j]-3);
                    eTables[33][jk] += (eTables[1][ki]-1) * (vTables[0][i]-3);
                    eTables[33][kj] += (eTables[1][ji]-1) * (vTables[0][i]-3);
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
                    eTables[41][kj] += (eTables[1][kj] - 1) * (vTables[0][i] - 2);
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
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i+1]; ++ij) {
            EdgeID ji = reverse[ij];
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

void fiveCycle(const DataGraph &dun, const DataGraph &din, const DataGraph &dout, std::vector<HashTable> &eTables,
               const Triangle &tri, EdgeID *in2Out, std::pair<EdgeID, EdgeID> *out2Un) {
    ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    const EdgeID *inOffset = din.getOffsets();
    const VertexID *inNbors = din.getNbors();
    HashTable wedgeCount = new Count[n];
    HashTable pathCount = new Count[n];
    HashTable outEdgeCount = new Count[dout.getNumEdges()];
    memset(wedgeCount, 0, sizeof(Count) * n);
    memset(pathCount, 0, sizeof(Count) * n);
    memset(outEdgeCount, 0, sizeof(Count) * dout.getNumEdges());
    ui *keyPos = new ui[n / 8 + 1];
    ui keyPosSize = 0;
    // DP1, DP2, DP3
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                VertexID k = inNbors[jk];
                ++wedgeCount[k];
            }
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (k != i) {
                    ++wedgeCount[k];
                }
            }
        }
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                ++wedgeCount[k];
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (k == i) continue;
                for (EdgeID kl = outOffset[k]; kl < outOffset[k + 1]; ++kl) {
                    VertexID l = outNbors[kl];
                    if (l == i) continue;
                    ++pathCount[l];
                    if (keyPosSize < n / 8) {
                        keyPos[keyPosSize] = l;
                        ++keyPosSize;
                    }
                    outEdgeCount[in2Out[ij]] += wedgeCount[l];
                    outEdgeCount[jk] += wedgeCount[l];
                    outEdgeCount[kl] += wedgeCount[l];
                }
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            for (EdgeID jk = inOffset[j]; jk < inOffset[j + 1]; ++jk) {
                VertexID k = inNbors[jk];
                outEdgeCount[in2Out[ij]] += pathCount[k];
                outEdgeCount[in2Out[jk]] += pathCount[k];
                wedgeCount[k] = 0;
            }
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                if (i == k) continue;
                outEdgeCount[in2Out[ij]] += pathCount[k];
                outEdgeCount[jk] += pathCount[k];
                wedgeCount[k] = 0;
            }
        }
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            for (EdgeID jk = outOffset[j]; jk < outOffset[j + 1]; ++jk) {
                VertexID k = outNbors[jk];
                outEdgeCount[ij] += pathCount[k];
                outEdgeCount[jk] += pathCount[k];
                wedgeCount[k] = 0;
            }
        }
        if (keyPosSize == n / 8) {
            memset(pathCount, 0, sizeof(Count) * n);
        }
        else {
            for (ui pos = 0; pos < keyPosSize; ++pos)
                pathCount[keyPos[pos]] = 0;
        }
    }
    Count *vertexTriCnt = new Count[n];
    memset(vertexTriCnt, 0, sizeof(Count) * n);

    // shr4
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            VertexID *candidateK;
            ui cntK;
            candidateK = tri.getTriend(ij, 1, cntK);
            for (ui pos = 0; pos < cntK; ++pos) {
                VertexID k = candidateK[pos];
                EdgeID ik = dout.getEdgeID(i, k);
                EdgeID jk = dout.getEdgeID(j, k);
                outEdgeCount[ij] += 5;
                outEdgeCount[ik] += 5;
                outEdgeCount[jk] += 5;
                ++vertexTriCnt[k];
                ++vertexTriCnt[i];
                ++vertexTriCnt[j];
            }
        }
    }
    // shr1, shr2, shr3
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            Count cnt = vertexTriCnt[i];
            outEdgeCount[ij] -= 2 * cnt;
        }
    }
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            VertexID *candidateK;
            ui cntK;
            candidateK = tri.getTriend(ij, 1, cntK);
            Count cnt = outOffset[i + 1] - outOffset[i];
            for (ui pos = 0; pos < cntK; ++pos) {
                VertexID k = candidateK[pos];
                EdgeID jk = dout.getEdgeID(j, k);
                EdgeID ik = dout.getEdgeID(i, k);
                outEdgeCount[ij] -= cnt;
                outEdgeCount[ik] -= cnt;
                outEdgeCount[jk] -= cnt;
            }
            candidateK = tri.getTriend(ij, 3, cntK);
            for (ui pos = 0; pos < cntK; ++pos) {
                VertexID k = candidateK[pos];
                EdgeID ki = dout.getEdgeID(k, i);
                EdgeID kj = dout.getEdgeID(k, j);
                outEdgeCount[ij] -= cnt;
                outEdgeCount[ki] -= cnt;
                outEdgeCount[kj] -= cnt;
            }
        }
        for (EdgeID ij = inOffset[i]; ij < inOffset[i + 1]; ++ij) {
            VertexID j = inNbors[ij];
            EdgeID ji = in2Out[ij];
            VertexID *candidateK;
            ui cntK;
            candidateK = tri.getTriend(ji, 2, cntK);
            Count cnt = outOffset[i + 1] - outOffset[i];
            for (ui pos = 0; pos < cntK; ++pos) {
                VertexID k = candidateK[pos];
                EdgeID jk = dout.getEdgeID(j, k);
                EdgeID ki = dout.getEdgeID(k, i);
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

void edgeOrbitWedge(const DataGraph &dun, std::vector<HashTable> &eTables,
                 EdgeID *reverse) {
    ui n = dun.getNumVertices();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    Count *wedgeCount = new Count[n];
    Count *ttCount = new Count[n];
    memset(wedgeCount, 0, sizeof(Count) * n);
    memset(ttCount, 0, sizeof(Count) * n);
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                VertexID k = unNbors[jk];
                if (i == k) continue;
                ++wedgeCount[k];
                EdgeID ik = dun.getUndirectedEID(i, k);
                ttCount[k] += eTables[1][jk];
                if (ik != static_cast<EdgeID>(-1)) --ttCount[k];
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            EdgeID ji = reverse[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                VertexID k = unNbors[jk];
                if (i == k) continue;
                eTables[30][ij] += (wedgeCount[k]-1) * (dun.degree(k) - 2);
                eTables[31][jk] += (wedgeCount[k]-1) * (dun.degree(k) - 2);
                eTables[42][ji] += choosec(wedgeCount[k]-1, 2);
                eTables[43][ij] += ttCount[k];
                eTables[44][jk] += ttCount[k];
           }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            eTables[30][ij] -= eTables[9][reverse[ij]];
            eTables[31][ij] -= eTables[9][ij];
            eTables[43][ij] -= 2 * eTables[6][ij] + eTables[9][ij];
            eTables[44][ij] -= eTables[8][reverse[ij]] + eTables[9][reverse[ij]];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                VertexID k = unNbors[jk];
                wedgeCount[k] = 0;
                ttCount[k] = 0;
            }
        }
    }
    delete[] wedgeCount;
    delete[] ttCount;
}

void edgeOrbit6061(const DataGraph &dun, const DataGraph &dout,
             std::vector<HashTable> &eTables, std::pair<EdgeID, EdgeID> *out2Un) {
    ui n = dun.getNumVertices();
    VertexID *triends = new VertexID[n]; // array to store triangle ends
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    EdgeID edge_pos_ij, edge_pos_ik, edge_pos_il, edge_pos_jk, edge_pos_jl, edge_pos_kl;

    VertexID *edge_pos_i_triend = new VertexID[n]; // array to store triangle ends
    VertexID *edge_pos_j_triend = new VertexID[n]; // array to store triangle ends

    for (VertexID i=0; i < n; ++i) // loop over vertices
    {
        for (VertexID posj = outOffset[i]; posj < outOffset[i+1]; ++posj) // loop over out-neighbors of i
        {
            VertexID j = outNbors[posj]; // j is current out-neighbor
            edge_pos_ij = posj;
            VertexID count = 0;
            for (VertexID posk = posj+1; posk < outOffset[i+1]; ++posk) // loop over another out-neighbor of i, that is "ahead" of j in list of out-neighbors
            {
                VertexID k = outNbors[posk]; // k is next out-neighbor
                edge_pos_jk = dout.getEdgeID(j, k);
                if (edge_pos_jk != static_cast<EdgeID>(-1)) // check if edge (j,k) is present
                {
                    triends[count] = k;  // so (i,j,k) form a triangle. we store the fact that k forms a triangle with edge (i,j) in digraph gout
                    edge_pos_i_triend[count] = posk;
                    edge_pos_j_triend[count] = edge_pos_jk;
                    ++count;
                }
            }

            for (VertexID posk = 0; posk < count; ++posk) // loop over all pairs of triangles formed by (i,j)
            {
                VertexID k = triends[posk]; // k is vertex as index posk in triends
                edge_pos_ik = edge_pos_i_triend[posk];
                edge_pos_jk = edge_pos_j_triend[posk];
                // We will search all other vertices in triends in k's adj list
                for (VertexID posell = posk+1; posell < count; ++posell)
                {
                    VertexID ell = triends[posell];
                    edge_pos_il = edge_pos_i_triend[posell];
                    edge_pos_jl = edge_pos_j_triend[posell];
                    edge_pos_kl = dout.getEdgeID(k, ell);
                    if (edge_pos_kl != static_cast<EdgeID>(-1)) // (k,ell) is present, thus (i,j,k,ell) form a 4-clique
                    {
                        EdgeID ij = out2Un[edge_pos_ij].first;
                        EdgeID ji = out2Un[edge_pos_ij].second;
                        EdgeID ik = out2Un[edge_pos_ik].first;
                        EdgeID ki = out2Un[edge_pos_ik].second;
                        EdgeID il = out2Un[edge_pos_il].first;
                        EdgeID li = out2Un[edge_pos_il].second;
                        EdgeID jk = out2Un[edge_pos_jk].first;
                        EdgeID kj = out2Un[edge_pos_jk].second;
                        EdgeID jl = out2Un[edge_pos_jl].first;
                        EdgeID lj = out2Un[edge_pos_jl].second;
                        EdgeID kl = out2Un[edge_pos_kl].first;
                        EdgeID lk = out2Un[edge_pos_kl].second;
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
    }

    delete[] triends;
    delete[] edge_pos_i_triend;
    delete[] edge_pos_j_triend;
}

void chordalWedge(const DataGraph &dun, const DataGraph &dout,
                  std::vector<HashTable> &eTables, const Triangle &tri, EdgeID *unID, std::pair<EdgeID, EdgeID> *out2Un,
                  EdgeID *reverse, EdgeID *un2Out) {
    ui n = dun.getNumVertices();
    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();
    HashTable wedgeCount = new Count[n];
    HashTable diamondCount = new Count[n];
    HashTable diamondCountCopy = new Count[n];
    HashTable diamondCountI = new Count[n];
    memset(wedgeCount, 0, sizeof(Count) * n);
    memset(diamondCount, 0, sizeof(Count) * n);
    memset(diamondCountCopy, 0, sizeof(Count) * n);
    memset(diamondCountI, 0, sizeof(Count) * n);
    ui *keyPos1 = new ui[n / 8 + 1];
    ui *keyPos2 = new ui[n / 8 + 1];
    ui keyPosSize1 = 0, keyPosSize2 = 0;
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                VertexID k = unNbors[jk];
                if (k <= i) continue;
                ++wedgeCount[k];
                if (keyPosSize1 < n / 8) {
                    keyPos1[keyPosSize1] = k;
                    ++keyPosSize1;
                }
            }
        }
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            VertexID *candidateK;
            ui cntK = 0;
            candidateK = tri.getTriend(unID[ij], 4, cntK);
            for (ui posK = 0; posK < cntK; ++posK) {
                VertexID k = candidateK[posK];
                EdgeID jk = dout.getEdgeID(j, k);
                EdgeID ik = dun.getUndirectedEID(i,k);
                VertexID *candidateL;
                ui cntL = 0;
                candidateL = tri.getTriend(jk, 4, cntL);
                // i < l
                ui startPosL = firstPosGreaterThan(candidateL, 0, cntL, i);
                for (ui posL = startPosL; posL < cntL; ++posL) {
                    VertexID l = candidateL[posL];
                    ++diamondCount[l];
                    diamondCountCopy[l] = diamondCount[l];
                    if (j < k) {
                        ++diamondCountI[l];
                        EdgeID lj = dun.getUndirectedEID(l,j);
                        EdgeID lk = dun.getUndirectedEID(l,k);
                        if (keyPosSize2 < n / 8) {
                            keyPos2[keyPosSize2] = l;
                            ++keyPosSize2;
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
                VertexID k = candidateK[posK];
                EdgeID kj = dun.getUndirectedEID(k, j);
                EdgeID ik = dun.getUndirectedEID(i,k);
                VertexID *candidateL;
                ui cntL = 0;
                candidateL = tri.getTriend(un2Out[kj], 4, cntL);
                // i < l
                ui startPosL = firstPosGreaterThan(candidateL, 0, cntL, i);
                for (ui posL = startPosL; posL < cntL; ++posL) {
                    VertexID l = candidateL[posL];
                    EdgeID lj = dun.getUndirectedEID(l,j);
                    EdgeID kl = dun.getUndirectedEID(k,l);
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
            VertexID j = unNbors[ij];
            for (EdgeID jk = unOffset[j]; jk < unOffset[j + 1]; ++jk) {
                VertexID k = unNbors[jk];
                if (k <= i) continue;
                eTables[56][reverse[ij]] += diamondCountI[k];
                eTables[56][jk] += diamondCountI[k];
            }
        }
        if (keyPosSize1 == n / 8) memset(wedgeCount, 0, sizeof(Count) * n);
        else {
            for (ui pos = 0; pos < keyPosSize1; ++pos)
                wedgeCount[keyPos1[pos]] = 0;
        }
        if (keyPosSize2 == n / 8) memset(diamondCountI, 0, sizeof(Count) * n);
        else {
            for (ui pos = 0; pos < keyPosSize2; ++pos)
                diamondCountI[keyPos2[pos]] = 0;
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

void almostFiveClique(const DataGraph &dun, const DataGraph &dout, std::vector<HashTable> &vTables,
                      std::vector<HashTable> &eTables, const Triangle &tri, std::pair<EdgeID, EdgeID> *out2Un, EdgeID *reverse) {
    ui n = dun.getNumVertices();
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    VertexID *candidateL = new VertexID[n];
    // get a directed triangle
    for (VertexID i = 0; i < n; ++i) {
        for (EdgeID ij = outOffset[i]; ij < outOffset[i + 1]; ++ij) {
            VertexID j = outNbors[ij];
            ui candCount;
            VertexID *candidateK = tri.getTriend(ij, 3, candCount);
            for (ui pos = 0; pos < candCount; ++pos) {
                VertexID k = candidateK[pos];
                EdgeID ik = dout.getEdgeID(i, k);
                EdgeID jk = dout.getEdgeID(j, k);
                // get undirected triangle of ik and jk
                ui cnt1, cnt2, fourClique;
                VertexID *triangle1 = tri.getTriend(ik, 4, cnt1);
                VertexID *triangle2 = tri.getTriend(jk, 4, cnt2);
                ComputeSetIntersection::ComputeCandidates(triangle1, cnt1, triangle2, cnt2, candidateL, fourClique);
                ui delta = choosec(fourClique, 2);
                eTables[66][out2Un[ij].first] += delta;
                eTables[66][out2Un[ij].second] += delta;
                eTables[66][out2Un[ik].first] += delta;
                eTables[66][out2Un[ik].second] += delta;
                eTables[66][out2Un[jk].first] += delta;
                eTables[66][out2Un[jk].second] += delta;
                for (ui pos2 = 0; pos2 < fourClique; ++pos2) {
                    VertexID l = candidateL[pos2];
                    EdgeID li = dun.getUndirectedEID(l, i);
                    EdgeID lj = dun.getUndirectedEID(l, j);
                    EdgeID lk = dun.getUndirectedEID(l, k);
                    eTables[65][li] += fourClique - 1;
                    eTables[65][lj] += fourClique - 1;
                    eTables[65][lk] += fourClique - 1;
                    if (l < i || l < j || l < k) continue;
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

void fiveCliqueOrbit(const DataGraph &dun, const DataGraph &dout,
                     std::vector<HashTable> &eTables, std::pair<EdgeID, EdgeID> *out2Un) {
    ui n = dun.getNumVertices();
    VertexID *triends = new VertexID[n]; // array to store triangle ends
    const EdgeID *outOffset = dout.getOffsets();
    const VertexID *outNbors = dout.getNbors();
    EdgeID *edge_pos_i_triend = new EdgeID[n]; // array to store triangle ends
    EdgeID *edge_pos_j_triend = new EdgeID[n]; // array to store triangle ends
    EdgeID edge_pos_ij, edge_pos_ik, edge_pos_il, edge_pos_jk, edge_pos_jl, edge_pos_kl;
    EdgeID edge_pos_im, edge_pos_jm, edge_pos_km, edge_pos_lm;

    for (VertexID i = 0; i < n; ++i) // loop over vertices
    {
        for (EdgeID posj = outOffset[i]; posj < outOffset[i+1]; ++posj) // loop over out-neighbors of i
        {
            VertexID j = outNbors[posj]; // j is current out-neighbor
            edge_pos_ij = posj;

            VertexID count = 0;
            for (EdgeID posk = posj+1; posk < outOffset[i+1]; ++posk) // loop over another out-neighbor of i, that is "ahead" of j in list of out-neighbors
            {
                VertexID k = outNbors[posk]; // k is next out-neighbor
                edge_pos_jk = dout.getEdgeID(j, k);
                if (edge_pos_jk != static_cast<EdgeID>(-1)) // check if edge (j,k) is present
                {
                    triends[count] = k;  // so (i,j,k) form a triangle. we store the fact that k forms a triangle with edge (i,j) in digraph gout
                    edge_pos_i_triend[count] = posk;
                    edge_pos_j_triend[count] = edge_pos_jk;

                    ++count;
                }
            }
            for (EdgeID posk = 0; posk < count; ++posk) // loop over all pairs of triangles formed by (i,j)
            {
                VertexID k = triends[posk]; // k is vertex as index posk in triends
                edge_pos_ik = edge_pos_i_triend[posk];
                edge_pos_jk = edge_pos_j_triend[posk];
                for (VertexID posell = posk+1; posell < count; ++posell)
                {
                    VertexID ell = triends[posell];

                    edge_pos_il = edge_pos_i_triend[posell];
                    edge_pos_jl = edge_pos_j_triend[posell];
                    edge_pos_kl = dout.getEdgeID(k, ell);
                    if (edge_pos_kl != static_cast<EdgeID>(-1)) // (k,ell) is an end, thus (i,j,k,ell) form a 4-clique
                    {
                        for (VertexID posm = posell+1; posm < count; ++posm) {
                            VertexID m = triends[posm];
                            edge_pos_im = edge_pos_i_triend[posm];
                            edge_pos_jm = edge_pos_j_triend[posm];
                            edge_pos_km = dout.getEdgeID(k, m);
                            if (edge_pos_km != static_cast<EdgeID>(-1)) {
                                edge_pos_lm = dout.getEdgeID(ell, m);
                                if (edge_pos_lm != static_cast<EdgeID>(-1)) {
                                    eTables[67][out2Un[edge_pos_ij].first]++;
                                    eTables[67][out2Un[edge_pos_ij].second]++;
                                    eTables[67][out2Un[edge_pos_ik].first]++;
                                    eTables[67][out2Un[edge_pos_ik].second]++;
                                    eTables[67][out2Un[edge_pos_il].first]++;
                                    eTables[67][out2Un[edge_pos_il].second]++;
                                    eTables[67][out2Un[edge_pos_im].first]++;
                                    eTables[67][out2Un[edge_pos_im].second]++;
                                    eTables[67][out2Un[edge_pos_jk].first]++;
                                    eTables[67][out2Un[edge_pos_jk].second]++;
                                    eTables[67][out2Un[edge_pos_jl].first]++;
                                    eTables[67][out2Un[edge_pos_jl].second]++;
                                    eTables[67][out2Un[edge_pos_jm].first]++;
                                    eTables[67][out2Un[edge_pos_jm].second]++;
                                    eTables[67][out2Un[edge_pos_kl].first]++;
                                    eTables[67][out2Un[edge_pos_kl].second]++;
                                    eTables[67][out2Un[edge_pos_km].first]++;
                                    eTables[67][out2Un[edge_pos_km].second]++;
                                    eTables[67][out2Un[edge_pos_lm].first]++;
                                    eTables[67][out2Un[edge_pos_lm].second]++;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    delete[] triends;
    delete[] edge_pos_i_triend;
    delete[] edge_pos_j_triend;
}

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " DATA_GRAPH OUTPUT_EOC" << std::endl;
        return 1;
    }
    const std::string dataGraphPath = argv[1];
    const std::string resultPath = argv[2];
    DataGraph dun = DataGraph();
    dun.loadDataGraph(dataGraphPath);
    const DataGraph din = constructDirectedDataGraph(dun, false);
    const DataGraph dout = constructDirectedDataGraph(dun, true);
    ui n = dun.getNumVertices(), m = dun.getNumEdges();
    Triangle triangle;
    triangle.EnumTriangle(din, dout);
    EdgeID *outID = buildInID2OutID(din, dout);
    EdgeID *unID = buildUnID2OutID(dun, dout);
    std::pair<EdgeID, EdgeID> *out2Un = buildOutID2UnID(dout, dun);
    EdgeID *reverseID = buildReverseUnID(dun);
    // vTables for vertex orbits 0-14 (needed for edge orbit computation)
    std::vector<HashTable> vTables(73);
    // eTables for edge orbits
    std::vector<HashTable> eTables(68);
    for (int i = 0; i < 73; ++i) {
        vTables[i] = new Count[n];
        memset(vTables[i], 0, sizeof(Count) * n);
    }
    for (int i = 0; i < 68; ++i) {
        eTables[i] = new Count[m];
        memset(eTables[i], 0, sizeof(Count) * m);
    }

    const EdgeID *unOffset = dun.getOffsets();
    const VertexID *unNbors = dun.getNbors();

    // Compute vertex orbits 0-3 and edge orbit 1 (triangle count per edge)
    for (VertexID i = 0; i < n; ++i) {
        Count degree = unOffset[i + 1] - unOffset[i];
        vTables[0][i] = degree;
        for (EdgeID ij = unOffset[i]; ij < unOffset[i + 1]; ++ij) {
            VertexID j = unNbors[ij];
            Count degJ = unOffset[j + 1] - unOffset[j];
            vTables[1][i] += degJ - 1;
            eTables[0][ij] += degJ - 1;
            VertexID *triend;
            ui cnt;
            triend = triangle.getTriend(unID[ij], 4, cnt);
            ui startPos = firstPosGreaterThan(triend, 0, cnt, j);
            vTables[3][i] += cnt - startPos;
            eTables[1][ij] = cnt;
            eTables[1][reverseID[ij]] = cnt;
        }
        vTables[2][i] = choosec(degree, 2);
    }

    std::cout << "Computing edge orbits..." << std::endl;
    otherFourOrbit(dun, dout, vTables, eTables, out2Un, reverseID);
    fourCycle(dun, din, dout, vTables, eTables, outID, out2Un);
    fourCliqueOrbit(dun, dout, vTables, eTables, out2Un);
    fiveTree(dun, vTables, eTables, reverseID);
    triangleFiveOrbits(dun, dout, vTables, eTables, out2Un, reverseID);
    fiveCycle(dun, din, dout, eTables, triangle, outID, out2Un);
    edgeOrbitWedge(dun, eTables, reverseID);
    edgeOrbit6061(dun, dout, eTables, out2Un);
    chordalWedge(dun, dout, eTables, triangle, unID, out2Un, reverseID, unID);
    almostFiveClique(dun, dout, vTables, eTables, triangle, out2Un, reverseID);
    fiveCliqueOrbit(dun, dout, eTables, out2Un);

    if (!saveEdgeOrbitCountsBinary(resultPath, eTables, m) ||
        !appendGlobalPatternCounts(resultPath, eTables, m)) {
        std::cerr << "Error: failed to write " << resultPath << std::endl;
        return 1;
    }
    std::cout << "Results saved to " << resultPath << std::endl;

    // Cleanup
    for (int i = 0; i < 73; ++i) {
        delete[] vTables[i];
    }
    for (int i = 0; i < 68; ++i) {
        delete[] eTables[i];
    }
    delete[] outID;
    delete[] unID;
    delete[] out2Un;
    delete[] reverseID;

    return 0;
}
