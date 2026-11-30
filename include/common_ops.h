#pragma once

#include "config.h"
#include "graph.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
#if INTERSECTION_AVX2
#include <immintrin.h>
#endif

#if INTERSECTION_AVX2
inline void IntersectionAVX2(const VertexID* larray, const uint32_t l_count, const VertexID* rarray, const uint32_t r_count, VertexID* cn, uint32_t &cn_count) {
    cn_count = 0;

    if (l_count == 0 || r_count == 0)
        return;

    uint32_t lc = l_count;
    uint32_t rc = r_count;

    if (lc > rc) {
        auto tmp = larray;
        larray = rarray;
        rarray = tmp;

        uint32_t tmp_count = lc;
        lc = rc;
        rc = tmp_count;
    }

    uint32_t li = 0;
    uint32_t ri = 0;

    __m256i per_u_order = _mm256_set_epi32(1, 1, 1, 1, 0, 0, 0, 0);
    __m256i per_v_order = _mm256_set_epi32(3, 2, 1, 0, 3, 2, 1, 0);
    VertexID* cur_back_ptr = cn;

    auto size_ratio = (rc) / (lc);
    if (size_ratio > 2) {
        if (li < lc && ri + 7 < rc) {
            __m256i u_elements = _mm256_set1_epi32(larray[li]);
            __m256i v_elements = _mm256_loadu_si256((__m256i *) (rarray + ri));

            while (true) {
                __m256i mask = _mm256_cmpeq_epi32(u_elements, v_elements);
                auto real_mask = _mm256_movemask_epi8(mask);
                if (real_mask != 0) {
                    // at most 1 element
                    *cur_back_ptr = larray[li];
                    cur_back_ptr += 1;
                }
                if (larray[li] > rarray[ri + 7]) {
                    ri += 8;
                    if (ri + 7 >= rc) {
                        break;
                    }
                    v_elements = _mm256_loadu_si256((__m256i *) (rarray + ri));
                } else {
                    li++;
                    if (li >= lc) {
                        break;
                    }
                    u_elements = _mm256_set1_epi32(larray[li]);
                }
            }
        }
    } else {
        if (li + 1 < lc && ri + 3 < rc) {
            __m256i u_elements = _mm256_loadu_si256((__m256i *) (larray + li));
            __m256i u_elements_per = _mm256_permutevar8x32_epi32(u_elements, per_u_order);
            __m256i v_elements = _mm256_loadu_si256((__m256i *) (rarray + ri));
            __m256i v_elements_per = _mm256_permutevar8x32_epi32(v_elements, per_v_order);

            while (true) {
                __m256i mask = _mm256_cmpeq_epi32(u_elements_per, v_elements_per);
                auto real_mask = _mm256_movemask_epi8(mask);
                if (real_mask << 16 != 0) {
                    *cur_back_ptr = larray[li];
                    cur_back_ptr += 1;
                }
                if (real_mask >> 16 != 0) {
                    *cur_back_ptr = larray[li + 1];
                    cur_back_ptr += 1;
                }


                if (larray[li + 1] == rarray[ri + 3]) {
                    li += 2;
                    ri += 4;
                    if (li + 1 >= lc || ri + 3 >= rc) {
                        break;
                    }
                    u_elements = _mm256_loadu_si256((__m256i *) (larray + li));
                    u_elements_per = _mm256_permutevar8x32_epi32(u_elements, per_u_order);
                    v_elements = _mm256_loadu_si256((__m256i *) (rarray + ri));
                    v_elements_per = _mm256_permutevar8x32_epi32(v_elements, per_v_order);
                } else if (larray[li + 1] > rarray[ri + 3]) {
                    ri += 4;
                    if (ri + 3 >= rc) {
                        break;
                    }
                    v_elements = _mm256_loadu_si256((__m256i *) (rarray + ri));
                    v_elements_per = _mm256_permutevar8x32_epi32(v_elements, per_v_order);
                } else {
                    li += 2;
                    if (li + 1 >= lc) {
                        break;
                    }
                    u_elements = _mm256_loadu_si256((__m256i *) (larray + li));
                    u_elements_per = _mm256_permutevar8x32_epi32(u_elements, per_u_order);
                }
            }
        }
    }

    cn_count = (uint32_t)(cur_back_ptr - cn);
    if (li < lc && ri < rc) {
        while (true) {
            while (larray[li] < rarray[ri]) {
                ++li;
                if (li >= lc) {
                    return;
                }
            }
            while (larray[li] > rarray[ri]) {
                ++ri;
                if (ri >= rc) {
                    return;
                }
            }
            if (larray[li] == rarray[ri]) {
                // write back
                cn[cn_count++] = larray[li];

                ++li;
                ++ri;
                if (li >= lc || ri >= rc) {
                    return;
                }
            }
        }
    }
    return;
}

#endif
inline void IntersectionMerge(const VertexID* left, std::uint32_t left_count,
                              const VertexID* right, std::uint32_t right_count,
                              VertexID* output, std::uint32_t& output_count) {
    output_count = 0;
    std::uint32_t i = 0;
    std::uint32_t j = 0;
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

inline void Intersection(const VertexID* left, std::uint32_t left_count,
                         const VertexID* right, std::uint32_t right_count,
                         VertexID* output, std::uint32_t& output_count) {
#if INTERSECTION_AVX2
    IntersectionAVX2(left, left_count, right, right_count, output, output_count);
#else
    IntersectionMerge(left, left_count, right, right_count, output, output_count);
#endif
}

inline void GetOrderedNeighbors(const Query& query, const Order& order,
                                std::vector<VertexID>* result, bool following) {
    assert(query.getVertexCnt() == order.size());
    std::vector<std::uint32_t> position(query.getVertexCnt());
    for (std::uint32_t i = 0; i < query.getVertexCnt(); ++i) {
        position[order[i]] = i;
        result[i].clear();
    }
    for (VertexID vertex : order) {
        std::uint32_t neighbor_count = 0;
        const VertexID* neighbors = query.getNeb(vertex, neighbor_count);
        for (std::uint32_t i = 0; i < neighbor_count; ++i) {
            const VertexID neighbor = neighbors[i];
            if ((following && position[neighbor] > position[vertex]) ||
                (!following && position[neighbor] < position[vertex])) {
                result[vertex].push_back(neighbor);
            }
        }
        std::sort(result[vertex].begin(), result[vertex].end(),
                  [&](VertexID left, VertexID right) {
                      return position[left] < position[right];
                  });
    }
}

inline void GetPreviousNeb(const Query& query, const Order& order, PreviousNeb* result) {
    GetOrderedNeighbors(query, order, result, false);
}

inline void GetFollowingNeb(const Query& query, const Order& order, FollowingNeb* result) {
    GetOrderedNeighbors(query, order, result, true);
}
