#pragma once

#include "common_type.h"
#include "graph.h"

#include <algorithm>
#include <cstring>
#include <string>

class CandidateParam {
public:
    VertexID** candidates{nullptr};
    uint32_t* candidates_count{nullptr};
    Edges*** edge_matrix{nullptr};
    bool** candidates_exsist{nullptr};

    CandidateParam(const Graph& data, const Query& query) : query_vertex_count_(query.getVertexCnt()) {
        const uint32_t capacity = data.getMaxLabelFreq();
        candidates_count = new uint32_t[query_vertex_count_]{};
        candidates = new VertexID*[query_vertex_count_];
        candidates_exsist = new bool*[query_vertex_count_];
        for (uint32_t u = 0; u < query_vertex_count_; ++u) {
            candidates[u] = new VertexID[capacity];
            candidates_exsist[u] = new bool[data.getVertexCnt()]{};
        }

        edge_matrix = new Edges**[query_vertex_count_];
        for (uint32_t u = 0; u < query_vertex_count_; ++u) {
            edge_matrix[u] = new Edges*[query_vertex_count_];
            std::fill(edge_matrix[u], edge_matrix[u] + query_vertex_count_, nullptr);
        }
    }

    CandidateParam(const CandidateParam&) = delete;
    CandidateParam& operator=(const CandidateParam&) = delete;

    ~CandidateParam() {
        if (candidates_exsist != nullptr) {
            for (uint32_t u = 0; u < query_vertex_count_; ++u) delete[] candidates_exsist[u];
            delete[] candidates_exsist;
        }
        if (candidates != nullptr) {
            for (uint32_t u = 0; u < query_vertex_count_; ++u) delete[] candidates[u];
            delete[] candidates;
        }
        if (edge_matrix != nullptr) {
            for (uint32_t u = 0; u < query_vertex_count_; ++u) {
                for (uint32_t v = 0; v < query_vertex_count_; ++v) delete edge_matrix[u][v];
                delete[] edge_matrix[u];
            }
            delete[] edge_matrix;
        }
        delete[] candidates_count;
    }

private:
    uint32_t query_vertex_count_{0};
};

struct Config {
    CandidateParam* can{nullptr};
};
