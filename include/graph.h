#pragma once

#include "common_type.h"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

class Edges {
public:
    Edges() = default;
    Edges(const Edges&) = delete;
    Edges& operator=(const Edges&) = delete;
    ~Edges() {
        delete[] _offset;
        delete[] _edge;
    }

    const std::uint32_t* getNeb(std::uint32_t vertex, std::uint32_t& count) const {
        count = _offset[vertex + 1] - _offset[vertex];
        return _edge + _offset[vertex];
    }

    std::uint32_t* _offset{nullptr};
    std::uint32_t* _edge{nullptr};
    std::uint32_t _v_cnt{0};
    std::uint32_t _e_cnt{0};
    std::uint32_t _max_degree{0};
};

class Graph {
public:
    Graph() = default;
    Graph(const Graph&) = delete;
    Graph& operator=(const Graph&) = delete;
    virtual ~Graph() = default;

    virtual void Load(const std::string& path) {
        std::ifstream input(path);
        if (!input) throw std::runtime_error("cannot open graph: " + path);

        char record = 0;
        input >> record >> vertex_count_ >> edge_count_;
        if (!input || record != 't') throw std::runtime_error("invalid graph header: " + path);

        labels_.assign(vertex_count_, 0);
        std::vector<std::uint32_t> declared_degrees(vertex_count_, 0);
        std::vector<std::pair<VertexID, VertexID>> edges;
        edges.reserve(edge_count_);
        std::vector<bool> vertex_seen(vertex_count_, false);

        while (input >> record) {
            if (record == 'v') {
                VertexID vertex = 0;
                LabelID label = 0;
                std::uint32_t degree = 0;
                input >> vertex >> label >> degree;
                if (!input || vertex >= vertex_count_ || vertex_seen[vertex]) {
                    throw std::runtime_error("invalid vertex record in: " + path);
                }
                vertex_seen[vertex] = true;
                labels_[vertex] = label;
                declared_degrees[vertex] = degree;
            } else if (record == 'e') {
                VertexID source = 0;
                VertexID target = 0;
                input >> source >> target;
                if (!input || source >= vertex_count_ || target >= vertex_count_ || source == target) {
                    throw std::runtime_error("invalid edge record in: " + path);
                }
                edges.emplace_back(source, target);
            } else {
                throw std::runtime_error("unknown graph record in: " + path);
            }
        }
        if (edges.size() != edge_count_ ||
            std::find(vertex_seen.begin(), vertex_seen.end(), false) != vertex_seen.end()) {
            throw std::runtime_error("graph size does not match header: " + path);
        }

        offsets_.assign(static_cast<std::size_t>(vertex_count_) + 1, 0);
        for (const auto& [source, target] : edges) {
            ++offsets_[source + 1];
            ++offsets_[target + 1];
        }
        for (VertexID u = 0; u < vertex_count_; ++u) offsets_[u + 1] += offsets_[u];
        neighbors_.assign(static_cast<std::size_t>(edge_count_) * 2, 0);
        std::vector<std::uint32_t> next = offsets_;
        for (const auto& [source, target] : edges) {
            neighbors_[next[source]++] = target;
            neighbors_[next[target]++] = source;
        }

        maximum_degree_ = 0;
        for (VertexID u = 0; u < vertex_count_; ++u) {
            auto begin = neighbors_.begin() + offsets_[u];
            auto end = neighbors_.begin() + offsets_[u + 1];
            std::sort(begin, end);
            if (std::adjacent_find(begin, end) != end) {
                throw std::runtime_error("parallel edges are not supported: " + path);
            }
            const std::uint32_t degree = offsets_[u + 1] - offsets_[u];
            if (degree != declared_degrees[u]) {
                throw std::runtime_error("vertex degree does not match graph header: " + path);
            }
            maximum_degree_ = std::max(maximum_degree_, degree);
        }
        BuildLabelAndNeighborhoodIndexes();
    }

    std::uint32_t getVertexCnt() const { return vertex_count_; }
    std::uint32_t getEdgeCnt() const { return edge_count_; }
    std::uint32_t getLabelCnt() const { return label_count_; }
    std::uint32_t getMaxDgree() const { return maximum_degree_; }
    std::uint32_t getMaxLabelFreq() const { return maximum_label_frequency_; }
    std::uint32_t getVertexDegree(VertexID vertex) const {
        return offsets_[vertex + 1] - offsets_[vertex];
    }
    LabelID getVertexLabel(VertexID vertex) const { return labels_[vertex]; }

    const VertexID* getNeb(VertexID vertex, std::uint32_t& count) const {
        count = offsets_[vertex + 1] - offsets_[vertex];
        return neighbors_.data() + offsets_[vertex];
    }

    const std::unordered_map<LabelID, std::uint32_t>* getVertexNLF(VertexID vertex) const {
        return &neighborhood_label_frequency_[vertex];
    }

    const VertexID* getVertexByLabel(LabelID label, std::uint32_t& count) const {
        if (label >= vertices_by_label_.size()) {
            count = 0;
            return nullptr;
        }
        count = static_cast<std::uint32_t>(vertices_by_label_[label].size());
        return vertices_by_label_[label].data();
    }

    bool hasEdge(VertexID source, VertexID target) const {
        return std::binary_search(neighbors_.begin() + offsets_[source],
                                  neighbors_.begin() + offsets_[source + 1], target);
    }

private:
    void BuildLabelAndNeighborhoodIndexes() {
        LabelID maximum_label = 0;
        for (LabelID label : labels_) maximum_label = std::max(maximum_label, label);
        label_count_ = vertex_count_ == 0 ? 0 : maximum_label + 1;
        vertices_by_label_.assign(label_count_, {});
        for (VertexID vertex = 0; vertex < vertex_count_; ++vertex) {
            vertices_by_label_[labels_[vertex]].push_back(vertex);
        }
        maximum_label_frequency_ = 0;
        for (const auto& vertices : vertices_by_label_) {
            maximum_label_frequency_ = std::max(
                maximum_label_frequency_, static_cast<std::uint32_t>(vertices.size()));
        }

        neighborhood_label_frequency_.assign(vertex_count_, {});
        for (VertexID vertex = 0; vertex < vertex_count_; ++vertex) {
            for (std::uint32_t edge = offsets_[vertex]; edge < offsets_[vertex + 1]; ++edge) {
                ++neighborhood_label_frequency_[vertex][labels_[neighbors_[edge]]];
            }
        }
    }

    std::uint32_t vertex_count_{0};
    std::uint32_t edge_count_{0};
    std::uint32_t label_count_{0};
    std::uint32_t maximum_degree_{0};
    std::uint32_t maximum_label_frequency_{0};
    std::vector<std::uint32_t> offsets_;
    std::vector<VertexID> neighbors_;
    std::vector<LabelID> labels_;
    std::vector<std::vector<VertexID>> vertices_by_label_;
    std::vector<std::unordered_map<LabelID, std::uint32_t>> neighborhood_label_frequency_;
};

struct ShortestPathWithinThreeHopsInfo {
    std::vector<VertexID> middleVertices;
    std::vector<std::pair<VertexID, VertexID>> middleVertexPairs;
};

class Query final : public Graph {
public:
    void Load(const std::string& path) override {
        Graph::Load(path);
        BuildPathsWithinThreeHops();
    }

    const ShortestPathWithinThreeHopsInfo& getShortestPathInfoWithinThreeHops(
        VertexID source, VertexID target) const {
        return paths_[source][target];
    }

private:
    void BuildPathsWithinThreeHops() {
        const std::uint32_t n = getVertexCnt();
        paths_.assign(n, std::vector<ShortestPathWithinThreeHopsInfo>(n));
        for (VertexID source = 0; source < n; ++source) {
            std::uint32_t first_count = 0;
            const VertexID* first = getNeb(source, first_count);
            for (std::uint32_t i = 0; i < first_count; ++i) {
                const VertexID middle1 = first[i];
                std::uint32_t second_count = 0;
                const VertexID* second = getNeb(middle1, second_count);
                for (std::uint32_t j = 0; j < second_count; ++j) {
                    const VertexID target = second[j];
                    if (target != source && target != middle1) {
                        paths_[source][target].middleVertices.push_back(middle1);
                    }
                    const VertexID middle2 = target;
                    if (middle2 == source || middle2 == middle1) continue;
                    std::uint32_t third_count = 0;
                    const VertexID* third = getNeb(middle2, third_count);
                    for (std::uint32_t k = 0; k < third_count; ++k) {
                        const VertexID path_target = third[k];
                        if (path_target != source && path_target != middle1 && path_target != middle2) {
                            paths_[source][path_target].middleVertexPairs.emplace_back(middle1, middle2);
                        }
                    }
                }
            }
            for (auto& info : paths_[source]) {
                std::sort(info.middleVertices.begin(), info.middleVertices.end());
                info.middleVertices.erase(
                    std::unique(info.middleVertices.begin(), info.middleVertices.end()),
                    info.middleVertices.end());
                std::sort(info.middleVertexPairs.begin(), info.middleVertexPairs.end());
                info.middleVertexPairs.erase(
                    std::unique(info.middleVertexPairs.begin(), info.middleVertexPairs.end()),
                    info.middleVertexPairs.end());
            }
        }
    }

    std::vector<std::vector<ShortestPathWithinThreeHopsInfo>> paths_;
};
