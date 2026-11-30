#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#define INVALID ((uint32_t)-1)

#ifdef LARGE_QUERY
inline constexpr std::size_t MAX_QUERY_VERTEX = 256;
#else
inline constexpr std::size_t MAX_QUERY_VERTEX = 64;
#endif

inline constexpr std::size_t MASK_CHUNKS = MAX_QUERY_VERTEX / 64;

using VertexID = uint32_t;
using LabelID = uint32_t;
using PreviousNeb = std::vector<VertexID>;
using FollowingNeb = std::vector<VertexID>;
using Order = std::vector<VertexID>;

class Mask {
public:
    void set(std::size_t idx) { words_[idx / 64] |= (1ULL << (idx % 64)); }
    void set() {
        for (auto& word : words_) word = ~0ULL;
    }
    void reset(std::size_t idx) { words_[idx / 64] &= ~(1ULL << (idx % 64)); }
    void reset() {
        for (auto& word : words_) word = 0;
    }
    [[nodiscard]] bool test(std::size_t idx) const {
        return (words_[idx / 64] & (1ULL << (idx % 64))) != 0;
    }
    [[nodiscard]] std::size_t count() const {
        std::size_t total = 0;
        for (auto word : words_) total += static_cast<std::size_t>(__builtin_popcountll(word));
        return total;
    }
    [[nodiscard]] bool msb_index(uint32_t& index) const {
        for (int i = static_cast<int>(MASK_CHUNKS) - 1; i >= 0; --i) {
            const uint64_t word = words_[i];
            if (word != 0) {
                index = static_cast<uint32_t>(i * 64 + 63 - __builtin_clzll(word));
                return true;
            }
        }
        return false;
    }
    Mask& operator|=(const Mask& other) {
        for (std::size_t i = 0; i < MASK_CHUNKS; ++i) words_[i] |= other.words_[i];
        return *this;
    }
private:
    uint64_t words_[MASK_CHUNKS]{};
};
