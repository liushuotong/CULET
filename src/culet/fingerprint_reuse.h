// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"

#include "culet/policy.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <new>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace culet { namespace fingerprint {

inline bool reuse_enabled() noexcept {
    static const bool requested = culet::architecture::on("CULET_FP_REUSE");
    return culet::enabled() && requested;
}

using Bytes = std::array<char, 48>;

// Group the *whole* shared key, independently of the boundaries used for
// scoring. A string_view key compares all 48 bytes, including embedded zeros.
// The views are confined to build(), while the two input arrays are stable.
class ClassBitmap {
    struct Groups {
        std::vector<size_t> representatives, ids;
        void build(const Bytes* input, size_t n) {
            std::unordered_map<std::string_view, size_t> index;
            ids.resize(n);
            for (size_t i = 0; i < n; ++i) {
                const std::string_view key(input[i].data(), input[i].size());
                auto inserted = index.emplace(key, representatives.size());
                if (inserted.second) representatives.push_back(i);
                ids[i] = inserted.first->second;
            }
        }
    };

    std::vector<size_t> query_ids_;
    std::vector<uint64_t> rows_;
    size_t stride_ = 0;

public:
    template<class Match>
    bool build(const Bytes* query, size_t nq, const Bytes* target, size_t nt, Match match) {
        stride_ = 0;
        // Bound both the classification workspace and the expanded bitmaps
        // per worker. Fall back before emitting anything for an oversized key.
        if (!nq || !nt || nq > 32768 || nt > 32768) return false;
        Groups q, t;
        q.build(query, nq);
        t.build(target, nt);
        const size_t u = q.representatives.size(), v = t.representatives.size();
        const size_t words = (nt + 63) / 64;
        if ((u == nq && v == nt) || u * words > (1u << 17)) return false;
        std::vector<size_t> head(v, nt), next(nt);
        for (size_t j = nt; j-- > 0;) {
            next[j] = head[t.ids[j]];
            head[t.ids[j]] = j;
        }
        rows_.assign(u * words, 0);
        for (size_t r = 0; r < u; ++r) {
            uint64_t* bits = rows_.data() + r * words;
            for (size_t c = 0; c < v; ++c) {
                if (!match(query[q.representatives[r]], target[t.representatives[c]]))
                    continue;
                for (size_t j = head[c]; j != nt; j = next[j])
                    bits[j / 64] |= uint64_t(1) << (j % 64);
            }
        }
        query_ids_.swap(q.ids);
        architecture::add(architecture::reuse_groups);
        stride_ = words;
        return true;
    }

    // Preserve the original row and column ordering even when the user
    // chooses a tile size that is not an integer multiple of 64.
    void copy_row(size_t query, size_t begin, size_t n, uint64_t* out) const noexcept {
        const uint64_t* row = rows_.data() + query_ids_[query] * stride_;
        const size_t shift = begin % 64;
        for (size_t j = 0; j < n; j += 64) {
            const size_t k = (begin + j) / 64;
            uint64_t word = row[k] >> shift;
            if (shift && k + 1 < stride_) word |= row[k + 1] << (64 - shift);
            if (n - j < 64) word &= (uint64_t(1) << (n - j)) - 1;
            out[j / 64] = word;
        }
    }
};

// The matrix, CPU dispatch and letter-mask convention are fixed during
// one synchronous stage1 call. No key, pointer or score crosses that call.
class Scores {
    static constexpr unsigned width = 96;
    struct Key {
        std::array<unsigned char, width * 2> bytes;
        uint8_t length, left;
        bool scalar;
        bool operator==(const Key& b) const noexcept {
            return length == b.length && left == b.left && scalar == b.scalar
                && std::memcmp(bytes.data(), b.bytes.data(), 2u * length) == 0;
        }
    };
    struct Hash {
        size_t operator()(const Key& k) const noexcept {
            std::string_view buffer(reinterpret_cast<const char*>(k.bytes.data()), 2u * k.length);
            return std::hash<std::string_view>{}(buffer) ^ (size_t(k.left) << 1) ^ k.scalar;
        }
    };
    std::unordered_map<Key, int, Hash> entries_;
    bool bypass_ = false;

public:
    // A negative transient value names an unscored lane in this batch.
    // All final scores are nonnegative. References to map elements survive
    // rehash. No window identity is used to infer a left-most decision.
    template<class Letter, class Compute>
    bool apply(const Letter* query, const Letter* const* targets, unsigned n,
               unsigned length, unsigned left, bool scalar, uint64_t keep,
               unsigned char mask, int* scores, Compute compute) {
        if (bypass_ || length > width || left > length || !length || n > 64 ||
            entries_.size() + n > 4096) return false;
        const Letter* fresh[64];
        int* lanes[64] = {};
        int temp[64];
        unsigned count = 0;
        Key k{};
        k.length = uint8_t(length);
        k.left = uint8_t(left);
        k.scalar = scalar;
        for (unsigned j = 0; j < length; ++j)
            k.bytes[j] = static_cast<unsigned char>(query[j]) & mask;
        try {
            for (unsigned i = 0; i < n; ++i) {
                if (!(keep & (uint64_t(1) << i))) continue;
                for (unsigned j = 0; j < length; ++j)
                    k.bytes[length + j] = static_cast<unsigned char>(targets[i][j]) & mask;
                auto r = entries_.try_emplace(k, -1 - int(count));
                if (r.second) fresh[count++] = targets[i];
                else architecture::add(architecture::reuse_windows);
                lanes[i] = &r.first->second;
            }
        } catch (const std::bad_alloc&) {
            bypass_ = true;
            entries_.clear();
            return false;
        }
        if (count) {
            // Keep the original vector semantics even for a single miss.
            if (!scalar)
                while (count < 4) fresh[count++] = fresh[0];
            compute(fresh, count, temp);
        }
        for (unsigned i = 0; i < n; ++i) {
            if (!lanes[i]) continue;
            int& value = *lanes[i];
            if (value < 0) value = temp[-1 - value];
            scores[i] = value;
        }
        return true;
    }
};

// The scoring API is also used by other kernels. Bind the memo only while
// processing the eligible seed bucket and restore the prior binding on exit.
inline thread_local Scores* active_scores = nullptr;
class Scope {
    Scores scores_;
    Scores* previous_ = active_scores;
public:
    ClassBitmap classes;
    Scope() { active_scores = &scores_; }
    ~Scope() { active_scores = previous_; }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

}} // namespace culet::fingerprint
