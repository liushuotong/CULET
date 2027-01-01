// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "policy.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstddef>
#include <utility>
#include <iterator>
#include <vector>

namespace culet {

// list::sort is stable. min_element with the same operator< returns exactly
// the first element of that stable order, including complete score ties.
template<class List> void best_hsp(List& hsps) {
    if (!enabled() || hsps.empty()) {
        hsps.sort();
        hsps.resize(1);
        return;
    }
    if (hsps.size() == 1) return;
    auto best = std::min_element(hsps.begin(), hsps.end());
    hsps.erase(hsps.begin(), best);
    hsps.erase(std::next(best), hsps.end());
}

// Only for TargetScore produced by load_hits. The input index is already
// the final tie-breaker. Two stable byte passes produce the same total order
// without discarding the tail observed by ranking_terminate.
template<class Record> void rank_targets(std::vector<Record>& records) {
#ifndef EVAL_TARGET
    if (enabled() && records.size() >= 512 && records.size() <= (8u << 20) / sizeof(Record)) {
        std::array<size_t,256> lo{}, hi{};
        for (size_t i = 0; i < records.size(); ++i) {
            if (records[i].target != i) {
                std::sort(records.begin(), records.end());
                return;
            }
            ++lo[records[i].score & 255u];
            ++hi[records[i].score >> 8];
        }
        size_t x = 0, y = 0;
        for (int b = 255; b >= 0; --b) {
            const auto u = lo[b], v = hi[b];
            lo[b] = x; hi[b] = y;
            x += u; y += v;
        }
        std::vector<Record> tmp(records.size());
        for (const auto& r : records) tmp[lo[r.score & 255u]++] = r;
        for (const auto& r : tmp) records[hi[r.score >> 8]++] = r;
        return;
    }
#endif
    std::sort(records.begin(), records.end());
}

// Group a dense range of query IDs in place. No hit is combined or removed.
// The downstream subject/offset sort is still performed for every query.
// Leave sparse domains and large parallel sorts to the normal dispatch.
template<class Hit> bool group_queries(Hit* data, size_t n, uint32_t first, uint32_t last) {
    if (!enabled() || n < 128 || last <= first || n > (1u << 20)) return false;
    const size_t groups = size_t(last) - first;
    if (groups > n || groups > (1u << 17)) return false;
    struct Bucket { size_t cursor = 0, end = 0; };
    std::vector<Bucket> bins(groups);
    for (size_t j = 0; j < n; ++j) {
        const size_t i = size_t(data[j].query_) - first;
        if (i >= groups) return false;
        ++bins[i].end;
    }
    size_t start = 0;
    for (auto& b : bins) {
        b.cursor = start;
        b.end += start;
        start = b.end;
    }
    for (size_t i = 0; i < groups; ++i) {
        auto& b = bins[i];
        while (b.cursor < b.end) {
            const size_t j = size_t(data[b.cursor].query_) - first;
            if (i == j) ++b.cursor;
            else std::swap(data[b.cursor], data[bins[j].cursor++]);
        }
    }
    return true;
}
} // namespace culet
