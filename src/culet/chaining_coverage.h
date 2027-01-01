// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"

#include "policy.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

namespace culet::chaining {

inline bool enabled() noexcept {
    static const bool requested = culet::architecture::on("CULET_CHAIN_INDEX");
    return culet::enabled() && requested;
}

// For cover <= 8, retain the strongest nine scores WITH multiplicity in
// each Fenwick interval. Counts saturate at nine only inside the predicate.
struct TopNine {
    std::array<int, 9> scores{};
    unsigned used = 0;

    void add(int score) noexcept {
        if (used == scores.size() && score <= scores.back())
            return;
        unsigned i = used < scores.size() ? used++ : used - 1;
        while (i && scores[i - 1] < score) {
            scores[i] = scores[i - 1];
            --i;
        }
        scores[i] = score;
    }

    unsigned at_least(int score) const noexcept {
        unsigned count = 0;
        while (count < used && scores[count] >= score)
            ++count;
        return count;
    }
};

// Input has already been sorted by the caller. False leaves it untouched
// for the list implementation, including custom thresholds and zero spans.
template<class Node>
bool prune_covered(std::vector<Node>& nodes, size_t cover) {
    const size_t n = nodes.size();
    if (cover > 8 || n < 64)
        return false;
    std::vector<int> ends;
    ends.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const auto& d = nodes[i];
        if (d.len <= 0 || (i && nodes[i - 1].j > d.j) ||
            int64_t(d.j) + d.len > std::numeric_limits<int>::max())
            return false;
        ends.push_back(d.subject_end());
    }
    std::sort(ends.begin(), ends.end(), std::greater<int>());
    ends.erase(std::unique(ends.begin(), ends.end()), ends.end());

    std::vector<TopNine> tree(ends.size() + 1);
    std::vector<std::pair<size_t, size_t>> release;
    release.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const auto& d = nodes[i];
        const int end = d.subject_end();
        // Descending compression: prefix [1, rank] means end' >= end.
        // Expired intervals have end' <= d.j < end, so no deletion is needed.
        const size_t rank = 1 + size_t(std::lower_bound(
            ends.begin(), ends.end(), end, std::greater<int>()) - ends.begin());
        size_t count = 0;
        for (size_t k = rank; k && count <= cover; k &= k - 1)
            count += tree[k].at_least(d.score);
        if (count > cover)
            continue;
        for (size_t k = rank; k < tree.size(); k += k & -k)
            tree[k].add(d.score);

        // Even a rejected input drains the original window. Use the first
        // such input in the unpruned array, then break ties by insertion ID.
        const auto at = std::lower_bound(nodes.begin() + i + 1, nodes.end(), end,
            [](const Node& next, int value) { return next.j < value; });
        release.emplace_back(size_t(at - nodes.begin()), i);
    }
    std::sort(release.begin(), release.end());
    std::vector<Node> result;
    result.reserve(release.size());
    for (const auto& batch : release)
        result.push_back(nodes[batch.second]);
    nodes.swap(result);
    architecture::add(architecture::chains);
    return true;
}

} // namespace culet::chaining
