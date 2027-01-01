// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <vector>

namespace culet::dp_bounds {

// Non-negative envelopes in *decoded* score units. This part has no ISA
// dependency and is also used by the small recurrence differential test.
struct Envelope {
    static constexpr int alphabet = 26;
    static constexpr int padding = 25;
    static constexpr int stride = 32;
    std::vector<int64_t> suffix;
    std::array<int, alphabet> target_max{};
    bool neutral_padding = false;

    template<class Query>
    bool build(const Query& query, int m, const int8_t* bias, const int8_t* matrix) {
        std::array<int, alphabet> row_max, max_bias;
        row_max.fill(-128);
        max_bias.fill(std::numeric_limits<int>::min());
        for (int q = 0; q < alphabet; ++q)
            for (int t = 0; t < alphabet; ++t)
                row_max[q] = std::max(row_max[q], int(matrix[t * stride + q]));

        suffix.resize(size_t(m) + 1);
        suffix[m] = 0;
        for (int i = m; i-- > 0;) {
            const unsigned q = unsigned(query[i]);
            if (q >= alphabet) return false;
            max_bias[q] = std::max(max_bias[q], int(bias[i]));
            suffix[i] = suffix[i + 1] + std::max(0, row_max[q] + bias[i]);
        }
        target_max.fill(0);
        for (int q = 0; q < alphabet; ++q) {
            if (max_bias[q] == std::numeric_limits<int>::min()) continue;
            for (int t = 0; t < alphabet; ++t)
                target_max[t] = std::max(target_max[t], int(matrix[t * stride + q]) + max_bias[q]);
        }
        neutral_padding = target_max[padding] == 0;
        return true;
    }

    // `base` is the unclipped query coordinate of band row 0 in the
    // last COMPLETED column. New matches in the next column start no
    // earlier than base+1. The last future column ends at base+band+left.
    // That also bounds a path restarting anywhere inside the suffix.
    //
    // At the cut, both outgoing horizontal costs are <= the same row's H
    // because opening/extension penalties are nonnegative. The vertical
    // state resets at each column. A new top row reads zero sentinels.
    // Hence H plus the two remaining positive budgets covers every path.
    // Use strict < throughout, including restarts and score-cap ties.
    template<class ReadH>
    bool finished(int base, int band, int left, int64_t target_budget,
                  int best, int column_peak, ReadH read) const {
        if (left <= 0) return true;
        if (best <= 0) return false;
        const int m = int(suffix.size() - 1);
        const int first = std::max(0, base + 1);
        const int stop = int(std::min<int64_t>(m, int64_t(base) + band + left));
        if (first >= stop) return true;
        const int64_t tail = suffix[stop];
        const int64_t restart = std::min(target_budget, suffix[first] - tail);
        if (restart >= best) return false;
        if (int64_t(column_peak) + restart < best) return true;

        const int lo = std::max(0, -base), hi = std::min(band, m - base);
        for (int k = lo; k < hi; ++k) {
            const int64_t gain = std::min(target_budget, suffix[base + k + 1] - tail);
            if (int64_t(read(k)) + gain >= best) return false;
        }
        return true;
    }
};

// Prefix a target's useful columns with its exact virtual padding. Store
// one upper sum per check boundary, not one suffix array per full target.
// A two-column kernel may step past a boundary by one. In that case the
// extra nonnegative column in the cached sum only loosens the bound.
struct Frontier {
    const Envelope* envelope = nullptr;
    int origin = 0, width = 0, count = 0, interval = 0, next = 0;
    std::array<int, 32> ends{};
    std::vector<int64_t> sums;

    void reset(const Envelope& env, int base, int band, int lanes, int columns, int step) {
        envelope = &env;
        origin = base;
        width = band;
        count = lanes;
        interval = next = step;
        sums.assign(size_t(columns / step + 1) * lanes, 0);
    }

    bool lane(int a, const int8_t* letters, int position, int columns) {
        ends[a] = columns;
        int64_t sum = 0;
        for (int end = columns; end > 0;) {
            const int block = (end - 1) / interval;
            const int begin = block * interval;
            const int real = std::clamp(-position, begin, end);
            sum += int64_t(real - begin) * envelope->target_max[Envelope::padding];
            for (int j = real; j < end; ++j) {
                const unsigned t = unsigned(letters[position + j]);
                if (t >= Envelope::alphabet) return false;
                sum += envelope->target_max[t];
            }
            sums[size_t(block) * count + a] = sum;
            end = begin;
        }
        return true;
    }

    bool due(int done) {
        if (done < next) return false;
        next = (done / interval + 1) * interval;
        return true;
    }

    // A zero column leaves no positive outgoing gap. When the entire
    // next slab has zero positive substitution budget, every H and gap
    // remains zero by induction, including new local starts. Only the
    // singleton score scan may exploit this: it keeps no direction tape.
    int skip_zero(int done, int previous_peak) const {
        if (count != 1 || previous_peak != 0 || done % interval) return done;
        while (done < ends[0]) {
            const int end = std::min(ends[0], done + interval);
            const int64_t after = end == ends[0] ? 0 : sums[end / interval];
            if (sums[done / interval] != after) break;
            architecture::add(architecture::skipped,end-done);
            done = end;
        }
        return done;
    }

    template<class ReadH>
    bool stop(int a, int done, int best, int peak, ReadH read) const {
        if (done >= ends[a]) return true;
        architecture::add(architecture::checks);
        const bool finished = envelope->finished(origin + done - 1, width, ends[a] - done,
            sums[size_t(done / interval) * count + a], best, peak, read);
        if (finished) architecture::add(architecture::stops);
        return finished;
    }

    // The paired AVX2 kernels record exclusive end columns separately from
    // their scoring lanes. Freezing the original end mask, not compacting
    // lanes, preserves every finite band penalty and the original sort.
    template<class Score, class ReadH>
    bool freeze(int done, const Score* best, const Score* peak, ReadH read,
                int16_t* low, int16_t* high = nullptr) const {
        bool all = true;
        constexpr int zero = std::numeric_limits<Score>::min();
        for (int a = 0; a < count; ++a) {
            int16_t& end = a < 16 ? low[a] : high[a - 16];
            if (done >= end) continue;
            if (best[a] == std::numeric_limits<Score>::max() ||
                stop(a, done, int(best[a]) - zero, int(peak[a]) - zero,
                     [&](int k) { return int(read(k, a)) - zero; }))
                end = int16_t(done);
            else
                all = false;
        }
        return all;
    }
};

} // namespace culet::dp_bounds
