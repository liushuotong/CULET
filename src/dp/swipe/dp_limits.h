// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <climits>
#include <type_traits>
#include "culet/dp_bounds.h"
#include "swipe.h"
#include "target_iterator.h"

namespace DP::BandedSwipe::DISPATCH_ARCH::Limits {

// Check the actual per-ISA profile. SSSE3 builds index the other matrix
// axis and can use a biased byte table. The remaining builds transpose
// target rows from matrix8(). Restrict execution to that exact table.
template<class Sv>
static bool compatible() {
    static const bool ok = [] {
        for (int t = 0; t < AMINO_ACID_COUNT; ++t) {
#ifdef __SSSE3__
            ::DISPATCH_ARCH::SwipeProfile<Sv> prof;
            prof.set(Sv(t));
#endif
            for (int q = 0; q < AMINO_ACID_COUNT; ++q) {
                const int x = score_matrix.matrix8()[t * 32 + q];
                if (x != score_matrix.matrix32()[t * 32 + q]) return false;
#ifdef __SSSE3__
                if (extract_channel(prof.get(Letter(q)), 0) != x) return false;
#endif
            }
        }
        return true;
    }();
    return ok;
}

template<class Sv, class Cfg>
static bool prepare(const ::DISPATCH_ARCH::TargetIterator<Sv>& group, const Params& p,
                    int base, int width, culet::dp_bounds::Frontier& frontier, int* goals) {
    using Traits = ::DISPATCH_ARCH::ScoreTraits<Sv>;
    using Score = typename Traits::Score;
    const auto* ctx = culet::dp_bounds::Scope::active;
    if (!ctx || ctx->owner != &p || ctx->final != Cfg::traceback || group.cbs_mask()
        || p.swipe_bin != (sizeof(Score) == 1 ? 0 : sizeof(Score) == 2 ? 1 : 2)
        || !compatible<Sv>() || group.cols <= 0 || group.n_targets > 32 ||
        int64_t(p.query.length()) - base > INT_MAX || int64_t(p.query.length()) + width > INT_MAX)
        return false;
    // The signed scalar implementation uses ordinary addition. Do not
    // apply the proof when its score can approach integer overflow.
    if (sizeof(Score) == 4 && ctx->envelope->suffix.front() >= INT_MAX - 512LL) return false;
    if (!Cfg::traceback) {
        const int step = culet::dp_bounds::interval();
        if (group.cols <= step || group.cols > INT_MAX - step - 1 ||
            int64_t(group.cols / step + 1) * group.n_targets > (1 << 20))
            return false;  // bound scratch space only; fall through to full DP
        frontier.reset(*ctx->envelope, base, width, group.n_targets, group.cols, step);
    }
    bool has_goal = false;
    for (int a = 0; a < group.n_targets; ++a) {
        const auto& t = group.subject_begin[a];
        if (t.carry_over.i1 || t.seq.empty() || t.d_begin < 1 - t.seq.length()
            || t.d_end > p.query.length() || t.d_begin >= t.d_end) return false;
        const int pos = group.pos[a];
        const int64_t end = std::min(int64_t(group.cols), int64_t(t.seq.length()) - pos);
        if (end <= 0 || int64_t(pos) + end > INT_MAX) return false;
        if constexpr (Cfg::traceback) {
            // A full-width lane has zero masks in every segment, however
            // the other lanes were grouped. Padding before target position
            // zero cannot build positive H or gaps (checked in Scope).
            const int expected = ctx->expected(t, width, p.swipe_bin, Traits::max_int_score());
            if (!expected) continue;
            bool valid = true;
            for (int j = std::max(0, pos); j < pos + int(end); ++j)
                if (unsigned(t.seq.data()[j]) >= AMINO_ACID_COUNT) { valid = false; break; }
            if (valid) {
                culet::architecture::add(culet::architecture::goals);
                goals[a] = expected;
                has_goal = true;
            }
        }
        else if (!frontier.lane(a, t.seq.data(), pos, int(end)))
            return false;
    }
    return !Cfg::traceback || has_goal;
}

} // namespace DP::BandedSwipe::DISPATCH_ARCH::Limits
