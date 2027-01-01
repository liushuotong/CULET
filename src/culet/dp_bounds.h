// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"
#include "dp_envelope.h"
#include "policy.h"
#include "dp/dp.h"
#include <cstdlib>
#include <cstring>
#include <memory>

namespace culet::dp_bounds {

inline bool requested() noexcept {
    static const bool value = culet::architecture::on("CULET_DP_BOUNDS");
    return value && engine == Engine::cpu;
}

inline int interval() noexcept {
    static const int value = [] {
        const char* s = std::getenv("CULET_DP_BOUND_INTERVAL");
        char* end = nullptr;
        const long n = s ? std::strtol(s, &end, 10) : 0;
        return s && end != s && !*end && n >= 2 && n <= 65536 ? int(n) : 32;
    }();
    return value;
}

static_assert(AMINO_ACID_COUNT == Envelope::alphabet && SUPER_HARD_MASK == Envelope::padding);

// One cached query per worker. A query may span ranking chunks, and its
// allocation may be recycled, so pointer equality alone is insufficient.
// The CLI holds its matrix immutable; also compare its actual score bytes.
struct Cache {
    std::vector<Letter> query;
    std::vector<int8_t> bias;
    std::array<int8_t, 32 * 32> matrix{};
    std::shared_ptr<const Envelope> value;

    std::shared_ptr<const Envelope> get(const DP::Params& p) {
        const size_t n = size_t(p.query.length());
        const auto* scores = score_matrix.matrix8();
        if (value && query.size() == n && !std::memcmp(query.data(), p.query.data(), n)
            && !std::memcmp(bias.data(), p.composition_bias, n)
            && !std::memcmp(matrix.data(), scores, matrix.size()))
            return value;
        auto next = std::make_shared<Envelope>();
        if (!next->build(p.query, int(n), p.composition_bias, scores)) return {};
        value.reset();
        query.assign(p.query.data(), p.query.end());
        bias.assign(p.composition_bias, p.composition_bias + n);
        std::copy_n(scores, matrix.size(), matrix.data());
        value = next;
        return value;
    }
};

// Scope metadata to exactly this dispatch. A thread-pool subtask that
// constructs its own Params sees no proof. A nested query temporarily
// replaces the current scope and cannot borrow its predecessor's bounds.
struct Scope {
    inline static thread_local const Scope* active = nullptr;
    const Scope* previous = nullptr;
    const DP::Params* owner = nullptr;
    std::shared_ptr<const Envelope> envelope;
    std::vector<const Hsp*> winners;
    bool final = false;

    Scope(const DP::Params& p, bool second, bool ordinary) {
#ifdef STRICT_BAND
        if (!requested() || !ordinary || config.command != Config::blastp
            || (!second && architecture::second() && !std::getenv("CULET_DP_BOUNDS"))
            || p.flags != DP::Flags::NONE || p.reverse_targets || p.frame.index() != 0
            || align_mode.query_translated || p.query.empty() || !p.composition_bias
            || config.cbs_matrix_scale != 1 || !config.matrix_file.empty()
            || config.comp_based_stats_.get(Stats::DEFAULT_CBS) != Stats::CBS::HAUSER
            || score_matrix.gap_open() != 11 || score_matrix.gap_extend() != 1
            || score_matrix.name() != "BLOSUM62"
            || (!second && p.v != HspValues::NONE)
            || (second && (p.v == HspValues::NONE || config.max_hsps != 1)))
            return;
        static thread_local Cache cache;
        envelope = cache.get(p);
        if (!envelope || (second && !envelope->neutral_padding)) return;
        owner = &p;
        final = second;
        previous = active;
        active = this;
#endif
    }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
    ~Scope() {
        if (owner) active = previous;
    }

    // Only score-only HSPs from precisely this target list are registered.
    // DummyRowCounter stores row 0. Its two synthetic ends therefore reveal
    // the *effective* low diagonal in the first SIMD group, not just the
    // nominal interval in h.d_begin. Reject a padded run in either pass.
    void remember(size_t target, const Hsp& h) {
        if (!owner || !final || h.backtraced || h.seed_only || h.matrix || h.score <= 0
            || int64_t(h.query_range.end_) - h.subject_range.end_ != h.d_begin)
            return;
        if (winners.size() <= target) winners.resize(target + 1, nullptr);
        winners[target] = &h;
    }

    int expected(const DpTarget& t, int width, int bin, int ceiling) const {
        if (!final || width != t.band() || t.target_idx >= winners.size()) return 0;
        const Hsp* h = winners[t.target_idx];
        if (!h || h->swipe_bin != bin || h->score >= ceiling ||
            h->target_seq.data() != t.seq.data() || h->target_seq.length() != t.seq.length()
            || h->d_begin != t.d_begin || h->d_end != t.d_end) return 0;
        return h->score;
    }
};

} // namespace culet::dp_bounds
