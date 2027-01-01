// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// Included after the native SWIPE headers in each dispatched CPU object.
#include "device.h"
#include "policy.h"
#include <algorithm>
#include <climits>
#include <type_traits>
#include <utility>

namespace DP { namespace BandedSwipe { namespace DISPATCH_ARCH {

namespace DeviceDispatch {

// Qualify the matrix against the same ISA lookup used in the native loop.
// Both the forward recurrence and reverse path must see the same letters.
// The CLI binds one immutable scoring matrix for the entire process.
template<typename Sv> static bool compatible() {
    static const bool result = [] {
        for (int a = 0; a < AMINO_ACID_COUNT; ++a) {
#ifdef __SSSE3__
            ::DISPATCH_ARCH::SwipeProfile<Sv> profile;
            profile.set(Sv(a));
#endif
            for (int b = 0; b < AMINO_ACID_COUNT; ++b) {
                const int val = score_matrix.matrix8()[a*32+b];
#ifdef __SSSE3__
                if (extract_channel(profile.get(Letter(b)),0) != val) return false;
#endif
                if (score_matrix.matrix32()[a*32+b] != val) return false;
            }
        }
        return true;
    }();
    return result;
}

static bool restore(Hsp& h, const Params& p, const DpTarget& t,
                    const culet::gpu::Result& r, const uint8_t* path) {
    int i = r.i, j = r.j, total = 0;
    if (r.operations <= 0 || r.operations > int(p.query.length()) + int(t.seq.length())) return false;
    for (int k = 0; k < r.operations;) {
        if (i < 0 || j < 0 || total >= r.score) return false;
        const int op = path[k] & 3;
        if (op == 0) {
            const Letter q = p.query[i], s = t.seq[j];
            const int m = score_matrix.matrix32()[int(s)*32 + int(q)];
            total += m + p.composition_bias[i];
            h.push_match(q,s,m > 0);
            --i; --j; ++k;
        } else {
            if (op > 2) return false;
            const int first = k;
            do {
                if (k >= r.operations || (path[k] & 3) != op) return false;
            } while (!(path[k++] & 4));
            const int n = k - first;
            if (n > (op == 1 ? i : j) + 1) return false;
            h.push_gap(op == 1 ? op_insertion : op_deletion, n, t.seq.data() + j);
            if (op == 1) i -= n; else j -= n;
            total -= 11+n;
        }
    }
    if (total != r.score) return false;
    h.query_range.begin_ = i+1;
    h.subject_range.begin_ = j+1;
    h.transcript.reverse();
    h.transcript.push_terminator();
    h.subject_source_range = h.subject_range;
    h.query_source_range = h.query_range;
    h.approx_id = h.approx_id_percent(p.query,t.seq);
    return true;
}

template<class Sv, class It>
static bool attempt(It begin, It end, Params& p, int bin,
                    std::list<Hsp>& out, TargetVec& overflow) {
    using namespace culet::gpu;
    constexpr int lanes = ::DISPATCH_ARCH::ScoreTraits<Sv>::CHANNELS;
    constexpr int ceiling = sizeof(typename ::DISPATCH_ARCH::ScoreTraits<Sv>::Score)==1 ? 255 : 65535;
    constexpr int maxText = 8 << 20;
    constexpr int maxPath = 8 << 20;
    constexpr int maxTape = 32 << 20;
    const bool trace = p.v != HspValues::NONE;
    const auto count = end - begin;
    const int m = p.query.length();
    if (count <= 0 || count > 4096 || m <= 0 || m > maxText/2
        || p.reverse_targets || !p.composition_bias || p.flags != Flags::NONE
        || align_mode.query_translated || bin < 0 || bin > 1
        || config.cbs_matrix_scale != 1 || score_matrix.gap_open() != 11
        || score_matrix.gap_extend() != 1 || score_matrix.name() != "BLOSUM62"
        || !config.matrix_file.empty() || !compatible<Sv>()) return false;

    // Sort has already run. Reconstruct the SIMD group envelope BEFORE
    // queuing tasks. Skip overflow or unsupported groups as one whole bin.
    if (culet::engine == culet::Engine::automatic && count < 8) return false;
    int64_t work = 0, textBytes = 2*m, pathBytes = 0;
    Batch batch{};
    batch.bands.reserve(size_t(count));
    batch.length = m;
    batch.ceiling = ceiling;
    batch.substitution = score_matrix.matrix8();
    for (auto block = begin; block != end;) {
        const auto limit = block + std::min<ptrdiff_t>(lanes,end-block);
        int w = 0;
        for (auto i = block; i != limit; ++i) {
            if (i->adjusted_matrix() || i->carry_over.i1 || i->seq.length() <= 0
                || i->seq.length() > maxText || i->d_begin < 1 - i->seq.length()
                || i->d_end > m || i->d_end <= i->d_begin) return false;
            w = std::max(w,int(i->band()));
        }
        if (w > 256 || (trace && w > ceiling)) return false;
        Band b{};
        b.width = w;
        for (auto i = block; i != limit; ++i) {
            const int skip = w - i->band();
            b.cuts[skip>>5] |= uint32_t(1) << (skip & 31);
        }
        for (auto i = block; i != limit; ++i) {
            b.diagonal = i->d_end - w;
            b.skip = w - i->band();
            b.subject = int(textBytes);
            b.n = int(i->seq.length());
            b.begin = std::max(0,1 - int(i->d_end));
            b.end = std::min(b.n,m - b.diagonal);
            if (b.begin >= b.end) return false;
            textBytes += b.n;
            work += int64_t(w) * (b.end-b.begin);
            if (textBytes > maxText || work >= config.swipe_task_size) return false;
            b.trace = b.path = -1;
            if (trace) {
                if (work > maxTape || pathBytes + m + b.n > maxPath) return false;
                b.trace = batch.trace_bytes;
                batch.trace_bytes = int(work);
                b.path = int(pathBytes);
                pathBytes += m+b.n;
            }
            batch.bands.push_back(b);
        }
        block = limit;
    }
    // Auto is a conservative launch/transfer policy, never a score gate.
    // Counters count only scheduled jobs, not observed execution time.
    const int64_t wire = textBytes + pathBytes + 1024 + count*(sizeof(Band)+sizeof(Result)+16);
    if (culet::engine == culet::Engine::automatic && (work < 262144 || work < 8*wire))
        return false;
    batch.letters.reserve(size_t(textBytes));
    for (int i = 0; i < m; ++i) {
        const auto q = p.query[i];
        if (unsigned(q) >= AMINO_ACID_COUNT) return false;
        // A negative virtual target column in a SIMD group reads the
        // SUPER_HARD_MASK row. We omit those columns only if their best
        // possible local contribution from zero remains zero.
        if (int(batch.substitution[SUPER_HARD_MASK*32+int(q)]) + p.composition_bias[i] > 0)
            return false;
        batch.letters.push_back(q);
    }
    batch.letters.insert(batch.letters.end(), p.composition_bias, p.composition_bias + m);
    for (auto it = begin; it != end; ++it) {
        for (int j = 0; j < it->seq.length(); ++j)
            if (unsigned(it->seq.data()[j]) >= AMINO_ACID_COUNT) return false;
        batch.letters.insert(batch.letters.end(),it->seq.data(),it->seq.end());
    }
    batch.paths.resize(size_t(pathBytes));
    batch.results.resize(size_t(count));
    if (!execute(batch)) return false;
    std::list<Hsp> accepted;
    TargetVec retry;
    for (size_t k = 0; k < batch.results.size(); ++k) {
        const auto& t = begin[k];
        const auto& b = batch.bands[k];
        const auto& r = batch.results[k];
        if (r.score == ceiling) { retry.push_back(t); continue; }
        if (r.score <= 0) continue;
        if (r.score > ceiling || r.j < b.begin || r.j >= b.end || r.i < 0 || r.i >= m ||
            r.operations < 0) return false;
        const double ev = score_matrix.evalue(r.score,m,t.true_target_len);
        if (!score_matrix.report_cutoff(r.score,ev)) continue;
        Hsp h(trace);
        h.score = r.score; h.frame = p.frame.index();
        h.swipe_target = t.target_idx; h.swipe_bin = bin;
        h.d_begin = t.d_begin; h.d_end = t.d_end;
        h.evalue = ev;
        h.bit_score = score_matrix.bitscore(h.score);
        h.corrected_bit_score = score_matrix.bitscore_corrected(h.score,m,t.true_target_len);
        h.target_seq = t.seq;
        // First pass uses DummyRowCounter. Preserve its synthetic row.
        h.query_range.end_ = (trace ? r.i : b.diagonal + r.j) + 1;
        h.subject_range.end_ = r.j+1;
        h.query_source_range = h.query_range;
        h.subject_source_range = h.subject_range;
        if (trace && !restore(h,p,t,r,batch.paths.data() + b.path)) return false;
        accepted.push_back(std::move(h));
    }
    // Nothing observable has been committed until every job is recoverable.
    out.splice(out.end(),accepted);
    overflow = std::move(retry);
    return true;
}
} // namespace DeviceDispatch
}}} // namespace DP::BandedSwipe::DISPATCH_ARCH
