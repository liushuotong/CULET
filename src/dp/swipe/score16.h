// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
// This header belongs to the architecture-specific SWIPE translation unit.
// No changes to the dispatcher, sorting, or public object layouts.
#if ARCH_AVX2_KERNELS && defined(STRICT_BAND) && defined(SEQ_MASK) && !defined(DP_STAT) && ARCH_ID == 2
#define CULET_SCORE16 1

#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include "banded_matrix.h"
#include "target_iterator.h"
#include "culet/dp_envelope.h"
#include "util/data_structures/range_partition.h"

namespace DP::BandedSwipe::DISPATCH_ARCH::Score16 {

using Vec = ::DISPATCH_ARCH::ScoreVector<int16_t, SHRT_MIN>;
using Word = __m256i;
using Targets16 = ::DISPATCH_ARCH::TargetIterator<Vec>;
using Parts = RangePartition<16, int16_t>;
using Bias = ::CBSBuffer<Vec, const int8_t*>;

enum class Mode { optimized, legacy, verify };
inline Mode mode() {
    static const Mode value = [] {
        const char* s = std::getenv("CULET_DP16");
        if (s && std::strcmp(s, "legacy") == 0) return Mode::legacy;
        if (s && std::strcmp(s, "verify") == 0) return Mode::verify;
        return Mode::optimized;
    }();
    return value;
}

struct Audit {
    uint64_t batches = 0, lanes = 0, columns = 0, short_columns = 0;
    uint64_t rows = 0, short_rows = 0, paired = 0, overflows = 0;
    ~Audit() {
        if (batches)
            std::fprintf(stderr, "CULET_DP16_CHECK\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\n",
                (unsigned long long)batches, (unsigned long long)lanes,
                (unsigned long long)columns, (unsigned long long)short_columns,
                (unsigned long long)rows, (unsigned long long)short_rows,
                (unsigned long long)paired, (unsigned long long)overflows);
    }
};
inline Audit& audit() { static thread_local Audit stats; return stats; }

FORCE_INLINE Word zero() { return _mm256_set1_epi16(SHRT_MIN); }
FORCE_INLINE Word plus(Word x, Word y) { return _mm256_adds_epi16(x,y); }
FORCE_INLINE Word minus(Word x, Word y) { return _mm256_subs_epi16(x,y); }
FORCE_INLINE Word maximum(Word x, Word y) { return _mm256_max_epi16(x,y); }

// Keep the same raw bytes and initial negative offsets as TargetIterator.
// Expired lanes are not allowed to update their maxima.
struct Panel {
    const Targets16& t;
    alignas(32) int16_t end[16]{};
    int last;
    explicit Panel(const Targets16& ts) : t(ts), last(ts.cols) {
        for (int a = 0; a < t.n_targets; ++a) {
            const int64_t stop = int64_t(t.subject_begin[a].seq.length()) - t.pos[a];
            end[a] = int16_t(std::clamp<int64_t>(stop, 1, last));
        }
    }
    // Transpose sixteen lanes by eight *pairs* of neighbouring columns.
    // Only read complete 16-byte windows. At either clipped end, make an
    // explicit copy of just the live letters and pad the remainder locally.
    Word words[8];
    int start = -16;

    inline __m128i slice(int a, int j) const {
        const int k = t.pos[a] + j;
        const int length = t.subject_begin[a].seq.length();
        if (k >= 0 && k <= length - 16)
            return _mm_loadu_si128(reinterpret_cast<const __m128i*>(t.origins[a] + k));
        if (k <= -16 || k >= length)
            return _mm_set1_epi8(SUPER_HARD_MASK);
        alignas(16) uint8_t bytes[16];
        const int skip = std::max(-k,0), pos = std::max(k,0);
        std::memset(bytes, SUPER_HARD_MASK, sizeof(bytes));
        std::memcpy(bytes+skip, t.origins[a]+pos, std::min(16-skip,length-pos));
        return _mm_load_si128(reinterpret_cast<const __m128i*>(bytes));
    }
    static inline void transpose(const Word* a, Word* out) {
        const Word l0 = _mm256_unpacklo_epi16(a[0],a[1]), h0 = _mm256_unpackhi_epi16(a[0],a[1]);
        const Word l1 = _mm256_unpacklo_epi16(a[2],a[3]), h1 = _mm256_unpackhi_epi16(a[2],a[3]);
        const Word l2 = _mm256_unpacklo_epi16(a[4],a[5]), h2 = _mm256_unpackhi_epi16(a[4],a[5]);
        const Word l3 = _mm256_unpacklo_epi16(a[6],a[7]), h3 = _mm256_unpackhi_epi16(a[6],a[7]);
        const Word x0 = _mm256_unpacklo_epi32(l0,l1), x1 = _mm256_unpackhi_epi32(l0,l1);
        const Word x2 = _mm256_unpacklo_epi32(l2,l3), x3 = _mm256_unpackhi_epi32(l2,l3);
        const Word y0 = _mm256_unpacklo_epi32(h0,h1), y1 = _mm256_unpackhi_epi32(h0,h1);
        const Word y2 = _mm256_unpacklo_epi32(h2,h3), y3 = _mm256_unpackhi_epi32(h2,h3);
        out[0]=_mm256_unpacklo_epi64(x0,x2); out[1]=_mm256_unpackhi_epi64(x0,x2);
        out[2]=_mm256_unpacklo_epi64(x1,x3); out[3]=_mm256_unpackhi_epi64(x1,x3);
        out[4]=_mm256_unpacklo_epi64(y0,y2); out[5]=_mm256_unpackhi_epi64(y0,y2);
        out[6]=_mm256_unpacklo_epi64(y1,y3); out[7]=_mm256_unpackhi_epi64(y1,y3);
    }
    inline Word letters(int j) {
        if (j-start >= 16 || ((j-start)&1)) {
            const __m128i pad = _mm_set1_epi8(SUPER_HARD_MASK);
            Word tmp[8];
            for (int a=0;a<8;++a) {
                const __m128i l = a<t.n_targets ? slice(a,j) : pad;
                const __m128i u = a+8<t.n_targets ? slice(a+8,j) : pad;
                tmp[a]=_mm256_set_m128i(u,l);
            }
            transpose(tmp,words);
            start=j;
        }
        return words[(j-start)/2];
    }
};

// The two bytes of each 16-bit element select substitutions at the same
// target lane in adjacent columns. Each byte sees the same 128-bit table
// half as the upstream low-byte lookup, even for asymmetric custom tables.
struct Profiles {
    Word a[32], b[32];
    Profiles() {
        for (int i = AMINO_ACID_COUNT; i < 32; ++i) a[i] = b[i] = zero();
    }
    template<bool Pair>
    inline void set(Word seq) {
        const Word top = _mm256_set1_epi8(char(0x80));
        const Word flag = _mm256_slli_epi16(_mm256_and_si256(seq,_mm256_set1_epi8(16)),3);
        const Word lo = _mm256_or_si256(seq,flag);
        const Word hi = _mm256_or_si256(seq,_mm256_xor_si256(flag,top));
        const Word bias = _mm256_set1_epi16(score_matrix.bias());
        const auto* m0 = reinterpret_cast<const Word*>(score_matrix.matrix8u_low());
        const auto* m1 = reinterpret_cast<const Word*>(score_matrix.matrix8u_high());
        for (int i = 0; i < AMINO_ACID_COUNT; ++i) {
            const Word packed = _mm256_or_si256(
                _mm256_shuffle_epi8(_mm256_load_si256(m0+i),lo),
                _mm256_shuffle_epi8(_mm256_load_si256(m1+i),hi));
            a[i] = minus(_mm256_and_si256(packed,_mm256_set1_epi16(255)),bias);
            if constexpr (Pair) b[i] = minus(_mm256_srli_epi16(packed,8),bias);
        }
    }
};

struct Winners {
    Word best = zero();
    Word col = _mm256_setzero_si256();
    inline void submit(Word v, int j, Word end) {
        const Word number = _mm256_set1_epi16(int16_t(j));
        const Word update = _mm256_and_si256(_mm256_cmpgt_epi16(end,number),_mm256_cmpgt_epi16(v,best));
        best = _mm256_blendv_epi8(best,v,update);
        col = _mm256_blendv_epi8(col,number,update);
    }
};

struct Costs { Word open, extend; };
struct Column { Word gap = zero(), peak = zero(); };

// Same saturation at every arithmetic step as swipe_cell_update. No
// row counter, ID mask or direction storage is needed in this instantiation.
FORCE_INLINE Word cell(Word diag, Word match, Word bias, Word& horizontal,
                       Column& v, const Costs& cost) {
    const Word candidate = plus(diag,plus(match,bias));
    const Word h = maximum(maximum(candidate,horizontal),v.gap);
    v.peak = maximum(v.peak,h);
    const Word opened = minus(h,cost.open);
    horizontal = maximum(minus(horizontal,cost.extend),opened);
    v.gap = maximum(minus(v.gap,cost.extend),opened);
    return h;
}

// Run the masked prefix or a full unpaired column. A mask is a finite
// signed penalty. Apply it to the vertical state once per segment, including
// empty clipped segments, and to the incoming horizontal and substitution
// terms on each row. The final segment has zero penalties on all real lanes.
template<bool Direct>
inline void prefix(Vec* h, Vec* e, const Sequence& query, const Vec* bias,
                   const Word* profile, Word seq, const Parts& parts, int base,
                   int lo, int hi, Column& v, const Costs& cost) {
    for (int part = 0; part < parts.count(); ++part) {
        const Word mask = _mm256_loadu_si256(reinterpret_cast<const Word*>(parts.mask(part)));
        v.gap = plus(v.gap,mask);
        const int begin = std::max(lo,parts.begin(part));
        const int stop = std::min(hi,parts.end(part));
        for (int k = begin; k < stop; ++k) {
            const int i = base + k;
            const unsigned q = unsigned(query[i]);
            const Word match = Direct ? (q < AMINO_ACID_COUNT ? Vec(q,seq).data_ : zero()) : profile[q];
            Word horizontal = plus(e[k+1].data_,mask);
            h[k].data_ = cell(h[k].data_,plus(match,mask),bias[i].data_,horizontal,v,cost);
            e[k].data_ = horizontal;
        }
    }
}

// Column j at row k and column j+1 at row k-1 consume the same query
// letter and correction. For the latter, the shifted horizontal predecessor
// is the first cell's output, and the diagonal is its preceding row's H.
// Only the second column has to be written back inside the common span.
inline void paired(Vec* h, Vec* e, const Sequence& query, const Vec* bias,
                   const Profiles& prof, int base, int start, int hi, int hi2,
                   Column& left, Column& right, const Costs& cost) {
    Word previous = h[start-1].data_, out_gap = zero();
#if defined(__clang__)
#pragma clang loop unroll_count(2)
#elif defined(__GNUC__)
#pragma GCC unroll 2
#endif
    for (int k = start; k < hi; ++k) {
        const int i = base + k;
        const unsigned q = unsigned(query[i]);
        const Word b = bias[i].data_;
        Word horizontal = e[k+1].data_;
        const Word current = cell(h[k].data_,prof.a[q],b,horizontal,left,cost);
        out_gap = horizontal;
        h[k-1].data_ = cell(previous,prof.b[q],b,horizontal,right,cost);
        e[k-1].data_ = horizontal;
        previous = current;
    }
    if (hi2 == hi) {
        const int i = base + hi;
        Word horizontal = e[hi].data_;
        h[hi-1].data_ = cell(previous,prof.b[unsigned(query[i])],bias[i].data_,horizontal,right,cost);
        e[hi-1].data_ = horizontal;
    } else {
        h[hi-1].data_ = previous;
        e[hi-1].data_ = out_gap;
    }
}


struct Result {
    alignas(32) int16_t scores[16], columns[16];
    void check(int n, const int16_t* ref, const int* cols) const {
        auto& rec = audit();
        ++rec.batches;
        rec.lanes += n;
        for (int a=0; a<n; ++a) {
            if (ref[a]!=scores[a] || cols[a]!=columns[a])
                throw std::runtime_error("CULET DP16 score/endpoint mismatch at lane " + std::to_string(a)
                    + ": " + std::to_string(scores[a]) + "/" + std::to_string(columns[a])
                    + " vs " + std::to_string(ref[a]) + "/" + std::to_string(cols[a]));
            rec.overflows += ref[a]==SHRT_MAX;
        }
    }
};

inline bool eligible(const Targets16& t, const Params& p, int base) {
    if (p.v!=HspValues::NONE || p.reverse_targets || p.swipe_bin!=1
        || flag_any(p.flags, Flags::SEMI_GLOBAL | Flags::FULL_MATRIX)
        || t.n_targets<2 || t.cols<=0 || t.cols>SHRT_MAX || t.cbs_mask()!=0
        || !p.composition_bias || int64_t(p.query.length())-base>INT_MAX)
        return false;
    for (int a=0; a<t.n_targets; ++a) {
        const auto& lane=t.subject_begin[a];
        if (lane.carry_over.i1 || lane.seq.empty() || t.pos[a]>=lane.seq.length()
            || int64_t(t.pos[a])+t.cols>INT_MAX)
            return false;
    }
    return true;
}

static NO_INLINE void run(const Targets16& t, const Sequence& query, const Bias& correction,
        const Parts& parts, Matrix<Vec>& matrix, int origin, Vec open, Vec extend,
        Result& result, Audit* stats, culet::dp_bounds::Frontier* bounds) {
    const int band = matrix.band(), qlen = query.length();
    const int unmasked = parts.begin(parts.count()-1);
    Panel panel(t);
    Word stop = _mm256_load_si256(reinterpret_cast<const Word*>(panel.end));
    const Costs cost{open.data_,extend.data_};
    const Vec* bias = correction.data.data();
    Vec* const h = matrix.score_.begin();
    Vec* const e = matrix.hgap_.begin();
    Profiles prof;
    Winners win;
    const auto retire = [&](int done, Word peak) {
        if (!bounds || !bounds->due(done)) return false;
        alignas(32) int16_t best[16], last[16];
        _mm256_store_si256(reinterpret_cast<Word*>(best), win.best);
        _mm256_store_si256(reinterpret_cast<Word*>(last), peak);
        const bool finished = bounds->freeze(done, best, last,
            [&](int k, int a) { return extract_channel(h[k], a); }, panel.end);
        stop = _mm256_load_si256(reinterpret_cast<const Word*>(panel.end));
        return finished;
    };
    constexpr int direct_limit = 22;
    for (int j=0; j<panel.last;) {
        const int base = origin+j;
        const int lo = std::max(0,-base), hi = std::min(band,qlen-base);
        const int start = std::max(lo,unmasked+1);
        const int hi2 = std::min(band,qlen-base-1);
        const bool short_col = hi-lo < direct_limit;
        Column left;
        if (stats) {
            ++stats->columns;
            stats->rows += hi-lo;
            if (short_col) { ++stats->short_columns; stats->short_rows+=hi-lo; }
        }
        if (short_col || j+1 == panel.last || start>=hi) {
            const Word seq = panel.letters(j);
            if (short_col)
                prefix<true>(h,e,query,bias,nullptr,seq,parts,base,lo,hi,left,cost);
            else {
                prof.set<false>(seq);
                prefix<false>(h,e,query,bias,prof.a,seq,parts,base,lo,hi,left,cost);
            }
            win.submit(left.peak,j,stop);
            ++j;
            if (retire(j,left.peak)) break;
            continue;
        }
        prof.set<true>(panel.letters(j));
        const int lo2 = std::max(0,-base-1);
        if (stats) {
            ++stats->columns; stats->paired+=2;
            stats->rows += hi2-lo2;
            if (hi2-lo2<direct_limit) { ++stats->short_columns; stats->short_rows+=hi2-lo2; }
        }
        Column right;
        if (lo < start) {
            if (unmasked == 0) {
                Word incoming = e[1].data_;
                h[0].data_ = cell(h[0].data_,prof.a[unsigned(query[base])],
                                  bias[base].data_,incoming,left,cost);
                e[0].data_ = incoming;
            } else {
                prefix<false>(h,e,query,bias,prof.a,zero(),parts,base,lo,start,left,cost);
                prefix<false>(h,e,query,bias,prof.b,zero(),parts,base+1,lo2,start-1,right,cost);
            }
        }
        paired(h,e,query,bias,prof,base,start,hi,hi2,left,right,cost);
        win.submit(left.peak,j,stop);
        win.submit(right.peak,j+1,stop);
        j+=2;
        if (retire(j,right.peak)) break;
    }
    _mm256_store_si256(reinterpret_cast<Word*>(result.scores),win.best);
    _mm256_store_si256(reinterpret_cast<Word*>(result.columns),win.col);
}

} // namespace DP::BandedSwipe::DISPATCH_ARCH::Score16
#endif
