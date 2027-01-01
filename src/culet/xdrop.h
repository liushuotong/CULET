// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "policy.h"
#include "util/simd.h"
#include "basic/sequence.h"
#include "stats/score_matrix.h"
#include "util/geo/diagonal_segment.h"
#include <algorithm>
#include <climits>
#include <cstdint>

namespace culet::xdrop {
#if defined(__SSE2__) || (defined(__aarch64__) && defined(__ARM_NEON))
// Evaluate eight *ordered* residues at a time. Prefix sums relative to
// the incoming best are small even for alignments whose total exceeds
// 16 bits. At block entry: 1-X <= deficit <= 0. Eight int8 substitutions
// plus eight int8 corrections change this by at most 2048 in either
// direction. X <= 8192 keeps every sum and drawdown inside int16.
inline bool prefixes(const int16_t* x, int deficit, int drop, int16_t* values, int& gain) {
#ifdef __SSE2__
    __m128i p = _mm_loadu_si128(reinterpret_cast<const __m128i*>(x));
    p = _mm_add_epi16(p, _mm_slli_si128(p,2));
    p = _mm_add_epi16(p, _mm_slli_si128(p,4));
    p = _mm_add_epi16(p, _mm_slli_si128(p,8));
    p = _mm_add_epi16(p,_mm_set1_epi16(int16_t(deficit)));
    __m128i best = _mm_max_epi16(p,_mm_setzero_si128());
    best = _mm_max_epi16(best,_mm_slli_si128(best,2));
    best = _mm_max_epi16(best,_mm_slli_si128(best,4));
    best = _mm_max_epi16(best,_mm_slli_si128(best,8));
    const __m128i stop = _mm_cmpgt_epi16(_mm_sub_epi16(best,p),_mm_set1_epi16(int16_t(drop-1)));
    _mm_storeu_si128(reinterpret_cast<__m128i*>(values),p);
    gain = _mm_extract_epi16(best,7);
    return _mm_movemask_epi8(stop) == 0;
#else
    const int16x8_t zero = vdupq_n_s16(0);
    int16x8_t p = vld1q_s16(x);
    p = vaddq_s16(p,vextq_s16(zero,p,7));
    p = vaddq_s16(p,vextq_s16(zero,p,6));
    p = vaddq_s16(p,vextq_s16(zero,p,4));
    p = vaddq_s16(p,vdupq_n_s16(int16_t(deficit)));
    int16x8_t best = vmaxq_s16(p,zero);
    best = vmaxq_s16(best,vextq_s16(zero,best,7));
    best = vmaxq_s16(best,vextq_s16(zero,best,6));
    best = vmaxq_s16(best,vextq_s16(zero,best,4));
    vst1q_s16(values,p);
    gain = vgetq_lane_s16(best,7);
    return vmaxvq_s16(vsubq_s16(best,p)) < drop;
#endif
}

struct Peak { int score = 0, length = 0; };

template<int step>
inline Peak scan(const Sequence& q, const int8_t* bias, const Sequence& s,
                 int qi, int sj, int n, int drop) {
    const int8_t* matrix = score_matrix.matrix8();
    Peak best;
    int deficit = 0, done = 0;
    while (done < n) {
        int16_t x[8], values[8];
        const int count = std::min(n-done,8);
        int used = 0;
        for (; used < count; ++used) {
            const int a = q[qi+step*used], b = s[sj+step*used];
            if (a == Sequence::DELIMITER || b == Sequence::DELIMITER) break;
            x[used] = int16_t(int(matrix[32*a+b]) + int(bias[qi+step*used]));
        }
        int gain;
        if (used == 8 && prefixes(x,deficit,drop,values,gain)) {
            if (gain > 0) {
                int index = 0;
                while (values[index] != gain) ++index;
                best.score += gain;
                best.length = done + index + 1;
            }
            deficit = values[7] - gain;
        } else {
            // A stopping block is consumed only through the first drop.
            for (int k = 0; k < used; ++k) {
                deficit += x[k];
                if (deficit > 0) {
                    best.score += deficit;
                    best.length = done + k + 1;
                    deficit = 0;
                }
                if (deficit <= -drop) return best;
            }
            if (used < 8) return best;
        }
        qi += step*8;
        sj += step*8;
        done += 8;
    }
    return best;
}
#endif

inline bool segment(const Sequence& q, const int8_t* bias, const Sequence& s,
                    int i, int j, int drop, DiagonalSegment& result) {
#if defined(SEQ_MASK) && (defined(__SSE2__) || (defined(__aarch64__) && defined(__ARM_NEON)))
    if (!enabled() || !bias || drop <= 0 || drop > 8192 ||
        i < 0 || j < 0 || i >= q.length() || j >= s.length() ||
        !config.matrix_file.empty() || config.cbs_matrix_scale != 1 ||
        config.stop_match_score < -128 || config.stop_match_score > 127) return false;
    const int left = std::min(i,j), right = std::min(q.length()-i,s.length()-j);
    if (left+right < 32 || left+right > INT_MAX/256) return false;
    // The original right scan starts at the best left prefix. Subtract
    // that constant from both score and maximum: its drawdown is unchanged.
    const Peak l = scan<-1>(q,bias,s,i-1,j-1,left,drop);
    const Peak r = scan<1>(q,bias,s,i,j,right,drop);
    result = DiagonalSegment(i-l.length,j-l.length,l.length+r.length,l.score+r.score);
    return true;
#else
    return false;
#endif
}
} // namespace culet::xdrop
