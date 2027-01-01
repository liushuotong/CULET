// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

// One surviving lane in a batch can instead process eight consecutive
// query rows at once. Keep this in the existing target-specific translation
// unit so a generic build never executes instructions from another ISA.
#if defined(STRICT_BAND) && ((defined(__SSE4_1__) && defined(__SSSE3__)) || (defined(__aarch64__) && defined(__ARM_NEON)))
#define CULET_SINGLE_BAND_SIMD 1

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include "swipe.h"
#include "../dp.h"
#include "culet/dp_envelope.h"

namespace DP::BandedSwipe::DISPATCH_ARCH::SingleBand {

#if defined(__SSE4_1__) && defined(__SSSE3__)
using Word = __m128i;
static inline Word splat(int16_t x) { return _mm_set1_epi16(x); }
static inline Word maximum(Word x, Word y) { return _mm_max_epi16(x, y); }
static inline Word add(Word x, Word y) { return _mm_adds_epi16(x, y); }
static inline Word sub(Word x, Word y) { return _mm_subs_epi16(x, y); }
static inline Word load(const int16_t* ptr) {
	return _mm_loadu_si128(reinterpret_cast<const Word*>(ptr));
}
static inline void store(int16_t* ptr, Word v) {
	_mm_storeu_si128(reinterpret_cast<Word*>(ptr), v);
}
template<int n>
static inline Word shift(Word before, Word x) {
	return _mm_alignr_epi8(x, before, 2 * (8 - n));
}
static inline Word clip(Word x, int count, Word zero) {
	const Word lane = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7);
	return _mm_blendv_epi8(zero, x, _mm_cmpgt_epi16(splat(int16_t(count)), lane));
}
static inline int peak(Word x) {
	// 0x7fff - x maps signed int16 to reversed unsigned order.
	const Word rev = _mm_sub_epi16(splat(SHRT_MAX), x);
	return SHRT_MAX - _mm_extract_epi16(_mm_minpos_epu16(rev), 0);
}
template<bool byte>
static inline Word substitution(const int8_t* row, const Letter* q, const int8_t* bias) {
	const Word idx = _mm_and_si128(_mm_loadl_epi64(reinterpret_cast<const Word*>(q)), _mm_set1_epi8(31));
	const Word low = _mm_shuffle_epi8(_mm_loadu_si128(reinterpret_cast<const Word*>(row)), idx);
	const Word high = _mm_shuffle_epi8(_mm_loadu_si128(reinterpret_cast<const Word*>(row + 16)), idx);
	const Word val = _mm_blendv_epi8(low, high, _mm_cmpgt_epi8(idx, _mm_set1_epi8(15)));
	const Word corr = _mm_loadl_epi64(reinterpret_cast<const Word*>(bias));
	if constexpr (byte)
		return _mm_cvtepi8_epi16(_mm_adds_epi8(val, corr));
	else
		return add(_mm_cvtepi8_epi16(val), _mm_cvtepi8_epi16(corr));
}
#else
using Word = int16x8_t;
static inline Word splat(int16_t x) { return vdupq_n_s16(x); }
static inline Word maximum(Word x, Word y) { return vmaxq_s16(x, y); }
static inline Word add(Word x, Word y) { return vqaddq_s16(x, y); }
static inline Word sub(Word x, Word y) { return vqsubq_s16(x, y); }
static inline Word load(const int16_t* ptr) { return vld1q_s16(ptr); }
static inline void store(int16_t* ptr, Word v) { vst1q_s16(ptr, v); }
template<int n>
static inline Word shift(Word before, Word x) {
	return vextq_s16(before, x, 8 - n);
}
static inline Word clip(Word x, int count, Word zero) {
	const int16x8_t lane = {0, 1, 2, 3, 4, 5, 6, 7};
	return vbslq_s16(vcltq_s16(lane, splat(int16_t(count))), x, zero);
}
static inline int peak(Word x) { return vmaxvq_s16(x); }
template<bool byte>
static inline Word substitution(const int8_t* row, const Letter* q, const int8_t* bias) {
	const uint8x8_t idx = vand_u8(vld1_u8(reinterpret_cast<const uint8_t*>(q)), vdup_n_u8(31));
	int8x16x2_t table;
	table.val[0] = vld1q_s8(row);
	table.val[1] = vld1q_s8(row + 16);
	const int8x8_t val = vqtbl2_s8(table, idx);
	const int8x8_t corr = vld1_s8(bias);
	if constexpr (byte)
		return vmovl_s8(vqadd_s8(val, corr));
	else
		return vaddl_s8(val, corr);
}
#endif

// The x86 profile normally performs a shuffle of a query-indexed row.
// Ask that same implementation for its values, including stop/ambiguity
// symbols and any byte bias. Do not assume the two matrix axes commute.
template<typename Sv>
struct Rows {
	const int8_t* get(unsigned symbol) {
#ifdef __SSSE3__
		const uint32_t bit = uint32_t(1) << symbol;
		if (!(ready & bit)) {
			::DISPATCH_ARCH::SwipeProfile<Sv> original;
			original.set(Sv(static_cast<int>(symbol)));
			for (int q = 0; q < AMINO_ACID_COUNT; ++q) {
				const int value = extract_channel(original.get(Letter(q)), 0);
				if (value < SCHAR_MIN || value > SCHAR_MAX)
					return nullptr;
				rows[symbol][q] = int8_t(value);
			}
			ready |= bit;
		}
		return rows[symbol];
#else
		// NEON takes the target-indexed row through the transpose path.
		return score_matrix.matrix8() + symbol * 32;
#endif
	}
#ifdef __SSSE3__
	alignas(16) int8_t rows[AMINO_ACID_COUNT][32] = {};
	uint32_t ready = 0;
#endif
};

// Eligible groups have exactly one target. The only live lane therefore
// starts at band offset zero, with no finite out-of-band penalty or left
// padding from another lane. The first target column may be nonzero.
template<typename Sv>
static bool score(const DpTarget& target, Params& p,
	typename ::DISPATCH_ARCH::ScoreTraits<Sv>::Score& best, int& best_col,
	culet::dp_bounds::Frontier* bounds) {
	using Traits = ::DISPATCH_ARCH::ScoreTraits<Sv>;
	using Score = typename Traits::Score;
	constexpr bool byte = std::is_same_v<Score, int8_t>;
	constexpr int max_band = 256;
	const int band = target.band(), qlen = p.query.length(), tlen = target.seq.length();
	if (p.v != HspValues::NONE || p.reverse_targets || p.swipe_bin != (byte ? 0 : 1)
		|| flag_any(p.flags, Flags::FULL_MATRIX | Flags::SEMI_GLOBAL)
		|| target.adjusted_matrix() || target.carry_over.i1 != 0
		|| score_matrix.gap_open() != 11 || score_matrix.gap_extend() != 1
		|| config.cbs_matrix_scale != 1 || !p.composition_bias
		|| band < 16 || band > max_band || target.cols <= 0
		|| qlen <= 0 || tlen <= 0 || qlen > INT_MAX - max_band
		|| target.d_begin < 1 - tlen || target.d_end > qlen)
		return false;
	const int pos = std::max(0, 1 - target.d_end);
	const int first = target.d_begin + pos;
	const int cols = std::min(qlen - first, tlen - pos);
	if (cols != target.cols)
		return false;
	const int last_row = std::min(qlen, first + cols - 1 + band);
	for (int i = std::max(0, first); i < last_row; ++i)
		if (unsigned(p.query[i]) >= AMINO_ACID_COUNT)
			return false;

	// Encode local zero as INT16_MIN. A saturating subtraction then
	// implements max(0,H-penalty) without changing the comparison order.
	// The byte path applies the original signed byte saturation to
	// substitution+bias and caps the resulting score at encoded 255.
	const Word zero = splat(SHRT_MIN), go = splat(12), ge = splat(1);
	alignas(16) int16_t h[max_band + 8], gap[max_band + 8];
	std::fill_n(h, band + 8, int16_t(SHRT_MIN));
	std::fill_n(gap, band + 8, int16_t(SHRT_MIN));
	Rows<Sv> table;
	int highest = SHRT_MIN, column = 0, previous_peak = 0;
#ifdef DP_STAT
	uint64_t net = 0, gross = 0;
#endif
	for (int j = 0; j < cols; ++j) {
		if (bounds && previous_peak == 0) {
			// A slot entering at the top has never been live. A slot that
			// already left at the bottom will never be read again.
			j = bounds->skip_zero(j, previous_peak);
			if (j == cols) break;
		}
		const unsigned symbol = uint8_t(target.seq.data()[pos + j]);
		if (symbol >= AMINO_ACID_COUNT)
			return false;
		const int8_t* row = table.get(symbol);
		if (!row)
			return false;
		const int origin = first + j;
		const int begin = std::max(0, origin), end = std::min(qlen, origin + band);
		Word carry = zero, col_best = zero;
#ifdef DP_STAT
		net += end - begin;
		gross += (end - begin + 7) & ~7;
#endif
		for (int i = begin; i < end; i += 8) {
			const int k = i - origin, remaining = end - i;
			const Letter* query = p.query.data() + i;
			const int8_t* bias = p.composition_bias + i;
			Letter tail_q[8];
			int8_t tail_bias[8];
			if (qlen - i < 8) {
				// No read past the original sequence, even at a clipped edge.
				std::fill_n(tail_q, 8, Letter(0));
				std::fill_n(tail_bias, 8, int8_t(0));
				std::copy_n(query, qlen - i, tail_q);
				std::copy_n(bias, qlen - i, tail_bias);
				query = tail_q;
				bias = tail_bias;
			}
			const Word horizontal = load(gap + k + 1);
			Word diagonal = add(load(h + k), substitution<byte>(row, query, bias));
			if constexpr (byte) {
				const Word cap = splat(SHRT_MIN + UCHAR_MAX);
				// min(diagonal,cap), in the same signed storage as the gaps.
#if defined(__SSE4_1__) && defined(__SSSE3__)
				diagonal = _mm_min_epi16(diagonal, cap);
#else
				diagonal = vminq_s16(diagonal, cap);
#endif
			}
			// A = max(diagonal,horizontal). With go >= ge, the vertical
			// recurrence reduces to V[i+1]=max(0,A[i]-go,V[i]-ge).
			// The three scans cover predecessors 1, 2 and 4 rows away.
			const Word a = maximum(diagonal, horizontal);
			Word vertical = shift<1>(carry, sub(a, go));
			vertical = maximum(vertical, shift<1>(zero, sub(vertical, ge)));
			vertical = maximum(vertical, shift<2>(zero, sub(vertical, splat(2))));
			vertical = maximum(vertical, shift<4>(zero, sub(vertical, splat(4))));
			Word current = maximum(a, vertical);
			const Word opened = sub(current, go);
			carry = maximum(sub(vertical, ge), opened);
			Word next_gap = maximum(sub(horizontal, ge), opened);
			if (remaining < 8) {
				current = clip(current, remaining, zero);
				next_gap = clip(next_gap, remaining, zero);
			}
			store(h + k, current);
			store(gap + k, next_gap);
			col_best = maximum(col_best, current);
		}
		const int col_score = peak(col_best);
		previous_peak = col_score - SHRT_MIN;
		if (col_score > highest) {
			highest = col_score;
			column = j;
		}
		if (bounds && bounds->due(j + 1) &&
			(highest - SHRT_MIN == Traits::max_int_score() ||
			bounds->stop(0, j + 1, highest - SHRT_MIN, col_score - SHRT_MIN,
				[&](int k) { return int(h[k]) - SHRT_MIN; })))
			break;
	}
#ifdef DP_STAT
	p.stat.inc(Statistics::GROSS_DP_CELLS, gross);
	p.stat.inc(Statistics::NET_DP_CELLS, net);
#endif
	best = static_cast<Score>(highest - SHRT_MIN + Traits::zero_score());
	best_col = column;
	return true;
}

} // namespace DP::BandedSwipe::DISPATCH_ARCH::SingleBand
#endif
