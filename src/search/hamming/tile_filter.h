// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include "basic/shape.h"
#include "finger_print.h"
#include "hit_field.h"
#include "culet/bitmap.h"

namespace Search { namespace DISPATCH_ARCH { namespace FingerprintTile {

using ::DISPATCH_ARCH::FingerPrint;
using Bytes = std::array<char, 48>;

// A sparse word has too few reuses to amortize transposing 48 columns.
// Keep all 48 equality bits and ask whether the 11th bit exists.
static inline bool use_direct(unsigned threshold) noexcept {
#if defined(CULET_BITMAP_X86) && defined(__AVX2__) && defined(__BMI2__)
	return threshold==11 && culet::bitmap::enabled() && culet::bitmap::bmi2();
#else
	(void)threshold;
	return false;
#endif
}
static inline bool direct11(const Bytes& a,const Bytes& b) noexcept {
#if defined(CULET_BITMAP_X86) && defined(__AVX2__) && defined(__BMI2__)
	const auto a0=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(a.data()));
	const auto a1=_mm_loadu_si128(reinterpret_cast<const __m128i*>(a.data()+32));
	const auto b0=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b.data()));
	const auto b1=_mm_loadu_si128(reinterpret_cast<const __m128i*>(b.data()+32));
	const uint32_t lo=uint32_t(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a0,b0)));
	const uint32_t hi=uint32_t(_mm_movemask_epi8(_mm_cmpeq_epi8(a1,b1)));
	return culet::bitmap::at_least64<11>((uint64_t(hi)<<32)|lo);
#else
	return FingerPrint(a).match(FingerPrint(b))>=11;
#endif
}

#ifdef SEQ_MASK
static NO_INLINE void threshold_word(const Bytes* queries,size_t nq,const Bytes* targets,
	size_t n,HitField& hits,size_t word) {
	culet::bitmap::NormalPanel panel;
	for (unsigned j=0;j<n;++j) panel.add(j,targets[j].data());
	for (size_t i=0;i<nq;++i) hits.row(i)[word]=panel.select(queries[i].data());
}
#endif

// A row word corresponds to the original tile's columns [base, base+64).
// Unused high bits are always zero, including on a reused HitField.
static inline uint64_t match_word(const Bytes& query, const Bytes* targets,
	size_t n, unsigned threshold) {
	const FingerPrint q(query);
	uint64_t bits = 0;
	for (size_t j = 0; j < n; ++j)
		bits |= uint64_t(q.match(FingerPrint(targets[j])) >= threshold) << j;
	return bits;
}

static void dense_word(const Bytes* queries, size_t nq, const Bytes* targets,
	size_t n, unsigned threshold, HitField& hits, size_t word) {
	size_t i = 0;
	for (; i + 4 <= nq; i += 4) {
		const FingerPrint a(queries[i]), b(queries[i + 1]), c(queries[i + 2]), d(queries[i + 3]);
		uint64_t ma = 0, mb = 0, mc = 0, md = 0;
		for (size_t j = 0; j < n; ++j) {
			const FingerPrint t(targets[j]);
			ma |= uint64_t(a.match(t) >= threshold) << j;
			mb |= uint64_t(b.match(t) >= threshold) << j;
			mc |= uint64_t(c.match(t) >= threshold) << j;
			md |= uint64_t(d.match(t) >= threshold) << j;
		}
		hits.row(i)[word] = ma;
		hits.row(i + 1)[word] = mb;
		hits.row(i + 2)[word] = mc;
		hits.row(i + 3)[word] = md;
	}
	for (; i < nq; ++i)
		hits.row(i)[word] = match_word(queries[i], targets, n, threshold);
}

// PARALLAX-style necessary condition, using all 48 DIAMOND positions.
// For each position OR the classes of all targets, including padding and
// delimiters. An equal byte necessarily belongs to its query class. Aliasing
// in a build without SEQ_MASK can only raise this upper bound.
struct PositionSets {
	uint32_t present[48] = {};

	static uint32_t member(char x) noexcept {
		return uint32_t(1) << (static_cast<unsigned char>(x) & 31u);
	}

	void add(const Bytes& target) noexcept {
		for (size_t k = 0; k < target.size(); ++k)
			present[k] |= member(target[k]);
	}

	bool possible(const Bytes& query, unsigned threshold) const noexcept {
		unsigned upper = 0;
		for (size_t k = 0; k < query.size(); ++k)
			upper += (present[k] & member(query[k])) != 0;
		return upper >= threshold;
	}
};

// Only the complete union can reject a row. Sampling decides which exact
// kernel to use. Stop building unions as soon as a word is too dense.
static NO_INLINE bool screened_word(const Bytes* queries, size_t nq, const Bytes* targets,
	size_t n, unsigned threshold, HitField& hits, size_t word) {
	PositionSets sets;
	constexpr size_t sample = 8;
	// A partial union may select the dense fallback early, never reject.
	// Adding targets only increases the bound.
	for (size_t j = 0; j < n;) {
		const size_t end = j ? n : std::min(n, sample);
		for (; j < end; ++j)
			sets.add(targets[j]);
		unsigned rejected = 0;
		for (size_t i = 0; i < sample; ++i)
			rejected += !sets.possible(queries[i * nq / sample], threshold);
		if (rejected < sample / 4)
			return false;
	}
	for (size_t i = 0; i < nq; ++i)
		hits.row(i)[word] = sets.possible(queries[i], threshold)
			? match_word(queries[i], targets, n, threshold) : 0;
	return true;
}

static bool turan_enabled() {
	static const bool enabled = [] {
		const char* v = std::getenv("CULET_TURAN");
		return v && std::strcmp(v, "1") == 0;
	}();
	return enabled;
}

// Each position appears in exactly one of ten groups. Put one of the ten
// seed positions in each group to avoid indexing pairs of seed positions.
// Any eleven matches include a pair in a single group. Eight groups of
// five and two of four require 92 pairs; process one inverted list at a
// time, reusing the output bitmap as the candidate union.
static NO_INLINE bool turan_tile(const Bytes* queries, size_t nq, const Bytes* targets, size_t nt,
	unsigned threshold, const Shape& shape, HitField& hits) {
	uint8_t groups[10][5];
	unsigned anchors = 0, other = 0;
	for (unsigned k = 0; k < 48; ++k) {
		if (k >= 16 && ((shape.mask_ >> (k - 16)) & 1u))
			groups[anchors++][0] = static_cast<uint8_t>(k);
		else {
			groups[other % 10][1 + other / 10] = static_cast<uint8_t>(k);
			++other;
		}
	}
	const size_t words = hits.words_per_query();
	std::fill_n(hits.row(0), nq * words, uint64_t(0));
	size_t budget = nq * nt / 2;
	uint16_t head[32 * 32], next[1024];
	for (unsigned group = 0; group < 10; ++group) {
		const unsigned size = group < 8 ? 5 : 4;
		for (unsigned u = 0; u + 1 < size; ++u) {
			for (unsigned v = u + 1; v < size; ++v) {
				const unsigned x = groups[group][u], y = groups[group][v];
				auto tag = [x, y](const Bytes& f) {
					return ((static_cast<unsigned char>(f[x]) & 31u) << 5)
						| (static_cast<unsigned char>(f[y]) & 31u);
				};
				std::fill_n(head, 32 * 32, uint16_t(0));
				for (size_t j = 0; j < nt; ++j) {
					const unsigned key = tag(targets[j]);
					next[j] = head[key];
					head[key] = static_cast<uint16_t>(j + 1);
				}
				for (size_t i = 0; i < nq; ++i) {
					for (unsigned p = head[tag(queries[i])]; p; p = next[p - 1]) {
						// Bound duplicate postings as well as unique candidates.
						// On fallback the exact kernel overwrites every word.
						if (!budget)
							return false;
						--budget;
						const unsigned j = p - 1;
						hits.row(i)[j >> 6] |= uint64_t(1) << (j & 63);
					}
				}
			}
		}
	}
	for (size_t i = 0; i < nq; ++i) {
		const FingerPrint q(queries[i]);
		uint64_t* row = hits.row(i);
		for (size_t w = 0; w < words; ++w) {
			uint64_t candidates = row[w], keep = 0;
			while (candidates) {
				const unsigned bit = ctz(candidates);
				const FingerPrint t(targets[w * 64 + bit]);
				keep |= uint64_t(q.match(t) >= threshold) << bit;
				candidates &= candidates - 1;
			}
			row[w] = keep;
		}
	}
	return true;
}

static void filter(const Bytes* queries, size_t nq, const Bytes* targets, size_t nt,
	unsigned threshold, const Shape& shape, HitField& hits) {
	hits.init_words(nq, nt);
	if (nq >= 256 && nt >= 256 && nq <= 1024 && nt <= 1024 && turan_enabled()
		&& threshold >= 11 && shape.weight_ == 10 && shape.length_ <= 32
		&& popcount32(shape.mask_) == 10
		&& turan_tile(queries, nq, targets, nt, threshold, shape, hits))
		return;
	bool screen = nq >= 128 && nt >= 64;
	for (size_t j = 0; j < nt; j += 64) {
		const size_t n = std::min<size_t>(64, nt - j);
#ifdef SEQ_MASK
		if (threshold==11 && nq>=64 && n>=32 && culet::bitmap::enabled()) {
			threshold_word(queries,nq,targets+j,n,hits,j/64);
			if (culet::bitmap::tracing()) {
				auto& c=culet::bitmap::local;
				++c.built; c.blocks+=nq; c.pairs+=nq*n;
			}
			continue;
		}
#endif
		if (use_direct(threshold)) {
			for (size_t i=0;i<nq;++i) {
				uint64_t keep=0;
				for (size_t k=0;k<n;++k)
					keep|=uint64_t(direct11(queries[i],targets[j+k]))<<k;
				hits.row(i)[j/64]=keep;
			}
			if (culet::bitmap::tracing()) culet::bitmap::local.single+=nq*n;
			continue;
		}
		if (screen && screened_word(queries, nq, targets + j, n, threshold, hits, j / 64))
			continue;
		screen = false;
		dense_word(queries, nq, targets + j, n, threshold, hits, j / 64);
	}
}

}}} // namespace Search::DISPATCH_ARCH::FingerprintTile
