/****
DIAMOND protein sequence aligner
Copyright (C) 2012-2026 Benjamin J. Buchfink

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
****/
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once
#include "search/search.h"
#include "finger_print.h"
#include "tile_filter.h"
#include "culet/fingerprint_reuse.h"
#include <memory>

using std::array;
using ::DISPATCH_ARCH::FingerPrint;

namespace Search { namespace DISPATCH_ARCH {

static void all_vs_all(const array<char, 48>* __restrict a, uint_fast32_t na, const array<char, 48>* __restrict b, uint_fast32_t nb, HitField& out, const unsigned hamming_filter_id) {
	const uint_fast32_t na2 = na & ~uint_fast32_t(3);
	uint_fast32_t i = 0;
	for (; i < na2; i += 4) {
		const FingerPrint e1(a[i]);
		const FingerPrint e2(a[i + 1]);
		const FingerPrint e3(a[i + 2]);
		const FingerPrint e4(a[i + 3]);
		for (uint_fast32_t j = 0; j < nb; ++j) {
			const FingerPrint fb(b[j]);
			out.set(i, j, e1.match(fb) >= hamming_filter_id);
			out.set(i + 1, j, e2.match(fb) >= hamming_filter_id);
			out.set(i + 2, j, e3.match(fb) >= hamming_filter_id);
			out.set(i + 3, j, e4.match(fb) >= hamming_filter_id);
		}
	}
	for (; i < na; ++i) {
		const FingerPrint e(a[i]);
		for (uint_fast32_t j = 0; j < nb; ++j)
			out.set(i, j, e.match(FingerPrint(b[j])) >= hamming_filter_id);
	}
}

template<typename SeedLoc>
static void FLATTEN stage1(const SeedLoc* __restrict q, uint_fast32_t nq, const SeedLoc* __restrict s, uint_fast32_t ns, WorkSet& work_set)
{
	work_set.stats.inc(Statistics::SEED_HITS, uint64_t(nq) * ns);
	const unsigned threshold = work_set.cfg.hamming_filter_id;
	if (work_set.fast_fingerprints && nq == 1 && ns == 1) {
		// Match the only pair without constructing scratch vectors or a
		// bitmap. A one-column tile always takes the scalar window path.
		alignas(16) array<char, 48> fq, fs;
		FingerPrint::load(work_set.cfg.query->seqs().data(*q), &fq);
		FingerPrint::load(work_set.cfg.target->seqs().data(*s), &fs);
		const bool direct=FingerprintTile::use_direct(threshold);
		if (direct && culet::bitmap::tracing()) ++culet::bitmap::local.single;
		if (direct ? FingerprintTile::direct11(fq,fs) : FingerPrint(fq).match(FingerPrint(fs)) >= threshold) {
			work_set.stats.inc(Statistics::TENTATIVE_MATCHES1);
			const uint_fast32_t column = 0;
			search_query_offset(*q, s, &column, &column + 1, 0, work_set);
		}
		return;
	}
#ifdef __APPLE__
	thread_local Container vq, vs;
#else
	Container& vq = work_set.vq, & vs = work_set.vs;
#endif

	const uint_fast32_t tile_size = config.tile_size;
	::DISPATCH_ARCH::load_fps(s, ns, vs, work_set.cfg.target->seqs());
	::DISPATCH_ARCH::load_fps(q, nq, vq, work_set.cfg.query->seqs());
	const uint_fast32_t qs = (uint_fast32_t)vq.size(), ss = (uint_fast32_t)vs.size();
	std::unique_ptr<culet::fingerprint::Scope> reuse;
	bool grouped = false;
	if (work_set.fast_fingerprints && culet::fingerprint::reuse_enabled()) {
		try {
			reuse=std::make_unique<culet::fingerprint::Scope>();
			grouped = reuse->classes.build(vq.data(), qs, vs.data(), ss,
				[threshold](const array<char, 48>& a, const array<char, 48>& b) {
					return FingerPrint(a).match(FingerPrint(b)) >= threshold;
				});
		}
		catch (const std::bad_alloc&) {
			reuse.reset();
		}
	}
	for (uint_fast32_t i = 0; i < qs; i += tile_size) {
		for (uint_fast32_t j = 0; j < ss; j += tile_size) {
			const uint_fast32_t tq = std::min(tile_size, qs - i);
			const uint_fast32_t ts = std::min(tile_size, ss - j);
			if (grouped) {
				work_set.hits.init_words(tq, ts);
				for (size_t r = 0; r < tq; ++r)
					reuse->classes.copy_row(i + r, j, ts, work_set.hits.row(r));
			}
			else if (work_set.fast_fingerprints)
				FingerprintTile::filter(vq.data() + i, tq, vs.data() + j, ts,
					threshold, shapes[work_set.shape_id], work_set.hits);
			else {
				work_set.hits.init(tq, ts);
				all_vs_all(vq.data() + i, tq, vs.data() + j, ts, work_set.hits, threshold);
			}
			search_tile(work_set.hits, i, j, q, s, 0, work_set);
		}
	}
}

}}
