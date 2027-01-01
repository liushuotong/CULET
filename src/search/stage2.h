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
#include <limits.h>
#include "search.h"
#include "dp/ungapped.h"
#include "util/sequence/sequence.h"
#include "dp/ungapped_simd.h"
#include "left_most.h"
#include "window_cache.h"
#include "run/config.h"
#include "dp/score_vector.h"
#include "dp/score_vector_int8.h"
#include "data/block/block.h"

using std::vector;
using std::pair;
using std::tie;
using std::numeric_limits;

// #define COUNT_ONLY

namespace Search {
namespace DISPATCH_ARCH {

static const int SHORT_QUERY_LEN = 85;

static int ungapped_cutoff(int query_len, const WorkSet& context) {
#ifdef UNGAPPED_SPOUGE
	return query_len > config.short_query_max_len ? context.cutoff_table(query_len, 50) : context.short_query_ungapped_cutoff;
#else
	if (context.cfg.ungapped_evalue == 0.0)
		return 0;
	else if (query_len <= config.short_query_max_len)
		return context.context.short_query_ungapped_cutoff;
	else if (query_len <= SHORT_QUERY_LEN && align_mode.query_translated)
		return context.cfg.cutoff_table_short(query_len);
	else
		return context.cfg.cutoff_table(query_len);
#endif
}

static int ungapped_window(int query_len) {
	if (query_len <= SHORT_QUERY_LEN && align_mode.query_translated)
		return query_len;
	else
		return config.ungapped_window;
}

static pair<unsigned, Loc> query_data(const PackedLoc q, const SequenceSet& query_seqs, const culet::Positions& index) {
	pair<size_t, size_t> l = index.locate(query_seqs, (uint64_t)q);
	return { (unsigned)l.first, (unsigned)l.second };
}
static pair<unsigned, Loc> query_data(const PackedLocId q, const SequenceSet& query_seqs, const culet::Positions&) {
	return { q.block_id, Loc((int64_t)q.pos - query_seqs.position(q.block_id, 0)) };
}

template<typename SeedLoc>
static void search_query_offset(const SeedLoc& q,
	const SeedLoc* s,
	const uint_fast32_t* hits,
	const uint_fast32_t* hits_end,
	int pivot_code,
	WorkSet& work_set)
{
	constexpr int CHANNELS = ::DISPATCH_ARCH::ScoreTraits<::DISPATCH_ARCH::ScoreVector<int8_t, SCHAR_MIN>>::CHANNELS;
	constexpr int N = CHANNELS > 0 ? CHANNELS : 1;
	const SequenceSet& ref_seqs = work_set.cfg.target->seqs(), &query_seqs = work_set.cfg.query->seqs();
	const Letter* query = query_seqs.data(q);

	const Letter* subjects[N];
	int scores[N];
	std::fill(scores, scores + N, INT_MAX);

	unsigned query_id = UINT_MAX;
	Loc seed_offset = numeric_limits<Loc>::max();
	tie(query_id, seed_offset) = query_data(q, query_seqs, work_set.cfg.query_positions);
	const int query_len = query_seqs.length(query_id);
	const int score_cutoff = ungapped_cutoff(query_len, work_set);
	const int window = ungapped_window(query_len);
	const Sequence query_clipped = Util::Seq::clip(query - window, window * 2, window);
	const int window_left = int(query - query_clipped.data()), window_clipped = (int)query_clipped.length();
	const unsigned sid = work_set.shape_id;
	const bool chunked = work_set.cfg.index_chunks > 1;
	const unsigned hamming_filter_id = work_set.cfg.hamming_filter_id;
	const bool self = config.self && work_set.cfg.current_ref_block == 0;
	const bool skip_left_most = work_set.cfg.minimizer_window || work_set.cfg.sketch_size || config.lin_stage1_query || work_set.cfg.lin_stage1_target;
	int n = 0;
	size_t hit_count = 0;

	const int interval_mod = config.left_most_interval > 0 ? seed_offset % config.left_most_interval : window_left, interval_overhang = std::max(window_left - interval_mod, 0);

	// left_most_filter examines the immutable sequence, masks and partition.
	// It does not depend on whether this or any adjacent window passed scoring.
	// Keep score-first order when the pre-deduplication statistic is requested.
#if defined(COUNT_ONLY) || defined(UNGAPPED_SPOUGE)
	constexpr bool dedup_first = false;
#else
	const bool dedup_first = work_set.fast_fingerprints && !config.debug_log
		&& config.verbosity < 2 && !skip_left_most && score_cutoff != 0;
#endif
	auto keep_position = [&](const Letter* subject) {
		return left_most_filter(query_clipped + interval_overhang, subject + interval_overhang,
			window_left - interval_overhang, shapes[sid].length_, work_set.context,
			sid == 0, sid, score_cutoff, chunked, hamming_filter_id);
	};
#ifdef CULET_WINDOW_CACHE
	// Compact within a query only, preserving the numeric kernel assigned
	// to each lane by the original batch. The final scalar tail is separate.
	if (dedup_first && chunked && !self && hits_end-hits >= 4 &&
			config.shape_mask.empty() && config.stop_match_score==1 &&
			sid<2 && shapes[sid].length_<=15 && WindowCache::mode()!=WindowCache::Mode::legacy) {
		const bool verify = WindowCache::mode()==WindowCache::Mode::verify;
		WindowCache view(query_clipped+interval_overhang, window_left-interval_overhang,
			sid,work_set.context,hamming_filter_id);
		const uint_fast32_t* packed[N];
		int expected[N], pending=0;
		auto flush = [&](bool scalar) {
			if (!pending) return;
			const bool reused = reuse_window_scores(query_clipped.data(), subjects,
				pending, window_clipped, window_left, scalar, UINT64_MAX, scores);
			if (!reused && scalar) {
				for (int j=0; j<pending; ++j)
					scores[j] = ::ungapped_window(query_clipped.data(),subjects[j],window_clipped);
			}
			else if (!reused) {
				// Even a single survivor of a vector batch must stay in the
				// saturating path. Pad with valid pointers, ignore extra lanes.
				for (int j=pending; j<4; ++j) subjects[j]=subjects[0];
				DP::window_ungapped(query_clipped.data(),subjects,std::max(pending,4),window_clipped,scores);
			}
			for (int j=0; j<pending; ++j) {
				if (verify && scores[j]!=expected[j])
					throw std::runtime_error("CULET compacted window score differs");
				if (scores[j]<=score_cutoff) continue;
				const auto& hit = s[*packed[j]];
				work_set.stats.inc(Statistics::TENTATIVE_MATCHES2);
				work_set.stats.inc(Statistics::TENTATIVE_MATCHES3);
				if (work_set.cfg.target_seed_hits)
					work_set.cfg.target_seed_hits->operator[](sid).atomic_set((uint64_t)hit);
				if (!hit_count++) work_set.out->new_query(query_id,seed_offset);
#ifdef HIT_KEEP_TARGET_ID
				work_set.out->write(query_id,(uint64_t)hit,pivot_code==0?(uint16_t)scores[j]:pivot_code,block_id(hit));
#else
				work_set.out->write(query_id,(uint64_t)hit,pivot_code==0?(uint16_t)scores[j]:pivot_code);
#endif
			}
			pending=0;
		};
		for (auto i=hits;i<hits_end;i+=n) {
			n=std::min(N,int(hits_end-i));
			const bool scalar=n<4;
			if (scalar) flush(false);
			const Letter* original[N];
			int baseline[N];
			for (int j=0; j<n; ++j)
				original[j]=ref_seqs.data(s[i[j]])-window_left;
			if (verify) DP::window_ungapped_best(query_clipped.data(),original,n,window_clipped,baseline);
			for (int j=0;j<n;++j) {
				const bool pass=view.keep(original[j]+window_left);
				if (verify && pass!=keep_position(original[j]))
					throw std::runtime_error("CULET cached witness differs");
				if (!pass) continue;
				packed[pending]=i+j;
				subjects[pending]=original[j];
				if (verify) expected[pending]=baseline[j];
				if (++pending==N) flush(false);
			}
			if (scalar) flush(true);
		}
		flush(false);
		return;
	}
#endif
	static_assert(N <= 64, "Window batches must fit the lane mask");
	for (const uint_fast32_t* i = hits; i < hits_end; i += n) {

		n = std::min(N, int(hits_end - i));
		for (int j = 0; j < n; ++j)
			subjects[j] = ref_seqs.data(s[*(i + j)]) - window_left;
		uint64_t keep = UINT64_MAX;
		if (dedup_first) {
			keep = 0;
			for (int j = 0; j < n; ++j)
				keep |= uint64_t(keep_position(subjects[j])) << j;
			if (!keep)
				continue;
		}
		// Never compress the surviving lanes into a new batch. Fewer than
		// four original lanes use unsaturated scalar scores; all other
		// batches retain their original dispatch, lane count and layout.
		const bool reused = score_cutoff && reuse_window_scores(query_clipped.data(), subjects,
			n, window_clipped, window_left, n < 4, keep, scores);
		if (!reused && dedup_first && n < 4) {
			for (int j = 0; j < n; ++j)
				if (keep & (uint64_t(1) << j))
					scores[j] = ::ungapped_window(query_clipped.data(), subjects[j], window_clipped);
		}
		else if (!reused && score_cutoff)
			DP::window_ungapped_best(query_clipped.data(), subjects, n, window_clipped, scores);

#ifdef WITH_GLOBAL_RANKING
		if (config.global_ranking_targets)
			for (int j = 0; j < n; ++j)
				if (scores[j] == UCHAR_MAX)
					scores[j] = ::ungapped_window(query_clipped.data(), subjects[j], window_clipped);
#endif

		for (int j = 0; j < n; ++j) {
			if (!(keep & (uint64_t(1) << j)))
				continue;
			if (scores[j] > score_cutoff) {
				if (self && block_id(s[*(i + j)]) == query_id)
					continue;
#ifdef UNGAPPED_SPOUGE
				std::pair<size_t, size_t> l = ref_seqs::data_->local_position(s[*(i + j)]);
				if (scores[j] < context.cutoff_table(query_len, ref_seqs::data_->length(l.first)))
					continue;
#endif
				work_set.stats.inc(Statistics::TENTATIVE_MATCHES2);
				if (dedup_first || skip_left_most || keep_position(subjects[j])) {
					work_set.stats.inc(Statistics::TENTATIVE_MATCHES3);
					if (work_set.cfg.target_seed_hits)
						work_set.cfg.target_seed_hits->operator[](sid).atomic_set((uint64_t)s[*(i + j)]);
#ifndef COUNT_ONLY
					if (config.global_ranking_targets)
						work_set.global_ranking_buffer->write({ query_id, (uint64_t)s[*(i + j)], seed_offset, (uint16_t)scores[j], block_id(s[*(i + j)]) });
					else {
						if (hit_count++ == 0)
							work_set.out->new_query(query_id, seed_offset);
#ifdef HIT_KEEP_TARGET_ID
						work_set.out->write(query_id, (uint64_t)s[*(i + j)], pivot_code == 0 ? (uint16_t)scores[j] : pivot_code, block_id(s[*(i + j)]));
#else
						work_set.out->write(query_id, (uint64_t)s[*(i + j)], pivot_code == 0 ? (uint16_t)scores[j] : pivot_code);
#endif
					}
#endif
				}
			}
		}
	}
}

template<typename SeedLoc>
static void FLATTEN search_tile(
	HitField& hits,
	int32_t query_begin,
	int32_t subject_begin,
	const SeedLoc* q,
	const SeedLoc* s,
	int pivot_code,
	WorkSet& work_set)
{
	const size_t query_count = hits.query_count();
	const SeedLoc* q_begin = q + query_begin, *s_begin = s + subject_begin;
	for (size_t i = 0; i < query_count; ++i) {
		const vector<uint_fast32_t>& h = hits.hits(i);
		if (h.empty())
			continue;
		work_set.stats.inc(Statistics::TENTATIVE_MATCHES1, h.size());
		search_query_offset(q_begin[i], s_begin, h.data(), h.data() + h.size(), pivot_code, work_set);
	}
}

}}
