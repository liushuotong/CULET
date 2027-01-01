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

#include <array>
#include <thread>
#include <atomic>
#include "seed_complexity.h"
#include "seed_array/seed_workers.h"
#include "util/math/math.h"
#include "data/block/block.h"
#include "util/algo/join_result.h"
#include "util/string/string.h"
#include "util/log_stream.h"

using std::array;
using std::vector;
using std::endl;
using std::atomic;

extern double lnfact[];
std::unordered_set<uint64_t> soft_mask;

bool Search::seed_is_complex(const Letter* seq, const Shape& shape, const double cut)
{
	// For ten letters the default cut is log(256). With at most two
	// classes the multinomial coefficient is at most 252. A class of
	// size >=8 limits it to 90. All other compositions have coefficient
	// >=360 (7,2,1). Rounding in lnfact[] is far below log(256/252).
	static const double default_cut = 0.8 * Math::log(2.0) * 10;
	const auto& reduction = Reduction::get_reduction();
	if (culet::enabled() && config.command == ::Config::blastp && cut == default_cut &&
		shape.weight_ == 10 && reduction.size() == 10) {
		unsigned classes = 0;
		uint64_t counts = 0;
		for (int i = 0; i < 10; ++i) {
			const Letter l = letter_mask(seq[shape.positions_[i]]);
			// B/J/Z can share a reduced key with A. Check the original
			// residue at the very same representative chosen by the join.
			if (l >= TRUE_AA)
				return false;
			const unsigned c = unsigned(reduction(l));
			classes |= 1u << c;
			counts += uint64_t{1} << (4 * c); // at most 10, no nibble carry
		}
		classes &= classes - 1;
		return (classes & (classes - 1)) != 0 && (counts & 0x8888888888ULL) == 0;
	}

	array<unsigned, TRUE_AA> count;
	count.fill(0);
	for (int i = 0; i < shape.weight_; ++i) {
		const Letter l = letter_mask(seq[shape.positions_[i]]);
		if (l >= TRUE_AA)
			return false;
		++count[Reduction::get_reduction()(l)];
	}
	double entropy = lnfact[shape.weight_];
	for (unsigned i = 0; i < Reduction::get_reduction().size(); ++i)
		entropy -= lnfact[count[i]];
	return entropy >= cut;
}

bool Search::seed_is_complex_unreduced(Letter* seq, const Shape& shape, const double cut, const bool mask_seeds, SeedStats& stats)
{
	array<unsigned, TRUE_AA> count;
	count.fill(0);
	for (int i = 0; i < shape.weight_; ++i) {
		const Letter l = letter_mask(seq[shape.positions_[i]]);
		if (l >= TRUE_AA) {
			if (mask_seeds) *seq |= SEED_MASK;
			return false;
		}
		++count[(int)l];
	}
	++stats.good_seed_positions;
	double entropy = lnfact[shape.weight_];
	for (unsigned i = 0; i < TRUE_AA; ++i)
		entropy -= lnfact[count[i]];
	if (entropy < cut) {
		if (mask_seeds) *seq |= SEED_MASK;
		++stats.low_complexity_seeds;
		return false;
	}
	return true;
}

template<typename SeedLoc>
void Search::mask_seeds(const Shape& shape, const SeedPartitionRange& range, DoubleArray<SeedLoc>* query_seed_hits, DoubleArray<SeedLoc>* ref_seed_hits, Search::Config& cfg)
{
	if (cfg.seed_encoding != SeedEncoding::SPACED_FACTOR)
		return;

	TaskTimer timer("Masking low complexity seeds");
	SequenceSet& query_seqs = cfg.query->seqs();
	atomic<SeedPartition> rel_seedp(0);
	std::atomic_size_t seed_count(0), masked_seed_count(0), query_count(0), target_count(0);
	const double cut = cfg.seed_complexity_cut;
	const SeedPartition partition_count = range.size();
	const bool pooled = culet::use_seed_workers();
#ifdef SEQ_MASK
	// Two groups have distinct origins, but a representative window can
	// overlap another group's origin. Avoid reading a byte concurrently with
	// its SEED_MASK write. The decision ignores that bit, so a barrier inside
	// this chunk preserves both the decisions and the final mask.
	bool defer = pooled && config.threads_ > 1;
#else
	bool defer = false;
#endif
	vector<vector<uint64_t>> rejected;
	auto discard = [&](JoinIterator<SeedLoc>& it) {
		const Range<SeedLoc*> hits = *it.r;
		for (SeedLoc* i = hits.begin(); i < hits.end(); ++i)
			*query_seqs.data(*i) |= SEED_MASK;
		it.erase();
	};

	auto worker = [&] {
		SeedPartition p;
		size_t sc(0), msc(0), qc(0), tc(0);
		while ((p = rel_seedp.fetch_add(1, std::memory_order_relaxed)) < partition_count) {
			size_t group = 0;
			for (auto it = JoinIterator<SeedLoc>(query_seed_hits[p].begin(), ref_seed_hits[p].begin()); it; ++group) {
				++sc;
				const Range<SeedLoc*> query_hits = *it.r;
				const Letter* seq = query_seqs.data(*query_hits.begin());
				if (!seed_is_complex(seq, shape, cut)) {
					++msc;
					qc += it.r->size();
					tc += it.s->size();
					if (defer) {
						auto& flags = rejected[p];
						const size_t word = group >> 6;
						if (word >= flags.size())
							flags.resize(word + 1, 0);
						flags[word] |= uint64_t{1} << (group & 63);
						++it;
					} else
						discard(it);
				}
				else
					++it;
			}
		}
		seed_count += sc;
		masked_seed_count += msc;
		query_count += qc;
		target_count += tc;
	};

	if (pooled) {
		try {
			if (defer)
				rejected.resize(partition_count);
			culet::seed_workers().run(config.threads_, [&](size_t) { worker(); });
		} catch (const std::bad_alloc&) {
			if (!defer)
				throw;
			// All workers have joined. The read-only pass made no changes.
			rejected.clear();
			defer = false;
			rel_seedp = 0;
			seed_count = 0;
			masked_seed_count = 0;
			query_count = 0;
			target_count = 0;
			worker();
		}
		if (defer && masked_seed_count.load()) {
			rel_seedp = 0;
			culet::seed_workers().run(config.threads_, [&](size_t) {
				SeedPartition p;
				while ((p = rel_seedp.fetch_add(1, std::memory_order_relaxed)) < partition_count) {
					const auto& flags = rejected[p];
					if (flags.empty())
						continue;
					auto it = JoinIterator<SeedLoc>(query_seed_hits[p].begin(), ref_seed_hits[p].begin());
					for (size_t g = 0; it && (g >> 6) < flags.size(); ++g) {
						if (flags[g >> 6] & (uint64_t{1} << (g & 63)))
							discard(it);
						else
							++it;
					}
				}
			});
		}
	} else {
		vector<std::thread> threads;
		for (int i = 0; i < config.threads_; ++i)
			threads.emplace_back(worker);
		for (auto& i : threads)
			i.join();
	}
	timer.finish();
	*log_stream << "Masked seeds: " << Util::String::ratio_percentage(masked_seed_count, seed_count) << endl;
	*log_stream << "Masked positions (query): " << Util::String::ratio_percentage(query_count, query_seqs.letters()) << endl;
	*log_stream << "Masked positions (target): " << Util::String::ratio_percentage(target_count, cfg.target->seqs().letters()) << endl;
}

template void Search::mask_seeds(const Shape&, const SeedPartitionRange&, DoubleArray<PackedLoc>*, DoubleArray<PackedLoc>*, Search::Config&);
template void Search::mask_seeds(const Shape&, const SeedPartitionRange&, DoubleArray<PackedLocId>*, DoubleArray<PackedLocId>*, Search::Config&);