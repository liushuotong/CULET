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

#include <algorithm>
#include <memory>
#include <new>
#include <thread>
#include <utility>
#include <atomic>
#include "search.h"
#include "search/seed_array/seed_array.h"
#include "search/seed_array/seed_workers.h"
#include "data/frequent_seeds.h"
#include "util/data_structures/double_array.h"
#include "util/system/system.h"
#include "util/data_structures/deque.h"
#include "search/hit_buffer.h"
#include "basic/seed.h"
#include "seed_complexity.h"
#include "util/algo/partition.h"
#include "data/block/block.h"
#include "basic/shape_config.h"
#include "data/queries.h"
#include "util/algo/radix_cluster.h"
#include "util/algo/hash_join.h"
#include "util/log_stream.h"
#include "util/parallel/simple_thread_pool.h"
#include "util/simd/dispatch.h"

using std::vector;
using std::atomic;
using std::endl;
using std::unique_ptr;
using Search::Hit;
using std::thread;
using std::runtime_error;

namespace Search { namespace DISPATCH_ARCH {

using ::DISPATCH_ARCH::SeedArray;

void run_stage1(JoinIterator<PackedLoc>& it, Search::WorkSet* work_set, const Search::Config* cfg);
void run_stage1(JoinIterator<PackedLocId>& it, Search::WorkSet* work_set, const Search::Config* cfg);

// Each lane owns this storage for one shape. The recursive join alternates
// between the input partition and these disjoint query/target spans. All
// output lists point back into the input partitions when hash_join returns.
template<typename Entry>
struct JoinScratch {
	unique_ptr<Entry[]> entries;
	size_t capacity = 0;

	Entry* acquire(size_t r, size_t s, size_t limit) {
		if (r > limit || s > limit - r) {
			// A skewed bucket uses the original one-shot allocation.
			entries.reset();
			capacity = 0;
			return nullptr;
		}
		const size_t needed = r + s;
		if (needed > capacity) {
			const size_t next = std::min(limit, next_pow2(needed));
			entries.reset();
			capacity = 0;
			entries.reset(new (std::nothrow) Entry[next]);
			if (entries)
				capacity = next;
			else {
				entries.reset(new Entry[needed]);
				capacity = needed;
			}
		}
		return entries.get();
	}
};

template<typename SeedLoc>
static void seed_join_worker(
	SeedArray<SeedLoc> *query_seeds,
	SeedArray<SeedLoc> *ref_seeds,
	atomic<unsigned> *seedp,
	SeedPartition partition_count,
	DoubleArray<SeedLoc> *query_seed_hits,
	DoubleArray<SeedLoc> *ref_seeds_hits,
	JoinScratch<typename SeedArray<SeedLoc>::Entry>* scratch)
{
	using Entry = typename SeedArray<SeedLoc>::Entry;
	const size_t limit = (64u << 20) / size_t(config.threads_) / sizeof(Entry);
	SeedPartition p;
	const int bits = query_seeds->key_bits;
	if (bits != ref_seeds->key_bits)
		throw runtime_error("Joining seed arrays with different key lengths.");
	while ((p = seedp->fetch_add(1, std::memory_order_relaxed)) < partition_count) {
		const Relation<Entry> query(query_seeds->begin(p), query_seeds->size(p));
		const Relation<Entry> target(ref_seeds->begin(p), ref_seeds->size(p));
		if (scratch) {
			if (!query.n || !target.n) {
				query_seed_hits[p] = DoubleArray<SeedLoc>(query.data);
				ref_seeds_hits[p] = DoubleArray<SeedLoc>(target.data);
				continue;
			}
			if (Entry* buf = scratch->acquire(query.n, target.n, limit)) {
				DoubleArray<SeedLoc> qr(query.data), tr(target.data);
				hash_join(query, target, buf, buf + query.n, qr, tr, bits);
				query_seed_hits[p] = qr;
				ref_seeds_hits[p] = tr;
				continue;
			}
		}
		const auto join = hash_join(query, target, bits);
		query_seed_hits[p] = join.first;
		ref_seeds_hits[p] = join.second;
	}
}

template<typename SeedLoc>
static void search_worker(const std::atomic<bool>& stop, atomic<SeedPartition> *seedp, SeedPartition partition_count, unsigned shape, size_t thread_id, DoubleArray<SeedLoc> *query_seed_hits, DoubleArray<SeedLoc> *ref_seed_hits, const Search::Context *context, const Search::Config* cfg)
{
	using GRB = AsyncWriter<Hit, Search::Config::RankingBuffer::EXPONENT>;
	unique_ptr<HitBuffer::Writer> writer;
	unique_ptr<GRB> grb;
	if (config.global_ranking_targets)
		grb.reset(new GRB(*cfg->global_ranking_buffer));
	else
		writer.reset(new HitBuffer::Writer(*cfg->seed_hit_buf, thread_id));
	unique_ptr<Search::WorkSet> work_set(new Search::WorkSet(*context, *cfg, shape, writer.get(), grb.get(), context->kmer_ranking));
	SeedPartition p;
	while (!stop && (p = seedp->fetch_add(1, std::memory_order_relaxed)) < partition_count) {
		auto it = JoinIterator<SeedLoc>(query_seed_hits[p].begin(), ref_seed_hits[p].begin());
		DISPATCH_ARCH::run_stage1(it, work_set.get(), cfg);
	}
	writer.reset();
	statistics += work_set->stats;
}

template<typename SeedLoc>
void search_shape(int sid, int query_block, unsigned query_iteration, char *query_buffer, char *ref_buffer, Search::Config& cfg, const HashedSeedSet* target_seeds)
{
	using SA = SeedArray<SeedLoc>;
	Partition<SeedPartition> p((SeedPartition)seedp_count(cfg.seedp_bits), cfg.index_chunks);
	log_rss();
	SequenceSet& ref_seqs = cfg.target->seqs(), &query_seqs = cfg.query->seqs();
	const SeedHistogram& ref_hst = cfg.target->hst();
	const SeedHistogram& query_hst = cfg.query->hst();
	const bool pooled = culet::use_seed_workers();
	const bool recycle = pooled && !config.hash_join_swap && !config.radix_cluster_buffered;
	vector<JoinScratch<typename SA::Entry>> scratch(recycle ? config.threads_ : 0);

	for (unsigned chunk = 0; chunk < p.parts; ++chunk) {
		*message_stream << "Processing query block " << query_block + 1;
		if (cfg.iterated())
			*message_stream << ", query iteration " << query_iteration + 1;
		*message_stream << ", reference block " << (cfg.current_ref_block + 1);
		if (cfg.ref_blocks)
			*message_stream << "/" << cfg.ref_blocks.value();
		*message_stream	<< ", shape " << (sid + 1) << "/" << shapes.count();
		if (cfg.index_chunks > 1)
			*message_stream << ", index chunk " << chunk + 1 << "/" << cfg.index_chunks;
		*message_stream << '.' << endl;
		const SeedPartitionRange range(p.begin(chunk), p.end(chunk));
		current_range = range;

		TaskTimer timer("Building reference seed array", true);
		unique_ptr<SA> ref_idx;
		const EnumCfg enum_ref{ &ref_hst.partition(), sid, sid + 1, cfg.seed_encoding, nullptr, false, false, cfg.seed_complexity_cut,
			query_seeds_bitset.get() || (bool)query_seeds_hashed ? MaskingAlgo::NONE : cfg.soft_masking,
			cfg.minimizer_window, false, false, cfg.sketch_size, cfg.target_seed_hits.get() };
		if (query_seeds_bitset.get())
			ref_idx.reset(new SA(*cfg.target, ref_hst.get(sid), range, cfg.seedp_bits, ref_buffer, query_seeds_bitset.get(), enum_ref));
		else if (query_seeds_hashed.get())
			ref_idx.reset(new SA(*cfg.target, ref_hst.get(sid), range, cfg.seedp_bits, ref_buffer, query_seeds_hashed.get(), enum_ref));
			//ref_idx = new SeedArray(ref_seqs, sid, range, query_seeds_hashed.get(), true);
		else
			ref_idx.reset(new SA(*cfg.target, ref_hst.get(sid), range, cfg.seedp_bits, ref_buffer, &no_filter, enum_ref));
		timer.finish();
		log_rss();

		timer.go("Building query seed array");
		unique_ptr<SA> query_idx;
		EnumCfg enum_query{ target_seeds ? nullptr : &query_hst.partition(), sid, sid + 1, cfg.seed_encoding, cfg.query_skip.get(),
			false, true, cfg.seed_complexity_cut, cfg.soft_masking, cfg.minimizer_window, static_cast<bool>(query_seeds_hashed.get()),
			static_cast<bool>(query_seeds_hashed.get()), cfg.sketch_size, config.self ? cfg.target_seed_hits.get() : nullptr };
		if (target_seeds)
			query_idx.reset(new SA(*cfg.query, range, cfg.seedp_bits, target_seeds, enum_query));
		else
			query_idx.reset(new SA(*cfg.query, query_hst.get(sid), range, cfg.seedp_bits, query_buffer, &no_filter, enum_query));
		timer.finish();
		log_rss();

		*log_stream << "Indexed query seeds = " << Util::String::ratio_percentage(query_idx->size(), query_seqs.letters())
			<< ", reference seeds = " << Util::String::ratio_percentage(ref_idx->size(), ref_seqs.letters()) << endl;
		*log_stream << "Soft masked letters = " << Util::String::ratio_percentage(cfg.query->soft_masked_letters(), cfg.query->seqs().letters())
			<< ", " << Util::String::ratio_percentage(cfg.target->soft_masked_letters(), cfg.target->seqs().letters()) << endl;
		/*log_stream << "Low complexity seeds = " << Util::String::ratio_percentage(query_idx->stats().low_complexity_seeds, query_idx->stats().good_seed_positions)
			<< ", " << Util::String::ratio_percentage(ref_idx->stats().low_complexity_seeds, ref_idx->stats().good_seed_positions) << endl;*/

		timer.go("Computing hash join");
		atomic<SeedPartition> seedp(0);
		vector<DoubleArray<SeedLoc>> query_seed_hits(range.size()), ref_seed_hits(range.size());
		auto join = [&](size_t i) {
			seed_join_worker<SeedLoc>(query_idx.get(), ref_idx.get(), &seedp, range.size(),
				query_seed_hits.data(), ref_seed_hits.data(), recycle ? &scratch[i] : nullptr);
		};
		if (pooled)
			culet::seed_workers().run(config.threads_, join);
		else {
			vector<std::thread> threads;
			for (int i = 0; i < config.threads_; ++i)
				threads.emplace_back(join, i);
			for (auto &t : threads)
				t.join();
		}
		timer.finish();
		log_rss();

		if(config.freq_masking && !config.lin_stage1_query && !cfg.lin_stage1_target) {
			timer.go("Building seed filter");
			frequent_seeds.build(sid, range, query_seed_hits.data(), ref_seed_hits.data(), cfg);
		}
		else
			Search::mask_seeds(shapes[sid], range, query_seed_hits.data(), ref_seed_hits.data(), cfg);

		log_rss();
		unique_ptr<KmerRanking> kmer_ranking;
		if (Search::keep_target_id(cfg) && config.lin_stage1_query) {
			timer.go("Building kmer ranking");
			kmer_ranking.reset(config.kmer_ranking ? new KmerRanking(cfg.query->seqs(), range.size(), query_seed_hits.data(), ref_seed_hits.data())
				: new KmerRanking(cfg.query->seqs()));
		}

		unique_ptr<Search::Context> context;
		const vector<uint32_t> patterns = shapes.patterns(0, sid + 1);
		context.reset(new Search::Context{ {patterns.data(), patterns.data() + patterns.size() - 1 },
			{patterns.data(), patterns.data() + patterns.size() },
			score_matrix.rawscore(config.short_query_ungapped_bitscore),
			kmer_ranking.get(),
			seedp_mask(cfg.seedp_bits)
		});

		timer.go("Searching alignments");
		seedp = 0;
		if (pooled) {
			// Writer threads remain in search_pool. A writer failure aborts
			// the queues and sets this stop flag. Let all producers unwind
			// before finish_writing closes the queues and rethrows the cause.
			const auto& stop = cfg.search_pool.stop();
			culet::seed_workers().run(config.threads_, [&](size_t i) {
				search_worker<SeedLoc>(stop, &seedp, range.size(), sid, i,
					query_seed_hits.data(), ref_seed_hits.data(), context.get(), &cfg);
			});
			if (stop)
				throw runtime_error("Seed hit writer stopped.");
		} else {
			vector<thread::id> search_workers;
			for (int i = 0; i < config.threads_; ++i)
				search_workers.push_back(cfg.search_pool.spawn(search_worker<SeedLoc>, &seedp, range.size(), sid, i, query_seed_hits.data(), ref_seed_hits.data(), context.get(), &cfg));
			try {
				cfg.search_pool.join(search_workers.begin(), search_workers.end());
			} catch (...) {
				if (cfg.seed_hit_buf)
					cfg.seed_hit_buf->finish_writing();
				throw;
			}
		}
		statistics.inc(Statistics::TIME_SEARCH, timer.microseconds());
		timer.finish();
		log_rss();

		timer.go("Deallocating memory");
		ref_idx.reset();
		query_idx.reset();
		context.reset();
		kmer_ranking.reset();
		
		timer.finish();
		log_rss();
	}
}

void search_shape(unsigned sid, int query_block, unsigned query_iteration, char* query_buffer, char* ref_buffer, Search::Config& cfg, const HashedSeedSet* target_seeds) {
	try {
		if (Search::keep_target_id(cfg))
			search_shape<PackedLocId>(sid, query_block, query_iteration, query_buffer, ref_buffer, cfg, target_seeds);
		else
			search_shape<PackedLoc>(sid, query_block, query_iteration, query_buffer, ref_buffer, cfg, target_seeds);
	} catch (...) {
		if (culet::use_seed_workers() && cfg.seed_hit_buf)
			cfg.seed_hit_buf->finish_writing();
		throw;
	}

	if (culet::use_seed_workers() && sid + 1 == unsigned(shapes.count())) {
		// A target is searched once. The query plan survives for the next
		// reference block. Retire workers before the independent DP pool.
		cfg.target->hst().release_routes();
		culet::seed_workers().release();
	}
}

}

DISPATCH_7V(search_shape, unsigned, sid, int, query_block, unsigned, query_iteration, char*, query_buffer, char*, ref_buffer, Search::Config&, cfg, const HashedSeedSet*, target_seeds)

}