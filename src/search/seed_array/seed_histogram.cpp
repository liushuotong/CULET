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

#include "seed_histogram.h"
#include <cstdlib>
#include <limits>
#include <new>
#include <type_traits>
#include "seed_workers.h"
#include "util/algo/partition.h"
#include "basic/shape_config.h"
#include "data/block/block.h"
#include "util/ptr_vector.h"
#include "data/seed_set.h"
#include "search/seed_array/enum_seeds.h"

using std::vector;

SeedPartitionRange current_range;

SeedHistogram::SeedHistogram()
{ }

size_t SeedHistogram::max_chunk_size(const int index_chunks) const
{
	size_t max = 0;
	::Partition<int> p(seedp(), index_chunks);
	for (int shape = 0; shape < shapes.count(); ++shape)
		for (int chunk = 0; chunk < p.parts; ++chunk)
			max = std::max(max, hst_size(data_[shape], SeedPartitionRange(p.begin(chunk), p.end(chunk))));
	return max;
}

namespace {

// This is a total budget for the two sides' bitmap payloads. Divide before
// allocation and charge whole bitmap words to each lane, including padding.
size_t route_bytes_per_side() {
	const char* value = std::getenv("CULET_SEED_CACHE_MIB");
	constexpr size_t unit = size_t{1} << 19;
	if (!value || !*value)
		return 256 * unit;
	size_t mib = 0;
	for (; *value; ++value) {
		if (*value < '0' || *value > '9')
			return 0;
		const unsigned digit = unsigned(*value - '0');
		if (mib > (std::numeric_limits<size_t>::max() / unit - digit) / 10)
			return 0;
		mib = mib * 10 + digit;
	}
	return mib * unit;
}

bool can_route(const EnumCfg& cfg, int bits) {
#ifdef SEQ_MASK
	return culet::use_seed_workers() && config.algo == Config::Algo::DOUBLE_INDEXED &&
		config.sensitivity == Sensitivity::DEFAULT && config.shape_mask.empty() &&
		!config.target_indexed && !config.freq_masking &&
		(!config.lowmem_ || config.lowmem_ == 4) && bits >= 2 && bits < 31 &&
		shapes.count() == 2 && shapes[0].weight_ == 10 && shapes[1].weight_ == 10 &&
		Reduction::get_reduction().size() == 10 && cfg.code == SeedEncoding::SPACED_FACTOR &&
		!cfg.skip && !cfg.skip_seed_positions && !cfg.sketch_size && !cfg.minimizer_window &&
		!cfg.filter_masked_seeds && !cfg.filter_low_complexity_seeds &&
		(cfg.soft_masking == MaskingAlgo::NONE || cfg.soft_masking == MaskingAlgo::MOTIF);
#else
	return false;
#endif
}

} // namespace

const culet::SeedRoutes* SeedHistogram::routes(const EnumCfg& cfg, const ShapeHistogram& hst,
	SeedPartitionRange range, int bits) const {
	if (routes_.empty() || !can_route(cfg, bits) || cfg.partition != &p_ ||
		cfg.soft_masking != route_masking_ || cfg.shape_begin < 0 || cfg.shape_begin >= 2 ||
		cfg.shape_end != cfg.shape_begin + 1 || &hst != &data_[cfg.shape_begin] ||
		seedp_count(bits) != size_t(seedp()))
		return nullptr;
	const unsigned width = unsigned(seedp()) / 4;
	if (range.size() != width || range.begin() % width || range.end() > unsigned(seedp()))
		return nullptr;
	return routes_.data();
}

template<typename Filter>
SeedHistogram::SeedHistogram(Block& seqs, bool serial, const Filter* filter, EnumCfg& enum_cfg, int seedp_bits) :
	p_(seqs.seqs().partition(config.threads_)),
	data_(shapes.count(), ShapeHistogram(p_.size() - 1, vector<size_t>(seedp_count(seedp_bits), 0)))
{
	struct Callback {
		Callback(size_t seqp, int seedp_bits, vector<ShapeHistogram>& data):
			seedp_mask(::seedp_mask(seedp_bits))
		{
			for (int s = 0; s < shapes.count(); ++s)
				ptr.push_back(data[s][seqp].data());
		}
		bool operator()(PackedSeed seed, uint64_t pos, uint32_t block_id, size_t shape)
		{
			++ptr[shape][seed_partition(seed, seedp_mask)];
			return true;
		}
		void finish() const
		{
		}
		const PackedSeed seedp_mask;
		vector<size_t*> ptr;
	};

	enum_cfg.partition = &p_;
	if constexpr (std::is_same_v<Filter, NoFilter>) {
		if (!serial && culet::seeds::eligible(seqs,enum_cfg,seedp_bits)) {
			using Catalog=culet::seeds::Catalog;
			route_masking_=enum_cfg.soft_masking;
			enum_cfg.shape_begin=0;
			enum_cfg.shape_end=shapes.count();
			if (route_masking_!=MaskingAlgo::NONE) seqs.soft_mask(route_masking_);
			culet::seeds::Identity identity(seqs,enum_cfg,seedp_bits);
			if ((catalog_=identity.open(data_,seedp_bits))) {
				if (route_masking_!=MaskingAlgo::NONE)
					seqs.remove_soft_masking(std::max(shapes[0].length_,shapes[1].length_),false);
				return;
			}
			struct Collect : Callback {
				Collect(size_t lane,int bits,vector<ShapeHistogram>& h,vector<Catalog::Cell>& dst):
					Callback(lane,bits,h),bits(bits),dst(dst) {}
				bool operator()(PackedSeed seed,uint64_t pos,uint32_t id,size_t s) {
					const auto part=seed_partition(seed,this->seedp_mask);
					++this->ptr[s][part];
					dst.push_back({uint32_t(seed_partition_offset(seed,bits)),uint32_t(pos),
						uint32_t(s*seedp_count(bits)+part)});
					return true;
				}
				const int bits;
				vector<Catalog::Cell>& dst;
			};
			Catalog::PerLane lanes(p_.size()-1);
			PtrVector<Collect> cb;
			for (size_t i=0;i<lanes.size();++i) {
				const auto& seq=seqs.seqs();
				lanes[i].reserve(size_t(seq.position(p_[i+1],0)-seq.position(p_[i],0))*shapes.count());
				cb.push_back(new Collect(i,seedp_bits,data_,lanes[i]));
			}
			enum_seeds(seqs,cb,filter,enum_cfg);
			auto built=std::make_shared<Catalog>(seedp_bits);
			built->build(data_,lanes);
			identity.save(*built,data_);
			*log_stream<<"CULET CSR: indexed "<<built->keys.size()<<" distinct partition keys"<<std::endl;
			catalog_=std::move(built);
			return;
		}
		if (!serial && can_route(enum_cfg, seedp_bits)) {
			const size_t lane_bytes = route_bytes_per_side() / (p_.size() - 1);
			if (lane_bytes >= 64) {
				try {
					routes_.resize(p_.size() - 1);
					for (size_t i = 0; i < routes_.size(); ++i)
						routes_[i].allocate(seqs.seqs(), p_[i], p_[i + 1], lane_bytes);
				} catch (const std::bad_alloc&) {
					// The ordinary two-pass census has not started yet.
					release_routes();
				}
			}
		}
		if (!routes_.empty()) {
			struct RouteCallback : Callback {
				RouteCallback(size_t i, int bits, vector<ShapeHistogram>& hst, culet::SeedRoutes& plan) :
					Callback(i, bits, hst), shift(bits - 2), plan(plan) {}
				bool operator()(PackedSeed seed, uint64_t pos, uint32_t id, size_t shape) {
					const SeedPartition p = seed_partition(seed, this->seedp_mask);
					++this->ptr[shape][p];
					plan.mark(pos, id, shape, p >> shift);
					return true;
				}
				const unsigned shift;
				culet::SeedRoutes& plan;
			};
			PtrVector<RouteCallback> cb;
			cb.reserve(routes_.size());
			for (size_t i = 0; i < routes_.size(); ++i)
				cb.push_back(new RouteCallback(i, seedp_bits, data_, routes_[i]));
			route_masking_ = enum_cfg.soft_masking;
			enum_cfg.shape_begin = 0;
			enum_cfg.shape_end = shapes.count();
			enum_seeds(seqs, cb, filter, enum_cfg);
			return;
		}
	}

	PtrVector<Callback> cb;
	for (size_t i = 0; i < p_.size() - 1; ++i)
		cb.push_back(new Callback(i, seedp_bits, data_));
	if (serial)
		for (int s = 0; s < shapes.count(); ++s) {
			enum_cfg.shape_begin = s;
			enum_cfg.shape_end = s + 1;
			enum_seeds(seqs, cb, filter, enum_cfg);
		}
	else {
		enum_cfg.shape_begin = 0;
		enum_cfg.shape_end = shapes.count();
		enum_seeds(seqs, cb, filter, enum_cfg);
	}
}

template SeedHistogram::SeedHistogram(Block&, bool, const NoFilter*, EnumCfg&, int);
template SeedHistogram::SeedHistogram(Block&, bool, const SeedSet*, EnumCfg&, int);
template SeedHistogram::SeedHistogram(Block&, bool, const HashedSeedSet*, EnumCfg&, int);
