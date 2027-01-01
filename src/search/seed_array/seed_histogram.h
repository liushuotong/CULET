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
#include <vector>
#include "flags.h"
#include "basic/seed.h"
#include "seed_routes.h"
#include "culet/seed_catalog.h"

using ShapeHistogram = std::vector<std::vector<size_t>>;

struct SeedPartitionRange
{
	SeedPartitionRange():
		begin_ (0),
		end_ (0)
	{ }
	SeedPartitionRange(SeedPartition begin, SeedPartition end):
		begin_ (begin),
		end_ (end)
	{ }
	bool contains(SeedPartition i) const
	{ return i >= begin_ && i < end_; }
	SeedPartition begin() const
	{ return begin_; }
	SeedPartition end() const
	{ return end_; }
	bool lower(SeedPartition i) const
	{ return i < begin_; }
	bool lower_or_equal(SeedPartition i) const
	{ return i < end_; }
	SeedPartition size() const
	{
		return end_ - begin_;
	}
private:
	SeedPartition begin_, end_;
};

extern SeedPartitionRange current_range;

inline size_t partition_size(const ShapeHistogram &hst, size_t p)
{
	size_t s = 0;
	for (size_t i = 0; i < hst.size(); ++i)
		s += hst[i][p];
	return s;
}

inline size_t hst_size(const ShapeHistogram &hst, const SeedPartitionRange &range)
{
	size_t s = 0;
	for (SeedPartition i = range.begin(); i < range.end(); ++i)
		s += partition_size(hst, i);
	return s;
}

struct Block;

struct SeedHistogram
{

	SeedHistogram();
	
	template<typename Filter>
	SeedHistogram(Block& seqs, bool serial, const Filter* filter, EnumCfg& enum_cfg, int seedp_bits);

	const ShapeHistogram& get(unsigned sid) const
	{ return data_[sid]; }

	size_t max_chunk_size(const int index_chunks) const;

	const std::vector<uint32_t>& partition() const
	{
		return p_;
	}

	int seedp() const {
		return (int)data_.front().front().size();
	}

	// Return a read-only route only to the owner of this exact histogram.
	const culet::SeedRoutes* routes(const EnumCfg& cfg, const ShapeHistogram& hst,
		SeedPartitionRange range, int bits) const;
	void release_routes() { routes_.clear(); }
	const culet::seeds::Catalog* catalog(const EnumCfg& cfg, const ShapeHistogram& hst, int bits) const {
		if (!catalog_ || cfg.partition!=&p_ || bits!=catalog_->bits || cfg.shape_begin<0 ||
			size_t(cfg.shape_begin)>=data_.size() || cfg.shape_end!=cfg.shape_begin+1 ||
			&hst!=&data_[cfg.shape_begin] || cfg.soft_masking!=route_masking_ ||
			cfg.skip || cfg.skip_seed_positions || cfg.minimizer_window || cfg.sketch_size ||
			cfg.filter_masked_seeds || cfg.filter_low_complexity_seeds || cfg.mask_low_complexity_seeds ||
			cfg.code!=SeedEncoding::SPACED_FACTOR) return nullptr;
		return catalog_.get();
	}

private:

	std::shared_ptr<const culet::seeds::Catalog> catalog_;
	std::vector<culet::SeedRoutes> routes_;
	MaskingAlgo route_masking_ = MaskingAlgo::NONE;
	std::vector<uint32_t> p_;
	std::vector<ShapeHistogram> data_;

};
