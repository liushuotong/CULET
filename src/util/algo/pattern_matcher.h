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
#include <algorithm>
#include <cassert>
#include <vector>
#include "../intrin.h"
#include "culet/policy.h"

struct PatternMatcher {

	PatternMatcher(const uint32_t* begin, const uint32_t* end) :
		min_len_(32)
	{
		const size_t count = end - begin;
		if (count == 0) {
			mode_ = Mode::Empty;
			return;
		}
		// Shape stores the first seed position in bit zero. Specialize by
		// actual masks, not by a sensitivity name that custom shapes can reuse.
		constexpr uint32_t t = 7u;
		constexpr uint32_t first = t | (1u << 3) | (t << 5) | (t << 9);
		constexpr uint32_t second = t | (3u << 4) | (1u << 7) | (1u << 10) | (t << 12);
		if (culet::enabled() && begin[0] == first &&
			(count == 1 || (count == 2 && begin[1] == second))) {
			mode_ = count == 1 ? Mode::First : Mode::Both;
			min_len_ = 12;
			return;
		}
		uint32_t max_len = 0;
		for (size_t i = 0; i < count; ++i) {
			assert(begin[i] != 0);
			uint32_t len = 32 - clz(begin[i]);
			max_len = std::max(max_len, len);
			min_len_ = std::min(min_len_, len);
		}
		if (max_len > MAX_SHAPE_LEN || max_len >= 32) {
			mode_ = Mode::Direct;
			patterns_.assign(begin, end);
			return;
		}
		suffix_mask_ = (1u << max_len) - 1;
		table_.resize(size_t(1) << max_len);
		for (uint32_t s = 0; s <= suffix_mask_; ++s) {
			for (size_t i = 0; i < count; ++i)
				if ((s & begin[i]) == begin[i])
					table_[s] = 1;
		}
	}

	uint32_t hit(uint32_t h, uint32_t len) const {
		if (mode_ == Mode::Empty || len < min_len_)
			return 0;
		const uint32_t end = std::min<uint32_t>(len - min_len_ + 1, 32);
		if (mode_ == Mode::Direct) {
			uint32_t result = 0;
			for (uint32_t i = 0; i < end; ++i, h >>= 1)
				for (uint32_t pattern : patterns_)
					if ((h & pattern) == pattern) {
						result |= uint32_t{1} << i;
						break;
					}
			return result;
		}
		if (mode_ != Mode::Table) {
			// At bit i, (h >> j) is the equality flag for position i+j.
			// Preserve the table's common minimum-span bound for mixed shapes.
			const uint32_t t = h & (h >> 1) & (h >> 2);
			uint32_t r = t & (h >> 3) & (t >> 5) & (t >> 9);
			if (mode_ == Mode::Both)
				r |= t & (h >> 4) & (h >> 5) & (h >> 7) & (h >> 10) & (t >> 12);
			return r & (UINT32_MAX >> (32 - end));
		}
		uint32_t r = 0;
		for (uint32_t i = 0; i < end; ++i) {
			r |= uint32_t(table_[h & suffix_mask_]) << i;
			h >>= 1;
		}
		return r;
	}

private:
	
	enum class Mode { Empty, First, Both, Table, Direct };
	Mode mode_ = Mode::Table;
	uint32_t min_len_, suffix_mask_ = 0;
	std::vector<unsigned char> table_;
	std::vector<uint32_t> patterns_;
	
};
