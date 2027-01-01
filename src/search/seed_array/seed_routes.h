// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>
#include "basic/shape.h"
#include "data/sequence_set.h"
#include "util/intrin.h"

namespace culet {

// The census is partitioned by *sequence*, so two lanes never touch the
// same word, even when a record begins in the middle of a 64-letter strip.
// One plane per (shape, chunk). Invalid windows have no bit in any plane.
// Only complete sequences fit into a cached prefix; the normal enumerator
// processes the suffix. Each side is charged for rounding every lane to 64.
class SeedRoutes {
    uint64_t base_ = 0;
    size_t words_ = 0;
    unsigned end_ = 0;
    std::vector<uint64_t> planes_;

public:
    void allocate(const SequenceSet& seqs, unsigned begin, unsigned end, size_t bytes) {
        base_ = seqs.position(begin, 0);
        const size_t max_words = bytes / (8 * sizeof(uint64_t));
        // position(size(), 0) is the terminal offset in StringSetBase::limits_.
        unsigned low = begin, high = end;
        while (low < high) {
            const unsigned mid = high - (high - low) / 2;
            if (uint64_t(seqs.position(mid, 0)) - base_ <= max_words * 64)
                low = mid;
            else
                high = mid - 1;
        }
        end_ = low;
        words_ = size_t((uint64_t(seqs.position(end_, 0)) - base_ + 63) / 64);
        planes_.resize(8 * words_, 0);
    }

    void mark(uint64_t pos, unsigned id, size_t shape, unsigned chunk) {
        if (id >= end_)
            return;
        const uint64_t delta = pos - base_;
        planes_[(4 * shape + chunk) * words_ + (delta >> 6)] |= uint64_t{1} << (delta & 63);
    }

    template<typename F>
    unsigned replay(const SequenceSet& seqs, unsigned begin, const Shape& shape,
                    unsigned sid, unsigned chunk, F& emit) const {
        if (!words_)
            return begin;
        const uint64_t* plane = planes_.data() + (4 * sid + chunk) * words_;
        const auto& reduction = Reduction::get_reduction();
        unsigned id = begin;
        uint64_t next = seqs.position(id + 1, 0);
        for (size_t word = 0; word < words_; ++word) {
            for (uint64_t active = plane[word]; active; active &= active - 1) {
                const uint64_t pos = base_ + 64 * word + ctz(active);
                while (pos >= next) {
                    ++id;
                    next = seqs.position(id + 1, 0);
                }
                // Only valid windows from the census reach here. Recover
                // exactly the same radix-10 key without reducing other sites.
                // High SEED_MASK bits may have changed since the census.
                const Letter* seq = seqs.data(pos);
                uint64_t even = 0, odd = 0;
                for (int j = 0; j < 10; j += 2) {
                    even = even * 100 + reduction(letter_mask(seq[shape.positions_[j]]));
                    odd = odd * 100 + reduction(letter_mask(seq[shape.positions_[j + 1]]));
                }
                emit(even * 10 + odd, pos, id, sid);
            }
        }
        return end_;
    }
};

} // namespace culet
