// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"

#include "culet/bitmap.h"
#include "culet/policy.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>

namespace culet { namespace fingerprint {

inline bool remote_pairs_enabled() noexcept {
    static const bool requested = culet::architecture::on("CULET_REMOTE_PAIRS");
    return culet::enabled() && requested;
}

// Index one 128-posting panel from one reduced four-letter key. The same
// index works in either direction. A pair's posting list is the intersection
// of the two single-position lists, evaluated only for the current probe.
class PairPanel {
    struct Bits {
        uint64_t lo = 0, hi = 0;
        void add(unsigned j) noexcept {
            (j < 64 ? lo : hi) |= uint64_t(1) << (j % 64);
        }
        bool empty() const noexcept { return !(lo | hi); }
        void merge(Bits b) noexcept { lo |= b.lo; hi |= b.hi; }
        Bits intersect(Bits b) const noexcept { return {lo & b.lo, hi & b.hi}; }
    };
    using Seed = std::array<uint8_t, 4>;
    struct Group {
        Seed seed{};
        Bits members;
    };
    // Each reduced residue in the remote map has at most two originals.
    // Keep the original bytes, as the exact seed identity count depends
    // on BOTH the probe and the posting's unprojected four letters.
    Group groups_[16]{};
    unsigned count_ = 0, size_ = 0;
    std::array<unsigned, 4> offsets_{};
    unsigned remaining_[28]{};
    Bits positions_[28][32]{};

    Seed seed(const uint8_t* x) const noexcept {
        return {x[offsets_[0]], x[offsets_[1]], x[offsets_[2]], x[offsets_[3]]};
    }

public:
    static constexpr unsigned capacity = 128;
    static constexpr unsigned min_columns = 64;
    static constexpr unsigned min_reuse = 64;

    template<class Window>
    bool build(const Window* windows, unsigned n, std::array<unsigned, 4> offsets) noexcept {
        count_ = 0;
        if (!n || n > capacity) return false;
        size_ = n;
        offsets_ = offsets;
        uint32_t used = 0;
        for (unsigned pos : offsets) {
            if (pos >= 32 || (used & (uint32_t(1) << pos))) return false;
            used |= uint32_t(1) << pos;
        }
        unsigned k = 0;
        for (unsigned pos = 0; pos < 32; ++pos)
            if (!(used & (uint32_t(1) << pos))) remaining_[k++] = pos;
        for (auto& row : positions_) std::fill_n(row, 32, Bits{});
        for (unsigned j = 0; j < n; ++j) {
            const auto* x = windows[j].residues;
            const Seed raw = seed(x);
            unsigned group = 0;
            while (group < count_ && groups_[group].seed != raw) ++group;
            if (group == count_) {
                if (count_ == 16) { count_ = 0; return false; }
                groups_[count_++] = {raw, {}};
            }
            groups_[group].members.add(j);
            for (unsigned i = 0; i < 28; ++i) {
                const uint8_t a = x[remaining_[i]];
                if (a >= 32) { count_ = 0; return false; }
                positions_[i][a].add(j);
            }
        }
        return true;
    }

    // Each raw seed group contributes columns to exactly one h. If the
    // full window has >=9 identities, at least 9-h of the 28 remaining
    // positions match. Partitioning them modulo 8-h guarantees a pair in
    // one part. The five balanced covers have 36,42,52,65,84 edges.
    bool candidates(const uint8_t* x, unsigned* out, unsigned& n) const noexcept {
        if (!count_) return false;
        const Seed raw = seed(x);
        Bits by_h[5]{};
        for (unsigned g = 0; g < count_; ++g) {
            unsigned h = 0;
            for (unsigned i = 0; i < 4; ++i) h += raw[i] == groups_[g].seed[i];
            by_h[h].merge(groups_[g].members);
        }
        Bits lists[28];
        for (unsigned i = 0; i < 28; ++i) {
            const uint8_t a = x[remaining_[i]];
            if (a >= 32) return false;
            lists[i] = positions_[i][a];
        }
        Bits all;
        for (unsigned h = 0; h <= 4; ++h) {
            if (by_h[h].empty()) continue;
            Bits pairs;
            const unsigned parts = 8 - h;
            for (unsigned g = 0; g < parts; ++g) {
                Bits seen = lists[g];
                for (unsigned k = g + parts; k < 28; k += parts) {
                    // (A | B) & C is the union of the two pair postings.
                    pairs.merge(seen.intersect(lists[k]));
                    seen.merge(lists[k]);
                }
            }
            all.merge(pairs.intersect(by_h[h]));
        }
        n = bitmap::unpack(all.lo, 0, out);
        n += bitmap::unpack(all.hi, 64, out + n);
        return true;
    }

    // Recheck the exact 32-byte predicate, including the first-16 exclusion.
    // Dense unions go to the caller's existing bitmap/SIMD/portable kernel.
    template<class Window, class Compare>
    bool select(const uint8_t* x, const Window* windows, unsigned n,
                unsigned* out, unsigned& found, Compare compare) const {
        unsigned ids[capacity], size;
        if (n != size_ || !candidates(x, ids, size) || size > n / 2) return false;
        architecture::add(architecture::remote_panels);
        architecture::add(architecture::remote_pruned,n-size);
        if (!size) { found = 0; return true; }
        Window gathered[capacity / 2];
        for (unsigned j = 0; j < size; ++j) gathered[j] = windows[ids[j]];
        found = compare(x, gathered, size, out);
        for (unsigned j = 0; j < found; ++j) out[j] = ids[out[j]];
        return true;
    }
};

}} // namespace culet::fingerprint
