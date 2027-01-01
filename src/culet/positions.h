// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "policy.h"
#include <algorithm>
#include <cstdint>
#include <vector>
#include <new>
#include <limits>

namespace culet {
// The directory lives for exactly one pair of sequence blocks. Rebuild
// after the final reorder and before spawning either group of readers.
class Positions {
    static constexpr int shift = 8;
    std::vector<uint32_t> page_;
    bool verify_ = false;
public:
    bool active() const { return !page_.empty(); }

    template<class S>
    void reset(const S& s, bool allowed) {
        page_.clear();
        const char* setting = std::getenv("CULET_POSITIONS");
        verify_ = setting && std::strcmp(setting,"verify")==0;
        if (!allowed || (setting && std::strcmp(setting,"0")==0) ||
            s.size()<1024 || s.raw_len()<=0) return;
        const uint64_t pages = 1+((s.raw_len()-1)>>shift);
        if (pages > (uint64_t{1}<<24)) return;
        try { page_.resize(size_t(pages)); }
        catch (const std::bad_alloc&) { page_.clear(); return; }
        const auto limits = s.limits_begin();
        uint32_t id=0;
        for (size_t j=0; j<page_.size(); ++j) {
            const int64_t start=int64_t(j)<<shift;
            while (id+1<s.size() && limits[id+1]<=start) ++id;
            page_[j]=id;
        }
    }

    template<class S>
    inline auto locate(const S& s, int64_t pos) const -> decltype(s.local_position(pos)) {
        if (!active() || uint64_t(pos)>=uint64_t(s.raw_len()))
            return s.local_position(pos);
        const auto limits=s.limits_begin();
        uint32_t id=page_[uint64_t(pos)>>shift];
        // Advance only across starts inside this page. Even the short
        // sequence case is bounded by the number of bytes in one page.
        while (limits[id+1]<=pos) ++id;
        const decltype(s.local_position(pos)) ans(id,pos-limits[id]);
        if (verify_ && ans!=s.local_position(pos))
            throw std::runtime_error("CULET sequence coordinate mismatch");
        return ans;
    }
};
}

