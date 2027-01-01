// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "basic/config.h"
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <array>
#include <iterator>

namespace culet { namespace seed_span {

// Packing is internal to one blastp invocation; no database or output format
// changes. Leave any pipeline that can use individual anchor scores alone.
inline bool enabled() {
    // Opt in to a smaller working set: repeated scans can cost CPU time.
    static const bool requested=[] {
        const char* v=std::getenv("CULET_COMPACT_SEEDS");
        return v && std::strcmp(v,"1")==0;
    }();
    return requested && config.mode_remote && config.command==Config::blastp &&
        !config.new_extension_pipeline && !config.global_ranking_targets &&
        !config.reseek_diags && !config.hamming_ext && !config.diag_filter_cov.present() &&
        !config.diag_filter_id.present() && config.max_hsps==1 &&
        config.extension_mode.empty() && !config.lin_stage1_query && !config.lin_stage1_target;
}
constexpr uint32_t limit=65536;
constexpr uint32_t span=16;

// Before ranking, only the ascending subject groups and the maximum
// score of each group are needed. The exact (subject,query) position
// ordering is restored in selected chunks, after decompression.
template<class It>
inline bool group_subjects(It begin,It end) {
    using Hit=typename std::iterator_traits<It>::value_type;
    const auto n=end-begin;
    if (n<512 || n>(1<<20)) return false;
    std::array<std::array<uint32_t,256>,5> counts{};
    for (auto it=begin;it!=end;++it) {
        const uint64_t pos=uint64_t(it->subject_);
        for (int j=0;j<5;++j) ++counts[j][(pos>>(j*8))&255u];
    }
    std::vector<Hit> tmp(n);
    bool in_tmp=false;
    for (int j=0;j<5;++j) {
        auto& cursor=counts[j];
        if (std::find(cursor.begin(),cursor.end(),uint32_t(n))!=cursor.end()) continue;
        uint32_t sum=0;
        for (auto& v:cursor) { const auto c=v; v=sum; sum+=c; }
        auto scatter=[&](auto src,auto dst) {
            for (auto i=0;i<n;++i) {
                const uint32_t k=uint32_t((uint64_t(src[i].subject_)>>(j*8))&255u);
                dst[cursor[k]++]=src[i];
            }
        };
        if (in_tmp) scatter(tmp.begin(),begin);
        else scatter(begin,tmp.begin());
        in_tmp=!in_tmp;
    }
    if (in_tmp) std::copy(tmp.begin(),tmp.end(),begin);
    return true;
}

// A record stores the first offset (16 bits), the next 15 presence bits,
// and max(score) for the set. Bit 31 stays clear for signed Loc. Singleton
// records are the original representation. Distinct diagonals never merge.
struct Entry {
    uint32_t q=0, t=0;
    uint16_t mask=0;

    // q and t are padded absolute offsets. Their common displacement is
    // shorter than the 33-byte gap between adjacent sequences on either side.
    bool append(uint32_t a,uint32_t b) {
        const uint32_t d=b-t;
        if (d>=span || a-q!=d || (mask & (1u<<d))) return false;
        mask |= uint16_t(1u<<d);
        return true;
    }
    uint32_t encode(uint32_t local) const {
        return local | (uint32_t(mask>>1)<<16);
    }
};

template<class Emit>
inline void expand(uint32_t qcode,int t,int max_score,Emit emit) {
    const int q=qcode&65535u;
    emit(q,t,max_score);
    for (unsigned rest=qcode>>16;rest;rest&=rest-1) {
#if defined(__GNUC__) || defined(__clang__)
        const int d=1+__builtin_ctz(rest);
#else
        int d=1;
        for (unsigned n=rest; !(n&1u);n>>=1) ++d;
#endif
        emit(q+d,t+d,max_score);
    }
}

// The cache is a write combiner, never a filter. Every collision emits
// the incumbent, including a repeated anchor, so multiplicity is preserved.
template<class Flush>
class Buffer {
    std::vector<Entry> slots;
    Flush emit;
public:
    Buffer(bool pack, Flush flush):slots(pack?2048:0),emit(flush) {}
    void put(uint32_t q,uint32_t t) {
        if (slots.empty()) { emit(Entry{q,t,1}); return; }
        const uint32_t hash=(q-t)*2654435769u;
        Entry& e=slots[hash>>21];
        if (e.mask) {
            if (e.append(q,t)) return;
            emit(e);
        }
        e={q,t,1};
    }
    void finish() {
        for (const auto& e:slots) if (e.mask) emit(e);
    }
};
// Compute a whole run of overlapping X-drop maxima in linear time.
// For direction +1, offset i starts at i. For -1, start at width-1-i.
// The deque holds maxima of prefix sums over the accepted interval [i,j).
// Removing its first element cannot introduce a drawdown. A rejected
// next letter is reconsidered when the left endpoint moves forward.
template<int direction>
inline void side(const uint8_t* q,const uint8_t* t,const int8_t* matrix,
                 int drop,int width,int* sums) {
    constexpr int length=64;
    struct Point { int index,value; };
    Point deque[length+span+1];
    int head=0, tail=1, j=0, prefix=0, base=0;
    int first[span+1]={};
    deque[0]={0,0};
    for (int i=0;i<=width;++i) {
        while (j<i+length) {
            const int x=direction==1 ? j : width-1-j;
            if (q[x]>=20 || t[x]>=20) break;
            const int next=prefix+matrix[q[x]*32+t[x]];
            if (next+drop<deque[head].value) break;
            while (tail>head && deque[tail-1].value<=next) --tail;
            prefix=next;
            deque[tail++]={++j,prefix};
            if (j<=width) first[j]=prefix;
        }
        sums[direction==1 ? i : width-i]+=deque[head].value-base;
        if (i==width) break;
        if (j==i) {
            // A delimiter or a first-step X-drop splits the traversal.
            head=0;tail=1;
            prefix=base=0;
            deque[0]={++j,0};
        } else {
            if (deque[head].index==i) ++head;
            base=first[i+1];
        }
    }
}

inline void both_sides(const uint8_t* q,const uint8_t* t,const int8_t* matrix,
                       int drop,int width,int* sums) {
    side<1>(q,t,matrix,drop,width,sums);
    side<-1>(q,t,matrix,drop,width,sums);
}
} }
