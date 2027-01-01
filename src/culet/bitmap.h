// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ostream>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define CULET_BITMAP_X86 1
#endif

namespace culet { namespace bitmap {
using Word = std::uint64_t;
constexpr unsigned lanes = 64;

inline bool enabled() noexcept {
    static const bool on=[] {
        const char* v=std::getenv("CULET_BITMAP");
        return v && std::strcmp(v,"1")==0;
    }();
    return on;
}
inline bool bmi2() noexcept {
#ifdef CULET_BITMAP_X86
    static const bool available=__builtin_cpu_supports("bmi2");
    return available;
#else
    return false;
#endif
}

// Count calls in coarse batches only. No per-pair atomics.
inline std::atomic<Word> panels{0}, groups{0}, rows{0}, direct{0};
inline bool tracing() noexcept {
    static const bool on=[] {
        const char* v=std::getenv("CULET_BITMAP_STATS");
        return v && std::strcmp(v,"1")==0;
    }();
    return on;
}
inline void record(Word built,Word blocks,Word pairs,Word single) noexcept {
    panels.fetch_add(built,std::memory_order_relaxed);
    groups.fetch_add(blocks,std::memory_order_relaxed);
    rows.fetch_add(pairs,std::memory_order_relaxed);
    direct.fetch_add(single,std::memory_order_relaxed);
}
struct Counts {
    Word built=0, blocks=0, pairs=0, single=0;
    void flush() {
        if (built || single) record(built,blocks,pairs,single);
        *this={};
    }
};
inline thread_local Counts local;
inline void report(std::ostream& out) {
    if (tracing() && enabled())
        out<<"CULET bitmap panels="<<panels.load()<<" groups="<<groups.load()
           <<" panel_pairs="<<rows.load()<<" direct_pairs="<<direct.load()<<'\n';
}

// Compress two input planes plus a running low bit to their parity and
// carry. At each lane x+y+z == (x^y^z)+2*((x&y)|(z&(x^y))).
template<std::size_t N>
inline Word halve(const std::array<Word,N>& input,std::array<Word,N/2>& high) noexcept {
    static_assert(N%2==0,"paired inputs");
    Word low=0;
    for (std::size_t j=0;j<N/2;++j) {
        const Word a=input[2*j], b=input[2*j+1], v=a^b;
        high[j]=(a&b)|(low&v);
        low^=v;
    }
    return low;
}

// Saturate at 16. No per-window population count or full 6-bit total.
template<unsigned K,std::size_t N>
inline Word threshold(const std::array<Word,N>& input) noexcept {
    static_assert(N==32 || N==48,"unsupported window");
    static_assert(K==9 || K==11,"unsupported predicate");
    std::array<Word,N/2> two;
    std::array<Word,N/4> four;
    std::array<Word,N/8> eight;
    std::array<Word,N/16> high;
    const Word b0=halve(input,two), b1=halve(two,four);
    const Word b2=halve(four,eight), b3=halve(eight,high);
    Word saturated=0;
    for (Word w:high) saturated|=w;
    if constexpr (K==9) return saturated|(b3&(b2|b1|b0));
    return saturated|(b3&(b2|(b1&b0)));
}

// One bit per posting. Plain 48-byte fingerprints intentionally include
// *all* 32 letter codes, including equal masks and delimiters. The 32-byte
// remote windows instead have disjoint query and target fillers.
template<std::size_t Width,std::size_t Alphabet>
struct Columns {
    Word data[Width][Alphabet]{};
    void add(unsigned lane,const uint8_t* x) noexcept {
        const Word bit=Word(1)<<lane;
        for (std::size_t j=0;j<Width;++j) {
            unsigned a=x[j];
            if (a<Alphabet) data[j][a]|=bit;
        }
    }
    std::array<Word,Width> lookup(const uint8_t* x) const noexcept {
        std::array<Word,Width> mask;
        for (std::size_t j=0;j<Width;++j) {
            unsigned a=x[j];
            mask[j]=a<Alphabet?data[j][a]:0;
        }
        return mask;
    }
};

struct NormalPanel {
    Columns<48,32> all;
    void add(unsigned i,const char* x) noexcept {
        all.add(i,reinterpret_cast<const uint8_t*>(x));
    }
    Word select(const char* x) const noexcept {
        return threshold<11>(all.lookup(reinterpret_cast<const uint8_t*>(x)));
    }
};

struct RemotePanel {
    Columns<32,20> exact;
    void add(unsigned i,const uint8_t* x) noexcept { exact.add(i,x); }
    Word select(const uint8_t* x) const noexcept {
        const auto mask=exact.lookup(x);
        Word run=~Word(0);
        for (unsigned i=0;i<16;++i) run&=mask[i];
        return threshold<9>(mask) & ~run;
    }
};

inline unsigned unpack(Word mask,unsigned base,unsigned* matches) noexcept {
    unsigned n=0;
    while (mask) {
#if defined(__GNUC__) || defined(__clang__)
        const unsigned i=unsigned(__builtin_ctzll(mask));
#else
        unsigned i=0;
        for (Word v=mask;!(v&1);v>>=1) ++i;
#endif
        matches[n++]=base+i;
        mask&=mask-1;
    }
    return n;
}

#ifdef CULET_BITMAP_X86
// Deposit bit k-1 into the k-th set bit. Missing bits are discarded by PDEP.
template<unsigned K>
__attribute__((target("bmi2")))
inline bool at_least32(uint32_t mask) noexcept {
    static_assert(K>0 && K<=32,"bad threshold");
    return _pdep_u32(uint32_t(1)<<(K-1),mask)!=0;
}
template<unsigned K>
__attribute__((target("bmi2")))
inline bool at_least64(Word mask) noexcept {
    static_assert(K>0 && K<=64,"bad threshold");
    return _pdep_u64(Word(1)<<(K-1),mask)!=0;
}
#endif
} }
