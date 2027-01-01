// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "culet/fingerprint_reuse.h"
#include "dp/ungapped_simd.h"
#include "dp/ungapped.h"

namespace Search { namespace DISPATCH_ARCH {
static inline bool reuse_window_scores(const Letter* query, const Letter** subjects,
        int count, int width, int left, bool scalar, uint64_t keep, int* scores) {
    auto* cache = culet::fingerprint::active_scores;
    if (!cache) return false;
#ifdef SEQ_MASK
    constexpr unsigned char mask = LETTER_MASK;
#else
    constexpr unsigned char mask = 0xff;
#endif
    return cache->apply(query, subjects, count, width, left, scalar, keep, mask,
        scores, [=](const Letter** input, unsigned n, int* out) {
            if (scalar) {
                for (unsigned i = 0; i < n; ++i)
                    out[i] = ::ungapped_window(query, input[i], width);
            } else {
                DP::window_ungapped_best(query, input, int(n), width, out);
            }
        });
}
}}

#if ARCH_AVX2_KERNELS && defined(SEQ_MASK) && !defined(FREQUENCY_MASKING) && !defined(COUNT_ONLY) && !defined(UNGAPPED_SPOUGE)
#include "left_most.h"
#include <cstring>
#include <cstdlib>
#include <stdexcept>
#define CULET_WINDOW_CACHE 1
namespace Search { namespace DISPATCH_ARCH {
struct WindowCache {
    using Vec = __m256i;
    using FP = ::DISPATCH_ARCH::FingerPrint;
    enum class Mode { normal, legacy, verify };
    static Mode mode() {
        static const Mode setting=[](){
            const char* v=std::getenv("CULET_WINDOWS");
            if (v && !std::strcmp(v,"verify")) return Mode::verify;
            if (v && !std::strcmp(v,"0")) return Mode::legacy;
            return Mode::normal;
        }();
        return setting;
    }

    // All offsets in this cache are absolute relative to the same *query*
    // window. Subject clipping does not translate a query cache key.
    const Letter* query;
    const Context& context;
    const int sid, left, span, left_len;
    const unsigned min_id;
    Vec q0,q1,map0,map1;
    uint64_t free_bits,inside,left_offsets;
    uint64_t checked=0,pass_left=0,pass_right=0;
    static inline uint64_t bits(int n) { return (uint64_t{1}<<n)-1; }
    static inline Vec load(const Letter* p) {
        return _mm256_loadu_si256(reinterpret_cast<const Vec*>(p));
    }
    static inline Vec table(const Letter* p) {
        return _mm256_broadcastsi128_si256(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p)));
    }
    static inline uint64_t flags(Vec lo,Vec hi) {
        return uint32_t(_mm256_movemask_epi8(lo)) |
            (uint64_t(uint32_t(_mm256_movemask_epi8(hi)))<<32);
    }
    static inline Vec reduce(Vec a,Vec lo,Vec hi) {
        a=letter_mask(a);
        const Vec select=_mm256_slli_epi16(_mm256_and_si256(a,_mm256_set1_epi8(16)),3);
        return _mm256_blendv_epi8(_mm256_shuffle_epi8(lo,a),_mm256_shuffle_epi8(hi,a),select);
    }
    WindowCache(const Sequence& q,int at,int shape,const Context& ctx,unsigned threshold):
        query(q.data()+std::max(0,at-16)),context(ctx),sid(shape),
        left(std::min(at,16)),span(std::min(int(q.length())-at+left,left+33)),
        left_len(left+shapes[shape].length_-1),min_id(threshold) {
        const auto& r=Reduction::get_reduction();
        const auto a=load(query),b=load(query+32);
        const auto m0=table(r.map8()),m1=table(r.map8()+16);
        q0=reduce(a,m0,m1);q1=reduce(b,m0,m1);
        map0=table(r.map8b());map1=table(r.map8b()+16);
        free_bits=~flags(a,b);
        inside=bits(span);
        left_offsets=bits(left);
    }
    inline bool allowed(int i,bool on_left) {
        const uint64_t bit=uint64_t{1}<<i;
        if (!(checked & bit)) {
            checked |= bit;
            PackedSeed key;
            if (shapes[sid].set_seed(key,query+i)) {
                const auto p=seed_partition(key,context.seedp_mask);
                if (current_range.lower_or_equal(p)) pass_left |= bit;
                if (current_range.lower(p)) pass_right |= bit;
            }
        }
        return ((on_left?pass_left:pass_right)&bit)!=0;
    }
    inline bool witness(uint32_t mask,uint32_t match,const Letter* s,int offset,bool on_left) {
        while (mask) {
            const int j=ctz(mask),i=offset+j;
            mask&=mask-1;
            // A full current-shape reduced match has identical keys.
            // Invalid residues use disjoint sentinels in map8 vs map8b.
            if (((match>>j)&shapes[sid].mask_)==shapes[sid].mask_ && !allowed(i,on_left))
                continue;
            alignas(16) std::array<char,48> fq,fs;
            FP::load(query+i,&fq);
            FP::load(s+i,&fs);
            if (FP(fq).match(FP(fs))>=min_id) return true;
        }
        return false;
    }
    inline bool keep(const Letter* center) {
        const Letter* s=center-left;
        const auto a=load(s),b=load(s+32),sep=_mm256_set1_epi8(Sequence::DELIMITER);
        const uint64_t delimiters=flags(_mm256_cmpeq_epi8(a,sep),_mm256_cmpeq_epi8(b,sep))&inside;
        uint64_t valid=inside;
        if (delimiters) {
            const uint64_t before=delimiters&left_offsets;
            const int lo=before ? bit_length(before) : 0;
            const uint64_t stop=(delimiters&~left_offsets)|(uint64_t{1}<<span);
            const int hi=bit_length(stop&-stop)-1;
            valid=bits(hi)&~bits(lo);
        }
        const uint64_t eq=flags(_mm256_cmpeq_epi8(q0,reduce(a,map0,map1)),
                                _mm256_cmpeq_epi8(q1,reduce(b,map0,map1)))&valid;
        const uint32_t ml=uint32_t(eq&bits(left_len));
        const uint32_t l=context.current_matcher.hit(ml,left_len)&uint32_t(free_bits);
        if (l && witness(l,ml,s,0,true))return false;
        const int offset=left+1;
        const uint32_t mr=uint32_t(eq>>offset);
        const uint32_t r=context.current_matcher.hit(mr,span-offset)&uint32_t(free_bits>>offset);
        return !r || !witness(r,mr,s,offset,false);
    }
};
}}
#endif

