// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "score16.h"
#ifdef CULET_SCORE16
namespace DP::BandedSwipe::DISPATCH_ARCH::Score8 {
using Vec=::DISPATCH_ARCH::ScoreVector<int8_t,SCHAR_MIN>;
using Targets8=::DISPATCH_ARCH::TargetIterator<Vec>;
using Parts=RangePartition<32,int8_t>;
using Word=__m256i;
using Costs=Score16::Costs;
struct Panel {
    const Targets8& t;
    int first;
    alignas(32) int16_t end[16]{};
    int last;
    explicit Panel(const Targets8& ts, int offset=0) : t(ts), first(offset), last(ts.cols) {
        for (int a=0; a<16 && a+first<t.n_targets; ++a) {
            const int lane = a+first;
            const int64_t stop = int64_t(t.subject_begin[lane].seq.length()) - t.pos[lane];
            end[a] = int16_t(std::clamp<int64_t>(stop, 1, last));
        }
    }
    // Transpose sixteen lanes by eight *pairs* of neighbouring columns.
    // Only read complete 16-byte windows. At either clipped end, make an
    // explicit copy of just the live letters and pad the remainder locally.
    Word words[8];
    int start = -16;

    inline __m128i slice(int a, int j) const {
        const int k = t.pos[a] + j;
        const int length = t.subject_begin[a].seq.length();
        if (k >= 0 && k <= length - 16)
            return _mm_loadu_si128(reinterpret_cast<const __m128i*>(t.origins[a] + k));
        if (k <= -16 || k >= length)
            return _mm_set1_epi8(SUPER_HARD_MASK);
        alignas(16) uint8_t bytes[16];
        const int skip = std::max(-k,0), pos = std::max(k,0);
        std::memset(bytes, SUPER_HARD_MASK, sizeof(bytes));
        std::memcpy(bytes+skip, t.origins[a]+pos, std::min(16-skip,length-pos));
        return _mm_load_si128(reinterpret_cast<const __m128i*>(bytes));
    }
    inline Word letters(int j, bool pair=true) {
        if (!pair && j-start<16 && ((j-start)&1))
            return _mm256_srli_epi16(words[(j-start)/2],8);
        if (j-start >= 16 || ((j-start)&1)) {
            const __m128i pad = _mm_set1_epi8(SUPER_HARD_MASK);
            Word tmp[8];
            for (int a=0;a<8;++a) {
                const __m128i l = a+first<t.n_targets ? slice(a+first,j) : pad;
                const __m128i u = a+8+first<t.n_targets ? slice(a+8+first,j) : pad;
                tmp[a]=_mm256_set_m128i(u,l);
            }
            Score16::Panel::transpose(tmp,words);
            start=j;
        }
        return words[(j-start)/2];
    }
};


using Mode=Score16::Mode;

inline Mode mode() {
    static const Mode result=[] {
        const char* s=std::getenv("CULET_DP8");
        if(s && !std::strcmp(s,"legacy"))return Mode::legacy;
        return s && !std::strcmp(s,"verify") ? Mode::verify : Mode::optimized;
    }();
    return result;
}

struct Profiles {
    Word a[32],b[32];
    Profiles(){
        for(int i=AMINO_ACID_COUNT;i<32;++i)a[i]=b[i]=Vec().data_;
    }
    static inline Word combine(Word x,Word y) {
        // packus is local to 128-bit halves. Undo the 8-lane interleave.
        return _mm256_permute4x64_epi64(_mm256_packus_epi16(x,y),0xd8);
    }
    inline void set(Word first,Word second,bool pair) {
        for (int q=0;q<AMINO_ACID_COUNT;++q) {
            a[q]=Vec(unsigned(q),first).data_;
            if(pair)b[q]=Vec(unsigned(q),second).data_;
        }
    }
};
struct Rows {
    FORCE_INLINE Word zero() { return Vec().data_; }
    FORCE_INLINE Word plus(Word x, Word y) { return (Vec(x)+Vec(y)).data_; }
    FORCE_INLINE Word minus(Word x, Word y) { return (Vec(x)-Vec(y)).data_; }
    FORCE_INLINE Word maximum(Word x, Word y) { return max(Vec(x),Vec(y)).data_; }
struct Column { Word gap = zero(), peak = zero(); };

// Same saturation at every arithmetic step as swipe_cell_update. No
// row counter, ID mask or direction storage is needed in this instantiation.
FORCE_INLINE Word cell(Word diag, Word match, Word bias, Word& horizontal,
                       Column& v, const Costs& cost) {
    const Word candidate = plus(diag,plus(match,bias));
    const Word h = maximum(maximum(candidate,horizontal),v.gap);
    v.peak = maximum(v.peak,h);
    const Word opened = minus(h,cost.open);
    horizontal = maximum(minus(horizontal,cost.extend),opened);
    v.gap = maximum(minus(v.gap,cost.extend),opened);
    return h;
}

// Run the masked prefix or a full unpaired column. A mask is a finite
// signed penalty. Apply it to the vertical state once per segment, including
// empty clipped segments, and to the incoming horizontal and substitution
// terms on each row. The final segment has zero penalties on all real lanes.
template<bool Direct>
static inline void prefix(Vec* h, Vec* e, const Sequence& query, const Vec* bias,
                   const Word* profile, Word seq, const Parts& parts, int base,
                   int lo, int hi, Column& v, const Costs& cost) {
    for (int part = 0; part < parts.count(); ++part) {
        const Word mask = _mm256_loadu_si256(reinterpret_cast<const Word*>(parts.mask(part)));
        v.gap = plus(v.gap,mask);
        const int begin = std::max(lo,parts.begin(part));
        const int stop = std::min(hi,parts.end(part));
        for (int k = begin; k < stop; ++k) {
            const int i = base + k;
            const unsigned q = unsigned(query[i]);
            const Word match = Direct ? (q < AMINO_ACID_COUNT ? Vec(q,seq).data_ : zero()) : profile[q];
            Word horizontal = plus(e[k+1].data_,mask);
            h[k].data_ = cell(h[k].data_,plus(match,mask),bias[i].data_,horizontal,v,cost);
            e[k].data_ = horizontal;
        }
    }
}

// Column j at row k and column j+1 at row k-1 consume the same query
// letter and correction. For the latter, the shifted horizontal predecessor
// is the first cell's output, and the diagonal is its preceding row's H.
// Only the second column has to be written back inside the common span.
static inline void paired(Vec* h, Vec* e, const Sequence& query, const Vec* bias,
                   const Profiles& prof, int base, int start, int hi, int hi2,
                   Column& left, Column& right, const Costs& cost) {
    Word previous = h[start-1].data_, out_gap = zero();
#if defined(__clang__)
#pragma clang loop unroll_count(2)
#elif defined(__GNUC__)
#pragma GCC unroll 2
#endif
    for (int k = start; k < hi; ++k) {
        const int i = base + k;
        const unsigned q = unsigned(query[i]);
        const Word b = bias[i].data_;
        Word horizontal = e[k+1].data_;
        const Word current = cell(h[k].data_,prof.a[q],b,horizontal,left,cost);
        out_gap = horizontal;
        h[k-1].data_ = cell(previous,prof.b[q],b,horizontal,right,cost);
        e[k-1].data_ = horizontal;
        previous = current;
    }
    if (hi2 == hi) {
        const int i = base + hi;
        Word horizontal = e[hi].data_;
        h[hi-1].data_ = cell(previous,prof.b[unsigned(query[i])],bias[i].data_,horizontal,right,cost);
        e[hi-1].data_ = horizontal;
    } else {
        h[hi-1].data_ = previous;
        e[hi-1].data_ = out_gap;
    }
}
};

using Column=Rows::Column;

// Byte scores use the original -128 encoding. Column numbers are *not*
// bytes. They stay in two separate 16-bit vectors, including on overflow.
struct Winners {
    Word best=Vec().data_,lo=_mm256_setzero_si256(),hi=_mm256_setzero_si256();
    inline void submit(Word peak,int j,Word end0,Word end1) {
        const Word col=_mm256_set1_epi16(int16_t(j));
        const Word live=_mm256_permute4x64_epi64(_mm256_packs_epi16(
            _mm256_cmpgt_epi16(end0,col),_mm256_cmpgt_epi16(end1,col)),0xd8);
        const Word change=_mm256_and_si256(live,_mm256_cmpgt_epi8(peak,best));
        best=_mm256_blendv_epi8(best,peak,change);
        lo=_mm256_blendv_epi8(lo,col,_mm256_cvtepi8_epi16(_mm256_castsi256_si128(change)));
        hi=_mm256_blendv_epi8(hi,col,_mm256_cvtepi8_epi16(_mm256_extracti128_si256(change,1)));
    }
    inline bool finished(int j,Word end0,Word end1) const {
        const Word col=_mm256_set1_epi16(int16_t(j));
        const Word live=_mm256_permute4x64_epi64(_mm256_packs_epi16(
            _mm256_cmpgt_epi16(end0,col),_mm256_cmpgt_epi16(end1,col)),0xd8);
        const Word done=_mm256_cmpeq_epi8(best,_mm256_set1_epi8(SCHAR_MAX));
        return _mm256_testc_si256(done,live)!=0;
    }
};
struct Result {
    alignas(32) int8_t scores[32];
    alignas(32) int16_t columns[32];
    void check(int n,const int8_t* ref,const int* cols) const {
        for(int i=0;i<n;++i)
            if(scores[i]!=ref[i] || columns[i]!=cols[i])
                throw std::runtime_error("CULET DP8 best score or column differs");
    }
};

inline bool eligible(const Targets8& t,const Params& p,int base) {
    if(p.v!=HspValues::NONE || p.reverse_targets || p.swipe_bin!=0 ||
       flag_any(p.flags,Flags::FULL_MATRIX|Flags::SEMI_GLOBAL) || t.n_targets<2 ||
       t.cols<=0 || t.cols>SHRT_MAX || t.cbs_mask() || !p.composition_bias ||
       int64_t(p.query.length())-base>INT_MAX)return false;
    for(int l=0;l<t.n_targets;++l) {
        const auto& s=t.subject_begin[l];
        if(s.carry_over.i1 || s.seq.empty() || t.pos[l]>=s.seq.length() ||
           int64_t(t.pos[l])+t.cols>INT_MAX)return false;
    }
    return true;
}

static NO_INLINE void run(const Targets8& t,const Sequence& query,const ::CBSBuffer<Vec,const int8_t*>& corr,
        const Parts& parts, Matrix<Vec>& dp, int origin,Vec open,Vec extend,Result& ret,
        culet::dp_bounds::Frontier* bounds) {
    const int band=dp.band(),qlen=query.length(),unmasked=parts.begin(parts.count()-1);
    Panel first(t),second(t,16);
    Word end0=_mm256_load_si256(reinterpret_cast<const Word*>(first.end));
    Word end1=_mm256_load_si256(reinterpret_cast<const Word*>(second.end));
    const Score16::Costs cost{open.data_,extend.data_};
    const Vec* bias=corr.data.data();
    Vec* const h=dp.score_.begin();
    Vec* const e=dp.hgap_.begin();
    Profiles prof;
    Winners win;
    for(int j=0;j<t.cols;) {
        const int base=origin+j,lo=std::max(0,-base),hi=std::min(band,qlen-base);
        const int start=std::max(lo,unmasked+1);
        const bool pair=j+1<t.cols && start<hi && hi-lo>=AMINO_ACID_COUNT;
        const Word x=first.letters(j,pair),y=second.letters(j,pair);
        const Word low=_mm256_set1_epi16(255);
        const Word seq=Profiles::combine(_mm256_and_si256(x,low),_mm256_and_si256(y,low));
        Column left;
        Word last_peak;
        if(!pair) {
            if(hi-lo<AMINO_ACID_COUNT)Rows::prefix<true>(h,e,query,bias,nullptr,seq,parts,base,lo,hi,left,cost);
            else {
                prof.set(seq,seq,false);
                Rows::prefix<false>(h,e,query,bias,prof.a,seq,parts,base,lo,hi,left,cost);
            }
            win.submit(left.peak,j,end0,end1);
            last_peak=left.peak;
            ++j;
        } else {
            Column right;
            const int hi2=std::min(band,qlen-base-1),lo2=std::max(0,-base-1);
            const Word other=Profiles::combine(_mm256_srli_epi16(x,8),_mm256_srli_epi16(y,8));
            prof.set(seq,other,true);
            if(lo<start) {
                if(!unmasked) {
                    Word gap=e[1].data_;
                    h[0].data_=Rows::cell(h[0].data_,prof.a[unsigned(query[base])],bias[base].data_,gap,left,cost);
                    e[0].data_=gap;
                } else {
                    Rows::prefix<false>(h,e,query,bias,prof.a,seq,parts,base,lo,start,left,cost);
                    Rows::prefix<false>(h,e,query,bias,prof.b,other,parts,base+1,lo2,start-1,right,cost);
                }
            }
            Rows::paired(h,e,query,bias,prof,base,start,hi,hi2,left,right,cost);
            win.submit(left.peak,j,end0,end1);
            win.submit(right.peak,j+1,end0,end1);
            last_peak=right.peak;
            j+=2;
        }
        if (bounds && bounds->due(j)) {
            alignas(32) int8_t best[32],last[32];
            _mm256_store_si256(reinterpret_cast<Word*>(best),win.best);
            _mm256_store_si256(reinterpret_cast<Word*>(last),last_peak);
            if (bounds->freeze(j,best,last,[&](int k,int a) {
                    return extract_channel(h[k],a);
                },first.end,second.end)) break;
            end0=_mm256_load_si256(reinterpret_cast<const Word*>(first.end));
            end1=_mm256_load_si256(reinterpret_cast<const Word*>(second.end));
        }
        // All remaining lanes have already reached 255. No subsequent
        // column can improve a saturated maximum or change its first index.
        if((j&15)<2 && win.finished(j,end0,end1))break;
    }
    _mm256_store_si256(reinterpret_cast<Word*>(ret.scores),win.best);
    _mm256_store_si256(reinterpret_cast<Word*>(ret.columns),win.lo);
    _mm256_store_si256(reinterpret_cast<Word*>(ret.columns+16),win.hi);
}
}
#endif
