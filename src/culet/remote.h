// SPDX-License-Identifier: GPL-3.0-or-later
// Protein and translated-query front end. For blastx, each query index is
// the original query number times six plus the frame. Keep this index intact
// until the standard hit buffer groups the frames for alignment and output.
#pragma once
#include "search/seed_array/seed_workers.h"
#include "search/hit_buffer.h"
#include "stats/score_matrix.h"
#include "culet/seed_span.h"
#include "culet/bitmap.h"
#include "culet/fingerprint_pairs.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <limits>
#include <iterator>
#include <memory>
#include <new>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define CULET_REMOTE_AVX2 1
#endif

namespace culet { namespace remote {
using U32 = uint32_t;
// ARNDCQEGHILKMFPSTWYV, with KR, DE, IV, FY each sharing a symbol.
constexpr uint8_t map16[] = {0,1,2,3,4,5,3,6,7,8,9,1,10,11,12,13,14,15,11,8};
constexpr unsigned left = 13;
constexpr unsigned identities = 9; // Same 32-letter identity floor as ultra-sensitive.
constexpr int min_score = 45; // about 24 ungapped bits, unscaled BLOSUM62
constexpr unsigned parts = 256;
constexpr unsigned tile = 128;
struct Projection { unsigned a,b,c; };
constexpr Projection projections[] = {{1,2,3},{1,3,4},{2,5,6}};
constexpr unsigned word_count=16*16*16*16;

// The first two projections share the window, anchor and X-drop start.
// They differ only at offset 2 vs 4. Check the OTHER complete word's
// original cap before coalescing. A rejected word has no ownership.
struct Ownership {
    const U32* other=nullptr;
    size_t cap=0;
    bool first=false;
    unsigned copies(const uint8_t* a,const uint8_t* b) const noexcept {
        if (!other) return 1;
        const unsigned offset=first?4:2;
        if (a[offset]>=20 || b[offset]>=20 || map16[a[offset]]!=map16[b[offset]]) return 1;
        const unsigned key=16*map16[b[0]] + map16[b[first?3:2]]
            + parts*(16*map16[b[1]]+map16[b[first?4:3]]);
        return other[key]>cap ? 1u : (first?2u:0u);
    }
};

// Private 32-byte gaps prevent comparisons across sequence ends. Query
// and reference have distinct fillers so that padding cannot match.
struct Block {
    const SequenceSet& input;
    std::vector<U32> start, page;
    std::vector<uint8_t> residues;
    explicit Block(const SequenceSet& seq, uint8_t filler) : input(seq) {
        const uint64_t size = uint64_t(seq.raw_len()) + 32ull*seq.size() + 64;
        if (size > std::numeric_limits<U32>::max())
            throw std::runtime_error("--remote block too large, reduce --block-size");
        start.resize(size_t(seq.size())+1);
        residues.assign(size, filler);
        for (size_t i=0; i<=seq.size(); ++i)
            start[i]=U32(seq.limits_begin()[i]+32*i);
        U32 id=0;
        for (size_t p=0; p<size; p+=256) {
            while (id+1<seq.size() && start[id+1]<=p) ++id;
            page.push_back(id);
        }
        culet::seed_workers().run(config.threads_, [&](size_t lane) {
            for (size_t i=size_t(seq.size())*lane/config.threads_; i<size_t(seq.size())*(lane+1)/config.threads_; ++i) {
                const auto x=seq[i];
                auto dst=residues.data()+start[i];
                for (int j=0; j<x.length(); ++j) {
                    const uint8_t a=uint8_t(x.data()[j]);
                    dst[j]=a<20 ? a : filler;
                }
            }
        });
    }
    U32 locate(U32 p) const {
        U32 i=page[p>>8];
        while(start[i+1]<=p) ++i;
        return i;
    }
    const uint8_t* ptr(U32 p) const { return residues.data()+p; }
    const uint8_t* window(U32 p) const {
        return residues.data()+p-left;
    }
};

template<class Visit>
inline void enumerate_range(const Block& block, Projection shape, size_t first, size_t end, Visit visit) {
    for (size_t i=first;i<end;++i) {
        const U32 stop=block.start[i+1]-33;
        for (U32 p=block.start[i];p+shape.c<stop;++p) {
            const auto x=block.ptr(p);
            unsigned a=x[0], b=x[shape.a], c=x[shape.b], d=x[shape.c];
            if (a>=20 || b>=20 || c>=20 || d>=20) continue;
            const unsigned lo=map16[a]*16+map16[c], hi=map16[b]*16+map16[d];
            visit(p,lo+parts*hi);
        }
    }
}

template<class Visit>
inline void enumerate(const Block& block, Projection shape, size_t lane, size_t threads, Visit visit) {
    const size_t n=block.input.size();
    enumerate_range(block,shape,n*lane/threads,n*(lane+1)/threads,visit);
}

// Radix partition, then counting sort within the owned low byte. Scratch
// memory is reused between shapes, so only one occurrence per residue is live.
struct Entry { U32 pos; uint16_t key; };
constexpr unsigned groups=word_count/parts;
static_assert(parts*groups == word_count,"incomplete seed table");
using Slices=std::array<std::vector<Entry>,parts>;
struct Index {
    const Block& block;
    std::vector<Slices> by_lane;
    explicit Index(const Block& block) : block(block), by_lane(config.threads_) {}
    void build(size_t lane, Projection shape) {
        auto& chunks=by_lane[lane];
        for (auto& v:chunks) v.clear();
        enumerate(block,shape,lane,config.threads_,[&](U32 p,unsigned key){
            chunks[key%parts].push_back({p,uint16_t(key/parts)});
        });
    }
};
struct Groups {
    size_t begin[groups+1];
    std::vector<U32> loc;
    void gather(const Index& idx, unsigned shard) {
        size_t cursor[groups]={};
        for (const auto& l:idx.by_lane)
            for (auto h:l[shard]) ++cursor[h.key];
        begin[0]=0;
        for (unsigned i=0;i<groups;++i) {
            begin[i+1]=begin[i]+cursor[i];
            cursor[i]=begin[i];
        }
        loc.resize(begin[groups]);
        for (const auto& l:idx.by_lane)
            for (auto h:l[shard]) loc[cursor[h.key]++]=h.pos;
    }
};

// Extend away from the middle of the seed on both sides, never across
// a masked letter or a delimiter. Stop at a bounded X-drop. This score
// only admits anchors; it is never exposed as a final bit score.
inline int score(const uint8_t* q,const uint8_t* t,const int8_t* matrix,int drop) {
    int total=0;
    for (int step:{-1,1}) {
        int best=0, cur=0;
        const int first=(step<0 ? -1 : 0);
        for (int j=first;j!=first+step*64;j+=step) {
            if (q[j]>=20 || t[j]>=20) break;
            cur+=matrix[q[j]*32+t[j]];
            best=std::max(best,cur);
            if (cur+drop<best) break;
        }
        total+=best;
    }
    return total;
}

struct alignas(32) Window { uint8_t residues[32]; };
using Compare=unsigned (*)(const uint8_t*, const Window*, unsigned, unsigned*);
using PairPanel=fingerprint::PairPanel;
static_assert(tile==PairPanel::capacity && identities==9,"remote cover assumptions");
inline std::array<unsigned,4> seed_offsets(Projection shape) {
    return {left,left+shape.a,left+shape.b,left+shape.c};
}
// A 16-residue exact run ending at the third letter contains earlier
// candidate starts. Suppress redundant interior seeds (heuristic).
inline unsigned portable(const uint8_t* q,const Window* t,unsigned n,unsigned* matches) {
    unsigned found=0;
    for (unsigned i=0;i<n;++i) {
        unsigned same=0, mask=0;
        for (unsigned j=0;j<32;++j) {
            unsigned equal=q[j]==t[i].residues[j];
            same+=equal;
            mask|=equal<<j;
        }
        if (same>=identities && (mask&0xffffu)!=0xffffu) matches[found++]=i;
    }
    return found;
}
#ifdef CULET_REMOTE_AVX2
// Query the K-th set bit of the position mask without a population count.
__attribute__((target("avx2,bmi2")))
inline unsigned deposit(const uint8_t* q,const Window* t,unsigned n,unsigned* matches) {
    const auto a=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q));
    unsigned found=0;
    for (unsigned i=0;i<n;++i) {
        const auto b=_mm256_load_si256(reinterpret_cast<const __m256i*>(t+i));
        const unsigned m=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a,b)));
        const bool keep=bitmap::at_least32<identities>(m);
        if (keep && (m&0xffffu)!=0xffffu) matches[found++]=i;
    }
    return found;
}
__attribute__((target("avx2,popcnt")))
inline unsigned compare32(const uint8_t* q,const Window* t,unsigned n,unsigned* matches) {
    const auto a=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q));
    unsigned found=0;
    // Independent popcounts let the CPU overlap the vector -> scalar latency.
    unsigned i=0;
    for (;i+4<=n;i+=4) {
        unsigned m[4];
        for (unsigned j=0;j<4;++j) {
            const auto b=_mm256_load_si256(reinterpret_cast<const __m256i*>(t+i+j));
            m[j]=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a,b)));
        }
        for (unsigned j=0;j<4;++j)
            if (__builtin_popcount(m[j])>=int(identities) && (m[j]&0xffffu)!=0xffffu)
                matches[found++]=i+j;
    }
    for (;i<n;++i) {
        const auto b=_mm256_load_si256(reinterpret_cast<const __m256i*>(t+i));
        const unsigned mask=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(a,b)));
        if (__builtin_popcount(mask)>=int(identities) && (mask&0xffffu)!=0xffffu)
            matches[found++]=i;
    }
    return found;
}
#endif

struct alignas(64) ScanCounts {
    uint64_t windows=0, checked=0, dense=0, passed=0, records=0;
};

// A panel may hold a query posting list or a block of reference windows.
// Set bits are visited in the same order as the original column loop.
struct Panels {
    std::vector<bitmap::RemotePanel> rows;
    void resize(size_t n) {
        rows.clear();
        rows.resize(n);
    }
    void fill(size_t offset,const Window* w,unsigned n) {
        for (unsigned j=0;j<n/bitmap::lanes;++j) {
            for (unsigned bit=0;bit<bitmap::lanes;++bit) {
                const auto* x=w[j*bitmap::lanes+bit].residues;
                rows[offset+j].add(bit,x);
            }
        }
    }
    unsigned select(const uint8_t* x,const Window* w,unsigned n,
                    size_t offset,unsigned* hits,Compare tail) const {
        unsigned found=0,i=0;
        for (;i+bitmap::lanes<=n;i+=bitmap::lanes,++offset) {
            const auto keep=rows[offset].select(x);
            found+=bitmap::unpack(keep,i,hits+found);
        }
        if (i<n) {
            const unsigned extra=tail(x,w+i,n-i,hits+found);
            for (unsigned j=0;j<extra;++j) hits[found+j]+=i;
            found+=extra;
        }
        return found;
    }
};
static_assert(tile%bitmap::lanes==0,"tiles must not split a panel");

inline bool direct_bitmap() {
#ifdef CULET_REMOTE_AVX2
    return bitmap::enabled() && bitmap::bmi2() && __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}

// Count target words once per reference block, never per query tile.
inline std::vector<U32> frequencies(const Block& target,Projection shape,unsigned words) {
    const size_t lanes=config.threads_;
    std::vector<std::vector<U32>> histogram(lanes);
    culet::seed_workers().run(lanes,[&](size_t lane) {
        auto& count=histogram[lane];
        count.assign(words,0);
        enumerate(target,shape,lane,lanes,[&](U32,unsigned k){++count[k];});
    });
    auto& freq=histogram[0];
    for (size_t i=1;i<lanes;++i)
        for (unsigned k=0;k<words;++k) freq[k]+=histogram[i][k];
    return std::move(histogram[0]);
}

inline void stream(Search::Config& cfg,const Block& query,const Block& target,
                   Projection shape,const std::vector<U32>& freq,
                   size_t cap,Compare compare,size_t first,size_t last,bool pack,Ownership owner={}) {
    const auto* matrix=score_matrix.matrix8();
    const auto& stop=cfg.search_pool.stop();
    const size_t lanes=config.threads_, words=freq.size();
    std::vector<ScanCounts> counts(lanes);
    // A tile boundary only splits the query posting list. In particular
    // the frequency cap above is computed on the complete target block.
    struct Range { U32 begin=0, end=0; };
    std::vector<Range> span(words);
    enumerate_range(query,shape,first,last,[&](U32,unsigned k){++span[k].end;});
    U32 total=0;
    for (unsigned k=0;k<words;++k) {
        const U32 count=(freq[k] && freq[k]<=cap) ? span[k].end : 0;
        span[k]={total,total};
        total+=count;
    }
    std::vector<Window> context(total);
    std::vector<U32> position(total);
    enumerate_range(query,shape,first,last,[&](U32 a,unsigned k){
        if (!freq[k] || freq[k]>cap) return;
        const unsigned i=span[k].end++;
        position[i]=a;
        std::memcpy(context[i].residues,query.window(a),32);
    });
    const bool use_bitmap=bitmap::enabled();
    Panels panels;
    std::vector<U32> bases;
    if (use_bitmap) {
        bases.assign(words,UINT32_MAX);
        bitmap::Counts counts_by_key;
        for (unsigned k=0;k<words;++k) {
            const U32 n=span[k].end-span[k].begin;
            const U32 blocks=freq[k]>=bitmap::lanes ? n/bitmap::lanes : 0;
            if (blocks) {
                bases[k]=U32(counts_by_key.built);
                counts_by_key.built+=blocks;
                counts_by_key.blocks+=uint64_t(blocks)*freq[k];
                counts_by_key.pairs+=uint64_t(blocks)*bitmap::lanes*freq[k];
            }
            counts_by_key.single+=uint64_t(n-blocks*bitmap::lanes)*freq[k];
        }
        panels.resize(counts_by_key.built);
        for (unsigned k=0;k<words;++k)
            if (bases[k]!=UINT32_MAX)
                panels.fill(bases[k],context.data()+span[k].begin,span[k].end-span[k].begin);
        if (bitmap::tracing()) {
            if (!direct_bitmap()) counts_by_key.single=0;
            counts_by_key.flush();
        }
    }
    // Streaming indexes query postings. The target frequency is still
    // computed on the complete target block, before any query tiling.
    std::vector<PairPanel> pair_panels;
    std::vector<U32> pair_bases;
    // The legacy bitmap tracer counts all visits before scanning. Keep its
    // original dispatch while those counters are being collected.
    if (fingerprint::remote_pairs_enabled() && !(use_bitmap && bitmap::tracing())) {
        constexpr size_t max_panels=(16u<<20)/sizeof(PairPanel);
        try {
            pair_bases.assign(words,UINT32_MAX);
            size_t total_pairs=0;
            for (unsigned k=0;k<words;++k) {
                const U32 n=span[k].end-span[k].begin;
                const size_t blocks=n/tile+(n%tile>=PairPanel::min_columns);
                if (freq[k]<PairPanel::min_reuse || !blocks || blocks>max_panels-total_pairs) continue;
                pair_bases[k]=U32(total_pairs);
                total_pairs+=blocks;
            }
            pair_panels.resize(total_pairs);
            for (unsigned k=0;k<words;++k) {
                if (pair_bases[k]==UINT32_MAX) continue;
                const U32 n=span[k].end-span[k].begin;
                for (size_t j=0;j+PairPanel::min_columns<=n;j+=tile) {
                    const unsigned count=unsigned(std::min<size_t>(tile,n-j));
                    pair_panels[pair_bases[k]+j/tile].build(
                        context.data()+span[k].begin+j,count,seed_offsets(shape));
                }
            }
        } catch (const std::bad_alloc&) {
            pair_panels.clear();
            pair_bases.clear();
        }
    }
    auto test=[&](const uint8_t* x,U32 k,U32 i,unsigned n,unsigned* hits) {
        if (!pair_panels.empty() && n>=PairPanel::min_columns && pair_bases[k]!=UINT32_MAX) {
            unsigned found;
            const auto& panel=pair_panels[pair_bases[k]+(i-span[k].begin)/tile];
            if (panel.select(x,context.data()+i,n,hits,found,compare)) return found;
        }
        if (use_bitmap && n>=bitmap::lanes && bases[k]!=UINT32_MAX)
            return panels.select(x,context.data()+i,n,bases[k]+(i-span[k].begin)/bitmap::lanes,hits,compare);
        return compare(x,context.data()+i,n,hits);
    };
    culet::seed_workers().run(lanes,[&](size_t lane) {
        Search::HitBuffer::Writer out(*cfg.seed_hit_buf,lane);
        unsigned hits[tile];
        if (!pack) {
            enumerate(target,shape,lane,lanes,[&](U32 b,unsigned k) {
                const Range range=span[k];
                for (U32 i=range.begin;i<range.end;i+=tile) {
                    const unsigned n=std::min(tile,range.end-i);
                    const unsigned count=test(target.window(b),k,i,n,hits);
                    for (unsigned j=0;j<count;++j) {
                        const U32 a=position[i+hits[j]];
                        const unsigned copies=owner.copies(query.ptr(a),target.ptr(b));
                        if (!copies) continue;
                        const int s=score(query.ptr(a)+shape.a,target.ptr(b)+shape.a,matrix,config.raw_ungapped_xdrop);
                        if (s<min_score) continue;
                        const U32 tid=target.locate(b), qid=query.locate(a);
                        out.new_query(qid,a-query.start[qid]+shape.a);
                        out.write(qid,PackedLoc(b-32ull*tid+shape.a),uint16_t(s),tid);
                        if (copies==2) {
                            architecture::add(architecture::shared_scores);
                            out.write(qid,PackedLoc(b-32ull*tid+shape.a),uint16_t(s),tid);
                        }
                    }
                }
            });
            return;
        }
        auto& stat=counts[lane];
        auto flush=[&](seed_span::Entry e) {
            const auto* a=query.ptr(e.q);
            const auto* b=target.ptr(e.t);
            const int drop=config.raw_ungapped_xdrop;
            constexpr int cutoff=min_score;
            int maximum=0;
            unsigned accepted=0;
            if (e.mask==1) {
                maximum=score(a,b,matrix,drop);
                if (maximum<cutoff) return;
                accepted=1;
            } else {
                unsigned count=0,width=0;
                for (unsigned m=e.mask;m;m&=m-1) ++count;
                for (unsigned m=e.mask;m>>=1;) ++width;
                int sums[seed_span::span]={};
                // Four full scans already read more cells than the two
                // shared intervals. Sparse groups keep the scalar kernel.
                if (count>=4) {
                    seed_span::both_sides(a,b,matrix,drop,width,sums);
                    stat.dense+=count;
                }
                for (unsigned d=0;d<=width;++d) {
                    if (!(e.mask&(1u<<d))) continue;
                    const int s=count>=4 ? sums[d] : score(a+d,b+d,matrix,drop);
                    if (s<cutoff) continue;
                    accepted|=1u<<d;
                    maximum=std::max(maximum,s);
                }
                if (!accepted) return;
                while (!(accepted&1u)) { ++e.q; ++e.t; accepted>>=1; }
                e.mask=uint16_t(accepted);
            }
            const U32 qid=query.locate(e.q), tid=target.locate(e.t);
            out.new_query(qid,e.encode(e.q-query.start[qid]));
            out.write(qid,PackedLoc(e.t-32ull*tid),uint16_t(maximum),tid);
            ++stat.records;
            for (unsigned m=accepted;m;m&=m-1) ++stat.passed;
        };
        seed_span::Buffer<decltype(flush)> pending(pack,flush);
        enumerate(target,shape,lane,lanes,[&](U32 b,unsigned k) {
            const Range range=span[k];
            stat.windows+=range.end-range.begin;
            for (U32 i=range.begin;i<range.end;i+=tile) {
                const unsigned n=std::min(tile,range.end-i);
                const unsigned count=test(target.window(b),k,i,n,hits);
                stat.checked+=count;
                for (unsigned j=0;j<count;++j) {
                    const U32 a=position[i+hits[j]];
                    pending.put(a+shape.a,b+shape.a);
                }
            }
        });
        pending.finish();
    });
    if (stop) throw std::runtime_error("Remote seed hit writer stopped.");
    if (pack && config.verbosity>=1) {
        ScanCounts total;
        for (const auto& c:counts) {
            total.windows+=c.windows; total.checked+=c.checked; total.dense+=c.dense;
            total.passed+=c.passed; total.records+=c.records;
        }
        *message_stream << "CULET windows=" << total.windows << " checked=" << total.checked
            << " shared=" << total.dense << " passed=" << total.passed
            << " records=" << total.records << std::endl;
    }
}

inline Compare comparison() {
    Compare compare=portable;
#ifdef CULET_REMOTE_AVX2
    if (direct_bitmap()) return deposit;
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt"))
        compare=compare32;
#endif
    return compare;
}

// Keep the original reference block, frequency cut, query IDs and ordering.
// All shapes have to finish a tile before it is sent to ranking/extension.
inline bool tiled(const Search::Config& cfg) {
    // seed_span::enabled requires blastp. Translated contexts stay separate
    // through scoring and go to DIAMOND's own frame-aware hit buffer.
    if (!seed_span::enabled() || config.no_reorder || config.multiprocessing ||
        cfg.lazy_masking || cfg.iterated() || !(*cfg.output_format==OutputFormat::blast_tab))
        return false;
    const auto& q=cfg.query->seqs();
    return q.size() && cfg.target->seqs().letters()>4*q.letters() &&
        q.max_len(0,q.size())<=int(seed_span::limit);
}

template<class Consume>
inline void for_tiles(Search::Config& cfg,Consume consume) {
    const Block query(cfg.query->seqs(),30), target(cfg.target->seqs(),31);
    const auto cmp=comparison();
    const size_t cap=std::max<size_t>(64,target.input.letters()/(word_count/32));
    std::array<std::vector<U32>,std::size(projections)> freq;
    for (size_t p=0;p<freq.size();++p)
        freq[p]=frequencies(target,projections[p],word_count);
    size_t first=0;
    while (first<query.input.size()) {
        size_t last=first+1;
        while (last<query.input.size() && query.start[last+1]-query.start[first]<=(1u<<20)) ++last;
        consume(U32(first),U32(last),[&] {
            for (size_t p=0;p<freq.size();++p)
                stream(cfg,query,target,projections[p],freq[p],cap,cmp,first,last,true);
        });
        first=last;
    }
}

inline void search(Search::Config& cfg) {
    const Compare compare=comparison();
    const Block query(cfg.query->seqs(),30), target(cfg.target->seqs(),31);
    Index qi(query), ti(target);
    const auto* matrix=score_matrix.matrix8();
    const auto& stop=cfg.search_pool.stop();
    const bool share=architecture::second() && culet::enabled() &&
        config.command==Config::blastp && !config.no_reorder && !config.frame_shift;
    std::array<std::vector<U32>,2> counts;
    if (share) {
        for (unsigned s=0;s<2;++s) counts[s]=frequencies(target,projections[s],word_count);
    }
    // Ignore very frequent target words (>32 times uniform expectation),
    // keeping the floor high enough for small libraries.
    for (size_t sid=0;sid<std::size(projections);++sid) {
        const Projection shape=projections[sid];
        const size_t cap=std::max<size_t>(64,target.input.letters()/(word_count/32));
        const Ownership owner{share && sid<2 ? counts[1-sid].data() : nullptr,cap,sid==0};
        TaskTimer timer;
        if (query.input.letters() * sizeof(Window) <= (32u<<20) &&
                target.input.letters()>4*query.input.letters()) {
            timer.go("Streaming target protein seeds");
            if (share && sid<2)
                stream(cfg,query,target,shape,counts[sid],cap,compare,0,query.input.size(),false,owner);
            else {
                const auto freq=frequencies(target,shape,word_count);
                stream(cfg,query,target,shape,freq,cap,compare,0,query.input.size(),false);
            }
            timer.finish();
            continue;
        }
        timer.go("Indexing short spaced protein seeds");
        culet::seed_workers().run(config.threads_,[&](size_t lane){
            qi.build(lane,shape); ti.build(lane,shape);
        });
        timer.go("Comparing short spaced protein seeds");
        std::atomic<unsigned> next{0};
        culet::seed_workers().run(config.threads_,[&](size_t lane){
            Search::HitBuffer::Writer out(*cfg.seed_hit_buf,lane);
            Groups q,t;
            Window windows[tile];
            unsigned hits[tile];
            Panels panels;
            const bool bitmap_on=bitmap::enabled(), direct=direct_bitmap();
            std::unique_ptr<PairPanel> pairs;
            if (fingerprint::remote_pairs_enabled() && !(bitmap_on && bitmap::tracing()))
                pairs.reset(new (std::nothrow) PairPanel);
            bitmap::Counts activity;
            for (;;) {
                const unsigned sh=next.fetch_add(1);
                if (sh>=parts || stop) break;
                q.gather(qi,sh); t.gather(ti,sh);
                for (unsigned k=0;k<groups;++k) {
                    if (q.begin[k]==q.begin[k+1] || t.begin[k+1]-t.begin[k]>cap) continue;
                    for (size_t i=t.begin[k];i<t.begin[k+1];i+=tile) {
                        const unsigned n=unsigned(std::min<size_t>(tile,t.begin[k+1]-i));
                        for (unsigned j=0;j<n;++j)
                            std::memcpy(windows[j].residues,target.window(t.loc[i+j]),32);
                        const size_t reuse=q.begin[k+1]-q.begin[k];
                        // Nonstreaming mode indexes target postings instead.
                        const bool indexed=pairs && reuse>=PairPanel::min_reuse && n>=PairPanel::min_columns
                            && pairs->build(windows,n,seed_offsets(shape));
                        const unsigned blocks=(bitmap_on && reuse>=bitmap::lanes) ? n/bitmap::lanes : 0;
                        if (blocks) {
                            panels.resize(blocks);
                            panels.fill(0,windows,n);
                        }
                        if (bitmap_on && bitmap::tracing()) {
                            activity.built+=blocks;
                            activity.blocks+=blocks*reuse;
                            activity.pairs+=blocks*bitmap::lanes*reuse;
                            if (direct) activity.single+=(n-blocks*bitmap::lanes)*reuse;
                        }
                        for (size_t j=q.begin[k];j<q.begin[k+1];++j) {
                            const U32 a=q.loc[j];
                            unsigned count;
                            if (!indexed || !pairs->select(query.window(a),windows,n,hits,count,compare))
                                count=blocks ? panels.select(query.window(a),windows,n,0,hits,compare)
                                    : compare(query.window(a),windows,n,hits);
                            if (!count) continue;
                            const U32 qid=query.locate(a);
                            for (unsigned h=0;h<count;++h) {
                                const U32 b=t.loc[i+hits[h]];
                                const unsigned copies=owner.copies(query.ptr(a),target.ptr(b));
                                if (!copies) continue;
                                const int s=score(query.ptr(a)+shape.a,target.ptr(b)+shape.a,matrix,config.raw_ungapped_xdrop);
                                if (s<min_score) continue;
                                const U32 tid=target.locate(b);
                                out.new_query(qid,a-query.start[qid]+shape.a);
                                out.write(qid,PackedLoc(b-32ull*tid+shape.a),uint16_t(s),tid);
                                if (copies==2) {
                                    architecture::add(architecture::shared_scores);
                                    out.write(qid,PackedLoc(b-32ull*tid+shape.a),uint16_t(s),tid);
                                }
                            }
                        }
                    }
                }
            }
            activity.flush();
        });
        timer.finish();
        if (stop) throw std::runtime_error("Remote seed hit writer stopped.");
    }
}
} }
#ifdef CULET_REMOTE_AVX2
#undef CULET_REMOTE_AVX2
#endif
