// SPDX-License-Identifier: GPL-3.0-or-later
#include "culet/hit_directory.h"
#include "culet/policy.h"
#include "architecture.h"
#include "align/def.h"
#include "search/hit.h"
#include "run/config.h"
#include "data/block/block.h"
#include "output/output_format.h"
#include "util/io/file.h"
#include "util/log_stream.h"
#include <cstring>
#include <mutex>
#ifndef _WIN32
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace culet { namespace anchors {
namespace {
constexpr uint64_t none=UINT64_MAX;
constexpr size_t header=sizeof(uint64_t)+2*sizeof(U32);
static size_t slab_limit(size_t bins) {
    // Bounded input plus scratch for the radix passes. The rest is streamed.
    size_t budget=64;
    if (const char* s=std::getenv("CULET_LAZY_MIB")) {
        char* end=nullptr;
        const auto n=std::strtoul(s,&end,10);
        if (!*s || *end || n<1 || n>4096)
            throw std::runtime_error("CULET_LAZY_MIB must be an integer from 1 to 4096");
        budget=size_t(n);
    }
    return std::max<size_t>(256,((budget<<20)/bins)/(sizeof(Point)*2));
}
}

bool Store::eligible(const Search::Config& cfg) {
#ifdef EVAL_TARGET
    return false;
#else
    return architecture::on("CULET_LAZY_HITS") && culet::enabled() &&
        config.command==::Config::blastp && config.sensitivity==Sensitivity::DEFAULT &&
        !config.mode_remote && !config.self && !config.swipe_all && !cfg.iterated() &&
        !config.global_ranking_targets && !config.lin_stage1_query && !cfg.lin_stage1_target &&
        !cfg.lin_index && !config.new_extension_pipeline && !config.frame_shift &&
        !config.reseek_diags && !config.hamming_ext && !config.diag_filter_cov.present() &&
        !config.diag_filter_id.present() && !config.trace_pt_membuf && !config.no_reorder &&
        config.max_hsps==1 && !config.multiprocessing && !config.add_self_aln &&
        align_mode.query_contexts==1 && cfg.extension_mode==Extension::Mode::BANDED_FAST &&
        *cfg.output_format==OutputFormat::blast_tab && !cfg.output_format->report_unaligned();
#endif
}

// Exactly one producer (the bin's queue consumer) writes each file. A chain
// of row fragments keeps only one offset per query in RAM between flushes.
struct Store::Bin {
    const U32 base;
    const size_t capacity;
    std::vector<uint64_t> heads;
    std::vector<Point> pending,tmp;
    Bytes meta,body;
    mutable File file;
    mutable std::mutex lock;
    uint64_t written=0, hits=0;
    const uint8_t* view=nullptr;
    Bin(U32 first,U32 end,size_t n):base(first),capacity(n),heads(end-first,none),file(Temporary()) {}
    ~Bin() {
#ifndef _WIN32
        if (view) ::munmap(const_cast<uint8_t*>(view),size_t(written));
#endif
    }

    void flush() {
        if (pending.empty()) return;
        order(pending,tmp);
        const auto end=pending.data()+pending.size();
        auto p=pending.data();
        while (p!=end) {
            const auto qid=p->query;
            check(qid>=base && qid-base<heads.size());
            meta.clear(); body.clear();
            U32 prev=0;
            do {
                const auto target=p->target;
                auto e=p;
                uint16_t s=0;
                while (e!=end && e->query==qid && e->target==target) {
                    s=std::max(s,e->score);
                    ++e;
                }
                const auto offset=body.size();
                encode(p,e,body);
                put(meta,target-prev);
                put(meta,s);
                put(meta,e-p);
                put(meta,body.size()-offset);
                prev=target;
                p=e;
            } while (p!=end && p->query==qid);
            check(meta.size()<=UINT32_MAX && body.size()<=UINT32_MAX);
            auto& head=heads[qid-base];
            const U32 m=U32(meta.size()), n=U32(body.size());
            file.write(head); file.write(m); file.write(n);
            file.write(meta.data(),m); file.write(body.data(),n);
            head=written;
            written+=header+uint64_t(m)+n;
        }
        pending.clear();
    }

    void seal() {
        flush();
        std::vector<Point>().swap(pending); std::vector<Point>().swap(tmp);
        Bytes().swap(meta); Bytes().swap(body);
        check(written==uint64_t(file.size()));
#ifndef _WIN32
        if (written && written<=SIZE_MAX) {
            void* p=::mmap(nullptr,size_t(written),PROT_READ,MAP_PRIVATE,fileno(file.file()),0);
            if (p!=MAP_FAILED) view=static_cast<const uint8_t*>(p);
        }
#endif
    }

    const uint8_t* read(uint64_t offset,size_t bytes,Bytes& scratch) const {
        check(offset<=written && bytes<=written-offset);
        if (view) return view+offset;
        scratch.resize(bytes);
        std::lock_guard<std::mutex> guard(lock);
        file.seek(int64_t(offset));
        file.read(scratch.data(),bytes);
        return scratch.data();
    }
};

Store::Store(const Search::Config& cfg,const std::vector<U32>& limits):
    limits_(limits),cfg_(cfg) {
    check(!limits.empty());
    const auto budget=slab_limit(limits.size());
    U32 first=0;
    for (U32 end:limits) {
        check(end>=first);
        bins_.emplace_back(new Bin(first,end,budget));
        first=end;
    }
    *log_stream<<"CULET deferred hit directory, points per run = "<<budget<<std::endl;
}
Store::~Store()=default;

void Store::append(size_t b,const std::vector<Search::Hit>& input) {
    auto& bin=*bins_[b];
    const auto& target=cfg_.target->seqs();
    if (bin.pending.capacity()==0) bin.pending.reserve(bin.capacity);
    for (const auto& x:input) {
        const auto p=cfg_.target_positions.locate(target,uint64_t(x.subject_));
        check(x.seed_offset_>=0 && p.first<target.size() && p.second<target.length(p.first) &&
            x.score_>0 && x.query_>=bin.base && x.query_<limits_[b]);
        bin.pending.push_back({x.query_,U32(p.first),U32(x.seed_offset_),U32(p.second),x.score_});
        if (bin.pending.size()==bin.capacity) bin.flush();
    }
    bin.hits+=input.size();
}
void Store::seal(size_t b) { bins_[b]->seal(); }
uint64_t Store::count(size_t b) const { return bins_[b]->hits; }
uint64_t Store::disk_size() const {
    uint64_t bytes=0;
    for (const auto& b:bins_) bytes+=b->written;
    return bytes;
}
U32 Store::bin(U32 qid) const {
    const auto it=std::upper_bound(limits_.begin(),limits_.end(),qid);
    check(it!=limits_.end());
    return U32(it-limits_.begin());
}
bool Store::has(U32 qid) const {
    const auto& b=*bins_[bin(qid)];
    return b.heads[qid-b.base]!=none;
}

void Store::lookup(U32 qid,Row& row) const {
    row.bin=bin(qid);
    const auto& b=*bins_[row.bin];
    row.records.clear(); row.first.clear(); row.hits=0;
    uint64_t ptr=b.heads[qid-b.base];
    while (ptr!=none) {
        const auto h=b.read(ptr,header,row.scratch);
        uint64_t prev;
        U32 m,n;
        std::memcpy(&prev,h,sizeof(prev));
        std::memcpy(&m,h+sizeof(prev),sizeof(m));
        std::memcpy(&n,h+sizeof(prev)+sizeof(m),sizeof(n));
        check(prev==none || prev<ptr);
        check(m && n && uint64_t(m)+n<=b.written-ptr-header);
        const uint8_t* first=b.read(ptr+header,m,row.scratch);
        Reader r{first,first+m};
        uint64_t position=ptr+header+m, end=position+n, target=0;
        while (r.p!=r.end) {
            target+=r.get32();
            const U32 score=r.get32(),count=r.get32(),bytes=r.get32();
            check(target<cfg_.target->seqs().size() && score>0 && score<=UINT16_MAX &&
                count && bytes && bytes<=end-position);
            row.records.push_back({position,U32(target),bytes,count,uint16_t(score)});
            row.hits+=count;
            position+=bytes;
        }
        check(position==end);
        ptr=prev;
    }
    std::vector<Record> tmp;
    radix(row.records,tmp,[](const Record& x){return x.target;});
    for (size_t i=0;i<row.records.size();++i)
        if (!i || row.records[i-1].target!=row.records[i].target) row.first.push_back(i);
    row.first.push_back(row.records.size());
    architecture::add(architecture::targets,row.size());
    architecture::add(architecture::fragments,row.records.size());
    architecture::add(architecture::total_points,row.hits);
}

void Store::materialize(Row& row,size_t target,U32 qlen) const {
    const auto& b=*bins_[row.bin];
    const auto tlen=cfg_.target->seqs().length(row.target(target));
    row.points.clear();
    for (size_t j=row.first[target];j<row.first[target+1];++j) {
        const auto& r=row.records[j];
        const auto* p=b.read(r.offset,r.bytes,row.scratch);
        decode({p,p+r.bytes},r.count,qlen,U32(tlen),[&](int i,int j){row.points.emplace_back(j,i);});
    }
    architecture::add(architecture::expanded);
    architecture::add(architecture::decoded,row.first[target+1]-row.first[target]);
    architecture::add(architecture::chosen_points,row.points.size());
    // The original subject order includes query position as the last tie-break.
    if (!std::is_sorted(row.points.begin(),row.points.end()))
        std::sort(row.points.begin(),row.points.end());
}

} }
