// SPDX-License-Identifier: GPL-3.0-or-later
#include "culet/seed_catalog.h"
#include "culet/policy.h"
#include "architecture.h"
#include "basic/config.h"
#include "basic/shape_config.h"
#include "data/block/block.h"
#include "search/seed_array/flags.h"
#include "util/log_stream.h"
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <climits>
#include <fstream>
#include <zlib.h>
#ifndef _WIN32
#include <unistd.h>
#endif

namespace culet { namespace seeds {
using anchors::Bytes;
using anchors::put;
using anchors::check;

bool eligible(const Block& block,const EnumCfg& cfg,int bits) {
#if defined(SEQ_MASK) && !defined(LONG_SEEDS) && !defined(FREQUENCY_MASKING)
    if (!architecture::on("CULET_SEED_CSR") || !culet::enabled() ||
        config.command!=Config::blastp || config.sensitivity!=Sensitivity::DEFAULT ||
        config.algo!=Config::Algo::DOUBLE_INDEXED || config.mode_remote || config.self ||
        !config.shape_mask.empty() || config.target_indexed || config.global_ranking_targets ||
        config.freq_masking || config.lin_stage1_query || config.lin_stage1_target ||
        config.min_query_len || bits<2 || bits>20 || cfg.skip || cfg.skip_seed_positions ||
        cfg.code!=SeedEncoding::SPACED_FACTOR || cfg.filter_masked_seeds || cfg.mask_seeds ||
        cfg.minimizer_window || cfg.sketch_size || cfg.filter_low_complexity_seeds ||
        cfg.mask_low_complexity_seeds || shapes.count()!=2 || shapes[0].weight_!=10 ||
        shapes[1].weight_!=10 || Reduction::get_reduction().size()!=10 ||
        (cfg.soft_masking!=MaskingAlgo::NONE && cfg.soft_masking!=MaskingAlgo::MOTIF))
        return false;
    uint64_t mib=512;
    if (const char* s=std::getenv("CULET_CSR_MIB")) {
        char* end=nullptr;
        mib=std::strtoul(s,&end,10);
        if (!*s || *end || !mib || mib>65536) return false;
    }
    const auto& seq=block.seqs();
    // Conservative admission estimate, per block, including cold sort scratch.
    const uint64_t n=seq.raw_len();
    const uint64_t estimate=n*128 + 64ull*(1ull<<bits)*(1+config.threads_)+16ull*seq.size();
    return n && n<UINT32_MAX && estimate<=(mib<<20);
#else
    return false;
#endif
}

void Catalog::build(const Counts& h,PerLane& lanes) {
    // Partition in lane order, then stable radix-sort by the remaining key.
    // Keep original ordinal so scatter restores exact HashJoin input order.
    const size_t rows=h.size()*partitions;
    std::vector<std::vector<Input>> relation(rows);
    for (size_t r=0;r<rows;++r) {
        size_t n=0;
        for (const auto& lane:h[r/partitions]) n+=lane[r%partitions];
        relation[r].reserve(n);
    }
    for (auto& lane:lanes) {
        for (const auto& x:lane) {
            auto& data=relation[x.partition];
            data.push_back({x.key,x.pos,U32(data.size())});
        }
        std::vector<Cell>().swap(lane);
    }
    std::vector<Input> tmp;
    for (auto& data:relation) {
        first.push_back(keys.size());
        anchors::radix(data,tmp,[](const Input& x){return x.key;});
        for (size_t i=0;i<data.size();) {
            Key group{data[i].key,0,postings.size()};
            U32 pos=0,ord=0;
            do {
                const Input& x=data[i++];
                if (group.count) check(x.pos>pos && x.order>ord);
                put(postings,x.pos-pos); put(postings,x.order-ord);
                pos=x.pos; ord=x.order;
                ++group.count;
            } while (i<data.size() && data[i].key==group.code);
            keys.push_back(group);
        }
        std::vector<Input>().swap(data);
    }
    first.push_back(keys.size());
    architecture::add(architecture::layouts);
}

namespace {
U32 checksum(const Bytes& b) {
    uLong value=crc32(0,nullptr,0);
    for (size_t i=0;i<b.size();i+=1u<<26)
        value=crc32(value,b.data()+i,unsigned(std::min<size_t>(b.size()-i,1u<<26)));
    return U32(value);
}
}

// An explicitly selected, caller-owned directory may cache reference
// blocks across processes. Query blocks never leave this process.
Identity::Identity(const Block& block,const EnumCfg& cfg,int bits) {
#ifndef _WIN32
    const auto dir=std::getenv("CULET_SEED_DIR");
    if (!cfg.catalog_reference || !dir || !*dir) return;
    const auto& seq=block.seqs();
    put(bytes,1); put(bytes,bits); put(bytes,U32(cfg.soft_masking));
    put(bytes,seq.size()); put(bytes,seq.raw_len()); put(bytes,cfg.partition->size());
    for (U32 i:*cfg.partition) put(bytes,i);
    for (int s=0;s<shapes.count();++s) {
        put(bytes,shapes[s].length_); put(bytes,shapes[s].mask_);
    }
    for (int a=0;a<AMINO_ACID_COUNT;++a) put(bytes,Reduction::get_reduction()(Letter(a)));
    for (size_t i=0;i<=seq.size();++i) put(bytes,seq.limits_begin()[i]);
    const auto* raw=reinterpret_cast<const uint8_t*>(seq.data());
    bytes.insert(bytes.end(),raw,raw+seq.raw_len());
    file=std::string(dir)+"/culet-csr-v1-"+std::to_string(bytes.size())+"-"+std::to_string(checksum(bytes))+".bin";
#endif
}

// CRC detects ordinary file corruption. Never rely on a hash to identify
// the reference. Treat this private cache as data from the local user.
std::shared_ptr<Catalog> Identity::open(Counts& h,int bits) const {
    if (file.empty()) return {};
    std::ifstream in(file,std::ios::binary);
    if (!in) return {};
    try {
        char magic[8];
        in.read(magic,sizeof(magic));
        if (!in || std::memcmp(magic,"CUCSR01\n",8)) return {};
        uint8_t block[8192];
        for (size_t i=0;i<bytes.size();i+=sizeof(block)) {
            const size_t n=std::min(sizeof(block),bytes.size()-i);
            in.read(reinterpret_cast<char*>(block),n);
            if (!in || std::memcmp(block,bytes.data()+i,n)) return {};
        }
        uint64_t size=0;
        U32 crc=0;
        in.read(reinterpret_cast<char*>(&size),sizeof(size));
        in.read(reinterpret_cast<char*>(&crc),sizeof(crc));
        const auto rows=h.size()*h.front().front().size();
        const uint64_t max=bytes.size()*64ull+rows*(64ull+10ull*h.front().size());
        if (!in || !size || size>max || size>SIZE_MAX) return {};
        const auto body=in.tellg();
        in.seekg(0,std::ios::end);
        if (!in || in.tellg()-body!=std::streamoff(size)) return {};
        in.seekg(body);
        Bytes blob(static_cast<size_t>(size));
        in.read(reinterpret_cast<char*>(blob.data()),size);
        if (!in || crc!=checksum(blob)) return {};
        auto result=std::make_shared<Catalog>(bits);
        auto hist=h;
        anchors::Reader reader{blob.data(),blob.data()+blob.size()};
        uint64_t count=0;
        for (auto& shape:hist) for (auto& lane:shape) for (auto& z:lane) {
            z=reader.get32(); count+=z;
            check(count<=bytes.size()*2ull);
        }
        for (size_t i=0;i<=rows;++i) {
            const auto n=reader.get();
            check(n<=count && (i ? n>=result->first.back() : n==0));
            result->first.push_back(size_t(n));
        }
        const auto nk=result->first.back();
        check(nk<=size/3);
        for (size_t i=0;i<nk;++i) {
            const U32 key=reader.get32(), n=reader.get32();
            const auto start=reader.get();
            check(n && start<size && (i ? start>result->keys.back().offset : !start));
            result->keys.push_back({key,n,start});
        }
        result->postings.assign(reader.p,reader.end);
        for (size_t i=0;i<rows;++i) {
            size_t n=0;
            for (const auto& lane:hist[i/result->partitions]) n+=lane[i%result->partitions];
            size_t used=0;
            for (size_t j=result->first[i];j<result->first[i+1];++j) used+=result->keys[j].count;
            check(n==used);
        }
        h.swap(hist);
        architecture::add(architecture::restored);
        *log_stream<<"CULET CSR: reused masked reference block\n";
        return result;
    } catch (const std::exception&) {
        return {};
    }
}

void Identity::save(const Catalog& c,const Counts& h) const {
#ifndef _WIN32
    if (file.empty()) return;
    Bytes data;
    for (const auto& shape:h) for (const auto& lane:shape)
        for (size_t z:lane) put(data,z);
    for (size_t n:c.first) put(data,n);
    for (const auto& k:c.keys) { put(data,k.code); put(data,k.count); put(data,k.offset); }
    data.insert(data.end(),c.postings.begin(),c.postings.end());
    std::string temp=file+".XXXXXX";
    int fd=::mkstemp(temp.data());
    if (fd<0) { *log_stream<<"CULET CSR: cache directory unavailable, keeping RAM index\n"; return; }
    FILE* fp=::fdopen(fd,"wb");
    if (!fp) { ::close(fd); std::remove(temp.c_str()); return; }
    const U32 crc=checksum(data);
    const uint64_t size=data.size();
    auto write=[&](const void* p,size_t n) { return std::fwrite(p,1,n,fp)==n; };
    bool ok=write("CUCSR01\n",8) && write(bytes.data(),bytes.size()) &&
        write(&size,sizeof(size)) && write(&crc,sizeof(crc)) && write(data.data(),data.size());
    if (std::fclose(fp)!=0) ok=false;
    if (!ok || std::rename(temp.c_str(),file.c_str())!=0) {
        std::remove(temp.c_str());
        *log_stream<<"CULET CSR: disk write failed, keeping RAM index\n";
    }
#endif
}
} }
