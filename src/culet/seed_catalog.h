// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "anchor_codec.h"
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct Block;
struct EnumCfg;

namespace culet { namespace seeds {
using U32 = uint32_t;
using Counts = std::vector<std::vector<std::vector<size_t>>>;

// Flattened CSR. Each (shape,partition) has a range of distinct keys.
// The posting stream stores both positive position deltas and deltas of
// the original ordinal. Thus even the join's encounter order is unchanged.
struct Catalog {
    struct Input { U32 key, pos, order; };
    struct Cell { U32 key, pos, partition; };
    struct Key { U32 code, count; uint64_t offset; };
    using PerLane=std::vector<std::vector<Cell>>;
    int bits;
    U32 partitions;
    std::vector<size_t> first;
    std::vector<Key> keys;
    anchors::Bytes postings;

    explicit Catalog(int b):bits(b),partitions(1u<<b) {}
    void build(const Counts& h, PerLane& lanes);

    template<class Write>
    bool read(size_t sid,U32 partition,size_t n,Write emit) const {
        const size_t row=sid*size_t(partitions)+partition;
        if (partition>=partitions || row+1>=first.size()) return false;
        size_t total=0;
        for (size_t k=first[row];k<first[row+1];++k) {
            const Key& group=keys[k];
            const uint64_t end=k+1==keys.size()?postings.size():keys[k+1].offset;
            if (end>postings.size() || end<=group.offset || !group.count) return false;
            anchors::Reader r{postings.data()+group.offset,postings.data()+end};
            uint64_t pos=0,ord=0;
            for (U32 j=0;j<group.count;++j) {
                const U32 dp=r.get32(), di=r.get32();
                if (j && (!dp || !di)) return false;
                pos+=dp; ord+=di;
                if (ord>=n || pos>UINT32_MAX) return false;
                emit(size_t(ord),group.code,U32(pos));
            }
            if (r.p!=r.end) return false;
            total+=group.count;
        }
        return total==n;
    }
};

// Input identity includes the entire masked block, boundaries, shapes,
// reduction, lane partition and format version. Hashes are locators only.
struct Identity {
    anchors::Bytes bytes;
    std::string file;
    explicit Identity(const Block& block,const EnumCfg& cfg,int bits);
    std::shared_ptr<Catalog> open(Counts& h,int bits) const;
    void save(const Catalog& c,const Counts& h) const;
};
bool eligible(const Block& block,const EnumCfg& cfg,int bits);
} }
