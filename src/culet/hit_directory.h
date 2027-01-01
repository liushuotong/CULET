// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "anchor_codec.h"
#include <memory>

namespace Search { struct Config; struct Hit; }
namespace culet { namespace anchors {
struct Record { uint64_t offset; U32 target, bytes, count; uint16_t score; };

// One row per active query. The extent list indexes the encoded data, which
// stays on the temporary file until the ranking loop requests that target.
struct Row {
    std::vector<Record> records;
    std::vector<size_t> first;
    std::vector<std::pair<int,int>> points;
    Bytes scratch;
    U32 bin=0;
    uint64_t hits=0;
    size_t size() const { return first.empty()?0:first.size()-1; }
    U32 target(size_t k) const { return records[first[k]].target; }
    uint16_t maximum(size_t k) const {
        uint16_t s=0;
        for (size_t i=first[k];i<first[k+1];++i) s=std::max(s,records[i].score);
        return s;
    }
};

class Store {
    struct Bin;
    std::vector<std::unique_ptr<Bin>> bins_;
    std::vector<U32> limits_;
    const Search::Config& cfg_;
    U32 bin(U32 qid) const;
public:
    static bool eligible(const Search::Config& cfg);
    Store(const Search::Config& cfg,const std::vector<U32>& limits);
    ~Store();
    void append(size_t b,const std::vector<Search::Hit>& hits);
    void seal(size_t b);
    uint64_t count(size_t b) const;
    uint64_t disk_size() const;
    bool has(U32 qid) const;
    void lookup(U32 qid,Row& row) const;
    void materialize(Row& row,size_t target,U32 query_length) const;
};
} }
