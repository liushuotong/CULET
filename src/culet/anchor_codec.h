// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace culet { namespace anchors {
using Bytes = std::vector<uint8_t>;
using U32 = uint32_t;
struct Point {
    U32 query, target, i, j;
    uint16_t score;
    int64_t diag() const { return int64_t(i)-j; }
};

// Stable 32-bit LSD passes. Skipping a constant digit preserves the order.
template<class T, class Key>
inline void radix(std::vector<T>& v, std::vector<T>& tmp, Key key) {
    if (v.size()<2) return;
    std::array<std::array<size_t,256>,4> histogram{};
    for (const auto& x:v) {
        const U32 word=key(x);
        for (unsigned s=0;s<4;++s) ++histogram[s][(word>>(s*8))&255u];
    }
    for (unsigned s=0;s<4;++s) {
        auto& cursor=histogram[s];
        if (std::find(cursor.begin(),cursor.end(),v.size())!=cursor.end()) continue;
        size_t sum=0;
        for (auto& h:cursor) { const auto n=h; h=sum; sum+=n; }
        tmp.resize(v.size());
        for (const auto& x:v) tmp[cursor[(key(x)>>(s*8))&255u]++]=x;
        v.swap(tmp);
    }
}
inline void order(std::vector<Point>& v, std::vector<Point>& tmp) {
    radix(v,tmp,[](const Point& a){return a.j;});
    radix(v,tmp,[](const Point& a){return U32(a.diag())^0x80000000u;});
    radix(v,tmp,[](const Point& a){return a.target;});
    radix(v,tmp,[](const Point& a){return a.query;});
}

inline void put(Bytes& out,uint64_t x) {
    while (x>=128) { out.push_back(uint8_t((x&127)|128)); x>>=7; }
    out.push_back(uint8_t(x));
}
inline unsigned width(uint64_t x) {
    unsigned n=1;
    while (x>=128) { ++n; x>>=7; }
    return n;
}
inline void check(bool ok) {
    if (!ok) throw std::runtime_error("CULET invalid deferred anchor stream");
}
struct Reader {
    const uint8_t *p,*end;
    uint64_t get() {
        uint64_t v=0;
        for (unsigned shift=0;shift<64;shift+=7) {
            check(p!=end);
            const uint8_t c=*p++;
            check(shift<63 || c<=1);
            v|=uint64_t(c&127)<<shift;
            if (!(c&128)) return v;
        }
        throw std::runtime_error("CULET anchor integer overflow");
    }
    U32 get32() { const uint64_t x=get(); check(x<=UINT32_MAX); return U32(x); }
};

// Within a (query,target), points are sorted by signed diagonal then j.
// Encode each diagonal as a start, a run, a bitmap, or deltas. Repeated
// offsets always use explicit zero deltas. No multiplicity can be lost.
enum Encoding : unsigned { Delta=0, Run=1, Mask=2 };
inline void encode(const Point* begin,const Point* end,Bytes& out) {
    check(begin!=end);
    if (end-begin==1) { put(out,begin->i); put(out,begin->j); return; }
    for (auto p=begin;p!=end;) {
        const auto d=p->diag();
        auto e=p+1;
        unsigned cost=0;
        bool distinct=true;
        while (e!=end && e->diag()==d) {
            check(e->j>=(e-1)->j);
            const U32 advance=e->j-(e-1)->j;
            distinct &= advance>0;
            cost+=width(advance);
            ++e;
        }
        const uint64_t n=uint64_t(e-p);
        const U32 span=(e-1)->j-p->j;
        const Encoding mode=distinct && n==uint64_t(span)+1 ? Run :
            distinct && span<64 && (span+7)/8<cost ? Mask : Delta;
        put(out,(n<<2)|mode);
        put(out,d<0 ? uint64_t(-d)*2-1 : uint64_t(d)*2);
        put(out,p->j);
        if (mode==Delta) {
            for (auto t=p+1;t!=e;++t) put(out,t->j-(t-1)->j);
        } else if (mode==Mask) {
            uint64_t mask=0;
            for (auto t=p+1;t!=e;++t) mask|=uint64_t(1)<<(t->j-p->j-1);
            while (mask) { out.push_back(uint8_t(mask)); mask>>=8; }
        }
        p=e;
    }
}

template<class Emit>
inline void decode(Reader cur,U32 count,U32 qlen,U32 tlen,Emit emit) {
    check(count!=0);
    auto send=[&](int64_t i,uint64_t j) {
        check(i>=0 && uint64_t(i)<qlen && j<tlen);
        emit(int(i),int(j));
    };
    if (count==1) {
        const U32 i=cur.get32(), j=cur.get32();
        send(i,j);
    } else while (count) {
        const auto tag=cur.get(), n=tag>>2;
        const unsigned mode=unsigned(tag&3u);
        check(n && n<=count && mode<=Mask);
        const uint64_t z=cur.get();
        check(z<=2ull*INT32_MAX);
        const int64_t d=(z&1u)?-int64_t(z>>1)-1:int64_t(z>>1);
        const U32 base=cur.get32();
        uint64_t j=base;
        send(d+int64_t(j),j);
        if (mode==Mask) {
            check(n>=2 && n<=64);
            uint64_t left=n-1;
            for (unsigned k=0;left;++k) {
                check(k<8 && cur.p!=cur.end);
                const unsigned byte=*cur.p++;
                for (unsigned bit=0;bit<8;++bit) if (byte&(1u<<bit)) {
                    check(left && k*8+bit<63);
                    j=uint64_t(base)+k*8+bit+1;
                    send(d+int64_t(j),j);
                    --left;
                }
            }
        } else {
            for (uint64_t k=1;k<n;++k) {
                j+=mode==Run ? 1 : cur.get32();
                send(d+int64_t(j),j);
            }
        }
        count-=U32(n);
    }
    check(cur.p==cur.end);
}
} }
