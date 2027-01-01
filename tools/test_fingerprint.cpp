// SPDX-License-Identifier: GPL-3.0-or-later
// Standalone integer checks. No sequence database or DIAMOND binary needed.
#include "culet/fingerprint_pairs.h"
#include "culet/fingerprint_reuse.h"
#include <array>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace culet::fingerprint;

void check(bool ok) {
    if (!ok) throw std::runtime_error("fingerprint differential mismatch");
}

bool match(const Bytes& a, const Bytes& b) {
    unsigned same=0;
    for (unsigned i=0; i<48; ++i) same += a[i]==b[i];
    return same>=11;
}

void classes() {
    std::array<Bytes, 4> patterns{};
    patterns[1][47] = 31; // embedded zeros cannot terminate a key
    patterns[2].fill(31);
    patterns[3].fill(23);
    std::vector<Bytes> q(47), t(203);
    for (size_t i=0; i<q.size(); ++i) q[i]=patterns[i%4];
    for (size_t i=0; i<t.size(); ++i) t[i]=patterns[i%3];
    ClassBitmap grouped;
    unsigned comparisons=0;
    check(grouped.build(q.data(),q.size(),t.data(),t.size(),[&](auto& a, auto& b) {
        ++comparisons;
        return match(a,b);
    }));
    check(comparisons==12);
    for (size_t width:{1u,31u,64u,65u,107u,203u}) {
        for (size_t i=0; i<q.size(); ++i) {
            for (size_t j=0; j<t.size(); j+=width) {
                const size_t n=std::min(width,t.size()-j);
                uint64_t bits[4]{};
                grouped.copy_row(i,j,n,bits);
                for (size_t b=0; b<64*((n+63)/64); ++b)
                    check(bool((bits[b/64]>>(b%64))&1u)==(b<n && match(q[i],t[j+b])));
            }
        }
    }
}

using Letter = signed char;
int score(const Letter* a, const Letter* b, int n, bool scalar) {
    int state=0,best=0;
    for (int i=0;i<n;++i) {
        state=std::max(0,state+(((a[i]&31)==(b[i]&31))?5:-8));
        if (!scalar) state=std::min(state,255);
        best=std::max(best,state);
    }
    return best;
}
void windows() {
    Scores memo;
    Letter q[96]{}, a[96]{}, b[96]{}, c[96]{};
    b[95]=1; // outside the 48-letter fingerprint
    c[13]=-128; // masked seed flag, identical effective scoring byte
    const Letter* subjects[]{a,b,c,a,b,c,a};
    unsigned calls=0;
    auto batch=[&](unsigned n, unsigned length, unsigned left, uint64_t mask) {
        const bool scalar=n<4;
        int out[7]={-1,-1,-1,-1,-1,-1,-1};
        check(memo.apply(q,subjects,n,length,left,scalar,mask,31,out,
            [&](const Letter** p,unsigned k,int* results) {
                ++calls;
                check((k<4)==scalar);
                for (unsigned i=0;i<k;++i) results[i]=score(q,p[i],int(length),scalar);
            }));
        for (unsigned i=0;i<n;++i)
            check(out[i]==((mask>>i&1u) ? score(q,subjects[i],int(length),scalar) : -1));
    };
    batch(7,96,48,0x7f); batch(4,96,48,0x0d);
    check(calls==1);
    batch(3,96,48,7); batch(1,96,48,1);
    check(calls==2);
    batch(3,96,47,7); batch(3,95,47,7);
    q[0]=2;
    batch(3,95,47,7);
    check(calls==5);
}

struct alignas(32) Window { uint8_t residues[32]; };
unsigned compare(const uint8_t* x,const Window* w,unsigned n,unsigned* out) {
    unsigned count=0;
    for (unsigned i=0;i<n;++i) {
        unsigned same=0,front=0;
        for (unsigned k=0;k<32;++k) {
            const bool equal=x[k]==w[i].residues[k];
            same+=equal;
            if (k<16) front+=equal;
        }
        if (same>=9 && front!=16) out[count++]=i;
    }
    return count;
}

void remote() {
    PairPanel panel;
    std::mt19937 gen(401);
    Window w[128];
    uint8_t x[32];
    for (auto shape: {std::array<unsigned,4>{13,14,15,16}, {13,14,16,17}, {13,15,18,19}}) {
        std::vector<unsigned> rest;
        for (unsigned j=0;j<32;++j)
            if (std::find(shape.begin(),shape.end(),j)==shape.end()) rest.push_back(j);
        for (unsigned n:{1u,63u,64u,65u,127u,128u}) {
            for (unsigned rep=0;rep<12;++rep) {
                const bool reverse=rep%2;
                for (auto& r:x) r=uint8_t(gen()%20);
                for (auto p:shape) x[p]=1;
                x[rest[0]]=reverse ? 31 : 30;
                for (unsigned i=0;i<n;++i) {
                    auto* row=w[i].residues;
                    std::fill_n(row,32,reverse ? 30 : 31);
                    const unsigned h=i%5;
                    for (unsigned k=0;k<4;++k) row[shape[k]]=k<h ? 1 : 11;
                    std::shuffle(rest.begin(),rest.end(),gen);
                    const unsigned m=i%13<2 ? 9-h : (rep%3 ? 1 : 13);
                    for (unsigned k=0;k<m;++k) row[rest[k]]=x[rest[k]];
                    if (i==1) std::copy_n(x,16,row);
                    if (i==n-1 && n>1) w[i]=w[0];
                }
                check(panel.build(w,n,shape));
                unsigned oracle[128],actual[128],possible[128],count=0,superset=0;
                const unsigned expected=compare(x,w,n,oracle);
                check(panel.candidates(x,possible,superset));
                check(std::includes(possible,possible+superset,oracle,oracle+expected));
                if (!panel.select(x,w,n,actual,count,compare))
                    count=compare(x,w,n,actual);
                check(count==expected && std::equal(oracle,oracle+expected,actual));
            }
        }
    }
}
}

int main() {
    classes();
    windows();
    remote();
    std::cout<<"fingerprint classes, clipped windows and remote covers: OK\n";
}
