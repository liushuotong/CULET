// SPDX-License-Identifier: GPL-3.0-or-later
// Independent scalar checks of the actual production threshold circuits.
#include "culet/bitmap.h"
#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace culet::bitmap;

static void require(bool v) {
    if (!v) throw std::runtime_error("CULET bitmap differs from the literal predicate");
}
static void check_counts(std::mt19937& rng) {
    for (unsigned trial=0;trial<64;++trial) {
        std::array<Word,32> a{};
        std::array<Word,48> b{};
        Word e9=0,e11=0;
        for (unsigned i=0;i<64;++i) {
            const unsigned na=(i+trial)%33, nb=(i+trial)%49;
            const Word bit=Word(1)<<i;
            if (na>=9) e9|=bit;
            if (nb>=11) e11|=bit;
            uint32_t ma=0;
            uint64_t mb=0;
            for (unsigned j=0;j<na;++j) {
                const unsigned p=(j+trial)%32;
                a[p]|=bit;
                ma|=uint32_t(1)<<p;
            }
            for (unsigned j=0;j<nb;++j) {
                const unsigned p=(j+trial)%48;
                b[p]|=bit;
                mb|=Word(1)<<p;
            }
#ifdef CULET_BITMAP_X86
            if (bmi2()) {
                require(at_least32<9>(ma)==(na>=9));
                require(at_least64<11>(mb)==(nb>=11));
            }
#else
            (void)ma;(void)mb;
#endif
        }
        std::shuffle(a.begin(),a.end(),rng);
        std::shuffle(b.begin(),b.end(),rng);
        require(threshold<9>(a)==e9 && threshold<11>(b)==e11);
    }
}
static void check_remote(std::mt19937& rng) {
    for (unsigned trial=0;trial<512;++trial) {
        const unsigned n=1+trial%64;
        RemotePanel panel;
        Word ref=0;
        uint8_t q[32],t[32];
        for (unsigned j=0;j<32;++j) q[j]=rng()%20;
        if (trial%4==0) q[0]=30;
        for (unsigned i=0;i<n;++i) {
            unsigned same=0;
            bool run=true;
            for (unsigned j=0;j<32;++j) {
                const unsigned k=(j+trial)%32;
                const uint8_t mismatch=uint8_t((q[j]+1)%20);
                t[j]=k<i%33 ? q[j] : mismatch;
                // Block always gives query and target different sentinels.
                if ((i%7==1 && j==31) || q[j]>=20) t[j]=31;
                same+=q[j]==t[j];
                if (j<16 && q[j]!=t[j]) run=false;
            }
            if (!run && same>=9) ref|=Word(1)<<i;
            panel.add(i,t);
        }
        require(panel.select(q)==ref);
        unsigned positions[64];
        const unsigned found=unpack(ref,64,positions);
        unsigned seen=0;
        for (unsigned i=0;i<n;++i)
            if (ref&(Word(1)<<i)) { require(seen<found && positions[seen]==i+64); ++seen; }
        require(seen==found);
    }
}
int main() {
    std::mt19937 rng(310017);
    check_counts(rng);
    check_remote(rng);
    for (unsigned n=1;n<=64;++n) {
        NormalPanel panel;
        Word ref=0;
        char q[48],t[48];
        for (unsigned j=0;j<48;++j) q[j]=char((j+n)%32);
        for (unsigned i=0;i<n;++i) {
            unsigned same=0;
            for (unsigned j=0;j<48;++j) {
                t[j]=((j+n)%48<i%49)?q[j]:char((q[j]+1)%32);
                same+=q[j]==t[j];
            }
            if (same>=11) ref|=Word(1)<<i;
            panel.add(i,t);
        }
        require(panel.select(q)==ref);
    }
    std::cout<<"Thresholds 9,11; masks; tails 1..64; ordering passed. BMI2="<<bmi2()<<"\n";
}
