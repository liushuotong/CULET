// SPDX-License-Identifier: GPL-3.0-or-later
#include "culet/anchor_codec.h"
#include <cstdio>
#include <map>
#include <random>
#include <tuple>
using namespace culet::anchors;
using XY=std::pair<int,int>;
using Key=std::pair<U32,U32>;
struct Group {
    std::vector<XY> positions;
    uint16_t score=0;
};
int main() {
    std::mt19937 gen(13373);
    std::map<Key,Group> original,restored;
    std::vector<Point> raw,scratch;
    for (int n=0;n<420;++n) {
        const U32 a=gen()%16,b=gen()%32;
        U32 x=gen()%200000,y=gen()%200000;
        for (int i=0;i<1+n%101;++i) {
            const unsigned step=n%4==0?1:n%4==1?0:n%4==2?2:gen()%5000;
            x+=step; y+=step;
            raw.push_back({a,b,x,y,uint16_t(1+gen()%65535)});
        }
    }
    raw.push_back({0,0,0,INT32_MAX-1,111});
    raw.push_back({0,0,INT32_MAX-1,0,127});
    raw.push_back({0,0,INT32_MAX-1,0,65535});
    for (const auto& h:raw) {
        auto& g=original[{h.query,h.target}];
        g.score=std::max(g.score,h.score);
        g.positions.emplace_back(h.i,h.j);
    }
    std::shuffle(raw.begin(),raw.end(),gen);
    // Multiple spills, including split targets and interleaved duplicate coordinates.
    for (size_t cursor=0;cursor<raw.size();) {
        const size_t end=std::min(cursor+1+gen()%4096,raw.size());
        std::vector<Point> v(raw.begin()+cursor,raw.begin()+end);
        order(v,scratch);
        for (size_t i=0;i<v.size();) {
            Key k{v[i].query,v[i].target};
            auto& g=restored[k];
            size_t j=i;
            uint16_t peak=0;
            while (j<v.size() && v[j].query==k.first && v[j].target==k.second) {
                peak=std::max(peak,v[j++].score);
            }
            Bytes bytes;
            encode(v.data()+i,v.data()+j,bytes);
            decode({bytes.data(),bytes.data()+bytes.size()},U32(j-i),INT32_MAX,INT32_MAX,
                   [&](int x,int y){g.positions.emplace_back(x,y);});
            g.score=std::max(g.score,peak);
            bool refused=false;
            try {
                decode({bytes.data(),bytes.data()+bytes.size()-1},U32(j-i),INT32_MAX,INT32_MAX,[](int,int){});
            } catch(const std::runtime_error&) { refused=true; }
            check(refused);
            i=j;
        }
        cursor=end;
    }
    check(restored.size()==original.size());
    for (auto& item:original) {
        Group& g=restored.at(item.first);
        auto& src=item.second.positions;
        std::sort(src.begin(),src.end());
        std::sort(g.positions.begin(),g.positions.end());
        check(src==g.positions && item.second.score==g.score);
    }
    std::printf("Exact anchor multiset, per-target maximum and truncation checks: %zu positions, %zu pairs\n",
                raw.size(),original.size());
}
