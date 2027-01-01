// SPDX-License-Identifier: GPL-3.0-or-later
// Pure integer recurrence differential. No database, input files or CPU dispatch.
#include "culet/dp_envelope.h"
#include <cstdlib>
#include <iostream>
#include <random>

using culet::dp_bounds::Envelope;
using culet::dp_bounds::Frontier;
using Text = std::vector<int8_t>;
using Table = std::array<int8_t,1024>;
static int checks, stops, traces, saturated, skipped;
struct Peak {
    int score = 0, i = -1, j = -1;
    bool operator==(const Peak& b) const {
        return score == b.score && i == b.i && j == b.j;
    }
};

// Independent column DP indexed by query coordinates, not SWIPE band
// slots. Check every remaining column after a proposed stop, ties included.
static Peak sweep(const Text& q, const Text& t, const Text& bias, const Table& table,
                  int cap, int origin, int pos, int width, int skip, int step, int known = -1) {
    const int m = int(q.size()), n = int(t.size()), half = cap / 2 + 1;
    const int cols = std::min(m - origin, n - pos);
    auto sat = [&](int x) { return std::clamp(x,-half,half-1); };
    auto cut = [](int x) { return std::max(0,x); };
    Envelope env;
    if (!env.build(q,m,bias.data(),table.data())) std::abort();
    Frontier bounds;
    bounds.reset(env,origin,width,1,cols,step);
    if (!bounds.lane(0,t.data(),pos,cols)) std::abort();
    std::vector<int> prev(m), incoming(m), h(m), outgoing(m);
    Peak best;
    int stopped_at = -1, previous = 0, skip_until = 0;
    for (int j=0; j<cols; ++j) {
        if (j >= skip_until) skip_until = bounds.skip_zero(j, previous);
        const int base=origin+j, tj=pos+j;
        const int a=tj<0 ? Envelope::padding : t[tj];
        std::fill(h.begin(),h.end(),0);
        std::fill(outgoing.begin(),outgoing.end(),0);
        int v=0, peak=0, row=-1;
        for (int i=std::max(base,0); i<std::min(base+width,m); ++i) {
            const int k=i-base;
            int x=table[a*32+q[i]], e=incoming[i];
            if (k<skip) {
                if (k==0 || k==skip/2) v=cut(v-half);
                x=sat(x-half);
                e=cut(e-half);
            }
            const int diag=std::clamp((i ? prev[i-1] : 0) + sat(x+bias[i]),0,cap);
            h[i]=std::max({diag,e,v});
            outgoing[i]=cut(std::max(e-1,h[i]-12));
            v=cut(std::max(v-1,h[i]-12));
            if (peak<=h[i]) { peak=h[i]; row=i; }
        }
        if (stopped_at>=0 && peak>=stopped_at) std::abort();
        if (j < skip_until) {
            if (peak) std::abort();
            ++skipped;
        }
        previous = peak;
        if (peak>best.score) best=Peak{peak,row,tj};
        if (known>0 && known==best.score) { ++traces; return best; }
        if (j+1<cols && bounds.due(j+1)) {
            ++checks;
            if (stopped_at<0 && bounds.stop(0,j+1,best.score,peak,[&](int k){return h[base+k];})) {
                ++stops;
                stopped_at=best.score;
            }
        }
        prev.swap(h);
        incoming.swap(outgoing);
    }
    if (best.score==cap) ++saturated;
    return best;
}

static void mixed_end_masks() {
    Table table{};
    table[0]=5;
    Text q(80), t(80), bias(80);
    Envelope e;
    if (!e.build(q,80,bias.data(),table.data())) std::abort();
    Frontier group;
    group.reset(e,0,8,32,80,8);
    int16_t low[16], high[16];
    int8_t winners[32], peak[32];
    std::fill_n(low,16,80);
    std::fill_n(high,16,80);
    for (int i=0; i<32; ++i) {
        if (!group.lane(i,t.data(),0,80)) std::abort();
        winners[i]=(i&1) ? -108 : 20;
        peak[i]=-128;
    }
    winners[31]=127;
    // Completed column pair one past the check boundary.
    auto read=[](int,int) {return -128;};
    if (!group.due(73) || group.freeze(73,winners,peak,read,low,high)) std::abort();
    for (int i=0; i<32; ++i) {
        const int end=i<16 ? low[i] : high[i-16];
        if (end!=(((i&1) && i!=31) ? 80 : 73)) std::abort();
    }
}

int main() {
    std::mt19937 gen(316531);
    auto uniform=[&](int n){return int(gen()%unsigned(n));};
    for (int rep=0; rep<3000; ++rep) {
        const int m=14+uniform(70), n=22+uniform(75);
        const int width=1+uniform(37), left=uniform(m), start=uniform(left+1);
        const int base=start+1-width, pos=start-left;
        const int cap=rep%3==0 ? 255 : (rep%3==1 ? 65535 : INT32_MAX), step=2+uniform(12);
        Text q(m), t(n), bias(m);
        Table table{};
        for (auto& x:table) x=int8_t(uniform(25)-14);
        for (int a=0; a<Envelope::alphabet; ++a) table[Envelope::padding*32+a]=-12;
        for (auto& a:t) a=int8_t(uniform(26));
        for (auto& a:q) a=int8_t(uniform(26));
        for (auto& a:bias) a=int8_t(uniform(11)-6);
        if (rep%11==0) std::fill_n(t.begin(), 20, int8_t(Envelope::padding));
        if (rep%7==0) {
            for (auto& a:bias) a=int8_t(uniform(256)-128);
            sweep(q,t,bias,table,cap,base,pos,width,cap==INT32_MAX ? 0 : uniform(width),step);
            continue;
        }
        sweep(q,t,bias,table,cap,base,pos,width,cap==INT32_MAX ? 0 : uniform(width),step);
        // Same unpadded band on both passes but different counts of
        // zero-scoring virtual columns. Verify both endpoint tie choices.
        const Peak p=sweep(q,t,bias,table,cap,base,pos,width,0,step);
        if (p.score && p.score<cap) {
            const int start2=uniform(left+1);
            const Peak other=sweep(q,t,bias,table,cap,start2+1-width,start2-left,width,0,step,p.score);
            if (!(p==other)) std::abort();
        }
    }
    mixed_end_masks();
    if (!checks || !stops || !saturated || !traces || !skipped) std::abort();
    std::cout<<"checks="<<checks<<" certified="<<stops<<" saturated="<<saturated
             <<" trace stops="<<traces<<" zero columns="<<skipped<<'\n';
}
