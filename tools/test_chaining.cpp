// SPDX-License-Identifier: GPL-3.0-or-later
// Standalone logic check. Build with clang++ -std=c++17 -Isrc -Isrc/lib
// and run with CULET_CHAIN_INDEX=1. No database or aligner build needed.
#include <algorithm>
#include <array>
#include <climits>
#include <iostream>
#include <list>
#include <random>
#include <stdexcept>
#include <tuple>
#include <vector>
#include "legacy/chaining/diag_graph.h"

namespace {
using Edge = DiagGraph::Edge;
using Nodes = std::vector<DiagonalNode>;

void require(bool condition, const char* error) {
    if (!condition) throw std::runtime_error(error);
}

// Independent sliding list, including expiration during a rejected input.
Nodes scan(const Nodes& nodes, size_t cover) {
    std::list<DiagonalNode> active;
    Nodes out;
    for (const auto& d : nodes) {
        size_t count = 0;
        for (auto i = active.begin(); i != active.end();) {
            if (i->subject_end() <= d.j) {
                out.push_back(*i);
                i = active.erase(i);
            } else {
                count += i->j <= d.j && i->subject_end() >= d.subject_end() && i->score >= d.score;
                ++i;
            }
        }
        if (count <= cover) active.push_back(d);
    }
    out.insert(out.end(), active.begin(), active.end());
    return out;
}

void check_coverage(Nodes input, size_t cover) {
    std::sort(input.begin(), input.end(), DiagonalSegment::cmp_subject);
    const Nodes expected = scan(input, cover);
    require(culet::chaining::prune_covered(input, cover), "unexpected fallback");
    require(input.size() == expected.size(), "different retention count");
    for (size_t i = 0; i < input.size(); ++i) {
        const auto& a = input[i];
        const auto& b = expected[i];
        require(std::tie(a.i,a.j,a.len,a.score,a.ident) == std::tie(b.i,b.j,b.len,b.score,b.ident),
                "different retention or release order");
    }
}

void coverage(std::mt19937& gen) {
    // Equal scores, equal endpoints, a rejected item expiring two records
    // in insertion order, and a final undrained batch.
    Nodes tied;
    tied.emplace_back(0, 0, 5, INT_MAX);
    tied.emplace_back(1, 0, 3, INT_MIN);
    for (int i = 2; i < 12; ++i) tied.emplace_back(i, 0, 20, 12);
    tied.emplace_back(12, 5, 1, 12);
    for (int i = 13; i < 90; ++i) tied.emplace_back(i, 21, 4, 15);
    check_coverage(tied, 8);
    for (int trial = 0; trial < 180; ++trial) {
        Nodes input;
        const int n = 64 + gen() % 100;
        for (int i = 0; i < n; ++i) {
            input.emplace_back(gen() % 9, gen() % 31, 1 + gen() % 45, int(gen() % 7) - 2);
            input.back().ident = i;
        }
        check_coverage(input, trial % 9);
    }
    require(!culet::chaining::prune_covered(tied, 9), "large custom limit must fall back");
    tied[0].len = 0;
    require(!culet::chaining::prune_covered(tied, 8), "empty span must fall back");
    tied[0].len = 1;
    tied[0].j = INT_MAX;
    require(!culet::chaining::prune_covered(tied, 8), "unsafe endpoint must fall back");
}

bool same(const Edge& x, const Edge& y) {
    return std::tie(x.prefix_score,x.path_max,x.j,x.path_min,x.prefix_score_begin,x.node_in,x.node_out)
        == std::tie(y.prefix_score,y.path_max,y.j,y.path_min,y.prefix_score_begin,y.node_in,y.node_out);
}

void edges(std::mt19937& gen) {
    DiagGraph graph;
    constexpr unsigned n = 6;
    for (int round = 0; round < 3; ++round) {
        graph.init();
        std::array<std::vector<Edge>, n> oracle;
        for (unsigned i = 0; i < n; ++i)
            graph.nodes.emplace_back(i, i, 1, 3);
        graph.prepare_index();
        for (unsigned i = 0; i < n; ++i) graph.init(i);
        for (int step = 0; step < 1000; ++step) {
            // Force the 32nd edge to be dominated. Interleave nodes after
            // promotion so a just-retired slot may be reused on another list.
            const unsigned node = step < 32 ? 0u : gen() % n;
            int j = int(gen() % 25) - 12;
            int score = int(gen() % 8) + 3;
            if (step < 32) {
                j = step == 31 ? 12 : -12;
                score = step == 31 ? 4 : 9;
            } else if (round == 1) {
                j = step % 200 - 100;
                score = j + 105;
            }
            const Edge e(score, step + 11, j, node, gen() % n, -step, 17 - step);
            oracle[node].push_back(e);
            graph.add_edge(e);
            if (culet::chaining::enabled() && round != 1)
                require(graph.edges.size() <= 31 * n + 1, "dead edge slots not reused");
            for (unsigned k = 0; k < n; ++k) {
                const Edge* first = nullptr;
                for (const auto& candidate : oracle[k])
                    if (candidate.prefix_score > (first ? first->prefix_score : graph[k].score))
                        first = &candidate;
                if (first)
                    require(graph[k].prefix_score == first->prefix_score &&
                            graph[k].path_max == first->path_max && graph[k].path_min == first->path_min,
                            "node state must prefer earliest best edge");
                for (int limit : {INT_MIN, j, j + 1, int(gen() % 27) - 13, INT_MAX}) {
                    const Edge* winner = nullptr;
                    for (const auto& candidate : oracle[k])
                        if (candidate.j < limit && candidate.prefix_score > graph[k].score &&
                            (!winner || candidate.prefix_score >= winner->prefix_score))
                            winner = &candidate;
                    const auto got = graph.get_edge(k, limit);
                    require(winner ? got != graph.edges.end() && same(*got, *winner) : got == graph.edges.end(),
                            "different prefix winner or traceback payload");
                }
            }
        }
    }
}
} // namespace

int main() {
    culet::select_engine();
    std::mt19937 gen(0x7a19u);
    coverage(gen);
    edges(gen);
    std::cout << "chaining checks passed (compact=" << culet::chaining::enabled() << ")\n";
}
