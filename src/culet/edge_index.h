// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace culet {

// Payloads remain in the graph's arena. No pointer or iterator survives
// growth. A node's link_idx is now one plus its last edge ID, zero if empty.
// Reverse links can append to an earlier node without shifting other nodes.
template<class Edge> class EdgeIndex {
    using Arena = std::vector<Edge>;
    using Frontier = std::map<int, int>;  // position -> best edge ID so far
    struct Link { int prev, degree; };
    std::vector<Link> links_;
    std::unordered_map<unsigned, Frontier> large_;
    static constexpr int promote = 32;

    // Called in insertion order. For j < limit maximize (prefix_score,id).
    // An older equal-score edge is kept only if the new edge is farther
    // right, where it cannot answer some of the old edge's queries.
    static void extend(Frontier& f, const Arena& es, int id) {
        const auto& e = es[id];
        auto after = f.upper_bound(e.j);
        if (after != f.begin() && es[std::prev(after)->second].prefix_score > e.prefix_score)
            return;
        auto at = f.insert_or_assign(after, e.j, id);
        auto it = std::next(at);
        while (it != f.end() && es[it->second].prefix_score <= e.prefix_score)
            it = f.erase(it);
    }
public:
    void clear() {
        links_.clear();
        large_.clear();
    }
    typename Arena::iterator append(Arena& es, int& head, const Edge& edge) {
        if (es.size() >= size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("Too many chaining edges");
        const int id = static_cast<int>(es.size());
        const int prev = head - 1;
        const int degree = prev < 0 ? 1 : links_[prev].degree + 1;
        es.push_back(edge);
        links_.push_back({prev, degree});
        head = id + 1;
        if (degree == promote) {
            std::array<int,promote> ids;
            int x = id;
            for (int i = promote; i; x = links_[x].prev)
                ids[--i] = x;
            auto& f = large_[edge.node_in];
            for (int k : ids) extend(f, es, k);
        } else if (degree > promote) {
            extend(large_.at(edge.node_in), es, id);
        }
        return es.begin() + id;
    }
    typename Arena::const_iterator best(const Arena& es, int head, int j, int floor) const {
        if (head <= 0) return es.end();
        const int last = head - 1;
        if (links_[last].degree >= promote) {
            const auto& f = large_.at(es[last].node_in);
            auto i = f.lower_bound(j);
            if (i == f.begin()) return es.end();
            const int id = std::prev(i)->second;
            return es[id].prefix_score > floor ? es.begin() + id : es.end();
        }
        int best = -1;
        for (int i = last; i >= 0; i = links_[i].prev)
            if (es[i].j < j && es[i].prefix_score > floor) {
                best = i;
                floor = es[i].prefix_score;
            }
        return best < 0 ? es.end() : es.begin() + best;
    }
};
} // namespace culet
