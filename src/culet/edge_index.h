// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"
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

// A node's link_idx is one plus a live slot, zero for an empty list.
// Before promotion this is its newest edge. After promotion the map is the
// sole source of predecessors. Slot numbers never decide score ties.
template<class Edge> class EdgeIndex {
    using Arena = std::vector<Edge>;
    using Frontier = std::map<int, int>;  // position -> best edge ID so far
    struct Link { int prev, degree; };
    std::vector<Link> links_;
    std::unordered_map<unsigned, Frontier> large_;
    static constexpr int promote = 32;

    int free_ = -1;
    bool compact_ = false;

    // Discarded payloads never escape through best(). All backtrace links
    // are node indices. Reuse both the payload and its link, even across
    // nodes, without retaining an auxiliary record per obsolete edge.
    void retire(int id) noexcept {
        if (!compact_)
            return;
        links_[id] = {free_, 0};
        free_ = id;
    }

    int store(Arena& es, const Edge& edge, Link link) {
        if (free_ >= 0) {
            architecture::add(architecture::recycled);
            const int id = free_;
            free_ = links_[id].prev;
            es[id] = edge;
            links_[id] = link;
            return id;
        }
        const int id = static_cast<int>(es.size());
        es.push_back(edge);
        links_.push_back(link);
        return id;
    }

    // Called in insertion order, including at promotion. For any strict
    // upper bound on j, the newest equal-score edge wins if eligible.
    // A smaller-j predecessor beats the new edge only on a STRICTLY higher
    // score. The new edge beats every equal or weaker successor.
    bool extend(Frontier& f, const Arena& es, int id) {
        const auto& e = es[id];
        auto after = f.upper_bound(e.j);
        if (after != f.begin()) {
            const auto prev = std::prev(after);
            if (es[prev->second].prefix_score > e.prefix_score) {
                retire(id);
                return false;
            }
            if (prev->first == e.j)
                retire(prev->second);
        }
        auto at = f.insert_or_assign(after, e.j, id);
        auto it = std::next(at);
        while (it != f.end() && es[it->second].prefix_score <= e.prefix_score) {
            retire(it->second);
            it = f.erase(it);
        }
        return true;
    }
public:
    void clear(bool compact = false) {
        links_.clear();
        large_.clear();
        free_ = -1;
        compact_ = compact;
    }

    // The graph updates its separate first-wins node score before calling
    // append. An immediately dominated edge in compact mode returns end().
    // No returned iterator can be retained across another insertion.
    typename Arena::iterator append(Arena& es, int& head, const Edge& edge) {
        // Guard before incrementing degree in the uncompressed path.
        if (free_ < 0 && es.size() >= size_t(std::numeric_limits<int>::max()))
            throw std::runtime_error("Too many chaining edges");
        const unsigned node = edge.node_in;
        const int prev = head - 1;
        const int degree = prev < 0 ? 1 : links_[prev].degree + 1;
        const int id = store(es, edge, {prev, degree});
        if (degree < promote) {
            head = id + 1;
            return es.begin() + id;
        }
        auto& f = degree == promote ? large_[node] : large_.at(node);
        bool kept = true;
        if (degree == promote) {
            // Capture the chain before any retire() repurposes a link.
            std::array<int,promote> ids;
            int x = id;
            for (int i = promote; i; x = links_[x].prev)
                ids[--i] = x;
            for (int k : ids)
                kept = extend(f, es, k);
        } else {
            kept = extend(f, es, id);
        }
        if (compact_) {
            // Even the edge that triggered promotion may have been retired.
            // Point at a guaranteed live slot; the linked chain is now dead.
            const int live = kept ? id : f.begin()->second;
            links_[live] = {-1, promote};
            head = live + 1;
            return kept ? es.begin() + id : es.end();
        }
        head = id + 1;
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
