// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <atomic>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <ostream>

namespace culet { namespace architecture {
inline bool second() noexcept {
    static const bool v=[] { const char* s=std::getenv("CULET_ARCH"); return s && !std::strcmp(s,"2"); }();
    return v;
}
inline bool linked() noexcept {
    const char* s=std::getenv("CULET_LINKED_HITS");
    return s ? !std::strcmp(s,"1") : second();
}
// An explicit per-feature value takes priority over the umbrella setting.
inline bool on(const char* name) noexcept {
    const char* v=std::getenv(name);
    if (!v && second()) return !std::strcmp(name,"CULET_CHAIN_INDEX") ||
        !std::strcmp(name,"CULET_DP_BOUNDS");
    if (!v) v=std::getenv("CULET_ARCH");
    return v && !std::strcmp(v,"1");
}
inline bool inspect() noexcept {
    static const bool value=[] {
        const char* v=std::getenv("CULET_ARCH_STATS");
        return v && !std::strcmp(v,"1");
    }();
    return value;
}
using Counter=std::atomic<uint64_t>;
inline Counter fragments{},decoded{}, targets{},expanded{}, total_points{}, chosen_points{},
    layouts{},restored{}, reuse_groups{}, reuse_windows{}, remote_panels{}, remote_pruned{},
    chains{}, recycled{}, checks{}, stops{}, goals{}, trace_stops{}, skipped{}, ranked{}, shared_scores{};
inline void add(Counter& counter,uint64_t n=1) noexcept {
    if (inspect() && n) counter.fetch_add(n,std::memory_order_relaxed);
}
inline void report(std::ostream& o) {
    if (!inspect()) return;
    o<<"CULET_ARCH_STATS"
     <<" fragments="<<fragments.load()<<" decoded_fragments="<<decoded.load()
     <<" targets="<<targets.load()<<" expanded_targets="<<expanded.load()
     <<" ranked_prefix="<<ranked.load()<<" shared_scores="<<shared_scores.load()
     <<" anchors="<<total_points.load()<<" decoded_anchors="<<chosen_points.load()
     <<" csr_builds="<<layouts.load()<<" csr_reloads="<<restored.load()
     <<" fp_buckets="<<reuse_groups.load()<<" score_reuses="<<reuse_windows.load()
     <<" pair_panels="<<remote_panels.load()<<" pruned_windows="<<remote_pruned.load()
     <<" chain_queries="<<chains.load()<<" recycled_edges="<<recycled.load()
     <<" dp_checks="<<checks.load()<<" dp_stops="<<stops.load()
     <<" trace_goals="<<goals.load()<<" trace_stops="<<trace_stops.load()
     <<" zero_columns="<<skipped.load()<<'\n';
}
} }
