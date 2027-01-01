// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "architecture.h"
#include "positions.h"
#include "search/hit.h"
#include "align/target.h"
#include <algorithm>
#include <cstdint>
#include <vector>

namespace culet { namespace anchors {

// One query, one pass over its original hit buffer. Nothing is written to
// the shared Hit array: adjacent workers may inspect query IDs at boundaries.
class Linked {
    static constexpr uint32_t none=UINT32_MAX;
    struct Group {
        uint32_t target, head;
        uint16_t score;
    };
    const Search::Hit* source_=nullptr;
    const SequenceSet* refs_=nullptr;
    std::vector<uint32_t> next_;
    std::vector<Group> groups_;
    std::vector<Extension::TargetScore> heap_;
    size_t ready_=0;

    // A physical target ID and its ordinal in ascending physical target
    // order have the same ordering. The old last tie breaker is retained.
    bool lower(const Extension::TargetScore& a,const Extension::TargetScore& b) const {
        return a.score!=b.score ? a.score<b.score : groups_[a.target].target>groups_[b.target].target;
    }
public:
    size_t hits() const { return next_.size(); }
    bool prepare(const Search::Config& cfg,const Search::Hit* begin,const Search::Hit* end,
                 int64_t batch,Extension::SeedHitList& l) {
#ifdef EVAL_TARGET
        return false;
#else
        static const bool selected=architecture::linked();
        if (!selected || !culet::enabled() || config.command!=Config::blastp ||
            config.mode_remote || config.sensitivity!=Sensitivity::DEFAULT ||
            config.self || config.global_ranking_targets || config.no_ranking ||
            config.frame_shift || config.swipe_all || cfg.lin_stage1_target || cfg.lin_index ||
            config.lin_stage1_query || config.new_extension_pipeline || cfg.iterated() ||
            align_mode.query_contexts!=1 || !config.extension_mode.empty() ||
            !begin || end<=begin || end-begin<batch || uint64_t(end-begin)>=UINT32_MAX ||
            !cfg.target_positions.active() || batch<=0 ||
            (batch<cfg.max_target_seqs && config.toppercent.blank() && config.min_bit_score==0.0 &&
             config.ext_chunk_size==0)) return false;

        const auto& seqs=cfg.target->seqs();
        // At most 256 MiB total for dense directories over the worker team.
        // A stale slot is valid only if the current group names its target.
        const auto threads=std::max<int64_t>(1,std::max<int64_t>(config.threads_,config.threads_align));
        if (uint64_t(seqs.size())*uint64_t(threads)*sizeof(uint32_t)>(256ull<<20)) return false;
        static thread_local std::vector<uint32_t> slots;
        try {
            if (slots.size()<seqs.size()) slots.resize(seqs.size(),none);
            source_=begin;
            refs_=&seqs;
            next_.resize(end-begin);
            groups_.reserve(std::min<size_t>(next_.size(),2048));
            for (uint32_t i=0;i<next_.size();++i) {
                const auto t=cfg.target_positions.locate(seqs,uint64_t(begin[i].subject_)).first;
                auto& k=slots[t];
                const uint16_t score=begin[i].score_;
                if (k>=groups_.size() || groups_[k].target!=t) {
                    k=uint32_t(groups_.size());
                    groups_.push_back({uint32_t(t),none,score});
                }
                auto& g=groups_[k];
                next_[i]=g.head;
                g.head=i;
                g.score=std::max(g.score,score);
            }
            const auto n=groups_.size();
            if (n<=size_t(batch))
                std::sort(groups_.begin(),groups_.end(),[](const Group& a,const Group& b){return a.target<b.target;});
            l.target_scores.resize(n);
            l.target_block_ids.resize(n);
            for (uint32_t i=0;i<n;++i) {
                l.target_scores[i]={i,groups_[i].score};
                l.target_block_ids[i]=groups_[i].target;
            }
            if (n>size_t(batch)) {
                heap_=l.target_scores;
                std::make_heap(heap_.begin(),heap_.end(),[this](const auto& a,const auto& b){return lower(a,b);});
            } else ready_=n;
        } catch (const std::bad_alloc&) {
            l=Extension::SeedHitList();
            *this=Linked();
            return false;
        }
        architecture::add(architecture::total_points,hits());
        architecture::add(architecture::targets,groups_.size());
        return true;
#endif
    }

    // Grow the sorted prefix in place. Include the next batch's tail because
    // ranking_terminate reads it before deciding whether to extend that batch.
    void ensure(std::vector<Extension::TargetScore>& scores,size_t limit) {
        if (limit>scores.size()) throw std::logic_error("Invalid CULET target lookahead");
        const size_t old=ready_;
        while (ready_<limit) {
            std::pop_heap(heap_.begin(),heap_.end(),[this](const auto& a,const auto& b){return lower(a,b);});
            scores[ready_++]=heap_.back();
            heap_.pop_back();
        }
        architecture::add(architecture::ranked,ready_-old);
    }
    void append(uint32_t idx,FlatArray<Extension::SeedHit>& dst) const {
        const auto& group=groups_[idx];
        const auto base=refs_->position(group.target,0);
        const auto slot=dst.size();
        dst.next();
        for (uint32_t i=group.head;i!=none;i=next_[i]) {
            const auto& h=source_[i];
            dst.push_back({int(h.seed_offset_),int(uint64_t(h.subject_)-base),h.score_,0});
        }
        const auto less=[](const Extension::SeedHit& a,const Extension::SeedHit& b) {
            return a.j<b.j || (a.j==b.j && a.i<b.i);
        };
        if (!std::is_sorted(dst.begin(slot),dst.end(slot),less))
            std::sort(dst.begin(slot),dst.end(slot),less);
        architecture::add(architecture::expanded);
        architecture::add(architecture::chosen_points,dst.count(slot));
    }
};
} }
