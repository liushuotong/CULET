// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <condition_variable>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>
#include "basic/config.h"
#include "culet/policy.h"

namespace culet {

inline bool use_seed_workers() noexcept {
    return enabled() && config.command == ::Config::blastp && config.threads_ > 0 &&
           !config.self && !config.iterate.present() && !config.multiprocessing &&
           !config.global_ranking_targets && config.lin_index_file.empty() &&
           !config.lin_stage1_query && !config.lin_stage1_target;
}

// The existing SimpleThreadPool owns the asynchronous file writers and starts
// a new thread on each spawn. Keep those blocking consumers separate. This
// synchronous team runs one job per lane, with lane 0 on the submitting thread.
// Its flat phases are separated by a barrier before masks or buffers change.
class SeedWorkers {
    using Job = void (*)(const void*, size_t);
    std::vector<std::thread> workers_;
    std::mutex lock_;
    std::condition_variable ready_, done_;
    size_t epoch_ = 0, remaining_ = 0;
    bool quit_ = false;
    Job job_ = nullptr;
    const void* data_ = nullptr;
    std::exception_ptr failure_;

    void execute(size_t lane) noexcept {
        try {
            job_(data_, lane);
        } catch (...) {
            std::lock_guard<std::mutex> guard(lock_);
            if (!failure_)
                failure_ = std::current_exception();
        }
    }

    void worker(size_t lane) {
        size_t seen = 0;
        std::unique_lock<std::mutex> guard(lock_);
        for (;;) {
            ready_.wait(guard, [&] { return quit_ || seen != epoch_; });
            if (quit_)
                return;
            seen = epoch_;
            guard.unlock();
            execute(lane);
            guard.lock();
            if (--remaining_ == 0)
                done_.notify_one();
        }
    }

    bool prepare(size_t background) {
        if (background == workers_.size())
            return true;
        release();
        try {
            workers_.reserve(background);
            for (size_t i = 1; i <= background; ++i)
                workers_.emplace_back(&SeedWorkers::worker, this, i);
            return true;
        } catch (...) {
            // No phase has been published yet, so serial replay is safe.
            release();
            return false;
        }
    }

public:
    ~SeedWorkers() { release(); }

    void release() {
        if (workers_.empty())
            return;
        {
            std::lock_guard<std::mutex> guard(lock_);
            quit_ = true;
        }
        ready_.notify_all();
        for (auto& thread : workers_)
            thread.join();
        workers_.clear();
        epoch_ = 0;
        quit_ = false;
    }

    template<typename F>
    void run(size_t count, const F& task) {
        if (count <= 1 || job_ || !prepare(count - 1)) {
            for (size_t i = 0; i < count; ++i)
                task(i);
            return;
        }
        {
            std::lock_guard<std::mutex> guard(lock_);
            failure_ = nullptr;
            data_ = &task;
            job_ = [](const void* data, size_t i) { (*static_cast<const F*>(data))(i); };
            remaining_ = count - 1;
            ++epoch_;
        }
        ready_.notify_all();
        execute(0);
        std::unique_lock<std::mutex> guard(lock_);
        done_.wait(guard, [&] { return remaining_ == 0; });
        job_ = nullptr;
        data_ = nullptr;
        if (failure_)
            std::rethrow_exception(failure_);
    }
};

inline SeedWorkers& seed_workers() {
    static thread_local SeedWorkers team;
    return team;
}

} // namespace culet
