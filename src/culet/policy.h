// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace culet {
// Selected once at process startup, before the search creates its workers.
// Dispatch objects and the main executable share the same inline variable.
enum class Engine { reference, cpu, automatic, cuda };
inline Engine engine = Engine::reference;
inline std::atomic<uint64_t> gpu_score_jobs{0}, gpu_trace_jobs{0}, gpu_overflows{0};
inline std::atomic<uint64_t> gpu_attempts_on_cpu{0};
inline bool enabled() noexcept { return engine != Engine::reference; }
inline bool device_requested() noexcept {
    return engine == Engine::cuda || engine == Engine::automatic;
}
inline bool checkpoint_requested() noexcept {
    static const bool on = [] {
        const char* value = std::getenv("CULET_CHECKPOINT");
        return value && std::strcmp(value, "1") == 0;
    }();
    return enabled() && on;
}
inline void select_engine() {
    const char* mode = std::getenv("CULET_ENGINE");
    if (!mode || !*mode || std::strcmp(mode, "cpu") == 0)
        engine = Engine::cpu;
    else if (std::strcmp(mode, "reference") == 0)
        engine = Engine::reference;
    else if (std::strcmp(mode, "auto") == 0)
        engine = Engine::automatic;
    else if (std::strcmp(mode, "cuda") == 0) {
#ifdef CULET_WITH_CUDA
        engine = Engine::cuda;
#else
        throw std::runtime_error("CULET_ENGINE=cuda requires a CULET_WITH_CUDA build");
#endif
    }
    else
        throw std::runtime_error("Expected CULET_ENGINE=cpu, auto, cuda or reference");
}
} // namespace culet
