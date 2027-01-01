// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cstdint>
#include <vector>

namespace culet::gpu {

// Plain fixed-width metadata. The CUDA translation unit is intentionally
// independent of the CPU ISA dispatch macros and application types.
struct Band {
    int subject, n;
    int diagonal, width, skip;  // effective low diagonal, original SIMD width, masked rows
    int begin, end;            // true target columns, half-open
    int trace, path;           // byte offsets, both -1 for score-only
    uint32_t cuts[8];          // column segments at which the vertical mask is applied
};
struct Result {
    int score, i, j, operations;
};
struct Batch {
    int length, ceiling;
    const int8_t* substitution;
    std::vector<int8_t> letters;  // query, query corrections, concatenated targets
    std::vector<Band> bands;
    std::vector<Result> results;
    std::vector<uint8_t> paths;
    int trace_bytes = 0;
};

// Synchronous ownership at this boundary. Calls from independent queries
// are combined on a single device worker, never across ranking decisions.
bool execute(Batch& batch) noexcept;
} // namespace culet::gpu
