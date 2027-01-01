# Changes from DIAMOND 2.2.8

This inventory describes the release snapshot at [5d73d5f](https://github.com/liushuotong/CULET/tree/5d73d5f38135627b5d146e08ca69724dfe301cfd). The [architecture experiment record](ARCHITECTURE.md) describes subsequent local changes and links the separate file inventory.

CULET contributors modified the [upstream source](https://github.com/bbuchfink/diamond/tree/v2.2.8) on 2027-01-01 and 2027-01-02 (UTC+8). See [NOTICE.md](../NOTICE.md). The reference tarball was checked against all 600 files in the extracted original. The source archive digest is in [sources.json](../sources.json).

The upstream src directory contains 587 files. Of these, 534 are byte-identical and 53 changed. Another 20 were added and none removed, for 607 total. The changes under src contain 4,803 inserted and 349 removed lines by Git numstat. This includes tests and comments. The build file is listed separately. [Bilingual TSV](source-changes.tsv).

Standard mode keeps the DIAMOND command set. The extra remote flag changes candidate generation and band selection. The earlier compact search retained its algorithm under the shorter name. The seven-projection variant was removed. An independent DMND export correction is described in [the compatibility guide](CLI.md#known-differences).

In addition to the implementation files, CULET updates project metadata, citation guidance, CPU CI and container setup. The distribution includes license notices, public benchmark summaries, compatibility tables and small validation tools. The original DIAMOND README is preserved as UPSTREAM-DIAMOND.md. Upstream sponsor configuration and CI jobs specific to the original project are omitted.

## Alignment

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/align/align.cpp](../src/align/align.cpp) | modified | 13 | 5 | Group hits by query and preserve the original query offset across tiles. |
| [src/align/align.h](../src/align/align.h) | modified | 1 | 1 | Pass an optional first query ID to the alignment driver. |
| [src/align/culling.cpp](../src/align/culling.cpp) | modified | 18 | 6 | Use stable best-HSP selection and partial sorting when the result can be truncated. |
| [src/align/extend.cpp](../src/align/extend.cpp) | modified | 36 | 4 | Rank targets, expand packed anchors in selected chunks and reuse eligible first-pass remote traceback. |
| [src/align/gapped_score.cpp](../src/align/gapped_score.cpp) | modified | 15 | 12 | Choose remote band padding from the unaligned flanks, protect empty bounds and select the best HSP. |
| [src/align/load_hits.h](../src/align/load_hits.h) | modified | 14 | 6 | Group by subject coordinate, use the offset directory and defer fine ordering. |
| [src/align/ungapped.cpp](../src/align/ungapped.cpp) | modified | 6 | 2 | Skip repeated sorts on ordered anchors and diagonal segments. |
| [src/culet/order.h](../src/culet/order.h) | added | 88 | 0 | Select best HSPs, rank targets and group query records. |

## Build and packaging

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [CMakeLists.txt](../CMakeLists.txt) | modified | 46 | 24 | Build culet, optional CUDA, remote and bitmap tests, test dependencies and license installation. |
| [src/compile-osx.sh](../src/compile-osx.sh) | modified | 3 | 3 | Use the culet executable name for universal macOS builds. |

## CLI

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/basic/basic.cpp](../src/basic/basic.cpp) | modified | 1 | 1 | Change the program identifier to culet. |
| [src/basic/config.cpp](../src/basic/config.cpp) | modified | 21 | 4 | Register remote for blastp and blastx, validate conflicts and display fork attribution. |
| [src/basic/config.h](../src/basic/config.h) | modified | 2 | 1 | Store the remote selection flag. |
| [src/run/main.cpp](../src/run/main.cpp) | modified | 11 | 2 | Select the CPU or optional device engine, identify the fork and report bitmap counters. |
| [src/util/command_line_parser.cpp](../src/util/command_line_parser.cpp) | modified | 4 | 4 | Use the fork name in usage text and errors. |

## Chaining

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/edge_index.h](../src/culet/edge_index.h) | added | 84 | 0 | Store predecessor edges by index without moving unrelated nodes. |
| [src/legacy/chaining/aligner.h](../src/legacy/chaining/aligner.h) | modified | 0 | 1 | Move the window storage out of the aligner class. |
| [src/legacy/chaining/diag_graph.h](../src/legacy/chaining/diag_graph.h) | modified | 27 | 1 | Index predecessor edges with fallbacks for zero scores and tie handling. |
| [src/legacy/chaining/greedy_align.cpp](../src/legacy/chaining/greedy_align.cpp) | modified | 17 | 7 | Reuse map node allocation per thread. |

## Dynamic programming

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/xdrop.h](../src/culet/xdrop.h) | added | 117 | 0 | Evaluate eight ordered prefix positions and retain the X-drop stopping rule. |
| [src/dp/swipe/banded_matrix.h](../src/dp/swipe/banded_matrix.h) | modified | 122 | 13 | Use rolling score storage and optional recovery of traceback state. |
| [src/dp/swipe/banded_swipe.h](../src/dp/swipe/banded_swipe.h) | modified | 145 | 16 | Manage query-local workspaces, vector batches, overflow and traceback. |
| [src/dp/swipe/score16.h](../src/dp/swipe/score16.h) | added | 330 | 0 | Add 16-bit score kernels and overflow checks. |
| [src/dp/swipe/score8.h](../src/dp/swipe/score8.h) | added | 271 | 0 | Add 8-bit score kernels with saturation checks. |
| [src/dp/swipe/single_band.h](../src/dp/swipe/single_band.h) | added | 239 | 0 | Vectorize adjacent rows of a single surviving target. |
| [src/dp/swipe/swipe.h](../src/dp/swipe/swipe.h) | modified | 7 | 2 | Broadcast uniform composition biases when no channel masking is needed. |
| [src/dp/swipe/swipe_wrapper.cpp](../src/dp/swipe/swipe_wrapper.cpp) | modified | 42 | 8 | Check optional device dispatch and provide CPU fallback. |
| [src/dp/swipe/target_iterator.h](../src/dp/swipe/target_iterator.h) | modified | 21 | 9 | Read target letters directly during a live batch. |
| [src/dp/ungapped_align.cpp](../src/dp/ungapped_align.cpp) | modified | 4 | 0 | Dispatch eligible ungapped extensions to an ordered X-drop kernel. |
| [src/dp/ungapped_simd.cpp](../src/dp/ungapped_simd.cpp) | modified | 7 | 4 | Advance initialized pointers only while another block remains. |

## Experimental CUDA

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/banded.cu](../src/culet/banded.cu) | added | 328 | 0 | Implement the optional CUDA alignment kernel. Unvalidated. |
| [src/culet/device.h](../src/culet/device.h) | added | 33 | 0 | Declare host and device job interfaces. |
| [src/culet/device_dispatch.h](../src/culet/device_dispatch.h) | added | 201 | 0 | Check device eligibility, precision and fallback. |

## Input

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/data/block/block.cpp](../src/data/block/block.cpp) | modified | 7 | 11 | Synchronize accesses to packed sequence masking flags. |
| [src/data/sequence_file.cpp](../src/data/sequence_file.cpp) | modified | 5 | 1 | Exclude the DMND terminator when exporting FASTA with getseq. |
| [src/masking/tantan.cpp](../src/masking/tantan.cpp) | modified | 45 | 22 | Size masking workspaces for observed letters and sequence lengths. |

## Output

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/output/blast_tab_format.cpp](../src/output/blast_tab_format.cpp) | modified | 15 | 1 | Cache the standard twelve field callbacks and their original formatting. |
| [src/output/output_format.h](../src/output/output_format.h) | modified | 1 | 0 | Store the default output plan. |

## Remote search

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/remote.h](../src/culet/remote.h) | added | 541 | 0 | Search proteins or translated contexts with three four-position seeds, 32-letter windows and bounded X-drop. |
| [src/culet/seed_span.h](../src/culet/seed_span.h) | added | 166 | 0 | Provide optional anchor compression, deferred expansion and shared X-drop scans for blastp. |

## Scheduling

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/policy.h](../src/culet/policy.h) | added | 45 | 0 | Configure CPU, reference and optional device paths. |
| [src/run/config.h](../src/run/config.h) | modified | 4 | 1 | Store query and target position indexes and order pool lifetimes. |
| [src/run/double_indexed.cpp](../src/run/double_indexed.cpp) | modified | 54 | 10 | Connect remote search, ordered tiles and position indexes and handle null filters safely. |
| [src/search/hit_buffer.cpp](../src/search/hit_buffer.cpp) | modified | 67 | 42 | Handle writer failures and coalesce reads within the memory budget. |
| [src/search/hit_buffer.h](../src/search/hit_buffer.h) | modified | 11 | 3 | Locate query bins with binary search and load groups of bins. |
| [src/search/seed_array/seed_workers.h](../src/search/seed_array/seed_workers.h) | added | 128 | 0 | Reuse seed workers across enumeration and join tasks. |

## Seed search

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/culet/bitmap.h](../src/culet/bitmap.h) | added | 169 | 0 | Implement bit-sliced and sparse thresholds for nine and eleven matches. |
| [src/culet/positions.h](../src/culet/positions.h) | added | 56 | 0 | Map global offsets to sequence IDs using a page directory. |
| [src/data/seed_set.cpp](../src/data/seed_set.cpp) | modified | 20 | 8 | Reuse query seed filters only when the input stream and capacity match. |
| [src/search/hamming/hit_field.h](../src/search/hamming/hit_field.h) | modified | 26 | 13 | Expose 64-bit hit rows and allocate only the words needed. |
| [src/search/hamming/kernel.h](../src/search/hamming/kernel.h) | modified | 26 | 4 | Filter singleton pairs directly and route dense groups to the tiled filter. |
| [src/search/hamming/stage1_2.cpp](../src/search/hamming/stage1_2.cpp) | modified | 3 | 1 | Flush per-thread bitmap statistics after a join. |
| [src/search/hamming/tile_filter.h](../src/search/hamming/tile_filter.h) | added | 246 | 0 | Screen 48-letter fingerprint tiles and support bitmap threshold dispatch. |
| [src/search/left_most.h](../src/search/left_most.h) | modified | 5 | 7 | Inspect matching witness bits during leftmost-seed filtering. |
| [src/search/search.h](../src/search/search.h) | modified | 11 | 3 | Share search context and guard the ordinary blastp fingerprint path. |
| [src/search/seed_array/enum_seeds.h](../src/search/seed_array/enum_seeds.h) | modified | 34 | 12 | Replay the eligible seed positions for a matching enumeration. |
| [src/search/seed_array/seed_array_impl.h](../src/search/seed_array/seed_array_impl.h) | modified | 33 | 6 | Reuse partition buffers, seed workers and routing data. |
| [src/search/seed_array/seed_histogram.cpp](../src/search/seed_array/seed_histogram.cpp) | modified | 97 | 1 | Record bounded seed routes during histogram construction. |
| [src/search/seed_array/seed_histogram.h](../src/search/seed_array/seed_histogram.h) | modified | 8 | 0 | Match reusable routes to their owning histogram. |
| [src/search/seed_array/seed_routes.h](../src/search/seed_array/seed_routes.h) | added | 81 | 0 | Store valid seed positions by shape and index chunk. |
| [src/search/seed_complexity.cpp](../src/search/seed_complexity.cpp) | modified | 97 | 11 | Use combinatorial bounds to reject some low-complexity words. |
| [src/search/setup.cpp](../src/search/setup.cpp) | modified | 4 | 2 | Select remote query bins and the fast banded extension policy. |
| [src/search/stage0.cpp](../src/search/stage0.cpp) | modified | 128 | 38 | Reuse join scratch space and coordinate seed workers. |
| [src/search/stage2.h](../src/search/stage2.h) | modified | 110 | 11 | Look up coordinates and deduplicate or compact eligible windows. |
| [src/search/window_cache.h](../src/search/window_cache.h) | added | 115 | 0 | Cache position and mask witnesses for compacted windows. |

## Tests

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/test/bitmap_threshold.cpp](../src/test/bitmap_threshold.cpp) | added | 102 | 0 | Check bitmaps, masks and tails against scalar predicates. |
| [src/test/remote.cmake](../src/test/remote.cmake) | added | 38 | 0 | Test both join directions, thread counts, option combinations and rejection of retired flags. |
| [src/test/test.cmake](../src/test/test.cmake) | modified | 1 | 1 | Invoke culet in output comparisons. |
| [src/test/test.ps1](../src/test/test.ps1) | modified | 1 | 1 | Use a relative executable path in the inherited Windows helper. |
| [src/test/test_exit_code.cmake](../src/test/test_exit_code.cmake) | modified | 1 | 1 | Invoke culet in exit-code tests. |

## Utilities

| File | Change | + | − | Purpose |
|---|---|---:|---:|---|
| [src/util/algo/hash_join.h](../src/util/algo/hash_join.h) | modified | 4 | 4 | Write packed counts through the alignment-safe setter. |
| [src/util/algo/pattern_matcher.h](../src/util/algo/pattern_matcher.h) | modified | 53 | 11 | Specialize matching by actual shape masks and handle empty pattern lists. |
| [src/util/data_structures/double_array.h](../src/util/data_structures/double_array.h) | modified | 12 | 5 | Access unaligned group headers through byte copies. |
| [src/util/text_buffer.h](../src/util/text_buffer.h) | modified | 5 | 6 | Keep native field encoding without unaligned stores. |
