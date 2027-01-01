# Optional CPU experiments

CULET keeps the original search settings when `CULET_ARCH` is unset. Both experiments are opt-in. They explore the cost of organizing candidate hits before alignment. The code and measurements below use protein queries.

| Revision | How it handles hits |
|---|---|
| [Before the experiments](https://github.com/liushuotong/CULET/tree/5d73d5f38135627b5d146e08ca69724dfe301cfd) | Writes the usual hit buffers and groups the candidates when reading each query. |
| [Experiment 1](https://github.com/liushuotong/CULET/tree/d1e9d5a91e02f429ab5602fc105abb5bca298e45) | Groups hits before writing, then stores compressed coordinates and a directory for later access. Also explores seed reuse, window filtering, chaining and bounds on alignment scores. |
| [Experiment 2](https://github.com/liushuotong/CULET/tree/069aef3e206ef8817cc28f393864c39a03d1956c) | Retains the original temporary file layout. For eligible searches, groups positions in memory and expands the coordinates for each batch as it is requested. In remote mode, two compatible seed projections can share a score while preserving both hits. |

See the [file inventory](../benchmarks/public/architecture/files.tsv), [hit directory](../src/culet/hit_directory.cpp), [in-memory groups](../src/culet/linked_hits.h) and [remote search](../src/culet/remote.h). The experiment switches select several changes together. The timings do not isolate the effect of each change.

## Standard search

The same [36-species protein collection](../benchmarks/public/plant36/inputs.tsv) served as both query and database, with 1,458,593 sequences and 558,830,445 residues. Each experiment wrote 32,396,835 lines. The unsorted TSV files matched the archived DIAMOND 2.2.8 build 188 output byte for byte.

| CPU build | Search phase (s) | Alignment phase (s) | Elapsed (s) | Peak RSS (GiB) |
|---|---:|---:|---:|---:|
| DIAMOND 2.2.8 | 131.04 | 424.44 | 569.12 | 16.00 |
| Earlier CULET CPU400, run 1 | 51.98 | 322.85 | 387.07 | 16.14 |
| Earlier CULET CPU400, run 2 | 52.74 | 323.17 | 388.76 | 16.17 |
| Experiment 1 | 192.81 | 312.66 | 518.91 | 36.33 |
| Experiment 2 | 54.44 | 329.29 | 396.63 | 16.24 |

The first experiment saved about 10 seconds in alignment relative to CPU400 run 1, but the search phase took about 141 additional seconds. The second experiment recovered much of that time. Both earlier CPU400 runs still finished sooner. Search and alignment times come from the corresponding log entries. Elapsed time also includes masking, loading and other work.

## Remote search

We searched the same database with 11,381 queries. The two experiments each matched the 257,948 lines in the earlier compact remote output byte for byte. This comparison checks reproducibility within the remote algorithm. See the [separate SCOPe evaluation](../benchmarks/README.md#remote-homolog-retrieval) for retrieval quality.

| CPU build | Elapsed (s) | Peak RSS (GiB) |
|---|---:|---:|
| Earlier compact remote search | 65.46 | 16.01 |
| Experiment 1 | 77.99 | 15.57 |
| Experiment 2 | 61.72 | 16.19 |

## Conditions and limitations

These are single runs per experimental configuration on one Ubuntu 24.04 machine with an Intel Core i9-14900K, GCC 13.3, 32 logical CPUs, prebuilt databases and CUDA disabled. The [standard controls](../benchmarks/public/cpu400/results.tsv) and [remote control](../benchmarks/public/fast/results.json) are historical observations from January 1, 2027. The experiments ran on January 2 (UTC+8). The archived timings used different revisions and were collected separately. Repeated, interleaved measurements would be needed to estimate variability.

The commands below assume a local database and matching query files. The plant FASTA files are not distributed here. The [run summary](../benchmarks/public/architecture/runs.json) records the flags and output checks. The exact modes tested here do not cover every input, scoring option or hardware configuration. GPU validation of the second experiment was stopped before completion.

```sh
CULET_ENGINE=cpu CULET_ARCH=2 ./build/culet blastp -d plants.dmnd -q targets.faa -p 32 -o standard.tsv
CULET_ENGINE=cpu CULET_ARCH=2 ./build/culet blastp -d plants.dmnd -q pilot1.faa -p 32 -k 25 -e 0.001 --max-hsps 1 --remote -v -o remote.tsv
```

For the first experiment, use [revision d1e9d5a](https://github.com/liushuotong/CULET/tree/d1e9d5a91e02f429ab5602fc105abb5bca298e45) with `CULET_ARCH=1` and set `CULET_LAZY_MIB=2048` for the full standard search only.
