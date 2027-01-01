# Protein search benchmarks

[Remote homolog retrieval](#remote-homolog-retrieval) · [All-against-all](#whole-library-protein-search) · [Plant batches](#plant-query-batches) · [Five CPU datasets](#five-datasets-at-two-thread-counts) · [CUDA trials](#cuda-trials) · [Reproduction](#reproducing-the-comparisons)

These records cover three questions. SCOPe provides labels for remote homology. The plant searches measure elapsed time, memory and agreement with DIAMOND. Repeated CPU runs show how results vary with the workload and thread count.

## Reading the measurements

- **Hardware.** Ubuntu 24.04, Intel Core i9-14900K, GCC 13.3. Eight threads used one logical CPU on each performance core. The 32-thread runs used all logical CPUs. CUDA was disabled outside the [GPU trials](#cuda-trials).
- **Timing.** Wall time covers one process from launch to exit, including database access, search and writing the output. Database construction and subsequent file comparisons are separate. RSS is the process peak resident memory, including resident mapped pages. Repeated timings and RSS are medians. Single runs have no estimate of run-to-run variation.
- **Software.** DIAMOND 2.2.8 build 188, CULET 0.1-dev, PARALLAX 1.5.1 CPU `--fast` and [diamond-fast](https://github.com/jsaldk/fastbio) 0.3.0 CPU. Each tool used its own database format where required. The programs use different candidate filters, scoring and reporting rules. In diamond-fast 0.3.0 the parser accepts the value of `--max-hsps` without applying it. Pair comparisons check for duplicate IDs separately.
- **Versions.** Measurements span January 1–2, 2027 (UTC+8). Initial CULET, DP16 and CPU400 are successive development builds. CPU400 predates the remote search. Experiments 1 and 2 are [optional revisions](../docs/ARCHITECTURE.md). Neither is enabled by default. The full search has no new timing for the current default checkout.
- **Mode names.** In the [remote records](public/remote), F (`--remote-fast`) is the three-projection algorithm now named `--remote`. R was the retired seven-projection variant. The separate `CULET_COMPACT_SEEDS=1` option packs seed records. It is disabled by default. Labels such as B, C and F are local to each dataset.

[Measurements and output checks](public/comparison.json) · [Original CPU runs](public/cpu/runs.tsv) · [All aggregate files](public)

## Remote homolog retrieval

![Eight CPU search settings on SCOPe showing the trade-off between elapsed time and remote AUC1.](figures/scope.png)

The horizontal axis is logarithmic. Points toward the upper left correspond to shorter searches and higher remote AUC1. Circles show median times and diamonds show individual observations. [Vector PDF](figures/scope.pdf) · [Plotting code](plot_scope.py)

[SCOPe 2.08 ASTRAL40](https://scop.berkeley.edu/downloads/scopeseq-2.08/astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa) supplied 15,177 real domain queries. The database contained those domains and one reversed decoy per domain, for 30,354 targets. Searches used eight CPU threads, an E-value limit of 0.001, up to 25 targets and one HSP per pair. Self hits consumed reporting slots. Scoring removed self hits and duplicate targets after search.

| Method | Family AUC1 | Remote AUC1 | Remote top 1 | Remote positives | Other fold / decoy |
|---|---:|---:|---:|---:|---:|
| DIAMOND default | 0.09224 | 0.03866 | 25.99% | 6,719 | 12 / 2 |
| CULET standard | 0.09224 | 0.03866 | 25.99% | 6,719 | 12 / 2 |
| CULET `--remote` | 0.29940 | 0.13616 | 57.66% | 26,481 | 60 / 14 |
| diamond-fast default | 0.16796 | 0.07617 | 41.27% | 14,164 | 35 / 1 |
| diamond-fast sensitive | 0.20704 | 0.09186 | 46.40% | 17,365 | 38 / 1 |
| DIAMOND sensitive | 0.25623 | 0.11639 | 53.27% | 22,120 | 50 / 10 |
| DIAMOND ultra-sensitive | 0.32521 | 0.14832 | 59.75% | 29,302 | 64 / 23 |
| PARALLAX CPU fast | 0.34828 | 0.16271 | 61.73% | 32,898 | 49 / 0 |
| CULET retired variant | 0.31649 | 0.14476 | 59.28% | 28,417 | 64 / 20 |

The [scorer](../tools/score_scope.py) ranks hits by increasing E-value, then decreasing bit score. A remote positive belongs to the same superfamily but a different family. A different fold or a reversed target ends the AUC1 count. Other superfamilies in the same fold remain unclassified. Each eligible query contributes its fraction of possible positives retrieved before that cutoff, including zero if it has no hits. The remote mean covers 13,275 queries. Family AUC1 uses same-family positives and 12,723 eligible queries. Top 1 counts eligible queries whose first non-self, non-family hit is a remote positive. Pair counts include matches after the cutoff.

### Search time and host memory

| Method | Runs | Seconds | Peak RSS (MiB) | Output rows |
|---|---:|---:|---:|---:|
| DIAMOND default | 6 | 0.510 | 58.1 | 32,419 |
| CULET standard | 5 | 0.329 | 72.1 | 32,419 |
| CULET `--remote` | 5 | 0.635 | 121.3 | 80,578 |
| diamond-fast default | 1 | 2.174 | 378.3 | 50,609 |
| diamond-fast sensitive | 1 | 5.665 | 671.0 | 58,777 |
| DIAMOND sensitive | 1 | 2.314 | 61.7 | 70,063 |
| DIAMOND ultra-sensitive | 3 | 7.370 | 332.4 | 87,071 |
| PARALLAX CPU fast | 3 | 6.570 | 676.6 | 94,896 |
| CULET retired variant | 5 | 1.721 | 222.1 | 85,134 |

CULET standard matched the DIAMOND default TSV byte for byte. In separate single runs, experiment 2 took 0.362 s and 54.4 MiB in standard mode and 0.685 s and 121.2 MiB in remote mode. Both matched their respective archived outputs. Earlier CULET builds also supported DIAMOND's sensitivity options. CULET sensitive took 2.394 s and 56.1 MiB in a single check. CULET ultra-sensitive took 7.311 s and 206.8 MiB across three runs. Both matched the corresponding DIAMOND outputs.

### Uncertainty and sequence overlap

The estimated remote AUC1 difference for the three-projection CULET search was +0.09750 against standard search (95% interval +0.08548 to +0.11158), −0.01216 against DIAMOND ultra-sensitive (−0.01453 to −0.01010) and −0.02655 against PARALLAX (−0.03202 to −0.02211). These paired intervals use 2,000 bootstrap draws grouped by superfamily. They measure variation within this library.

A second evaluation sampled 3,035 queries and removed exact copies of those sequences and their reversals from the database. It left 24,284 targets and 2,625 queries with remote positives. Both evaluations use a library seen during development.

| Method | Remote AUC1 after removal | Remote top 1 |
|---|---:|---:|
| CULET standard | 0.03598 | 23.43% |
| CULET `--remote` | 0.13060 | 54.13% |
| DIAMOND ultra-sensitive | 0.14239 | 56.99% |
| CULET retired variant | 0.13873 | 56.08% |

[SCOPe scores and bootstrap intervals](public/remote/scope.json) · [Sequence-disjoint subset](public/remote/split.json) · [Scoring cross-check](public/remote/crosscheck.json) · [Sensitivity controls](public/cpu/accuracy_8t.json) · [Repeated times](public/remote/times.tsv) · [Additional runs](public/comparison.json)

## Whole-library protein search

The [36-species panel](public/plant36/inputs.tsv) contains 1,458,593 records and 558,830,445 amino acids. The same ordered FASTA served as both query and target in default `blastp` with 32 threads. The standard output contained **32,396,835 rows and 3,236,056,242 bytes**. Each CULET run below matched its DIAMOND reference byte for byte without sorting.

| Build | Search (s) | Alignment (s) | Elapsed (s) | Peak RSS (GiB) |
|---|---:|---:|---:|---:|
| DIAMOND, earlier run | 133.529 | 427.589 | 574.74 | 15.99 |
| Initial CULET, earlier run | 97.444 | 436.005 | 545.94 | 16.10 |
| Initial CULET, tmpfs | 95.923 | 422.632 | 530.61 | 16.11 |
| DIAMOND, later control | 131.038 | 424.444 | 569.12 | 16.00 |
| Initial CULET, later run | 95.495 | 427.859 | 535.49 | 16.15 |
| CULET DP16 | 97.883 | 344.167 | 454.88 | 16.13 |
| CULET DP16, tmpfs | 97.056 | 341.627 | 451.49 | 16.17 |
| CULET CPU400, run 1 | 51.975 | 322.848 | 387.07 | 16.14 |
| CULET CPU400, run 2 | 52.736 | 323.170 | 388.76 | 16.17 |
| CULET experiment 1 | 192.808 | 312.659 | 518.91 | 36.33 |
| CULET experiment 2 | 54.437 | 329.292 | 396.63 | 16.24 |

Each row is one invocation. The CPU400 runs took 68.0% and 68.3% of the later DIAMOND control time. Both finished sooner than either experimental revision. The phase columns exclude some work such as loading, masking and preparing seeds. In a separate [instrumented CPU400 run](public/cpu400/profile_workers.tsv), first-pass 16-bit DP accounted for 53.6% of extension worker time. That percentage uses accumulated worker time, not elapsed process time.

The PARALLAX all-against-all run was stopped after 757.08 s with partial output. Its completion time is unknown. There are no full all-against-all measurements for diamond-fast or CULET remote. The smaller batches below do not provide a full-library runtime.

[Earlier measurements](public/plant36/release.tsv) · [Later controls](public/cpu400/results.tsv) · [Stage changes](public/cpu400/changes.tsv) · [DP16 controls](public/dp16/controls.tsv) · [Architecture records](public/architecture/runs.json)

## Plant query batches

All batches searched the same 1,458,593-target database with 32 threads. We used 25 targets, one HSP per pair and an E-value limit of 0.001. The plant data have no independent homology labels here. We report agreement with a specified reference separately from SCOPe retrieval quality.

### 1,152 queries

Each species contributed 32 sequences sampled without replacement, totaling 455,244 residues. The random seed was 20270101 plus the one-based species index.

| Method | Runs | Seconds | Peak RSS (MiB) | Output rows |
|---|---:|---:|---:|---:|
| DIAMOND default | 3 | 2.209 | 1,880.4 | 25,796 |
| CULET standard | 3 | 2.036 | 1,851.4 | 25,796 |
| CULET remote | 3 | 11.120 | 2,625.8 | 26,447 |
| diamond-fast default | 1 | 2.704 | 1,447.2 | 26,087 |
| PARALLAX CPU fast | 3 | 21.753 | 835.4 | 26,567 |
| CULET retired variant | 3 | 24.430 | 4,906.1 | 26,461 |

In a separate [paired bitmap trial](public/bitmap/times.tsv), standard search took 2.030 s with the option off and 1.830 s with it on. Remote took 11.017 and 9.820 s. The retired method took 23.681 and 22.641 s. Peak RSS with the option on was 1,851.3, 2,585.3 and 4,909.5 MiB, respectively. All three TSVs matched their own controls. The 64-lane path covered 16.6% of 33.30 billion remote window pairs. A separate uncompressed run took 9.620 s, so a repeatable bitmap advantage remains an open question.

[Plant timings](public/cpu400/parallax_times.tsv) · [Remote timings](public/remote/times.tsv) · [PARALLAX overlap](public/cpu400/parallax.json) · [Remote overlap](public/remote/pair_overlap.tsv)

### 11,381 queries

This sample contained 4,384,595 residues. Every row is a single measurement. “Remote reference” denotes the earlier three-projection method with unpacked seeds.

| Method | Seconds | Peak RSS (GiB) | Rows | Byte comparison |
|---|---:|---:|---:|---|
| DIAMOND default | 5.902 | 2.06 | 252,755 | Standard reference |
| Earlier CULET standard | 4.881 | 1.47 | 252,755 | Matches DIAMOND |
| CULET standard, experiment 2 | 5.590 | 1.61 | 252,755 | Matches DIAMOND |
| diamond-fast default | 34.101 | 2.84 | 255,843 | Differs from DIAMOND |
| Earlier CULET remote | 65.458 | 16.01 | 257,948 | Remote reference |
| CULET remote, packed seeds | 81.358 | 2.63 | 257,948 | Matches remote reference |
| CULET remote, experiment 1 | 77.993 | 15.57 | 257,948 | Matches remote reference |
| CULET remote, experiment 2 | 61.716 | 16.19 | 257,948 | Matches remote reference |

Packing reduced 1,329,079,406 anchors to 493,133,697 stored records. Peak RSS fell by 83.55% and elapsed time rose by 24.3% compared with the remote reference. Experiment 2 saved 3.74 seconds in this one comparison. The storage and architecture experiments were separate runs.

### 90,858 queries

The earlier uncompressed remote method searched 34,981,512 query residues in **963.54 s**, reached **31.91 GiB** peak RSS and wrote **2,063,184 rows**. There was one run and no matching packed or experiment 2 timing. The log recorded 10,811,754,208 seed records and a peak temporary footprint of 113.87 GiB. Search took 578.51 s and loading hits took 243.26 s. These stages accounted for 85.3% of elapsed time. This workload spent more time handling candidates than extending alignments.

[All three batch sizes](public/fast/results.json) · [Experiment 1 and 2 results](public/architecture/runs.json) · [Measured comparison data](public/comparison.json)

### Agreement with DIAMOND default

Pairs are unique query and target IDs after removing self hits. Coverage is the number of shared pairs divided by the number reported by DIAMOND. Top 1 counts matching best targets among queries with non-self results in both outputs, ranked by E-value and then bit score. The reference contained 24,645 non-self pairs at 1,152 queries and 241,396 at 11,381 queries.

| Queries | Method | Non-self pairs | Shared pairs | Coverage | Same top 1 / shared queries |
|---:|---|---:|---:|---:|---:|
| 1,152 | CULET standard | 24,645 | 24,645 | 100% | 1,099 / 1,099 |
| 1,152 | CULET remote | 25,336 | 23,930 | 97.10% | 1,083 / 1,099 |
| 1,152 | diamond-fast default | 24,936 | 22,398 | 90.88% | 993 / 1,099 |
| 11,381 | CULET standard | 241,396 | 241,396 | 100% | 10,789 / 10,789 |
| 11,381 | CULET remote | 246,972 | 234,252 | 97.04% | 10,658 / 10,789 |
| 11,381 | diamond-fast default | 244,485 | 219,671 | 91.00% | 9,684 / 10,765 |

The [pair comparisons](public/comparison.json) used CULET experiment 1 for 1,152 queries and experiment 2 for 11,381. The short outputs matched their archived standard and remote references. A [separate comparison](public/cpu400/parallax.json) against a DIAMOND-matching DP16 output found 21,499 shared pairs out of 25,417 non-self PARALLAX pairs on the 1,152-query batch. We report the shared ID count from that analysis separately.

An [exploratory filter](public/fast/exploratory.json) took 3.51 s on the short plant batch but lost 1,140 pairs and added 998 relative to the earlier remote output. It was excluded from the released search.

## Five datasets at two thread counts

This earlier series compared the initial CULET standard build with DIAMOND default and PARALLAX CPU fast. Each cell reports **median seconds / median peak RSS in MiB**. After one warm-up, DIAMOND and CULET each ran six times per dataset and thread count, alternating their order. PARALLAX ran three times per condition.

| Dataset | Queries × targets | Threads | DIAMOND | Initial CULET | PARALLAX |
|---|---:|---:|---:|---:|---:|
| NCBI BLAST sample | 40 × 170,970 | 8 | 0.998 / 203.5 | 0.666 / 284.5 | 0.441 / 164.0 |
| Red algae | 4,870 × 4,832 | 8 | 0.342 / 78.4 | 0.301 / 73.1 | 7.353 / 549.7 |
| SCOPe | 15,177 × 30,354 | 8 | 0.510 / 58.1 | 0.399 / 54.7 | 6.578 / 682.8 |
| Arabidopsis cross-species | 27,561 × 30,418 | 8 | 3.286 / 214.1 | 3.027 / 196.5 | 69.485 / 853.6 |
| Arabidopsis self | 27,561 × 27,561 | 8 | 3.453 / 197.1 | 3.112 / 178.2 | 68.881 / 892.0 |
| NCBI BLAST sample | 40 × 170,970 | 32 | 0.686 / 232.1 | 0.485 / 351.1 | 0.353 / 229.8 |
| Red algae | 4,870 × 4,832 | 32 | 0.368 / 187.7 | 0.302 / 159.4 | 5.568 / 594.3 |
| SCOPe | 15,177 × 30,354 | 32 | 0.364 / 181.0 | 0.259 / 100.0 | 3.982 / 736.7 |
| Arabidopsis cross-species | 27,561 × 30,418 | 32 | 1.984 / 381.4 | 1.772 / 361.1 | 42.725 / 1,074.0 |
| Arabidopsis self | 27,561 × 27,561 | 32 | 2.071 / 352.7 | 1.807 / 334.0 | 42.337 / 1,062.7 |

Red algae used *Cyanidium caldarium* against *Cyanidiococcus yangmingshanensis*. Arabidopsis queries came from *A. thaliana* and searched either *A. lyrata* or the same *A. thaliana* set. All 60 paired CULET and DIAMOND files were byte-identical at matched thread counts. The geometric mean of the five DIAMOND-to-CULET median time ratios was 1.21× with eight threads and 1.25× with 32. Some outputs changed when the thread count changed. For example, the self-search produced 255,542 rows at eight threads and 255,543 at 32 in both programs.

The NCBI example favored PARALLAX for speed and memory. Its output contained 364 rows, compared with 183 for DIAMOND and CULET. For the Arabidopsis self-search at 32 threads, PARALLAX took 42.34 s and returned 351,176 rows. The programs did different amounts of work. The SCOPe results in this table use the initial CULET build and a different PARALLAX timing series from the remote retrieval table.

[Run ranges and rows](public/cpu/summary.tsv) · [All paired comparisons](public/cpu/paired.tsv) · [Geometric means](public/cpu/overview.json) · [Arabidopsis phases](public/ath_profile/stages.tsv) · [CPU400 checks](public/cpu400/checks.tsv)

### How query count affected search time

A separate 32-thread comparison used the same plant database throughout. The three smaller samples are nested subsets of the 1,152 queries. Values are medians of four runs for 1, 36 and 144 queries, and three runs for 1,152 queries. The final row reuses the PARALLAX runs reported in the small-batch table.

| Queries | CULET CPU400 (s) | PARALLAX (s) | CULET RSS (MiB) | PARALLAX RSS (MiB) |
|---:|---:|---:|---:|---:|
| 1 | 0.949 | 0.577 | 1,346.2 | 368.6 |
| 36 | 0.984 | 1.476 | 1,130.3 | 440.4 |
| 144 | 1.064 | 3.277 | 818.1 | 582.7 |
| 1,152 | 1.979 | 21.753 | 1,851.6 | 835.4 |

PARALLAX had the shortest time for a single query. CULET had shorter times for the three larger batches. See [query sizes, ranges and row counts](public/cpu400/size.tsv).

## CUDA trials

These exploratory runs used an NVIDIA RTX A5000. Each configuration ran once. Memory here is **host RSS**, and peak VRAM was not measured. The resident-target and GPU seed changes were set aside. Their results are included to document regressions.

| Workload | Configuration | Seconds | Host RSS (MiB) | Output check |
|---|---|---:|---:|---|
| SCOPe standard, 8 threads | CPU experiment 2 | 0.362 | 54.4 | DIAMOND default |
| SCOPe standard, 8 threads | Pre-trial CUDA alignment | 4.091 | 167.8 | Same 32,419 rows |
| SCOPe standard, 8 threads | Resident targets | 4.017 | 169.7 | Same 32,419 rows |
| SCOPe standard, 8 threads | Automatic dispatch trial | 0.525 | 193.2 | Same 32,419 rows |
| 11,381 plant queries, 32 threads | CPU remote experiment 2 | 61.716 | 16,579.7 | Earlier remote output |
| 11,381 plant queries, 32 threads | GPU seed filter and CPU alignment | 208.604 | 15,581.2 | Same 257,948 rows |

The CPU rows repeat earlier measurements. Each GPU file matched its CPU reference byte for byte. The remote trial recorded 3,536 buffer splits while emitting 1,329,079,406 anchors. The measurements combine splitting, transfers and computation. We did not observe an end-to-end GPU speedup on either workload. [Timing and device counters](public/comparison.json)

## Reproducing the comparisons

These measurements describe `blastp`. The translated `blastx` remote path has [functional checks](../docs/validation/smoke.json) only. Keep sequence order, database build, block layout, threads, scoring options and output columns fixed for byte comparisons. The archived plant FASTAs lack uniform release identifiers. We provide the [per-species inventory](public/plant36/inputs.tsv) and aggregate results. Exact reproduction of the plant runs requires the original ordered inputs.

### SCOPe searches

Use the [SCOPe source](https://scop.berkeley.edu/downloads/scopeseq-2.08/astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa) for the query file. For each original target, include a reversed copy with a distinct `rev_` ID. The archived label files list each original followed by its decoy. Preserve the original classification in both entries. The real and reversed sets together contain 5,610,024 residues.

The following commands assume the executables are on the search path, the inputs are in `data/`, the current directory is writable and eight CPU threads are available. Use the same CPU affinity for each process. The archive used logical CPUs 0,2,4,6,8,10,12,14 for this comparison. Keep each program's database separate.

~~~sh
export CUDA_VISIBLE_DEVICES='' CULET_ENGINE=cpu OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset CULET_ARCH CULET_BITMAP CULET_COMPACT_SEEDS
diamond makedb --in data/target_decoy.faa -d data/di -p 8
culet makedb --in data/target_decoy.faa -d data/cu -p 8
diamond-fast makedb --in data/target_decoy.faa -d data/df.dmnd -p 8
python3 -m parallax.cli makedb --in data/target_decoy.faa -d data/px.pxdb --threads 8 --fast

set -- -q data/query.faa --threads 8 -e 0.001 -k 25 --max-hsps 1
diamond blastp "$@" -d data/di.dmnd -o data/D.tsv
diamond blastp "$@" -d data/di.dmnd --sensitive -o data/S.tsv
diamond blastp "$@" -d data/di.dmnd --ultra-sensitive -o data/U.tsv
culet blastp "$@" -d data/cu.dmnd -o data/C.tsv
culet blastp "$@" -d data/cu.dmnd --remote -o data/F.tsv
diamond-fast blastp "$@" -d data/df.dmnd --device cpu -o data/DF.tsv
diamond-fast blastp "$@" -d data/df.dmnd --device cpu --sensitive -o data/DFS.tsv
python3 -m parallax.cli blastp "$@" -d data/px.pxdb --fast -o data/P.tsv
cmp data/D.tsv data/C.tsv
~~~

For the January 2 CULET experiment 2 comparisons, use `CULET_ARCH=2` with the DIAMOND-built database. The [extra measurements](public/comparison.json) include database build times and peak RSS separately from search times. For example, one SCOPe database build took 0.035 s for DIAMOND, 0.032 s for initial CULET, 0.239 s for PARALLAX and 0.010 s for diamond-fast. These are single observations.

### Scoring a saved SCOPe search

The [scoring program](../tools/score_scope.py) requires Python and NumPy. Place tab-separated files `scope-query_labels.tsv` and `scope-subject_labels.tsv` in `data/meta/`. Each has columns `id`, `family`, `fold` and `decoy`. Use the complete SCOPe classification for family and its first two levels for fold. Set decoy to 1 for reversals and 0 otherwise. For example, domain `d1dlwa_` has family `a.1.1.1`, fold `a.1` and decoy flag `0`. The scorer derives superfamilies by dropping the last level of the family code. It uses labels only after searching.

~~~sh
python3 tools/score_scope.py data D=D.tsv C=C.tsv F=F.tsv S=S.tsv U=U.tsv P=P.tsv DF=DF.tsv DFS=DFS.tsv
~~~

The `D` label enables paired bootstrap differences against DIAMOND default. For bytewise checks, compare the saved files without sorting. For plant comparisons, reuse the same reporting settings at 32 threads and use the complete 36-species target file. For the full standard run, use that same file as the query as well.
