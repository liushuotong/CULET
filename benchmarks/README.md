# CPU benchmark record

The tables below describe earlier builds. See the [subsequent architecture experiments](../docs/ARCHITECTURE.md) for the two opt-in implementations, including slower runs.

These are development measurements on one Ubuntu 24.04 x86-64 host, Intel Core i9-14900K, GCC 13.3.0. Times are elapsed seconds for separate processes with prebuilt databases unless specified. RSS is peak resident memory. All tables are CPU-only. The archived observations date to January 1, 2027 (UTC+8). For the January 2 consolidation, we compared the outputs of the renamed remote algorithm with saved compact-mode files. We did not rerun the full all-against-all job.

## Version key

- D is DIAMOND 2.2.8 build 188. U is DIAMOND ultra-sensitive. P is PARALLAX 1.5.1 with its CPU --fast option.
- Initial C, DP16 and CPU400 are successive CULET builds. The CPU400 build precedes the remote-search implementation. In the remote tables B denotes that previous build and C denotes the subsequent standard search.
- **F or remote-fast in archived results corresponds to the current --remote algorithm. R or remote in those tables denotes the retired version.** Files retain the original labels for traceability. Neither the slower method nor its scores are attributed to the new flag.

## Whole-library protein search

The [36-species panel](public/plant36/inputs.tsv) contains 1,458,593 protein records and 558,830,445 amino acids. The same file was used as query and target in ordinary blastp with 32 logical CPUs. The standard CPU builds produced identical 12-column TSVs with 32,396,835 rows and 3,236,056,242 bytes. The comparison used the same FASTA and DMND order, thread count and output settings.

| Historical build | Seconds | Peak RSS GiB |
|---|---:|---:|
| DIAMOND | 569.12 | 16.00 |
| Initial CULET | 535.49 | 16.15 |
| DP16 | 454.88 | 16.13 |
| DP16 with tmpfs | 451.49 | 16.17 |
| CPU400, first run | 387.07 | 16.14 |
| CPU400, second run | 388.76 | 16.17 |

The two CPU400 runs used about 68% of the time of the corresponding DIAMOND run. The original, initial and DP16 controls were single measurements. Cache state, clock frequency and disk traffic affect timing. No complete PARALLAX time exists on this task. See the [full run table](public/cpu400/results.tsv), [stage changes](public/cpu400/changes.tsv), [DP16 control runs](public/dp16/controls.tsv) and [earlier full jobs](public/plant36/release.tsv). Some runs occur in multiple development tables. Do not count them as independent replicates.

## Remote homolog retrieval

[SCOPe 2.08 ASTRAL40](https://scop.berkeley.edu/downloads/scopeseq-2.08/astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa) provided 15,177 real queries. The reference was the real set plus a reversed copy of each sequence. The comparison used eight performance cores, a maximum E-value of 0.001, at most 25 targets and one HSP per pair. Self hits count against the reporting limit and are excluded during scoring. For remote AUC1, ignore same-family targets and measure the fraction of other-family, same-superfamily positives found before the first different-fold or reversed hit. Average over the 13,275 eligible queries, including those with no hits. Other superfamilies in the same fold are unclassified. Top 1 denotes a correct first remote hit after excluding self and same-family hits.

| Method | Remote AUC1 | Remote top 1 | Remote positives | Different fold / reversed | Seconds | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| DIAMOND default | 0.03866 | 25.99% | 6,719 | 12 / 2 | 0.510 | 58.1 |
| CULET standard | 0.03866 | 25.99% | 6,719 | 12 / 2 | 0.329 | 72.1 |
| CULET compact, now --remote | 0.13616 | 57.66% | 26,481 | 60 / 14 | 0.635 | 121.3 |
| CULET retired variant | 0.14476 | 59.28% | 28,417 | 64 / 20 | 1.721 | 222.1 |
| DIAMOND ultra-sensitive | 0.14832 | 59.75% | 29,302 | 64 / 23 | 7.370 | 332.4 |
| PARALLAX CPU | 0.16271 | 61.73% | 32,898 | 49 / 0 | 6.570 | 676.6 |

CULET times in this table are medians of five runs. DIAMOND default uses six runs. Ultra-sensitive and PARALLAX use three runs. Development used this same library, so independent validation is still needed. PARALLAX achieved the highest remote AUC1 among these configurations. In the [sequence-disjoint subset](public/remote/split.json), remove all exact copies of the 3,035 sampled queries and their reversals from the database. The compact method scored 0.13060 and DIAMOND ultra-sensitive scored 0.14239 on 2,625 eligible queries.

[Counts and interval estimates](public/remote/scope.json) · [Independent scoring cross-check](public/remote/crosscheck.json) · [Timing](public/remote/times.tsv) · [Additional sensitivity levels](public/cpu/accuracy_8t.json)

## Small batches against the complete plant database

Each species contributed 32 sequences, for 1,152 queries and 455,244 query residues. The original sampling used a Python random seed of 20270101 plus the one-based species number, sampling 32 record numbers without replacement per species. The CPU budget was 32 threads. The local plant files lack uniform release identifiers, so this distribution supplies counts and aggregate statistics without redistributing the input sequences. Exact reproduction requires the same ordered FASTA files. Hit count alone is not an accuracy measure.

| Method | Seconds | Peak RSS MiB | Output rows | Measurement |
|---|---:|---:|---:|---|
| DIAMOND default | 2.209 | 1,880.4 | 25,796 | median of three |
| CULET standard | 2.036 | 1,851.4 | 25,796 | median of three |
| CULET compact | 11.120 | 2,625.8 | 26,447 | median of three |
| CULET standard with bitmap | 1.830 | 1,851.3 | 25,796 | one run |
| CULET compact with bitmap | 9.820 | 2,585.3 | 26,447 | one run |
| PARALLAX CPU | 21.753 | 835.4 | 26,567 | median of three |

The [bitmap trial](public/bitmap/times.tsv) compared each mode with its own saved output byte for byte. The 64-lane path covered 16.6% of the compact mode's 33.30 billion window pairs. Other pairs used individual position bitmaps. A separate run without this option took 9.620 seconds. The single bitmap observations do not establish a stable speedup. On the [single-query test](public/cpu400/size.tsv), PARALLAX was faster. See [plant timings](public/cpu400/parallax_times.tsv) and [pair overlap](public/remote/pair_overlap.tsv).

## Other results and limitations

| Files | Scope |
|---|---|
| [Initial CPU measurements](public/cpu/summary.tsv) and [paired runs](public/cpu/paired.tsv) | Five datasets at 8 and 32 threads. All 60 matched standard-search comparisons produced identical TSVs. Thread-count changes can alter results in both tools. |
| [Arabidopsis profile](public/ath_profile/stages.tsv) | Self and cross-species phase breakdown. Instrumented measurements include profiling overhead. |
| [DP16 stages](public/dp16/stages.tsv) and [worker costs](public/plant36/worker_costs.tsv) | Development of the alignment and traceback paths. Cumulative CPU time and wall time have different denominators. |
| [CPU400 validation](public/cpu400/checks.tsv) and [profiles](public/cpu400/profile_phases.tsv) | Compatibility checks and performance diagnosis of a prior build. |
| [Compact seed storage](public/fast/results.json) | At 11,381 queries, peak RSS fell from 16.01 to 2.63 GiB and time rose from 65.46 to 81.36 seconds. TSVs matched. The uncompressed 90,858-query job took 963.54 seconds and had no paired repeat. |
| [Exploratory filter](public/fast/exploratory.json) | A separate 3.51-second trial lost 1,140 pairs and added 998 on the 1,152-query batch. It was excluded from production. |

The optional CUDA path has no performance or accuracy claims. The recent blastx remote path has only functional checks. The [aggregate tables](public) omit machine paths, raw alignments and host logs.

## Scoring a saved SCOPe search

[score_scope.py](../tools/score_scope.py) requires Python and NumPy. Place tab-separated files named scope-query_labels.tsv and scope-subject_labels.tsv in a meta directory under the chosen data root. Each has the columns id, family, fold and decoy. The family column is the SCOPe classification including the family number. Set decoy to 1 for reversals and 0 otherwise. Use a distinct ID for each reversed target. Supply 12-column output without headers. Use D for the baseline if you want paired bootstrap differences.

~~~sh
python3 tools/score_scope.py data D=standard.tsv F=remote.tsv
~~~

The program reads precomputed output. It never passes classification labels to the search engine.
