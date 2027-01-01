# CULET

**An independent fork of [DIAMOND 2.2.8](https://github.com/bbuchfink/diamond/tree/v2.2.8), build 188.** CULET contributors modified the code on 2027-01-01 and 2027-01-02. The program is distributed under [GPL-3.0-or-later](LICENSE). See the [modification and attribution notice](NOTICE.md) and the [upstream trademark terms](TRADEMARKS).

[中文说明](README.zh-CN.md) · [Command reference](docs/CLI.md) · [Source changes](docs/CHANGES.md) · [Benchmark results](benchmarks/README.md)

CULET searches a protein database with protein queries (blastp) or translated nucleotide queries (blastx). The CPU implementation reuses seed work, reduces alignment overhead and offers two search modes. This is a development release. The CPU build was tested on Linux x86-64. The optional CUDA implementation remains unvalidated.

| Mode | How to use it | When to choose it |
|---|---|---|
| Standard | Omit `--remote` | Use the DIAMOND search pipeline and its existing sensitivity settings. |
| Remote | Add `--remote` | Look for distant protein homologs with a distinct candidate search. The candidate list, ranking and output can change. |

**Migration.** The current `--remote` runs the compact algorithm formerly called `--remote-fast`. Replace the old flag in scripts. The former seven-projection remote implementation has been retired. Scripts that already specified `--remote` will get different results after upgrading. Raw historical tables retain their original labels.

## Build and test

Use CMake 3.16 or later, a C++17-capable compiler, threads, SQLite3 and zlib development files. CPU builds do not require CUDA, model weights or Python. Python 3 is needed only for the optional validation scripts below.

~~~sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCULET_WITH_CUDA=OFF
cmake --build build --parallel 8
ctest --test-dir build --output-on-failure
python3 tools/smoke.py --culet build/culet
~~~

With CMake 3.16–3.19, run ctest from inside the build directory. For an independent comparison, add `--diamond /path/to/diamond` to the smoke command. Use the release matching version 2.2.8.

## Search

~~~sh
./build/culet makedb --in proteins.faa -d proteins
./build/culet blastp -q queries.faa -d proteins.dmnd -p 8 -o hits.tsv
./build/culet blastp --remote -q queries.faa -d proteins.dmnd -p 8 -o remote.tsv
./build/culet blastx -q reads.fna -d proteins.dmnd -p 8 -o translated.tsv
./build/culet blastx --remote -q reads.fna -d proteins.dmnd -p 8 -o translated-remote.tsv
~~~

For a quick example with bundled inputs, run this from the repository root.

~~~sh
./build/culet blastx --remote -q src/test/galaxy/nucleotide.fasta -d src/test/galaxy/db.dmnd --query-gencode 2 -k 1 -p 2 -f 6 qseqid sseqid qframe qstart qend bitscore
~~~

The genetic code in this example is specific to the mitochondrial fixture. For normal searches choose the code appropriate to the query. Query coordinates for blastx use the source nucleotide sequence.

## What has been verified

The January 2 Linux CPU build passed 42 CTest cases and [34 small end-to-end checks](docs/validation/smoke.json). On the 15,177-query SCOPe test, standard blastp matched the archived DIAMOND default TSV byte for byte. The consolidated remote search matched the archived compact-search TSV. These tests cover particular data and settings. Keep database order, input order, block layout, thread count and scoring options fixed when checking compatibility.

The [performance report](benchmarks/README.md) labels historical versions, includes negative results and separates timing from classification accuracy. The large-plant and structural benchmarks used blastp. Translated remote searches have functional checks only. See the [known differences](docs/CLI.md#known-differences) before replacing a pipeline.

## Attribution

Please cite the original [DIAMOND paper](https://doi.org/10.1038/s41592-021-01101-x) for the underlying algorithms and identify this fork and its revision when reporting CULET results. [CITATION.cff](CITATION.cff) distinguishes the fork from the upstream publication. [Source metadata](sources.json) identifies the upstream distribution and the PARALLAX CPU design reference. Original notices and the [PARALLAX MIT license](third_party/parallax/LICENSE) are included.
