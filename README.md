# CULET

[中文说明](README.zh-CN.md) · [Command reference](docs/CLI.md) · [Source changes](docs/CHANGES.md) · [Benchmarks](benchmarks/README.md)

CULET is an experimental version of [DIAMOND 2.2.8](https://github.com/bbuchfink/diamond/tree/v2.2.8) for protein sequence search. We are exploring how to reduce repeated work on CPUs and how to find distant homologs that a standard search may miss.

We thank the DIAMOND authors and contributors for the search engine that makes this work possible. The CPU implementation of [PARALLAX](https://github.com/openevidence/parallax) also informed the design of the optional remote search.

This is a development snapshot. Please check results on your own data before adopting it in a research workflow. Reports of unexpected hits, missing matches or performance regressions are welcome.

## Search modes

Both modes search a protein database using protein queries (`blastp`) or translated nucleotide queries (`blastx`).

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

## Validation and limitations

The default build runs on the CPU. Two [optional architecture experiments](docs/ARCHITECTURE.md) are disabled by default. The experiments gave mixed results, including slower runs on the full plant dataset. CUDA validation of the current revision is incomplete.

The [pre-experiment CPU build](https://github.com/liushuotong/CULET/tree/5d73d5f38135627b5d146e08ca69724dfe301cfd) passed 42 CTest cases and [34 small end-to-end checks](docs/validation/smoke.json). On the 15,177-query SCOPe test, standard blastp matched the archived DIAMOND default TSV byte for byte. The consolidated remote search matched the archived compact-search TSV. These tests cover particular data and settings. Keep database order, input order, block layout, thread count and scoring options fixed when checking compatibility.

The [performance report](benchmarks/README.md) labels historical versions, includes negative results and separates timing from classification accuracy. The large-plant and structural benchmarks used blastp. Translated remote searches have functional checks only. See the [known differences](docs/CLI.md#known-differences) before replacing a pipeline.

## Attribution

If you use CULET, please cite the [DIAMOND paper](https://doi.org/10.1038/s41592-021-01101-x) and record the CULET revision and search options. See [citation metadata](CITATION.cff) and [source provenance](sources.json).

CULET contributors modified DIAMOND 2.2.8, build 188, on January 1 and 2, 2027 (UTC+8). This project is maintained separately from upstream and distributed under [GPL-3.0-or-later](LICENSE). See the [modification notice](NOTICE.md), [upstream trademark terms](TRADEMARKS) and [PARALLAX MIT license](third_party/parallax/LICENSE).
