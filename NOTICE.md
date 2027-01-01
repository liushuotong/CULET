# CULET modification and attribution notice

On 2027-01-02 (UTC+8), CULET contributors added experimental hit storage, candidate filtering, chaining, alignment and test paths in this development version. See the [architecture record](docs/ARCHITECTURE.md) for the implementation and verification scope.

CULET is a modified version of [DIAMOND](https://github.com/bbuchfink/diamond). The official project is maintained separately. CULET contributors modified the [2.2.8 source, build 188](https://github.com/bbuchfink/diamond/tree/v2.2.8) on 2027-01-01 and 2027-01-02 (UTC+8). The original authors have not been represented as maintainers of these changes.

The combined program is distributed under the GNU General Public License, version 3 or, at your option, any later version. See the full [license](LICENSE), [upstream trademark notice](TRADEMARKS) and [upstream README](UPSTREAM-DIAMOND.md). Original copyright, license and warranty notices remain in the source files. There is no warranty to the extent permitted by applicable law.

CULET changes include CPU seed indexing and filtering, alignment scheduling, vectorized scoring, hit ordering, the optional remote search for protein and translated DNA queries, an experimental CUDA implementation, build files and tests. See the [file-level modification record](docs/CHANGES.md) and [source metadata](sources.json).

## Third-party work

- The original DIAMOND code is copyright Benjamin J. Buchfink and contributors. Please cite the [DIAMOND paper](https://doi.org/10.1038/s41592-021-01101-x). See [CITATION.cff](CITATION.cff).
- The CPU design adapts ideas from [PARALLAX 1.5.1](https://github.com/openevidence/parallax/tree/54842f8a7b6814000edc86dcd4432a773aabef63) by Alexander Tarashansky and OpenEvidence. The [MIT notice](third_party/parallax/LICENSE) accompanies this source. The original CPU search files are listed in [sources.json](sources.json). CULET does not bundle PARALLAX weights.
- The inherited source contains [IPS⁴o](src/lib/ips4o/ips4o.hpp) under BSD-2-Clause, [mio](src/lib/mio/page.hpp) under MIT, [tantan](src/lib/tantan/COPYING.txt), [Portable Snippets](src/lib/psnip/endian.h), [MurmurHash3](src/lib/murmurhash/MurmurHash3.h), and NCBI notices in [BLAST](src/lib/blast) and [ALP](src/lib/alp). Their original terms and attributions accompany those files.
- David Robert Nadeau's [getRSS.cpp](src/util/system/getRSS.cpp) comes from [Nadeau Software](http://NadeauSoftware.com/) under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). CULET leaves this file unchanged. See also the [BSD-3-Clause notice](src/util/system/endianness.h) and the [Apache-2.0 license](third_party/apache/LICENSE) for [queue.cpp](src/test/queue.cpp).
- Other implementation references included [MMseqs2](https://github.com/soedinglab/MMseqs2), [NCBI BLAST+](https://github.com/ncbi/ncbi-cxx-toolkit-public), [Parasail](https://github.com/jeffdaily/parasail) and [CUDASW++4](https://github.com/asbschmidt/CUDASW4). The CUDA backend is experimental.
- The small regression inputs under src/test come from the DIAMOND source archive. Benchmark tables contain aggregate measurements. The local plant libraries, individual alignments and PARALLAX databases are excluded from the source distribution.
