# fp-pbwt

Fast parallel construction of the Positional Burrows-Wheeler Transform (PBWT) of a haplotype panel,
with set-maximal and long maximal matches inside a panel (Durbin 2014, Algorithms 3 and 4)
and between a query set and a panel (external matches).
The input is a (compressed) BCF/VCF file; the exact prefix and divergence arrays of every column are computed on all available threads.

> Paper: TODO (authors, title, journal, DOI). See `CITATION.cff` to cite this software.

## Install

Requirements: a C compiler with OpenMP (gcc, or clang with libomp), HTSlib (headers and library; tested with 1.21), zlib and make.

```bash
git clone https://github.com/sciccolella/fp-pbwt.git
cd fp-pbwt
make                         # finds HTSlib with pkg-config
make HTSLIB=/path/to/htslib  # or: a built HTSlib source tree (headers in htslib/, libhts next to it)
```

Without a system HTSlib, `make -C experiments tools` downloads and builds HTSlib 1.21 (and the tools compared in the paper) under `experiments/work/tools/`;
then `make HTSLIB=experiments/work/tools/src/htslib-1.21` builds `fp-pbwt` against it.

This builds the binary `fp-pbwt` in the repository root.
Other options: `make NATIVE=1` (`-march=native`; the default build is portable, `-march=x86-64-v3` on x86-64),
`LIBOMP=/path/to/libomp` (Apple clang), `make debug` (AddressSanitizer and UBSan build in `build/asan/`).
`./fp-pbwt --version` prints the version.

Check the installation:

```bash
bash examples/run.sh   # tiny inputs with expected outputs, a few seconds, see examples/README.md
make test              # brute-force validation of the match algorithms, see test/README.md
```

## Usage

```bash
OMP_NUM_THREADS=16 ./fp-pbwt [options] fillpar PANEL.bcf
```

The mode is one of `fillpar` (the method of the paper), `linear` (sequential baseline), `blockpar`, `stagpar` and `sampled`
(earlier parallel and sampled scans; `sampled` keeps one state in 64 and cannot report matches).
The number of threads is `OMP_NUM_THREADS`, or `-t P` for `fillpar`.
Without match options the tool builds the PBWT and reports its running time on stderr;
`DUMP` as last argument prints the prefix and divergence arrays of every column to stdout.

| option | meaning |
|---|---|
| `-S` | set-maximal matches inside the panel (Durbin Algorithm 4) |
| `-L LEN` | all maximal matches of length >= `LEN` inside the panel (Durbin Algorithm 3) |
| `-q QUERY.bcf` | matches of the haplotypes of `QUERY.bcf` against `PANEL.bcf` (same sites): set-maximal, or with `-L LEN` all maximal ones of length >= `LEN` |
| `-o OUT` | write matches to `OUT` (default stdout) |
| `-c` | count only: no text, totals (`n`, `sumlen`) on stderr |
| `-t P` | `fillpar`: use `P` threads in all |
| `-u` | `fillpar`: unordered output, written as blocks finish (one file per thread with `-o`) |
| `-@ N` | `N` htslib decompression threads per reader (default off) |
| `--htslib-read` | `fillpar`: read the file through htslib instead of inflating it in the team (lower memory) |
| `-w` | `linear`: format and write matches on an extra thread |

`-S`, `-L` and `-q` work with `linear`, `blockpar`, `stagpar` and `fillpar` and give byte-identical output in every mode and thread count (except with `-u`).
`./fp-pbwt --help` prints the complete usage text.

```bash
# set-maximal matches of a query set against a panel
OMP_NUM_THREADS=8 ./fp-pbwt -q query.bcf fillpar panel.bcf > smems.txt
# all pairs of haplotypes sharing a maximal match of at least 1000 sites inside the panel
OMP_NUM_THREADS=8 ./fp-pbwt -L 1000 fillpar panel.bcf > long.txt
```

Output has one line per match, in the format of Durbin's `pbwt`:

```
MATCH<TAB>hapA<TAB>hapB<TAB>start<TAB>end<TAB>len
```

`hap = 2*sample + allele` in the order of the BCF samples (with `-q`, `hapA` indexes the query file and `hapB` the panel);
`start` and `end` are 0-based site indices, `end` exclusive, `len = end - start`.
`-S` pairs are ordered: a match is set-maximal for its first haplotype only.

Every record is read as two haplotypes per sample with alleles 0 or 1;
with `fillpar` and `sampled`, anything else stops the run with an error that names the file and the record
(`linear`, `blockpar` and `stagpar` assume well-formed genotypes).
The number of matches grows quickly as `LEN` decreases: size a run with `-c` first.

`fillpar` needs about 30-40 bytes per haplotype per thread, plus on its default path an inflate buffer
that grows with the number of haplotypes (a few hundred MB for a panel of 150,000 samples);
`--htslib-read` trades some speed for a much smaller footprint.
A failed allocation stops the run with `fp-pbwt: out of memory` and exit status 1.

The algorithm is described in [docs/ALGORITHM.md](docs/ALGORITHM.md).

## Reproducing the experiments

The benchmarks of the paper (comparison with `pbwt`, `muPBWT`, `parallel_pbwt` and `Syllable-PBWT` on 1000 Genomes phase 3
and on a 150,000-sample panel) can be rerun, and the figures regenerated from the stored result tables, with the scripts in
[experiments/](experiments/); see [experiments/README.md](experiments/README.md).

```bash
make smoke     # the whole pipeline on a tiny simulated panel
make figures   # regenerate the figures of the paper from the stored results (needs R)
```

## License

MIT, see `LICENSE`.
