# Tests

`make test` builds the binaries and the helpers, runs the unit tests, and then runs `test/run_tests.sh`,
a correctness grid that finishes in a few minutes on a laptop-size machine.
Nothing in `test/` needs a cluster, a reference tool, or data beyond what the scripts generate.

```bash
make test                          # quick grids (QUICK=1), THREADS="1 4"
QUICK=0 make test                  # full grids, much longer
THREADS="1 2 8" make test          # other thread counts (clipped to the number of cores)
HTSLIB=/path/to/htslib make test   # if the binaries are built against an HTSlib tree, not the system one
bash test/run_tests.sh             # only the grid; needs ./fp-pbwt-bcf, ./extract_bcf_subset (run make first)
STAGES="unit smem" bash test/run_tests.sh   # a subset of the stages
```

Requirements: python3 with numpy, `bcftools` on `PATH` (set `BCFTOOLS=path` otherwise; used by the external
L-long stage to write and read BCF fixtures), and the C toolchain of the main build.

## How the checks work

The expected results come from small independent programs written straight from the definitions
(`brute_matches.py`, `brute_smem.py`, `brute_xlong.py`): plain loops over haplotype pairs, no PBWT, so they share
no code with the tool.
The fixtures are synthetic phased diploid panels generated with a fixed seed (`gen_vcf.py`, `gen_smem.py`,
`gen_xlong.py`): mosaics of a few founders, panels with only three distinct haplotypes (huge ties), exact copies,
identical queries, alleles absent from the panel, random bits, all-equal and all-zero panels, and queries that
differ from a panel row only at the first or last site.
The sizes sit on the edges of the 64-column window of the blocked modes and of the 128-column rounds of `fillpar`
(N = 1, 2, 63, 64, 65, 127, 128, 129, ...), with as few as two haplotypes.
For every fixture, mode and thread count the grids check:

- the match list equals the brute force (as a multiset, so a duplicate or a missing record fails);
- every output line is well formed (`MATCH`, six tab-separated fields, `len = end - start`, ranges inside the panel);
- the `-c` totals equal the line count and the sum of the lengths of the text output;
- every mode and thread count (and `-@`, VCF instead of BCF input) is byte-identical to `linear`.

## Stages of `run_tests.sh`

| stage | script | what it checks |
|---|---|---|
| `unit` | `test_fmt.c`, `test_sort.c` | match text formatter, and the sort kernels of `fp-pbwt.c` (built by `make test-unit`) |
| `tools` | `test_compare_matches.py` | unit tests of `compare_matches.py` (see below) |
| `grid` | `run_grid.sh` | matches inside a panel (`-L LEN`, `-S`) for `linear`, `blockpar`, `stagpar`, `fillpar` |
| `smem` | `run_grid_smem.sh` | external set-maximal matches (`-q`), also `linear -w` |
| `xlong` | `cmp_xlong.sh` | external long matches (`-q -L LEN`): all modes, thread counts, `-@`, VCF input, argument errors |
| `smalln` | `small_n.sh` | prefix and divergence arrays (`DUMP`) of `blockpar`, `stagpar`, `fillpar` against `linear` on panels with 1 to 70 sites |
| `errs` | `errs_smem.sh` | command-line and input errors of `-q` exit with status 1 and a message |

Each stage prints `PASS` or `FAIL` with its wall time; the log of a stage is `$TEST_WORK/logs/<stage>.log`.
The exit status is nonzero if any stage failed.

`QUICK=1` (the default of `run_tests.sh`) shrinks the grids to a subset of M, N, L and Q values and one seed,
keeping the edge sizes and the smallest panels; the scripts print the number of checks they ran.
`small_n.sh` compares the PBWT arrays against `dumpcheck.py` (repo root), which diffs two `DUMP` outputs row by row.

## Environment variables

| variable | meaning (default) |
|---|---|
| `QUICK` | `1`: small grids (`run_tests.sh` default), `0`: full grids |
| `THREADS` | OpenMP thread counts, space separated (`1 4`) |
| `JOBS` | helper processes for fixture generation and independent cases (4) |
| `TEST_WORK` | directory for fixtures, caches, logs (`test/work`, git-ignored, safe to delete) |
| `BIN` | binary to test (`./fp-pbwt-bcf`) |
| `HTSLIB` | HTSlib prefix: the directory with `libhts.so` is added to `LD_LIBRARY_PATH` (not needed when the system library is used, or when the binary was built with `make HTSLIB=...`, which records the rpath) |
| `BCFTOOLS` | `bcftools` program for `cmp_xlong.sh` (`bcftools`) |
| `XFLAGS` | extra options appended to every run of `run_grid.sh` and `run_grid_smem.sh`, e.g. `-@ 2` |
| `STAGES` | stages to run (all) |

The grid scripts can also be run alone, for example `QUICK=0 THREADS="1 2 8" bash test/run_grid.sh fillpar`;
their header comments list the per-script variables (`KINDS`, `NS`, `NS_EDGE`, `MPS`, `QS`, `SEEDS`, `MS`, `DECOMP`, ...).

## Optional comparisons with other tools

These are not part of `make test` and need binaries you build yourself.

- `cmp_refs.sh`: within-panel matches of fp-pbwt against Durbin's `pbwt` (`PBWT=`) and `parallel_pbwt` (`PP=`) on a BCF file.
  Both references drop some `-L` matches by design (the match that reaches the last column and the last block of the sorted order);
  `explain_long_drops.py` reproduces exactly which ones.
- `cmp_durbin_smem.sh`: external set-maximal matches of fp-pbwt against `pbwt -matchDynamic` (`DURBIN=`), on the fixture
  directories written by `run_grid_smem.sh` (`test/work/smem_grid/cache/*`).
- `cmp_ref_smem.sh REF NEW`: byte identity of two fp-pbwt builds on all those fixtures (for example before and after a code change).
- `compare_matches.py`: normalizes the match outputs of fp-pbwt, Durbin's `pbwt`, `parallel_pbwt` and muPBWT (their conventions
  differ: end inclusive or exclusive, per-thread files, orientation) and compares them as multisets; subcommands
  `norm`, `cmp`, `cmpcount`, `verdict`. Unit tests: `python3 -I test/test_compare_matches.py`
  (uses the outputs in `data/compare_matches/real/`).
- `compare_xlong.py`: external long matches of fp-pbwt against Syllable-PBWT output (sample names mapped to haplotype indices).

The experiment driver (`experiments/run/run_cells.sh`) does its own record counting; these tools are stand-alone checkers
for outputs that were produced elsewhere.

## Files

`common.sh` (shared setup), `panel_io.py` (VCF reader), `gen_*.py` (fixtures), `brute_*.py` (specifications),
`cmp_matches.py` (multiset comparison of two match files), `check_xlong_smem.py` (relation between the `-q -S` and
`-q -L 1` outputs), `data/compare_matches/real/` (outputs of the reference tools on one small panel, used by the unit tests).
