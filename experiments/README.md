# Experiments: reproducing the benchmarks of the paper

This directory holds everything needed to rerun the experiments of the paper, and to regenerate its figures from the stored results.
Nothing here depends on a particular machine or scheduler: one driver runs on the machine you are on.

```
experiments/
  config.sh          settings (paths, thread grid, memory limit, repetitions); every value can be overridden from the environment
  Makefile           entry points (below)
  tools/             pinned fetch + build of the compared tools (pins.tsv, fetch.sh, build.sh)
  data/              input preparation: 1000 Genomes, simulated panels, the 150k panel from Zenodo
  run/               cell tables (run/cells/*.tsv), the driver run_cells.sh, the generator make_cells.py
  summary/           summarize.py: raw run results -> tables
  plots/             R scripts of the figures
  results/paper/     the result tables of the paper (inputs of the figures)
  figures/paper/     the figures of the paper (PNG and PDF)
  work/              everything generated (tool sources and binaries, data, raw runs; git-ignored)
```

## Quick start

```bash
make                    # in the repository root: builds fp-pbwt-bcf
make figures            # figures of the paper from results/paper/, nothing is rerun (needs R, see below)
make smoke              # fetch + build the tools, simulate a tiny panel, run every tool, cross-check the counts
```

`make smoke` is the check that the whole pipeline works on your machine; it needs network access (to fetch the tools) and takes a few minutes.

## What is compared

| tool | role | pinned version |
|---|---|---|
| `fp-pbwt` (this repository, mode `fillpar`) | | the checked-out revision |
| `pbwt` (Durbin) | internal and external matches, single thread | commit `29901a7d` |
| `parallel_pbwt` | internal matches, parallel | commit `3c0ae714` |
| `muPBWT` | external SMEMs | commit `45ad5f51` |
| `Syllable-PBWT` | external long matches | commit `b657096d` |

Sources, commits and checksums are in `tools/pins.tsv`.
`make tools` (or `bash tools/fetch.sh && bash tools/build.sh`) downloads each pinned source, verifies its checksum, and builds the tools with HTSlib 1.21
into `work/tools/bin/`; `work/tools/BUILD_INFO.txt` records the compiler and versions.
`tools/syllable/` holds the small batch driver used to run Syllable-PBWT.
Requirements: gcc/g++ with OpenMP, make, cmake, curl, git, zlib, bzip2 and lzma development headers, python3 (numpy for the simulated data).

## Experiments

| id | question | tools | cells |
|---|---|---|---|
| E1 | external set-maximal matches (SMEMs): query haplotypes against a panel | fp-pbwt, pbwt, muPBWT | `phase=query`, `-q` |
| E3 | preprocessing: building indexes / converting inputs, for the tools that need it | pbwt, muPBWT, Syllable-PBWT | `phase=index|conv|qconv` |
| E4 | internal set-maximal matches inside the panel (`-S`) | fp-pbwt, pbwt, parallel_pbwt | `setting=S` |
| E5 | internal long matches (`-L`) | fp-pbwt, pbwt, parallel_pbwt | `setting=L<n>` |
| XL | external long matches (`-q -L`) | fp-pbwt, Syllable-PBWT | `experiment=XL` |

The scaling figures are E1 and E4 over the thread grid.
Query sets are nested hold-out sets: the panel and the queries are disjoint samples of the same dataset.
Every timed run is wall-clock time and peak resident memory measured with `/usr/bin/time`.

## Data

| dataset | what | where it comes from |
|---|---|---|
| `sim-smoke`, `sim-small` | simulated panels (200 x 4,000 and 4,000 x 100,000 haplotypes x sites) | `data/make_sim.sh smoke|small`, seeded, generated locally |
| 1000 Genomes | phase 3 chromosomes 1, 5, 10, 20 (22 for `small-kg`), biallelic SNPs, 2,504 samples | `data/prepare_1000g.sh CHR...` downloads the public VCFs and verifies their checksums (`data/checksums.tsv`) |
| 150k panel | 150,000 haplotypes x 1,074,456 sites and nested query sets of 10 / 1,000 / 10,000 / 50,000 haplotypes | Zenodo deposit, `data/fetch_zenodo.sh` |

**1000 Genomes.** `prepare_1000g.sh` keeps biallelic SNPs only (`bcftools view -m2 -M2 -v snps`).
The experiments use a fixed hold-out split, identical on every chromosome and committed in `data/samples/`:
the 2,504 samples are split into a panel of 2,004 samples (`panel.txt`) and a query pool of 500 samples (`query_pool.txt`);
the query sets of 10, 100 and 1,000 haplotypes (`q10.txt`, `q100.txt`, `q1000.txt`) are the first 5, 50 and 500 samples of the pool.
The script checks sample lists, the sha256 of the downloaded files (recorded for chromosomes 5, 10, 20 and 22; for chromosome 1 it only prints the checksum it found), and the record count of every derived file.
Download size: about 0.2 GB for chromosome 22 and several GB for chromosomes 1, 5, 10 and 20 together; the derived files need about as much again.

**150k panel.** The panel is a large simulated cohort whose generation is described in the paper
(`stdpopsim HomSap -d OutOfAfrica_3G09 -c chr22 --seed 42`, 100,000 diploid CEU individuals,
150,000 haplotypes kept as panel and the remaining 50,000 as the query pool).
Generation is not part of this repository; the panel and queries are deposited at Zenodo (record: TODO) with the checksums in `data/zenodo_checksums.tsv`:

```bash
bash data/fetch_zenodo.sh               # downloads into work/data/150k and verifies sha256
FP_PANEL_DIR=/path/to/files make paper-150k   # or point to a local copy
```

Total size is about 3.6 GB.

## Profiles

A *profile* is a set of cells (one command line = one tool, setting and thread count); a cell is run once to count its results and `FP_REPS` times for timing.

| profile | data | cells | purpose | approximate cost |
|---|---|---|---|---|
| `smoke` | simulated 200 x 4,000 | 45 | check the pipeline | minutes |
| `small` | simulated 4,000 x 100,000 | 100 | same shapes as the paper on a laptop | about an hour |
| `small-kg` | 1000 Genomes chr22 | 100 | real data, single chromosome | hours |
| `paper-kg` | 1000 Genomes chr 1, 5, 10, 20 | 400 | the 1000 Genomes figures | days of CPU time |
| `paper-150k` | 150k panel (Zenodo) | 172 | the large-panel figures | days of CPU time |
| `paper` | both | 572 | everything | |

Costs are rough orders of magnitude; the paper profiles contain runs of several hours (timeouts are 2-12 h per run, see `run/make_cells.py`).

```bash
make small                                 # generate data, run the profile, summarize
bash run/run_cells.sh --profile paper-kg --dry-run   # print every command, run nothing
FP_THREADS="1 2 4" FP_MAX_THREADS=8 FP_MAXMEM_GB=32 make small
```

## The driver (`run/run_cells.sh`)

* The thread grid of a profile is clipped to `FP_MAX_THREADS` (default: the number of cores); override the grid with `FP_THREADS`.
* Every timed command runs under an address-space limit of `FP_MAXMEM_GB` (default 90 % of RAM) via `prlimit --as`; `0` disables it.
* **Resumable**: results go to `work/runs/<profile>/runs.tsv`; rerunning the same command skips finished cells. Delete a row (or the file) to rerun it.
* Timeouts and out-of-memory kills are recorded as such (`status`), never retried.
* Counts: for each cell group the number of records reported by every tool must agree with the reference (`refcounts.tsv`); a mismatch stops the run with exit status 3.
  pbwt and parallel_pbwt may report slightly fewer records at long `-L` (they drop the last block); the tolerance is `FP_LTOL` (default 0.05, 0.25 for `smoke`).
* The environment (`lscpu`, `free`, tool versions) is saved next to the results (`env.txt.<time>`), together with the load average of every run.
* Options: `--profile P`, `--select REGEX` / `--exclude REGEX` (cell ids), `--phase`, `--reps N`, `--dry-run`, `--out DIR`.
* All tools get the same thread count and memory limit; preprocessing needed by a tool (indexes, conversions) is a separate cell (E3), timed separately from its queries.

## Results and figures

`python3 summary/summarize.py work/runs/<profile>` (run by the Makefile targets) writes, under `work/runs/<profile>/summary/`,
`cell_summary.csv` (median and range of every cell), `not_ok.csv` (timeouts, memory kills and failures), and the plot tables
`plot_data_{external,scaling,internal_grouped,external_long_grouped}.csv` for the figures (`1kg/` with a chromosome column, `150k/`).

`results/paper/plot_data/` holds those tables for the paper runs (and `results/paper/cell_summary_1kg.csv` the per-cell medians and ranges of the 1000 Genomes runs), and `figures/paper/` the figures built from them:

```bash
make figures                     # from the repository root: paper figures from the stored tables
make -C experiments figures-run PROFILE=small    # figures of a finished run
```

The figures need R with `ggplot2`, `ggpattern`, `dplyr`, `scales` and `ragg`.
Figure files: `fig_150k_{external,external_long,internal,scaling}`, `fig_1kg_{external,internal,scaling,long}`.

## Reproducibility notes

* Timings depend on the machine; the stored results were measured on one machine, and absolute numbers will differ on yours, while the ordering of the tools and the shape of the scaling should hold.
  Do not compare timings measured on different machines.
* HTSlib 1.21 is pinned for every tool that needs it.
* All query sets and the 1000 Genomes hold-out split are fixed by committed files; the simulated `smoke` and `small` panels are seeded (`PCG64`, same numpy version gives the same genotypes).

## Code and data availability

The software is available at <https://github.com/sciccolella/fp-pbwt> (MIT license, release v1.0.0), together with the scripts, cell tables and result tables
needed to reproduce every experiment and figure of the paper (`experiments/`).
The 1000 Genomes phase 3 data are public (<https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/>), and `experiments/data/prepare_1000g.sh` derives all inputs from them.
The simulated 150k-haplotype panel and its query sets are deposited at Zenodo (DOI: TODO).
