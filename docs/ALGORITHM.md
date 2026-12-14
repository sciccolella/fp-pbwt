# The fillpar algorithm in plain words

This note describes the `fillpar` mode of `fp-pbwt`; the paper has the full presentation and the proofs.

## Background

A panel has `n` haplotypes (rows) and `m` biallelic sites (columns).
The PBWT keeps, for every column `k`, a *state* `S_k = (a, d)`:
`a` lists the haplotypes sorted by their reversed prefix up to column `k` (the *prefix array*),
and `d[i]` is the start of the longest match between the haplotypes at positions `i-1` and `i` of `a` (the *divergence array*).
Durbin's update (his Algorithm 2) turns `S_k` into `S_{k+1}` in `O(n)` time, reading column `k`;
Algorithms 3 and 4 report matches while sweeping over these states.
The update is inherently sequential: the state after column `k` is needed for column `k+1`.

## Idea

`fillpar` splits the columns into windows (*blocks*) of `W = 64` sites, so that the genotypes of a block are one 64-bit word (a *key*) per haplotype.
It separates two kinds of work:

* **the chain**: computes the state at every block boundary (the *seed* of the block). Sequential, but one step per block;
* **the fill**: from the seed of a block, computes the states of its 64 columns and answers the match queries column by column. A fill needs only its own seed, so different blocks are filled by different threads, in any order.

## The chain step

The chain step jumps from the seed `(a, d)` at the start of a block to the next seed `(a', d')` with one sort instead of 64 column updates.

* `a'` is the stable sort of `a` by key (the keys compare the block's columns, the last column most significant; ties keep the order of `a`).
* For two haplotypes that are neighbors in `a'`: if their keys differ, they differ at the most significant bit where the keys differ, which gives their divergence directly (a count-leading-zeros instruction). If their keys are equal, they agree on the whole block, so the divergence is the maximum of the old `d` between their positions in `a` (the *inherited divergence*).
* The implementation finds the previous haplotype with the same key with a hash table, computes the range maxima by a direct scan or, for long ranges, with a sparse table over block maxima, sorts the distinct keys, and then sorts `a` by key rank.

The step is `fpc_step` in `fp-pbwt.c`.

## The fill

The fill runs Durbin's update column by column on a private copy of the seed, with two shortcuts that do not change the arrays:

* a column where all haplotypes carry the same allele changes nothing except `d[0]`;
* in other columns, adjacent rows carrying the same allele stay adjacent: each such run is moved with one memory copy and only the first row of the run needs a new divergence value.

Runs are long on real panels because haplotypes adjacent in `a` share long suffixes and tend to agree at the next site.
The match kernels (Algorithms 3 and 4, and their query versions) run inside the fill, per column, and write their text into one output slot per block.

## Scheduling

`P` threads share the work without barriers. Thread 0 maps the BCF file, finds the BGZF blocks and frames 64 records per window; thread 1 runs the chain; every thread, when idle, inflates BGZF blocks, packs genotypes into keys, or fills a block whose seed is ready. Blocks are written in order, and at most `P + 4` windows are in flight, so the memory does not depend on the number of sites. With `--htslib-read`, htslib reads the file (with its own decompression threads, `-@`) instead of the team.

## Correctness and cost

Every seed equals the state reached by 64 sequential updates, by induction over the blocks; the fill is the sequential update; blocks are written in order, so the output is identical to the sequential one (`linear`) at every thread count.
A build with `-DFILLPAR_CHECK` asserts that the last state of each block equals the next seed.
The fill costs `O(n)` per column as the sequential construction; a chain step costs `O(n W + u log u)` in the worst case for `u` distinct keys, and much less on real panels where windows have few distinct keys.
With `P` threads the time per window is about `max(C, F / P)`, where `C` is the cost of one chain step and `F` the cost of all other work on the window (reading included): the chain bounds the scaling once `P` exceeds `F / C`.
Memory is `O(n P)`.
