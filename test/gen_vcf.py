#!/usr/bin/env python3
"""Synthetic phased diploid biallelic VCF: mosaics of a few founder haplotypes + random mutations.

usage: gen_vcf.py M N SEED [out.vcf]    (M haplotypes, must be even; N sites)
Long and tied matches arise because haplotypes copy founders in long segments.
"""
import sys
import numpy as np


def make_panel(M, N, seed):
    rng = np.random.default_rng(seed)
    nf = max(2, min(6, M // 2))
    founders = (rng.random((nf, N)) < 0.3).astype(np.uint8)
    H = np.empty((M, N), dtype=np.uint8)
    for h in range(M):
        pos = 0
        while pos < N:
            seg = int(rng.integers(1, max(2, N // 2) + 1))
            H[h, pos:pos + seg] = founders[rng.integers(nf), pos:pos + seg]
            pos += seg
    mut = rng.random((M, N)) < 0.01
    H ^= mut.astype(np.uint8)
    return H


def write_vcf(H, f):
    M, N = H.shape
    ns = M // 2
    f.write("##fileformat=VCFv4.2\n##contig=<ID=1>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join("S%d" % i for i in range(ns)) + "\n")
    for k in range(N):
        gts = "\t".join("%d|%d" % (H[2 * s, k], H[2 * s + 1, k]) for s in range(ns))
        f.write("1\t%d\t.\tA\tC\t.\t.\t.\tGT\t%s\n" % (k + 1, gts))


if __name__ == "__main__":
    M, N, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    assert M % 2 == 0
    H = make_panel(M, N, seed)
    if len(sys.argv) > 4:
        with open(sys.argv[4], "w") as f:
            write_vcf(H, f)
    else:
        write_vcf(H, sys.stdout)
