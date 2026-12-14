#!/usr/bin/env python3
"""Fixture writer for external SMEMs (-q): a panel VCF and a query VCF with identical sites,
plus the same rows merged into one VCF (panel samples first, then the query samples).

usage: gen_smem.py MP Q N SEED KIND OUTDIR      (MP, Q = haplotypes; odd values are rounded up to even,
                                                 diploid VCF; MP >= 2, Q >= 1)
writes OUTDIR/{panel,query,merged}.vcf

KIND:
  mosaic    panel and queries are mosaics of the same founders (gen_vcf.make_panel)
  lowdiv    only 3 distinct haplotypes + rare mutations (huge ties)
  copies    queries are exact copies of random panel haplotypes (a few get 1-2 mutations)
  identical every query is the same haplotype (long runs of identical queries in the sort order)
  novel     at ~20% of sites the panel is all-0 and queries carry 1s (alleles absent from the panel)
  random    iid bits (short matches)
"""
import os
import sys
import numpy as np
from gen_vcf import make_panel


def even(x):
    return x + (x & 1)


def make_fixture(Mp, Q, N, seed, kind):
    Mp, Q = even(Mp), even(Q)
    rng = np.random.default_rng(seed * 7919 + 13)
    if kind in ("mosaic", "copies", "identical", "novel"):
        H = make_panel(Mp + Q, N, seed)
        P, X = H[:Mp].copy(), H[Mp:].copy()
    elif kind == "lowdiv":
        base = (rng.random((3, N)) < 0.4).astype(np.uint8)
        H = base[rng.integers(0, 3, Mp + Q)]
        H = H ^ (rng.random(H.shape) < 0.002).astype(np.uint8)
        P, X = H[:Mp].copy(), H[Mp:].copy()
    elif kind == "random":
        H = (rng.random((Mp + Q, N)) < 0.5).astype(np.uint8)
        P, X = H[:Mp].copy(), H[Mp:].copy()
    else:
        raise SystemExit("unknown KIND " + kind)
    if kind == "copies":
        src = rng.integers(0, Mp, Q)
        X = P[src].copy()
        for q in range(Q):
            if q % 3 == 0:  # every third copy gets 1-2 point mutations
                for _ in range(int(rng.integers(1, 3))):
                    X[q, int(rng.integers(0, N))] ^= 1
    elif kind == "identical":
        X[:] = X[0]
    elif kind == "novel":
        sites = rng.random(N) < 0.2
        P[:, sites] = 0
        X[:, sites] = (rng.random((Q, int(sites.sum()))) < 0.5).astype(np.uint8)
    return P, X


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
    Mp, Q, N, seed, kind, out = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]),
                                 int(sys.argv[4]), sys.argv[5], sys.argv[6])
    assert Mp >= 2 and Q >= 1 and N >= 1
    P, X = make_fixture(Mp, Q, N, seed, kind)
    os.makedirs(out, exist_ok=True)
    for name, H in (("panel", P), ("query", X), ("merged", np.vstack([P, X]))):
        with open(os.path.join(out, name + ".vcf"), "w") as f:
            write_vcf(H, f)
