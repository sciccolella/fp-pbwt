#!/usr/bin/env python3
"""Fixture writer for external L-long matches (-q -L): panel.vcf and query.vcf with identical sites
(plus panel.bcf / query.bcf with --bcf, through bcftools; BCFTOOLS=path overrides the program name).

usage: gen_xlong.py MP Q N SEED KIND OUTDIR [--bcf]   (MP, Q haplotypes, odd values rounded up to even; MP >= 2, Q >= 1)

KIND: the gen_smem.py kinds (mosaic lowdiv copies identical novel random) plus
  allequal  every panel row is the same haplotype; queries: same row, its complement (no match anywhere),
            or the same row with 1-3 flips
  allzero   panel all 0; queries all 0 (match [0, N) with every panel row), all 1 (none) or all 0 with one 1
  exact     every query is an exact copy of a random panel row (full-length match [0, N) with that row)
  edges     every query copies a panel row and flips one site from {0, 1, N-2, N-1, N/2} (matches that touch
            site 0 / site N and matches that start at 1 / end at N-1); every fourth query is an exact copy
"""
import os
import subprocess
import sys
import numpy as np
from gen_smem import make_fixture as smem_fixture, write_vcf, even
from gen_vcf import make_panel

KINDS = ["mosaic", "lowdiv", "copies", "identical", "novel", "random", "allequal", "allzero", "exact", "edges"]


def make_xfixture(Mp, Q, N, seed, kind):
    Mp, Q = even(Mp), even(Q)
    if kind in ("mosaic", "lowdiv", "copies", "identical", "novel", "random"):
        return smem_fixture(Mp, Q, N, seed, kind)
    rng = np.random.default_rng(seed * 104729 + 7)
    if kind == "allequal":
        row = (rng.random(N) < 0.5).astype(np.uint8)
        P = np.tile(row, (Mp, 1))
        X = np.tile(row, (Q, 1))
        for q in range(Q):
            if q % 3 == 1:
                X[q] ^= 1
            elif q % 3 == 2:
                for _ in range(int(rng.integers(1, 4))):
                    X[q, int(rng.integers(0, N))] ^= 1
        return P, X
    if kind == "allzero":
        P = np.zeros((Mp, N), dtype=np.uint8)
        X = np.zeros((Q, N), dtype=np.uint8)
        for q in range(Q):
            if q % 3 == 1:
                X[q] = 1
            elif q % 3 == 2:
                X[q, int(rng.integers(0, N))] = 1
        return P, X
    H = make_panel(Mp + Q, N, seed)
    P = H[:Mp].copy()
    src = rng.integers(0, Mp, Q)
    X = P[src].copy()
    if kind == "exact":
        return P, X
    if kind == "edges":
        for q in range(Q):
            if q % 4 == 3:
                continue
            X[q, int([0, 1, N - 2, N - 1, N // 2][int(rng.integers(0, 5))]) % N] ^= 1
        return P, X
    raise SystemExit("unknown KIND " + kind)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    Mp, Q, N, seed, kind, out = int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4], a[5]
    assert Mp >= 2 and Q >= 1 and N >= 1
    P, X = make_xfixture(Mp, Q, N, seed, kind)
    os.makedirs(out, exist_ok=True)
    for name, H in (("panel", P), ("query", X)):
        with open(os.path.join(out, name + ".vcf"), "w") as f:
            write_vcf(H, f)
        if "--bcf" in sys.argv:
            # bcftools uses its own HTSlib: hide the one in LD_LIBRARY_PATH (the one the tool under test is built with)
            env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}
            subprocess.check_call([os.environ.get("BCFTOOLS", "bcftools"), "view", "-Ob", "-o", os.path.join(out, name + ".bcf"),
                                   os.path.join(out, name + ".vcf")], env=env)
