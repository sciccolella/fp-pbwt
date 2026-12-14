#!/usr/bin/env python3
"""Brute-force within-panel matches straight from the definitions (numpy).

usage: brute_matches.py FILE.vcf long L   |  FILE.vcf setmax
Output: MATCH\tA\tB\tstart\tend\tlen   (end exclusive; haplotype = 2*sample+allele)

long   : every unordered pair (A<B), every maximal interval [s,e) of identical alleles with e-s >= L.
setmax : for each i and each end e in 1..N (match covers columns s..e-1), let best = max_j len_ij(e-1)
         where len_ij(c) = length of the common suffix of x_i[..c], x_j[..c].  If best > 0 and
         (e == N or no j tied at best has x_j[e] == x_i[e]) report (i, j, e-best, e) for all tied j.
"""
import sys
import numpy as np
from panel_io import read_vcf


def long_matches(H, L):
    M, N = H.shape
    out = []
    for a in range(M):
        for b in range(a + 1, M):
            eq = H[a] == H[b]
            s = None
            for k in range(N + 1):
                e = eq[k] if k < N else False
                if e and s is None:
                    s = k
                elif not e and s is not None:
                    if k - s >= L:
                        out.append((a, b, s, k))
                    s = None
    return out


def setmax_matches(H):
    M, N = H.shape
    out = []
    # suf[i, j] = common suffix length of x_i[..c], x_j[..c], updated per column
    suf = np.zeros((M, M), dtype=np.int64)
    for c in range(N):
        eq = H[:, c][:, None] == H[:, c][None, :]
        suf = np.where(eq, suf + 1, 0)
        e = c + 1
        np.fill_diagonal(suf, -1)
        for i in range(M):
            best = suf[i].max()
            if best <= 0:
                continue
            tied = np.nonzero(suf[i] == best)[0]
            if e < N and np.any(H[tied, e] == H[i, e]):
                continue
            for j in tied:
                out.append((i, int(j), e - int(best), e))
    return out


if __name__ == "__main__":
    H = read_vcf(sys.argv[1])
    if sys.argv[2] == "long":
        recs = long_matches(H, int(sys.argv[3]))
    else:
        recs = setmax_matches(H)
    for a, b, s, e in recs:
        print("MATCH\t%d\t%d\t%d\t%d\t%d" % (a, b, s, e, e - s))
