#!/usr/bin/env python3
"""Brute-force external set-maximal matches (query vs panel only), straight from the definition.

usage: brute_smem.py PANEL.vcf QUERY.vcf
Output: MATCH\tQ\tP\tstart\tend\tlen   (Q = haplotype index within the query file, P = panel haplotype,
end exclusive).  For a query x and an exclusive end e in 1..N let cs(x, y, e) be the common suffix length
of x[0..e) and y[0..e) and l(e) = max over panel y.  Report (x, y, e - l, e) for every panel y with
cs == l iff l > 0 and (e == N or no such y has y[e] == x[e]).  Independent of the PBWT.
"""
import sys
import numpy as np
from panel_io import read_vcf


def smem(P, X):
    Mp, N = P.shape
    Q = X.shape[0]
    out = []
    suf = np.zeros((Q, Mp), dtype=np.int64)
    for c in range(N):
        eq = X[:, c][:, None] == P[:, c][None, :]
        suf = np.where(eq, suf + 1, 0)
        e = c + 1
        best = suf.max(axis=1)
        for q in range(Q):
            b = int(best[q])
            if b <= 0:
                continue
            tied = np.nonzero(suf[q] == b)[0]
            if e < N and np.any(P[tied, e] == X[q, e]):
                continue
            for y in tied:
                out.append((q, int(y), e - b, e))
    return out


if __name__ == "__main__":
    P, X = read_vcf(sys.argv[1]), read_vcf(sys.argv[2])
    assert P.shape[1] == X.shape[1]
    for q, y, s, e in smem(P, X):
        print("MATCH\t%d\t%d\t%d\t%d\t%d" % (q, y, s, e, e - s))
