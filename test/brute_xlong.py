#!/usr/bin/env python3
"""Brute-force external L-long matches (query x panel only), straight from the definition.

usage: brute_xlong.py PANEL QUERY L [OUTPREFIX]
       PANEL, QUERY: phased diploid biallelic VCF (plain text) or BCF (read through `bcftools view`),
                     identical sites.  L: one length, or a comma list "1,5,30" (then OUTPREFIX is required
                     and OUTPREFIX.L<L> is written for each L).
Output: MATCH\tq\th\tstart\tend\tlen  (q = haplotype index within the query file, h = panel haplotype,
end exclusive), one line per (q, h, s, e), sorted as plain strings (== `LC_ALL=C sort`).

Definition: for a query haplotype q and a panel haplotype h, every interval [s, e) with q[s..e) == h[s..e),
(s == 0 or q[s-1] != h[s-1]), (e == N or q[e] != h[e]) and e - s >= L is reported once.  Query-query and
panel-panel pairs never appear.  The scan is a plain per-pair run-length loop (no PBWT, no numpy tricks), so
it shares no code with the tool under test.
"""
import os
import subprocess
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"  # no BLAS thread pool per process


def read_haps(path):
    """Return a list of haplotypes (lists of 0/1 ints) read from a VCF/BCF, hap index = 2*sample + allele."""
    if path.endswith(".bcf") or path.endswith(".vcf.gz"):
        env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}  # bcftools uses its own HTSlib
        f = subprocess.Popen([os.environ.get("BCFTOOLS", "bcftools"), "view", "-H", path], stdout=subprocess.PIPE, text=True, env=env).stdout
    else:
        f = open(path)
    cols = None
    for line in f:
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")[9:]
        if cols is None:
            cols = [[] for _ in range(2 * len(t))]
        for s, g in enumerate(t):
            assert len(g) == 3 and g[1] == "|", "not a phased diploid GT: %r" % g
            cols[2 * s].append(int(g[0]))
            cols[2 * s + 1].append(int(g[2]))
    f.close()
    return cols if cols is not None else []


def maximal_runs(P, X):
    """All maximal equal runs of every (q, h) pair: list of (q, h, s, e), e - s >= 1."""
    N = len(P[0]) if P else 0
    out = []
    for q, x in enumerate(X):
        assert len(x) == N
        for h, y in enumerate(P):
            s = None
            for k in range(N):
                if x[k] == y[k]:
                    if s is None:
                        s = k
                elif s is not None:
                    out.append((q, h, s, k))
                    s = None
            if s is not None:
                out.append((q, h, s, N))
    return out


def xlong(P, X, L, runs=None):
    runs = maximal_runs(P, X) if runs is None else runs
    return [r for r in runs if r[3] - r[2] >= L]


def lines(recs):
    return sorted("MATCH\t%d\t%d\t%d\t%d\t%d\n" % (q, h, s, e, e - s) for q, h, s, e in recs)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    P, X = read_haps(sys.argv[1]), read_haps(sys.argv[2])
    assert P and X and len(P[0]) == len(X[0]), "panel/query site counts differ"
    Ls = [int(v) for v in sys.argv[3].split(",")]
    runs = maximal_runs(P, X)
    if len(Ls) == 1 and len(sys.argv) < 5:
        sys.stdout.write("".join(lines(xlong(P, X, Ls[0], runs))))
    else:
        assert len(sys.argv) >= 5, "a comma list of L needs OUTPREFIX"
        for L in Ls:
            with open("%s.L%d" % (sys.argv[4], L), "w") as f:
                f.write("".join(lines(xlong(P, X, L, runs))))
