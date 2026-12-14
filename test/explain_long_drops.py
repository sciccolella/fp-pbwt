#!/usr/bin/env python3
"""Explain what Durbin's `pbwt -longWithin L` (unmodified upstream build) drops relative to the brute-force definition.

usage: explain_long_drops.py FILE.vcf L REF_OUTPUT [pbwt|pp]    (pp = parallel_pbwt, concatenated OUT files)
Optional analysis of the output of the reference tools (see cmp_refs.sh); not part of `make test`.

Hypothesis (from reading matchLongWithin2 in pbwtMatch.c):
  (a) end-of-panel: a match reaching column N never differs at a column, so it is never reported -- except
      by accident: at k = N the cursor cannot read another column, so u->y keeps column N-1 in the
      a_{N-1} order and the loop compares those *stale* y values at positions of a_N; a pair is then
      reported iff it is not in the last block and the stale y differ;
  (b) last block: at step k the block [i0, M-1] after the last position with len < L is never flushed,
      so a match whose pair lies in that block (all adjacent len >= L from min(posA,posB)+1 to M-1)
      is never reported.
parallel_pbwt (pp) has the same unflushed last block; its k = N special case passes the real column N-1,
so the "stale" y is column N-1 of the haplotype at each sorted position of a_N (no staleness).
The script checks  brute \\ ref == {records satisfying (a) or (b)}  exactly, and ref subset of brute.
"""
import sys
import numpy as np
from panel_io import read_vcf
from brute_matches import long_matches
from cmp_matches import load


def main():
    vcf, L, refp = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    tool = sys.argv[4] if len(sys.argv) > 4 else 'pbwt'
    H = read_vcf(vcf)
    M, N = H.shape
    brute = {}
    for a, b, s, e in long_matches(H, L):
        brute[(a, b, s, e)] = brute.get((a, b, s, e), 0) + 1
    ref = load(refp, True)
    # state before each column e: a_e and adjacent common-suffix lengths len(i) for i in [1, M-1]
    a = np.arange(M)
    suf = np.zeros((M, M), dtype=np.int64)  # not used for big M; adjacency computed incrementally
    run = np.zeros(M, dtype=np.int64)       # run[h]: not needed; use direct lcp below
    lastblock = {}                           # e -> (pos array, suffix-min array)
    cur = a.copy()
    prev_cur = cur.copy()
    stale = None
    d = np.zeros(M, dtype=np.int64)         # len(i) between cur[i-1], cur[i] at the current step
    for e in range(N + 1):
        # suffix minimum of len over (p, M-1], for p in 0..M-1  (inf for p = M-1)
        smin = np.full(M, 1 << 40, dtype=np.int64)
        for p in range(M - 2, -1, -1):
            smin[p] = min(smin[p + 1], d[p + 1])
        pos = np.empty(M, dtype=np.int64)
        pos[cur] = np.arange(M)
        lastblock[e] = (pos, smin)
        if e == N:
            stale = H[prev_cur, N - 1]   # column N-1 alleles in the a_{N-1} order
        if e == N - 1:
            prev_cur = cur.copy()
        if e == N:
            break
        # advance: stable partition by allele at column e; len update (L-form)
        y = H[cur, e]
        nd = np.zeros(M, dtype=np.int64)
        order = np.concatenate([np.nonzero(y == 0)[0], np.nonzero(y == 1)[0]])
        newcur = cur[order]
        # len between consecutive members of the same allele class: min of old lens in between + 1
        # compute by direct comparison of prefix-reversed strings (M, N small in tests)
        for i in range(1, M):
            h1, h2 = newcur[i - 1], newcur[i]
            if H[h1, e] != H[h2, e]:
                nd[i] = 0
            else:
                l = 0
                c = e
                while c >= 0 and H[h1, c] == H[h2, c]:
                    l += 1
                    c -= 1
                nd[i] = l
        cur, d = newcur, nd
    stale_at_N = stale
    if tool == 'pp':   # real column N-1 alleles at the sorted positions of a_N
        stale_at_N = np.empty(M, dtype=np.int64)
        stale_at_N[lastblock[N][0][np.arange(M)]] = H[np.arange(M), N - 1]
    cls_end = cls_last = cls_both = 0
    expected_missing = set()
    for (A, B, s, e) in brute:
        pos, smin = lastblock[e]
        inlast = smin[min(pos[A], pos[B])] >= L
        if e == N:
            # reported only if outside the last block and the stale y at the two positions differ
            if inlast or stale_at_N[pos[A]] == stale_at_N[pos[B]]:
                expected_missing.add((A, B, s, e)); cls_end += 1
            continue
        if inlast:
            expected_missing.add((A, B, s, e)); cls_last += 1
    missing = set(brute) - set(ref)
    extra = set(ref) - set(brute)
    ok = (missing == expected_missing) and not extra and all(ref[k] == 1 for k in ref)
    print("M=%d N=%d L=%d: brute=%d ref=%d missing=%d (end-of-panel=%d, last-block=%d) extra=%d  -> %s" % (
        M, N, L, sum(brute.values()), sum(ref.values()), len(missing), cls_end, cls_last, len(extra),
        "EXPLAINED" if ok else "NOT EXPLAINED"))
    if not ok:
        unexp = sorted(missing - expected_missing)[:5]
        notmiss = sorted(expected_missing - missing)[:5]
        print("  missing but not explained:", unexp)
        print("  explained but present in ref:", notmiss)
    sys.exit(0 if ok else 1)


main()
