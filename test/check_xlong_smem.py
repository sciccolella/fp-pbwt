#!/usr/bin/env python3
"""L = 1 consistency check between `-q -S` (external set-maximal matches) and `-q -L 1` (all external maximal matches).

usage: check_xlong_smem.py SMEM_TEXT LONG1_TEXT       (outputs of the tool for the same panel and query)
Exit 0 iff both hold:
  (a) containment: every SMEM record (q, h, s, e) is, exactly, a record of the L = 1 output (same q, h, s, e).
      Reason: an SMEM (q, h, s, e) is a match that no longer match of q contains, so it is left- and right-
      maximal for the pair (q, h), and e - s >= 1.
  (b) characterization (stronger than the containment in (a)): the SMEM set equals the set of L = 1 records
      whose interval [s, e) is not strictly contained in the interval of another L = 1 record of the same q
      (any panel haplotype).  Records with identical interval and different h all survive.
Prints the counts.  Records are compared as multisets.
"""
import sys
from collections import Counter, defaultdict


def load(path):
    c = Counter()
    for line in open(path):
        t = line.split()
        if t and t[0] == "MATCH":
            c[(int(t[1]), int(t[2]), int(t[3]), int(t[4]))] += 1
    return c


def interval_maximal(recs):
    """Subset of L = 1 records whose interval is not strictly inside another interval of the same q."""
    byq = defaultdict(list)
    for (q, h, s, e), n in recs.items():
        byq[q].append((s, e, h, n))
    keep = Counter()
    for q, lst in byq.items():
        lst.sort(key=lambda r: (r[0], -r[1]))
        prev_max_e = -1          # max e over records with a strictly smaller s
        i = 0
        while i < len(lst):
            j = i
            while j < len(lst) and lst[j][0] == lst[i][0]:
                j += 1
            gmax = lst[i][1]     # largest e at this s (sorted by -e)
            for s, e, h, n in lst[i:j]:
                if prev_max_e < e and e == gmax:
                    keep[(q, h, s, e)] += n
            prev_max_e = max(prev_max_e, gmax)
            i = j
    return keep


if __name__ == "__main__":
    S, L1 = load(sys.argv[1]), load(sys.argv[2])
    ok = True
    miss = S - L1
    if miss:
        ok = False
        print("FAIL (a): %d SMEM records not in the L=1 output, e.g. %s" % (len(miss), sorted(miss)[:5]))
    M = interval_maximal(L1)
    if M != S:
        ok = False
        print("FAIL (b): SMEM set != interval-maximal L=1 records: only SMEM %s, only maximal %s"
              % (sorted((S - M).items())[:5], sorted((M - S).items())[:5]))
    print("%s smem=%d long1=%d interval_maximal=%d" % ("OK" if ok else "FAIL", sum(S.values()), sum(L1.values()),
                                                       sum(M.values())))
    sys.exit(0 if ok else 1)
