#!/usr/bin/env python3
"""Compare two MATCH files as multisets.  usage: cmp_matches.py long|setmax A B [-v]
long: pairs normalized to unordered (min,max).  setmax: ordered pairs kept.
Lines not starting with MATCH are ignored.  Exit 0 iff equal.
"""
import sys
from collections import Counter


def load(path, norm):
    c = Counter()
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t or t[0] != "MATCH":
                continue
            a, b, s, e = int(t[1]), int(t[2]), int(t[3]), int(t[4])
            if norm and a > b:
                a, b = b, a
            c[(a, b, s, e)] += 1
    return c


if __name__ == "__main__":
    kind, pa, pb = sys.argv[1], sys.argv[2], sys.argv[3]
    A, B = load(pa, kind == "long"), load(pb, kind == "long")
    if A == B:
        print("EQUAL %d records" % sum(A.values()))
        sys.exit(0)
    print("DIFFER: %s has %d, %s has %d" % (pa, sum(A.values()), pb, sum(B.values())))
    for name, X, Y in (("only in " + pa, A, B), ("only in " + pb, B, A)):
        d = list((X - Y).items())
        print("  %s: %d distinct" % (name, len(d)))
        for k, v in sorted(d)[:8]:
            print("    ", k, "x%d" % v)
    sys.exit(1)
