"""Read a phased biallelic VCF (plain or via bcf converted by caller) into an M x N uint8 matrix."""
import numpy as np


def read_vcf(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")[9:]
            r = np.empty(2 * len(t), dtype=np.uint8)
            for s, g in enumerate(t):
                r[2 * s] = int(g[0])
                r[2 * s + 1] = int(g[2])
            rows.append(r)
    return np.array(rows, dtype=np.uint8).T.copy()  # M x N
