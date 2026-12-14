#!/usr/bin/env python3
"""summarize.py -- raw runs (runs.tsv of run_cells.sh) -> cell summary and the tables behind the figures.

usage: summarize.py RUNS_DIR [--out DIR]       (RUNS_DIR holds runs.tsv; default output: RUNS_DIR/summary)

Writes into the output directory
  cell_summary.csv                      one row per cell: median / min / max wall time of the timed reps, peak RSS (max over reps), records
  not_ok.csv                            every run that is not OK (timeouts, out-of-memory, failures: they are results)
  <family>/plot_data_external.csv       external SMEMs, bars "query only" (q) and "preprocessing + query" (iq) per tool, fastest thread count
  <family>/plot_data_scaling.csv        thread scaling of the query phase (external at the largest Q, internal set-maximal)
  <family>/plot_data_internal_grouped.csv   internal matches (set-maximal and long), fastest thread count per tool
  <family>/plot_data_external_long_grouped.csv   external long matches, fp-pbwt vs Syllable-PBWT
with family = 1kg (a chr column, one block per chromosome), or 150k (the 150k panel), or the dataset name (simulated datasets).
Conventions (as in the manuscript): time = median of the timed repetitions, error bar = min-max of the query repetitions,
peak RSS = max over the repetitions; a "preprocessing + query" bar adds the one-off index build (and, for Durbin's pbwt, the conversion
of the queries to .pbwt) to the query phase and takes the larger peak memory of the phases; the BCF-to-VCF conversions of
Syllable-PBWT are not included.  Standard library only.
"""
import argparse
import csv
import os
import statistics
import sys
from collections import defaultdict

GB = 1048576.0
FP = "fp-pbwt"
DUR1 = "Durbin pbwt (single thread)"
SYL_Q, SYL_IQ = "Syllable - query only", "Syllable - index + query"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load(runs_dir):
    with open(os.path.join(runs_dir, "runs.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cells(rows):
    """id -> dict(meta, reps=[ok rows], count=row or None, bad=[non-ok rows])"""
    c = {}
    for r in rows:
        k = r["id"]
        d = c.setdefault(k, dict(meta=r, reps=[], count=None, bad=[]))
        rep = r["rep"]
        if rep == "c":
            if r["status"] == "OK":
                d["count"] = r
        elif r["status"] == "OK":
            d["reps"].append(r)
        else:
            d["bad"].append(r)
    return c


def stat(d):
    """(median wall, min, max, rss GB) of the timed reps of a cell, or None"""
    w = [num(r["wall"]) for r in d["reps"] if num(r["wall"]) is not None]
    if not w:
        return None
    rss = [num(r["rss_kb"]) for r in d["reps"] if num(r["rss_kb"]) is not None]
    return statistics.median(w), min(w), max(w), (max(rss) / GB if rss else float("nan"))


def r3(x, n=3):
    return "" if x is None else round(x, n)


def write(path, hdr, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(hdr)
        w.writerows(rows)


def family(ds):
    return "1kg" if ds.startswith("kg") else ("150k" if ds == "p150k" else ds)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs")
    ap.add_argument("--out")
    a = ap.parse_args()
    out = a.out or os.path.join(a.runs, "summary")
    rows = load(a.runs)
    C = cells(rows)

    # ---- cell summary and non-OK runs -------------------------------------------------------------------------------
    cs, bad = [], []
    for k, d in C.items():
        m, st = d["meta"], stat(d)
        cnt = d["count"]
        cs.append([k, m["dataset"], m["experiment"], m["tool"], m["mode"], m["phase"], m["setting"], m["q"], m["P"], len(d["reps"]),
                   r3(st[0]) if st else "", r3(st[1]) if st else "", r3(st[2]) if st else "", r3(st[3], 4) if st else "",
                   cnt["records"] if cnt else "", cnt["sumlen"] if cnt else ""])
        for r in d["bad"]:
            bad.append([r["key"], r["status"], r["exit"], r["wall"], r["rss_kb"], r["timeout_s"]])
    write(os.path.join(out, "cell_summary.csv"),
          ["id", "dataset", "experiment", "tool", "mode", "phase", "setting", "q", "P", "n_ok", "wall_median_s", "wall_min_s",
           "wall_max_s", "rss_max_gb", "records", "sumlen"], cs)
    write(os.path.join(out, "not_ok.csv"), ["key", "status", "exit", "wall_s", "rss_kb", "timeout_s"], bad)

    # ---- index the cells ----------------------------------------------------------------------------------------------
    by = defaultdict(list)    # (dataset, experiment, tool, phase, setting, q) -> [(P, id)]
    for k, d in C.items():
        m = d["meta"]
        by[(m["dataset"], m["experiment"], m["tool"], m["phase"], m["setting"], m["q"])].append((int(m["P"]), k))

    def get(ds, ex, tool, phase, setting, q):
        return sorted(by.get((ds, ex, tool, phase, setting, str(q)), []))

    def best(ds, ex, tool, phase, setting, q):
        """fastest cell over the thread grid -> (P, stat) or None"""
        c = [(P, stat(C[k])) for P, k in get(ds, ex, tool, phase, setting, q)]
        c = [x for x in c if x[1]]
        return min(c, key=lambda x: x[1][0]) if c else None

    def one(ds, ex, tool, phase, setting, q):
        c = get(ds, ex, tool, phase, setting, q)
        return stat(C[c[0][1]]) if c and stat(C[c[0][1]]) else None

    datasets = sorted({m["dataset"] for m in (d["meta"] for d in C.values())})
    fam = defaultdict(list)
    for ds in datasets:
        fam[family(ds)].append(ds)

    for fname, dss in fam.items():
        chrcol = fname == "1kg"
        ext, scl, intg, xlg = [], [], [], []
        for ds in dss:
            pre = [ds[2:]] if chrcol else []
            qs = sorted({int(k[5]) for k in by if k[0] == ds and k[1] == "E1" and k[5] != "-"})
            for q in qs:
                f = best(ds, "E1", "fp-pbwt", "query", "S", q)
                if f:
                    ext.append(pre + [q, FP, "q", f[0], r3(f[1][0], 2), "Query=%.1f" % f[1][0], r3(f[1][3], 4), 0, 0, r3(f[1][0], 2),
                                      r3(f[1][1], 2), r3(f[1][2], 2)])
                for tool, phase, label in (("pbwt", "match", "Durbin"), ("mupbwt", "query", "muPBWT")):
                    b = best(ds, "E1", tool, phase, "S", q) if tool != "pbwt" else None
                    if tool == "pbwt":
                        s = one(ds, "E1", "pbwt", "match", "S", q)
                        b = (1, s) if s else None
                    if not b:
                        continue
                    P, s = b
                    ext.append(pre + [q, label, "q", P, r3(s[0], 2), "Query=%.1f" % s[0], r3(s[3], 4), 0, 0, r3(s[0], 2), r3(s[1], 2), r3(s[2], 2)])
                    ix = one(ds, "E3", tool, "index", "-", "-")
                    cv = one(ds, "E3", "pbwt", "conv", "-", q) if tool == "pbwt" else (0, 0, 0, 0)
                    if ix and cv:
                        tot = ix[0] + cv[0] + s[0]
                        seg = "Index=%.1f;" % ix[0] + ("Query conv.=%.1f;" % cv[0] if tool == "pbwt" else "") + "Query=%.1f" % s[0]
                        ext.append(pre + [q, label, "iq", P, r3(tot, 2), seg, r3(max(ix[3], s[3], cv[3] if tool == "pbwt" else 0), 4),
                                          r3(ix[0], 2), r3(cv[0], 2), r3(s[0], 2), r3(s[1], 2), r3(s[2], 2)])
            # thread scaling: external at the largest Q and internal set-maximal
            if qs:
                for tool, phase, label in (("fp-pbwt", "query", FP), ("mupbwt", "query", "muPBWT")):
                    for P, k in get(ds, "E1", tool, phase, "S", qs[-1]):
                        s = stat(C[k])
                        if s:
                            scl.append(pre + ["external", label, P, r3(s[0], 2), r3(s[1], 2), r3(s[2], 2), r3(s[3], 4), qs[-1]])
            for tool, label in (("fp-pbwt", FP), ("parallel_pbwt", "parallel_pbwt")):
                for P, k in get(ds, "E4", tool, "internal", "S", "-"):
                    s = stat(C[k])
                    if s:
                        scl.append(pre + ["internal", label, P, r3(s[0], 2), r3(s[1], 2), r3(s[2], 2), r3(s[3], 4), ""])
            # internal matches, grouped by setting
            sets = sorted({k[4] for k in by if k[0] == ds and k[3] == "internal"}, key=lambda s: (s != "S", int(s[1:]) if s != "S" else 0))
            for st in sets:
                ex = "E4" if st == "S" else "E5"
                for tool, label in (("fp-pbwt", FP), ("parallel_pbwt", "parallel_pbwt")):
                    b = best(ds, ex, tool, "internal", st, "-")
                    if b:
                        intg.append(pre + [st, label, b[0], r3(b[1][0], 2), r3(b[1][1], 2), r3(b[1][2], 2), r3(b[1][3], 4)])
                s = one(ds, ex, "pbwt", "internal", st, "-")
                if s:
                    intg.append(pre + [st, DUR1, 1, r3(s[0], 2), r3(s[1], 2), r3(s[2], 2), r3(s[3], 4)])
            # external long matches
            ls = sorted({int(k[4][1:]) for k in by if k[0] == ds and k[1] == "XL"})
            for q in qs:
                for L in ls:
                    f = best(ds, "XL", "fp-pbwt", "query", "L%d" % L, q)
                    if f:
                        xlg.append(pre + [q, L, FP, f[0], 0.0, r3(f[1][0], 2), r3(f[1][0], 2), r3(f[1][1], 2), r3(f[1][2], 2), r3(f[1][3], 4)])
                    s = one(ds, "XL", "syllable", "query", "L%d" % L, q)
                    ix = one(ds, "E3", "syllable", "index", "-", "-")
                    if s and ix:
                        xlg.append(pre + [q, L, SYL_Q, 1, 0.0, r3(s[0], 2), r3(s[0], 2), r3(s[1], 2), r3(s[2], 2), r3(s[3], 4)])
                        xlg.append(pre + [q, L, SYL_IQ, 1, r3(ix[0], 2), r3(s[0], 2), r3(ix[0] + s[0], 2), r3(s[1], 2), r3(s[2], 2),
                                          r3(max(s[3], ix[3]), 4)])
        c0 = ["chr"] if chrcol else []
        d = os.path.join(out, fname)
        write(os.path.join(d, "plot_data_external.csv"),
              c0 + ["Q", "tool", "bar", "P", "total_s", "segments", "peak_rss_GB", "index_s", "conv_s", "query_s", "query_min_s", "query_max_s"], ext)
        write(os.path.join(d, "plot_data_scaling.csv"), c0 + ["kind", "tool", "P", "wall_s", "wall_min_s", "wall_max_s", "peak_rss_GB", "Q"], scl)
        write(os.path.join(d, "plot_data_internal_grouped.csv"), c0 + ["setting", "tool", "P", "wall_s", "wall_min_s", "wall_max_s", "peak_rss_GB"], intg)
        write(os.path.join(d, "plot_data_external_long_grouped.csv"),
              c0 + ["Q", "L", "tool", "P", "index_s", "query_s", "total_s", "query_min_s", "query_max_s", "peak_rss_GB"], xlg)
    print("summary written to %s (%d cells, %d runs not OK)" % (out, len(cs), len(bad)))


if __name__ == "__main__":
    sys.exit(main())
