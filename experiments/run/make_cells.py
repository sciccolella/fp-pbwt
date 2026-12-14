#!/usr/bin/env python3
"""make_cells.py -- generate the cell tables (cells/<profile>.tsv) that run_cells.sh executes.

usage: make_cells.py [--profile NAME ...] [--outdir DIR]       (no --profile: every profile)

A cell is one command line (one tool, one setting, one thread count) that the driver runs once for the count pass and REPS times
for the timings.  The tables are generated, never edited by hand.  Columns:
  id          dataset.experiment.tool.variant
  dataset     sim-smoke | sim-small | kg<chr> | p150k
  experiment  E1 external SMEMs (-q, set-maximal) | E3 preprocessing (indexes, conversions) | E4 internal set-maximal |
              E5 internal long matches (-L) | XL external long matches (-q -L)
              (the thread-scaling figures are E1 / E4 over the thread grid; there is no separate scaling cell)
  tool, mode  fp-pbwt (mode fillpar) | pbwt | mupbwt | parallel_pbwt | syllable
  phase       query | internal | index | conv | qconv | match;   setting S | L<n> | -;   q = number of query haplotypes or -
  P           total number of threads of the tool
  reps        timed repetitions (1 for index / conversion cells), count_pass 1 = the count pass is run for this cell
  timeout_s   per-run timeout (scaled by FP_TIMEOUT_SCALE)
  panel, qfile  input files, relative to $FP_DATA ("150k/..." may be redirected with FP_PANEL_DIR)
  depends     cells whose product this cell reads (';'-separated);  product = file written by an index / conversion cell
  sink        stdout | ofile (muPBWT -o) | oprefix (parallel_pbwt -o) | index (the cell writes its product)
  counter     wc | xlsum (count pass)
  refkey      cells of the same refkey must report the same number of records;  refdef 1 = this cell defines the reference
"""
import argparse
import csv
import os
import sys

HDR = ["id", "dataset", "experiment", "tool", "mode", "phase", "setting", "q", "P", "reps", "count_pass", "timeout_s",
       "panel", "qfile", "depends", "product", "sink", "counter", "refkey", "refdef"]

# timeouts (seconds) by dataset class: a run that exceeds it is recorded as TIMEOUT
TO = {
    "tiny":  dict(fp=300, pbwt=300, mu=300, pp=300, syl=300, prep=300),
    "small": dict(fp=3600, pbwt=7200, mu=7200, pp=7200, syl=7200, prep=7200),
    "1kg":   dict(fp=3600, pbwt=14400, mu=14400, pp=14400, syl=14400, prep=14400),
    "150k":  dict(fp=7200, pbwt=14400, mu=28800, pp=14400, syl=28800, prep=43200),
}

PROFILES = {
    "smoke":      dict(datasets=[("sim-smoke", "tiny")], P=[1, 2], XLP=[1, 2], reps=1),
    "small":      dict(datasets=[("sim-small", "small")], P=[1, 2, 4, 8], XLP=[1, 8], reps=3),
    "small-kg":   dict(datasets=[("kg22", "1kg")], P=[1, 2, 4, 8], XLP=[1, 8], reps=3),
    "paper-kg":   dict(datasets=[("kg1", "1kg"), ("kg5", "1kg"), ("kg10", "1kg"), ("kg20", "1kg")], P=[1, 8, 16, 32], XLP=[1, 32], reps=3),
    "paper-150k": dict(datasets=[("p150k", "150k")], P=[1, 8, 16, 24, 32], XLP=[1, 8, 16, 24, 32], reps=3),
}
PROFILES["paper"] = dict(datasets=PROFILES["paper-kg"]["datasets"] + PROFILES["paper-150k"]["datasets"], P=None, XLP=None, reps=3)

# per dataset: query sizes, match lengths of the internal / external long-match experiments
DATASETS = {
    "sim-smoke": dict(Q=[10, 50], Lint=[20, 50], Lext=[300, 600]),
    "sim-small": dict(Q=[10, 100, 1000], Lint=[1000, 2000, 5000], Lext=[1000, 2000, 5000]),
    "kg22":      dict(Q=[10, 100, 1000], Lint=[1000, 5000, 20000], Lext=[1000, 5000, 20000]),
    "kg1":       dict(Q=[10, 100, 1000], Lint=[1000, 5000, 20000], Lext=[1000, 5000, 20000]),
    "kg5":       dict(Q=[10, 100, 1000], Lint=[1000, 5000, 20000], Lext=[1000, 5000, 20000]),
    "kg10":      dict(Q=[10, 100, 1000], Lint=[1000, 5000, 20000], Lext=[1000, 5000, 20000]),
    "kg20":      dict(Q=[10, 100, 1000], Lint=[1000, 5000, 20000], Lext=[1000, 5000, 20000]),
    "p150k":     dict(Q=[10, 1000, 10000, 50000], Lint=[5000, 10000, 50000], Lext=[5000, 10000, 50000]),
}


def files(ds):
    """(external panel, internal panel, query file template) relative to $FP_DATA"""
    if ds.startswith("sim-"):
        return ds + "/panel.bcf", ds + "/panel.bcf", ds + "/q%d.bcf"
    if ds.startswith("kg"):
        c = ds[2:]
        return "1000g/kg_panel_chr%s.bcf" % c, "1000g/chr%s.bcf" % c, "1000g/kg_q%%d_chr%s.bcf" % c
    return "150k/panel_150k.bcf", "150k/panel_150k.bcf", "150k/queries_150k_%d.bcf"


def cells_for(ds, klass, P, XLP, reps, refP):
    d = DATASETS[ds]
    t = TO[klass]
    xpanel, ipanel, qtpl = files(ds)
    rows = []

    def add(**k):
        r = dict(dataset=ds, mode="-", setting="-", q="-", P=1, reps=reps, count_pass=0, timeout_s=0, panel=xpanel, qfile="-",
                 depends="-", product="-", sink="stdout", counter="wc", refkey="-", refdef=0)
        r.update(k)
        rows.append(r)

    pmax = max(P)
    refX = XLP[1] if ds == "p150k" else XLP[0]
    # ---------------------------------------------------------------- E3: preprocessing
    add(id=f"{ds}.e3.pbwt.index", experiment="E3", tool="pbwt", phase="index", reps=1, timeout_s=t["prep"],
        product=f"{ds}.pbwt.panel.pbwt", sink="index")
    add(id=f"{ds}.e3.mupbwt.index", experiment="E3", tool="mupbwt", phase="index", reps=1, timeout_s=t["prep"],
        product=f"{ds}.mupbwt.panel.idx", sink="index")
    add(id=f"{ds}.e3.syl.conv", experiment="E3", tool="syllable", phase="conv", reps=1, timeout_s=t["prep"],
        product=f"{ds}.syl.panel.vcf", sink="index")
    add(id=f"{ds}.e3.syl.index", experiment="E3", tool="syllable", phase="index", reps=1, timeout_s=t["prep"],
        depends=f"{ds}.e3.syl.conv", product=f"{ds}.syl.panel.syl", sink="index")
    for q in d["Q"]:
        qf = qtpl % q
        add(id=f"{ds}.e3.pbwt.conv.q{q}", experiment="E3", tool="pbwt", phase="conv", q=q, reps=1, timeout_s=t["prep"],
            qfile=qf, product=f"{ds}.pbwt.q{q}.pbwt", sink="index")
        add(id=f"{ds}.e3.syl.qconv.q{q}", experiment="E3", tool="syllable", phase="qconv", q=q, reps=1, timeout_s=t["prep"],
            qfile=qf, product=f"{ds}.syl.q{q}.vcf", sink="index")
    # ---------------------------------------------------------------- E1: external set-maximal matches
    for q in d["Q"]:
        qf = qtpl % q
        rk = f"{ds}.ext.q{q}"
        for p in P:
            add(id=f"{ds}.e1.fp.P{p}.q{q}", experiment="E1", tool="fp-pbwt", mode="fillpar", phase="query", setting="S", q=q, P=p,
                count_pass=int(p in (refP, pmax)), timeout_s=t["fp"], qfile=qf, refkey=rk, refdef=int(p == refP))
        add(id=f"{ds}.e1.pbwt.match.q{q}", experiment="E1", tool="pbwt", phase="match", setting="S", q=q, P=1, count_pass=1,
            timeout_s=t["pbwt"], qfile=qf, depends=f"{ds}.e3.pbwt.index;{ds}.e3.pbwt.conv.q{q}", refkey=rk)
        for p in P:
            add(id=f"{ds}.e1.mupbwt.P{p}.q{q}", experiment="E1", tool="mupbwt", phase="query", setting="S", q=q, P=p,
                count_pass=int(p in (P[0], pmax)), timeout_s=t["mu"], qfile=qf, depends=f"{ds}.e3.mupbwt.index", sink="ofile", refkey=rk)
    # ---------------------------------------------------------------- E4 / E5: internal matches
    for st in ["S"] + [f"L{l}" for l in d["Lint"]]:
        ex = "E4" if st == "S" else "E5"
        rk = f"{ds}.int.{st}"
        for p in P:
            add(id=f"{ds}.{ex.lower()}.fp.P{p}.{st}", experiment=ex, tool="fp-pbwt", mode="fillpar", phase="internal", setting=st, P=p,
                count_pass=int(p in (refP, pmax)), timeout_s=t["fp"], panel=ipanel, refkey=rk, refdef=int(p == refP))
        add(id=f"{ds}.{ex.lower()}.pbwt.{st}", experiment=ex, tool="pbwt", phase="internal", setting=st, P=1, count_pass=1,
            timeout_s=t["pbwt"], panel=ipanel, refkey=rk)
        for p in P:
            add(id=f"{ds}.{ex.lower()}.pp.P{p}.{st}", experiment=ex, tool="parallel_pbwt", phase="internal", setting=st, P=p,
                count_pass=int(p in (P[0], pmax)), timeout_s=t["pp"], panel=ipanel, sink="oprefix", refkey=rk)
    # ---------------------------------------------------------------- XL: external long matches
    for q in d["Q"]:
        qf = qtpl % q
        for l in d["Lext"]:
            rk = f"{ds}.xl.q{q}.L{l}"
            for p in XLP:
                add(id=f"{ds}.xl.fp.P{p}.q{q}.L{l}", experiment="XL", tool="fp-pbwt", mode="fillpar", phase="query", setting=f"L{l}",
                    q=q, P=p, count_pass=int(p in (refX, max(XLP))), timeout_s=t["fp"], qfile=qf, counter="xlsum", refkey=rk,
                    refdef=int(p == refX))
            add(id=f"{ds}.xl.syl.query.q{q}.L{l}", experiment="XL", tool="syllable", phase="query", setting=f"L{l}", q=q, P=1,
                count_pass=1, timeout_s=t["syl"], qfile=qf, depends=f"{ds}.e3.syl.index;{ds}.e3.syl.qconv.q{q}", counter="xlsum",
                refkey=rk)
    return rows


def build(profile):
    spec = PROFILES[profile]
    rows = []
    for ds, klass in spec["datasets"]:
        if spec["P"] is not None:
            P, XLP = spec["P"], spec["XLP"]
        else:   # the full paper: the grid of each dataset family
            sub = PROFILES["paper-150k"] if ds == "p150k" else PROFILES["paper-kg"]
            P, XLP = sub["P"], sub["XLP"]
        refP = 1 if klass in ("tiny", "small") or ds == "kg22" else P[1]
        rows += cells_for(ds, klass, P, XLP, spec["reps"], refP)
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), "duplicate cell ids"
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile", action="append")
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "cells"))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    for p in a.profile or list(PROFILES):
        rows = build(p)
        path = os.path.join(a.outdir, p + ".tsv")
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(HDR)
            for r in rows:
                w.writerow([r[h] for h in HDR])
        print("%s: %d cells -> %s" % (p, len(rows), path))


if __name__ == "__main__":
    sys.exit(main())
