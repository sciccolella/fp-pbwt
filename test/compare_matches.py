#!/usr/bin/env python3
"""compare_matches.py -- agreement check of match outputs across tools.

Run with `python3 -I` (isolated mode).  Python 3.6 compatible: no dataclasses, no subprocess capture_output/text, no walrus.
Stand-alone checker (not part of `make test`); the unit tests are in test_compare_matches.py.

Canonical record, one per line: "a b start end len" (decimal, single spaces), start inclusive, end EXCLUSIVE, len = end - start
(Durbin's convention, = fp-pbwt), sorted in byte order (`LC_ALL=C sort`), duplicates kept: the files are compared as multisets.
  ext  external SMEMs (query vs panel): a = query haplotype, b = panel haplotype (order kept)
  S    internal set-maximal matches: ordered pair kept (a = the haplotype the match is reported for, b = its partner;
       fp-pbwt, Durbin -maxWithin and parallel_pbwt use the same orientation, see test/cmp_refs.sh)
  L    internal long matches (-L / -longWithin / parallel_pbwt -L): unordered pair (min, max), as test/cmp_refs.sh
Haplotype numbering is the same in every tool: hap = 2 * sample + allele (sample order of the BCF header, diploid),
query haplotypes numbered from 0 within the query file.  Verified by running every tool on a synthetic panel
(test/data/compare_matches/real/, test/gen_smem.py mosaic, 12 panel samples, 3 query samples, 80 sites).

Per-tool output formats:
  fp-pbwt        `MATCH\\t<a>\\t<b>\\t<start>\\t<end>\\t<len>`  end exclusive, len = end - start;
                 -q: a = query hap, b = panel hap; stdout (or -o FILE).  Timing lines go to stderr.
  pbwt (Durbin)  same format (reportMatch in pbwtMatch.c prints "MATCH\\t%d\\t%d\\t%d\\t%d\\t%d\\n" ai, bi, start, end, end-start;
                 never prints start == end); -matchDynamic: ai = query hap (row of q.pbwt), bi = panel hap.  stdout.
  parallel_pbwt  same format, one file per thread PREFIX_0..PREFIX_{T-1}, PREFIX itself at T = 1 with L = 0:
                 pass all files, they are concatenated.
  muPBWT         `MATCH\\t<q>\\t<h>\\t<e-(l-1)>\\t<e>\\t<l>`  END INCLUSIVE (end_excl = e + 1); q = query haplotype index
                 (sample-major, ploidy 2).  Written to `-o FILE`; progress lines go to stdout.
Lines that do not start with MATCH are counted as `other` and skipped (a match output with other > 0 means `wc -l` is not the
record count for that tool: flagged as COUNTDEF by `verdict`).  A MATCH line with != 6 fields, non-integers, negative values
or len inconsistent with start/end is `bad` (verdict FAIL).  len <= 0 is counted as `zero_len` (kept, so it shows in the diff).

usage:
  compare_matches.py norm --tool TOOL --kind ext|S|L --label LABEL --out OUT.sorted [--stats STATS.tsv]
                          [--tmp DIR] [--sort-mem 4G] [--sort-threads 4] IN [IN ...]
  compare_matches.py cmp --setting SETTING --rule exact|lastblock|refpair --a LABEL=FILE --b LABEL=FILE
                         --tsv agreement.tsv [--sites N (last site = number of sites)] [--diff-dir DIR] [--tol 1e-4]
  compare_matches.py cmpcount --setting SETTING --rule exact|lastblock|refpair --a LABEL=N --b LABEL=N --tsv agreement.tsv
  compare_matches.py verdict --agreement agreement.tsv [--stats STATS.tsv] [--runs runs.tsv]
TOOL is one of fp-pbwt, pbwt, parallel_pbwt, mupbwt.

Rules (status column of agreement.tsv):
  exact      identical multisets -> OK, else DISAGREE                   (external: all tools; internal -S: all tools;
                                                                         -L: fp-pbwt linear vs fillpar)
  lastblock  a = fp-pbwt, b = pbwt / parallel_pbwt at -L.  b subset of a -> OK_LASTBLOCK (the documented last-block /
             end-of-panel drop of the references, see test/explain_long_drops.py); equal -> OK;
             any record only in b -> DISAGREE.  The note gives the relative gap.
  refpair    a = pbwt, b = parallel_pbwt at -L: equal -> OK; |n_a - n_b| / max < tol (1e-4) -> OK_TOL;
             with --sites N: every differing record (both sides) ends at the last site -> OK_ENDPANEL (both references
             report end-of-panel matches only by accident: stale y in pbwt, the k = N special case in parallel_pbwt,
             see test/explain_long_drops.py; on small panels this exceeds 1e-4); else DISAGREE.
  cmpcount   same rules on record counts only (outputs too large for text): OK_COUNT / OK_LASTBLOCK_COUNT / OK_TOL / DISAGREE;
             refpair above tol -> UNVERIFIED (end-of-panel records cannot be separated from counts: a WARNING, not a FAIL).
  A missing or unreadable input file gives status MISSING.
verdict: VERDICT PASS iff every row is OK* (UNVERIFIED rows only warn), no bad lines, no COUNTDEF, no required run
  failed (runs.tsv: required = 1, status != OK); exit 0 on PASS, 1 on FAIL.
"""
import argparse
import os
import subprocess
import sys

END_INCLUSIVE = {"fp-pbwt": False, "pbwt": False, "parallel_pbwt": False, "mupbwt": True}
KINDS = ("ext", "S", "L")
PASS_STATUSES = ("OK", "OK_LASTBLOCK", "OK_TOL", "OK_ENDPANEL", "OK_COUNT", "OK_LASTBLOCK_COUNT")
WARN_STATUSES = ("UNVERIFIED",)
AGREE_HDR = ["setting", "rule", "tool_a", "tool_b", "n_a", "n_b", "n_only_a", "n_only_b", "equal", "status", "rel_gap", "note"]
STATS_HDR = ["label", "tool", "kind", "records", "other", "zero_len", "bad", "inputs", "out"]
CHUNK = 1 << 16


class Stats(object):
    __slots__ = ("records", "other", "zero_len", "bad", "examples")

    def __init__(self):
        self.records = 0
        self.other = 0
        self.zero_len = 0
        self.bad = 0
        self.examples = []


def norm_line(line, end_incl, unordered, st):
    """canonical line (with newline) for one input line, or None (not a MATCH line); updates st"""
    f = line.split()
    if not f or f[0] != "MATCH":
        st.other += 1
        return None
    try:
        if len(f) != 6:
            raise ValueError("fields")
        a, b, s, e, l = int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5])
        if min(a, b, s, e) < 0:
            raise ValueError("negative")
    except ValueError:
        st.bad += 1
        if len(st.examples) < 5:
            st.examples.append(line.rstrip("\n"))
        return None
    if end_incl:
        e += 1
    if l != e - s:
        st.bad += 1
        if len(st.examples) < 5:
            st.examples.append(line.rstrip("\n"))
    if l <= 0:
        st.zero_len += 1
    if unordered and a > b:
        a, b = b, a
    st.records += 1
    return "%d %d %d %d %d\n" % (a, b, s, e, l)


def normalize_stream(lines, tool, kind, st):
    """generator of canonical lines (unsorted). Hot loop: the common case (6 digit fields, end exclusive, no swap) joins
    the tool's own fields (every tool prints plain %d / %u / %zu decimals, so this is canonical); everything else goes
    through norm_line, which is the reference implementation (same output, unit-tested)."""
    end_incl = END_INCLUSIVE[tool]
    unordered = kind == "L"
    for line in lines:
        f = line.split()
        if (len(f) == 6 and f[0] == "MATCH" and not end_incl and not unordered and f[1].isdigit() and f[2].isdigit()
                and f[3].isdigit() and f[4].isdigit() and f[5].isdigit() and int(f[5]) == int(f[4]) - int(f[3])
                and f[5] != "0"):
            st.records += 1
            yield "%s %s %s %s %s\n" % (f[1], f[2], f[3], f[4], f[5])
            continue
        c = norm_line(line, end_incl, unordered, st)
        if c is not None:
            yield c


def sort_to(lines, out, tmp, mem, threads):
    """pipe canonical lines into `LC_ALL=C sort` writing OUT; returns sort's exit status"""
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    cmd = ["sort", "-S", mem, "--parallel=%d" % threads, "-o", out]
    if tmp:
        cmd[1:1] = ["-T", tmp]
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, env=env, universal_newlines=True)
    buf = []
    for c in lines:
        buf.append(c)
        if len(buf) >= CHUNK:
            p.stdin.write("".join(buf))
            buf = []
    if buf:
        p.stdin.write("".join(buf))
    p.stdin.close()
    return p.wait()


def iter_inputs(paths):
    for path in paths:
        with open(path, "r", errors="replace") as f:
            for line in f:
                yield line


def append_tsv(path, hdr, row):
    new = not os.path.exists(path) or os.path.getsize(path) == 0
    with open(path, "a") as f:
        if new:
            f.write("\t".join(hdr) + "\n")
        f.write("\t".join(str(row.get(k, "-")) for k in hdr) + "\n")


def cmd_norm(a):
    if a.tool not in END_INCLUSIVE:
        sys.exit("unknown tool %s (one of %s)" % (a.tool, " ".join(sorted(END_INCLUSIVE))))
    missing = [p for p in a.inputs if not os.path.isfile(p)]
    st = Stats()
    if missing:
        print("NORM label=%s tool=%s kind=%s MISSING input %s" % (a.label, a.tool, a.kind, " ".join(missing)))
        return 2
    rc = sort_to(normalize_stream(iter_inputs(a.inputs), a.tool, a.kind, st), a.out, a.tmp, a.sort_mem, a.sort_threads)
    if rc != 0:
        print("NORM label=%s sort failed (exit %d)" % (a.label, rc))
        return 2
    print("NORM label=%s tool=%s kind=%s records=%d other=%d zero_len=%d bad=%d inputs=%d out=%s"
          % (a.label, a.tool, a.kind, st.records, st.other, st.zero_len, st.bad, len(a.inputs), a.out))
    for ex in st.examples:
        print("  bad line: %s" % ex)
    if a.stats:
        append_tsv(a.stats, STATS_HDR, {"label": a.label, "tool": a.tool, "kind": a.kind, "records": st.records,
                                        "other": st.other, "zero_len": st.zero_len, "bad": st.bad,
                                        "inputs": ",".join(a.inputs), "out": a.out})
    return 0 if st.bad == 0 else 3


def merge_diff(pa, pb, max_ex, sites=0):
    """multiset difference of two byte-sorted canonical files:
    (n_a, n_b, only_a, only_b, ex_a, ex_b, end_a, end_b); end_a / end_b = records only in a / b whose end == sites
    (the end-of-panel class of the documented -L drop; counted only when sites > 0)"""
    na = nb = oa = ob = ea = eb = 0
    exa, exb = [], []
    tail = " %d " % sites    # canonical "a b s e l": end == sites iff the line contains " <sites> <len>\n" as 4th field

    def at_end(line):
        return sites > 0 and int(line.split()[3]) == sites

    with open(pa, "r") as fa, open(pb, "r") as fb:
        la, lb = fa.readline(), fb.readline()
        while la and lb:
            if la == lb:
                na += 1
                nb += 1
                la, lb = fa.readline(), fb.readline()
            elif la < lb:
                na += 1
                oa += 1
                if len(exa) < max_ex:
                    exa.append(la.rstrip("\n"))
                if tail in la and at_end(la):
                    ea += 1
                la = fa.readline()
            else:
                nb += 1
                ob += 1
                if len(exb) < max_ex:
                    exb.append(lb.rstrip("\n"))
                if tail in lb and at_end(lb):
                    eb += 1
                lb = fb.readline()
        while la:
            na += 1
            oa += 1
            if len(exa) < max_ex:
                exa.append(la.rstrip("\n"))
            if tail in la and at_end(la):
                ea += 1
            la = fa.readline()
        while lb:
            nb += 1
            ob += 1
            if len(exb) < max_ex:
                exb.append(lb.rstrip("\n"))
            if tail in lb and at_end(lb):
                eb += 1
            lb = fb.readline()
    return na, nb, oa, ob, exa, exb, ea, eb


def rel(x, y):
    m = max(x, y)
    return 0.0 if m == 0 else abs(x - y) / float(m)


def decide(rule, na, nb, oa, ob, tol, ea=None, eb=None):
    """status, note for a comparison. oa/ob None = counts only. ea/eb = records only in a / b that end at the last site
    (None = not classified)."""
    counts_only = oa is None
    if rule == "exact":
        if counts_only:
            return ("OK_COUNT" if na == nb else "DISAGREE"), "counts only"
        return ("OK" if oa == 0 and ob == 0 else "DISAGREE"), ""
    if rule == "lastblock":
        gap = (na - nb) / float(na) if na else 0.0
        note = "ours-ref gap %.3g" % gap
        if counts_only:
            return ("OK_LASTBLOCK_COUNT" if nb <= na else "DISAGREE"), "counts only; " + note
        if ea is not None and oa:
            note += "; only in ours ending at the last site: %d of %d" % (ea, oa)
        if ob == 0:
            return ("OK" if oa == 0 else "OK_LASTBLOCK"), note
        return "DISAGREE", note + "; reference has records ours lacks"
    if rule == "refpair":
        r = rel(na, nb)
        note = "relative count difference %.3g (tol %g)" % (r, tol)
        if counts_only:
            # the end-of-panel records cannot be separated from counts: not a pass, not a disagreement
            return ("OK_TOL" if r < tol else "UNVERIFIED"), note + "; counts only"
        if oa == 0 and ob == 0:
            return "OK", note
        if r < tol:
            return "OK_TOL", note
        if ea is not None:
            note += "; differing records ending at the last site: %d of %d (a), %d of %d (b)" % (ea, oa, eb, ob)
            if ea == oa and eb == ob:
                # both references report end-of-panel matches only by accident (stale y in pbwt, the k = N special
                # case in parallel_pbwt; test/explain_long_drops.py): a difference confined to them is the documented one
                return "OK_ENDPANEL", note
        return "DISAGREE", note
    raise ValueError(rule)


def split_lv(s):
    if "=" not in s:
        sys.exit("expected LABEL=VALUE, got %s" % s)
    k, v = s.split("=", 1)
    return k, v


def cmd_cmp(a):
    la, pa = split_lv(a.a)
    lb, pb = split_lv(a.b)
    row = {"setting": a.setting, "rule": a.rule, "tool_a": la, "tool_b": lb}
    miss = [p for p in (pa, pb) if not os.path.isfile(p)]
    if miss:
        row.update({"n_a": "NA", "n_b": "NA", "n_only_a": "NA", "n_only_b": "NA", "equal": "NA", "status": "MISSING",
                    "rel_gap": "NA", "note": "missing " + " ".join(miss)})
        append_tsv(a.tsv, AGREE_HDR, row)
        print("CMP %s %s vs %s: MISSING %s" % (a.setting, la, lb, " ".join(miss)))
        return 1
    na, nb, oa, ob, exa, exb, ea, eb = merge_diff(pa, pb, a.max_examples, a.sites)
    if a.sites:
        status, note = decide(a.rule, na, nb, oa, ob, a.tol, ea, eb)
        note += " (last site = %d)" % a.sites
    else:
        status, note = decide(a.rule, na, nb, oa, ob, a.tol)
    row.update({"n_a": na, "n_b": nb, "n_only_a": oa, "n_only_b": ob, "equal": "yes" if oa == 0 and ob == 0 else "no",
                "status": status, "rel_gap": "%.3g" % rel(na, nb), "note": note or "-"})
    append_tsv(a.tsv, AGREE_HDR, row)
    if (exa or exb) and a.diff_dir:
        if not os.path.isdir(a.diff_dir):
            os.makedirs(a.diff_dir)
        fn = os.path.join(a.diff_dir, "%s.%s.vs.%s.diff" % (a.setting, la, lb))
        with open(fn, "w") as f:
            f.write("# %s: first %d records only in %s (a) and only in %s (b); canonical 'a b start end_excl len'\n"
                    % (a.setting, a.max_examples, la, lb))
            for x in exa:
                f.write("< %s\n" % x)
            for x in exb:
                f.write("> %s\n" % x)
    print("CMP %s %s vs %s rule=%s: n_a=%d n_b=%d only_a=%d only_b=%d status=%s %s"
          % (a.setting, la, lb, a.rule, na, nb, oa, ob, status, note))
    return 0 if status in PASS_STATUSES + WARN_STATUSES else 1


def cmd_cmpcount(a):
    la, va = split_lv(a.a)
    lb, vb = split_lv(a.b)
    row = {"setting": a.setting, "rule": a.rule, "tool_a": la, "tool_b": lb, "n_only_a": "NA", "n_only_b": "NA",
           "equal": "NA"}
    try:
        na, nb = int(va), int(vb)
    except ValueError:
        row.update({"n_a": va, "n_b": vb, "status": "MISSING", "rel_gap": "NA", "note": "count not available"})
        append_tsv(a.tsv, AGREE_HDR, row)
        print("CMPCOUNT %s %s=%s %s=%s: MISSING" % (a.setting, la, va, lb, vb))
        return 1
    status, note = decide(a.rule, na, nb, None, None, a.tol)
    row.update({"n_a": na, "n_b": nb, "status": status, "rel_gap": "%.3g" % rel(na, nb), "note": note})
    append_tsv(a.tsv, AGREE_HDR, row)
    print("CMPCOUNT %s %s=%d %s=%d rule=%s: %s %s" % (a.setting, la, na, lb, nb, a.rule, status, note))
    return 0 if status in PASS_STATUSES + WARN_STATUSES else 1


def read_tsv(path):
    rows = []
    if not path or not os.path.exists(path):
        return rows
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            v = line.rstrip("\n").split("\t")
            if len(v) == len(hdr):
                rows.append(dict(zip(hdr, v)))
    return rows


def cmd_verdict(a):
    agree = read_tsv(a.agreement)
    stats = read_tsv(a.stats)
    runs = read_tsv(a.runs)
    by = {}
    for r in agree:
        by[r["status"]] = by.get(r["status"], 0) + 1
    disagree = [r for r in agree if r["status"] == "DISAGREE"]
    missing = [r for r in agree if r["status"] == "MISSING"]
    other = [r for r in agree if r["status"] not in PASS_STATUSES + WARN_STATUSES + ("DISAGREE", "MISSING")]
    bad = [r for r in stats if r.get("bad", "0") not in ("0", "")]
    countdef = [r for r in stats if r.get("other", "0") not in ("0", "")]
    failed = [r for r in runs if r.get("required") == "1" and r.get("status") != "OK"]
    for r in disagree:
        print("DISAGREE %s %s vs %s (%s): only_a=%s only_b=%s %s" % (r["setting"], r["tool_a"], r["tool_b"], r["rule"],
                                                                    r["n_only_a"], r["n_only_b"], r["note"]))
    for r in missing:
        print("MISSING %s %s vs %s: %s" % (r["setting"], r["tool_a"], r["tool_b"], r["note"]))
    for r in bad:
        print("MALFORMED %s (%s): %s bad MATCH lines" % (r["label"], r["tool"], r["bad"]))
    for r in countdef:
        print("COUNTDEF %s (%s): %s non-MATCH lines in the match output (wc -l != records)" % (r["label"], r["tool"], r["other"]))
    for r in failed:
        print("FAILED_RUN %s (%s %s): status %s" % (r.get("label"), r.get("tool"), r.get("step"), r.get("status")))
    for r in agree:
        if r["status"] in WARN_STATUSES:
            print("WARNING %s %s vs %s (%s): %s %s" % (r["setting"], r["tool_a"], r["tool_b"], r["rule"], r["status"], r["note"]))
    summary = " ".join("%s=%d" % (k, by[k]) for k in sorted(by))
    if not agree:
        print("VERDICT FAIL no comparisons")
        return 1
    if disagree or missing or other or bad or countdef or failed:
        print("VERDICT FAIL disagree=%d missing=%d malformed=%d countdef=%d failed_runs=%d (%s)"
              % (len(disagree), len(missing), len(bad), len(countdef), len(failed), summary))
        return 1
    print("VERDICT PASS %d comparisons (%s)" % (len(agree), summary))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    n = sub.add_parser("norm")
    n.add_argument("--tool", required=True)
    n.add_argument("--kind", required=True, choices=KINDS)
    n.add_argument("--label", required=True)
    n.add_argument("--out", required=True)
    n.add_argument("--stats")
    n.add_argument("--tmp")
    n.add_argument("--sort-mem", default="2G")
    n.add_argument("--sort-threads", type=int, default=2)
    n.add_argument("inputs", nargs="+")
    c = sub.add_parser("cmp")
    c.add_argument("--setting", required=True)
    c.add_argument("--rule", required=True, choices=("exact", "lastblock", "refpair"))
    c.add_argument("--a", required=True)
    c.add_argument("--b", required=True)
    c.add_argument("--tsv", required=True)
    c.add_argument("--sites", type=int, default=0)
    c.add_argument("--diff-dir")
    c.add_argument("--max-examples", type=int, default=20)
    c.add_argument("--tol", type=float, default=1e-4)
    k = sub.add_parser("cmpcount")
    k.add_argument("--setting", required=True)
    k.add_argument("--rule", required=True, choices=("exact", "lastblock", "refpair"))
    k.add_argument("--a", required=True)
    k.add_argument("--b", required=True)
    k.add_argument("--tsv", required=True)
    k.add_argument("--tol", type=float, default=1e-4)
    v = sub.add_parser("verdict")
    v.add_argument("--agreement", required=True)
    v.add_argument("--stats")
    v.add_argument("--runs")
    a = ap.parse_args(argv)
    if a.cmd == "norm":
        return cmd_norm(a)
    if a.cmd == "cmp":
        return cmd_cmp(a)
    if a.cmd == "cmpcount":
        return cmd_cmpcount(a)
    if a.cmd == "verdict":
        return cmd_verdict(a)
    ap.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
