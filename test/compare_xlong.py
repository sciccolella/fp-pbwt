#!/usr/bin/env python3
"""compare_xlong.py -- external L-long matches: fp-pbwt (`-q -L`) vs Syllable-PBWT.

Stand-alone checker (not part of `make test`); test/cmp_xlong.sh is the brute-force check of fp-pbwt itself.
Run with `python3 -I` (isolated mode).  Python 3.6 compatible: no dataclasses, no capture_output.

Both formats are normalized to the canonical record "q h start end" (decimal, single spaces, end EXCLUSIVE, start/end
0-based sites) with q = query haplotype index and h = panel haplotype index, hap = 2 * column + allele (diploid, sample order
of the VCF/BCF header, separately for the panel and the query file):
  fp-pbwt   `MATCH\\tq\\th\\tstart\\tend\\tlen`: q, h already hap indices; len must equal end - start (else the line is `bad`).
            Lines not starting with MATCH are counted as `other` and skipped.
  Syllable  `<qname>-<a>\\t<pname>-<b>\\tstart\\tend` (4 fields; the sites-unit upstream query writes no len column; a 5th field
            is tolerated and ignored): `<name>-<allele>` is split at the LAST '-' (names may contain '-'), the allele must be 0 or 1,
            q = 2 * query_col[name] + a, h = 2 * panel_col[name] + b.
Then the two multisets are compared: both normalized streams are sorted with `LC_ALL=C sort` (external sort, bounded memory,
duplicates kept) and merged in one pass.  Output: n and sumlen = sum(end - start) of both sides, counts of records only in
one side, and the first MAXDIFF differences of each side written to --diff FILE.  Exit status 0 iff the multisets are identical
(and no `bad` lines), 1 on any difference, 2 on usage / IO errors.

Sample names: --panel-names / --query-names accept either
  * a VCF/BCF header text (`bcftools view -h file`, or a whole VCF: only the header is read): the `#CHROM` line, columns 10..,
  * a plain list of names, one per line (`bcftools query -l file`); empty lines and lines starting with '#' are skipped.
Alternatively --panel-bcf / --query-bcf FILE (a .bcf, .vcf or .vcf.gz) runs `bcftools query -l FILE` for you.

usage:
  compare_xlong.py --fp FP.txt --syl SYL.txt (--panel-names LIST|VCF | --panel-bcf FILE) (--query-names LIST|VCF | --query-bcf FILE)
                   [--diff DIFF.txt] [--tmp DIR] [--sort-mem 4G] [--sort-threads 4] [--maxdiff 20] [--keep]
  A file name `-` is stdin (for one of --fp / --syl).
"""
import argparse
import os
import subprocess
import sys
import tempfile


def read_names(path):
    """Return the list of sample names from a VCF(-header) text or a plain list file."""
    names = None
    plain = []
    with open(path, "r") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("#CHROM"):
                fields = line.split("\t")
                names = fields[9:]
                break
            if line.startswith("#") or not line.strip():
                continue
            plain.append(line.strip())
    if names is None:
        names = plain
    if not names:
        raise ValueError("no sample names found in %s" % path)
    if len(set(names)) != len(names):
        raise ValueError("duplicate sample names in %s (Syllable IDs would be ambiguous)" % path)
    return names


def names_from_bcf(path):
    p = subprocess.Popen(["bcftools", "query", "-l", path], stdout=subprocess.PIPE)
    out = p.communicate()[0].decode()
    if p.returncode != 0:
        raise ValueError("bcftools query -l %s failed" % path)
    names = [x for x in out.split("\n") if x]
    if not names or len(set(names)) != len(names):
        raise ValueError("empty or duplicate sample names from %s" % path)
    return names


def norm_fp(inp, out, stats):
    for line in inp:
        if not line.startswith("MATCH\t"):
            stats["other"] += 1
            continue
        f = line.rstrip("\n").split("\t")
        try:
            if len(f) != 6:
                raise ValueError
            q, h, s, e, ln = int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5])
            if q < 0 or h < 0 or s < 0 or e < s or ln != e - s:
                raise ValueError
        except ValueError:
            stats["bad"] += 1
            if len(stats["bad_examples"]) < 5:
                stats["bad_examples"].append(line.rstrip("\n"))
            continue
        out.write("%d %d %d %d\n" % (q, h, s, e))
        stats["n"] += 1
        stats["sumlen"] += e - s


def norm_syl(inp, out, stats, pcol, qcol):
    for line in inp:
        f = line.rstrip("\n").split("\t")
        try:
            if len(f) not in (4, 5):
                raise ValueError
            qn, qa = f[0].rsplit("-", 1)
            pn, pa = f[1].rsplit("-", 1)
            qa, pa = int(qa), int(pa)
            if qa not in (0, 1) or pa not in (0, 1):
                raise ValueError
            q = 2 * qcol[qn] + qa
            h = 2 * pcol[pn] + pa
            s, e = int(f[2]), int(f[3])
            if s < 0 or e < s:
                raise ValueError
        except (ValueError, KeyError):
            stats["bad"] += 1
            if len(stats["bad_examples"]) < 5:
                stats["bad_examples"].append(line.rstrip("\n"))
            continue
        out.write("%d %d %d %d\n" % (q, h, s, e))
        stats["n"] += 1
        stats["sumlen"] += e - s


def sort_file(src, dst, tmpdir, mem, threads):
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    cmd = ["sort", "-S", mem, "--parallel=%d" % threads, "-T", tmpdir, "-o", dst, src]
    rc = subprocess.call(cmd, env=env)
    if rc != 0:
        raise RuntimeError("sort failed (%d)" % rc)


def merge_cmp(a_path, b_path, maxdiff):
    """Sorted multiset merge: returns (n_only_a, n_only_b, first_a, first_b). a = fp, b = syllable."""
    only_a = only_b = 0
    first_a, first_b = [], []
    with open(a_path, "r") as fa, open(b_path, "r") as fb:
        la, lb = fa.readline(), fb.readline()
        while la or lb:
            # the C-locale byte order of the whole line is the sort order; compare as bytes-equivalent str (ASCII only)
            if la and (not lb or la < lb):
                only_a += 1
                if len(first_a) < maxdiff:
                    first_a.append(la.rstrip("\n"))
                la = fa.readline()
            elif lb and (not la or lb < la):
                only_b += 1
                if len(first_b) < maxdiff:
                    first_b.append(lb.rstrip("\n"))
                lb = fb.readline()
            else:
                la, lb = fa.readline(), fb.readline()
    return only_a, only_b, first_a, first_b


def main():
    ap = argparse.ArgumentParser(description="compare fp-pbwt -q -L output with Syllable-PBWT output (see module docstring)")
    ap.add_argument("--fp", required=True, help="fp-pbwt match text, or - for stdin")
    ap.add_argument("--syl", required=True, help="Syllable-PBWT match text, or - for stdin")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--panel-names", help="panel sample names: VCF header text or plain list")
    g.add_argument("--panel-bcf", help="panel file: names via `bcftools query -l`")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--query-names", help="query sample names: VCF header text or plain list")
    g.add_argument("--query-bcf", help="query file: names via `bcftools query -l`")
    ap.add_argument("--diff", help="write the first differences here (only written when there are differences)")
    ap.add_argument("--tmp", default=None, help="temp dir for normalised/sorted files (default: a new dir under $TMPDIR or the cwd)")
    ap.add_argument("--sort-mem", default="4G")
    ap.add_argument("--sort-threads", type=int, default=4)
    ap.add_argument("--maxdiff", type=int, default=20)
    ap.add_argument("--keep", action="store_true", help="keep the normalised sorted files (<tmp>/fp.sorted, <tmp>/syl.sorted)")
    args = ap.parse_args()

    try:
        pnames = read_names(args.panel_names) if args.panel_names else names_from_bcf(args.panel_bcf)
        qnames = read_names(args.query_names) if args.query_names else names_from_bcf(args.query_bcf)
    except (ValueError, IOError, OSError) as ex:
        sys.stderr.write("compare_xlong: %s\n" % ex)
        return 2
    pcol = dict((n, i) for i, n in enumerate(pnames))
    qcol = dict((n, i) for i, n in enumerate(qnames))
    sys.stderr.write("compare_xlong: panel %d samples (%d haps), query %d samples (%d haps)\n"
                     % (len(pnames), 2 * len(pnames), len(qnames), 2 * len(qnames)))

    tmpdir = tempfile.mkdtemp(prefix="cmpxl.", dir=args.tmp or os.environ.get("TMPDIR") or ".")
    paths = {}
    stats = {}
    for tag, src in (("fp", args.fp), ("syl", args.syl)):
        st = {"n": 0, "sumlen": 0, "other": 0, "bad": 0, "bad_examples": []}
        raw = os.path.join(tmpdir, tag + ".norm")
        inp = sys.stdin if src == "-" else open(src, "r")
        with open(raw, "w") as out:
            if tag == "fp":
                norm_fp(inp, out, st)
            else:
                norm_syl(inp, out, st, pcol, qcol)
        if src != "-":
            inp.close()
        srt = os.path.join(tmpdir, tag + ".sorted")
        sort_file(raw, srt, tmpdir, args.sort_mem, args.sort_threads)
        os.remove(raw)
        paths[tag] = srt
        stats[tag] = st

    only_fp, only_syl, first_fp, first_syl = merge_cmp(paths["fp"], paths["syl"], args.maxdiff)
    for tag in ("fp", "syl"):
        st = stats[tag]
        print("%s: n=%d sumlen=%d other=%d bad=%d" % (tag, st["n"], st["sumlen"], st["other"], st["bad"]))
        for ex in st["bad_examples"]:
            print("  bad example: %r" % ex)
    print("only_fp=%d only_syl=%d" % (only_fp, only_syl))
    equal = (only_fp == 0 and only_syl == 0 and stats["fp"]["bad"] == 0 and stats["syl"]["bad"] == 0)
    if args.diff and (only_fp or only_syl):
        with open(args.diff, "w") as f:
            f.write("# records only in fp-pbwt (q h start end), first %d of %d\n" % (len(first_fp), only_fp))
            for x in first_fp:
                f.write(x + "\n")
            f.write("# records only in Syllable-PBWT (q h start end), first %d of %d\n" % (len(first_syl), only_syl))
            for x in first_syl:
                f.write(x + "\n")
        print("differences written to %s" % args.diff)
    elif only_fp or only_syl:
        for x in first_fp[:5]:
            print("  only fp : %s" % x)
        for x in first_syl[:5]:
            print("  only syl: %s" % x)
    print("RESULT %s" % ("IDENTICAL" if equal else "DIFFERENT"))
    if not args.keep:
        for p in paths.values():
            os.remove(p)
        os.rmdir(tmpdir)
    else:
        print("kept %s" % tmpdir)
    return 0 if equal else 1


if __name__ == "__main__":
    sys.exit(main())
