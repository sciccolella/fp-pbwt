#!/usr/bin/env python3
"""test_compare_matches.py -- unit tests of compare_matches.py (no third-party packages, only unittest).

usage: python3 -I test/test_compare_matches.py [-v]
Temporary files: a folder under $TEST_WORK (default test/work), removed at the end.

Fixtures:
  hand-made (strings below): the same 5 external records (one duplicated) written in each tool's convention and order,
    malformed lines, non-MATCH lines, -L pairs in both orientations, a reference with an extra record.
  test/data/compare_matches/real/: outputs of the real tools on one synthetic panel (test/gen_smem.py 24 6 80 3 mosaic:
    12 panel samples = 24 haplotypes, 3 query samples = 6 haplotypes, 80 sites): fp-pbwt-bcf, Durbin's pbwt,
    parallel_pbwt and muPBWT.  ext: -q / -matchDynamic / query -m 0 (65 records each); S: -S / -maxWithin /
    parallel_pbwt -t 2 (406); L20: -L 20 / -longWithin 20 / parallel_pbwt -t 2 -L 20 (fp-pbwt 44, both references 41 = the
    documented last-block drop).
"""
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "compare_matches.py")
REAL = os.path.join(HERE, "data", "compare_matches", "real")
spec = importlib.util.spec_from_file_location("compare_matches", SCRIPT)
cm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cm)

# 5 external records, canonical (end exclusive): (q, h, start, end, len); (1, 3, 4, 17, 13) twice (multiset)
CANON = ["0 5 0 20 20", "0 9 0 20 20", "1 3 4 17 13", "1 3 4 17 13", "2 11 19 20 1"]
HAND = {
    # fp-pbwt / Durbin / parallel_pbwt: end exclusive, len = end - start
    "sp.txt": "MATCH\t1\t3\t4\t17\t13\nMATCH\t0\t5\t0\t20\t20\nMATCH\t2\t11\t19\t20\t1\nMATCH\t0\t9\t0\t20\t20\nMATCH\t1\t3\t4\t17\t13\n",
    "pbwt.txt": "MATCH\t0\t9\t0\t20\t20\nMATCH\t0\t5\t0\t20\t20\nMATCH\t1\t3\t4\t17\t13\nMATCH\t1\t3\t4\t17\t13\nMATCH\t2\t11\t19\t20\t1\n",
    # muPBWT: start = e - (l - 1), end e inclusive
    "mu.txt": "MATCH\t2\t11\t19\t19\t1\nMATCH\t1\t3\t4\t16\t13\nMATCH\t0\t9\t0\t19\t20\nMATCH\t1\t3\t4\t16\t13\nMATCH\t0\t5\t0\t19\t20\n",
    # parallel_pbwt per-thread files (concatenated by norm)
    "pp_0": "MATCH\t0\t9\t0\t20\t20\nMATCH\t1\t3\t4\t17\t13\n",
    "pp_1": "MATCH\t1\t3\t4\t17\t13\nMATCH\t2\t11\t19\t20\t1\nMATCH\t0\t5\t0\t20\t20\n",
    # only one copy of the duplicate: multiset differs by one record
    "sp_dup1.txt": "MATCH\t1\t3\t4\t17\t13\nMATCH\t0\t5\t0\t20\t20\nMATCH\t2\t11\t19\t20\t1\nMATCH\t0\t9\t0\t20\t20\n",
    # muPBWT stdout-like noise inside a match file
    "other.txt": "built/loaded in: 0.1 s\nstart querying \nMATCH\t0\t5\t0\t19\t20\n\nqueried in 0.2 s\n",
    # inconsistent len (fp-pbwt convention: 9 - 5 = 4 != 5), wrong field count, non-integer, negative
    "bad.txt": "MATCH\t0\t1\t5\t9\t5\nMATCH\t1\t2\t3\nMATCH\tx\t2\t3\t4\t1\nMATCH\t-1\t2\t3\t4\t1\nMATCH\t0\t1\t5\t9\t4\n",
    # zero-length record in the muPBWT convention: start = e + 1, l = 0
    "zero.txt": "MATCH\t0\t1\t8\t7\t0\n",
    # -L: ours has 4 records (pairs in both orientations), the reference drops one and swaps orientations
    "L_ours.txt": "MATCH\t5\t2\t0\t10\t10\nMATCH\t1\t7\t3\t20\t17\nMATCH\t4\t6\t10\t20\t10\nMATCH\t6\t3\t0\t12\t12\n",
    "L_ref.txt": "MATCH\t2\t5\t0\t10\t10\nMATCH\t7\t1\t3\t20\t17\nMATCH\t3\t6\t0\t12\t12\n",
    "L_ref_extra.txt": "MATCH\t2\t5\t0\t10\t10\nMATCH\t7\t1\t3\t20\t17\nMATCH\t3\t6\t0\t12\t12\nMATCH\t8\t9\t1\t12\t11\n",
}


def run(*args):
    p = subprocess.Popen([sys.executable, "-I", SCRIPT] + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         universal_newlines=True)
    out, _ = p.communicate()
    return p.returncode, out


class Base(unittest.TestCase):
    def setUp(self):
        base = os.environ.get("TEST_WORK", os.path.join(HERE, "work"))
        os.makedirs(base, exist_ok=True)
        self.d = tempfile.mkdtemp(prefix="cmpm_test.", dir=base)
        for k, v in HAND.items():
            with open(self.p(k), "w") as f:
                f.write(v)

    def tearDown(self):
        shutil.rmtree(self.d)

    def p(self, name):
        return os.path.join(self.d, name)

    def norm(self, tool, kind, label, *inputs):
        out = self.p(label + ".sorted")
        rc, txt = run("norm", "--tool", tool, "--kind", kind, "--label", label, "--out", out,
                      "--stats", self.p("stats.tsv"), "--tmp", self.d, *[self.p(i) if not os.path.isabs(i) else i for i in inputs])
        return rc, txt, out

    def lines(self, path):
        with open(path) as f:
            return [l.rstrip("\n") for l in f]


class TestNormLine(unittest.TestCase):
    def test_end_exclusive_tools_unchanged(self):
        st = cm.Stats()
        self.assertEqual(cm.norm_line("MATCH\t3\t7\t10\t20\t10\n", False, False, st), "3 7 10 20 10\n")
        self.assertEqual((st.records, st.bad, st.other), (1, 0, 0))

    def test_end_inclusive_shifted(self):
        st = cm.Stats()
        # muPBWT prints e inclusive and start = e - (l - 1)
        self.assertEqual(cm.norm_line("MATCH\t3\t7\t10\t19\t10\n", True, False, st), "3 7 10 20 10\n")
        self.assertEqual(st.bad, 0)

    def test_unordered_pair(self):
        st = cm.Stats()
        self.assertEqual(cm.norm_line("MATCH\t9\t2\t0\t5\t5", False, True, st), "2 9 0 5 5\n")
        self.assertEqual(cm.norm_line("MATCH\t9\t2\t0\t5\t5", False, False, st), "9 2 0 5 5\n")

    def test_other_and_bad(self):
        st = cm.Stats()
        self.assertIsNone(cm.norm_line("built/loaded in: 0 s\n", False, False, st))
        self.assertIsNone(cm.norm_line("\n", False, False, st))
        self.assertIsNone(cm.norm_line("MATCH\t1\t2\t3\n", False, False, st))
        self.assertEqual(cm.norm_line("MATCH\t0\t1\t5\t9\t5\n", False, False, st), "0 1 5 9 5\n")   # kept, flagged bad
        self.assertEqual((st.other, st.bad, st.records), (2, 2, 1))

    def test_decide_rules(self):
        self.assertEqual(cm.decide("exact", 5, 5, 0, 0, 1e-4)[0], "OK")
        self.assertEqual(cm.decide("exact", 5, 4, 1, 0, 1e-4)[0], "DISAGREE")
        self.assertEqual(cm.decide("lastblock", 44, 41, 3, 0, 1e-4)[0], "OK_LASTBLOCK")
        self.assertIn("gap 0.0682", cm.decide("lastblock", 44, 41, 3, 0, 1e-4)[1])
        self.assertEqual(cm.decide("lastblock", 44, 42, 3, 1, 1e-4)[0], "DISAGREE")
        self.assertEqual(cm.decide("refpair", 100000, 99999, 1, 0, 1e-4)[0], "OK_TOL")
        self.assertEqual(cm.decide("refpair", 1000, 990, 10, 0, 1e-4)[0], "DISAGREE")
        self.assertEqual(cm.decide("refpair", 7, 7, 0, 0, 1e-4)[0], "OK")
        self.assertEqual(cm.decide("refpair", 1000, 990, 10, 0, 1e-4, 10, 0)[0], "OK_ENDPANEL")
        self.assertEqual(cm.decide("refpair", 1000, 990, 10, 0, 1e-4, 9, 0)[0], "DISAGREE")
        self.assertEqual(cm.decide("refpair", 1000, 990, None, None, 1e-4)[0], "UNVERIFIED")
        self.assertEqual(cm.decide("exact", 7, 7, None, None, 1e-4)[0], "OK_COUNT")
        self.assertEqual(cm.decide("lastblock", 7, 6, None, None, 1e-4)[0], "OK_LASTBLOCK_COUNT")
        self.assertEqual(cm.decide("lastblock", 7, 8, None, None, 1e-4)[0], "DISAGREE")


class TestNormCli(Base):
    def test_all_external_conventions_agree(self):
        outs = {}
        for tool, label, inputs in (("fp-pbwt", "sp", ["sp.txt"]), ("pbwt", "pbwt", ["pbwt.txt"]),
                                    ("mupbwt", "mu", ["mu.txt"]),
                                    ("parallel_pbwt", "pp", ["pp_0", "pp_1"])):
            rc, txt, out = self.norm(tool, "ext", label, *inputs)
            self.assertEqual(rc, 0, txt)
            self.assertIn("records=5 other=0 zero_len=0 bad=0", txt)
            outs[label] = self.lines(out)
        for label, got in outs.items():
            self.assertEqual(got, sorted(CANON), label)

    def test_other_lines_counted(self):
        rc, txt, out = self.norm("mupbwt", "ext", "other", "other.txt")
        self.assertEqual(rc, 0, txt)
        self.assertIn("records=1 other=4", txt)
        self.assertEqual(self.lines(out), ["0 5 0 20 20"])

    def test_bad_lines_exit_3(self):
        rc, txt, out = self.norm("fp-pbwt", "ext", "bad", "bad.txt")
        self.assertEqual(rc, 3, txt)
        self.assertIn("records=2 other=0 zero_len=0 bad=4", txt)

    def test_zero_len(self):
        rc, txt, out = self.norm("mupbwt", "ext", "zero", "zero.txt")
        self.assertEqual(rc, 0, txt)
        self.assertIn("zero_len=1", txt)
        self.assertEqual(self.lines(out), ["0 1 8 8 0"])

    def test_missing_input(self):
        rc, txt, out = self.norm("fp-pbwt", "ext", "nope", "does_not_exist.txt")
        self.assertEqual(rc, 2)
        self.assertIn("MISSING", txt)

    def test_stats_file(self):
        self.norm("fp-pbwt", "ext", "sp", "sp.txt")
        self.norm("mupbwt", "ext", "other", "other.txt")
        rows = cm.read_tsv(self.p("stats.tsv"))
        self.assertEqual([(r["label"], r["records"], r["other"]) for r in rows], [("sp", "5", "0"), ("other", "1", "4")])


class TestCmp(Base):
    def cmp(self, setting, rule, a, b, *extra):
        return run("cmp", "--setting", setting, "--rule", rule, "--a", a, "--b", b, "--tsv", self.p("agree.tsv"),
                   "--diff-dir", self.p("diffs"), *extra)

    def test_exact_equal_and_multiset(self):
        _, _, sp = self.norm("fp-pbwt", "ext", "sp", "sp.txt")
        _, _, mu = self.norm("mupbwt", "ext", "mu", "mu.txt")
        _, _, d1 = self.norm("fp-pbwt", "ext", "dup1", "sp_dup1.txt")
        rc, txt = self.cmp("ext.q10", "exact", "sp=" + sp, "mu=" + mu)
        self.assertEqual(rc, 0, txt)
        rc, txt = self.cmp("ext.q10", "exact", "sp=" + sp, "dup1=" + d1)
        self.assertEqual(rc, 1, txt)
        self.assertIn("only_a=1 only_b=0 status=DISAGREE", txt)
        rows = cm.read_tsv(self.p("agree.tsv"))
        self.assertEqual([r["status"] for r in rows], ["OK", "DISAGREE"])
        self.assertEqual(rows[1]["n_only_a"], "1")
        self.assertTrue(os.path.exists(os.path.join(self.p("diffs"), "ext.q10.sp.vs.dup1.diff")))

    def test_lastblock_and_extra(self):
        _, _, o = self.norm("fp-pbwt", "L", "ours", "L_ours.txt")
        _, _, r = self.norm("pbwt", "L", "ref", "L_ref.txt")
        _, _, x = self.norm("parallel_pbwt", "L", "refx", "L_ref_extra.txt")
        rc, txt = self.cmp("int.L10", "lastblock", "ours=" + o, "pbwt=" + r, "--sites", "20")
        self.assertEqual(rc, 0, txt)
        self.assertIn("status=OK_LASTBLOCK", txt)
        self.assertIn("only in ours ending at the last site: 1 of 1", txt)
        rc, txt = self.cmp("int.L10", "lastblock", "ours=" + o, "pp=" + x)
        self.assertEqual(rc, 1, txt)
        self.assertIn("status=DISAGREE", txt)
        rc, txt = self.cmp("int.L10", "refpair", "pbwt=" + r, "pp=" + x)
        self.assertEqual(rc, 1, txt)   # 3 vs 4 records: 25 % > 1e-4
        self.assertIn("status=DISAGREE", txt)
        # the extra record (8 9 1 12 11) ends at site 12: with --sites 12 every difference is end-of-panel
        rc, txt = self.cmp("int.L10", "refpair", "pbwt=" + r, "pp=" + x, "--sites", "12")
        self.assertEqual(rc, 0, txt)   # 25 % apart, but the only difference (8 9 1 12 11) is an end-of-panel record
        self.assertIn("ending at the last site: 0 of 0 (a), 1 of 1 (b)", txt)
        self.assertIn("status=OK_ENDPANEL", txt)

    def test_missing_file(self):
        _, _, sp = self.norm("fp-pbwt", "ext", "sp", "sp.txt")
        rc, txt = self.cmp("ext.q10", "exact", "sp=" + sp, "mu=" + self.p("nope.sorted"))
        self.assertEqual(rc, 1)
        self.assertEqual(cm.read_tsv(self.p("agree.tsv"))[0]["status"], "MISSING")

    def test_cmpcount(self):
        rc, txt = run("cmpcount", "--setting", "int.S", "--rule", "exact", "--a", "ours=10", "--b", "pbwt=10",
                      "--tsv", self.p("agree.tsv"))
        self.assertEqual(rc, 0, txt)
        rc, txt = run("cmpcount", "--setting", "int.L1000", "--rule", "lastblock", "--a", "ours=10", "--b", "pp=NA",
                      "--tsv", self.p("agree.tsv"))
        self.assertEqual(rc, 1, txt)
        rc, txt = run("cmpcount", "--setting", "int.L1000", "--rule", "refpair", "--a", "pbwt=1000", "--b", "pp=990",
                      "--tsv", self.p("agree.tsv"))
        self.assertEqual(rc, 0, txt)
        self.assertEqual([r["status"] for r in cm.read_tsv(self.p("agree.tsv"))], ["OK_COUNT", "MISSING", "UNVERIFIED"])
        rc, txt = run("verdict", "--agreement", self.p("agree.tsv"))
        self.assertIn("WARNING int.L1000 pbwt vs pp (refpair): UNVERIFIED", txt)
        self.assertIn("missing=1", txt)


class TestVerdict(Base):
    def write(self, name, hdr, rows):
        for r in rows:
            cm.append_tsv(self.p(name), hdr, r)

    def test_pass_and_fail(self):
        ok = {"setting": "ext.q10", "rule": "exact", "tool_a": "a", "tool_b": "b", "status": "OK", "note": "-"}
        lb = dict(ok, rule="lastblock", status="OK_LASTBLOCK", note="ours-ref gap 0.0682")
        self.write("agree.tsv", cm.AGREE_HDR, [ok, lb])
        self.write("stats.tsv", cm.STATS_HDR, [{"label": "x", "tool": "fp-pbwt", "bad": 0, "other": 0}])
        self.write("runs.tsv", ["label", "tool", "step", "required", "status"],
                   [{"label": "r1", "tool": "t", "step": "s", "required": 1, "status": "OK"},
                    {"label": "r2", "tool": "t", "step": "s", "required": 0, "status": "FAIL139"}])
        rc, txt = run("verdict", "--agreement", self.p("agree.tsv"), "--stats", self.p("stats.tsv"), "--runs", self.p("runs.tsv"))
        self.assertEqual(rc, 0, txt)
        self.assertIn("VERDICT PASS 2 comparisons", txt)
        self.write("agree.tsv", cm.AGREE_HDR, [dict(ok, rule="refpair", status="UNVERIFIED")])
        rc, txt = run("verdict", "--agreement", self.p("agree.tsv"))
        self.assertEqual(rc, 0, txt)
        self.assertIn("WARNING", txt)            # UNVERIFIED rows only warn
        self.write("runs.tsv", ["label", "tool", "step", "required", "status"],
                   [{"label": "r3", "tool": "t", "step": "s", "required": 1, "status": "TIMEOUT"}])
        rc, txt = run("verdict", "--agreement", self.p("agree.tsv"), "--runs", self.p("runs.tsv"))
        self.assertEqual(rc, 1, txt)
        self.assertIn("failed_runs=1", txt)
        self.write("stats.tsv", cm.STATS_HDR, [{"label": "y", "tool": "mupbwt", "bad": 0, "other": 3}])
        self.write("agree.tsv", cm.AGREE_HDR, [dict(ok, status="DISAGREE")])
        rc, txt = run("verdict", "--agreement", self.p("agree.tsv"), "--stats", self.p("stats.tsv"))
        self.assertEqual(rc, 1, txt)
        self.assertIn("VERDICT FAIL disagree=1 missing=0 malformed=0 countdef=1", txt)


class TestRealTools(Base):
    """outputs of the real tools on one synthetic panel (see module docstring)"""

    def real(self, *names):
        return [os.path.join(REAL, n) for n in names]

    def test_external_all_tools_identical(self):
        ref = None
        for tool, label, f in (("fp-pbwt", "sp", "fp_ext.txt"), ("pbwt", "pbwt", "pbwt_ext.txt"),
                               ("mupbwt", "mu", "mupbwt_ext.txt")):
            rc, txt, out = self.norm(tool, "ext", label, *self.real(f))
            self.assertEqual(rc, 0, txt)
            self.assertIn("records=65 other=0 zero_len=0 bad=0", txt)
            got = self.lines(out)
            if ref is None:
                ref = got
            self.assertEqual(got, ref, label)

    def test_internal_S_identical(self):
        _, _, a = self.norm("fp-pbwt", "S", "sp", *self.real("fp_S.txt"))
        _, _, b = self.norm("pbwt", "S", "pbwt", *self.real("pbwt_S.txt"))
        rc, txt, c = self.norm("parallel_pbwt", "S", "pp", *self.real("pp_S_0", "pp_S_1"))
        self.assertIn("records=406", txt)
        self.assertEqual(self.lines(a), self.lines(b))
        self.assertEqual(self.lines(a), self.lines(c))

    def test_internal_L_lastblock(self):
        _, _, a = self.norm("fp-pbwt", "L", "sp", *self.real("fp_L20.txt"))
        _, _, b = self.norm("pbwt", "L", "pbwt", *self.real("pbwt_L20.txt"))
        _, _, c = self.norm("parallel_pbwt", "L", "pp", *self.real("pp_L20_0", "pp_L20_1"))
        for lab, path in (("pbwt", b), ("pp", c)):
            rc, txt = run("cmp", "--setting", "int.L20", "--rule", "lastblock", "--a", "ours=" + a, "--b", lab + "=" + path,
                          "--tsv", self.p("agree.tsv"), "--sites", "80")
            self.assertEqual(rc, 0, txt)
            self.assertIn("n_a=44 n_b=41 only_a=3 only_b=0 status=OK_LASTBLOCK", txt)
        rc, txt = run("cmp", "--setting", "int.L20", "--rule", "refpair", "--a", "pbwt=" + b, "--b", "pp=" + c,
                      "--tsv", self.p("agree.tsv"))
        self.assertEqual(rc, 0, txt)
        self.assertIn("status=OK ", txt)


if __name__ == "__main__":
    unittest.main()
