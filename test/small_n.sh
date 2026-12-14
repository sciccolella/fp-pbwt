#!/bin/bash
# Small-panel DUMP check of the no-match PBWT modes against `linear`.
#
# usage: test/small_n.sh [MODE ...]                (default: blockpar stagpar fillpar)
# env:   BIN=path/to/fp-pbwt-bcf                  (default: ./fp-pbwt-bcf of this repo)
#        NS="1 2 ... 70"                           (record counts; default 1..70)
#        QUICK=1                                   (NS = 1 2 3 4 31 32 33 63 64 65 66 70)
#        MS="2 6 16 200"                           (haplotype counts, even: the panels are diploid)
#        THREADS="1 2 8"                           (OMP_NUM_THREADS values)
#        DECOMP="0 2"                              (-@ values; 0 = no -@)
#        MATCH=1                                   (also check the match path's DUMP, -S -o /dev/null)
#        TEST_WORK=dir                             (temporary files; default test/work)
#        SN_DIR=dir                                (panel cache + temporary files; default $TEST_WORK/small_n)
#        JOBS=4                                    (panels checked in parallel)
#        HTSLIB=dir                                (HTSlib prefix, see test/common.sh)
#        XS=path                                   (extract_bcf_subset binary; default ./extract_bcf_subset,
#                                                   built by `make extract_bcf_subset`)
#
# Panels: test/gen_vcf.py M N 1, converted to BCF (BGZF, so -@ has blocks to decompress) with
# extract_bcf_subset (the repo's helper).  N is the number of records (PBWT
# columns), M the number of haplotypes (PBWT rows).  The window modes read 64 columns at a
# time, so N = 1..70 covers N < 64, the first window's edge (63, 64, 65) and a partial
# second window.
#
# Per panel, the reference is `linear ... DUMP` with OMP_NUM_THREADS=1 and no -@.  Per
# (mode, threads, -@) it checks:
#   - exit status 0;
#   - dumpcheck.py (repo root; matches lines by row index): 0 wrong rows; blockpar has every row,
#     stagpar every row but 0 (stagpar's DUMP never prints column 0);
#   - byte identity: blockpar == linear, fillpar == linear; stagpar == linear without line 0 and, for N >= 64,
#     with line 63 printed twice (once by the prologue, once by round 0's lane 0);
#   - MATCH=1: `-S -o /dev/null MODE FILE DUMP` prints the same dump (linear included).
# Exit status 0 iff everything passed.
set -u
. "$(dirname "$0")/common.sh"
BIN="${BIN:-$REPO/fp-pbwt-bcf}"
if [ "${QUICK:-0}" = 1 ]; then NS_DEF="1 2 3 4 31 32 33 63 64 65 66 70"; else NS_DEF="$(seq -s ' ' 1 70)"; fi
NS="${NS:-$NS_DEF}"
MS="${MS:-2 6 16 200}"
THREADS="${THREADS:-1 2 8}"
DECOMP="${DECOMP:-0 2}"
MATCH="${MATCH:-1}"
SN_DIR="${SN_DIR:-$TEST_WORK/small_n}"
JOBS="${JOBS:-4}"
XS="${XS:-$REPO/extract_bcf_subset}"
export BIN XS NS MS THREADS DECOMP MATCH SN_DIR

# one panel: all modes x threads x -@ for (M, N); prints ok/FAIL lines
if [ "${1:-}" = "--one" ]; then
  M=$2; N=$3; shift 3; MODES="$*"
  P="$SN_DIR/panels/p_${M}_${N}.bcf"
  R="$SN_DIR/run.$M.$N.$$"; mkdir -p "$R"; trap 'rm -rf "$R"' EXIT
  if [ ! -s "$P" ]; then
    OMP_NUM_THREADS=1 python3 "$REPO/test/gen_vcf.py" "$M" "$N" 1 "$R/p.vcf" &&
      "$XS" "$R/p.vcf" "$R/p.bcf" "$N" >/dev/null 2>&1 &&
      mv "$R/p.bcf" "$P" || { echo "FAIL (panel) M=$M N=$N"; exit 1; }
  fi
  OMP_NUM_THREADS=1 "$BIN" linear "$P" DUMP > "$R/lin" 2>/dev/null ||
    { echo "FAIL (linear exit) M=$M N=$N"; exit 1; }
  [ "$(wc -l < "$R/lin")" -eq "$N" ] || { echo "FAIL (linear lines) M=$M N=$N"; exit 1; }
  awk 'NR > 1 {print} NR == 64 {print}' "$R/lin" > "$R/lin.stag"
  fail=0
  for mode in $MODES; do for thr in $THREADS; do for dc in $DECOMP; do
    at=""; [ "$dc" != 0 ] && at="-@ $dc"
    tag="$mode M=$M N=$N t=$thr ${at:-no-@}"
    if ! OMP_NUM_THREADS=$thr "$BIN" $at "$mode" "$P" DUMP > "$R/out" 2>"$R/err"; then
      echo "FAIL (exit) $tag"; head -3 "$R/err"; fail=1; continue; fi
    res=$(python3 "$REPO/dumpcheck.py" "$R/lin" "$R/out" 2>/dev/null | tr '\r' '\n')
    wrong=$(echo "$res" | sed -n 's/^  wrong: //p')
    checked=$(echo "$res" | sed -n 's/^checked: //p')
    miss=$(echo "$res" | sed -n 's/^  lg-sm: //p')
    case $mode in
      stagpar) want_checked=$((N - 1)); want_miss="{0}"; exp="$R/lin.stag" ;;
      *) want_checked=$N; want_miss="set()"; exp="$R/lin" ;;
    esac
    if [ "$wrong" != 0 ] || [ "$checked" != "$want_checked" ] || [ "$miss" != "$want_miss" ]; then
      echo "FAIL (dumpcheck: checked=$checked wrong=$wrong missing=$miss) $tag"; fail=1; continue; fi
    if ! cmp -s "$R/out" "$exp"; then echo "FAIL (bytes) $tag"; fail=1; continue; fi
    if [ "$MATCH" = 1 ]; then
      if ! OMP_NUM_THREADS=$thr "$BIN" $at -S -o /dev/null "$mode" "$P" DUMP > "$R/mout" 2>/dev/null ||
        ! cmp -s "$R/mout" "$exp"; then echo "FAIL (match-path DUMP) $tag"; fail=1; continue; fi
    fi
    echo "ok   $tag"
  done; done; done
  if [ "$MATCH" = 1 ]; then # the match path of linear itself
    if ! OMP_NUM_THREADS=1 "$BIN" -S -o /dev/null linear "$P" DUMP > "$R/mout" 2>/dev/null ||
      ! cmp -s "$R/mout" "$R/lin"; then echo "FAIL (match-path DUMP) linear M=$M N=$N"; fail=1
    else echo "ok   linear -S M=$M N=$N"; fi
  fi
  exit $fail
fi

MODES="${*:-blockpar stagpar fillpar}"
mkdir -p "$SN_DIR/panels"
[ -x "$XS" ] || { echo "$XS is missing: run 'make extract_bcf_subset' first"; exit 1; }
LOG="$SN_DIR/log.$$"
for M in $MS; do for N in $NS; do echo "$M $N"; done; done |
  xargs -P "$JOBS" -L 1 sh -c 'exec "$0" --one $1 $2 '"$MODES" "$0" > "$LOG"
nok=$(grep -c '^ok' "$LOG"); nfail=$(grep -c '^FAIL' "$LOG")
grep -v '^ok' "$LOG"
echo "== small_n: modes [$MODES], M in [$MS], N in [$(echo $NS | awk '{print $1".."$NF}')]," \
  "threads [$THREADS], -@ [$DECOMP], match-path DUMP $([ "$MATCH" = 1 ] && echo on || echo off):" \
  "$nok ok, $nfail failed =="
rm -f "$LOG"
[ "$nfail" -eq 0 ]
