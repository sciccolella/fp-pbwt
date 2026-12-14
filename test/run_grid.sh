#!/bin/bash
# Brute-force validation grid for the pairwise match kernels (-L LEN and -S, within one panel).
#
# usage: test/run_grid.sh [MODE ...]          MODE: linear | blockpar | stagpar | fillpar   (default: linear)
# env:   BIN=path/to/fp-pbwt-bcf             (default: ./fp-pbwt-bcf of this repo)
#        THREADS="1 2 8"                     (default: $OMP_NUM_THREADS or 1)
#        TEST_WORK=dir                       (cache and temporary files; default test/work)
#        GRID_DIR=dir                        (default $TEST_WORK/grid)
#        JOBS=8                              (parallel brute-force cache builds)
#        QUICK=1                             (smaller grid: M in {2,16,200}, N in {1,64,65,129,1000}, L in {1,5,64,200},
#                                             one seed, without M=200 x N=1000)
#        XFLAGS="-@ 2"                       (extra tool options appended to every run, e.g. decompression threads)
#
# Full grid: M (haplotypes) in {2,4,16,200}, N (sites) in {1,63,64,65,127,128,129,1000},
# long-match length L in {1,5,63,64,65,200} plus set-maximal (-S).  M is even because gen_vcf.py writes
# diploid VCFs (M = 2 is the minimum).  Seeds: 3 per cell for M<=16, 2 for M=200 (N<=129), 1 for M=200 x N=1000.
# The sizes sit around the 64-column window of the blocked modes.
#
# The brute force (test/brute_matches.py, straight from the definition) is the specification.  It is cached per
# panel in $GRID_DIR/cache/M_N_seed/: `long 1` once (the maximal intervals do not depend on L, so `long L` is
# exactly its subset with len >= L) and `setmax` once.
#
# Per (mode, threads, panel) it checks:
#   - long L / setmax output == brute force (cmp_matches.py: long unordered, setmax ordered)
#   - every line is exactly MATCH\tA\tB\tstart\tend\tlen with len = end - start > 0, end <= N
#   - -c totals ([matches] n=.. sumlen=..) == line count / sum of len of the text output
#   - modes other than linear: byte-identical (cmp) to linear's output
# Exit status 0 iff everything passed.
set -u
. "$(dirname "$0")/common.sh"
BIN="${BIN:-$REPO/fp-pbwt-bcf}"
GRID_DIR="${GRID_DIR:-$TEST_WORK/grid}"
THREADS="${THREADS:-${OMP_NUM_THREADS:-1}}"
JOBS="${JOBS:-8}"
MODES="${*:-linear}"
Ms="2 4 16 200"
Ns="1 63 64 65 127 128 129 1000"
Ls="1 5 63 64 65 200"
[ "${QUICK:-0}" = 1 ] && { Ms="2 16 200"; Ns="1 64 65 129 1000"; Ls="1 5 64 200"; }

seeds_for() { # M N
  if [ "${QUICK:-0}" = 1 ]; then
    [ "$1" -ge 200 ] && [ "$2" -ge 1000 ] && return   # QUICK: skip M=200 x N=1000 (millions of L=1 records)
    echo 1; return
  fi
  if [ "$1" -le 16 ]; then echo "1 2 3"
  elif [ "$2" -le 129 ]; then echo "1 2"
  else echo 1; fi
}

build_cache() { # M N seed
  local c="$GRID_DIR/cache/$1_$2_$3"
  [ -f "$c/done" ] && return 0
  mkdir -p "$c"
  python3 "$T/gen_vcf.py" "$1" "$2" "$3" "$c/p.vcf" &&
    python3 "$T/brute_matches.py" "$c/p.vcf" long 1 > "$c/long1" &&
    python3 "$T/brute_matches.py" "$c/p.vcf" setmax > "$c/setmax" &&
    touch "$c/done"
}

if [ "${1:-}" = "--cache" ]; then shift; build_cache "$@"; exit $?; fi

mkdir -p "$GRID_DIR/cache"
echo "== building brute-force cache ($JOBS jobs) =="
for M in $Ms; do for N in $Ns; do for s in $(seeds_for $M $N); do
  echo "$M $N $s"; done; done; done |
  xargs -P "$JOBS" -n 3 "$0" --cache || { echo "CACHE BUILD FAILED"; exit 1; }

R="$GRID_DIR/run.$$"  # per-invocation temporary files, removed on exit
mkdir -p "$R"; trap 'rm -rf "$R"' EXIT
fail=0; ncheck=0
check_fmt() { # file N
  awk -v N="$2" 'BEGIN{FS="\t"; bad=0}
    !/^MATCH\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+$/ {bad++; next}
    !($6 == $5 - $4 && $6 > 0 && $5 <= N) {bad++}
    END{exit bad > 0}' "$1"
}
check_count() { # flags vcf mode textfile
  local got want
  got=$("$BIN" $1 -c "$3" "$2" 2>&1 >/dev/null | sed -n 's/^\[matches\] n=\([0-9]*\) sumlen=\([0-9]*\)$/\1 \2/p')
  want=$(awk -F'\t' '{n++; s+=$6} END{printf "%d %d", n, s}' "$4")
  [ "$got" = "$want" ]
}

for mode in $MODES; do for thr in $THREADS; do
  export OMP_NUM_THREADS=$thr
  for M in $Ms; do for N in $Ns; do for s in $(seeds_for $M $N); do
    c="$GRID_DIR/cache/${M}_${N}_${s}"
    for algo in setmax $Ls; do
      if [ $algo = setmax ]; then flags="-S${XFLAGS:+ $XFLAGS}"; kind=setmax; br="$c/setmax"
      else flags="-L $algo${XFLAGS:+ $XFLAGS}"; kind=long; br="$R/br.long"
        awk -F'\t' -v L=$algo '$6 >= L' "$c/long1" > "$br"; fi
      out="$R/out.$mode"
      tag="$mode t=$thr M=$M N=$N seed=$s $flags"
      ncheck=$((ncheck + 1))
      if ! "$BIN" $flags -o "$out" "$mode" "$c/p.vcf" 2>"$R/err"; then
        echo "FAIL (exit) $tag"; cat "$R/err"; fail=$((fail + 1)); continue; fi
      if ! res=$(python3 "$T/cmp_matches.py" $kind "$out" "$br"); then
        echo "FAIL (brute) $tag"; echo "$res" | head -20; fail=$((fail + 1)); continue; fi
      if ! check_fmt "$out" "$N"; then echo "FAIL (format) $tag"; fail=$((fail + 1)); continue; fi
      if ! check_count "$flags" "$c/p.vcf" "$mode" "$out"; then
        echo "FAIL (-c totals) $tag"; fail=$((fail + 1)); continue; fi
      if [ "$mode" != linear ]; then
        OMP_NUM_THREADS=1 "$BIN" $flags -o "$R/out.lin" linear "$c/p.vcf" 2>/dev/null
        if ! cmp -s "$out" "$R/out.lin"; then
          echo "FAIL (not byte-identical to linear) $tag"; fail=$((fail + 1)); continue; fi
      fi
      echo "ok   $tag  ($(wc -l < "$out") records)"
    done
  done; done; done
done; done

echo "== $ncheck checks, $fail failed =="
[ $fail -eq 0 ]
