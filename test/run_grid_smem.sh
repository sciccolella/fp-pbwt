#!/bin/bash
# Brute-force validation grid for external set-maximal matches (SMEMs, `-q QUERY`).
#
# usage: test/run_grid_smem.sh [MODE ...]     MODE: linear | linear+w | blockpar | stagpar | fillpar   (default: linear)
#        (linear+w is linear with the output-writer thread, -w)
# env:   BIN=path/to/fp-pbwt-bcf             (default: ./fp-pbwt-bcf of this repo)
#        THREADS="1 2 8"                     (default: $OMP_NUM_THREADS or 1)
#        TEST_WORK=dir                       (cache and temporary files; default test/work)
#        GRID_DIR=dir                        (default $TEST_WORK/smem_grid)
#        JOBS=8                              (parallel brute-force cache builds)
#        QUICK=1                             (smaller grid: Mp in {2,16,200}, Q in {2,64}, N in {1,2,64,65,129,257})
#        XFLAGS="-@ 2"                       (extra tool options appended to every run)
#        KINDS="mosaic lowdiv copies identical novel random"   (fixture kinds, see test/gen_smem.py)
#        NS_EDGE=1                           (N at the fillpar round edges instead of the default N list;
#                                             a round is 128 columns per thread, so use with THREADS="1 2 3")
#        NS="..."                            (explicit N list; wins over NS_EDGE)
#
# Full grid: Mp (panel haplotypes) in {2,16,200}; Q (query haplotypes) in {2,8,64,300} (diploid files: Q is even;
# Q > Mp occurs for Mp = 2, 16); N (sites) in {1,2,63,64,65,127,128,129,1000}.
# The brute force (test/brute_smem.py, straight from the definition) is cached per fixture.
# Per (mode, threads, fixture) it checks:
#   - output == brute force (cmp_matches.py setmax: ordered pairs, multiset)
#   - every line is MATCH\tQ\tP\tstart\tend\tlen, len = end - start > 0, end <= N, Q < nq, P < Mp
#   - -c totals == line count / sum of len of the text
#   - modes other than linear: byte-identical (cmp) to linear (1 thread) text
# Exit status 0 iff everything passed.
set -u
. "$(dirname "$0")/common.sh"
BIN="${BIN:-$REPO/fp-pbwt-bcf}"
GRID_DIR="${GRID_DIR:-$TEST_WORK/smem_grid}"
THREADS="${THREADS:-${OMP_NUM_THREADS:-1}}"
JOBS="${JOBS:-8}"
KINDS="${KINDS:-mosaic lowdiv copies identical novel random}"
MODES="${*:-linear}"
Mps="2 16 200"
Qs="2 8 64 300"
Ns="1 2 63 64 65 127 128 129 1000"
[ "${QUICK:-0}" = 1 ] && { Mps="2 16 200"; Qs="2 64"; Ns="1 2 64 65 129 257"; }
[ "${NS_EDGE:-0}" = 1 ] && Ns="127 128 129 255 256 257 383 384 385 511 512 513"
[ -n "${NS:-}" ] && Ns="$NS"

build_cache() { # Mp Q N seed kind
  local c="$GRID_DIR/cache/$1_$2_$3_$4_$5"
  [ -f "$c/done" ] && return 0
  mkdir -p "$c"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 "$T/gen_smem.py" "$1" "$2" "$3" "$4" "$5" "$c" &&
    python3 "$T/brute_smem.py" "$c/panel.vcf" "$c/query.vcf" > "$c/brute" &&
    touch "$c/done"
}
if [ "${1:-}" = "--cache" ]; then shift; build_cache "$@"; exit $?; fi

mkdir -p "$GRID_DIR/cache"
cells() { for kind in $KINDS; do for Mp in $Mps; do for Q in $Qs; do for N in $Ns; do echo "$Mp $Q $N 1 $kind"; done; done; done; done; }
echo "== building brute-force cache ($JOBS jobs) =="
cells | xargs -P "$JOBS" -n 5 "$0" --cache || { echo "CACHE BUILD FAILED"; exit 1; }

R="$GRID_DIR/run.$$"; mkdir -p "$R"; trap 'rm -rf "$R"' EXIT
fail=0; ncheck=0
check_fmt() { # file N nq Mp
  awk -v N="$2" -v nq="$3" -v mp="$4" 'BEGIN{FS="\t"; bad=0}
    !/^MATCH\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+$/ {bad++; next}
    !($6 == $5 - $4 && $6 > 0 && $5 <= N && $2 < nq && $3 < mp) {bad++}
    END{exit bad > 0}' "$1"
}
check_count() { # flags panel query mode textfile
  local got want
  got=$("$BIN" $1 -q "$3" -c "$4" "$2" 2>&1 >/dev/null | sed -n 's/^\[matches\] n=\([0-9]*\) sumlen=\([0-9]*\)$/\1 \2/p')
  want=$(awk -F'\t' '{n++; s+=$6} END{printf "%d %d", n, s}' "$5")
  [ "$got" = "$want" ]
}

for mode in $MODES; do for thr in $THREADS; do
  export OMP_NUM_THREADS=$thr
  m=${mode%%+*}; mflag=""; [ "$mode" = linear+w ] && mflag="-w"
  for kind in $KINDS; do for Mp in $Mps; do for Q in $Qs; do for N in $Ns; do
    c="$GRID_DIR/cache/${Mp}_${Q}_${N}_1_${kind}"
    flags="-S${mflag:+ $mflag}${XFLAGS:+ $XFLAGS}"
    out="$R/out"
    tag="$mode t=$thr Mp=$Mp Q=$Q N=$N $kind $flags"
    ncheck=$((ncheck + 1))
    if ! "$BIN" $flags -q "$c/query.vcf" -o "$out" "$m" "$c/panel.vcf" 2>"$R/err"; then
      echo "FAIL (exit) $tag"; cat "$R/err"; fail=$((fail + 1)); continue; fi
    if ! res=$(python3 "$T/cmp_matches.py" setmax "$out" "$c/brute"); then
      echo "FAIL (brute) $tag"; echo "$res" | head -20; fail=$((fail + 1)); continue; fi
    if ! check_fmt "$out" "$N" "$(( Q + (Q & 1) ))" "$(( Mp + (Mp & 1) ))"; then
      echo "FAIL (format) $tag"; fail=$((fail + 1)); continue; fi
    if ! check_count "-S${XFLAGS:+ $XFLAGS}" "$c/panel.vcf" "$c/query.vcf" "$m" "$out"; then
      echo "FAIL (-c totals) $tag"; fail=$((fail + 1)); continue; fi
    if [ "$mode" != linear ]; then
      OMP_NUM_THREADS=1 "$BIN" -S -q "$c/query.vcf" -o "$R/out.lin" linear "$c/panel.vcf" 2>/dev/null
      if ! cmp -s "$out" "$R/out.lin"; then
        echo "FAIL (not byte-identical to linear) $tag"; fail=$((fail + 1)); continue; fi
    fi
    echo "ok   $tag  ($(wc -l < "$out") records)"
  done; done; done; done
done; done

echo "== $ncheck checks, $fail failed =="
[ $fail -eq 0 ]
