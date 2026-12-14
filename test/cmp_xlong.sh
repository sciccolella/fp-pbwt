#!/bin/bash
# Brute-force validation grid for external L-long matches (`-q QUERY -L LEN`).
#
# usage: test/cmp_xlong.sh                      (BIN from the environment, or ./fp-pbwt-bcf of this repo)
# env:   BIN=path/to/fp-pbwt-bcf
#        TEST_WORK=dir                         (default test/work)
#        GRID_DIR=dir                          (fixture + brute-force cache and temporary files; default $TEST_WORK/xlong/grid)
#        REPRO_DIR=dir                         (on a failure: inputs, command, diff of the first failing check of a
#                                               case; default $TEST_WORK/xlong/repro)
#        JOBS=4                                (cases in parallel; every run uses <= 8 threads)
#        QUICK=1                               (fewer Mp / Q / N / L values and one seed)
#        KINDS="mosaic lowdiv copies identical novel random allequal allzero exact edges"
#        MPS="2 16 64" QS="2 8 32" NS="1 2 63 64 65 129 257" SEEDS="1 2"   (override the grids)
# needs: bcftools on PATH (BCFTOOLS=path to override) to write and read the BCF fixtures.
#
# Cases: (Mp panel haplotypes, Q query haplotypes (diploid files: even), N sites, seed, kind) x L, with L in
#   {1, 2, 5, 40, N/2, N, N+1, 4294967295} (deduplicated, L >= 1).
# Per case and L the binary is run on BCF inputs with every mode that accepts -q:
#   linear, linear -w, blockpar (2 threads), stagpar (2 threads), fillpar (1, 2, 3, 8 threads)
#   x {text, -c}; plus -@ 2 (decompression threads) for linear, stagpar (2), fillpar (3), and VCF inputs for linear and fillpar (3).
#   (-@ 0 is not a valid value: "off" is the default, i.e. the flag omitted.)
# Checks:
#   text:  sorted records == test/brute_xlong.py (multiset, so duplicates and missing records both fail);
#          every line is MATCH\tq\th\tstart\tend\tlen with len = end - start >= L, end <= N, q < Q, h < Mp;
#          text of every mode / thread count / -@ / input format is byte-identical (unsorted) to `linear`'s
#   -c:    "[matches] n=<n> sumlen=<s>" == n, sum(len) of the brute force
#   once per L = 1 case: `-q -S` (linear) vs `-q -L 1`: test/check_xlong_smem.py (containment + characterization)
#   once: argument errors (-L 0, -L 4294967296, -@ 0, sampled -q -L, -S with -L, missing -L value) exit non-zero.
# Exit status 0 iff every check passed.  Prints a summary with counts per category.
set -u
. "$(dirname "$0")/common.sh"
export BIN="${BIN:-$REPO/fp-pbwt-bcf}"
export GRID_DIR="${GRID_DIR:-$TEST_WORK/xlong/grid}"
export REPRO_DIR="${REPRO_DIR:-$TEST_WORK/xlong/repro}"
export T BCFTOOLS="${BCFTOOLS:-bcftools}"
JOBS="${JOBS:-4}"
KINDS="${KINDS:-mosaic lowdiv copies identical novel random allequal allzero exact edges}"
MPS="${MPS:-2 16 64}"; QS="${QS:-2 8 32}"; NS="${NS:-1 2 63 64 65 129 257}"; SEEDS="${SEEDS:-1 2}"
[ "${QUICK:-0}" = 1 ] && { MPS="2 16"; QS="2 8"; NS="1 63 64 65 129"; SEEDS="1"; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# ---- one case: fixture (cached), brute force for all L (cached), all runs ----
run_case() { # Mp Q N seed kind
  local Mp=$1 Q=$2 N=$3 seed=$4 kind=$5
  local id="${Mp}_${Q}_${N}_${seed}_${kind}" c="$GRID_DIR/cache/${Mp}_${Q}_${N}_${seed}_${kind}"
  local Ls; Ls=$(printf '%s\n' 1 2 5 40 $((N / 2)) "$N" $((N + 1)) 4294967295 | awk '$1 >= 1 && !s[$1]++' | tr '\n' ' ')
  local R="$GRID_DIR/run/$id"; rm -rf "$R"; mkdir -p "$R" "$c"
  local log="$GRID_DIR/log/$id"; : > "$log"
  if [ ! -f "$c/done" ]; then
    python3 "$T/gen_xlong.py" "$Mp" "$Q" "$N" "$seed" "$kind" "$c" --bcf &&
      python3 "$T/brute_xlong.py" "$c/panel.vcf" "$c/query.vcf" "$(echo $Ls | tr ' ' ',')" "$c/brute" &&
      touch "$c/done" || { echo "FAIL (fixture/brute) $id" >> "$log"; return 1; }
  fi
  local MpE=$(( Mp + (Mp & 1) )) QE=$(( Q + (Q & 1) ))
  local L lc tag fails=0
  # failing check: log it and save the first reproducer of this case
  fail() { # tag cmd outfile reference
    echo "FAIL $1" >> "$log"; fails=$((fails + 1))
    if [ $fails = 1 ]; then
      local d="$REPRO_DIR/$id.L$L.$$"; mkdir -p "$d"
      cp "$c/panel.vcf" "$c/query.vcf" "$c/panel.bcf" "$c/query.bcf" "$c/brute.L$L" "$d/"
      echo "$2" > "$d/cmd.txt"
      [ -n "${3:-}" ] && [ -f "$3" ] && cp "$3" "$d/ours.txt"
      { echo "# tag: $1"; [ -n "${3:-}" ] && [ -f "$3" ] && [ -n "${4:-}" ] && diff "$3" "$4" | head -40; } > "$d/diff.txt" 2>&1
    fi
  }
  for L in $Ls; do
    if   [ "$L" = 1 ]; then lc=L1
    elif [ "$L" = "$N" ]; then lc=LN
    elif [ "$L" -gt "$N" ]; then lc=Lgt
    else lc=Lmid; fi
    [ "$L" = 4294967295 ] && lc=Lmax
    local B="$c/brute.L$L"
    local bn bs; bn=$(wc -l < "$B"); bs=$(awk -F'\t' '{s+=$6} END{print s+0}' "$B")
    # run spec: mode|extra flags|threads|input fmt|atflag
    local spec
    for spec in "linear||1|bcf|" "linear|-w|1|bcf|" "blockpar||2|bcf|" "stagpar||2|bcf|" \
                "fillpar||1|bcf|" "fillpar||2|bcf|" "fillpar||3|bcf|" "fillpar||8|bcf|" \
                "linear||1|bcf|2" "stagpar||2|bcf|2" "fillpar||3|bcf|2" \
                "linear||1|vcf|" "fillpar||3|vcf|"; do
      IFS='|' read -r mode xf thr fmt at <<< "$spec"
      local args="-q $c/query.$fmt -L $L $xf${at:+ -@ $at}"
      tag="kind=$kind Mp=$Mp Q=$Q N=$N seed=$seed L=$L lc=$lc mode=$mode${xf:+$xf} T=$thr in=$fmt at=${at:-0}"
      # text
      local out="$R/out" cmd="OMP_NUM_THREADS=$thr $BIN $args -o OUT $mode $c/panel.$fmt"
      if ! OMP_NUM_THREADS=$thr "$BIN" $args -o "$out" "$mode" "$c/panel.$fmt" 2> "$R/err"; then
        fail "(exit) text $tag" "$cmd" ""; cat "$R/err" >> "$log"
      else
        LC_ALL=C sort "$out" > "$R/sorted"
        if ! cmp -s "$R/sorted" "$B"; then fail "(brute) text $tag" "$cmd" "$R/sorted" "$B"
        elif ! awk -v N="$N" -v nq="$QE" -v mp="$MpE" -v L="$L" 'BEGIN{FS="\t"; bad=0}
              !/^MATCH\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+\t[0-9]+$/ {bad++; next}
              !($6 == $5 - $4 && $6 >= L && $5 <= N && $4 < $5 && $2 < nq && $3 < mp) {bad++}
              END{exit bad > 0}' "$out"; then fail "(format) text $tag" "$cmd" "$out"
        elif [ "$spec" != "linear||1|bcf|" ] && ! cmp -s "$out" "$R/lin"; then
          fail "(not byte-identical to linear) text $tag" "$cmd" "$out" "$R/lin"
        else
          [ "$spec" = "linear||1|bcf|" ] && cp "$out" "$R/lin"   # reference for the byte-identity checks (first spec)
          echo "ok text $tag n=$bn" >> "$log"
        fi
      fi
      # -c totals
      cmd="OMP_NUM_THREADS=$thr $BIN $args -c $mode $c/panel.$fmt"
      local got; got=$(OMP_NUM_THREADS=$thr "$BIN" $args -c "$mode" "$c/panel.$fmt" 2>&1 >/dev/null |
                       sed -n 's/^\[matches\] n=\([0-9]*\) sumlen=\([0-9]*\)$/\1 \2/p')
      if [ "$got" != "$bn $bs" ]; then fail "(-c totals: got '$got', want '$bn $bs') count $tag" "$cmd" ""
      else echo "ok count $tag n=$bn" >> "$log"; fi
    done
    # SMEM property, once per L = 1
    if [ "$L" = 1 ]; then
      tag="kind=$kind Mp=$Mp Q=$Q N=$N seed=$seed L=1 lc=L1 mode=smem-vs-long1"
      if OMP_NUM_THREADS=1 "$BIN" -S -q "$c/query.bcf" -o "$R/smem" linear "$c/panel.bcf" 2> "$R/err" &&
         python3 "$T/check_xlong_smem.py" "$R/smem" "$B" > "$R/prop" 2>&1; then
        echo "ok smemprop $tag $(cat "$R/prop")" >> "$log"
      else fail "(smem property) smemprop $tag" "check_xlong_smem.py <($BIN -S -q query.bcf linear panel.bcf) brute.L1" "$R/smem" "$B"; cat "$R/prop" >> "$log"; fi
    fi
  done
  rm -rf "$R"
  [ $fails = 0 ]
}
if [ "${1:-}" = "--case" ]; then shift; run_case "$@"; exit $?; fi

mkdir -p "$GRID_DIR/cache" "$GRID_DIR/log" "$GRID_DIR/run" "$REPRO_DIR"
[ -x "$BIN" ] || { echo "no binary at $BIN"; exit 2; }
echo "binary: $BIN ($(md5sum < "$BIN" | cut -c1-12))"
rm -f "$GRID_DIR"/log/*

# ---- argument errors (negative tests) ----
negfail=0; nneg=0
Pq="$GRID_DIR/neg"; mkdir -p "$Pq"
python3 "$T/gen_xlong.py" 4 2 10 1 mosaic "$Pq" --bcf
python3 "$T/gen_xlong.py" 4 2 11 1 mosaic "$Pq/n11" --bcf   # query with one more site than the panel
neg() { # description, args...
  local d=$1; shift; nneg=$((nneg + 1))
  if "$BIN" "$@" > /dev/null 2>&1; then echo "FAIL (accepted) neg: $d"; negfail=$((negfail + 1)); else echo "ok neg: $d"; fi
}
neg "-L 0"                 -q "$Pq/query.bcf" -L 0 linear "$Pq/panel.bcf"
neg "-L 4294967296"        -q "$Pq/query.bcf" -L 4294967296 linear "$Pq/panel.bcf"
neg "-@ 0"                 -q "$Pq/query.bcf" -L 3 -@ 0 linear "$Pq/panel.bcf"
neg "sampled -q -L"        -q "$Pq/query.bcf" -L 3 sampled "$Pq/panel.bcf"
neg "-S with -L"           -q "$Pq/query.bcf" -S -L 3 linear "$Pq/panel.bcf"
neg "-L without value"     -q "$Pq/query.bcf" linear "$Pq/panel.bcf" -L
neg "-w with fillpar"      -q "$Pq/query.bcf" -L 3 -w fillpar "$Pq/panel.bcf"
neg "-o with -c"           -q "$Pq/query.bcf" -L 3 -c -o "$Pq/o" linear "$Pq/panel.bcf"
neg "query has more sites" -q "$Pq/n11/query.bcf" -L 3 linear "$Pq/panel.bcf"
neg "query has fewer sites" -q "$Pq/query.bcf" -L 3 linear "$Pq/n11/panel.bcf"

# ---- the grid ----
cases() { for kind in $KINDS; do for Mp in $MPS; do for Q in $QS; do for N in $NS; do for seed in $SEEDS; do
  echo "$Mp $Q $N $seed $kind"; done; done; done; done; done; }
ncases=$(cases | wc -l)
echo "== $ncases cases, JOBS=$JOBS =="
cases | xargs -P "$JOBS" -L 1 "$0" --case
cat "$GRID_DIR"/log/* > "$GRID_DIR/all.log"
nok=$(grep -c '^ok ' "$GRID_DIR/all.log"); nfail=$(grep -c '^FAIL' "$GRID_DIR/all.log")
grep '^FAIL' "$GRID_DIR/all.log" | head -20

echo "== checks passed per kind =="
grep '^ok ' "$GRID_DIR/all.log" | sed -n 's/.* kind=\([a-z]*\) .*/\1/p' | sort | uniq -c | awk '{printf "  %-10s %d\n", $2, $1}'
echo "== checks passed per L class (L1: L=1, Lmid: 1<L<N, LN: L=N, Lgt: N<L<2^32-1, Lmax: L=4294967295) =="
grep '^ok ' "$GRID_DIR/all.log" | sed -n 's/.* lc=\([A-Za-z0-9]*\) .*/\1/p' | sort | uniq -c | awk '{printf "  %-6s %d\n", $2, $1}'
echo "== checks passed per mode / threads / -@ / input =="
grep '^ok \(text\|count\)' "$GRID_DIR/all.log" | sed -n 's/.* mode=\([^ ]*\) T=\([0-9]*\) in=\([a-z]*\) at=\([0-9]*\).*/\1 T=\2 in=\3 -@\4/p' | sort | uniq -c | awk '{printf "  %-10s %-4s %-7s %-4s %d\n", $2, $3, $4, $5, $1}'
echo "== checks passed per output type =="
for t in text count smemprop; do echo "  $t $(grep -c "^ok $t " "$GRID_DIR/all.log")"; done
echo "  neg $((nneg - negfail))/$nneg"
echo "== distinct (case, L) pairs: $(grep -c '^ok smemprop' "$GRID_DIR/all.log") with L=1; records checked: $(grep '^ok text ' "$GRID_DIR/all.log" | sed -n 's/.* n=\([0-9]*\)$/\1/p' | awk '{s+=$1} END{print s+0}') (summed over text runs) =="
tot=$((nok + nneg - negfail))
echo "== $((nok + nfail + nneg)) checks, $((nfail + negfail)) failed ($ncases cases) =="
[ $((nfail + negfail)) -eq 0 ]
