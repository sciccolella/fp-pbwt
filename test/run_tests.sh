#!/bin/bash
# Correctness test suite of fp-pbwt (what `make test` runs).  Every check compares the program against a
# brute-force implementation written straight from the definitions (test/brute_*.py, no PBWT, numpy only),
# or against the `linear` mode of the same binary.  Details: test/README.md.
#
# usage: make test                       (builds the binaries, then runs this script with QUICK=1)
#        bash test/run_tests.sh          (needs ./fp-pbwt-bcf; run `make` first)
#        QUICK=0 bash test/run_tests.sh  (full grids, much longer)
# env:   QUICK=1           small grids (default); QUICK=0 for the full grids
#        THREADS="1 4"     OMP thread counts tried by the parallel modes (default "1 4", clipped to the number of cores)
#        JOBS=4            parallel helper processes (fixture generation, independent cases)
#        TEST_WORK=dir     fixtures and logs (default test/work; safe to delete)
#        BIN=path          fp-pbwt-bcf to test (default ./fp-pbwt-bcf)
#        HTSLIB=dir        HTSlib prefix if the binary was built with HTSLIB=dir (see test/common.sh)
#        STAGES="unit tools grid smem xlong smalln errs"   run only some of the stages
# needs: python3 with numpy, bcftools on PATH (for the external L-long stage), the helper `extract_bcf_subset`
#        (`make extract_bcf_subset`).
# Prints one PASS/FAIL line per stage with its wall time and a final summary; the exit status is nonzero if any
# stage failed.  The log of every stage is $TEST_WORK/logs/<stage>.log.
set -u
. "$(dirname "$0")/common.sh"
export BIN="${BIN:-$REPO/fp-pbwt-bcf}"
export QUICK="${QUICK:-1}"
export TEST_WORK
export JOBS="${JOBS:-4}"
STAGES="${STAGES:-unit tools grid smem xlong smalln errs}"

if [ ! -x "$BIN" ]; then
  echo "$BIN not found: run make first (make HTSLIB=/path/to/htslib if HTSlib is not installed system-wide)"
  exit 2
fi
for tool in python3; do
  command -v "$tool" > /dev/null || { echo "$tool not found on PATH"; exit 2; }
done
python3 -c 'import numpy' 2> /dev/null || { echo "python3 needs numpy"; exit 2; }
if [[ " $STAGES " == *" xlong "* ]] && ! command -v "${BCFTOOLS:-bcftools}" > /dev/null; then
  echo "bcftools not found on PATH (needed by the xlong stage; set BCFTOOLS=path or drop the stage from STAGES)"
  exit 2
fi
if [[ " $STAGES " == *" smalln "* ]] && [ ! -x "$REPO/extract_bcf_subset" ]; then
  echo "$REPO/extract_bcf_subset not found: run make extract_bcf_subset (or make test)"
  exit 2
fi

# thread counts: default "1 4", every value clipped to the number of cores, duplicates removed
NCPU=$(nproc 2> /dev/null || echo 1)
clip() { local t out=""; for t in $1; do [ "$t" -gt "$NCPU" ] && t=$NCPU; case " $out " in *" $t "*) ;; *) out="$out $t";; esac; done; echo $out; }
export THREADS="$(clip "${THREADS:-1 4}")"
MAXT=$(echo $THREADS | tr ' ' '\n' | sort -n | tail -1)
FIRST=$(echo $THREADS | cut -d' ' -f1)
echo "fp-pbwt tests: $("$BIN" --version 2>&1 | head -1); QUICK=$QUICK THREADS='$THREADS' JOBS=$JOBS work=$TEST_WORK"

mkdir -p "$TEST_WORK/logs"
nfail=0; npass=0; summary=""
stage() { # name description command...
  local name=$1 desc=$2; shift 2
  [[ " $STAGES " == *" $name "* ]] || return 0
  local log="$TEST_WORK/logs/$name.log" t0=$SECONDS rc
  printf '%-7s %-52s ' "$name" "$desc"
  "$@" > "$log" 2>&1; rc=$?
  local dt=$((SECONDS - t0))
  if [ $rc -eq 0 ]; then
    echo "PASS (${dt}s)"; npass=$((npass + 1))
  else
    echo "FAIL (${dt}s, exit $rc)  see $log"; nfail=$((nfail + 1))
    grep -a -E '^(FAIL|DIFF)' "$log" | head -5 | sed 's/^/        /'
    tail -n 3 "$log" | sed 's/^/        /'
  fi
  summary="$summary$name:$([ $rc -eq 0 ] && echo PASS || echo FAIL)(${dt}s) "
}

unit() {
  if [ ! -x "$T/test_fmt" ] || [ ! -x "$T/test_sort" ]; then
    make -s -C "$REPO" test-unit || return 1
  else
    "$T/test_fmt" && "$T/test_sort"
  fi
}
# match kernels (-L, -S) of every mode vs the brute force; modes other than linear must also be byte-identical to linear
grid() {
  THREADS="$FIRST" bash "$T/run_grid.sh" linear &&
    bash "$T/run_grid.sh" blockpar stagpar fillpar
}
smem() {
  THREADS="$FIRST" bash "$T/run_grid_smem.sh" linear linear+w &&
    bash "$T/run_grid_smem.sh" blockpar stagpar fillpar
}
xlong() { bash "$T/cmp_xlong.sh"; }
smalln() {
  # PBWT arrays (DUMP) of the window modes vs linear on tiny panels; the thread counts are capped for speed
  THREADS="$THREADS" bash "$T/small_n.sh" blockpar stagpar fillpar
}
tools() { python3 -I "$T/test_compare_matches.py"; }
errs() { OMP_NUM_THREADS="$MAXT" bash "$T/errs_smem.sh"; }

stage unit   "unit tests (format writer, sort kernels)"        unit
stage tools  "unit tests of the match-file comparison tool"      tools
stage grid   "-L / -S matches vs brute force, all modes"       grid
stage smem   "external SMEMs (-q) vs brute force, all modes"   smem
stage xlong  "external L-long matches (-q -L) vs brute force"  xlong
stage smalln "PBWT arrays (DUMP) of window modes vs linear"    smalln
stage errs   "command-line and input errors of -q"             errs

echo "== $npass stage(s) passed, $nfail failed: $summary=="
[ $nfail -eq 0 ]
