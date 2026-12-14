#!/bin/bash
# Runs fp-pbwt on the tiny inputs of this directory and compares the output with the expected files.
#   bash examples/run.sh            (from the repository root, after `make`)
# panel.bcf: 80 haplotypes (40 diploid samples) x 600 sites, simulated; query.bcf: 10 haplotypes over the same sites.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-$HERE/../fp-pbwt-bcf}
[ -x "$BIN" ] || { echo "run 'make' first ($BIN not found)" >&2; exit 1; }
BIN=$(readlink -f "$BIN")
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
fail=0
check() {  # check EXPECTED_FILE ARGS...
  local exp=$1; shift
  if "$BIN" "$@" 2>/dev/null | cmp -s - "$HERE/$exp"; then echo "ok    $exp  ($*)"
  else echo "FAIL  $exp  ($*)"; fail=1; fi
}
cd "$HERE"
check expected_external_smem.txt -q query.bcf fillpar panel.bcf          # external set-maximal matches (SMEMs)
check expected_external_L100.txt -q query.bcf -L 100 fillpar panel.bcf   # external matches of length >= 100
check expected_internal_S.txt    -S fillpar panel.bcf                    # internal set-maximal matches
check expected_internal_L100.txt -L 100 fillpar panel.bcf                # internal maximal matches of length >= 100
# every mode must give the same matches as fillpar
for m in linear blockpar stagpar; do check expected_internal_L100.txt -L 100 $m panel.bcf; done
[ $fail -eq 0 ] && echo "all examples passed"
exit $fail
