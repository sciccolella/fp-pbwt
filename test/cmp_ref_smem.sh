#!/bin/bash
# Optional: byte identity of two fp-pbwt-bcf builds with -q on every fixture of the SMEM grid (for example a
# reference build against a build with an optimization, or against a build compiled with another ARCH).
# Not part of `make test`; run test/run_grid_smem.sh first so that the fixtures exist.
#
# usage: test/cmp_ref_smem.sh REF NEW [MODE ...]      REF, NEW: the two fp-pbwt-bcf binaries
#        MODE: linear | linear+w | blockpar | stagpar | fillpar (default linear)
# env:   THREADS="1 8"  XFLAGS="-@ 2"
#        GRID_DIR=dir   fixtures in $GRID_DIR/cache/* (default $TEST_WORK/smem_grid)
#        WORK=dir       temporary files (default $TEST_WORK/cmp_ref)
#        HTSLIB=dir     HTSlib prefix (see test/common.sh)
# Compares stdout (text) and the -c totals line of REF and NEW for every fixture; exit 0 iff all identical.
set -u
. "$(dirname "$0")/common.sh"
[ $# -ge 2 ] || { sed -n '2,/^set -u/{/^set -u/!s/^# \{0,1\}//p}' "$0"; exit 2; }
REF=$1 NEW=$2; shift 2
MODES=${*:-linear}
THREADS=${THREADS:-1}
XFLAGS=${XFLAGS:-}
GRID_DIR=${GRID_DIR:-$TEST_WORK/smem_grid}
S=${WORK:-$TEST_WORK/cmp_ref}/$$
mkdir -p "$S"; trap 'rm -rf "$S"' EXIT
n=0; bad=0
for c in "$GRID_DIR"/cache/*/; do
  for m in $MODES; do
    w=""; mm=$m
    [ "$m" = linear+w ] && { w="-w"; mm=linear; }
    for t in $THREADS; do
      for cnt in "" "-c"; do
        n=$((n + 1))
        # shellcheck disable=SC2086
        OMP_NUM_THREADS=$t "$REF" $XFLAGS $w $cnt -q "$c/query.vcf" "$mm" "$c/panel.vcf" > "$S/r" 2> "$S/re"; rr=$?
        # shellcheck disable=SC2086
        OMP_NUM_THREADS=$t "$NEW" $XFLAGS $w $cnt -q "$c/query.vcf" "$mm" "$c/panel.vcf" > "$S/n" 2> "$S/ne"; rn=$?
        if [ $rr != $rn ] || ! cmp -s "$S/r" "$S/n" ||
           [ "$(grep '^\[matches\]' "$S/re")" != "$(grep '^\[matches\]' "$S/ne")" ]; then
          echo "DIFF $(basename "$c") mode=$m t=$t cnt='$cnt' x='$XFLAGS' exit $rr/$rn"; bad=$((bad + 1))
        fi
      done
    done
  done
done
echo "cmp_ref_smem: $n comparisons, $bad differ (modes: $MODES, threads: $THREADS, xflags: '$XFLAGS')"
[ $bad = 0 ]
