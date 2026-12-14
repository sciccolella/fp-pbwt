#!/bin/bash
# Optional: Durbin's `pbwt -matchDynamic` vs fp-pbwt-bcf -q (and the brute force) on fixture directories written by
# gen_smem.py / run_grid_smem.sh (each holds panel.vcf, query.vcf and optionally the cached `brute`).
# Not part of `make test`: it needs a build of Durbin's pbwt (https://github.com/richarddurbin/pbwt).
#
# usage: DURBIN=/path/to/pbwt test/cmp_durbin_smem.sh FIXTURE_DIR...
#        e.g. test/cmp_durbin_smem.sh test/work/smem_grid/cache/16_8_129_1_mosaic   (after test/run_grid_smem.sh)
# env:   DURBIN=path   Durbin's pbwt binary (required)
#        BIN=path      fp-pbwt-bcf (default ./fp-pbwt-bcf of this repo)
#        OUT=dir       default $TEST_WORK/durbin_cmp
#        MODE=linear   fp-pbwt mode (linear | blockpar | stagpar | fillpar)
#        XFLAGS=       extra fp-pbwt options
#        HTSLIB=dir    HTSlib prefix (see test/common.sh)
# Compares the sorted multisets of (qhap, panelhap, start, end).  One line per fixture:
#   <name> ours=N durbin=N brute=N|- ours_vs_brute=eq|NE|- only_ours=N only_durbin=N
# Exit 0 iff no fixture differs (ours vs Durbin and ours vs brute); differing fixtures keep their sorted
# files in $OUT/<name>/ (ours, dur, brute).
. "$(dirname "$0")/common.sh"
DURBIN="${DURBIN:-}"
[ -x "$DURBIN" ] || { echo "set DURBIN=/path/to/pbwt (Durbin's pbwt binary); see the usage in $0"; exit 2; }
BIN="${BIN:-$REPO/fp-pbwt-bcf}"
OUT="${OUT:-$TEST_WORK/durbin_cmp}"
MODE="${MODE:-linear}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
mkdir -p "$OUT"; bad=0; n=0
key() { awk -F'\t' '$1=="MATCH"{print $2"\t"$3"\t"$4"\t"$5}' "$1" | sort; }
for c in "$@"; do
  name=$(basename "$c"); t="$OUT/$name"; mkdir -p "$t"; n=$((n + 1))
  ( cd "$t" && "$DURBIN" -readVcfGT "$c/panel.vcf" -write p.pbwt >/dev/null 2>log &&
    "$DURBIN" -readVcfGT "$c/query.vcf" -write q.pbwt >/dev/null 2>>log &&
    "$DURBIN" -read p.pbwt -matchDynamic q.pbwt > dur.raw 2>>log ) || { echo "$name DURBIN-FAILED"; bad=$((bad + 1)); continue; }
  "$BIN" $XFLAGS -q "$c/query.vcf" -o "$t/ours.raw" "$MODE" "$c/panel.vcf" 2>/dev/null || { echo "$name OURS-FAILED"; bad=$((bad + 1)); continue; }
  key "$t/dur.raw" > "$t/dur"; key "$t/ours.raw" > "$t/ours"
  od=$(comm -23 "$t/ours" "$t/dur" | wc -l); dd=$(comm -13 "$t/ours" "$t/dur" | wc -l)
  nb=-; ob=-
  if [ -f "$c/brute" ]; then key "$c/brute" > "$t/brute"; nb=$(wc -l < "$t/brute"); ob=$(cmp -s "$t/ours" "$t/brute" && echo eq || echo NE); fi
  echo "$name ours=$(wc -l < "$t/ours") durbin=$(wc -l < "$t/dur") brute=$nb ours_vs_brute=$ob only_ours=$od only_durbin=$dd"
  if [ "$od" != 0 ] || [ "$dd" != 0 ] || [ "$ob" = NE ]; then bad=$((bad + 1)); else rm -rf "$t"; fi
done
echo "== $n fixtures, $bad differ =="
[ $bad -eq 0 ]
