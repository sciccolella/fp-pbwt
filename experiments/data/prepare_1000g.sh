#!/bin/bash
# prepare_1000g.sh -- download the 1000 Genomes phase 3 whole-chromosome VCFs and derive every input of the 1000 Genomes experiments.
#
#   bash data/prepare_1000g.sh CHR [CHR ...]        e.g.  22   or   1 5 10 20
#
# For each chromosome N (output in $FP_DATA/1000g/):
#   chrN.bcf                    biallelic SNPs only (bcftools view -m2 -M2 -v snps), 2504 samples: the input of the internal experiments
#   kg_panel_chrN.bcf           the panel of the external experiments: the 2004 samples of samples/panel.txt (4008 haplotypes)
#   kg_q{10,100,1000}_chrN.bcf  nested query sets: the first 5, 50, 500 samples of samples/query_pool.txt (10, 100, 1000 haplotypes)
# The hold-out split is the same on every chromosome: samples/all.txt (2504 sample ids) was shuffled once with a fixed seed;
# the first 500 are the query pool, the remaining 2004 the panel.  The lists are committed, so the split never depends on the shuffle.
# Checks: the sha256 of every downloaded VCF against data/checksums.tsv, the record count of every BCF against checksums.tsv
# (all derived BCFs of a chromosome must have exactly the records of chrN.bcf), the sample lists (sizes, disjoint, subset of the VCF).
# Needs: curl, bcftools (tools/build.sh builds one), sha256sum.  Download: ~1 GB per large chromosome, ~50 MB-1.3 GB in all.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
BCFT=${FP_BIN_BCFTOOLS}; command -v "$BCFT" > /dev/null 2>&1 || BCFT=$(command -v bcftools) || { echo "no bcftools (run tools/build.sh bcftools)" >&2; exit 1; }
URL=${KG_URL:-https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502}
OUT=$FP_DATA/1000g; DL=$OUT/download; mkdir -p "$OUT" "$DL"
S=$HERE/samples
[ $# -gt 0 ] || { echo "usage: $0 CHR [CHR ...]" >&2; exit 2; }

# ---- sample lists ----------------------------------------------------------------------------------------------------------
[ "$(wc -l < "$S/all.txt")" = 2504 ] && [ "$(wc -l < "$S/panel.txt")" = 2004 ] && [ "$(wc -l < "$S/query_pool.txt")" = 500 ] \
  || { echo "sample lists have the wrong sizes" >&2; exit 3; }
[ -z "$(comm -12 <(sort "$S/panel.txt") <(sort "$S/query_pool.txt"))" ] || { echo "panel and query pool overlap" >&2; exit 3; }
for q in 10 100 1000; do
  head -n $((q / 2)) "$S/query_pool.txt" | cmp -s - "$S/q$q.txt" || { echo "samples/q$q.txt is not a prefix of the query pool" >&2; exit 3; }
done

get() {  # get KEY -> value of the column of data/checksums.tsv  (file, sha256, bytes, records)
  awk -F'\t' -v k="$1" '$1 == k {print $2 "\t" $3 "\t" $4; exit}' "$HERE/checksums.tsv"
}
for c in "$@"; do
  v=$DL/ALL.chr$c.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
  echo "== chr$c"
  if [ ! -s "$OUT/chr$c.bcf" ]; then
    if [ ! -s "$v" ]; then curl -sS --fail -C - -o "$v.part" "$URL/${v##*/}"; mv -f "$v.part" "$v"; fi
    exp=$(get "${v##*/}" | cut -f1)
    if [ -n "$exp" ]; then
      got=$(sha256sum "$v" | cut -d' ' -f1); [ "$got" = "$exp" ] || { echo "sha256 mismatch for ${v##*/}: $got != $exp" >&2; exit 4; }
    else echo "note: no checksum recorded for ${v##*/} (sha256 $(sha256sum "$v" | cut -d' ' -f1))"; fi
    "$BCFT" view -m2 -M2 -v snps -Ob -o "$OUT/chr$c.bcf.part" --write-index --threads 4 "$v" && mv "$OUT/chr$c.bcf.part" "$OUT/chr$c.bcf" && mv "$OUT/chr$c.bcf.part.csi" "$OUT/chr$c.bcf.csi"
  fi
  [ "$("$BCFT" query -l "$OUT/chr$c.bcf" | wc -l)" = 2504 ] || { echo "chr$c.bcf: not 2504 samples" >&2; exit 4; }
  [ -z "$(comm -13 <("$BCFT" query -l "$OUT/chr$c.bcf" | sort) <(sort "$S/all.txt"))" ] || { echo "sample list differs from the VCF" >&2; exit 4; }
  cnt=$("$BCFT" index -n "$OUT/chr$c.bcf" 2>/dev/null)
  exp=$(get "chr$c.bcf" | cut -f3)
  if [ -n "$exp" ]; then [ "$cnt" = "$exp" ] || { echo "chr$c.bcf: $cnt records, expected $exp" >&2; exit 4; }
  else echo "note: no record count recorded for chr$c (found $cnt)"; fi
  [ -s "$OUT/kg_panel_chr$c.bcf" ] || "$BCFT" view -S "$S/panel.txt" -Ob -o "$OUT/kg_panel_chr$c.bcf" --write-index "$OUT/chr$c.bcf"
  for q in 10 100 1000; do
    [ -s "$OUT/kg_q${q}_chr$c.bcf" ] || "$BCFT" view -S "$S/q$q.txt" -Ob -o "$OUT/kg_q${q}_chr$c.bcf" --write-index "$OUT/chr$c.bcf"
  done
  for f in "$OUT/kg_panel_chr$c.bcf" "$OUT"/kg_q*_chr$c.bcf; do
    [ "$("$BCFT" index -n "$f" 2>/dev/null)" = "$cnt" ] || { echo "record count mismatch in $f" >&2; exit 4; }
  done
  echo "chr$c ready ($cnt records)"
done
