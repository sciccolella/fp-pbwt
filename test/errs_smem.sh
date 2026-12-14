#!/bin/bash
# Command-line and input error cases for -q (external matches): every case must exit with status 1 and a
# message on stderr (no crash, no signal, no hang).  Covers a missing / garbage query file, a query whose sites,
# alleles, contig or length differ from the panel, a query without genotypes, samples or with haploid calls,
# a bad genotype in the panel itself, and invalid option combinations, for linear / blockpar / stagpar / fillpar, with and without -S and -@.
# usage: test/errs_smem.sh        env: BIN=path/to/fp-pbwt  TEST_WORK=dir (default test/work)
#        WORK=dir (default $TEST_WORK/errs)
set -u
. "$(dirname "$0")/common.sh"
BIN="${BIN:-$REPO/fp-pbwt}"
WORK="${WORK:-$TEST_WORK/errs}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
mkdir -p "$WORK"; WORK="$(cd "$WORK" && pwd)"; cd "$WORK" || exit 1
fail=0; n=0
for N in 64 129; do
  python3 "$REPO/test/gen_smem.py" 16 8 $N 1 mosaic fx$N || exit 1
  P=fx$N/panel.vcf; Q=fx$N/query.vcf
  mk() { awk -v mode="$1" 'BEGIN{FS=OFS="\t"} /^#/ {if (mode=="nosamples" && /^#CHROM/) {print $1,$2,$3,$4,$5,$6,$7,$8; next} print; next}
      {r++}
      mode=="pos" && r==6 {$2=$2+1000000}
      mode=="alt" && r==6 {$5="G"}
      mode=="ref" && r==6 {$4="T"}
      mode=="nallele" && r==6 {$5="C,G"}
      mode=="contig" {$1="2"}
      mode=="nogt" && r==6 {$9="XX"}
      mode=="miss" && r==6 {$10="./."}
      mode=="haploid" || (mode=="haploid_late" && r>=11) {for(i=10;i<=NF;i++) $i=substr($i,1,1)}
      mode=="nosamples" {print $1,$2,$3,$4,$5,$6,$7,$8; next}
      {print}' "$2" > "$3"; }
  mk pos $Q pos.vcf; mk alt $Q alt.vcf; mk ref $Q ref.vcf; mk nallele $Q nallele.vcf; mk contig $Q contig.vcf
  mk nogt $Q nogt.vcf; mk haploid $Q haploid.vcf; mk haploid_late $Q haploid_late.vcf; mk nosamples $Q nosamples.vcf
  # short: header + all records but the last 3
  { grep '^#' $Q; grep -v '^#' $Q | head -n -3; } > short.vcf
  # long: all records plus 3 more sites
  { cat $Q; for i in 1 2 3; do grep -v '^#' $Q | tail -1 | awk -v i=$i 'BEGIN{FS=OFS="\t"}{$2=$2+i; print}'; done; } > long.vcf
  echo "hello, not a variant file" > garbage.vcf
  # positive control: the unmodified query must work (exit 0)
  n=$((n + 1)); "$BIN" -S -q $Q -c linear $P >/dev/null 2>&1 || { echo "FAIL control N=$N"; fail=$((fail + 1)); }
  for c in missing garbage pos short long alt ref nallele contig haploid haploid_late nogt nosamples; do
    q=$c.vcf; [ $c = missing ] && q=does_not_exist.bcf
    for m in linear blockpar stagpar fillpar; do for S in "" "-S"; do for x in "" "-@ 2"; do
      n=$((n + 1))
      timeout 120 "$BIN" $x $S -q $q $m $P 2>e.tmp >/dev/null; rc=$?
      msg=$(grep -v "time:\|row:" e.tmp | tail -1 | cut -c1-160)
      if [ $rc -ne 1 ] || [ -z "$msg" ]; then
        echo "FAIL N=$N case=$c mode=$m ${S:-.} ${x:-.}: rc=$rc msg=[$msg]"; fail=$((fail + 1))
      fi
    done; done; done
  done
  # a bad genotype in the panel itself (no -q): missing call, haploid calls, no GT field; every mode, with and without -S / -L
  mk miss $P pmiss.vcf; mk haploid_late $P phaploid.vcf; mk nogt $P pnogt.vcf
  for c in pmiss phaploid pnogt; do
    for m in linear blockpar stagpar sampled fillpar; do for S in "" "-S" "-L 5"; do
      [ $m = sampled ] && [ -n "$S" ] && continue
      n=$((n + 1))
      timeout 120 "$BIN" $S $m $c.vcf 2>e.tmp >/dev/null; rc=$?
      msg=$(grep -v "time:\|row:" e.tmp | tail -1 | cut -c1-160)
      if [ $rc -ne 1 ] || [ -z "$msg" ]; then
        echo "FAIL N=$N case=$c mode=$m ${S:-.}: rc=$rc msg=[$msg]"; fail=$((fail + 1))
      fi
    done; done
  done
  # CLI: -q with sampled, -q without argument, -q with -c -o, -q with -S and -L (-q -L alone is valid: external L-long matches)
  for args in "-q $Q sampled $P" "-q" "-q $Q -c -o x linear $P" "-S -L 5 -q $Q linear $P"; do
    n=$((n + 1))
    timeout 120 "$BIN" $args 2>e.tmp >/dev/null; rc=$?
    msg=$(grep -v "time:\|row:" e.tmp | tail -1 | cut -c1-160)
    if [ $rc -ne 1 ] || [ -z "$msg" ]; then echo "FAIL cli [$args]: rc=$rc msg=[$msg]"; fail=$((fail + 1)); fi
  done
done
echo "== $n error cases, $fail failed =="
[ $fail -eq 0 ]
