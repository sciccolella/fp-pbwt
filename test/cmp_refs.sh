#!/bin/bash
# Optional: cross-tool comparison of within-panel matches: fp-pbwt-bcf (linear/blockpar/stagpar/fillpar) vs Durbin's
# `pbwt` (-maxWithin / -longWithin) and `parallel_pbwt` (`app`), both built from the unmodified upstream sources.
# Not part of `make test`.  Normalization: long matches -> unordered pairs (min,max); setmax -> ordered.
# Records are sorted and diffed with comm, so this scales to millions of lines.
#
# usage: PBWT=/path/to/pbwt PP=/path/to/parallel_pbwt/app test/cmp_refs.sh FILE.bcf ALGO TOOLS...
#        ALGO = S | L<len>      TOOLS in: pbwt pp1 pp4 pp8 blockpar stagpar fillpar
#        (pp<N> = parallel_pbwt with N threads; it writes OUT for -t 1 and OUT_<i> otherwise, both are concatenated)
# env:   PBWT=path       Durbin's pbwt binary (needed for the tool `pbwt`)
#        PP=path         parallel_pbwt `app` binary (needed for the tools pp<N>)
#        BIN=path        fp-pbwt-bcf (default ./fp-pbwt-bcf of this repo)
#        OURS=mode       fp-pbwt mode used as the baseline (default linear)
#        WORK=dir        temporary files (default $TEST_WORK/cmp_refs)       KEEP=1 keeps the files
#        LIMITRAM=cmd    optional prefix for every tool run, e.g. "limitram 16G" or "prlimit --as=17179869184"
#        SORT_MEM=2G     memory for sort(1)
# The references drop some matches by design (a match that reaches the last column and the last block of
# the sorted order are not reported when L is used); see test/explain_long_drops.py.  A "missing vs ours" count
# for them is therefore expected at L > 0, "extra vs ours" must be 0.
set -u
. "$(dirname "$0")/common.sh"
BIN="${BIN:-$REPO/fp-pbwt-bcf}"
PBWT="${PBWT:-}"; PP="${PP:-}"; LR="${LIMITRAM:-}"; SM="${SORT_MEM:-2G}"
[ $# -ge 3 ] || { sed -n '2,/^set -u/{/^set -u/!s/^# \{0,1\}//p}' "$0"; exit 2; }
WORK=${WORK:-$TEST_WORK/cmp_refs}; mkdir -p "$WORK"; export TMPDIR=$WORK LC_ALL=C
f=$1; algo=$2; shift 2
case $algo in S) kind=setmax; our=(-S); ref=(-maxWithin); ppl=();;
              L*) kind=long; n=${algo#L}; our=(-L $n); ref=(-longWithin $n); ppl=(-L $n);; esac
norm() { # stdin: MATCH lines -> "a b s e" sorted
  if [ $kind = long ]; then awk -F'\t' '$1=="MATCH"{a=$2;b=$3; if(a>b){t=a;a=b;b=t}; print a" "b" "$4" "$5}' | sort -S $SM -T $WORK
  else awk -F'\t' '$1=="MATCH"{print $2" "$3" "$4" "$5}' | sort -S $SM -T $WORK; fi; }
base=$WORK/base.$$; $LR "$BIN" "${our[@]}" ${OURS:-linear} "$f" -o $WORK/ours.$$ 2>/dev/null
norm < $WORK/ours.$$ > $base; rm -f $WORK/ours.$$
echo "ours(${OURS:-linear}) $algo: $(wc -l < $base) records"
for tool in "$@"; do
  out=$WORK/t.$$
  case $tool in
    pbwt) $LR "$PBWT" -readVcfGT "$f" "${ref[@]}" 2>/dev/null | norm > $out ;;
    pp[0-9]*) t=${tool#pp}; rm -rf $WORK/pp.$$; mkdir -p $WORK/pp.$$
              $LR "$PP" -f "$f" -o $WORK/pp.$$/o -t $t "${ppl[@]}" >/dev/null 2>&1
              cat $WORK/pp.$$/o $WORK/pp.$$/o_* 2>/dev/null | norm > $out; rm -rf $WORK/pp.$$ ;;
    blockpar|stagpar|fillpar) OMP_NUM_THREADS=8 $LR "$BIN" "${our[@]}" $tool "$f" -o $WORK/o2.$$ 2>/dev/null
              norm < $WORK/o2.$$ > $out; rm -f $WORK/o2.$$ ;;
  esac
  nt=$(wc -l < $out); miss=$(comm -23 $base $out | wc -l); extra=$(comm -13 $base $out | wc -l)
  echo "$tool $algo: $nt records; missing vs ours: $miss; extra vs ours: $extra"
  if [ "$miss" -gt 0 ] || [ "$extra" -gt 0 ]; then
    # classify the first-difference records: end column histogram of what the tool misses
    comm -23 $base $out | awk '{print $4}' | sort -n | uniq -c | sort -k1,1nr | head -3 | sed 's/^/    most common missing end: /'
    cp $base $WORK/last_base; cp $out $WORK/last_$tool.$algo
  fi
  rm -f $out
done
[ "${KEEP:-0}" = 1 ] || rm -f $base
