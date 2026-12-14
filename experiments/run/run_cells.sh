#!/bin/bash
# run_cells.sh -- the one driver of every experiment: runs the cells of a cell table, resumable, on this machine.
#
# usage: run_cells.sh --profile smoke|small|small-kg|paper-kg|paper-150k|paper  [options]
#   --cells FILE         use this cell table instead of cells/<profile>.tsv (see make_cells.py for the columns)
#   --select RE          only the cells whose id matches the bash regular expression RE;  --exclude RE  the opposite
#   --phase a,b,...      only these phases: index conv query match internal
#   --reps N             timed repetitions per cell (default $FP_REPS = 3)
#   --dry-run            print every command (one line per run) and run nothing
#   --out DIR            result directory (default $FP_RUNS/<profile>)
# environment: see ../config.sh (FP_THREADS, FP_MAX_THREADS, FP_MAXMEM_GB, FP_TIMEOUT_SCALE, FP_DATA, FP_PANEL_DIR, binaries).
#
# Order: pass c (count) -> pass 1 -> 2 -> 3 (interleaved: every cell is run once per pass, so slow drifts of the machine are
#   spread over all cells; the cell list is rotated by a quarter per pass).  Index / conversion cells (phases index, conv) run
#   once, at the start, timed; a dependant whose product is missing rebuilds it untimed.
# The count pass of a cell pipes the matches through `wc -lc` (or xlsum for the long-match experiment) and checks the number of
#   records against the reference of its refkey: the first count pass of the fp-pbwt cell that defines it (refdef = 1).  Every
#   other tool must report the same number (tools that drop the matches of the last block at -L: at most 5 % fewer).  A mismatch
#   writes MISMATCH in the result directory and stops the driver (exit 3).  Timed repetitions write to /dev/null.
# Resumable: one line per finished (cell, rep) in <out>/runs.tsv (key = <id>.r1 | r2 | r3 | rc).  Lines with status OK, TIMEOUT,
#   OOM or KILL are never repeated (a timeout or an out-of-memory is a result, not a failure); FAIL<rc> is retried once per start.
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"

PROFILE= CELLS= SELECT=. EXCLUDE= PHASES= DRY=0 OUT=
REPS=$FP_REPS
while [ $# -gt 0 ]; do
  case $1 in
    --profile) PROFILE=$2; shift 2;;
    --cells) CELLS=$2; shift 2;;
    --select) SELECT=$2; shift 2;;
    --exclude) EXCLUDE=$2; shift 2;;
    --phase) PHASES=$2; shift 2;;
    --reps) REPS=$2; shift 2;;
    --out) OUT=$2; shift 2;;
    --dry-run|--dry) DRY=1; shift;;
    -h|--help) sed -n '2,25p' "$0"; exit 0;;
    *) echo "unknown argument $1" >&2; sed -n '2,12p' "$0" >&2; exit 2;;
  esac
done
[ -n "$PROFILE" ] || [ -n "$CELLS" ] || { echo "give --profile or --cells" >&2; exit 2; }
[ -n "$CELLS" ] || CELLS=$HERE/cells/$PROFILE.tsv
[ -n "$OUT" ] || OUT=$FP_RUNS/${PROFILE:-custom}
[ -r "$CELLS" ] || { echo "no cell table $CELLS (python3 run/make_cells.py --profile $PROFILE)" >&2; exit 2; }
case $REPS in 1|2|3|4|5|6|7|8|9) ;; *) echo "--reps must be 1..9" >&2; exit 2;; esac

[ "$PROFILE" = smoke ] && : "${FP_LTOL:=0.25}"   # tiny panel: the last block is a large share of the matches
PRODUCTS=$FP_WORK/products/${PROFILE:-custom}
RES=$OUT/runs.tsv
W=$FP_WORK/tmp/run.$$          # per-run FIFOs and symlinks
RHDR='key\tid\tdataset\texperiment\ttool\tmode\tphase\tsetting\tq\tP\trep\tsink\tstatus\texit\twall\trss_kb\tuser\tsys\tload1\trecords\tbytes\tsumlen\tidx_bytes\ttimeout_s\tstart'
mkdir -p "$OUT/times"
[ "$DRY" = 1 ] || mkdir -p "$PRODUCTS" "$W"
[ "$DRY" = 1 ] || [ -s "$RES" ] || printf "$RHDR\n" > "$RES"
cleanup() { rm -rf "$W"; return 0; }
trap cleanup EXIT

# ---- cell table: CV[id,column] --------------------------------------------------------------------------------------------
declare -a IDS=()
declare -A CV=()
load_cells() {
  local -a H V; local i
  IFS=$'\t' read -r -a H < "$CELLS"
  while IFS=$'\t' read -r -a V; do
    [ -z "${V[0]:-}" ] && continue
    [ ${#V[@]} = ${#H[@]} ] || { echo "bad row in $CELLS: ${V[0]}" >&2; exit 2; }
    for i in "${!H[@]}"; do CV[${V[0]},${H[$i]}]=${V[$i]}; done
    IDS+=("${V[0]}")
  done < <(tail -n +2 "$CELLS")
}
load_cells

selected() {
  local id=$1
  [[ $id =~ $SELECT ]] || return 1
  [ -z "$EXCLUDE" ] || ! [[ $id =~ $EXCLUDE ]] || return 1
  [ -z "$PHASES" ] || [[ ",$PHASES," == *",${CV[$id,phase]},"* ]] || return 1
  # the thread grid override: a cell with more threads than FP_MAX_THREADS is not run
  [ "${CV[$id,P]}" -le "$FP_MAX_THREADS" ] || return 1
  if [ -n "$FP_THREADS" ] && [ "${CV[$id,P]}" != 1 ]; then [[ " $FP_THREADS " == *" ${CV[$id,P]} "* ]] || return 1; fi
  return 0
}

# ---- state ----------------------------------------------------------------------------------------------------------------
declare -A DONE=() TRIED=() DRYOK=()
refresh_done() {
  local k st
  [ -f "$RES" ] || return 0
  while IFS=$'\t' read -r k st; do DONE[$k]=$st; done < <(awk -F'\t' 'NR > 1 {print $1 "\t" $13}' "$RES")
}
finished() { case ${DONE[$1]:-} in OK|TIMEOUT|OOM|KILL|DRY) return 0;; esac; return 1; }
wants() {   # wants ID REP
  local id=$1 rep=$2 r=${CV[$1,reps]}
  if [ "$rep" = c ]; then [ "${CV[$id,count_pass]}" = 1 ]; return; fi
  [ "$r" -gt "$REPS" ] && r=$REPS
  [ "$rep" -le "$r" ]
}

# ---- helpers --------------------------------------------------------------------------------------------------------------
resolve() {   # resolve REL -> path of an input file ("150k/..." may live elsewhere: FP_PANEL_DIR)
  case $1 in
    -) echo -;;
    150k/*) if [ -n "$FP_PANEL_DIR" ]; then echo "$FP_PANEL_DIR/${1#150k/}"; else echo "$FP_DATA/$1"; fi;;
    /*) echo "$1";;
    *) echo "$FP_DATA/$1";;
  esac
}
oom_kills() {    # oom_kill counter of this shell's memory cgroup (v2 memory.events, v1 memory.oom_control); NA if unreadable
  local cg n=NA p
  cg=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup 2>/dev/null)
  if [ -n "$cg" ] && [ -r "/sys/fs/cgroup$cg/memory.events" ]; then
    awk '$1 == "oom_kill" {v = $2} END {print v + 0}' "/sys/fs/cgroup$cg/memory.events"; return
  fi
  cg=$(awk -F: '$2 ~ /(^|,)memory(,|$)/ {print $3}' /proc/self/cgroup 2>/dev/null)
  for p in "$cg" "${cg%/*}"; do
    [ -n "$p" ] && [ -r "/sys/fs/cgroup/memory$p/memory.oom_control" ] || continue
    n=$(( ${n/NA/0} + $(awk '$1 == "oom_kill" {v = $2} END {print v + 0}' "/sys/fs/cgroup/memory$p/memory.oom_control") ))
  done
  echo "$n"
}
mismatch() { echo "MISMATCH $*" | tee -a "$OUT/MISMATCH"; }
sig() {          # input signature stored in every product's .ok: the sizes of the input files of the cell
  local f; for f in "$@"; do [ -f "$f" ] && printf '%s=%s ' "${f##*/}" "$(stat -c %s "$f")"; done; echo
}
product_of() { echo "$PRODUCTS/${CV[$1,product]}"; }
sig_of() { sig "$(resolve "${CV[$1,panel]}")" "$(resolve "${CV[$1,qfile]}")"; }

# ---- reference counts: refcounts.tsv = refkey, records, sumlen, bytes, key, date -------------------------------------------
ref_get() { REF=; REFS=; [ -f "$OUT/refcounts.tsv" ] && read -r REF REFS < <(awk -F'\t' -v k="$1" '$1 == k {print $2, $3; exit}' "$OUT/refcounts.tsv"); return 0; }
count_ok() {  # count_ok TOOL SETTING REC REFREC RECSUM REFSUM
  local tool=$1 st=$2 rec=$3 ref=$4 sum=${5:--} rsum=${6:--}
  [[ $rec =~ ^[0-9]+$ ]] || return 1
  if [ "$rec" = "$ref" ]; then [ "$sum" = - ] || [ "$rsum" = - ] || [ "$sum" = "$rsum" ]; return; fi
  # at -L, pbwt and parallel_pbwt drop the matches that end in the last block: fewer records than fp-pbwt, by at most
  # FP_LTOL (default 5 %; 0.2 % on the large panels, more on the tiny smoke panel, where the last block is a large share)
  if [[ $st == L* ]] && { [ "$tool" = pbwt ] || [ "$tool" = parallel_pbwt ]; }; then
    awk -v a="$rec" -v b="$ref" -v t="${FP_LTOL:-0.05}" 'BEGIN { exit !(a <= b && (b - a) / b < t) }' && return 0
  fi
  return 1
}
check_count() {   # check_count ID KEY REC SUMLEN BYTES -> 3 on mismatch
  local id=$1 key=$2 rec=$3 sum=$4 byt=$5 rk=${CV[$1,refkey]}
  ref_get "$rk"
  if [ -z "$REF" ]; then
    if [ "${CV[$id,refdef]}" = 1 ] && [[ $rec =~ ^[0-9]+$ ]]; then
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$rk" "$rec" "$sum" "$byt" "$key" "$(date -Is)" >> "$OUT/refcounts.tsv"
      echo "REFDEF $rk = $rec records (from $key)"; return 0
    fi
    printf '%s\t%s\t%s\t%s\t%s\n' "$key" "${CV[$id,tool]}" "${CV[$id,setting]}" "$rk" "$rec:$sum" >> "$OUT/refpending.tsv"
    echo "REFPENDING $key $rk records=$rec (no reference yet)"; return 0
  fi
  count_ok "${CV[$id,tool]}" "${CV[$id,setting]}" "$rec" "$REF" "$sum" "$REFS" || { mismatch "$key $rk records=$rec sumlen=$sum ref=$REF/$REFS"; return 3; }
}
recheck_pending() {   # count passes that ran before their reference existed
  local key tool st rk rs rec sum
  [ -f "$OUT/refpending.tsv" ] || return 0
  while IFS=$'\t' read -r key tool st rk rs; do
    ref_get "$rk"; [ -z "$REF" ] && continue
    rec=${rs%%:*}; sum=${rs#*:}
    count_ok "$tool" "$st" "$rec" "$REF" "$sum" "$REFS" || { mismatch "$key $rk records=$rec ref=$REF (pending check)"; return 3; }
  done < "$OUT/refpending.tsv"
  return 0
}

# ---- commands --------------------------------------------------------------------------------------------------------------
pp_names() {    # pp_names PREFIX P L: the files parallel_pbwt writes (one thread, no -L: the sequential path writes PREFIX itself)
  local i
  if [ "$2" = 1 ] && [ -z "$3" ]; then echo "$1"; else for ((i = 0; i < $2; i++)); do echo "$1_$i"; done; fi
}
build_cmd() {   # build_cmd ID -> ENVV, CMD   (@OUT@ = output placeholder of the tools that write files)
  local id=$1 tool=${CV[$1,tool]} ph=${CV[$1,phase]} mode=${CV[$1,mode]} st=${CV[$1,setting]} P=${CV[$1,P]}
  local panel qf prod d1 d2 L=
  [[ $st == L* ]] && L=${st#L}
  panel=$(resolve "${CV[$id,panel]}"); qf=$(resolve "${CV[$id,qfile]}"); prod=$(product_of "$id")
  IFS=';' read -r d1 d2 <<< "${CV[$id,depends]}"
  ENVV=(); CMD=()
  case $tool/$ph in
    fp-pbwt/query)    CMD=(env -u OMP_NUM_THREADS -u OMP_PROC_BIND -u OMP_PLACES "$FP_BIN_BCF" -t "$P" -q "$qf")
                      if [ -n "$L" ]; then CMD+=(-L "$L"); else CMD+=(-S); fi; CMD+=("$mode" "$panel");;
    fp-pbwt/internal) CMD=(env -u OMP_NUM_THREADS -u OMP_PROC_BIND -u OMP_PLACES "$FP_BIN_BCF" -t "$P")
                      if [ -n "$L" ]; then CMD+=(-L "$L"); else CMD+=(-S); fi; CMD+=("$mode" "$panel");;
    # Durbin's pbwt: -matchDynamic reads a .pbwt query, so the panel and every query set are converted first (cells index, conv)
    pbwt/index)       CMD=("$FP_BIN_PBWT" -readVcfGT "$panel" -write "$prod");;
    pbwt/conv)        CMD=("$FP_BIN_PBWT" -readVcfGT "$qf" -write "$prod");;
    pbwt/match)       CMD=("$FP_BIN_PBWT" -read "$(product_of "$d1")" -matchDynamic "$(product_of "$d2")");;
    pbwt/internal)    if [ -n "$L" ]; then CMD=("$FP_BIN_PBWT" -readVcfGT "$panel" -longWithin "$L")
                      else CMD=("$FP_BIN_PBWT" -readVcfGT "$panel" -maxWithin); fi;;
    mupbwt/index)     CMD=("$FP_BIN_MUPBWT" -i "$panel" -s "$prod");;
    mupbwt/query)     ENVV=(OMP_NUM_THREADS="$P"); CMD=("$FP_BIN_MUPBWT" -l "$(product_of "$d1")" -q "$qf" -o @OUT@);;
    parallel_pbwt/internal) ENVV=(OMP_NUM_THREADS="$P"); CMD=("$FP_BIN_PP" -f "$panel" -t "$P" -o @OUT@); [ -n "$L" ] && CMD+=(-L "$L");;
    syllable/conv)    CMD=("$FP_BIN_BCFTOOLS" view -Ov -o "$prod" "$panel");;
    syllable/qconv)   CMD=("$FP_BIN_BCFTOOLS" view -Ov -o "$prod" "$qf");;
    syllable/index)   CMD=("$FP_BIN_SYL" index "$(product_of "$d1")" "$prod" 128);;
    syllable/query)   CMD=("$FP_BIN_SYL" query "$(product_of "$d1")" "$(product_of "$d2")" "$L" @OUT@);;
    *) echo "unknown tool/phase $tool/$ph for $id" >&2; return 1;;
  esac
  [ -n "${FP_MEMLIMIT_CMD:-}" ] && CMD=($FP_MEMLIMIT_CMD "${CMD[@]}")
  return 0
}
subst_out() { local i; for i in "${!CMD[@]}"; do [ "${CMD[$i]}" = @OUT@ ] && CMD[$i]=$1; done; return 0; }

# ---- one run --------------------------------------------------------------------------------------------------------------
# run_one ID REP -> 0 (ran, skipped or recorded a failure) | 3 mismatch
run_one() {
  local id=$1 rep=$2 key=$1.r$2
  finished "$key" && return 0
  [ -n "${TRIED[$key]:-}" ] && return 0
  [ -s "$OUT/MISMATCH" ] && { echo "MISMATCH file present: stop"; return 3; }
  build_cmd "$id" || return 0
  local tool=${CV[$id,tool]} ph=${CV[$id,phase]} outk=${CV[$id,sink]} to st=${CV[$id,setting]} L=
  to=$(awk -v t="${CV[$id,timeout_s]}" -v f="$FP_TIMEOUT_SCALE" 'BEGIN {printf "%d", t * f + 0.5}')
  [[ $st == L* ]] && L=${st#L}
  local t=$OUT/times/$key so=/dev/null target= how=
  local -a outs=() cnts=() wrap=()
  local counting=0; [ "$rep" = c ] && counting=1
  local prod; prod=$(product_of "$id")
  case $outk in
    ofile)   outs=("$W/out"); target=$W/out;;
    oprefix) mapfile -t outs < <(pp_names "$W/o" "${CV[$id,P]}" "$L"); target=$W/o;;
  esac
  # sink: timed repetitions write to /dev/null (tools that write files: through links to /dev/null); the count pass counts
  case $outk in
    stdout)  if [ $counting = 1 ]; then
               if [ "${CV[$id,counter]}" = xlsum ]; then wrap=(bash -c 'set -o pipefail; "$@" | "$0"' "$FP_BIN_XLSUM"); how="| xlsum"
               else wrap=(bash -c 'set -o pipefail; "$@" | wc -lc' _); how="| wc -lc"; fi
               so=$t.cnt; cnts=("$t.cnt")
             else how="> /dev/null"; fi;;
    ofile)   if [ $counting = 1 ]; then
               wrap=(bash "$HERE/fifo_exec.sh" wc "${outs[@]}" --); so=$t.so; local f; for f in "${outs[@]}"; do cnts+=("$f.cnt"); done; how="[FIFOs -> wc -lc]"
             else target=/dev/null; so=$t.so; how="-o /dev/null"; fi;;
    oprefix) if [ $counting = 1 ]; then
               wrap=(bash "$HERE/fifo_exec.sh" wc "${outs[@]}" --); so=$t.so; local f; for f in "${outs[@]}"; do cnts+=("$f.cnt"); done; how="[FIFOs -> wc -lc]"
             else so=$t.so; how="[outputs -> symlinks to /dev/null]"; fi;;
    index)   so=$t.so; how="(writes $prod)";;
    file)    so=$t.so; how="(writes $prod)";;
    *) echo "no sink $outk for $id" >&2; return 0;;
  esac
  if [ "$tool/$ph" = syllable/query ]; then   # Syllable writes its matches to a file name: /dev/null, or stdout for the count pass
    if [ $counting = 1 ]; then target=/dev/stdout; wrap=(bash -c 'set -o pipefail; "$@" | "$0"' "$FP_BIN_XLSUM"); so=$t.cnt; cnts=("$t.cnt"); how="| xlsum"
    else target=/dev/null; how="> /dev/null"; fi
  fi
  subst_out "$target"
  if [ "$DRY" = 1 ]; then
    echo "DRY $key timeout=${to}s: ${ENVV[*]} ${CMD[*]} $how"
    DONE[$key]=DRY; case $ph in index|conv|qconv) DRYOK[$id]=1;; esac
    return 0
  fi
  TRIED[$key]=1
  rm -rf "$W"; mkdir -p "$W"
  case $outk/$counting in
    oprefix/0) local f; for f in "${outs[@]}"; do ln -s /dev/null "$f"; done;;
    ofile/1|oprefix/1) local f; for f in "${outs[@]}"; do mkfifo "$f"; done;;
  esac
  case $outk in index|file) rm -f "$prod" "$prod.ok";; esac
  local load1 oom0 oom1 t0 t1 start rc w m u s
  load1=$(cut -d' ' -f1 /proc/loadavg); oom0=$(oom_kills)
  start=$(date -Is); t0=$(date +%s.%N)
  echo "$(date '+%F %T') start $key timeout=${to}s load1=$load1"
  /usr/bin/time -f "%e %M %U %S" -o "$t.time" timeout -k 30 "$to" "${wrap[@]}" env "${ENVV[@]}" "${CMD[@]}" > "$so" 2> "$t.err"
  rc=$?
  t1=$(date +%s.%N); oom1=$(oom_kills)
  read -r w m u s < <(tail -1 "$t.time" 2>/dev/null)
  [[ ${w:-} =~ ^[0-9.]+$ ]] || { w=$(awk -v a="$t0" -v b="$t1" 'BEGIN {printf "%.2f", b - a}'); m=NA u=NA s=NA; }
  local status=OK
  if [ "$rc" = 124 ] || { [ "$rc" = 137 ] && awk -v a="$w" -v b="$to" 'BEGIN {exit !(a >= b)}'; }; then status=TIMEOUT
  elif [ "$rc" != 0 ] && [[ $oom0 =~ ^[0-9]+$ ]] && [[ $oom1 =~ ^[0-9]+$ ]] && [ "$oom1" -gt "$oom0" ]; then status=OOM
  elif [ "$rc" != 0 ] && grep -q -i -E 'std::bad_alloc|Cannot allocate memory|out of memory|memory allocation' "$t.err" 2>/dev/null; then status=OOM
  elif [ "$rc" = 137 ]; then status=KILL
  elif [ "$rc" != 0 ]; then status=FAIL$rc
  fi
  local REC=NA BYT=NA SUM=- idxb=NA f l b sm
  if [ "$status" = OK ] && [ ${#cnts[@]} -gt 0 ]; then
    REC=0 BYT=0
    for f in "${cnts[@]}"; do
      read -r l b sm < "$f" 2>/dev/null || { REC=NA BYT=NA; break; }
      [[ $l =~ ^[0-9]+$ ]] || { REC=NA BYT=NA; break; }
      REC=$((REC + l)) BYT=$((BYT + b)); [ -n "$sm" ] && SUM=$sm
    done
  fi
  if [ "$status" = OK ]; then
    case $outk in index|file)
      idxb=$(stat -c %s "$prod" 2>/dev/null || echo NA); sig_of "$id" > "$prod.ok"
      printf '%s\t%s\t%s\t%s\t%s\n' "$id" "${CV[$id,product]}" "$idxb" timed "$(date -Is)" >> "$OUT/index_sizes.tsv";;
    esac
    # the uncompressed panel VCF of Syllable-PBWT is only needed to build its index
    if [ "$tool/$ph" = syllable/index ] && [ "${FP_KEEP_VCF:-0}" != 1 ]; then
      local dv; dv=$(product_of "${CV[$id,depends]%%;*}"); rm -f "$dv" "$dv.ok"
    fi
  fi
  rm -rf "$W"; mkdir -p "$W"; rm -f "$t.cnt"; [ -s "$t.so" ] || rm -f "$t.so"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$key" "$id" "${CV[$id,dataset]}" "${CV[$id,experiment]}" "$tool" "${CV[$id,mode]}" "$ph" "$st" "${CV[$id,q]}" "${CV[$id,P]}" \
    "$rep" "$outk" "$status" "$rc" "$w" "$m" "$u" "$s" "$load1" "$REC" "$BYT" "$SUM" "$idxb" "$to" "$start" >> "$RES"
  DONE[$key]=$status
  echo "$(date '+%F %T') end   $key status=$status wall=$w rss_kb=$m records=$REC"
  if [ $counting = 1 ] && [ "$status" = OK ]; then check_count "$id" "$key" "$REC" "$SUM" "$BYT" || return 3; fi
  if [ $counting = 1 ] && [ "$status" != OK ]; then echo "count pass $key not checked: $status"; fi
  return 0
}

# ---- dependencies (index / conversion products) ---------------------------------------------------------------------------
product_ready() { local f; f=$(product_of "$1"); [ -f "$f" ] && [ -f "$f.ok" ] && [ "$(cat "$f.ok")" = "$(sig_of "$1")" ]; }
untimed_build() {   # untimed_build ID -> 0 | 2
  local d=$1 prod rc dd
  prod=$(product_of "$d")
  if [ -n "${CV[$d,depends]}" ] && [ "${CV[$d,depends]}" != - ]; then
    for dd in ${CV[$d,depends]//;/ }; do ensure_dep "$dd" || return 2; done
  fi
  build_cmd "$d" || return 2
  if [ "$DRY" = 1 ]; then echo "DRY untimed $d: ${ENVV[*]} ${CMD[*]} (writes $prod)"; DRYOK[$d]=1; return 0; fi
  echo "$(date '+%F %T') UNTIMED_BUILD $d: ${CMD[*]}"
  rm -f "$prod" "$prod.ok"
  timeout -k 30 "${CV[$d,timeout_s]}" env "${ENVV[@]}" "${CMD[@]}" > "$OUT/times/$d.untimed.so" 2> "$OUT/times/$d.untimed.err"
  rc=$?
  [ "$rc" = 0 ] || { echo "UNTIMED_BUILD FAILED $d rc=$rc"; return 2; }
  sig_of "$d" > "$prod.ok"
  printf '%s\t%s\t%s\t%s\t%s\n' "$d" "${CV[$d,product]}" "$(stat -c %s "$prod")" untimed "$(date -Is)" >> "$OUT/index_sizes.tsv"
  return 0
}
ensure_dep() {   # ensure_dep DEP -> 0 ready | 2 blocked | 3 mismatch
  local d=$1 rc
  [ -n "${DRYOK[$d]:-}" ] && return 0
  product_ready "$d" && return 0
  refresh_done
  case ${DONE[$d.r1]:-} in
    TIMEOUT|OOM|KILL) return 2;;
  esac
  if [ -n "${CV[$d,depends]}" ] && [ "${CV[$d,depends]}" != - ]; then   # the dependencies of the dependency first
    local dd; for dd in ${CV[$d,depends]//;/ }; do ensure_dep "$dd"; rc=$?; [ "$rc" != 0 ] && return "$rc"; done
  fi
  if [ "$DRY" != 1 ] && [ -z "${DONE[$d.r1]:-}" ] && selected "$d"; then
    run_one "$d" 1; rc=$?; [ "$rc" != 0 ] && return "$rc"
    [ "${DONE[$d.r1]:-}" = OK ] && return 0
    return 2
  fi
  untimed_build "$d"
}
run_cell_rep() {   # run_cell_rep ID REP -> 0 | 3
  local id=$1 rep=$2 d rc
  wants "$id" "$rep" || return 0
  finished "$id.r$rep" && return 0
  [ -n "${TRIED[$id.r$rep]:-}" ] && return 0
  if [ -n "${CV[$id,depends]}" ] && [ "${CV[$id,depends]}" != - ]; then
    for d in ${CV[$id,depends]//;/ }; do
      ensure_dep "$d"; rc=$?
      case $rc in
        0) ;;
        2) echo "BLOCKED $id: dependency $d failed or timed out"
           [ "$DRY" = 1 ] || printf '%s\t%s\t%s\n' "$(date -Is)" "$id" "$d" >> "$OUT/blocked.txt"; return 0;;
        *) return "$rc";;
      esac
    done
  fi
  run_one "$id" "$rep"
}
order_cells() {   # order_cells K -> ORDER: products first, then the cells that define a reference, then the rest rotated by K quarters
  local k=$1 id i n s=0; local -a prod=() first=() rest=()
  for id in "${IDS[@]}"; do
    selected "$id" || continue
    case ${CV[$id,phase]} in
      index|conv|qconv) prod+=("$id");;
      *) if [ "${CV[$id,refdef]}" = 1 ]; then first+=("$id"); else rest+=("$id"); fi;;
    esac
  done
  n=${#rest[@]}; [ "$n" -gt 0 ] && s=$(( (k * n / 4) % n ))
  ORDER=("${prod[@]}" "${first[@]}")
  for ((i = 0; i < n; i++)); do ORDER+=("${rest[(i + s) % n]}"); done
}

write_env() {   # everything needed to interpret the numbers, one file per start
  local f b
  {
    echo "date: $(date -Is)"; echo "kernel: $(uname -srm)"; echo "profile: ${PROFILE:-custom}  reps: $REPS  cells: $CELLS"
    echo "threads: FP_MAX_THREADS=$FP_MAX_THREADS FP_THREADS=${FP_THREADS:-}  memory limit: ${FP_MAXMEM_GB}G  timeout scale: $FP_TIMEOUT_SCALE"
    echo "Cpus_allowed_list: $(grep Cpus_allowed_list /proc/self/status | cut -f2)"; echo "uptime: $(uptime)"
    echo "--- lscpu"; lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Core|Socket|NUMA node|L2|L3'
    echo "--- free -h"; free -h
    echo "--- filesystem of the data and run directories"; df -hT "$FP_DATA" "$OUT" 2>&1 | cat
    echo "--- sha256 of the binaries"
    for b in "$FP_BIN_BCF" "$FP_BIN_PBWT" "$FP_BIN_MUPBWT" "$FP_BIN_PP" "$FP_BIN_SYL" "$FP_BIN_XLSUM" "$FP_BIN_BCFTOOLS"; do [ -f "$b" ] && sha256sum "$b"; done
    echo "--- versions"; "$FP_BIN_BCF" --version 2>&1 | head -1
    [ -f "$FP_TOOLS/bin/BUILD_INFO.txt" ] && cat "$FP_TOOLS/bin/BUILD_INFO.txt"
    echo "--- sha256 of the cell table and the driver"; sha256sum "$CELLS" "$0"
  } > "$OUT/env.txt.$$" 2>&1
  mv -f "$OUT/env.txt.$$" "$OUT/env.txt.$(date +%s)"
}

# ---- main -----------------------------------------------------------------------------------------------------------------
if [ "$FP_MAXMEM_GB" -gt 0 ] 2>/dev/null && command -v prlimit > /dev/null 2>&1; then
  FP_MEMLIMIT_CMD="prlimit --as=$((FP_MAXMEM_GB * 1073741824)) --"
fi
[ "$DRY" = 1 ] || for b in "$FP_BIN_BCF"; do [ -x "$b" ] || { echo "missing binary $b (make; bash tools/build.sh)" >&2; exit 2; }; done
PASSES="c $(seq -s ' ' 1 "$REPS")"
echo "== run_cells $(date) profile=${PROFILE:-custom} cells=$CELLS reps=$REPS dry=$DRY load $(cut -d' ' -f1-3 /proc/loadavg)"
[ "$DRY" = 1 ] || write_env
[ -s "$OUT/MISMATCH" ] && { echo "MISMATCH present:"; cat "$OUT/MISMATCH"; exit 3; }
refresh_done
recheck_pending || exit 3
k=0
for rep in $PASSES; do
  refresh_done
  order_cells "$k"
  echo "== pass $rep ($(date '+%F %T'), ${#ORDER[@]} cells, load $(cut -d' ' -f1 /proc/loadavg))"
  for id in "${ORDER[@]}"; do
    r=$rep; case ${CV[$id,phase]} in index|conv|qconv) r=1;; esac   # index / conversion cells (one timed run) run at the start of pass 1
    [ "$rep" = c ] && case ${CV[$id,phase]} in index|conv|qconv) continue;; esac
    run_cell_rep "$id" "$r"; rc=$?
    [ "$rc" = 3 ] && { echo "STOP: count mismatch"; exit 3; }
  done
  k=$((k + 1))
done
recheck_pending || exit 3
if [ -f "$OUT/refpending.tsv" ]; then
  while IFS=$'\t' read -r key _ _ rk _; do ref_get "$rk"; [ -z "$REF" ] && echo "WARNING unchecked count: $key $rk (no reference defined)"; done < "$OUT/refpending.tsv"
fi
if [ "$DRY" != 1 ]; then
  nf=$(awk -F'\t' 'NR > 1 && $13 != "OK" {n++} END {print n + 0}' "$RES")
  echo "DONE ($nf runs not OK in $RES; failed dependencies in $OUT/blocked.txt if any)"
fi
exit 0
