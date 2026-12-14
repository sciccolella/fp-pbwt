#!/bin/bash
# fifo_exec.sh -- the command of the count pass for tools that write their matches to files instead of stdout
# (muPBWT `-o FILE`, parallel_pbwt `-o PREFIX` -> PREFIX_0..PREFIX_{T-1}). Called by run_cells.sh inside /usr/bin/time and
# timeout, so the readers' CPU and their back-pressure are part of the measured region (like `| wc -lc` for stdout tools).
#
# usage: fifo_exec.sh wc|cat FIFO [FIFO...] -- CMD [ARGS...]
#   The FIFOs already exist (mkfifo by the driver). One reader per FIFO starts BEFORE the tool, so the tool's open() for
#   writing finds a reader: wc writes "<lines> <bytes>" to FIFO.cnt (count pass), cat discards the text .
# Exit: the tool's status; 99 if the tool succeeded but a reader never saw its writer (the tool did not open that FIFO, i.e. the
#   output-name assumption is wrong; the readers are killed after 10 s so the run cannot hang).
set -u
rd=$1; shift
fifos=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do fifos+=("$1"); shift; done
[ $# -gt 0 ] && shift
pids=()
for f in "${fifos[@]}"; do
  if [ "$rd" = wc ]; then wc -lc < "$f" > "$f.cnt" & else cat "$f" > /dev/null & fi
  pids+=($!)
done
"$@"
rc=$?
# normal case: every reader already got EOF when the tool closed its file, the watchdog is killed at once
( trap 'kill $s 2>/dev/null; exit 0' TERM; sleep 10 & s=$!; wait $s; kill "${pids[@]}" 2>/dev/null && echo "fifo_exec: FIFO reader(s) never opened by the tool, killed" >&2 ) &
wd=$!
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
kill "$wd" 2>/dev/null; wait "$wd" 2>/dev/null
[ "$rc" = 0 ] && [ "$fail" = 1 ] && rc=99
exit "$rc"
