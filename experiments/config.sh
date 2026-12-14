# config.sh -- shared settings of the experiment scripts (sourced, never executed).
# Every value can be overridden from the environment, e.g.  FP_THREADS="1 2 4" make small
# No path in this suite is absolute: everything is relative to the repository or to the variables below.

_cfg_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FP_EXP=${FP_EXP:-$_cfg_dir}                      # experiments/
FP_ROOT=${FP_ROOT:-$(cd "$FP_EXP/.." && pwd)}    # repository root (fp-pbwt-bcf, fp-pbwt-bm are built here)
FP_WORK=${FP_WORK:-$FP_EXP/work}                 # everything generated: tool sources/binaries, data, indexes, run logs (git-ignored)
FP_TOOLS=${FP_TOOLS:-$FP_WORK/tools}             #   tools/src/<name>, tools/bin/<name>
FP_DATA=${FP_DATA:-$FP_WORK/data}                #   input panels and query sets, one folder per dataset
FP_RUNS=${FP_RUNS:-$FP_WORK/runs}                #   raw results of a run, one folder per profile
FP_PANEL_DIR=${FP_PANEL_DIR:-}                   # directory holding the 150k panel and its queries (default: $FP_DATA/150k, see data/fetch_zenodo.sh)

# ---- machine limits (the thread grid and the memory limit are clipped to the machine) -----------------------------------
FP_NPROC=${FP_NPROC:-$(nproc)}
FP_MAX_THREADS=${FP_MAX_THREADS:-$FP_NPROC}      # largest thread count of any cell
_mem_gb=$(awk '/MemTotal/ {printf "%d", $2 / 1048576}' /proc/meminfo 2>/dev/null || echo 8)
FP_MAXMEM_GB=${FP_MAXMEM_GB:-$(( _mem_gb * 9 / 10 ))}   # address-space limit of every timed command (prlimit --as); 0 = none
FP_REPS=${FP_REPS:-3}                            # timed repetitions per cell (the count pass is separate)
FP_TIMEOUT_SCALE=${FP_TIMEOUT_SCALE:-1}          # multiplies the per-cell timeout of the cell table
FP_THREADS=${FP_THREADS:-}                       # thread grid override, e.g. "1 2 4 8"; default: the grid of the profile, clipped to FP_MAX_THREADS

# ---- binaries -------------------------------------------------------------------------------------------------------------
FP_BIN_BCF=${FP_BIN_BCF:-$FP_ROOT/fp-pbwt-bcf}
FP_BIN_PBWT=${FP_BIN_PBWT:-$FP_TOOLS/bin/pbwt}
FP_BIN_MUPBWT=${FP_BIN_MUPBWT:-$FP_TOOLS/bin/mupbwt}
FP_BIN_PP=${FP_BIN_PP:-$FP_TOOLS/bin/parallel_pbwt}
FP_BIN_SYL=${FP_BIN_SYL:-$FP_TOOLS/bin/syllable_batch}
FP_BIN_XLSUM=${FP_BIN_XLSUM:-$FP_TOOLS/bin/xlsum}
FP_BIN_BCFTOOLS=${FP_BIN_BCFTOOLS:-$FP_TOOLS/bin/bcftools}
FP_HTSLIB=${FP_HTSLIB:-$FP_TOOLS/src/htslib-1.21}    # HTSlib build tree (headers in $FP_HTSLIB/htslib/, libhts.so / libhts.a)
