# Shared setup, sourced by the test scripts (not run directly).
#   REPO       root of the repository
#   T          this directory
#   TEST_WORK  directory for fixtures, caches and outputs (default: test/work, git-ignored)
# If HTSLIB is set (the HTSlib build or install prefix used to compile), the directory that holds
# libhts.so is added to LD_LIBRARY_PATH; otherwise the system library (or the rpath the Makefile
# recorded when built with HTSLIB=...) is used.
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T="$REPO/test"
TEST_WORK="${TEST_WORK:-$REPO/test/work}"
if [ -n "${HTSLIB:-}" ]; then
  for _d in "$HTSLIB/lib" "$HTSLIB"; do
    if ls "$_d"/libhts.so* "$_d"/libhts.dylib >/dev/null 2>&1; then
      export LD_LIBRARY_PATH="$_d${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
      break
    fi
  done
fi
# numpy must not start a BLAS thread pool in every helper process
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
