#!/bin/bash
# build.sh -- build HTSlib, fp-pbwt and the compared tools from the sources fetched by fetch.sh.
# Everything lands in $FP_TOOLS/bin (binaries) and $FP_TOOLS/src (sources); fp-pbwt-bcf / fp-pbwt-bm are built in the repository root.
# Needs: gcc/g++ (C11/C++17, OpenMP), make, cmake >= 3.16, autoconf/automake/libtool (muPBWT builds an HTSlib git checkout),
#        zlib, bzip2 and lzma development headers.  Usage: bash tools/build.sh [name ...]  (htslib fp-pbwt pbwt parallel_pbwt muPBWT syllable bcftools)
# Each tool is built in its own subshell; a failure is reported at the end and does not stop the others.
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$HERE/../config.sh"
JOBS=${JOBS:-$(( FP_NPROC < 8 ? FP_NPROC : 8 ))}
export CC=${CC:-gcc} CXX=${CXX:-g++}
mkdir -p "$FP_TOOLS/bin" "$FP_TOOLS/src"
HT=$FP_HTSLIB
HTLIBS="$HT/libhts.a -lpthread -lz -lm -lbz2 -llzma"
want=" $* "; [ $# -eq 0 ] && want=" htslib fp-pbwt pbwt parallel_pbwt muPBWT syllable bcftools "
FAIL=""
step() { [[ $want == *" $1 "* ]]; }

step htslib && { echo "== htslib"; (
  set -e; cd "$HT"
  [ -f config.status ] || ./configure --disable-libcurl --disable-gcs --disable-s3 -q
  make -j"$JOBS" lib-shared lib-static > /dev/null
  ls -l libhts.a libhts.so
) || FAIL="$FAIL htslib"; }

step fp-pbwt && { echo "== fp-pbwt"; (
  set -e; cd "$FP_ROOT"
  make HTSLIB="$HT" -j"$JOBS" fp-pbwt-bcf fp-pbwt-bm
) || FAIL="$FAIL fp-pbwt"; }

step pbwt && { echo "== pbwt (Durbin)"; (
  set -e; cd "$FP_TOOLS/src/pbwt"
  make HTSDIR="$HT" CC="$CC" LDLIBS="$HTLIBS" -j"$JOBS"
  cp pbwt "$FP_TOOLS/bin/pbwt"
) || FAIL="$FAIL pbwt"; }

step parallel_pbwt && { echo "== parallel_pbwt"; (
  set -e; cd "$FP_TOOLS/src/parallel_pbwt"
  make app HTSLIB_PATH="$HT" CXX="$CXX" LD="$CXX" LDFLAGS="-O3" LIBS="$HTLIBS" -j"$JOBS"
  cp app "$FP_TOOLS/bin/parallel_pbwt"
) || FAIL="$FAIL parallel_pbwt"; }

step muPBWT && { echo "== muPBWT"; (
  set -e; cd "$FP_TOOLS/src/muPBWT"
  # its CMake fetches HTSlib and sdsl-lite at HEAD; the pinned checkouts of fetch.sh replace them
  if ! command -v autoreconf > /dev/null; then
    mkdir -p "$FP_TOOLS/src/stubbin"; printf '#!/bin/sh\nexit 0\n' > "$FP_TOOLS/src/stubbin/autoreconf"; chmod +x "$FP_TOOLS/src/stubbin/autoreconf"
    export PATH="$FP_TOOLS/src/stubbin:$PATH"
  fi
  rm -rf build
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DFETCHCONTENT_SOURCE_DIR_HTSLIB="$FP_TOOLS/src/htslib-git" \
        -DFETCHCONTENT_SOURCE_DIR_SDSL="$FP_TOOLS/src/sdsl-lite" -DCMAKE_POLICY_VERSION_MINIMUM=3.5 > /dev/null
  cmake --build build -j"$JOBS"
  cp build/mupbwt "$FP_TOOLS/bin/mupbwt"
) || FAIL="$FAIL muPBWT"; }

step syllable && { echo "== Syllable-PBWT driver + xlsum"; (
  set -e
  "$CXX" -std=c++17 -Wshadow -Wall -O2 -Wno-unused-result -I"$FP_TOOLS/src/Syllable-PBWT" \
        -o "$FP_TOOLS/bin/syllable_batch" "$HERE/syllable/syllable_batch.cpp"
  "$CC" -O2 -Wall -o "$FP_TOOLS/bin/xlsum" "$HERE/syllable/xlsum.c"
) || FAIL="$FAIL syllable"; }

step bcftools && { echo "== bcftools"; (
  set -e; cd "$FP_TOOLS/src/bcftools-1.21"
  [ -f config.status ] || ./configure --with-htslib="$HT" --disable-libgsl --disable-perl-filters LDFLAGS="-Wl,-rpath,$HT" -q
  make -j"$JOBS" > /dev/null
  cp bcftools "$FP_TOOLS/bin/bcftools"
) || FAIL="$FAIL bcftools"; }

{
  echo "built: $(date -Is)"; "$CC" --version | head -1; "$CXX" --version | head -1; cmake --version | head -1
  echo "--- sha256"; ( cd "$FP_TOOLS/bin" && sha256sum * 2> /dev/null ); [ -f "$FP_ROOT/fp-pbwt-bcf" ] && ( cd "$FP_ROOT" && sha256sum fp-pbwt-bcf fp-pbwt-bm 2> /dev/null )
  echo "--- pins"; grep -v '^#' "$HERE/pins.tsv" | cut -f1,4
  echo "failed builds:${FAIL:- none}"
} > "$FP_TOOLS/bin/BUILD_INFO.txt"
cat "$FP_TOOLS/bin/BUILD_INFO.txt"
[ -z "$FAIL" ]
