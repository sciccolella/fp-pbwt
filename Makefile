# fp-pbwt -- build and test.
#
#   make                       build fp-pbwt-bcf and fp-pbwt-bm
#   make HTSLIB=/path/to/htslib   HTSlib build tree (headers in $(HTSLIB)/htslib/, libhts in $(HTSLIB));
#                                 without it, pkg-config / the system HTSlib is used
#   make test                  correctness checks (small, a few minutes), see test/README.md
#   make debug                 AddressSanitizer + UBSan build into build/asan/
#   make NATIVE=1              -march=native (tuned for this machine, not portable)
#   make ARCH=-march=x86-64    scalar code paths on any x86-64 (same output, slower)
#   make LIBOMP=/path          OpenMP runtime (Apple clang only)
#   make CFLAGS+=-DPP_LIBDEFLATE INFLATE_LIBS=-ldeflate   inflate BGZF with libdeflate instead of zlib

CC ?= cc
VERSION := $(shell cat VERSION)
UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),x86_64)
ARCH ?= -march=x86-64-v3
else
ARCH ?=
endif
ifeq ($(NATIVE),1)
ARCH = -march=native
endif
OUT ?= .
OPT ?= -O3 -DNDEBUG $(ARCH) -falign-functions=64 -falign-loops=32
WARN ?= -Wall -Wextra
CFLAGS ?= $(OPT) $(WARN)
CFLAGS += -DFP_PBWT_VERSION=\"$(VERSION)\"
INFLATE_LIBS ?= -lz

ifdef HTSLIB
HTS_CFLAGS = -I $(HTSLIB)
HTS_LIBS = -L $(HTSLIB) -Wl,-rpath,$(abspath $(HTSLIB)) -lhts
else
HTS_CFLAGS = $(shell pkg-config --cflags htslib 2> /dev/null)
HTS_LIBS = $(shell pkg-config --libs htslib 2> /dev/null || echo -lhts)
endif

APPLE_CLANG := $(shell $(CC) --version 2> /dev/null | grep "Apple clang" > /dev/null && echo 1 || echo 0)
ifeq ($(APPLE_CLANG),1)
LIBOMP ?= /opt/homebrew/opt/libomp
OMP_CFLAGS = -Xpreprocessor -fopenmp -I $(LIBOMP)/include
OMP_LIBS = -L $(LIBOMP)/lib -lomp
else
OMP_CFLAGS = -fopenmp
OMP_LIBS = -fopenmp
endif

BINS = $(OUT)/fp-pbwt-bcf $(OUT)/fp-pbwt-bm
.PHONY: all
all: $(BINS)

$(OUT)/.stamp:
	mkdir -p $(OUT) && touch $@

$(OUT)/iobcf.o: iobcf.c io.h match.h pbidx.h tracing.h fpprof.h | $(OUT)/.stamp
	$(CC) -c $(CFLAGS) $(OMP_CFLAGS) $(HTS_CFLAGS) $< -o $@
$(OUT)/iobm.o: iobm.c io.h tracing.h | $(OUT)/.stamp
	$(CC) -c $(CFLAGS) $(OMP_CFLAGS) $< -o $@
$(OUT)/match.o: match.c match.h pbidx.h | $(OUT)/.stamp
	$(CC) -c $(CFLAGS) $(OMP_CFLAGS) $< -o $@

$(OUT)/fp-pbwt-bcf: fp-pbwt.c $(OUT)/iobcf.o $(OUT)/match.o match.h pbidx.h io.h tracing.h fpprof.h
	$(CC) -o $@ $(CFLAGS) $(OMP_CFLAGS) $(HTS_CFLAGS) -DBF2IOMODE_BCF fp-pbwt.c $(OUT)/iobcf.o $(OUT)/match.o $(OMP_LIBS) $(HTS_LIBS) $(INFLATE_LIBS)

$(OUT)/fp-pbwt-bm: fp-pbwt.c $(OUT)/iobm.o io.h tracing.h
	$(CC) -o $@ $(CFLAGS) $(OMP_CFLAGS) -DBF2IOMODE_BM fp-pbwt.c $(OUT)/iobm.o $(OMP_LIBS)

# helpers: BCF -> binary-matrix converter (input of fp-pbwt-bm) and a BCF record extractor (used by the tests)
bcf2enc: bcftoenc.c tracing.h
	$(CC) -o $@ $(CFLAGS) $(HTS_CFLAGS) bcftoenc.c $(HTS_LIBS)
extract_bcf_subset: extract_bcf_subset.c
	$(CC) -o $@ -O2 $(HTS_CFLAGS) extract_bcf_subset.c $(HTS_LIBS)

# sanitizer build (the recursion rebuilds everything into build/asan with its own flags)
.PHONY: debug
SAN ?= address,undefined
debug:
	$(MAKE) OUT=build/asan CFLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=$(SAN) $(WARN) -DFP_PBWT_VERSION=\\\"$(VERSION)\\\"" all

# ---- tests ---------------------------------------------------------------------------------------------------------------
test/test_fmt: test/test_fmt.c $(OUT)/match.o
	$(CC) -o $@ $(CFLAGS) $(OMP_CFLAGS) -I . $^ $(OMP_LIBS)
# fp-pbwt.c is #included whole (BM variant) so that the real sort kernels are tested
test/test_sort: test/test_sort.c fp-pbwt.c io.h pbidx.h tracing.h $(OUT)/iobm.o
	$(CC) -o $@ $(CFLAGS) $(OMP_CFLAGS) -DBF2IOMODE_BM -I . test/test_sort.c $(OUT)/iobm.o $(OMP_LIBS)

.PHONY: test test-unit
test-unit: test/test_fmt test/test_sort
	test/test_fmt
	test/test_sort
test: all extract_bcf_subset test-unit
	bash test/run_tests.sh

.PHONY: clean
clean:
	-rm -f $(OUT)/*.o $(OUT)/fp-pbwt-bcf $(OUT)/fp-pbwt-bm bcf2enc extract_bcf_subset test/test_fmt test/test_sort
	-rm -rf build

# ---- experiments (see experiments/README.md) ----
.PHONY: smoke figures
smoke:
	$(MAKE) -C experiments smoke
figures:
	$(MAKE) -C experiments figures
