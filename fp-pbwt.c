/* vim: set ft=c */
#include "io.h"
#include "pbidx.h"
#include "tracing.h"
#include <assert.h>
#include <fcntl.h>
#include <omp.h>
#include <pthread.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef BF2IOMODE_BCF
#include "htslib/synced_bcf_reader.h"
#include "match.h"
#endif

#define W 64

#ifdef BF2IOMODE_BCF
/* Active match configuration, or NULL when no -L/-S was given.  Read once per
 * mode function, outside the hot loops. */
static mctx_t *MCTX = NULL;
/* fillpar: the panel file when the team inflates it (main decides,
 * iobcf_raw_probe), NULL = read through htslib */
static const char *FP_RAW = NULL;
static const char *FP_RAWQ = NULL; /* -q: the query file, when the team inflates it too */
#endif

/*
 * Defensive guard: column counters that get stored into a pbidx_t
 * divergence/position value (see cpbwt/cpbwti/cpbwtiLCP) must not exceed
 * PBIDX_MAX or they would silently wrap. Not expected to trigger for the
 * target datasets (columns top out around 6.2M), but BCF input's column
 * count is only known at EOF, so this is checked incrementally.
 */
static inline void pbidx_guard(size_t v) {
  if (v > PBIDX_MAX) {
    fprintf(stderr,
            "fp-pbwt: column index %zu exceeds pbidx_t capacity (%u); "
            "rebuild with a wider pbidx_t\n",
            v, (unsigned)PBIDX_MAX);
    exit(EXIT_FAILURE);
  }
}

#define DBDUMP
uint8_t DO_DUMP = 0;
#ifdef DBDUMP
#define CDUMP8(i, c)                                                           \
  do {                                                                         \
    if (DO_DUMP) {                                                             \
      printf("%zu:", (size_t)(i));                                             \
      size_t cdump_j__;                                                        \
      for (cdump_j__ = 0; cdump_j__ < nrow - 1; cdump_j__++)                   \
        printf("%u ", c[cdump_j__]);                                           \
      printf("%u", c[cdump_j__]);                                              \
      fputc(0xA, stdout);                                                      \
    }                                                                          \
  } while (0)

#define CDUMP(i, c)                                                            \
  do {                                                                         \
    if (DO_DUMP) {                                                             \
      printf("%zu:", (size_t)(i));                                             \
      size_t cdump_j__;                                                        \
      for (cdump_j__ = 0; cdump_j__ < nrow - 1; cdump_j__++)                   \
        printf("%llu ", c[cdump_j__]);                                         \
      printf("%llu", c[cdump_j__]);                                            \
      fputc(0xA, stdout);                                                      \
    }                                                                          \
  } while (0)
#define PDUMPR(i, p)                                                           \
  do {                                                                         \
    if (DO_DUMP) {                                                             \
      printf("%zu:", (size_t)(i));                                             \
      size_t pdump_j__;                                                        \
      for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                   \
        printf(PBIDX_FMT " ", (p)->a[pdump_j__]);                              \
      printf(PBIDX_FMT, (p)->a[pdump_j__]);                                    \
      fputc('|', stdout);                                                      \
      for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                   \
        printf("%zu ", (size_t)(i) + 1 - (p)->d[pdump_j__]);                   \
      printf("%zu", (size_t)(i) + 1 - (p)->d[pdump_j__]);                      \
      fputc(0xA, stdout);                                                      \
    }                                                                          \
  } while (0)
#define PDUMP(i, p)                                                            \
  do {                                                                         \
    if (DO_DUMP) {                                                             \
      printf("%zu:", (size_t)(i));                                             \
      size_t pdump_j__;                                                        \
      for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                   \
        printf(PBIDX_FMT " ", (p)->a[pdump_j__]);                              \
      printf(PBIDX_FMT, (p)->a[pdump_j__]);                                    \
      fputc('|', stdout);                                                      \
      for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                   \
        printf(PBIDX_FMT " ", (p)->d[pdump_j__]);                              \
      printf(PBIDX_FMT, (p)->d[pdump_j__]);                                    \
      fputc(0xA, stdout);                                                      \
    }                                                                          \
  } while (0)

#define PDUMP_SEQR(s, e, p)                                                    \
  do {                                                                         \
    for (size_t pdump_ix__ = (s); pdump_ix__ < (e); pdump_ix__++) {            \
      if (DO_DUMP) {                                                           \
        printf("%zu:", (size_t)(pdump_ix__));                                  \
        size_t pdump_j__;                                                      \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->a[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->a[pdump_j__]);                      \
        fputc('|', stdout);                                                    \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf("%zu ", 1 + (pdump_ix__) - (p)[pdump_ix__]->d[pdump_j__]);    \
        printf("%zu", 1 + (pdump_ix__) - (p)[pdump_ix__]->d[pdump_j__]);       \
        fputc(0xA, stdout);                                                    \
      }                                                                        \
    }                                                                          \
  } while (0)
#define PDUMP_SEQ(s, e, p)                                                     \
  do {                                                                         \
    for (size_t pdump_ix__ = (s); pdump_ix__ < (e); pdump_ix__++) {            \
      if (DO_DUMP) {                                                           \
        printf("%zu:", (size_t)(pdump_ix__));                                  \
        size_t pdump_j__;                                                      \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->a[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->a[pdump_j__]);                      \
        fputc('|', stdout);                                                    \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->d[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->d[pdump_j__]);                      \
        fputc(0xA, stdout);                                                    \
      }                                                                        \
    }                                                                          \
  } while (0)
#define PDUMP_SEQ_OFFSETR(s, e, p, offset)                                     \
  do {                                                                         \
    for (size_t pdump_ix__ = (s); pdump_ix__ < (e); pdump_ix__++) {            \
      if (DO_DUMP) {                                                           \
        printf("%zu:", (size_t)(offset) + (size_t)(pdump_ix__));               \
        size_t pdump_j__;                                                      \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->a[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->a[pdump_j__]);                      \
        fputc('|', stdout);                                                    \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf("%zu ",                                                       \
                 offset + pdump_ix__ + 1 - (p)[pdump_ix__]->d[pdump_j__]);     \
        printf("%zu",                                                          \
               offset + pdump_ix__ + 1 - (p)[pdump_ix__]->d[pdump_j__]);       \
        fputc(0xA, stdout);                                                    \
      }                                                                        \
    }                                                                          \
  } while (0)
#define PDUMP_SEQ_OFFSET(s, e, p, offset)                                      \
  do {                                                                         \
    for (size_t pdump_ix__ = (s); pdump_ix__ < (e); pdump_ix__++) {            \
      if (DO_DUMP) {                                                           \
        printf("%zu:", (size_t)(offset) + (size_t)(pdump_ix__));               \
        size_t pdump_j__;                                                      \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->a[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->a[pdump_j__]);                      \
        fputc('|', stdout);                                                    \
        for (pdump_j__ = 0; pdump_j__ < nrow - 1; pdump_j__++)                 \
          printf(PBIDX_FMT " ", (p)[pdump_ix__]->d[pdump_j__]);                \
        printf(PBIDX_FMT, (p)[pdump_ix__]->d[pdump_j__]);                      \
        fputc(0xA, stdout);                                                    \
      }                                                                        \
    }                                                                          \
  } while (0)
#else
#define PDUMP(p)
#define PDUMP_SEQ(s, e, p)
#endif

#define FREE(x)                                                                \
  do {                                                                         \
    free((x));                                                                 \
    (x) = NULL;                                                                \
  } while (0)

/* Checked allocations (fillpar path, pbwtad_new): on failure one
 * clear message (bytes, what for) and exit status 1, instead of a crash on a
 * NULL pointer.  The memory model is in README.md, section "Memory". */
static void *__attribute__((noinline)) fp_oom(size_t n, const char *what) {
  fprintf(stderr,
          "fp-pbwt: out of memory: %zu bytes for %s (the memory model is in "
          "README.md, section \"Memory\"; fewer threads, -t, need less)\n",
          n, what);
  exit(EXIT_FAILURE);
}
static inline void *fp_chk(void *p, size_t n, const char *what) {
  if (__builtin_expect(!p && n, 0))
    fp_oom(n, what);
  return p;
}
#define XMALLOC(n, what) fp_chk(malloc(n), (n), (what))
#define XCALLOC(k, sz, what) fp_chk(calloc((k), (sz)), (k) * (sz), (what))
#define XREALLOC(p, n, what) fp_chk(realloc((p), (n)), (n), (what))

#define SWAP(x, y)                                                             \
  do {                                                                         \
    typeof((x)) tmp = (x);                                                     \
    (x) = (y);                                                                 \
    (y) = tmp;                                                                 \
  } while (0)

#define parr(n, a, fmt)                                                        \
  do {                                                                         \
    for (int parr_i__ = 0; parr_i__ < (n); parr_i__++) {                       \
      printf((fmt), (a)[parr_i__]);                                            \
    }                                                                          \
    puts("");                                                                  \
  } while (0)

typedef struct pbwtad pbwtad;
struct pbwtad {
  pbidx_t *a;
  pbidx_t *d;
};

/* Distinct-key rank sort (defined after the column kernels, below cpbwti). */
static void __attribute__((noinline))
rsx_sort(size_t n, const uint64_t *restrict c, pbidx_t *src, pbidx_t *dst,
         pbidx_t *aux);

/*
 * Stable sort of the permutation `s[n]` by the 64-bit key c[s[j]] (`c` is
 * indexed by row), in place, using externally allocated `aux[n]`.
 * The same permutation as an 8-pass LSD radix sort, ~5x faster on real
 * windows: see rsx_sort.
 */
void __attribute__((noinline))
rrsortx(size_t n, uint64_t *c, pbidx_t *s, pbidx_t *aux) {
  rsx_sort(n, c, s, s, aux);
}

/*
 * Same as rrsortx, but reads the starting permutation from `src` instead of
 * sorting in place: `src` is left untouched, and the sorted result lands in
 * `dst` (never in `src` or `aux`). Lets a caller double-buffer by
 * pointer-swapping whole pbwtad structs across windows instead of memcpy-ing
 * a snapshot of the previous window's `a` array before every sort.
 */
void __attribute__((noinline))
rrsortx_src(size_t n, uint64_t *c, pbidx_t *src, pbidx_t *dst, pbidx_t *aux) {
  rsx_sort(n, c, src, dst, aux);
}

/*
 * Sort `c[n]`, sorted permutations will be in saved in `s[n]`,
 * without using externally allocated `aux[n]` auxiliary array.
 * This version assumes the `s` array to be already initialized.
 */
void rrsortx_noaux(size_t n, uint64_t *c, pbidx_t *s) {
  pbidx_t *tmp;
  size_t j;
  pbidx_t *pre = s;
  pbidx_t *post = malloc(n * sizeof *post);
  uint8_t b;

  for (size_t i = 0; i < 8; i++) {
    size_t cnt[256] = {0};

    // frequencies
    for (j = 0; j < n; j++) {
      b = (c[j] >> (8 * i)) & 0xFFULL;
      cnt[b]++;
    }
    // prefix sum
    for (size_t j = 1; j < 256; j++)
      cnt[j] += cnt[j - 1];
    // sorting
    for (ssize_t j = n - 1; j >= 0; --j) {
      b = (c[pre[j]] >> (8 * i)) & 0xFFULL;
      cnt[b]--;
      post[cnt[b]] = pre[j];
    }
    // swap s and aux
    tmp = pre;
    pre = post;
    post = tmp;
  }
  FREE(post);
}

/*
 * Sort `c[n]`, sorted permutations will be in saved in `s[n]`,
 * using externally allocated `aux[n]` auxiliary array.
 * This version initialize the sorting from position 0,
 * meaning that there will be a pass of setting the initial
 * positions array to 1..n
 */
void rrsort0(size_t n, uint64_t *c, pbidx_t *s, pbidx_t *aux) {
  pbidx_t *tmp;
  size_t j;
  pbidx_t *pre = s;
  pbidx_t *post = aux;
  uint8_t b;

  // this is needed if:
  // 1. we want to sort numbers
  // 2. this is the first iteration
  //
  // In normal BWT cases we assume to have
  // `s` equal to the sorting of the previous "column"
  for (size_t i = 0; i < n; ++i)
    pre[i] = (pbidx_t)i;

  for (size_t i = 0; i < 8; i++) {
    size_t cnt[256] = {0};

    // frequencies
    for (j = 0; j < n; j++) {
      b = (c[j] >> (8 * i)) & 0xFFULL;
      cnt[b]++;
    }
    // prefix sum
    for (size_t j = 1; j < 256; j++)
      cnt[j] += cnt[j - 1];
    // sorting
    for (ssize_t j = n - 1; j >= 0; --j) {
      b = (c[pre[j]] >> (8 * i)) & 0xFFULL;
      cnt[b]--;
      post[cnt[b]] = pre[j];
    }
    // swap s and aux
    tmp = pre;
    pre = post;
    post = tmp;
  }
}

/* Compute *p's reverse auxiliary pbwt arrays in *rev
 * rev->a[i] contains the position of row #i in in p->a[]
 * rev->a[p->a[i]] = i = p->a[rev->a[i]]
 *
 * rev->d[i] instead contains the divergence of row i in p->a[]
 * rev->d[p->a[i]] = p->d[i] = p->d[rev->a[p->a[i]]]
 *
 * run this after rrsorting and before computing div on windows
 */
void reversec(pbwtad *p, pbwtad *rev, size_t n) {
  for (size_t i = 0; i < n; i++) {
    rev->a[p->a[i]] = (pbidx_t)i;
    rev->d[p->a[i]] = p->d[i]; // == p->d[rev->a[i]]
    assert(rev->d[p->a[i]] == p->d[rev->a[p->a[i]]]);
  }
}
void reversecprev(pbwtad *p, pbwtad *pp, pbwtad *rev, size_t n) {
  for (size_t i = 0; i < n; i++) {
    rev->a[p->a[i]] = (pbidx_t)i;
    rev->d[p->a[i]] = pp->d[i]; // == p->d[rev->a[i]]
  }
}

/*
 * Recover divergence of a match possibly longer than W.
 * Iterates over the range between previous and current row in p->a
 * using the previous pbwt array. Compute correct divergence using
 * reverse arrays computed by reversec
 * WARN: prev (current pbwt reverse) is not used, consider not memcpy in
 * wapprox computation if not needed.
 */
pbidx_t recover_div(size_t n, size_t w, size_t i, size_t i0, uint64_t *c,
                   pbwtad *p, pbwtad *ppr, pbwtad *prev, pbwtad *pprrev) {
  (void)n;
  (void)c;
  (void)p;
  (void)prev;

  pbidx_t d;
  size_t j = pprrev->a[i];
  pbidx_t min = ppr->d[j];

  for (size_t j = (pprrev->a[i0]) + 1; j < (pprrev->a[i]); j++) {
    if (ppr->d[j] < min) {
      min = ppr->d[j];
    }
  }
  d = (pbidx_t)w + min;
  return d;
}

/*
 * compute the divergence of the first w64 windows
 */
void divc0(size_t n, uint64_t *c, pbwtad *p) {
  uint64_t x = 0;
  p->d[0] = 0;
  for (size_t i = 1; i < n; i++) {
    x = c[p->a[i]] ^ c[p->a[i - 1]];
    p->d[i] = x ? __builtin_clzll(x) : 64;
  }
}

/*
 * Computes the divergence of a generic w64 window;
 * LCP values equal to the window size get recoverd by recover_div function
 */
void divc(size_t n, uint64_t *c, pbwtad *p, pbwtad *ppr, pbwtad *prev,
          pbwtad *pprrev, size_t wi) {
  // c contains 64bit-encoded ints
  // xor of each c[s[i]] and its preceeding;
  // x[0] contains no information, previous x information is discarded;
  // here 64 is the size of the window
  uint64_t x = 0;
  size_t w = wi ? wi : W;
  pbidx_t div;
  p->d[0] = 0;

  for (size_t i = 1; i < n; i++) {
    x = c[p->a[i]] ^ c[p->a[i - 1]];
    div = x ? __builtin_clzll(x) : w;
    p->d[i] = (div >= w) ? recover_div(n, w, p->a[i], p->a[i - 1], c, p, ppr,
                                       prev, pprrev)
                         : div;
  }
}

static inline pbwtad *pbwtad_new(size_t n) {
  pbwtad *p = XMALLOC(sizeof *p, "a PBWT state");
  // a and d are allocated as a single contiguous 2*n block (a is the base,
  // d is the second half); this is two mallocs instead of three, and keeps
  // a/d adjacent in memory. PBWTAD_FREE relies on `a` being the block's
  // base pointer for every pbwtad, however constructed (see cpbwt()).
  pbidx_t *block = XMALLOC(2 * n * sizeof *block, "a PBWT state (a, d)");
  p->a = block;
  p->d = block + n;
  return p;
}

#define PBWTAD_FREE(p)                                                         \
  do {                                                                         \
    /* a/d share one allocation with `a` as its base pointer (see            \
     * pbwtad_new/cpbwt); free only `a`, and just clear `d` to avoid a       \
     * dangling pointer being used after the block is gone. */               \
    FREE((p)->a);                                                              \
    (p)->d = NULL;                                                             \
    FREE(p);                                                                   \
  } while (0)

/*
 * Given the current column index, swaps divergence values
 * between LCP and starting position of a match.
 *
 * Window computation is currently written using LCP values,
 * i.e. length of the actual longest co-lexicographical match
 * between p->a[i] and p->a[i-1],
 * while linear computation relis on "classical" divergence
 * definition of "starting position of the longest match
 * between p->a[i] and p->a[i-1]
 *
 * For testing only
 */
void swapdiv(pbwtad *p, size_t n, size_t k) {
  for (size_t t = 0; t < n; t++) {
    p->d[t] = 1 + k - p->d[t];
  }
}

/* Number of zeros in c[0..n-1].  Since the prefix array is a permutation of
 * 0..n-1, this equals the number of loop iterations below whose mask is 0,
 * Sequential byte pass, auto-vectorizes. */
static inline size_t count_zeros(size_t n, const uint8_t *restrict c) {
  size_t n0 = 0;
  for (size_t t = 0; t < n; t++)
    n0 += (c[t] == 0);
  return n0;
}

static pbwtad *cpbwt(size_t n, uint8_t *restrict c, pbwtad *restrict p) {
  static pbidx_t k = 1;

  pbwtad *ret = malloc(sizeof *ret);
  // single 2*n block, `a` as base — see pbwtad_new/PBWTAD_FREE.
  pbidx_t *block = malloc(2 * n * sizeof *block);
  ret->a = block;
  ret->d = block + n;

  // zeros land at 0.., ones directly at n0.. — no staging, no trailing memcpy
  size_t r = 0, q = count_zeros(n, c);
  pbidx_t f = k, g = k;

  size_t i;
  for (i = 0; i < n; i++) {
    pbidx_t idx = p->a[i];
    pbidx_t ddx = p->d[i];

    f = (ddx > f) ? ddx : f;
    g = (ddx > g) ? ddx : g;

    size_t mask = c[idx];
    size_t pos = mask ? q : r; // cmov
    pbidx_t dv = mask ? g : f; // cmov
    ret->a[pos] = idx;
    ret->d[pos] = dv;

    f &= -mask;       // f = 0 if mask == 0, unchanged if mask == 1
    g &= -(1 - mask); // g = 0 if mask == 1, unchanged if mask == 0
    q += mask;        // Increment q if mask is 1
    r += mask ^ 1;    // Increment r if mask is 0
  }

  k++;
  pbidx_guard(k);
  return ret;
}

/* BUG: (possibily?, needs testing)
 * use cpbwt std version (withtout *LCP) and then swap divergence
 * with swapdiv if necessary.
 */
static int cpbwtiLCP(size_t n, size_t k, uint8_t *restrict c,
                     pbwtad *restrict pp, pbwtad *restrict pc) {
  pbidx_guard(k);
  swapdiv(pp, n, k - 1);

  // zeros land at 0.., ones directly at n0.. — no staging, no trailing memcpy
  size_t r = 0, q = count_zeros(n, c);
  pbidx_t f = (pbidx_t)k + 1, g = (pbidx_t)k + 1;

  size_t i;
  for (i = 0; i < n; i++) {
    pbidx_t idx = pp->a[i];
    pbidx_t ddx = pp->d[i];

    f = (ddx > f) ? ddx : f;
    g = (ddx > g) ? ddx : g;

    size_t mask = c[idx];
    size_t pos = mask ? q : r; // cmov
    pbidx_t dv = mask ? g : f; // cmov
    pc->a[pos] = idx;
    pc->d[pos] = dv;

    f &= -mask;       // f = 0 if mask == 0, unchanged if mask == 1
    g &= -(1 - mask); // g = 0 if mask == 1, unchanged if mask == 0
    q += mask;        // Increment q if mask is 1
    r += mask ^ 1;    // Increment r if mask is 0
  }

  swapdiv(pc, n, k);
  return 1;
}

static int cpbwti(size_t n, uint8_t *restrict c, pbwtad *restrict pp,
                  pbwtad *restrict pc) {
  static pbidx_t k = 1;

  // zeros land at 0.., ones directly at n0.. — no staging, no trailing memcpy
  size_t r = 0, q = count_zeros(n, c);
  pbidx_t f = k, g = k;

  size_t i;
  for (i = 0; i < n; i++) {
    pbidx_t idx = pp->a[i];
    pbidx_t ddx = pp->d[i];

    f = (ddx > f) ? ddx : f;
    g = (ddx > g) ? ddx : g;

    size_t mask = c[idx];
    size_t pos = mask ? q : r; // cmov
    pbidx_t dv = mask ? g : f; // cmov
    pc->a[pos] = idx;
    pc->d[pos] = dv;

    f &= -mask;       // f = 0 if mask == 0, unchanged if mask == 1
    g &= -(1 - mask); // g = 0 if mask == 1, unchanged if mask == 0
    q += mask;        // Increment q if mask is 1
    r += mask ^ 1;    // Increment r if mask is 0
  }

  k++;
  pbidx_guard(k);
  return 1;
}

/*
 * rsx_sort: the body of rrsortx / rrsortx_src.
 *
 * A 64-column window has few distinct keys (chr20, n = 5008: median 73, max
 * 635 of 5008) and, in the starting (PBWT) order, ~91 % of neighbouring rows
 * share the whole key. So instead of 8 radix passes over the rows:
 *   1. rsx_hash: one pass in src order maps every row's key to a dense id
 *      0..m-1 (open-addressing hash, probed only where the key differs from
 *      the previous row's) and counts each id;
 *   2. rsx_sortkeys: sort the m distinct keys;
 *   3. rsx_scatter: one stable counting pass by rank, src -> dst.
 * A window with more than n / RSX_FALLBACK_DIV distinct keys (never seen on
 * real data) stops the hash pass at the first key over the limit and goes to
 * rsx_radix11, a 6-pass LSD radix sort with 11-bit digits. Both paths give
 * exactly the permutation of a stable sort by key, as an 8-pass sort.
 *
 * Contract: src == dst is the in-place (rrsortx) form; with src != dst, src
 * is never written. aux[n] is scratch and aliases neither. n <= PBIDX_MAX
 * (main rejects larger panels), so every count, slot and id fits uint32_t.
 *
 * Scratch is per thread (`__thread`: every OpenMP thread has its own, no
 * sharing, no locks), grown on demand and reused across calls (~440 KB per
 * thread at n = 5008). A thread's first allocation registers it with a
 * pthread key whose destructor frees it when the thread exits (OpenMP
 * runtimes that join their workers at exit, e.g. LLVM's libomp; LeakSanitizer
 * reported them otherwise); the main thread's stays reachable from its TLS.
 */
#define RSX_FALLBACK_DIV 4

typedef struct {
  uint64_t key;
  uint32_t gen; /* in use in the current call iff gen == rsx_ctx.gen */
  uint32_t id;
} rsx_slot_t;

typedef struct {
  rsx_slot_t *tab; /* 2^tbits >= 2n slots: load <= 1/8 at m <= n / 4 */
  uint32_t tbits;
  uint32_t gen;   /* call stamp, so the table is never cleared per call */
  size_t cap;     /* n the arrays below can hold */
  uint32_t *ids;  /* ids[j]: dense id of c[src[j]] */
  uint64_t *dkey; /* dkey[id]: the distinct keys */
  uint32_t *dcnt; /* dcnt[2 * id + (j & 1)]: count per id, two tables */
  uint32_t *ord;  /* ids sorted by key */
  uint32_t *ord2; /* radix scratch for ord */
  uint32_t *lo;   /* lo[id]: next front slot of id's run */
  uint32_t *hi;   /* hi[id]: end of id's run (consumed downward) */
} rsx_ctx_t;

static __thread rsx_ctx_t rsx_ctx;
static pthread_key_t rsx_key;
static pthread_once_t rsx_key_once = PTHREAD_ONCE_INIT;

static void rsx_free(void *p) { /* thread exit: free that thread's scratch */
  rsx_ctx_t *x = p;
  free(x->tab);
  free(x->ids);
  free(x->dkey);
  free(x->dcnt);
  free(x->ord);
  free(x->ord2);
  free(x->lo);
  free(x->hi);
  memset(x, 0, sizeof *x);
}

static void rsx_key_init(void) { pthread_key_create(&rsx_key, rsx_free); }

static inline __attribute__((always_inline)) void
rsx_reserve(size_t n) {
  rsx_ctx_t *x = &rsx_ctx;
  if (x->cap >= n)
    return;
  if (x->cap == 0) { /* this thread's first allocation */
    pthread_once(&rsx_key_once, rsx_key_init);
    pthread_setspecific(rsx_key, x);
  }
  uint32_t tb = 4;
  while (((size_t)1 << tb) < 2 * n)
    tb++;
  free(x->tab);
  x->tab = calloc((size_t)1 << tb, sizeof *x->tab);
  x->tbits = tb;
  x->gen = 0;
  x->ids = realloc(x->ids, n * sizeof *x->ids);
  x->dkey = realloc(x->dkey, n * sizeof *x->dkey);
  x->dcnt = realloc(x->dcnt, 2 * n * sizeof *x->dcnt);
  x->ord = realloc(x->ord, n * sizeof *x->ord);
  x->ord2 = realloc(x->ord2, n * sizeof *x->ord2);
  x->lo = realloc(x->lo, n * sizeof *x->lo);
  x->hi = realloc(x->hi, n * sizeof *x->hi);
  x->cap = n;
}

/* Hash pass in src order (n >= 1): ids[j] = dense id of c[src[j]], counts
 * per id in two alternating tables (halves the read-modify-write chain on
 * the dominant key). Returns m, the number of distinct keys, or UINT32_MAX
 * as soon as m would exceed mmax (the test sits in the rare new-key branch).
 * The one data-dependent branch per row is the same-key shortcut. */
static inline __attribute__((always_inline)) uint32_t
rsx_hash(size_t n, const uint64_t *restrict c, const pbidx_t *src,
         uint32_t mmax) {
  rsx_ctx_t *x = &rsx_ctx;
  if (++x->gen == 0) { /* stamp wrap: stale slots would look used */
    memset(x->tab, 0, ((size_t)1 << x->tbits) * sizeof *x->tab);
    x->gen = 1;
  }
  const uint32_t gen = x->gen;
  const unsigned sh = 64 - x->tbits;
  const uint64_t mask = ((uint64_t)1 << x->tbits) - 1;
  rsx_slot_t *restrict tab = x->tab;
  uint32_t *restrict ids = x->ids;
  uint64_t *restrict dkey = x->dkey;
  uint32_t *restrict dcnt = x->dcnt;
  uint32_t m = 0, id = 0;
  uint64_t pk = ~c[src[0]]; /* differs from the first key */
  for (size_t j = 0; j < n; j++) {
    uint64_t k = c[src[j]];
    if (k != pk) {
      uint64_t h = (k * 0x9E3779B97F4A7C15ULL) >> sh;
      while (tab[h].gen == gen && tab[h].key != k)
        h = (h + 1) & mask;
      if (tab[h].gen != gen) { /* new key: m times per call */
        if (m == mmax)
          return UINT32_MAX;
        tab[h].gen = gen;
        tab[h].key = k;
        tab[h].id = m;
        dkey[m] = k;
        dcnt[2 * m] = 0;
        dcnt[2 * m + 1] = 0;
        m++;
      }
      id = tab[h].id;
      pk = k;
    }
    ids[j] = id;
    dcnt[2 * id + (j & 1)]++;
  }
  return m;
}

/* ord[0..m) = ids sorted by dkey (the keys are distinct: any sort will do) */
static inline __attribute__((always_inline)) void
rsx_sortkeys(uint32_t m) {
  rsx_ctx_t *x = &rsx_ctx;
  uint32_t *ord = x->ord;
  const uint64_t *dk = x->dkey;
  if (m <= 32) { /* insertion sort */
    for (uint32_t i = 0; i < m; i++) {
      uint64_t kv = dk[i];
      uint32_t p = i;
      while (p > 0 && dk[ord[p - 1]] > kv) {
        ord[p] = ord[p - 1];
        p--;
      }
      ord[p] = i;
    }
    return;
  }
  uint32_t *a = ord, *b = x->ord2;
  for (uint32_t i = 0; i < m; i++)
    a[i] = i;
  for (unsigned i = 0; i < 8; i++) { /* 8 LSD passes: result back in ord */
    uint32_t cnt[256] = {0};
    const unsigned s = 8 * i;
    for (uint32_t j = 0; j < m; j++)
      cnt[(dk[j] >> s) & 0xFF]++;
    uint32_t t = 0;
    for (size_t q = 0; q < 256; q++) {
      uint32_t u = cnt[q];
      cnt[q] = t;
      t += u;
    }
    for (uint32_t j = 0; j < m; j++) {
      uint32_t v = a[j];
      b[cnt[(dk[v] >> s) & 0xFF]++] = v;
    }
    SWAP(a, b);
  }
}

/* Stable counting pass by rank, pre -> post, two-ended: the front half of pre
 * walks forward and fills each id's run from its start, the back half walks
 * backward and fills it from its end (two independent counter chains); the
 * two counts add up to the run length, and an odd n's middle element takes
 * the one slot left between them. */
static inline __attribute__((always_inline)) void
rsx_scatter(size_t n, uint32_t m, const pbidx_t *pre, pbidx_t *post) {
  rsx_ctx_t *x = &rsx_ctx;
  uint32_t *restrict lo = x->lo, *restrict hi = x->hi;
  const uint32_t *restrict ids = x->ids;
  const uint32_t *restrict dcnt = x->dcnt;
  const uint32_t *restrict ord = x->ord;
  uint32_t s = 0;
  for (uint32_t r = 0; r < m; r++) {
    uint32_t id = ord[r];
    lo[id] = s;
    s += dcnt[2 * id] + dcnt[2 * id + 1];
    hi[id] = s;
  }
  size_t h = n >> 1, k = n - 1;
  for (size_t j = 0; j < h; j++, k--) {
    pbidx_t v0 = pre[j], v1 = pre[k];
    post[lo[ids[j]]++] = v0;
    post[--hi[ids[k]]] = v1;
  }
  if (n & 1)
    post[lo[ids[h]]] = pre[h];
}

/* Fallback: 6-pass LSD radix sort, 11-bit digits (11,11,11,11,10,10), 32-bit
 * counters, forward scatter, src -> aux -> dst -> aux -> dst -> aux -> dst
 * (an even pass count, so src is read once and never written). */
static inline __attribute__((always_inline)) void
rsx_radix11(size_t n, const uint64_t *restrict c, pbidx_t *src, pbidx_t *dst,
            pbidx_t *aux) {
  static const unsigned sh[6] = {0, 11, 22, 33, 44, 54};
  static const uint32_t mk[6] = {0x7FF, 0x7FF, 0x7FF, 0x7FF, 0x3FF, 0x3FF};
  uint32_t cnt[6][2048];
  memset(cnt, 0, sizeof cnt);
  for (size_t j = 0; j < n; j++) { /* fused histogram */
    uint64_t v = c[j];
    cnt[0][v & 0x7FF]++;
    cnt[1][(v >> 11) & 0x7FF]++;
    cnt[2][(v >> 22) & 0x7FF]++;
    cnt[3][(v >> 33) & 0x7FF]++;
    cnt[4][(v >> 44) & 0x3FF]++;
    cnt[5][(v >> 54) & 0x3FF]++;
  }
  for (size_t i = 0; i < 6; i++) { /* exclusive prefix: bucket starts */
    uint32_t s = 0;
    for (size_t b = 0; b <= mk[i]; b++) {
      uint32_t t = cnt[i][b];
      cnt[i][b] = s;
      s += t;
    }
  }
  pbidx_t *pre = src, *post = aux;
  for (unsigned i = 0; i < 6; i++) {
    uint32_t *o = cnt[i];
    for (size_t j = 0; j < n; j++) {
      pbidx_t v = pre[j];
      post[o[(uint32_t)(c[v] >> sh[i]) & mk[i]]++] = v;
    }
    pre = post;
    post = (pre == aux) ? dst : aux;
  }
}

static void __attribute__((noinline))
rsx_sort(size_t n, const uint64_t *restrict c, pbidx_t *src, pbidx_t *dst,
         pbidx_t *aux) {
  if (n < 2) { /* n = 1: the identity; n = 0: nothing (c[src[0]] unread) */
    if (n && src != dst)
      dst[0] = src[0];
    return;
  }
  rsx_reserve(n);
  uint32_t m = rsx_hash(n, c, src, (uint32_t)(n / RSX_FALLBACK_DIV));
  if (m == UINT32_MAX) { /* more than n / RSX_FALLBACK_DIV distinct keys */
    rsx_radix11(n, c, src, dst, aux);
    return;
  }
  rsx_sortkeys(m);
  if (src != dst) {
    rsx_scatter(n, m, src, dst);
  } else {
    rsx_scatter(n, m, src, aux);
    memcpy(dst, aux, n * sizeof *dst);
  }
}

#define TEST_LOG

#ifdef TEST_LOG
#define DPRINT(format, args...)                                                \
  do {                                                                         \
    fprintf(stderr, format, ##args);                                           \
  } while (0)

#define DPARR(n, a, fmt, ...)                                                  \
  do {                                                                         \
    __VA_OPT__(fprintf(stderr, __VA_ARGS__);)                                  \
    for (int parr_i__ = 0; parr_i__ < (n); parr_i__++) {                       \
      fprintf(stderr, (fmt), (a)[parr_i__]);                                   \
    }                                                                          \
    fputc(0xA, stderr);                                                        \
  } while (0)
#else
#define DPRINT(args...)
#define DPARR(args...)
#endif

#ifdef BF2IOMODE_BCF

typedef void (*match_kernel_S)(const mctx_t *, mscratch_t *, mslot_t *, size_t,
                               uint32_t, int, const pbidx_t *, const pbidx_t *,
                               const uint8_t *);
typedef void (*match_kernel_L)(const mctx_t *, mscratch_t *, mslot_t *, size_t,
                               uint32_t, int, const pbidx_t *, const pbidx_t *,
                               const uint64_t *, unsigned);
/* the fillpar kernels (S-form d, positional bitset y) */
typedef void (*match_kernel_P)(const mctx_t *, mscratch_t *, mslot_t *, size_t,
                               uint32_t, int, const pbidx_t *, const pbidx_t *,
                               const uint64_t *);

#ifdef MATCH_CHECK_LFORM
/* Debug harness (build with -DMATCH_CHECK_LFORM): every column is also scanned
 * by the L_words instantiation on an L-form copy of the state (len = k - d,
 * d[0] poisoned) with the column packed as bit t = k % 64 of random words, and
 * the records must be identical, in the same order. */
static void match_check_lform(match_kernel_L kl, mctx_t *ctx, mscratch_t *x,
                              const mslot_t *ss, size_t nrow, uint32_t k,
                              int final, const pbwtad *p, const uint8_t *c0) {
  static pbidx_t *dl = NULL;
  static uint64_t *w = NULL;
  static mslot_t sl;
  static uint64_t rng = 0x9E3779B97F4A7C15ULL;
  if (!dl) {
    dl = malloc(nrow * sizeof *dl);
    w = malloc(nrow * sizeof *w);
    mslot_init(&sl);
  }
  unsigned t = k & 63;
  dl[0] = (k & 1) ? 0 : PBIDX_MAX >> 1; /* poison: must not be read */
  for (size_t i = 1; i < nrow; i++)
    dl[i] = k - p->d[i];
  for (size_t h = 0; h < nrow; h++) {
    rng ^= rng << 13, rng ^= rng >> 7, rng ^= rng << 17;
    w[h] = final ? rng : (rng & ~((uint64_t)1 << t)) | ((uint64_t)c0[h] << t);
  }
  sl.n = 0;
  kl(ctx, x, &sl, nrow, k, final, p->a, dl, final ? NULL : w, t);
  if (sl.n != ss->n || sl.k != ss->k ||
      (sl.n && memcmp(sl.rec, ss->rec, sl.n * sizeof *sl.rec))) {
    fprintf(stderr, "MATCH_CHECK_LFORM: S/L mismatch at k=%u (S n=%zu, L n=%zu)\n",
            k, ss->n, sl.n);
    exit(EXIT_FAILURE);
  }
}
#define MATCH_CHECK_L(k, final, p, c0)                                         \
  match_check_lform(kl, ctx, &x, &s, nrow, (k), (final), (p), (c0))
#else
#define MATCH_CHECK_L(k, final, p, c0)
#endif

/* linc_match with -w (opt-in): the same scan and kernels, but the records go
 * to the batches of a background writer thread (match.c, mwbg_*), which
 * formats and writes them while the scan goes on.  Separate function, so the
 * default single-threaded path below has no writer-thread code. */
static void __attribute__((noinline))
linc_match_w(mctx_t *ctx, mwbg_t *w, void *fin, size_t nrow) {
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  for (size_t j = 0; j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  const match_kernel_S kern =
      ctx->algo == MATCH_LONG     ? match_long_S_bytes
      : ctx->algo == MATCH_SETMAX ? match_setmax_S_bytes
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_S_bytes
                                  : match_longq_S_bytes;
  mscratch_t x;
  mscratch_init(&x, nrow);
  mslot_t *s = mwbg_slot(w); /* NULL once the writer has failed */

  size_t j = 0;
  while (s && fgetcoli(fin, j, nrow, c0, 1)) {
    kern(ctx, &x, s, nrow, (uint32_t)j, 0, p0->a, p0->d, c0);
    s = mwbg_column(w, (uint32_t)j);
    cpbwti(nrow, c0, p0, p1);
    PDUMP(j, p1);
    SWAP(p0, p1);
    j++;
  }
  if (s) {
    kern(ctx, &x, s, nrow, (uint32_t)j, 1, p0->a, p0->d, NULL); /* k == N */
    mwbg_column(w, (uint32_t)j);
  }
  const int rc = mwbg_finish(w); /* joins the writer on every path */

  mscratch_free(&x);
  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  FREE(c0);
  if (rc)
    exit(EXIT_FAILURE); /* as mwriter_write on a write error */
}

/* linc with match scanning (-L/-S).  Same PBWT loop as linc; column k is
 * scanned with the state before it (p0, S-form) and its bytes c0 before
 * cpbwti, then the final step k == N runs on the last state.  k is tracked
 * here (cpbwti keeps its own static counter). */
static void linc_match(mctx_t *ctx, void *fin, size_t nrow) {
  if (ctx->writer && !ctx->count_only) { /* -w: selected once */
    mwbg_t *w = mwbg_start(ctx);
    if (w) {
      linc_match_w(ctx, w, fin, nrow);
      return;
    }
  }
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  for (size_t j = 0; j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  const match_kernel_S kern =
      ctx->algo == MATCH_LONG     ? match_long_S_bytes
      : ctx->algo == MATCH_SETMAX ? match_setmax_S_bytes
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_S_bytes
                                  : match_longq_S_bytes;
#ifdef MATCH_CHECK_LFORM
  const match_kernel_L kl =
      ctx->algo == MATCH_LONG     ? match_long_L_words
      : ctx->algo == MATCH_SETMAX ? match_setmax_L_words
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_L_words
                                  : match_longq_L_words;
#endif
  mscratch_t x;
  mscratch_init(&x, nrow);
  mslot_t s;
  mslot_init(&s);

  /* j fits pbidx_t: cpbwti guards its column counter (j + 1) every column */
  size_t j = 0;
  while (fgetcoli(fin, j, nrow, c0, 1)) {
    kern(ctx, &x, &s, nrow, (uint32_t)j, 0, p0->a, p0->d, c0);
    MATCH_CHECK_L((uint32_t)j, 0, p0, c0);
    if (s.n)
      match_emit(ctx, &x, &s);
    cpbwti(nrow, c0, p0, p1);
    PDUMP(j, p1);
    SWAP(p0, p1);
    j++;
  }
  kern(ctx, &x, &s, nrow, (uint32_t)j, 1, p0->a, p0->d, NULL); /* k == N */
  MATCH_CHECK_L((uint32_t)j, 1, p0, NULL);
  if (s.n)
    match_emit(ctx, &x, &s);

  mscratch_reduce(ctx, &x);
  mscratch_free(&x);
  mslot_free(&s);
  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  FREE(c0);
}
#endif

pbwtad **linc(void *fin, size_t nrow, size_t ncol) {
#ifdef BF2IOMODE_BCF
  if (MCTX) { /* selected once; the loop below is the no-match path */
    linc_match(MCTX, fin, nrow);
    return NULL;
  }
#endif
  uint8_t *c0 = malloc(nrow * sizeof *c0);

  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  fgetcoli(fin, 0, nrow, c0, ncol);
  cpbwti(nrow, c0, p0, p1);
  PDUMP(0, p1);
  SWAP(p0, p1);

#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
  for (size_t j = 1; j < ncol;) {
    fgetcoli(fin, j, nrow, c0, ncol);
#elif defined(BF2IOMODE_BCF)
  size_t j = 1;
  while (fgetcoli(fin, j, nrow, c0, 1)) {
#else
#error UNDEFINED BEHAVIOUR
#endif
    cpbwti(nrow, c0, p0, p1);
    PDUMP(j, p1);
    SWAP(p0, p1);
    j++;
  }
  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  FREE(c0);
  return NULL;
}

pbwtad **sblinc(int fin, size_t nrow, size_t ncol) {
  uint8_t *c0 = malloc(nrow * sizeof *c0);

  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  sbfgetcoln(fin, nrow, c0, ncol);
  cpbwti(nrow, c0, p0, p1);
  PDUMP(0, p1);
  SWAP(p0, p1);

  for (size_t j = 1; j < ncol; j++) {
    sbfgetcoln(fin, nrow, c0, ncol);
    cpbwti(nrow, c0, p0, p1);
    PDUMP(j, p1);
    SWAP(p0, p1);
  }

  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  FREE(c0);
  return NULL;
}

pbwtad **mblinc(int fin, size_t nrow, size_t ncol) {
  uint8_t *c0 = malloc(nrow * sizeof *c0);

  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  mbfgetcoln(fin, nrow, c0, ncol);
  cpbwti(nrow, c0, p0, p1);
  PDUMP(0, p1);
  SWAP(p0, p1);

  for (size_t j = 1; j < ncol; j++) {
    mbfgetcoln(fin, nrow, c0, ncol);
    cpbwti(nrow, c0, p0, p1);
    PDUMP(j, p1);
    SWAP(p0, p1);
  }

  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  FREE(c0);
  return NULL;
}

pbwtad **wapproxc_rrs(void *fin, size_t nrow, size_t ncol) { // ARS
  // Compute the bit-packed windows
  uint64_t *w64 =
      malloc(nrow * sizeof *w64); // window data collected by fgetcoliw64r
  pbidx_t *aux = malloc(nrow * sizeof *aux);

  pbwtad *pbwt = pbwtad_new(nrow);      // curr pbwt
  pbwtad *pbwtPr = pbwtad_new(nrow);    // prev pbwt
  pbwtad *pbwtRev = pbwtad_new(nrow);   // curr pbwt REVERSE
  pbwtad *pbwtPrRev = pbwtad_new(nrow); // prev pbwt REVERSE

#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_BCF)
  fgetcoliw64r(fin, 0, nrow, w64, ncol);
  // CDUMP(0, w64);
#elif defined(BF2IOMODE_ENC)
  fgetcoliwg(fin, 0, nrow, w64, ncol, W);
  // parr(nrow, w64, "%llu,");
#else
#error UNDEFINED BEHAVIOUR
#endif

  rrsort0(nrow, w64, pbwt->a, aux);
  // WARN: following 2 memcpy(s) dump current pbwtRev (empty??) into pbwtPrRev
  // probably useless, both arrays should be already initialized.
  // memcpy(pbwtPrRev->a, pbwtRev->a, nrow * sizeof *(pbwtRev->a));
  // memcpy(pbwtPrRev->d, pbwtRev->d, nrow * sizeof *(pbwtRev->d));
  reversec(pbwt, pbwtRev, nrow);
  divc0(nrow, w64, pbwt);

  PDUMPR(W - 1, pbwt);
  size_t j;
  size_t k = 1;
  (void)k;
#if defined(BF2IOMODE_BM)
  for (j = 1; j * W <= ncol - W;) {
    // memcpy(p1->a, p0->a, nrow * sizeof *(p1->a));
    fgetcoliw64r(fin, j, nrow, w64, ncol);

#elif defined(BF2IOMODE_ENC)
  for (j = 1; j * W <= ncol - W;) {
    fgetcoliwg(fin, j, nrow, w64, ncol, W);

#elif defined(BF2IOMODE_BCF)
  j = 1;
  ncol = W;
  size_t _ncol = 0;
  while ((_ncol = fgetcoliw64r(fin, j, nrow, w64, 0)) == W) {
    ncol += _ncol;
#else
#error UNDEFINED BEHAVIOUR
#endif
    // Double-buffer instead of memcpy-snapshotting: pbwtPr->a and
    // pbwtPrRev->d are never read (divc only reads ppr->d and pprrev->a, see
    // divc/recover_div), so those two directions need no data at all, live
    // or otherwise. For the two that are read, swapping the whole pbwtad*
    // (never individual a/d — they share one allocation, see pbwtad_new)
    // makes last iteration's already-computed values show up as "prev" for
    // free, instead of copying them.
    SWAP(pbwt, pbwtPr);
    SWAP(pbwtRev, pbwtPrRev);
    rrsortx_src(nrow, w64, pbwtPr->a, pbwt->a,
                aux); // sort pbwtPr's (prev window's) permutation into pbwt->a
    reversec(pbwt, pbwtRev,
             nrow); // computing reversec after sorting the new array
    divc(nrow, w64, pbwt, pbwtPr, pbwtRev, pbwtPrRev, W);
    PDUMPR(W * (j + 1) - 1, pbwt);
    k++;
    j++;
  }


  // LAST WINDOW
#if defined(BF2IOMODE_BM)
  j *= W;
  fgetcolwgri(fin, j, nrow, w64, ncol, ncol - j);
#elif defined(BF2IOMODE_ENC)
  j *= W;
  fgetcoliwg(fin, j, nrow, w64, ncol, W);
#elif defined(BF2IOMODE_BCF)
  // no need to read here as it is already updated in failed condition
  // of the reading while
  ncol += _ncol;
  j *= W;
#else
#error UNDEFINED BEHAVIOUR
#endif
  // last column needs special handling, since it is < W
  SWAP(pbwt, pbwtPr);
  SWAP(pbwtRev, pbwtPrRev);
  rrsortx_src(nrow, w64, pbwtPr->a, pbwt->a, aux);
  reversec(pbwt, pbwtRev, nrow);
  divc(nrow, w64, pbwt, pbwtPr, pbwtRev, pbwtPrRev, ncol - j);
  PDUMPR(ncol - 1, pbwt);

  PBWTAD_FREE(pbwt);
  PBWTAD_FREE(pbwtRev);
  PBWTAD_FREE(pbwtPr);
  PBWTAD_FREE(pbwtPrRev);
  FREE(w64);
  FREE(aux);
  return NULL;
}

pbwtad **swbapproxc_rrs(int fin, size_t nrow, size_t ncol) { // BARS
  // Compute the bit-packed windows
  uint64_t *w64 = malloc(nrow * sizeof *w64);
  pbidx_t *aux = malloc(nrow * sizeof *aux);

  pbwtad *pbwt = pbwtad_new(nrow);
  pbwtad *pbwtPr = pbwtad_new(nrow);
  pbwtad *pbwtRev = pbwtad_new(nrow);
  pbwtad *pbwtPrRev = pbwtad_new(nrow);

  sbfgetcolw64rn(fin, nrow, w64, ncol);
  rrsort0(nrow, w64, pbwt->a, aux);
  memcpy(pbwtPrRev->a, pbwtRev->a, nrow * sizeof *(pbwtRev->a));
  memcpy(pbwtPrRev->d, pbwtRev->d, nrow * sizeof *(pbwtRev->d));
  reversec(pbwt, pbwtRev, nrow);
  divc0(nrow, w64, pbwt);
  PDUMPR(W - 1, pbwt);
  PDUMPR(W - 1, pbwtRev);

  PDUMPR(W - 1, pbwtPr);
  PDUMPR(W - 1, pbwtPrRev);

  size_t j, k = 1;
  (void)k;
  for (j = 1; j * W <= ncol - W; j++) {
    sbfgetcolw64rn(fin, nrow, w64, ncol);
    memcpy(pbwtPr->a, pbwt->a, nrow * sizeof *(pbwt->a));
    memcpy(pbwtPr->d, pbwt->d, nrow * sizeof *(pbwt->d));
    rrsortx(nrow, w64, pbwt->a, aux);
    memcpy(pbwtPrRev->a, pbwtRev->a, nrow * sizeof *(pbwtRev->a));
    memcpy(pbwtPrRev->d, pbwtRev->d, nrow * sizeof *(pbwtRev->d));
    reversec(pbwt, pbwtRev, nrow);
    divc(nrow, w64, pbwt, pbwtPr, pbwtRev, pbwtPrRev, W);
    PDUMPR(W * (j + 1) - 1, pbwt);
    k++;
  }

  uint8_t *c0 = NULL;
  j *= W;
  sfgetcolwgri(fin, j, nrow, w64, ncol, ncol - j);

  // last column needs special handling, since it is < W
  memcpy(pbwtPr->a, pbwt->a, nrow * sizeof *(pbwt->a));
  memcpy(pbwtPr->d, pbwt->d, nrow * sizeof *(pbwt->d));
  rrsortx(nrow, w64, pbwt->a, aux);
  memcpy(pbwtPrRev->a, pbwtRev->a, nrow * sizeof *(pbwtRev->a));
  memcpy(pbwtPrRev->d, pbwtRev->d, nrow * sizeof *(pbwtRev->d));
  reversec(pbwt, pbwtRev, nrow);
  divc(nrow, w64, pbwt, pbwtPr, pbwtRev, pbwtPrRev, ncol - j);
  PDUMPR(ncol - 1, pbwt);

  PBWTAD_FREE(pbwt);
  FREE(c0);
  FREE(pbwt);
  FREE(pbwtRev);
  FREE(pbwtPr);
  FREE(pbwtPrRev);
  FREE(w64);
  return NULL;
}

pbwtad **mwbapproxc_rrs(int fin, size_t nrow, size_t ncol) { // BARM
  // Compute the bit-packed windows
  uint64_t *pw = malloc(nrow * sizeof *pw);
  pbidx_t *aux = malloc(nrow * sizeof *aux);

  pbwtad *p0 = pbwtad_new(nrow);
  pbwtad *p1 = pbwtad_new(nrow);
  pbwtad *p0rev = pbwtad_new(nrow);
  pbwtad *p1rev = pbwtad_new(nrow);
  sbfgetcolw64rn_mmap(fin, nrow, pw, ncol);
  rrsort0(nrow, pw, p0->a, aux);

  reversec(p0, p0rev, nrow);
  divc0(nrow, pw, p0);
  PDUMPR(W - 1, p0);

  size_t j;
  for (j = 1; j * W <= ncol - W; j++) {
    sbfgetcolw64rn_mmap(fin, nrow, pw, ncol); // read next window
    memcpy(p1->a, p0->a,
           nrow * sizeof *(p1->a)); // copy previous pbwt in P1 (a)
    memcpy(p1->d, p0->d,
           nrow * sizeof *(p1->d)); // copy previous pbwt in P1 (d)

    rrsortx(nrow, pw, p0->a, aux); // radix sorting p0->a with auxiliary array
    memcpy(p1rev->a, p0rev->a,
           nrow * sizeof *(p0rev->a)); // copy previous pbwtReverse in P1rev (a)
    memcpy(p1rev->d, p0rev->d,
           nrow * sizeof *(p0rev->d)); // copy previous pbwtReverse in P1rev (d)
    reversec(p0, p0rev, nrow); // computing reversec after sorting the new array
                               // in P0 where P0[i] = P0rev[ P0->a[i] ]
    divc(nrow, pw, p0, p1, p0rev, p1rev,
         W); // compute divergence from p1 to p0, using also reverse arrays
    PDUMPR(W * (j + 1) - 1, p1);
  }
  // same stuff for last window of size < W
  uint8_t *c0 = NULL;
  j *= W;
  sfgetcolwgri(fin, j, nrow, pw, ncol, ncol - j);
  memcpy(p1->a, p0->a, nrow * sizeof *(p1->a));
  memcpy(p1->d, p0->d, nrow * sizeof *(p1->d));
  rrsortx(nrow, pw, p0->a, aux);
  memcpy(p1rev->a, p0rev->a, nrow * sizeof *(p1rev->a));
  memcpy(p1rev->d, p0rev->d, nrow * sizeof *(p1rev->d));
  reversec(p0, p0rev, nrow);
  divc(nrow, pw, p0, p1, p0rev, p1rev, ncol - j);

  PDUMPR(ncol - 1, p0);

  PBWTAD_FREE(p0);
  PBWTAD_FREE(p1);
  PBWTAD_FREE(p0rev);
  PBWTAD_FREE(p1rev);
  FREE(c0);
  FREE(pw);
  FREE(aux);
  return NULL;
}

#ifdef BF2IOMODE_BCF
void wparc_match(mctx_t *ctx, void *fin, size_t nrow, size_t ncol);
#endif

/* parallel mixed-windows pbwt
 *
 */
pbwtad **wparc_rrs(void *fin, size_t nrow, size_t ncol) { // PRS
#ifdef BF2IOMODE_BCF
  if (MCTX) { /* selected once; the code below is the no-match path */
    wparc_match(MCTX, fin, nrow, ncol);
    return NULL;
  }
#endif
  // NOTE: here it is necessary to keep in memory the entire windows
  pbwtad **pb0 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb0rev = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1rev = malloc(W * sizeof(pbwtad *));
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
#ifdef BF2IOMODE_BCF
  void *_tfin = fin;
  bcf_srs_t *_sr = iobcf_open(((bcf_srs_t *)fin)->readers[0].fname);
  fin = _sr;
#endif

  /* Initial pass over columns 0..W-1, sequential. It stops at EOF: a panel
   * of N < W records must not read on (exit 24 in fgetcoli, the read after
   * EOF is not sequential) nor, for N == W-1, re-sort a stale c0.
   * The invariant maintained for the whole window array is
   *   pb0rev[j]->a[row] == position of `row` in pb0[j]->a
   * (see the reversecprev() call below, and reversec() in the parallel
   * body). So pb0rev[0] is the reverse of pb0[0], not the identity
   * permutation (the reverse of the state *before* column 0).
   * recover_div() indexes ppr->d through pprrev->a, and the
   * (ppr, pprrev) pair for the first column of every block is
   * (pb0[0], pb0rev[0]). */
  size_t n0 = 0;
  for (; n0 < W; n0++) {
    if (!fgetcoli(fin, n0, nrow, c0, ncol))
      break;
    pbwtad *pv = n0 ? pb0[n0 - 1] : p0;
    pb0[n0] = cpbwt(nrow, c0, pv);
    pb0rev[n0] = pbwtad_new(nrow);
    reversecprev(pb0[n0], pv, pb0rev[n0], nrow);
    PDUMP(n0, pb0[n0]);
  }
  PBWTAD_FREE(p0);

#ifdef BF2IOMODE_BCF
  iobcf_close(_sr);
  fin = _tfin;
#endif
  if (n0 < W) { /* N < W: every column is done (and dumped) */
    for (size_t j = 0; j < n0; j++) {
      PBWTAD_FREE(pb0[j]);
      PBWTAD_FREE(pb0rev[j]);
    }
    FREE(pb0);
    FREE(pb1);
    FREE(pb0rev);
    FREE(pb1rev);
    FREE(c0);
    return NULL;
  }
  /* swapping div values with LCP for window computation */
  for (int j = 0; j < W; j++) {
    swapdiv(pb0[j], nrow, j);
    swapdiv(pb0rev[j], nrow, j);
    // PDUMPR(j, pb0[j]);
  }
  /* Three window buffers: pwPrev (window j-1), pwCur (window j, being
   * computed on) and pwNext (window j+1, being read *concurrently* by the
   * master thread while the rest of the team works on pwPrev/pwCur). They
   * are rotated once per round. `pw0`/`pw1` below alias pwPrev/pwCur after
   * the loop, for the sequential tail. */
  uint64_t *pwPrev = malloc(nrow * sizeof *pwPrev);
  uint64_t *pwCur = malloc(nrow * sizeof *pwCur);
  uint64_t *pwNext = malloc(nrow * sizeof *pwNext);
  uint64_t *pw0, *pw1;
  fgetcoliw64r(fin, 0, nrow, pwPrev, ncol);

  // pb0 is now filled with computed values,
  // to allow reusing I need to fill pb1 with empty values
  for (int j = 0; j < W; j++) {
    pb1[j] = pbwtad_new(nrow);
    pb1rev[j] = pbwtad_new(nrow);
  }

  size_t j = 1;
  size_t _ncol = 0;
  (void)_ncol;
  /* WPARC_FETCH(idx, buf): read window `idx` into `buf`; evaluates to 1 if a
   * full window was obtained (so another round can run), 0 otherwise. This
   * reproduces exactly the loop conditions of the two original backend
   * variants (BM/ENC: bounded by the known `ncol`; BCF: EOF-driven). */
#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
#define WPARC_FETCH(idx, buf)                                                  \
  (((idx) * W <= ncol - W)                                                     \
       ? (fgetcoliw64r(fin, (idx), nrow, (buf), ncol), 1)                      \
       : 0)
#elif defined(BF2IOMODE_BCF)
  ncol = W;
#define WPARC_FETCH(idx, buf)                                                  \
  ((_ncol = fgetcoliw64r(fin, (idx), nrow, (buf), 0)) == W ? (ncol += _ncol, 1)\
                                                          : 0)
#else
#error UNDEFINED BEHAVIOUR
#endif

  int active = WPARC_FETCH(j, pwCur);
  int nxt_ok = 0;

  /* One persistent team for the whole column loop (no team fork/join per
   * 64-column window, ~100k on a whole chromosome): each thread owns its
   * merge buffer and its radix `aux` for its whole lifetime, and the sort is
   * rrsortx (one fused histogram pass) rather than rrsortx_noaux (eight). */
#pragma omp parallel
  {
    uint64_t *w = malloc(nrow * sizeof *w);
    pbidx_t *taux = malloc(nrow * sizeof *taux);

    while (active) {
      /* I/O overlap: the master thread issues the next window's read and
       * then joins the (dynamically scheduled) work-sharing loop below, so
       * the serial BCF decode is hidden behind the team's compute on the
       * current window. The reader writes only pwNext; the team reads only
       * pwPrev/pwCur. The `omp for`'s implicit barrier orders the read
       * against the buffer rotation in the `single` that follows. Pinning
       * the read to the master thread (rather than `single nowait`) keeps
       * iobcf.c's per-thread decode staging buffers on one single thread. */
#pragma omp master
      { nxt_ok = WPARC_FETCH(j + 1, pwNext); }

      /* x == 0 is the unshifted window (pwCur as-is); x >= 1 needs the
       * merge of pwCur with the tail of pwPrev. Treating the head as x == 0
       * balances all W columns across the team.
       * Only ps->a is copied in: rrsortx needs it as the starting
       * permutation, whereas ps->d is fully overwritten by divc() and both
       * of psrev's arrays are fully overwritten by reversec(). */
#pragma omp for schedule(dynamic, 1)
      for (size_t x = 0; x < W; x++) {
        size_t J = W - 1;
        uint64_t *cw;
        if (x == 0) {
          cw = pwCur;
        } else {
          wr64mrgsi(nrow, pwCur, pwPrev, w, x);
          cw = w;
        }
        pbwtad *ps = pb1[J - x];
        pbwtad *psrev = pb1rev[J - x];
        memcpy(ps->a, pb0[J - x]->a, nrow * sizeof *(ps->a));
        rrsortx(nrow, cw, ps->a, taux);
        reversec(ps, psrev, nrow);
        divc(nrow, cw, ps, pb0[J - x], psrev, pb0rev[J - x], W);
      }

#pragma omp single
      {
        PDUMP_SEQ_OFFSETR(0, W, pb1, W * j);
        SWAP(pb0, pb1);
        SWAP(pb0rev, pb1rev);
        /* rotate: prev <- cur <- next <- (recycled prev) */
        uint64_t *_spare = pwPrev;
        pwPrev = pwCur;
        pwCur = pwNext;
        pwNext = _spare;
        j++;
        active = nxt_ok;
      }
      /* implicit barrier at the end of `single`: every thread sees the new
       * `active`, `j`, buffer pointers and pb0/pb1 before the next round. */
    }

    FREE(w);
    FREE(taux);
  }
#undef WPARC_FETCH
  pw0 = pwPrev;
  pw1 = pwCur;
#if 1
  pbwtad *pp0, *pp1;
  pp0 = pb0[W - 1];
  pp1 = pb0[W - 2];

#ifdef BF2IOMODE_BCF
  ncol += _ncol;
  size_t wix = 0;
#endif
  for (j = j * W; j < ncol; j++) {
    // printf("entering last w at j %zu\n", j);
#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
    fgetcoli(fin, j, nrow, c0, ncol);
#elif defined(BF2IOMODE_BCF)
    for (size_t _i = 0; _i < nrow; _i++) {
      c0[_i] = (pw1[_i] >> wix) & 0x1;
    }
    wix++;
#else
#error UNDEFINED BEHAVIOUR
#endif
    cpbwtiLCP(nrow, j, c0, pp0, pp1);
    PDUMPR(j, pp1);
    SWAP(pp0, pp1);
  }

#endif
  for (int j = 0; j < W; j++) {
    PBWTAD_FREE(pb0[j]);
    PBWTAD_FREE(pb1[j]);
    PBWTAD_FREE(pb0rev[j]);
    PBWTAD_FREE(pb1rev[j]);
  }
  FREE(pb0);
  FREE(pb1);
  FREE(pb0rev);
  FREE(pb1rev);
  FREE(pwPrev);
  FREE(pwCur);
  FREE(pwNext);
  pw0 = pw1 = NULL;
  (void)pw0;
  (void)pw1;
  FREE(c0);
  return NULL;
}

pbwtad **sbwparc_rrs(int fin, size_t nrow, size_t ncol) {
  // NOTE: everything is kept in memory
  pbwtad **pb0 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb0rev = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1rev = malloc(W * sizeof(pbwtad *));

  FILE *ffin = fdopen(fin, "r");
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }

  // sbfgetcoln(fin, nrow, c0, ncol);
  fgetcoli(ffin, 0, nrow, c0, ncol);
  pb0[0] = cpbwt(nrow, c0, p0);
  pb0rev[0] = p0;
  PDUMP(0, pb0[0]);
  // PBWTAD_FREE(p0);

  for (int j = 1; j < W; j++) {
    fgetcoli(ffin, j, nrow, c0, ncol);
    pb0[j] = cpbwt(nrow, c0, pb0[j - 1]);
    pb0rev[j] = pbwtad_new(nrow);
    reversecprev(pb0[j], pb0[j - 1], pb0rev[j], nrow);
    PDUMP(j, pb0[j]);
  }

  /* swapping div values with LCP for window computation */
  for (int j = 0; j < W; j++) {
    swapdiv(pb0[j], nrow, j);
    swapdiv(pb0rev[j], nrow, j);
  }

  uint64_t *pw0 = malloc(nrow * sizeof *pw0);
  uint64_t *pw1 = malloc(nrow * sizeof *pw1);
  pbidx_t *aux = malloc(nrow * sizeof *aux);
  sbfgetcolw64rn(fin, nrow, pw0, ncol);

  // pb0 is now filled with computed values,
  // to allow reusing I need to fill pb1 with empty values
  for (int j = 0; j < W; j++) {
    pb1[j] = pbwtad_new(nrow);
    pb1rev[j] = pbwtad_new(nrow);
  }

  size_t j;

  for (j = 1; j * W <= ncol - W; j++) {
    sbfgetcolw64rn(fin, nrow, pw1, ncol);
    pbwtad *ps = pb1[W - 1];
    pbwtad *psrev = pb1rev[W - 1];
    memcpy(ps->a, pb0[W - 1]->a, nrow * sizeof *(ps->a));
    memcpy(ps->d, pb0[W - 1]->d, nrow * sizeof *(ps->d));
    memcpy(psrev->a, pb0rev[W - 1]->a, nrow * sizeof *(ps->a));
    memcpy(psrev->d, pb0rev[W - 1]->d, nrow * sizeof *(ps->d));
    rrsortx(nrow, pw1, ps->a, aux);
    reversec(ps, psrev, nrow);
    divc(nrow, pw1, ps, pb0[W - 1], psrev, pb0rev[W - 1], W);

#pragma omp parallel for shared(pw1, pw0, pb0, pb1, j)
    for (size_t x = 1; x < W; x++) {
      uint64_t *w = malloc(nrow * sizeof *w);
      size_t J = W - 1;

      wr64mrgsi(nrow, pw1, pw0, w, x);
      pbwtad *ps = pb1[J - x];
      pbwtad *psrev = pb1rev[J - x];
      memcpy(ps->a, pb0[J - x]->a, nrow * sizeof *(ps->a));
      memcpy(ps->d, pb0[J - x]->d, nrow * sizeof *(ps->d));
      memcpy(psrev->a, pb0[J - x]->a, nrow * sizeof *(psrev->a));
      memcpy(psrev->d, pb0rev[J - x]->a, nrow * sizeof *(psrev->d));
      rrsortx_noaux(nrow, w, ps->a);
      reversec(ps, psrev, nrow);
      divc(nrow, w, ps, pb0[J - x], psrev, pb0rev[J - x], W);
      FREE(w);
    }
    PDUMP_SEQ_OFFSETR(0, W, pb1, W * j);
    SWAP(pw0, pw1);
    SWAP(pb0, pb1);
    SWAP(pb0rev, pb1rev);
  }

  pbwtad *pp0, *pp1;
  pp0 = pb0[W - 1];
  pp1 = pb0[W - 2];

  for (j = j * W; j < ncol; j++) {
    fgetcoli(ffin, j, nrow, c0, ncol);
    cpbwtiLCP(nrow, j, c0, pp0, pp1);
    PDUMPR(j, pp1);
    SWAP(pp0, pp1);
  }
  for (int j = 0; j < W; j++) {
    PBWTAD_FREE(pb0[j]);
    PBWTAD_FREE(pb1[j]);
  }
  FREE(pb0);
  FREE(pb1);
  FREE(pw0);
  FREE(aux);
  FREE(c0);
  return NULL;
}

pbwtad **mbwparc_rrs(int fin, size_t nrow, size_t ncol) { // BPRM
  pbwtad **pb0 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb0rev = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1rev = malloc(W * sizeof(pbwtad *));

  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  for (int j = 0; (size_t)j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }

  FILE *ffin = fdopen(fin, "r");
  fgetcoli(ffin, 0, nrow, c0, ncol);
  pb0[0] = cpbwt(nrow, c0, p0);
  pb0rev[0] = p0;
  PDUMP(0, pb0[0]);

  for (int j = 1; j < W; j++) {
    fgetcoli(ffin, j, nrow, c0, ncol);
    pb0[j] = cpbwt(nrow, c0, pb0[j - 1]);
    pb0rev[j] = pbwtad_new(nrow);
    reversecprev(pb0[j], pb0[j - 1], pb0rev[j], nrow);
    PDUMP(j, pb0[j]);
  }

  /* swapping div values with LCP for window computation */
  for (int j = 0; j < W; j++) {
    swapdiv(pb0[j], nrow, j);
    swapdiv(pb0rev[j], nrow, j);
  }

  uint64_t *pw0 = malloc(nrow * sizeof *pw0);
  uint64_t *pw1 = malloc(nrow * sizeof *pw1);
  pbidx_t *aux = malloc(nrow * sizeof *aux);
  // bfgetcolw64rn(fin, nrow, pw0, ncol);
  sbfgetcolw64rn_mmap(fin, nrow, pw0, ncol);

  // pb0 is now filled with computed values,
  // to allow reusing I need to fill pb1 with empty values
  for (int j = 0; j < W; j++) {
    pb1[j] = pbwtad_new(nrow);
    pb1rev[j] = pbwtad_new(nrow);
  }

  size_t j;

  for (j = 1; j * W <= ncol - W; j++) {
    sbfgetcolw64rn_mmap(fin, nrow, pw1, ncol);
    pbwtad *ps = pb1[W - 1];
    pbwtad *psrev = pb1rev[W - 1];
    memcpy(ps->a, pb0[W - 1]->a, nrow * sizeof *(ps->a));
    memcpy(ps->d, pb0[W - 1]->d, nrow * sizeof *(ps->d));
    memcpy(psrev->a, pb0rev[W - 1]->a, nrow * sizeof *(ps->a));
    memcpy(psrev->d, pb0rev[W - 1]->d, nrow * sizeof *(ps->d));
    rrsortx(nrow, pw1, ps->a, aux);
    reversec(ps, psrev, nrow);
    divc(nrow, pw1, ps, pb0[W - 1], psrev, pb0rev[W - 1], W);

#pragma omp parallel for shared(pw1, pw0, pb0, pb1, j)
    for (size_t x = 1; x < W; x++) {
      uint64_t *w = malloc(nrow * sizeof *w);
      size_t J = W - 1;

      wr64mrgsi(nrow, pw1, pw0, w, x);
      pbwtad *ps = pb1[J - x];
      pbwtad *psrev = pb1rev[J - x];
      memcpy(ps->a, pb0[J - x]->a, nrow * sizeof *(ps->a));
      memcpy(ps->d, pb0[J - x]->d, nrow * sizeof *(ps->d));
      memcpy(psrev->a, pb0[J - x]->a, nrow * sizeof *(psrev->a));
      memcpy(psrev->d, pb0rev[J - x]->a, nrow * sizeof *(psrev->d));
      rrsortx_noaux(nrow, w, ps->a);
      reversec(ps, psrev, nrow);
      divc(nrow, w, ps, pb0[J - x], psrev, pb0rev[J - x], W);
      FREE(w);
    }
    PDUMP_SEQ_OFFSETR(0, W, pb1, W * j);
    SWAP(pw0, pw1);
    SWAP(pb0, pb1);
    SWAP(pb0rev, pb1rev);
  }

  pbwtad *pp0, *pp1;
  pp0 = pb0[W - 1];
  pp1 = pb0[W - 2];

  for (j = j * W; j < ncol; j++) {
    fgetcoli(ffin, j, nrow, c0, ncol);
    cpbwtiLCP(nrow, j, c0, pp0, pp1);
    PDUMPR(j, pp1);
    SWAP(pp0, pp1);
  }
  for (int j = 0; j < W; j++) {
    PBWTAD_FREE(pb0[j]);
    PBWTAD_FREE(pb1[j]);
  }
  FREE(pb0);
  FREE(pb1);
  FREE(pw0);
  FREE(aux);
  FREE(c0);
  return NULL;
}

/* Staggered-parallel PBWT (SPR).
 *
 * Lane `l` at round `r` consumes the W columns [l + rW, l + rW + W). Across
 * all W lanes at a *fixed* round `r` that is exactly the columns of blocks
 * `r` and `r+1` — precisely the two-window working set `wparc_rrs`
 * (blockpar) keeps. So the loop nest is round outer, lanes as the inner
 * `omp for`, and ONE sequential reader drives the same three-buffer ring
 * `wparc_rrs` uses, with `fgetcoliw64r` + `wr64mrgsi` (the file is
 * decompressed once, not once per lane).
 *
 * Window for lane `l` at round `r` starts at column rW + l:
 *   l == 0 : block r as-is                          (pwCur)
 *   l >= 1 : wr64mrgsi(pwNext=block r+1, pwPrev=block r, shift W-l)
 * which is bit-for-bit the packing of a private per-lane fgetcolwgri read.
 *
 * Because a lane is not pinned to a thread, its carried state is per LANE:
 * pb[l] and pbrev[l]. pt1/pt1rev are per-thread — they are only a
 * one-iteration snapshot of the previous state consumed by divc().
 */
#ifdef BF2IOMODE_BCF
void wstagparc_match(mctx_t *ctx, char *fpath, size_t nrow);
#endif

pbwtad **wstagparc_rrs(char *fpath, size_t nrow, size_t ncol) { // SPR
#if defined(BF2IOMODE_BCF)
  if (MCTX) { /* selected once; the code below is the no-match path */
    wstagparc_match(MCTX, fpath, nrow);
    return NULL;
  }
  ncol = W;
#endif

  /* pb[0..W-1] are the lane states (pb[l] seeded with the PBWT after columns
   * 0..l-1); pb[W] is only the tail of the prologue's cpbwti chain and is not
   * a lane. pbrev[l] is lane l's reverse array, carried across rounds. */
  pbwtad **pb = malloc((W + 1) * sizeof(pbwtad *));
  pbwtad **pbrev = malloc(W * sizeof(pbwtad *));

  for (int j = 0; j < W + 1; j++) {
    pb[j] = pbwtad_new(nrow);
  }
  for (int j = 0; j < W; j++) {
    pbrev[j] = pbwtad_new(nrow);
  }
  for (size_t i = 0; i < nrow; i++) {
    pb[0]->a[i] = i;
    pb[0]->d[i] = 0;
  }

#ifdef BF2IOMODE_BCF
  bcf_srs_t *_pr = iobcf_open(fpath);
  void *fin = _pr;
#elif defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
  FILE *fin = fopen(fpath, "r");
  if (!fin) {
    perror("[spr]");
    exit(32);
  }
#else
#error UNDEFINED BEHAVIOUR
#endif

  /* Prologue over columns 0..W-1 (pb[j+1] = state after column j). It stops
   * at EOF: a panel of N < W records must not read on (exit 24 in fgetcoli,
   * the read after EOF is not sequential) nor, for N == W-1, re-sort a stale
   * c0. Column 0 is not dumped here, and column W-1 is
   * dumped again by round 0's lane 0 (a DUMP quirk; the
   * states themselves equal linear's, see README). */
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  size_t n0 = 0;
  for (; n0 < W; n0++) {
    if (!fgetcoli(fin, n0, nrow, c0, ncol))
      break;
    cpbwti(nrow, c0, pb[n0], pb[n0 + 1]);
    if (n0)
      PDUMP(n0, pb[n0 + 1]);
  }
  FREE(c0);
  if (n0 < W) { /* N < W: every column is done (and dumped) */
#ifdef BF2IOMODE_BCF
    iobcf_close(_pr);
#else
    fclose(fin);
#endif
    for (int j = 0; j < W + 1; j++)
      PBWTAD_FREE(pb[j]);
    for (int j = 0; j < W; j++)
      PBWTAD_FREE(pbrev[j]);
    FREE(pb);
    FREE(pbrev);
    return NULL;
  }
  for (size_t j = 0; j < W; j++) {
    swapdiv(pb[j], nrow, j - 1);
  }

#ifdef BF2IOMODE_BCF
  /* The prologue consumed columns 0..W-1 from _pr, but the window scan has to
   * start again at block 0, so it gets a fresh reader — exactly ONE for the
   * whole run. */
  iobcf_close(_pr);
  bcf_srs_t *_sr = iobcf_open(fpath);
  fin = _sr;
#endif

  /* STAG_FETCH(idx, buf): read block `idx` (columns [idx*W, idx*W+W)) into
   * `buf`, returning how many columns were actually available (W for a full
   * block, less at EOF). Mirrors wparc_rrs's WPARC_FETCH but has to return the
   * *count*, not a boolean: at the last round lanes 1..k still have a complete
   * window when the trailing block holds only k columns. */
#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
  /* NOTE: unreachable in the BM binary (BM `stagpar` dispatches to
   * swstagparc_rrs/mwstagparc_rrs); kept compiling only. Full blocks only —
   * the BM readers have no partial-window/EOF signal to key off. */
#define STAG_FETCH(idx, buf)                                                   \
  ((((idx) + 1) * W <= ncol) ? (fgetcoliw64r(fin, (idx), nrow, (buf), ncol), W)\
                             : 0)
#elif defined(BF2IOMODE_BCF)
#define STAG_FETCH(idx, buf) ((int)fgetcoliw64r(fin, (idx), nrow, (buf), 0))
#else
#error UNDEFINED BEHAVIOUR
#endif

  /* Three window buffers rotated once per round: pwCur = block r,
   * pwNext = block r+1 (both consumed by this round's lanes), pwSpare = the
   * block r+2 the master thread reads *while* the team computes round r. */
  uint64_t *pwCur = malloc(nrow * sizeof *pwCur);
  uint64_t *pwNext = malloc(nrow * sizeof *pwNext);
  uint64_t *pwSpare = malloc(nrow * sizeof *pwSpare);

  int nCur = STAG_FETCH(0, pwCur);
  int nNext = (nCur == W) ? STAG_FETCH(1, pwNext) : 0;
  int nSpare = 0;
  size_t r = 0;
  int active = (nCur == W);

#pragma omp parallel
  {
    uint64_t *w = malloc(nrow * sizeof *w);
    pbidx_t *aux = malloc(nrow * sizeof *aux);
    pbwtad *pt1 = pbwtad_new(nrow);
    pbwtad *pt1rev = pbwtad_new(nrow);

    /* Seed every lane's reverse array once. Implicit barrier publishes them. */
#pragma omp for schedule(static)
    for (size_t lane = 0; lane < W; lane++) {
      reversec(pb[lane], pbrev[lane], nrow);
    }

    while (active) {
      /* I/O overlap, same shape as wparc_rrs: the master issues the read of
       * block r+2 into pwSpare and then joins the dynamically scheduled lane
       * loop. Readers write only pwSpare, lanes read only pwCur/pwNext, and
       * the `omp for`'s implicit barrier orders that write against the buffer
       * rotation in the `single` below. Pinned to master (not `single nowait`)
       * so iobcf.c's per-thread decode staging buffer stays on one thread. */
#pragma omp master
      { nSpare = (nNext == W) ? STAG_FETCH(r + 2, pwSpare) : 0; }

#pragma omp for schedule(dynamic, 1)
      for (size_t lane = 0; lane < W; lane++) {
        /* lane l needs columns up to rW + l + W - 1, i.e. the first `l`
         * columns of block r+1; skip the lanes the trailing block can't
         * complete. */
        if (lane > (size_t)nNext)
          continue;
        uint64_t *cw;
        if (lane == 0) {
          cw = pwCur; /* shift 0 would be a shift-by-64 in wr64mrgsi (UB) */
        } else {
          wr64mrgsi(nrow, pwNext, pwCur, w, W - lane);
          cw = w;
        }
        pbwtad *p = pb[lane];
        pbwtad *prv = pbrev[lane];
        /* divc() reads only ppr->d and pprrev->a of the previous state, so
         * only those two are copied. */
        memcpy(pt1->d, p->d, nrow * sizeof *(p->d));
        memcpy(pt1rev->a, prv->a, nrow * sizeof *(prv->a));

        rrsortx(nrow, cw, p->a, aux);
        reversec(p, prv, nrow);
        divc(nrow, cw, p, pt1, prv, pt1rev, W);
      }

#pragma omp single
      {
#ifdef DBDUMP
        /* Emitted here, serially and in lane order, instead of from an
         * `omp critical` inside the parallel body: the dump is
         * deterministic (columns strictly increasing across rounds). */
        if (DO_DUMP) {
          size_t lmax = (nNext < W - 1) ? (size_t)nNext : (size_t)(W - 1);
          for (size_t lane = 0; lane <= lmax; lane++) {
            PDUMPR(r * W + lane + W - 1, pb[lane]);
          }
        }
#endif
        r++;
        nCur = nNext;
        nNext = nSpare;
        uint64_t *_sp = pwCur;
        pwCur = pwNext;
        pwNext = pwSpare;
        pwSpare = _sp;
        active = (nCur == W);
      }
      /* implicit barrier of `single`: everyone sees the rotated buffers,
       * the new counts and `active` before the next round. */
    }

    PBWTAD_FREE(pt1);
    PBWTAD_FREE(pt1rev);
    FREE(aux);
    FREE(w);
  }
#undef STAG_FETCH

#ifdef BF2IOMODE_BCF
  iobcf_close(_sr);
#else
  fclose(fin);
#endif

  for (int j = 0; j < W + 1; j++) {
    PBWTAD_FREE(pb[j]);
  }
  for (int j = 0; j < W; j++) {
    PBWTAD_FREE(pbrev[j]);
  }
  FREE(pb);
  FREE(pbrev);
  FREE(pwCur);
  FREE(pwNext);
  FREE(pwSpare);
  /* Consistent with linc/wparc_rrs: main() only ever assigns the return value
   * and never reads it, so nothing is returned and nothing is leaked. */
  return NULL;
}

pbwtad **swstagparc_rrs(char *fpath, size_t nrow, size_t ncol) { // SPRS
#if defined(BF2IOMODE_BCF)
  fprintf(stderr, "Not valid version for BCF/VCF\n");
  exit(3);
#endif

  pbwtad **pb = malloc((W + 1) * sizeof(pbwtad *));
  pbwtad *pbprev = pbwtad_new(nrow);
  (void)pbprev;

  for (int j = 0; j < W + 1; j++) {
    pb[j] = pbwtad_new(nrow);
  }
  for (size_t i = 0; i < nrow; i++) {
    pb[0]->a[i] = i;
    pb[0]->d[i] = 0;
  }

  FILE *fin = fopen(fpath, "r");
  if (!fin) {
    perror("[spr]");
    exit(32);
  }

  uint8_t *c0 = malloc(nrow * sizeof *c0);
  fgetcoli(fin, 0, nrow, c0, ncol);
  cpbwti(nrow, c0, pb[0], pb[1]);

  for (size_t j = 1; j < W; j++) {
    fgetcoli(fin, j, nrow, c0, ncol);
    cpbwti(nrow, c0, pb[j], pb[j + 1]);
    PDUMP(j, pb[j + 1]);
  }
  for (size_t j = 0; j < W; j++) {
    swapdiv(pb[j], nrow, j - 1);
  }

#pragma omp parallel
  {

    int fd = open(fpath, O_RDONLY);

    size_t tid = omp_get_thread_num();
    size_t nthreads = omp_get_num_threads();

    size_t base = W / nthreads;
    size_t rem = W % nthreads;

    size_t start = tid * base + (tid < rem ? tid : rem);
    size_t count = base + (tid < rem ? 1 : 0);
    pbwtad *pt0 = pbwtad_new(nrow);
    pbwtad *pt0rev = pbwtad_new(nrow);
    pbwtad *pt1 = pbwtad_new(nrow);
    pbwtad *pt1rev = pbwtad_new(nrow);
    pbidx_t *aux = malloc(nrow * sizeof *aux);
    uint64_t *pw = malloc(nrow * sizeof *pw);

    for (size_t offset = 0; offset < count; offset++) {
      size_t lane = start + offset;
      memcpy(pt0->a, pb[lane]->a, nrow * sizeof *(pb[lane]->a));
      memcpy(pt0->d, pb[lane]->d, nrow * sizeof *(pb[lane]->d));
      reversec(pt0, pt0rev, nrow);

      for (size_t j = lane; j + W <= ncol; j += W) {
        spfgetcolwgri(fd, j, nrow, pw, ncol, W);
        memcpy(pt1->a, pt0->a, nrow * sizeof *(pt0->a));
        memcpy(pt1->d, pt0->d, nrow * sizeof *(pt0->d));
        memcpy(pt1rev->a, pt0rev->a, nrow * sizeof *(pt0rev->a));
        memcpy(pt1rev->d, pt0rev->d, nrow * sizeof *(pt0rev->d));

        rrsortx(nrow, pw, pt0->a, aux);
        reversec(pt0, pt0rev, nrow);
        divc(nrow, pw, pt0, pt1, pt0rev, pt1rev, W);

#ifdef DBDUMP
#pragma omp critical
        {
          PDUMPR(j + W - 1, pt0);
        }
#endif
      }
    }

    PBWTAD_FREE(pt0);
    PBWTAD_FREE(pt1);
    PBWTAD_FREE(pt0rev);
    PBWTAD_FREE(pt1rev);
    FREE(pt0);
    FREE(pt1);
    FREE(pt0rev);
    FREE(pt1rev);
    FREE(aux);
    FREE(pw);
  }
  FREE(c0);
  return pb;
}

pbwtad **mwstagparc_rrs(char *fpath, size_t nrow, size_t ncol) { // SPRM
#if defined(BF2IOMODE_BCF)
  fprintf(stderr, "Not valid version for BCF/VCF\n");
  exit(3);
#endif

  pbwtad **pb = malloc((W + 1) * sizeof(pbwtad *));
  pbwtad *pbprev = pbwtad_new(nrow);
  (void)pbprev;

  for (int j = 0; j < W + 1; j++) {
    pb[j] = pbwtad_new(nrow);
  }
  for (size_t i = 0; i < nrow; i++) {
    pb[0]->a[i] = i;
    pb[0]->d[i] = 0;
  }

  FILE *fin = fopen(fpath, "r");
  if (!fin) {
    perror("[spr]");
    exit(32);
  }

  uint8_t *c0 = malloc(nrow * sizeof *c0);
  fgetcoli(fin, 0, nrow, c0, ncol);
  cpbwti(nrow, c0, pb[0], pb[1]);
  // PDUMP(0, pb[1]);

  for (size_t j = 1; j < W; j++) {
    fgetcoli(fin, j, nrow, c0, ncol);
    cpbwti(nrow, c0, pb[j], pb[j + 1]);
    PDUMP(j, pb[j + 1]);
  }
  for (size_t j = 0; j < W; j++) {
    swapdiv(pb[j], nrow, j - 1);
  }

  int fd = open(fpath, O_RDONLY);
  if (fd < 0) {
    perror("open");
    exit(EXIT_FAILURE);
  }
  struct stat st;
  if (fstat(fd, &st) < 0) {
    perror("fstat");
    exit(EXIT_FAILURE);
  }
  if (st.st_size == 0) {
    fprintf(stderr, "Error: File is empty\n");
    close(fd);
    exit(EXIT_FAILURE);
  }

  static uint8_t *fdmm = NULL;
  fdmm = mmap(NULL, st.st_size, PROT_READ, __MMAP_FLAGS, fd, 0);
  if (fdmm == MAP_FAILED) {
    perror("mmap");
    exit(EXIT_FAILURE);
  }
  close(fd);

#pragma omp parallel
  {
    size_t tid = omp_get_thread_num();
    size_t nthreads = omp_get_num_threads();

    size_t base = W / nthreads;
    size_t rem = W % nthreads;

    size_t start = tid * base + (tid < rem ? tid : rem);
    size_t count = base + (tid < rem ? 1 : 0);
    pbwtad *pt0 = pbwtad_new(nrow);
    pbwtad *pt0rev = pbwtad_new(nrow);
    pbwtad *pt1 = pbwtad_new(nrow);
    pbwtad *pt1rev = pbwtad_new(nrow);
    pbidx_t *aux = malloc(nrow * sizeof *aux);
    uint64_t *pw = malloc(nrow * sizeof *pw);

    for (size_t offset = 0; offset < count; offset++) {
      size_t lane = start + offset;
      memcpy(pt0->a, pb[lane]->a, nrow * sizeof *(pb[lane]->a));
      memcpy(pt0->d, pb[lane]->d, nrow * sizeof *(pb[lane]->d));
      reversec(pt0, pt0rev, nrow);

      for (size_t j = lane; j + W <= ncol; j += W) {

        fgetcolwgri_mmap(fdmm, j, nrow, pw, ncol, W);
        memcpy(pt1->a, pt0->a, nrow * sizeof *(pt0->a));
        memcpy(pt1->d, pt0->d, nrow * sizeof *(pt0->d));
        memcpy(pt1rev->a, pt0rev->a, nrow * sizeof *(pt0rev->a));
        memcpy(pt1rev->d, pt0rev->d, nrow * sizeof *(pt0rev->d));

        rrsortx(nrow, pw, pt0->a, aux);
        reversec(pt0, pt0rev, nrow);
        divc(nrow, pw, pt0, pt1, pt0rev, pt1rev, W);

#ifdef DBDUMP
#pragma omp critical
        {
          PDUMPR(j + W - 1, pt0);
        }
#endif
      }
    }

    PBWTAD_FREE(pt0);
    PBWTAD_FREE(pt1);
    PBWTAD_FREE(pt0rev);
    PBWTAD_FREE(pt1rev);
    FREE(pt0);
    FREE(pt1);
    FREE(pt0rev);
    FREE(pt1rev);
    FREE(aux);
    FREE(pw);
  }
  FREE(c0);
  return pb;
}

#ifdef BF2IOMODE_BCF
/* wparc_rrs with match scanning (-L/-S).  The PBWT computation is the same as
 * wparc_rrs (same calls, same order); the scans only read the states.
 *  - Initial 64 columns (S-form, sequential): column j is scanned with the
 *    state before it (identity for j = 0, else pb0[j-1]) and its bytes, before
 *    the swapdiv.  Unlike wparc_rrs this pass stops at EOF: for N < 64 the
 *    final step runs on pb0[N-1] and the function returns.
 *  - Rounds (L-form, fused): round j's dynamic `omp for` has 2W items,
 *    the W updates of window j plus the W scans of window j-1:
 *    column 64(j-1)+t with state t ? pb0[t-1] : carry and bit t of pwPrev, all
 *    read-only during the round.  `carry` is pointer-swapped with pb1[W-1] in
 *    the `single` (no copy), because the next x == 0 update overwrites
 *    pb1[W-1].  Window v's scans go to slot set v & 1 (W slots each,
 *    thread-private scratch); the thread that scanned a column also
 *    counts/formats it, except that a slot of more than MSLOT_CHUNK records is
 *    only split, and its chunks are formatted by the whole team right after
 *    the loop (mslot_format_pass, `nowait`, ordered by the single's barrier),
 *    so a heavy column (up to ~0.5M records) does not hold the round's
 *    barrier.  Window j-2's set is written in column order during round j by
 *    whichever team thread takes item -1 of the loop (dynamic: the first to
 *    arrive, not the master, who is reading the next block), so the write
 *    overlaps the read; with -c the master only resets the set.  The implicit
 *    barriers order the reuse of a set two rounds later.  After the loop the last full window is drained
 *    (an `omp for` of W scans, then its chunk pass) and both sets are
 *    written.  (A second W-item `omp for` after the updates, instead of the
 *    fused one, was 3-4% slower at 8 threads.)
 *  - Final partial window (L-form): column j is scanned with pp0 and bit wix of
 *    pw1 before cpbwtiLCP (which swapdivs pp0 in place); then the final step
 *    (k = N) on the last state. */
void __attribute__((noinline)) wparc_match(mctx_t *ctx, void *fin,
                                                  size_t nrow, size_t ncol) {
  const match_kernel_S kS =
      ctx->algo == MATCH_LONG     ? match_long_S_bytes
      : ctx->algo == MATCH_SETMAX ? match_setmax_S_bytes
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_S_bytes
                                  : match_longq_S_bytes;
  const match_kernel_L kL =
      ctx->algo == MATCH_LONG     ? match_long_L_words
      : ctx->algo == MATCH_SETMAX ? match_setmax_L_words
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_L_words
                                  : match_longq_L_words;
  mscratch_t xseq; /* sequential parts; the team has thread-private ones */
  mscratch_init(&xseq, nrow);
  mscratch_t *const x0 = &xseq;
  mslot_t s0;
  mslot_init(&s0);
#define WPM_NSLOT (2 * W) /* window v -> slot set v & 1 */
  mslot_t *slots = malloc(WPM_NSLOT * sizeof *slots);
  for (int t = 0; t < WPM_NSLOT; t++)
    mslot_init(&slots[t]);

  pbwtad **pb0 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb0rev = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1 = malloc(W * sizeof(pbwtad *));
  pbwtad **pb1rev = malloc(W * sizeof(pbwtad *));
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  pbwtad *p0 = pbwtad_new(nrow);
  for (size_t j = 0; j < nrow; j++) {
    p0->a[j] = j;
    p0->d[j] = 0;
  }
  void *_tfin = fin;
  bcf_srs_t *_sr = iobcf_open(((bcf_srs_t *)fin)->readers[0].fname);
  fin = _sr;

  /* initial pass: same calls as wparc_rrs, stopping at EOF */
  size_t n0 = 0;
  for (; n0 < W; n0++) {
    if (!fgetcoli(fin, n0, nrow, c0, ncol))
      break;
    const pbwtad *pv = n0 ? pb0[n0 - 1] : p0;
    kS(ctx, x0, &s0, nrow, (uint32_t)n0, 0, pv->a, pv->d, c0);
    if (s0.n)
      match_emit(ctx, x0, &s0);
    pb0[n0] = cpbwt(nrow, c0, (pbwtad *)pv);
    pb0rev[n0] = pbwtad_new(nrow);
    reversecprev(pb0[n0], (pbwtad *)pv, pb0rev[n0], nrow);
    PDUMP(n0, pb0[n0]);
  }
  iobcf_close(_sr);
  fin = _tfin;

  if (n0 < W) { /* N < 64: the final step on the last S-form state */
    const pbwtad *pv = n0 ? pb0[n0 - 1] : p0;
    kS(ctx, x0, &s0, nrow, (uint32_t)n0, 1, pv->a, pv->d, NULL);
    if (s0.n)
      match_emit(ctx, x0, &s0);
    for (size_t j = 0; j < n0; j++) {
      PBWTAD_FREE(pb0[j]);
      PBWTAD_FREE(pb0rev[j]);
    }
    goto done;
  }

  for (int j = 0; j < W; j++) {
    swapdiv(pb0[j], nrow, j);
    swapdiv(pb0rev[j], nrow, j);
  }
  uint64_t *pwPrev = malloc(nrow * sizeof *pwPrev);
  uint64_t *pwCur = malloc(nrow * sizeof *pwCur);
  uint64_t *pwNext = malloc(nrow * sizeof *pwNext);
  fgetcoliw64r(fin, 0, nrow, pwPrev, ncol);
  for (int j = 0; j < W; j++) {
    pb1[j] = pbwtad_new(nrow);
    pb1rev[j] = pbwtad_new(nrow);
  }

  size_t j = 1;
  size_t _ncol = 0;
  ncol = W;
#define WPM_FETCH(idx, buf)                                                    \
  ((_ncol = fgetcoliw64r(fin, (idx), nrow, (buf), 0)) == W ? (ncol += _ncol, 1)\
                                                          : 0)
  int active = WPM_FETCH(j, pwCur);
  int nxt_ok = 0;
  pbwtad *carry = pbwtad_new(nrow);

#pragma omp parallel
  {
    uint64_t *w = malloc(nrow * sizeof *w);
    pbidx_t *taux = malloc(nrow * sizeof *taux);
    mscratch_t xpriv;
    mscratch_init(&xpriv, nrow);
    mscratch_t *const xt = &xpriv;

    /* Round j runs the W updates of window j plus the W scans of window
     * j-1 (states pb0[t-1], carry for t = 0, bits of pwPrev) as one dynamic
     * loop; window v's slots are set v & 1, and window j-2's set is written
     * by item -1 (text) or reset by the master (-c). */
    while (active) {
      /* window j-2's set (written this round) and window j-1's (scanned this
       * round), taken before the single advances j */
      mslot_t *const wset = slots + W * (j & 1);
      mslot_t *const fset = slots + W * ((j - 1) & 1);
      /* text: item -1 of the loop writes window j-2, so a team thread writes
       * while the master reads; -c: the master resets the set */
      const long it0 = -(long)!ctx->count_only;
#pragma omp master
      {
        nxt_ok = WPM_FETCH(j + 1, pwNext);
        if (ctx->count_only)
          mwriter_flush_slots(ctx, wset, W);
      }
      /* long, not size_t: a variable unsigned bound would pull in libgomp's
       * _ull loop entry points (two more PLT slots shift the whole .text) */
      const long nit = j >= 2 ? 2 * W : W;

#pragma omp for schedule(dynamic, 1)
      for (long it = it0; it < nit; it++) {
        if (it < 0) {
          mwriter_flush_slots(ctx, wset, W); /* window j-2 */
        } else if (it < W) {
          const size_t x = (size_t)it;
          size_t J = W - 1;
          uint64_t *cw;
          if (x == 0) {
            cw = pwCur;
          } else {
            wr64mrgsi(nrow, pwCur, pwPrev, w, x);
            cw = w;
          }
          pbwtad *ps = pb1[J - x];
          pbwtad *psrev = pb1rev[J - x];
          memcpy(ps->a, pb0[J - x]->a, nrow * sizeof *(ps->a));
          rrsortx(nrow, cw, ps->a, taux);
          reversec(ps, psrev, nrow);
          divc(nrow, cw, ps, pb0[J - x], psrev, pb0rev[J - x], W);
        } else {
          const size_t t = (size_t)it - W;
          const pbwtad *st = t ? pb0[t - 1] : carry;
          mslot_t *sl = fset + t;
          kL(ctx, xt, sl, nrow, (uint32_t)(W * (j - 1) + t), 0, st->a, st->d,
             pwPrev, (unsigned)t);
          if (sl->n)
            mslot_finish_split(ctx, xt, sl);
        }
      }
      /* the big slots' chunks, on the whole team (nowait: the single's
       * barrier orders them before the flush of this set next round) */
      if (!ctx->count_only)
        mslot_format_pass(fset, W);

#pragma omp single
      {
        PDUMP_SEQ_OFFSETR(0, W, pb1, W * j);
        SWAP(pb0, pb1);
        SWAP(pb0rev, pb1rev);
        /* pb1[W-1] = state before column W*j, needed by window j's t = 0
         * scan next round, but the next x == 0 update writes pb1[W-1] */
        SWAP(pb1[W - 1], carry);
        uint64_t *_spare = pwPrev;
        pwPrev = pwCur;
        pwCur = pwNext;
        pwNext = _spare;
        j++;
        active = nxt_ok;
      }
    }
    if (j >= 2) { /* drain: the scans of the last full window, j - 1 */
#pragma omp for schedule(dynamic, 1)
      for (size_t t = 0; t < W; t++) {
        const pbwtad *st = t ? pb0[t - 1] : carry;
        mslot_t *sl = slots + W * ((j - 1) & 1) + t;
        kL(ctx, xt, sl, nrow, (uint32_t)(W * (j - 1) + t), 0, st->a, st->d,
           pwPrev, (unsigned)t);
        if (sl->n)
          mslot_finish_split(ctx, xt, sl);
      }
      if (!ctx->count_only) /* the region's end barrier orders it */
        mslot_format_pass(slots + W * ((j - 1) & 1), W);
    }

    FREE(w);
    FREE(taux);
    mscratch_reduce(ctx, xt); /* once per thread */
    mscratch_free(xt);
  }
#undef WPM_FETCH
  mwriter_flush_slots(ctx, slots + W * (j & 1), W);       /* window j-2 */
  mwriter_flush_slots(ctx, slots + W * ((j - 1) & 1), W); /* window j-1 */
  PBWTAD_FREE(carry);

  {
    uint64_t *pw1 = pwCur;
    pbwtad *pp0 = pb0[W - 1], *pp1 = pb0[W - 2];
    ncol += _ncol;
    size_t wix = 0;
    for (j = j * W; j < ncol; j++) {
      kL(ctx, x0, &s0, nrow, (uint32_t)j, 0, pp0->a, pp0->d, pw1,
         (unsigned)wix);
      if (s0.n)
        match_emit(ctx, x0, &s0);
      for (size_t _i = 0; _i < nrow; _i++)
        c0[_i] = (pw1[_i] >> wix) & 0x1;
      wix++;
      cpbwtiLCP(nrow, j, c0, pp0, pp1);
      PDUMPR(j, pp1);
      SWAP(pp0, pp1);
    }
    /* k == N: pp0 is the last state (pb0[W-1] when N is a multiple of 64) */
    kL(ctx, x0, &s0, nrow, (uint32_t)ncol, 1, pp0->a, pp0->d, NULL, 0);
    if (s0.n)
      match_emit(ctx, x0, &s0);
  }

  for (int j = 0; j < W; j++) {
    PBWTAD_FREE(pb0[j]);
    PBWTAD_FREE(pb1[j]);
    PBWTAD_FREE(pb0rev[j]);
    PBWTAD_FREE(pb1rev[j]);
  }
  FREE(pwPrev);
  FREE(pwCur);
  FREE(pwNext);

done:
  PBWTAD_FREE(p0);
  FREE(pb0);
  FREE(pb1);
  FREE(pb0rev);
  FREE(pb1rev);
  FREE(c0);
  mscratch_reduce(ctx, x0);
  mscratch_free(x0);
  for (int t = 0; t < WPM_NSLOT; t++)
    mslot_free(&slots[t]);
#undef WPM_NSLOT
  FREE(slots);
  mslot_free(&s0);
}

/* wstagparc_rrs with match scanning (-L/-S).  The PBWT computation is the same
 * as wstagparc_rrs (same calls, same order); the scans only read the states.
 *  - Initial 64 columns (S-form, sequential): column j is scanned with pb[j]
 *    (the state before it) and its bytes, before cpbwti(pb[j] -> pb[j+1]),
 *    which does not modify pb[j]; emitted directly.  Unlike wstagparc_rrs this
 *    pass stops at EOF: for N < 64 the final step runs on pb[N] and the
 *    function returns.
 *  - Rounds (L-form): after lane l's divc in round r, pb[l] is the state
 *    before column (r+1)W + l, which is bit l of pwNext (block r+1; nobody
 *    writes pwNext during the round, the master reads into pwSpare).  The lane
 *    scans it in the same loop body (no extra barrier) into slot l of set
 *    r & 1, with thread-private scratch, and counts/formats it (a slot of more
 *    than MSLOT_CHUNK records is split and formatted by the whole team after
 *    the lane loop, as in wparc_match).  In the last
 *    round (nNext < W) lane nNext holds the state after column N - 1 and runs
 *    the final step (k = N); lanes > nNext are skipped as in wstagparc_rrs.
 *  - Output: round r-1's set is written in column order during round r by the
 *    team thread that takes item -1 of the lane loop (dynamic: the first to
 *    arrive, not the master, who is reading block r+2), so the write overlaps
 *    the read, while the lanes fill set r & 1 (hence two sets); with -c the
 *    master only resets the set.  The loop's implicit barrier orders the
 *    reuse of that set in round r+1.  The last round's set is written after
 *    the parallel region. */
void __attribute__((noinline)) wstagparc_match(mctx_t *ctx, char *fpath,
                                               size_t nrow) {
  const size_t ncol = W;
  const match_kernel_S kS =
      ctx->algo == MATCH_LONG     ? match_long_S_bytes
      : ctx->algo == MATCH_SETMAX ? match_setmax_S_bytes
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_S_bytes
                                  : match_longq_S_bytes;
  const match_kernel_L kL =
      ctx->algo == MATCH_LONG     ? match_long_L_words
      : ctx->algo == MATCH_SETMAX ? match_setmax_L_words
      : ctx->algo == MATCH_SMEMQ  ? match_smemq_L_words
                                  : match_longq_L_words;
  mscratch_t xseq; /* sequential parts; the team has thread-private ones */
  mscratch_init(&xseq, nrow);
  mscratch_t *const x0 = &xseq;
  mslot_t s0;
  mslot_init(&s0);
#define SPM_NSLOT (2 * W) /* round r -> slot set r & 1, slot = lane */
  mslot_t *slots = malloc(SPM_NSLOT * sizeof *slots);
  for (int t = 0; t < SPM_NSLOT; t++)
    mslot_init(&slots[t]);

  pbwtad **pb = malloc((W + 1) * sizeof(pbwtad *));
  pbwtad **pbrev = malloc(W * sizeof(pbwtad *));
  for (int j = 0; j < W + 1; j++)
    pb[j] = pbwtad_new(nrow);
  for (int j = 0; j < W; j++)
    pbrev[j] = pbwtad_new(nrow);
  for (size_t i = 0; i < nrow; i++) {
    pb[0]->a[i] = i;
    pb[0]->d[i] = 0;
  }

  bcf_srs_t *_pr = iobcf_open(fpath);
  void *fin = _pr;

  /* initial pass: same calls as wstagparc_rrs, stopping at EOF */
  uint8_t *c0 = malloc(nrow * sizeof *c0);
  size_t n0 = 0;
  for (; n0 < W; n0++) {
    if (!fgetcoli(fin, n0, nrow, c0, ncol))
      break;
    kS(ctx, x0, &s0, nrow, (uint32_t)n0, 0, pb[n0]->a, pb[n0]->d, c0);
    if (s0.n)
      match_emit(ctx, x0, &s0);
    cpbwti(nrow, c0, pb[n0], pb[n0 + 1]);
    if (n0) /* as wstagparc_rrs: column 0 is not dumped there */
      PDUMP(n0, pb[n0 + 1]);
  }
  FREE(c0);
  iobcf_close(_pr);

  if (n0 < W) { /* N < 64: the final step on the last S-form state */
    kS(ctx, x0, &s0, nrow, (uint32_t)n0, 1, pb[n0]->a, pb[n0]->d, NULL);
    if (s0.n)
      match_emit(ctx, x0, &s0);
    goto done;
  }

  for (size_t j = 0; j < W; j++)
    swapdiv(pb[j], nrow, j - 1);

  bcf_srs_t *_sr = iobcf_open(fpath);
  fin = _sr;
#define SPM_FETCH(idx, buf) ((int)fgetcoliw64r(fin, (idx), nrow, (buf), 0))

  uint64_t *pwCur = malloc(nrow * sizeof *pwCur);
  uint64_t *pwNext = malloc(nrow * sizeof *pwNext);
  uint64_t *pwSpare = malloc(nrow * sizeof *pwSpare);

  /* N >= 64 here, so block 0 is full and at least one round runs; the last
   * round is the one with nNext < W (its lane nNext runs the final step). */
  int nCur = SPM_FETCH(0, pwCur);
  int nNext = (nCur == W) ? SPM_FETCH(1, pwNext) : 0;
  int nSpare = 0;
  size_t r = 0;
  int active = (nCur == W);

#pragma omp parallel
  {
    uint64_t *w = malloc(nrow * sizeof *w);
    pbidx_t *aux = malloc(nrow * sizeof *aux);
    pbwtad *pt1 = pbwtad_new(nrow);
    pbwtad *pt1rev = pbwtad_new(nrow);
    mscratch_t xpriv;
    mscratch_init(&xpriv, nrow);
    mscratch_t *const xt = &xpriv;

#pragma omp for schedule(static)
    for (size_t lane = 0; lane < W; lane++) {
      reversec(pb[lane], pbrev[lane], nrow);
    }

    while (active) {
      /* round r's set and round r-1's (columns rW + l, l = 0..W-1, written
       * in order this round), taken before the single's r++ */
      mslot_t *const fset = slots + W * (r & 1);
      mslot_t *const wset = slots + W * ((r - 1) & 1);
      /* text: item -1 of the loop writes round r-1's set, so a team thread
       * writes while the master reads; -c: the master resets it */
      const long it0 = -(long)(r && !ctx->count_only);
#pragma omp master
      {
        nSpare = (nNext == W) ? SPM_FETCH(r + 2, pwSpare) : 0;
        if (r && ctx->count_only)
          mwriter_flush_slots(ctx, wset, W);
      }

#pragma omp for schedule(dynamic, 1)
      for (long it = it0; it < W; it++) {
        if (it < 0) {
          mwriter_flush_slots(ctx, wset, W);
          continue;
        }
        const size_t lane = (size_t)it;
        if (lane > (size_t)nNext)
          continue;
        uint64_t *cw;
        if (lane == 0) {
          cw = pwCur;
        } else {
          wr64mrgsi(nrow, pwNext, pwCur, w, W - lane);
          cw = w;
        }
        pbwtad *p = pb[lane];
        pbwtad *prv = pbrev[lane];
        memcpy(pt1->d, p->d, nrow * sizeof *(p->d));
        memcpy(pt1rev->a, prv->a, nrow * sizeof *(prv->a));

        rrsortx(nrow, cw, p->a, aux);
        reversec(p, prv, nrow);
        divc(nrow, cw, p, pt1, prv, pt1rev, W);

        /* p: state before column (r+1)W + lane (after column N-1 when
         * lane == nNext, i.e. the final step) */
        const int fl = lane == (size_t)nNext;
        mslot_t *sl = fset + lane;
        kL(ctx, xt, sl, nrow, (uint32_t)((r + 1) * W + lane), fl, p->a, p->d,
           fl ? NULL : pwNext, (unsigned)lane);
        if (sl->n)
          mslot_finish_split(ctx, xt, sl);
      }
      /* the big slots' chunks, on the whole team (nowait: the single's
       * barrier orders them before the flush of this set next round) */
      if (!ctx->count_only)
        mslot_format_pass(fset, W);

#pragma omp single
      {
#ifdef DBDUMP
        if (DO_DUMP) {
          size_t lmax = (nNext < W - 1) ? (size_t)nNext : (size_t)(W - 1);
          for (size_t lane = 0; lane <= lmax; lane++) {
            PDUMPR(r * W + lane + W - 1, pb[lane]);
          }
        }
#endif
        r++;
        nCur = nNext;
        nNext = nSpare;
        uint64_t *_sp = pwCur;
        pwCur = pwNext;
        pwNext = pwSpare;
        pwSpare = _sp;
        active = (nCur == W);
      }
    }

    PBWTAD_FREE(pt1);
    PBWTAD_FREE(pt1rev);
    FREE(aux);
    FREE(w);
    mscratch_reduce(ctx, xt); /* once per thread */
    mscratch_free(xt);
  }
#undef SPM_FETCH
  /* the last round (r-1): its columns and, in slot nNext, the final step */
  mwriter_flush_slots(ctx, slots + W * ((r - 1) & 1), W);

  iobcf_close(_sr);
  FREE(pwCur);
  FREE(pwNext);
  FREE(pwSpare);

done:
  for (int j = 0; j < W + 1; j++)
    PBWTAD_FREE(pb[j]);
  for (int j = 0; j < W; j++)
    PBWTAD_FREE(pbrev[j]);
  FREE(pb);
  FREE(pbrev);
  mscratch_reduce(ctx, x0);
  mscratch_free(x0);
  for (int t = 0; t < SPM_NSLOT; t++)
    mslot_free(&slots[t]);
#undef SPM_NSLOT
  FREE(slots);
  mslot_free(&s0);
}
#endif

#ifdef BF2IOMODE_BCF
/* ---- fillpar --------------------------------------------------------------
 *
 * One chain gives the exact PBWT state at every 64-column boundary (the fused
 * chain step fpc_step); each 64-column block is filled from its
 * starting state by the block fill (fp2_*), different blocks on
 * different threads, driven by one task loop (fp2_drive).
 * Every state equals linear's (DUMP byte-identical). */

/* -DFP_PROF: timers in fp2_drive and the block fill, summary on stderr (fpprof.h).  Every
 * FPP_* macro is empty in the default build. */
#ifdef FP_PROF
#include "fpprof.h"
#define FPP_INIT fpp_init()
#define FPP_K_BEGIN const double fpp_k0 = fpp_now()
#define FPP_K_END fpp_kt += fpp_now() - fpp_k0
#else
#define FPP_INIT
#define FPP_K_BEGIN
#define FPP_K_END
#endif

/* FILLPAR_CHECK: the reader's per-column ones of a window must be the
 * true counts over its words */
#if defined(FILLPAR_CHECK)
/* the reader's counts of block k must be the true ones over the window words */
static void fp_check_n1(size_t n, int nc, const uint64_t *w, const uint32_t *n1,
                        size_t k) {
  for (int t = 0; t < 64; t++) {
    size_t c = 0;
    if (t < nc)
      for (size_t r = 0; r < n; r++)
        c += (w[r] >> t) & 1;
    if (c != n1[t]) {
      fprintf(stderr,
              "FILLPAR_CHECK: block %zu column %d: reader's ones %u != %zu\n",
              k, t, (unsigned)n1[t], c);
      abort();
    }
  }
}
#define FP_CHECK_N1(n, nc, w, n1b, i, k) \
  fp_check_n1(n, nc, w, (n1b) + 64 * (i), k)
#else
#define FP_CHECK_N1(n, nc, w, n1b, i, k) ((void)0)
#endif

/* ---- fillpar: the block fill ---------------------------------------------
 *
 * The match modes run the same block, fp2_fill_block_match, with the
 * _P_ybits kernels.
 *
 * Per column t of a block (state X = (A, D) in start form, in place):
 *   1. Y = the column in sorted order, as a bitset (bit i = allele of A[i]).
 *        dense column:  gather from the column bitmap (n/8 bytes, by row id)
 *        sparse column: no gather.  The rows that carry a 1 in any sparse
 *                       column of the block are tracked (T: their current
 *                       positions, sorted, with their 64 window bits); a walk
 *                       over T sets the bits of Y and moves T to the next
 *                       column (a stable partition, as the state itself).
 *   2. (match modes) the kernel reads A, D and Y here: state before
 *      column t (match_*_P_ybits: Y is the kernel's column, no y pass).
 *   3. step: a span of 64-row words of Y that are all 0 (all 1) is one block
 *      move plus one max-reduction; only mixed words run the scalar loop.
 *      Zeros are compacted in place (their target is never ahead of the read
 *      position), ones go to the side buffer and are appended at n0.  A
 *      sparse column steps straight from its carrier positions: the rows
 *      before the first carrier are not touched at all.
 *      Columns with more ones than zeros run out of place into the side
 *      buffer, which then becomes the state (pointer swap).
 * A column with n1 == 0 or n1 == n only sets D[0] = k (match modes: its
 * kernel still runs, on Y made all 0 / all 1).
 *
 * Why it is exact: steps 1 and 3 compute the same function as a scalar
 * per-column step (one iteration per row, with a byte gather c[a[i]]); Y is
 * the same bitset whichever way it is produced (a sparse column's carriers
 * are all tracked, so the running carrier count is rank1).
 *
 * Inputs from the driver: the window words, the reader's per-column ones
 * n1[0..nc) (they must equal the counts over w, asserted under
 * FILLPAR_CHECK), and the block's seed, which is read only (the chain and the
 * other blocks read it); only X and S are written.  Invariants: y has nw + 1
 * words, bits at and above n are 0 and the last word is 0 (calloc here; the
 * set-maximal kernel reads y[wi + 1]); T capacity is bounded by
 * fp2_sparse_mask's budget. */
#if defined(__AVX2__)
#include <immintrin.h>
#endif

/* fp2_gather variant: 0 = byte loads + movemask (the default, the
 * fastest on Zen 1), 1 = AVX2 vpgatherdd, 2 = AVX-512 vpgatherdd */
#ifndef FP2_GATHER
#define FP2_GATHER 0
#endif
#if (FP2_GATHER == 2 && !defined(__AVX512F__)) || (FP2_GATHER == 1 && !defined(__AVX2__))
#error "FP2_GATHER needs the matching -m flags"
#endif

#ifndef FP2_TAU_DIV
#define FP2_TAU_DIV 64 /* a column is sparse if 0 < n1 <= n / FP2_TAU_DIV ... */
#endif
#ifndef FP2_TRK_DIV
#define FP2_TRK_DIV 8 /* ... while the tracked rows stay <= n / FP2_TRK_DIV */
#endif

typedef struct {
  size_t n, nw;         /* rows, 64-bit words per bitset */
  pbidx_t *xa, *xd;     /* the state (in place) */
  pbidx_t *sa, *sd;     /* side buffer: the ones; or the next state (swap) */
  uint64_t *y;          /* column in sorted order */
  uint64_t *col;        /* dense column by row id */
  uint32_t *cnt;        /* dense column: ones before each word of y */
  uint32_t *tp, *sp;    /* tracked rows: position (sorted), and its side */
  uint64_t *tb, *sb;    /* tracked rows: window bits & sparse mask */
  size_t tm, tcap;
  uint32_t *cp;         /* sparse column: its carriers' positions, sorted */
  /* (-q, Q <= n / FP_QTRK_DIV): the query rows' positions, moved through
   * every column (qp sorted, qtmp scratch, Q + 1 entries each) and the
   * kernel's QB made from them (qb, nw + 1 words); qtrk = 0: the kernel scans */
  uint32_t *qp, *qtmp;
  uint64_t *qb;
  pbidx_t qMp;
  int qtrk;
  /* statistics */
  uint64_t ncol, nsparse, ntriv, noop, trk_sum;
} fp2_t;

static void fp2_init(fp2_t *f, size_t n) {
  memset(f, 0, sizeof *f);
  f->n = n;
  f->nw = (n + 63) >> 6;
  f->xa = XMALLOC(n * sizeof *f->xa, "the fill state"), f->xd = XMALLOC(n * sizeof *f->xd, "the fill state");
  f->sa = XMALLOC(n * sizeof *f->sa, "the fill side buffer"), f->sd = XMALLOC(n * sizeof *f->sd, "the fill side buffer");
  /* calloc: y[nw] (the extra word) stays 0 for good */
  f->y = XCALLOC(f->nw + 1, 8, "the fill bitsets"), f->col = XCALLOC(f->nw + 1, 8, "the fill bitsets");
  f->cnt = XMALLOC((f->nw + 1) * 4, "the fill bitsets");
  f->tcap = n / FP2_TRK_DIV + 64;
  f->tp = XMALLOC(f->tcap * 4, "the tracked rows"), f->sp = XMALLOC(f->tcap * 4, "the tracked rows");
  f->tb = XMALLOC(f->tcap * 8, "the tracked rows"), f->sb = XMALLOC(f->tcap * 8, "the tracked rows");
  f->cp = XMALLOC(f->tcap * 4, "the tracked rows");
}

static void fp2_free(fp2_t *f) {
  FREE(f->xa);
  FREE(f->xd);
  FREE(f->sa);
  FREE(f->sd);
  FREE(f->y);
  FREE(f->col);
  FREE(f->cnt);
  FREE(f->tp);
  FREE(f->sp);
  FREE(f->tb);
  FREE(f->sb);
  FREE(f->cp);
  FREE(f->qp);
  FREE(f->qtmp);
  FREE(f->qb);
}

static inline pbidx_t fp2_maxred(const pbidx_t *restrict d, size_t len) {
  pbidx_t m = 0;
  for (size_t j = 0; j < len; j++)
    m = d[j] > m ? d[j] : m;
  return m;
}

/* column t of the window words by row id: col[i / 64] bit i % 64 */
static inline __attribute__((always_inline)) void fp2_colbits(size_t n, unsigned t, const uint64_t *restrict w, uint64_t *restrict col) {
  const size_t nf = n >> 6;
  size_t i = 0;
  for (size_t j = 0; j < nf; j++, i += 64) {
    uint64_t v = 0;
#if defined(__AVX2__)
    const __m128i sh = _mm_cvtsi32_si128((int)(63 - t));
    for (unsigned u = 0; u < 64; u += 4) {
      const __m256i x = _mm256_sll_epi64(_mm256_loadu_si256((const __m256i *)(w + i + u)), sh);
      v |= (uint64_t)(unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(x)) << u;
    }
#else
    for (unsigned u = 0; u < 64; u++)
      v |= ((w[i + u] >> t) & 1ULL) << u;
#endif
    col[j] = v;
  }
  if (n & 63) {
    uint64_t v = 0;
    for (unsigned u = 0; i + u < n; u++)
      v |= ((w[i + u] >> t) & 1ULL) << u;
    col[nf] = v;
  }
}

/* y = the column in sorted order: bit i = col bit of row a[i] */
static void fp2_gather(size_t n, const uint64_t *restrict col, const pbidx_t *restrict a, uint64_t *restrict y) {
  const size_t nf = n >> 6;
  size_t i = 0;
  for (size_t j = 0; j < nf; j++, i += 64) {
#if FP2_GATHER == 2 /* AVX-512, 16 rows per vpgatherdd (col as 32-bit words) */
    const __m512i m31 = _mm512_set1_epi32(31), one = _mm512_set1_epi32(1);
    uint64_t v = 0;
    for (unsigned u = 0; u < 64; u += 16) {
      const __m512i h = _mm512_loadu_si512((const void *)(a + i + u));
      const __m512i g = _mm512_i32gather_epi32(_mm512_srli_epi32(h, 5), (const void *)col, 4);
      v |= (uint64_t)_mm512_test_epi32_mask(_mm512_srlv_epi32(g, _mm512_and_si512(h, m31)), one) << u;
    }
    y[j] = v;
#elif FP2_GATHER == 1 /* AVX2, 8 rows per vpgatherdd */
    const __m256i m31 = _mm256_set1_epi32(31);
    uint64_t v = 0;
    for (unsigned u = 0; u < 64; u += 8) {
      const __m256i h = _mm256_loadu_si256((const __m256i *)(a + i + u));
      const __m256i g = _mm256_i32gather_epi32((const int *)col, _mm256_srli_epi32(h, 5), 4);
      const __m256i b = _mm256_slli_epi32(_mm256_srlv_epi32(g, _mm256_and_si256(h, m31)), 31);
      v |= (uint64_t)(unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(b)) << u;
    }
    y[j] = v;
#elif defined(__AVX2__)
    uint8_t yb[64]; /* bytes first (no dependency chain), then 32 at a time */
    for (unsigned u = 0; u < 64; u++) {
      const pbidx_t h = a[i + u];
      yb[u] = (uint8_t)((col[h >> 6] >> (h & 63)) & 1);
    }
    const __m256i v0 = _mm256_slli_epi16(_mm256_loadu_si256((const __m256i *)yb), 7);
    const __m256i v1 = _mm256_slli_epi16(_mm256_loadu_si256((const __m256i *)(yb + 32)), 7);
    y[j] = (uint64_t)(uint32_t)_mm256_movemask_epi8(v0) | (uint64_t)(uint32_t)_mm256_movemask_epi8(v1) << 32;
#else
    uint64_t v = 0;
    for (unsigned u = 0; u < 64; u++) {
      const pbidx_t h = a[i + u];
      v |= ((col[h >> 6] >> (h & 63)) & 1ULL) << u;
    }
    y[j] = v;
#endif
  }
  if (n & 63) {
    uint64_t v = 0;
    for (unsigned u = 0; i + u < n; u++) {
      const pbidx_t h = a[i + u];
      v |= ((col[h >> 6] >> (h & 63)) & 1ULL) << u;
    }
    y[nf] = v;
  }
}

/* one scalar row of the step, from bit m; zeros to (za, zd) at *r, ones to
 * (oa, od) at *q */
#define FP2_ROW(idx, ddx, m, za, zd, oa, od)                                   \
  do {                                                                         \
    f = (ddx) > f ? (ddx) : f;                                                 \
    g = (ddx) > g ? (ddx) : g;                                                 \
    pbidx_t *const pa_ = (m) ? (oa) + q : (za) + r;                            \
    pbidx_t *const pd_ = (m) ? (od) + q : (zd) + r;                            \
    const pbidx_t dv_ = (m) ? g : f;                                           \
    *pa_ = (idx);                                                              \
    *pd_ = dv_;                                                                \
    f &= -(pbidx_t)(m);                                                        \
    g &= -(pbidx_t)(1 - (m));                                                  \
    q += (m);                                                                  \
    r += (m) ^ 1;                                                              \
  } while (0)

/* In place (n1 <= n / 2 is the intended use; correct for any n1): zeros are
 * compacted in A/D (r <= i always), ones go to SA/SD and are appended. */
static void __attribute__((noinline))
fp2_step_inplace(size_t n, pbidx_t k, const uint64_t *restrict y, pbidx_t *A, pbidx_t *D,
                 pbidx_t *restrict SA, pbidx_t *restrict SD) {
  size_t r = 0, q = 0, i = 0;
  pbidx_t f = k, g = k;
  const size_t nf = n >> 6;
  for (size_t j = 0; j < nf;) {
    const uint64_t yw = y[j];
    if (yw == 0 || yw == ~(uint64_t)0) { /* the whole span of equal constant words at once */
      size_t j2 = j + 1;
      while (j2 < nf && y[j2] == yw)
        j2++;
      const size_t len = (j2 - j) << 6;
      const pbidx_t mx = fp2_maxred(D + i, len), d0 = D[i];
      if (yw == 0) {
        if (r != i) {
          memmove(A + r, A + i, len * sizeof *A);
          memmove(D + r, D + i, len * sizeof *D);
        }
        D[r] = d0 > f ? d0 : f;
        g = mx > g ? mx : g;
        f = 0;
        r += len;
      } else {
        memcpy(SA + q, A + i, len * sizeof *A);
        memcpy(SD + q, D + i, len * sizeof *D);
        SD[q] = d0 > g ? d0 : g;
        f = mx > f ? mx : f;
        g = 0;
        q += len;
      }
      i += len;
      j = j2;
    } else {
      for (unsigned u = 0; u < 64; u++) {
        const pbidx_t idx = A[i + u], ddx = D[i + u];
        const size_t m = (yw >> u) & 1;
        FP2_ROW(idx, ddx, m, A, D, SA, SD);
      }
      i += 64;
      j++;
    }
  }
  for (unsigned u = 0; i < n; i++, u++) {
    const pbidx_t idx = A[i], ddx = D[i];
    const size_t m = (y[nf] >> u) & 1;
    FP2_ROW(idx, ddx, m, A, D, SA, SD);
  }
  memcpy(A + r, SA, q * sizeof *A);
  memcpy(D + r, SD, q * sizeof *D);
}

/* Sparse column, in place, from its sorted carrier positions P[0..m), m >= 1
 * (the same function as fp2_step_inplace on the y with exactly those bits):
 * the rows before the first carrier do not move; each stretch of zeros
 * between two carriers is one move and one max-reduction; the carriers go to
 * the side buffer and are appended at n0 = n - m. */
static void __attribute__((noinline))
fp2_step_sparse(size_t n, pbidx_t k, size_t m, const uint32_t *restrict P, pbidx_t *A, pbidx_t *D,
                pbidx_t *restrict SA, pbidx_t *restrict SD) {
  pbidx_t fm = 0; /* max of D over the current run of adjacent carriers */
  SD[0] = k;      /* g starts at k: the first carrier */
  for (size_t j = 0; j < m; j++) {
    const size_t p = P[j];
    SA[j] = A[p];
    fm = (j && (size_t)P[j - 1] + 1 == p) ? (D[p] > fm ? D[p] : fm) : D[p];
    const size_t s = p + 1, nx = j + 1 < m ? P[j + 1] : n, len = nx - s;
    if (j + 1 < m) { /* the next carrier: max of D over (p, nx] */
      const pbidx_t gm = fp2_maxred(D + s, len);
      SD[j + 1] = D[nx] > gm ? D[nx] : gm;
    }
    if (len) { /* zeros (p, nx): down by the j + 1 carriers before them */
      const pbidx_t d0 = D[s];
      memmove(A + s - (j + 1), A + s, len * sizeof *A);
      memmove(D + s - (j + 1), D + s, len * sizeof *D);
      D[s - (j + 1)] = d0 > fm ? d0 : fm;
    }
  }
  const size_t n0 = n - m;
  memcpy(A + n0, SA, m * sizeof *A);
  memcpy(D + n0, SD, m * sizeof *D);
  if (n0)
    D[0] = k; /* f starts at k: the first zero */
}

/* Out of place: (A, D) -> (OA, OD), zeros from 0, ones from n0 = n - n1. */
static void __attribute__((noinline))
fp2_step_oop(size_t n, pbidx_t k, size_t n1, const uint64_t *restrict y, const pbidx_t *restrict A,
             const pbidx_t *restrict D, pbidx_t *restrict OA, pbidx_t *restrict OD) {
  size_t r = 0, q = n - n1, i = 0;
  pbidx_t f = k, g = k;
  const size_t nf = n >> 6;
  for (size_t j = 0; j < nf; j++, i += 64) {
    const uint64_t yw = y[j];
    if (yw == 0 || yw == ~(uint64_t)0) {
      const pbidx_t mx = fp2_maxred(D + i, 64), d0 = D[i];
      const size_t o = yw ? q : r;
      memcpy(OA + o, A + i, 64 * sizeof *A);
      memcpy(OD + o, D + i, 64 * sizeof *D);
      if (yw) {
        OD[o] = d0 > g ? d0 : g, f = mx > f ? mx : f, g = 0, q += 64;
      } else {
        OD[o] = d0 > f ? d0 : f, g = mx > g ? mx : g, f = 0, r += 64;
      }
    } else {
      for (unsigned u = 0; u < 64; u++) {
        const pbidx_t idx = A[i + u], ddx = D[i + u];
        const size_t m = (yw >> u) & 1;
        FP2_ROW(idx, ddx, m, OA, OD, OA, OD);
      }
    }
  }
  for (unsigned u = 0; i < n; i++, u++) {
    const pbidx_t idx = A[i], ddx = D[i];
    const size_t m = (y[nf] >> u) & 1;
    FP2_ROW(idx, ddx, m, OA, OD, OA, OD);
  }
}

/* ---- the tracked rows ---------------------------------------------------- */
/* Build T for a window from the current order a: every row with a 1 in a
 * sparse column (window bits & smask != 0), in position order.  Three cheap
 * passes instead of one 8-byte gather per row: the candidate rows as a bitmap
 * by row id (sequential over w), that bitmap in sorted order (fp2_gather, as
 * for a dense column), then only the candidates read their window word.
 * Uses f->col and f->y as scratch.  Returns 0 if the rows do not fit (cannot
 * happen with fp2_sparse_mask's budget). */
static inline __attribute__((always_inline)) int fp2_trk_build(fp2_t *f, const uint64_t *restrict w, uint64_t smask, const pbidx_t *restrict a) {
  const size_t n = f->n, nf = n >> 6;
  uint64_t *restrict u = f->col, *restrict y = f->y;
  size_t i = 0;
  for (size_t j = 0; j < nf; j++, i += 64) {
    uint64_t v = 0;
#if defined(__AVX2__)
    const __m256i sm = _mm256_set1_epi64x((long long)smask), zero = _mm256_setzero_si256();
    for (unsigned t = 0; t < 64; t += 4) {
      const __m256i x = _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(w + i + t)), sm);
      v |= (uint64_t)(~(unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpeq_epi64(x, zero))) & 0xFu) << t;
    }
#else
    for (unsigned t = 0; t < 64; t++)
      v |= (uint64_t)((w[i + t] & smask) != 0) << t;
#endif
    u[j] = v;
  }
  if (n & 63) {
    uint64_t v = 0;
    for (unsigned t = 0; i + t < n; t++)
      v |= (uint64_t)((w[i + t] & smask) != 0) << t;
    u[nf] = v;
  }
  fp2_gather(n, u, a, y);
  uint32_t *restrict tp = f->tp;
  uint64_t *restrict tb = f->tb;
  const size_t cap = f->tcap - 1;
  size_t m = 0;
  for (size_t j = 0; j < f->nw; j++) {
    uint64_t v = y[j];
    if (m + (size_t)__builtin_popcountll(v) > cap)
      return 0;
    while (v) {
      const size_t p = (j << 6) + (size_t)__builtin_ctzll(v);
      v &= v - 1;
      tp[m] = (uint32_t)p;
      tb[m] = w[a[p]] & smask;
      m++;
    }
  }
  f->tm = m;
  return 1;
}

/* Sparse column t: set the carriers' bits in y (zeroed by the caller) and
 * move T to the state after the column.  n0 = zeros of the column. */
static inline __attribute__((always_inline)) void fp2_trk_sparse(fp2_t *f, unsigned t, size_t n0) {
  uint32_t *restrict tp = f->tp, *restrict sp = f->sp;
  uint64_t *restrict tb = f->tb, *restrict sb = f->sb, *restrict y = f->y;
  uint32_t *restrict cp = f->cp;
  const size_t m = f->tm;
  size_t z = 0, q = 0;
  uint32_t r1 = 0;
  for (size_t u = 0; u < m; u++) {
    const uint32_t p = tp[u];
    const uint64_t x = tb[u];
    const uint64_t c = (x >> t) & 1;
    const size_t keep = ((x >> t) >> 1) != 0; /* a later sparse column */
    y[p >> 6] |= c << (p & 63);
    cp[r1] = p; /* kept iff c */
    /* both stores, the pointers advance by the predicates */
    sp[q] = (uint32_t)n0 + r1, sb[q] = x;
    tp[z] = p - r1, tb[z] = x;
    q += keep & c;
    z += keep & (c ^ 1);
    r1 += (uint32_t)c;
  }
  memcpy(tp + z, sp, q * sizeof *tp);
  memcpy(tb + z, sb, q * sizeof *tb);
  f->tm = z + q;
}

/* Dense column t (y is its sorted-order bitset, cnt the ones before each
 * word): move T. */
static inline __attribute__((always_inline)) void fp2_trk_dense(fp2_t *f, unsigned t, size_t n0) {
  uint32_t *restrict tp = f->tp, *restrict sp = f->sp;
  uint64_t *restrict tb = f->tb, *restrict sb = f->sb;
  const uint64_t *restrict y = f->y;
  const uint32_t *restrict cnt = f->cnt;
  const size_t m = f->tm;
  size_t z = 0, q = 0;
  for (size_t u = 0; u < m; u++) {
    const uint32_t p = tp[u];
    const uint64_t x = tb[u];
    const uint64_t yw = y[p >> 6];
    const uint64_t c = (yw >> (p & 63)) & 1;
    const uint32_t r1 = cnt[p >> 6] + (uint32_t)__builtin_popcountll(yw & (((uint64_t)1 << (p & 63)) - 1));
    const size_t keep = ((x >> t) >> 1) != 0;
    sp[q] = (uint32_t)n0 + r1, sb[q] = x;
    tp[z] = p - r1, tb[z] = x;
    q += keep & c;
    z += keep & (c ^ 1);
  }
  memcpy(tp + z, sp, q * sizeof *tp);
  memcpy(tb + z, sb, q * sizeof *tb);
  f->tm = z + q;
}

/* Sparse-column mask of a window from its per-column ones n1[0..nc): columns
 * with 0 < n1 <= n / FP2_TAU_DIV, fewest ones first, while the sum of their
 * ones (an upper bound of the tracked rows) stays <= n / FP2_TRK_DIV. */
static inline __attribute__((always_inline)) uint64_t fp2_sparse_mask(size_t n, int nc, const uint32_t *n1) {
  const size_t tau = n / FP2_TAU_DIV, budget = n / FP2_TRK_DIV;
  uint8_t ord[64];
  int ns = 0;
  for (int t = 0; t < nc; t++)
    if (n1[t] && n1[t] <= tau) {
      int p = ns++;
      while (p && n1[ord[p - 1]] > n1[t])
        ord[p] = ord[p - 1], p--;
      ord[p] = (uint8_t)t;
    }
  uint64_t smask = 0;
  size_t sum = 0;
  for (int i = 0; i < ns && sum + n1[ord[i]] <= budget; i++) {
    sum += n1[ord[i]];
    smask |= (uint64_t)1 << ord[i];
  }
  return smask;
}

/* DUMP only (tool): the state after a column, copied to p */
static inline void fp2_dump(const fp2_t *f, pbwtad *p) {
  memcpy(p->a, f->xa, f->n * sizeof *p->a);
  memcpy(p->d, f->xd, f->n * sizeof *p->d);
}

/* Match build only: y = the constant column, all 0 (ones == 0) or all 1
 * (bits >= n stay 0; y[nw] is never written, it stays 0) */
static inline void fp2_const_y(fp2_t *f, int ones) {
  const size_t n = f->n, nf = n >> 6;
  memset(f->y, ones ? 0xff : 0, nf * sizeof *f->y);
  if (n & 63)
    f->y[nf] = ones ? ((uint64_t)1 << (n & 63)) - 1 : 0;
}

/* ---- tracked query rows -------------------------------------------------
 * The -q kernels start every column from QB, the bitset of the positions that
 * hold a query row (a[i] >= Mp).  For Q <= n / FP_QTRK_DIV the positions of
 * the Q query rows are found once per block (one scan of the seed's a) and then
 * moved through every column by the column's stable partition, exactly as the
 * tracked rows T of the fill:
 *   constant column: nothing moves
 *   sparse column:   from its carrier positions cp[0..c1)  (zero: p - rank1,
 *                    carrier: n0 + rank1; rank1 by merge or binary search)
 *   dense column:    from y and cnt (ones before each word of y)
 * QB is then nw words cleared plus Q bits set.  Larger Q: the kernel's scan
 * (cheaper there, see the README).  FP_QTRK_DIV = 0 turns tracking off. */
#ifndef FP_QTRK_DIV
#define FP_QTRK_DIV 64
#endif

static inline void qt_frompos(size_t nw, size_t Q, const uint32_t *restrict qp, uint64_t *restrict qb) {
  memset(qb, 0, nw * sizeof *qb);
  for (size_t u = 0; u < Q; u++)
    qb[qp[u] >> 6] |= (uint64_t)1 << (qp[u] & 63);
}

/* the positions (sorted) of the query rows, from a: once per block */
static size_t qt_build(size_t n, pbidx_t Mp, const pbidx_t *restrict a, uint32_t *restrict qp) {
  size_t Q = 0;
  for (size_t i = 0; i < n; i++) {
    qp[Q] = (uint32_t)i;
    Q += a[i] >= Mp;
  }
  return Q;
}

/* sparse column: carriers cp[0..c1) sorted, n0 = n - c1 */
static void qt_move_sparse(size_t Q, uint32_t *restrict qp, uint32_t *restrict tmp, size_t c1, const uint32_t *restrict cp, size_t n0) {
  size_t z = 0, o = 0, r1 = 0;
  if (Q * 8 < c1) { /* few query rows: binary search each */
    for (size_t u = 0; u < Q; u++) {
      const uint32_t p = qp[u];
      size_t lo = r1, hi = c1;
      while (lo < hi) {
        const size_t mid = (lo + hi) >> 1;
        if (cp[mid] < p)
          lo = mid + 1;
        else
          hi = mid;
      }
      r1 = lo;
      if (r1 < c1 && cp[r1] == p)
        tmp[o++] = (uint32_t)(n0 + r1);
      else
        qp[z++] = p - (uint32_t)r1;
    }
  } else {
    for (size_t u = 0; u < Q; u++) {
      const uint32_t p = qp[u];
      while (r1 < c1 && cp[r1] < p)
        r1++;
      if (r1 < c1 && cp[r1] == p)
        tmp[o++] = (uint32_t)(n0 + r1);
      else
        qp[z++] = p - (uint32_t)r1;
    }
  }
  memcpy(qp + z, tmp, o * sizeof *qp);
}

/* dense column: y and cnt */
static void qt_move_dense(size_t Q, uint32_t *restrict qp, uint32_t *restrict tmp, const uint64_t *restrict y, const uint32_t *restrict cnt, size_t n0) {
  size_t z = 0, o = 0;
  for (size_t u = 0; u < Q; u++) {
    const uint32_t p = qp[u];
    const uint64_t yw = y[p >> 6];
    const uint32_t c = (uint32_t)((yw >> (p & 63)) & 1);
    const uint32_t r1 = cnt[p >> 6] + (uint32_t)__builtin_popcountll(yw & (((uint64_t)1 << (p & 63)) - 1));
    tmp[o] = (uint32_t)n0 + r1;
    qp[z] = p - r1;
    o += c;
    z += c ^ 1;
  }
  memcpy(qp + z, tmp, o * sizeof *qp);
}

/* FILLPAR_CHECK: the tracked QB must equal the scan of a (bit i = a[i] >= Mp) */
#ifdef FILLPAR_CHECK
#define QT_CHECK(k)                                                            \
  do {                                                                         \
    for (size_t i_ = 0; i_ < n; i_++)                                          \
      if (((f->qb[i_ >> 6] >> (i_ & 63)) & 1) != (uint64_t)(f->xa[i_] >= f->qMp)) { \
        fprintf(stderr, "FILLPAR_CHECK: column %u: tracked query bitset != scan at %zu\n", \
                (unsigned)((k) - 1), i_);                                      \
        exit(EXIT_FAILURE);                                                    \
      }                                                                        \
  } while (0)
#else
#define QT_CHECK(k) ((void)0)
#endif

/* Turn tracking on for this thread's fill when Q = n - Mp <= n / FP_QTRK_DIV */
static void fp2_qt_init(fp2_t *f, pbidx_t Mp) {
  const size_t n = f->n, Q = n - (size_t)Mp;
  if (!FP_QTRK_DIV || Q * (size_t)(FP_QTRK_DIV + 0) > n)
    return;
  f->qMp = Mp;
  f->qtrk = 1;
  f->qp = XMALLOC((Q + 1) * sizeof *f->qp, "the tracked query rows");
  f->qtmp = XMALLOC((Q + 1) * sizeof *f->qtmp, "the tracked query rows");
  f->qb = XCALLOC(f->nw + 1, sizeof *f->qb, "the tracked query rows");
}

/* The match kernel of column k - 1 on the state before it (X, y), records to
 * block slot b.  kern == NULL (the plain scan): nothing, and the
 * compiler drops it (fp2_fill_body is inlined with a constant NULL). */
#define FP2_KERNEL(k)                                                          \
  do {                                                                         \
    if (kern) {                                                                \
      FPP_K_BEGIN;                                                             \
      if (qQ) { /* QB from the tracked positions (x->nw words) */             \
        qt_frompos(x->nw, qQ, f->qp, f->qb);                                   \
        QT_CHECK(k);                                                           \
        x->qbt = f->qb;                                                        \
      }                                                                        \
      kern(ctx, x, &b->s, n, (uint32_t)((k) - 1), 0, f->xa, f->xd, f->y);      \
      x->qbt = NULL;                                                           \
      FPP_K_END;                                                               \
      b->cend[t] = b->s.n;                                                     \
    }                                                                          \
  } while (0)

/* Fill block k0 (columns 64 k0 .. 64 k0 + nc - 1 = window words w, per-column
 * ones n1[]) from its seed; the state after the last column is left in
 * f->xa / f->xd (the pointers may have been swapped with f->sa / f->sd).
 * dump != NULL (DUMP): the state after column t is copied to dump[t] (one
 * predictable branch per column).
 * Match modes (kern != NULL): before the step of column t the kernel
 * scans the state before it, (f->xa, f->xd, f->y), k = 64 k0 + t, records to
 * b->s, and b->cend[t] = b->s.n after it; b->k0 / b->nc are set.  A constant
 * column still calls the kernel, with y made constant by fp2_const_y; the plain scan
 * (kern == NULL) does not touch y there. */
static inline __attribute__((always_inline)) void
fp2_fill_body(fp2_t *f, size_t k0, int nc, const uint64_t *restrict w, const uint32_t *n1,
              const pbidx_t *seed_a, const pbidx_t *seed_d, pbwtad **dump, const mctx_t *ctx,
              match_kernel_P kern, mscratch_t *x, mbslot_t *b) {
  const size_t n = f->n, nw = f->nw;
  if (kern) {
    b->k0 = (uint32_t)(64 * k0); /* first column, the kernel's k */
    b->nc = (uint32_t)nc;
  }
  memcpy(f->xa, seed_a, n * sizeof *f->xa);
  memcpy(f->xd, seed_d, n * sizeof *f->xd);
  uint64_t smask = fp2_sparse_mask(n, nc, n1);
  f->tm = 0;
  if (smask && !fp2_trk_build(f, w, smask, f->xa))
    smask = 0; /* cannot happen: the mask's budget bounds the tracked rows */
  /* the query rows' positions, once per block (match build, -q only) */
  const size_t qQ = (kern && f->qtrk) ? qt_build(n, f->qMp, f->xa, f->qp) : 0;
  for (int t = 0; t < nc; t++) {
    const pbidx_t k = (pbidx_t)(64 * k0 + (size_t)t + 1);
    const size_t c1 = n1[t], n0 = n - c1;
    f->ncol++;
    if (c1 == 0 || c1 == n) { /* a constant column: the order does not change */
      if (kern) { /* y is all 0 / all 1 (fp2_trk_build used y as scratch) */
        fp2_const_y(f, c1 != 0);
        FP2_KERNEL(k);
      }
      f->xd[0] = k;
      f->noop++;
      if (dump)
        fp2_dump(f, dump[t]);
      continue; /* T: positions unchanged (c1 == 0: p - 0; c1 == n: n0 + rank1 = p) */
    }
    if ((smask >> t) & 1) {
      memset(f->y, 0, nw * sizeof *f->y);
      f->trk_sum += f->tm;
      fp2_trk_sparse(f, (unsigned)t, n0);
      f->nsparse++;
    } else {
      fp2_colbits(n, (unsigned)t, w, f->col);
      fp2_gather(n, f->col, f->xa, f->y);
      if (f->tm | qQ) {
        uint32_t s = 0;
        for (size_t j = 0; j < nw; j++) {
          f->cnt[j] = s;
          s += (uint32_t)__builtin_popcountll(f->y[j]);
        }
        if (f->tm) {
          f->trk_sum += f->tm;
          fp2_trk_dense(f, (unsigned)t, n0);
        }
      }
    }
    /* the kernel of column k - 1 here: the state before column t, and y */
    FP2_KERNEL(k);
    if (qQ) { /* move the query rows' positions (after the kernel's QB) */
      if ((smask >> t) & 1)
        qt_move_sparse(qQ, f->qp, f->qtmp, c1, f->cp, n0);
      else
        qt_move_dense(qQ, f->qp, f->qtmp, f->y, f->cnt, n0);
    }
    if ((smask >> t) & 1) { /* sparse columns have c1 <= n / FP2_TAU_DIV <= n / 2 */
      fp2_step_sparse(n, k, c1, f->cp, f->xa, f->xd, f->sa, f->sd);
    } else if (2 * c1 <= n) {
      fp2_step_inplace(n, k, f->y, f->xa, f->xd, f->sa, f->sd);
    } else {
      fp2_step_oop(n, k, c1, f->y, f->xa, f->xd, f->sa, f->sd);
      pbidx_t *sw;
      sw = f->xa, f->xa = f->sa, f->sa = sw;
      sw = f->xd, f->xd = f->sd, f->sd = sw;
    }
    if (dump)
      fp2_dump(f, dump[t]);
  }
}

/* The plain scan's block: no kernel */
static void __attribute__((noinline))
fp2_fill_block(fp2_t *f, size_t k0, int nc, const uint64_t *restrict w, const uint32_t *n1,
               const pbidx_t *seed_a, const pbidx_t *seed_d, pbwtad **dump) {
  fp2_fill_body(f, k0, nc, w, n1, seed_a, seed_d, dump, NULL, NULL, NULL, NULL);
}

/* The match modes' block: kern (a _P_ybits kernel) on every column,
 * records to block slot b, per-thread kernel scratch x */
static void __attribute__((noinline))
fp2_fill_block_match(fp2_t *f, size_t k0, int nc, const uint64_t *restrict w, const uint32_t *n1,
                     const pbidx_t *seed_a, const pbidx_t *seed_d, pbwtad **dump,
                     const mctx_t *ctx, match_kernel_P kern, mscratch_t *x, mbslot_t *b) {
  fp2_fill_body(f, k0, nc, w, n1, seed_a, seed_d, dump, ctx, kern, x, b);
}
#undef FP2_KERNEL

/* ---- fillpar: the fused chain step --------------------------------------
 *
 * The seed IS the chain state, in start form.
 *   seed[k+1] = fpc_step(seed[k], window k)
 * With s = start-form d (s = K - LCP, K = columns done), for neighbours x, y
 * in the new order:
 *   keys differ:  s_new = Knew - clz(key_x ^ key_y)
 *   keys equal:   s_new = max(s_prev over (pos_prev(x), pos_prev(y)])
 *                 (LCP_new = 64 + min LCP_prev  <=>  start_new = max start_prev)
 *   first row:    s_new = Knew
 * Rows with equal keys keep their previous relative order (stable sort), so
 * "the previous row with my key" is known in the hash pass, which already
 * walks the previous order: e[j] = max(s_prev(last[id], j]), and just
 * s_prev[j] when row j-1 has the same key (the common case).  The scatter
 * moves (a, e) together; the first row of every key run then gets the clz
 * value from the sorted distinct keys.  No reverse arrays, no gathers in a
 * divergence pass, no conversion pass, no k == 0 special case (seed 0 is the
 * identity with s = 0, and the formula gives divc0's values).
 * Range maxima longer than FPC_SCAN use a lazily built block-max sparse table
 * (O(1) table lookups + < 2 blocks scanned), which bounds the worst case that
 * recover_div leaves quadratic.
 * More than n / RSX_FALLBACK_DIV distinct keys: fpc_step_fallback (radix sort,
 * then the divergence from previous-order positions), as rare as rsx_sort's.
 *
 * The previous seed is read only (the fill of block k and FILLPAR_CHECK read
 * it concurrently); the output seed aliases nothing.  Scratch: fpc_t (e, last,
 * the fallback's rev / aux, the range-max table) plus the thread's rsx_ctx
 * (hash table, ids, distinct keys), so a chain runs on one thread at a time. */
#ifndef FPC_SCAN
#define FPC_SCAN 64 /* ranges up to this length are scanned directly */
#endif
#ifndef FPC_BLG
#define FPC_BLG 5 /* log2 of the block size of the sparse table */
#endif
#define FPC_BSZ ((size_t)1 << FPC_BLG)
typedef struct {
  const pbidx_t *s; /* the array the table was built for (NULL: not built) */
  size_t nb;        /* full FPC_BSZ-element blocks */
  unsigned nlv;
  pbidx_t *st;      /* st[lv * nb + i] = max of blocks [i, i + 2^lv) */
  size_t cap;
  uint64_t nq, nscan, nlong, maxlen; /* statistics */
} fpc_rmq_t;

static inline pbidx_t fpc_scanmax(const pbidx_t *restrict s, size_t l, size_t r) {
  pbidx_t m = 0;
  for (size_t i = l; i <= r; i++)
    m = s[i] > m ? s[i] : m;
  return m;
}

static void __attribute__((noinline)) fpc_rmq_build(fpc_rmq_t *q, const pbidx_t *s, size_t n) {
  const size_t nb = n >> FPC_BLG;
  unsigned nlv = 1;
  while (((size_t)1 << nlv) <= nb)
    nlv++;
  if (q->cap < nb * nlv) {
    q->st = XREALLOC(q->st, nb * nlv * sizeof *q->st, "the chain's range-max table");
    q->cap = nb * nlv;
  }
  for (size_t b = 0; b < nb; b++)
    q->st[b] = fpc_scanmax(s, b << FPC_BLG, (b << FPC_BLG) + FPC_BSZ - 1);
  for (unsigned lv = 1; lv < nlv; lv++) {
    const size_t h = (size_t)1 << (lv - 1);
    const pbidx_t *restrict p = q->st + (lv - 1) * nb;
    pbidx_t *restrict o = q->st + lv * nb;
    for (size_t i = 0; i + 2 * h <= nb; i++)
      o[i] = p[i] > p[i + h] ? p[i] : p[i + h];
  }
  q->s = s;
  q->nb = nb;
  q->nlv = nlv;
}

/* max of s[l..r], l <= r */
static inline pbidx_t fpc_rmax(fpc_rmq_t *q, const pbidx_t *restrict s, size_t n, size_t l, size_t r) {
  const size_t len = r - l + 1;
  q->nq++;
  q->maxlen = len > q->maxlen ? len : q->maxlen;
  if (__builtin_expect(len <= FPC_SCAN, 1)) {
    q->nscan += len;
    return fpc_scanmax(s, l, r);
  }
  q->nlong++;
  if (q->s != s)
    fpc_rmq_build(q, s, n);
  const size_t bl = (l + FPC_BSZ - 1) >> FPC_BLG, br = (r + 1) >> FPC_BLG; /* full blocks [bl, br) */
  if (bl >= br) {
    q->nscan += len;
    return fpc_scanmax(s, l, r);
  }
  pbidx_t m = 0;
  if (l < (bl << FPC_BLG))
    m = fpc_scanmax(s, l, (bl << FPC_BLG) - 1);
  if ((br << FPC_BLG) <= r) {
    const pbidx_t t = fpc_scanmax(s, br << FPC_BLG, r);
    m = t > m ? t : m;
  }
  const unsigned lv = 63u - (unsigned)__builtin_clzll((unsigned long long)(br - bl));
  const pbidx_t *restrict p = q->st + lv * q->nb;
  const pbidx_t u = p[bl], v = p[br - ((size_t)1 << lv)];
  m = u > m ? u : m;
  m = v > m ? v : m;
  q->nscan += 2 * FPC_BSZ;
  return m;
}

typedef struct {
  pbidx_t *e;     /* e[j]: start of row pa[j] vs the previous row with its key */
  uint32_t *last; /* last[id]: last previous-order position with that key */
  pbidx_t *rev;   /* fallback only: previous-order position of every row */
  pbidx_t *aux;   /* fallback only: radix scratch */
  size_t cap;
  fpc_rmq_t rq;
  uint64_t nfallback;
} fpc_t;

static void fpc_reserve(fpc_t *f, size_t n) {
  if (f->cap >= n)
    return;
  f->e = XREALLOC(f->e, n * sizeof *f->e, "the chain");
  f->last = XREALLOC(f->last, n * sizeof *f->last, "the chain");
  f->rev = XREALLOC(f->rev, n * sizeof *f->rev, "the chain");
  f->aux = XREALLOC(f->aux, n * sizeof *f->aux, "the chain");
  f->cap = n;
}

static void fpc_free(fpc_t *f) {
  FREE(f->e);
  FREE(f->last);
  FREE(f->rev);
  FREE(f->aux);
  FREE(f->rq.st);
  memset(f, 0, sizeof *f);
}

/* Fallback (more than n / RSX_FALLBACK_DIV distinct keys: never on real data):
 * radix sort, then the divergence from previous-order positions. */
static void __attribute__((noinline))
fpc_step_fallback(fpc_t *f, size_t n, const uint64_t *restrict c, pbidx_t Knew,
                  const pbidx_t *restrict pa, const pbidx_t *restrict ps,
                  pbidx_t *restrict oa, pbidx_t *restrict os) {
  f->nfallback++;
  rsx_radix11(n, c, (pbidx_t *)pa, oa, f->aux); /* src is read only */
  pbidx_t *restrict rev = f->rev;
  for (size_t j = 0; j < n; j++)
    rev[pa[j]] = (pbidx_t)j;
  os[0] = Knew;
  for (size_t i = 1; i < n; i++) {
    const uint64_t x = c[oa[i]] ^ c[oa[i - 1]];
    os[i] = x ? Knew - (pbidx_t)__builtin_clzll(x)
              : fpc_rmax(&f->rq, ps, n, (size_t)rev[oa[i - 1]] + 1, rev[oa[i]]);
  }
}

/* seed (oa, os) after the window c from the seed (pa, ps) before it.
 * Knew = columns done after this window = 64 (k + 1).  pa/ps are read only
 * (the fill of block k reads them concurrently); oa/os alias nothing. */
static void __attribute__((noinline))
fpc_step(fpc_t *f, size_t n, const uint64_t *restrict c, pbidx_t Knew,
         const pbidx_t *restrict pa, const pbidx_t *restrict ps,
         pbidx_t *restrict oa, pbidx_t *restrict os) {
  if (n < 2) {
    if (n)
      oa[0] = pa[0], os[0] = Knew;
    return;
  }
  fpc_reserve(f, n);
  rsx_reserve(n);
  f->rq.s = NULL; /* the table, if any, was for another ps */
  rsx_ctx_t *x = &rsx_ctx;
  if (++x->gen == 0) {
    memset(x->tab, 0, ((size_t)1 << x->tbits) * sizeof *x->tab);
    x->gen = 1;
  }
  const uint32_t gen = x->gen, mmax = (uint32_t)(n / RSX_FALLBACK_DIV);
  const unsigned sh = 64 - x->tbits;
  const uint64_t mask = ((uint64_t)1 << x->tbits) - 1;
  rsx_slot_t *restrict tab = x->tab;
  uint32_t *restrict ids = x->ids;
  uint64_t *restrict dkey = x->dkey;
  uint32_t *restrict dcnt = x->dcnt;
  pbidx_t *restrict e = f->e;
  uint32_t *restrict last = f->last;

  /* 1. hash pass in previous order: ids, counts, e */
  uint32_t m = 0, id = 0;
  uint64_t pk = ~c[pa[0]];
  for (size_t j = 0; j < n; j++) {
    const uint64_t k = c[pa[j]];
    pbidx_t ev = ps[j]; /* same key as row j - 1: the range is (j-1, j] */
    if (k != pk) {
      if (j)
        last[id] = (uint32_t)(j - 1); /* leaving id's run */
      uint64_t h = (k * 0x9E3779B97F4A7C15ULL) >> sh;
      while (tab[h].gen == gen && tab[h].key != k)
        h = (h + 1) & mask;
      if (tab[h].gen != gen) { /* new key: its first row gets the clz value */
        if (m == mmax) {
          fpc_step_fallback(f, n, c, Knew, pa, ps, oa, os);
          return;
        }
        tab[h].gen = gen;
        tab[h].key = k;
        tab[h].id = m;
        dkey[m] = k;
        dcnt[2 * m] = 0;
        dcnt[2 * m + 1] = 0;
        id = m++;
      } else {
        id = tab[h].id;
        ev = fpc_rmax(&f->rq, ps, n, (size_t)last[id] + 1, j);
      }
      pk = k;
    }
    e[j] = ev;
    ids[j] = id;
    dcnt[2 * id + (j & 1)]++;
  }

  /* 2. sort the distinct keys */
  rsx_sortkeys(m);

  /* 3. stable two-ended scatter of (a, e) by key rank */
  uint32_t *restrict lo = x->lo, *restrict hi = x->hi;
  const uint32_t *restrict ord = x->ord;
  uint32_t s = 0;
  for (uint32_t r = 0; r < m; r++) {
    const uint32_t d = ord[r];
    lo[d] = s;
    s += dcnt[2 * d] + dcnt[2 * d + 1];
    hi[d] = s;
  }
  const size_t h2 = n >> 1;
  size_t kk = n - 1;
  for (size_t j = 0; j < h2; j++, kk--) {
    const uint32_t p0 = lo[ids[j]]++, p1 = --hi[ids[kk]];
    oa[p0] = pa[j], os[p0] = e[j];
    oa[p1] = pa[kk], os[p1] = e[kk];
  }
  if (n & 1) {
    const uint32_t p0 = lo[ids[h2]];
    oa[p0] = pa[h2], os[p0] = e[h2];
  }

  /* 4. the first row of every key run: clz against the previous key */
  s = 0;
  os[0] = Knew;
  for (uint32_t r = 1; r < m; r++) {
    s += dcnt[2 * ord[r - 1]] + dcnt[2 * ord[r - 1] + 1];
    os[s] = Knew - (pbidx_t)__builtin_clzll(dkey[ord[r]] ^ dkey[ord[r - 1]]);
  }
}



#ifdef FILLPAR_CHECK
/* the block's last fill state (a, d) must be the chain's seed of the next
 * block (the fill leaves it in the (xa, xd) pair of its fp2_t) */
static void fp_check_ad(size_t n, size_t k, const pbidx_t *a,
                        const pbidx_t *d, const pbwtad *seed) {
  if (memcmp(a, seed->a, n * sizeof *a) || memcmp(d, seed->d, n * sizeof *d)) {
    fprintf(stderr,
            "FILLPAR_CHECK: block %zu: last fill state != chain state\n", k);
    abort();
  }
}
#endif


/* ---- fillpar with matches (-L, -S, -q, -q -L) ----------------------------
 *
 * The kernels need nothing but the state before column k (a, start-form d)
 * and the column, and every fill state is linear's, so column k is scanned
 * exactly as linc_match scans it.  The block fill calls the kernel before each
 * column's step (fp2_fill_block_match) with the _P_ybits instantiation, which
 * reads the column as the fill's positional bitset y: same records, same order
 * as linear.  Nothing else is carried from column to column, so a block that
 * starts from its exact seed emits exactly linear's records for its columns.
 * Output slots, order, and the final step: fp2_drive below. */

/* P_ybits (the block fill's positional y) */
typedef match_kernel_P fp_kern_t;
#define FP_KERN(algo)                                                          \
  ((algo) == MATCH_LONG     ? match_long_P_ybits                               \
   : (algo) == MATCH_SETMAX ? match_setmax_P_ybits                             \
   : (algo) == MATCH_SMEMQ  ? match_smemq_P_ybits                              \
                            : match_longq_P_ybits)


/* ---- fillpar: one driver, the task loop ----------------------------------
 *
 * One driver for the plain scan and the four match modes (-L, -S, -q, -q -L).
 *
 * Roles.  Thread 0 reads: it only frames (iobcf_frame64: 64 records taken out
 * of htslib's reader, the -@ pool inflating behind it).  Thread 1 chains
 * (fpc_step, seed k -> seed k + 1).  Every thread, those two included when
 * they have nothing of their own, takes ordinary tasks, in this order: pack a
 * framed window (iobcf_pack64: decode, bitmap rows, transpose, counts), format
 * a chunk of a big block's text, fill a block (the block fill, the match kernel
 * inside it).  A team of 1 runs the same loop (thread 0 does all of it).
 *
 * Rings.  L windows (words, ones per column, columns) and L + 1 seeds; the
 * framed records have their own ring of LR <= L frames (a
 * frame holds 64 records, about 64 n bytes, so L of them would be the largest
 * buffer of the run).  Counters, all monotone: nframed (windows framed),
 * nread (the packed prefix), nseed (chain steps done: seeds 0..nseed exist),
 * nclaim (blocks claimed), tail (the finished prefix of blocks).  nwin (blocks
 * in all) and nfull (full windows, the ones the chain steps over) are SIZE_MAX
 * until the reader meets the end of the file.
 *   A window f may be framed while f < min(tail, nseed) + L (its slot's
 *   previous block and chain step are done) and f < nread + LR (its frame's
 *   previous window is packed).
 *   A block b may be filled when seed b and window b exist (FILLPAR_CHECK:
 *   seed b + 1 too, which the check reads, except the partial last block).
 * Scheduling: the stream rule (look-ahead L = T + FP_LA windows).
 *
 * Output.  Block b's records go to slot b % L.  -c: the filler counts.  Text,
 * ordered (default): the filler formats a block of at most MSLOT_CHUNK records
 * itself; a bigger one is split and its chunks become tasks for the whole team
 * (the stream form of mbslot_format_pass); the block is done when its last
 * chunk is.  Whoever advances `tail` writes the finished prefix's text in block
 * order (one thread at a time, the others leave their flag), and DUMP's states.
 * -u (unordered): the filler formats its block FP_UCHUNK records at a time into
 * its own buffer and writes each chunk at once, under a lock to the one stream,
 * or with -o to its own file OUT.tNN (no lock); lines stay whole, blocks
 * interleave.  `LC_ALL=C sort -s -t$'\t' -k5,5n` gives
 * back the ordered text.  The final step (k = N)
 * is written last, after the loop: to the stream, or with -u -o to OUT.t00.
 *
 * Final step: the state before column N is the partial last block's last state
 * (copied by its filler) or, if the last window was full, seed nfull. */
#include <stdatomic.h>
#ifndef FP_LA
#define FP_LA 4 /* stream look-ahead: L = T + FP_LA windows */
#endif
#ifndef FP_UCHUNK
#define FP_UCHUNK 16384 /* -u: records formatted and written at a time */
#endif

enum { FD_FRAME, FD_PACK, FD_CHAIN, FD_FILL, FD_FMT, FD_WRITE, FD_INFL, FD_IDLE, FD_NCAT };

typedef struct {
  fp2_t f;
  int tid;
  mscratch_t x;
  char *ubuf; /* -u: this thread's chunk buffer */
  FILE *uout; /* -u -o: this thread's file */
#ifdef FP_PROF
  double cpu[FD_NCAT], wall[FD_NCAT], cpu_all;
#endif
} fd_thr_t;

typedef struct {
  void *fin;
  size_t n, L, LR;
  int T, unord;
  mctx_t *ctx;      /* NULL: the plain scan */
  fp_kern_t kern;   /* NULL: the plain scan */
  uint64_t **w;     /* ring of L windows */
  uint32_t (*n1)[64];
  int *nc;          /* columns of the window in each slot */
  iobcf_frame_t **frm; /* ring of LR frames */
  pbwtad **seed;    /* ring of L + 1 seeds: seed k = the state before window k */
  mbslot_t *slot;   /* match modes: block b's records in slot b % L */
  pbwtad ***dump;   /* DUMP: block b's states in dump[b % L] */
  pbwtad *fstate;   /* the partial last block's last state */
  _Atomic size_t nframed, nread, npack, nseed, nclaim, tail, nwin, nfull, nfmt;
  _Atomic unsigned char *packed, *done;
  _Atomic uint64_t *ckq;  /* (b + 1) << 32 | next chunk of block b's text */
  _Atomic uint32_t *ckleft; /* chunks of the slot's block not yet formatted */
  _Atomic uint32_t *cknck;  /* the slot's chunk count, as published (scanners never read s.nck) */
  omp_lock_t lk, olk, wlk;
  iobcf_raw_t *raw; /* the team inflates the panel (NULL: htslib reads it) */
  int eof; /* reader only */
} fd_t;

#ifdef FP_PROF
static double fd_tcpu(void) {
  struct timespec t;
  clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
  return (double)t.tv_sec * 1e3 + 1e-6 * (double)t.tv_nsec;
}
#define FD_TIMED(th, cat, stmt)                                                \
  do {                                                                         \
    const double w0_ = fpp_now(), c0_ = fd_tcpu();                             \
    stmt;                                                                      \
    (th)->cpu[cat] += fd_tcpu() - c0_;                                         \
    (th)->wall[cat] += fpp_now() - w0_;                                        \
  } while (0)
#else
#define FD_TIMED(th, cat, stmt)                                                \
  do {                                                                         \
    stmt;                                                                      \
  } while (0)
#endif

static inline size_t fd_min(size_t a, size_t b) { return a < b ? a : b; }

/* windows [0, lim) may be framed now */
static inline size_t fd_frame_lim(fd_t *p) {
  const size_t r = atomic_load(&p->nread) + p->LR; /* the frame's last window is packed */
  /* the slot of window f held window f - L: its block and its chain step must be done */
  return fd_min(fd_min(atomic_load(&p->tail), atomic_load(&p->nseed)) + p->L, r);
}
/* blocks [0, lim) may be filled now */
static inline size_t fd_fill_lim(fd_t *p) {
  const size_t s = atomic_load(&p->nseed), r = atomic_load(&p->nread);
#ifdef FILLPAR_CHECK /* the check also reads seed b + 1 (not for the partial last block) */
  return fd_min(s + (s == atomic_load(&p->nfull)), r);
#else
  return fd_min(s + 1, r);
#endif
}
/* window f is framed with m records (m < W: the end of the file) */
static void fd_framed(fd_t *p, size_t f, int m) {
  if (m > 0) {
    pbidx_guard(W * f + (size_t)m); /* largest kernel k of the block */
    p->nc[f % p->L] = m;
  }
  if (m < W) { /* the end of the file: nfull before nframed (the chain must not step a partial window) */
    p->eof = 1;
    atomic_store(&p->nfull, f);
    if (m > 0)
      atomic_store(&p->nframed, f + 1);
    atomic_store(&p->nwin, f + (m > 0));
  } else {
    atomic_store(&p->nframed, f + 1);
  }
}

/* the reader: frame the next window, if its slots are free */
static int fd_read(fd_t *p, fd_thr_t *th) {
  (void)th;
  if (p->eof)
    return 0;
  const size_t f = atomic_load(&p->nframed);
  if (f >= fd_frame_lim(p))
    return 0;
  int m;
#ifdef FP_PROF
  const double t0 = fpp_now();
#endif
  FD_TIMED(th, FD_FRAME, m = iobcf_frame64(p->fin, p->frm[f % p->LR]));
#ifdef FP_PROF
  fpp_rd(f, fpp_now() - t0);
#endif
  fd_framed(p, f, m);
  return 1;
}

/* The reader when the team inflates:
 * frame every window whose records are inflated and whose slots are free,
 * then discover up to 64 BGZF blocks (inflate tasks for the team); if neither
 * happened and one window does not fit in the ring, grow it */
static int fd_read_raw(fd_t *p, fd_thr_t *th) {
  if (p->eof)
    return 0;
  iobcf_raw_t *rw = p->raw;
  int did = 0;
#ifdef FP_PROF
  const double w0 = fpp_now(), c0 = fd_tcpu();
#endif
  /* the ring is needed from the oldest window not yet packed on */
  const size_t r0 = atomic_load(&p->nread);
  iobcf_raw_setlow(rw, r0 < atomic_load(&p->nframed) ? p->frm[r0 % p->LR] : NULL);
  int stuck = 0;
  for (;;) {
    const size_t f = atomic_load(&p->nframed);
    if (f >= fd_frame_lim(p))
      break;
#ifdef FP_PROF
    const double t0 = fpp_now();
#endif
    const int m = iobcf_raw_frame64(rw, p->frm[f % p->LR]);
    if (m < 0) {
      stuck = 1; /* window f waits for a stream's records (`want` is fresh) */
      break;
    }
#ifdef FP_PROF
    fpp_rd(f, fpp_now() - t0); /* the call that completed window f (it also sizes fpp's window table) */
#endif
    fd_framed(p, f, m);
    did = 1;
    if (p->eof)
      break;
  }
  if (!p->eof) {
    if (iobcf_raw_discover(rw))
      did = 1;
    if (!did) {
      const size_t f = atomic_load(&p->nframed);
      if (stuck && atomic_load(&p->nread) == f && f < fd_frame_lim(p)) {
        /* Grow only when the framer stopped on a missing record
         * in this call (`stuck`: then iobcf_raw_grow's `want` is that stream;
         * a loop that stopped at the frame limit left it stale, and the other
         * stream's full ring of read-ahead was doubled).  Every framed window
         * is packed, so the ring is needed
         * from the window being framed on only.  The low mark set above may be
         * stale (packs finished while this call framed): refresh it and try
         * again before growing.  Without this the rings would double when they
         * are not full (150k panel, -q Q = 50000, -t 24: 512 MB -> 2 GB and
         * 256 MB -> 1 GB). */
        iobcf_raw_setlow(rw, NULL);
        did = iobcf_raw_discover(rw);
        if (!did)
          did = iobcf_raw_grow(rw, 1);
      }
    }
  }
#ifdef FP_PROF
  th->cpu[FD_FRAME] += fd_tcpu() - c0;
  th->wall[FD_FRAME] += fpp_now() - w0;
#else
  (void)th;
#endif
  return did;
}

/* the chain: seed k + 1 from seed k and the packed full window k */
static int fd_chain(fd_t *p, fd_thr_t *th, fpc_t *fc) {
  (void)th;
  const size_t k = atomic_load(&p->nseed);
  if (k >= atomic_load(&p->nread) || k >= atomic_load(&p->nfull))
    return 0;
  const size_t L1 = p->L + 1;
  const pbwtad *s0 = p->seed[k % L1];
  pbwtad *s1 = p->seed[(k + 1) % L1];
#ifdef FP_PROF
  const double t0 = fpp_now();
#endif
  FD_TIMED(th, FD_CHAIN, fpc_step(fc, p->n, p->w[k % p->L], (pbidx_t)(W * (k + 1)), s0->a, s0->d, s1->a, s1->d));
#ifdef FP_PROF
  fpp_ch(k, fpp_now() - t0);
#endif
  atomic_store(&p->nseed, k + 1);
  return 1;
}

/* block b is finished: advance tail over the finished prefix; the thread that
 * does it writes the prefix's text (ordered) and DUMP's states, in block order.
 * One thread at a time; the others leave their flag (re-checked after the unlock). */
static void fd_done(fd_t *p, fd_thr_t *th, size_t b) {
  (void)th;
  const size_t L = p->L;
  atomic_store(&p->done[b % L], 1);
  for (;;) {
    if (!omp_test_lock(&p->olk))
      break;
    size_t t = atomic_load(&p->tail);
    while (t < atomic_load(&p->nwin) && atomic_load(&p->done[t % L])) {
      const size_t sl = t % L;
#ifdef DBDUMP
      if (p->dump) {
        const size_t nrow = p->n; /* PDUMP's */
        for (int c = 0; c < p->nc[sl]; c++)
          PDUMP(W * t + (size_t)c, p->dump[sl][c]);
      }
#endif
      if (p->kern && !p->unord)
        FD_TIMED(th, FD_WRITE, mbslot_flush(p->ctx, &p->slot[sl], 1)); /* -c: only the reset */
      atomic_store(&p->done[sl], 0);
      atomic_store(&p->tail, ++t);
    }
    omp_unset_lock(&p->olk);
    if (!(t < atomic_load(&p->nwin) && atomic_load(&p->done[t % L])))
      break;
  }
}

static void fd_put(FILE *out, const char *b, size_t len) {
  if (len && fwrite(b, 1, len, out) != len) {
    fprintf(stderr, "fp-pbwt: write error: %s\n", strerror(errno));
    exit(EXIT_FAILURE);
  }
}

/* -u: block slot bs's text, FP_UCHUNK records at a time, written at once */
static void fd_unord(fd_t *p, fd_thr_t *th, mbslot_t *bs) {
  const size_t nr = bs->s.n;
  for (size_t r = 0; r < nr; r += FP_UCHUNK) {
    const size_t m = fd_min(FP_UCHUNK, nr - r);
    size_t len;
    FD_TIMED(th, FD_FMT, len = mbslot_format_range(th->ubuf, bs, r, m));
    if (th->uout) {
      FD_TIMED(th, FD_WRITE, fd_put(th->uout, th->ubuf, len));
    } else {
      FD_TIMED(th, FD_WRITE, omp_set_lock(&p->wlk); fd_put(p->ctx->out, th->ubuf, len); omp_unset_lock(&p->wlk));
    }
  }
  bs->s.n = 0;
  bs->s.txtlen = 0;
  bs->s.nck = 0;
  bs->nc = 0;
}

/* one chunk of a split block's text (ordered), if any is pending */
static int fd_fmt_task(fd_t *p, fd_thr_t *th) {
  if (!atomic_load(&p->nfmt))
    return 0;
  const size_t L = p->L, t1 = atomic_load(&p->nclaim);
  for (size_t b = atomic_load(&p->tail); b < t1; b++) {
    const size_t sl = b % L;
    uint64_t v = atomic_load(&p->ckq[sl]);
    if ((v >> 32) != (uint64_t)b + 1) /* not block b's (yet), or none */
      continue;
    mbslot_t *bs = &p->slot[sl];
    const uint32_t nck = atomic_load(&p->cknck[sl]); /* block b's: set before its tag */
    while ((v >> 32) == (uint64_t)b + 1 && (uint32_t)v < nck) {
      if (!atomic_compare_exchange_weak(&p->ckq[sl], &v, v + 1))
        continue;
      FD_TIMED(th, FD_FMT, mbslot_format_chunk(bs, (uint32_t)v));
      if (atomic_fetch_sub(&p->ckleft[sl], 1) == 1) { /* the block's last chunk */
        atomic_store(&p->ckq[sl], 0); /* no stale scanner can claim from this slot now */
        atomic_fetch_sub(&p->nfmt, 1);
        fd_done(p, th, b);
      }
      return 1;
    }
  }
  return 0;
}

/* one pack, format, fill or inflate task, if any is ready */
static int fd_task(fd_t *p, fd_thr_t *th) {
  const size_t L = p->L, n = p->n;
  size_t k = atomic_load(&p->npack);
  while (k < atomic_load(&p->nframed))
    if (atomic_compare_exchange_weak(&p->npack, &k, k + 1)) {
      if (p->raw)
        FD_TIMED(th, FD_PACK, iobcf_raw_pack64(p->raw, p->frm[k % p->LR], n, p->w[k % L], p->n1[k % L]));
      else
        FD_TIMED(th, FD_PACK, iobcf_pack64(p->fin, p->frm[k % p->LR], n, p->w[k % L], p->n1[k % L]));
      atomic_store(&p->packed[k % L], 1);
      omp_set_lock(&p->lk);
      size_t r = atomic_load(&p->nread);
      while (r < atomic_load(&p->nframed) && atomic_load(&p->packed[r % L])) {
        atomic_store(&p->packed[r % L], 0);
        atomic_store(&p->nread, ++r);
      }
      omp_unset_lock(&p->lk);
      return 1;
    }
  if (fd_fmt_task(p, th))
    return 1;
  size_t b = atomic_load(&p->nclaim);
  while (b < fd_fill_lim(p))
    if (atomic_compare_exchange_weak(&p->nclaim, &b, b + 1)) {
      const size_t sl = b % L, L1 = L + 1;
      const int nc = p->nc[sl];
      const pbwtad *sd = p->seed[b % L1];
      mbslot_t *bs = p->kern ? &p->slot[sl] : NULL;
      pbwtad **dmp = p->dump ? p->dump[sl] : NULL;
      FP_CHECK_N1(n, nc, p->w[sl], p->n1[sl], 0, b);
#ifdef FP_PROF
      const double t0 = fpp_now();
#endif
      if (p->kern)
        FD_TIMED(th, FD_FILL, fp2_fill_block_match(&th->f, b, nc, p->w[sl], p->n1[sl], sd->a, sd->d, dmp, p->ctx, p->kern, &th->x, bs));
      else
        FD_TIMED(th, FD_FILL, fp2_fill_block(&th->f, b, nc, p->w[sl], p->n1[sl], sd->a, sd->d, dmp));
#ifdef FP_PROF
      fpp_blk(b, fpp_now() - t0);
#endif
      if (nc < W) { /* the partial last block: the state before column N */
        memcpy(p->fstate->a, th->f.xa, n * sizeof *th->f.xa);
        memcpy(p->fstate->d, th->f.xd, n * sizeof *th->f.xd);
      }
#ifdef FILLPAR_CHECK
      else
        fp_check_ad(n, b, th->f.xa, th->f.xd, p->seed[(b + 1) % L1]);
#endif
      if (bs) {
        if (p->unord && !p->ctx->count_only) {
          fd_unord(p, th, bs);
        } else {
          FD_TIMED(th, FD_FMT, mbslot_finish_split(p->ctx, &th->x, bs)); /* count, format, or split */
          if (bs->s.nck) { /* split: its chunks are tasks; done by the last one */
            atomic_store(&p->ckleft[sl], bs->s.nck);
            atomic_store(&p->cknck[sl], bs->s.nck);
            atomic_fetch_add(&p->nfmt, 1);
            atomic_store(&p->ckq[sl], ((uint64_t)b + 1) << 32);
            return 1;
          }
        }
      }
      fd_done(p, th, b);
      return 1;
    }
  if (p->raw) { /* inflate a BGZF block */
#ifdef FP_PROF
    const double w0 = fpp_now(), c0 = fd_tcpu();
    if (!iobcf_raw_task(p->raw, th->tid))
      return 0;
    th->cpu[FD_INFL] += fd_tcpu() - c0;
    th->wall[FD_INFL] += fpp_now() - w0;
    return 1;
#else
    return iobcf_raw_task(p->raw, th->tid);
#endif
  }
  return 0;
}

#ifdef FP_PROF
static double fd_pcpu(void) { /* process CPU, ms (the -@ pool included) */
  struct timespec t;
  clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
  return (double)t.tv_sec * 1e3 + 1e-6 * (double)t.tv_nsec;
}
static void fd_summary(const fd_t *p, const fd_thr_t *ths, double wall, double pcpu) {
  const size_t nwin = atomic_load(&p->nwin);
  double cpu[FD_NCAT] = {0}, wl[FD_NCAT] = {0};
  for (int t = 0; t < p->T; t++)
    for (int c = 0; c < FD_NCAT; c++)
      cpu[c] += ths[t].cpu[c], wl[c] += ths[t].wall[c];
  const double q = nwin ? 1.0 / (double)nwin : 0;
  double busy = 0, team = 0;
  for (int t = 0; t < p->T; t++)
    team += ths[t].cpu_all;
  for (int c = 0; c < FD_NCAT; c++)
    if (c != FD_IDLE)
      busy += wl[c];
  const double idle = wall > 0 ? 100.0 * (1.0 - busy / (wall * p->T)) : 0;
  double *rd = malloc((fpp.nwin + 1) * sizeof(double)), *ch = malloc((fpp.nwin + 1) * sizeof(double));
  double *fl = malloc((fpp.nblk + 1) * sizeof(double)), *kl = malloc((fpp.nblk + 1) * sizeof(double));
  size_t nr = 0, nch = 0, nf = 0;
  for (size_t k = 0; k < fpp.nwin; k++) {
    if (fpp.rd[k] > 0)
      rd[nr++] = fpp.rd[k];
    if (fpp.ch[k] > 0)
      ch[nch++] = fpp.ch[k];
  }
  for (size_t k = 0; k < fpp.nblk; k++)
    if (fpp.fill[k] > 0)
      kl[nf] = fpp.kn[k], fl[nf++] = fpp.fill[k];
  const double rd50 = fpp_q(rd, nr, .5), rd90 = fpp_q(rd, nr, .9), ch50 = fpp_q(ch, nch, .5), ch90 = fpp_q(ch, nch, .9);
  const double fl50 = fpp_q(fl, nf, .5), fl90 = fpp_q(fl, nf, .9), kn50 = fpp_q(kl, nf, .5), kn90 = fpp_q(kl, nf, .9);
  fprintf(stderr,
          "[fpprof] driver %s T=%d L=%zu LR=%zu%s reader %s windows=%zu wall %.1f ms = %.3f ms per window; team idle %.0f%%\n"
          "[fpprof] cpu ms per window: frame %.3f pack %.3f chain %.3f fill(+kernel) %.3f format %.3f write %.3f inflate %.3f;"
          " reader wall per window %.3f\n"
          "[fpprof] per window: frame p50 %.2f p90 %.2f ms; chain p50 %.2f p90 %.2f ms; per block: fill p50 %.2f p90 %.2f ms,"
          " kernel p50 %.2f p90 %.2f ms\n",
          "stream", p->T, p->L, p->LR, "", !p->raw ? "htslib" : iobcf_raw_streams(p->raw) == 2 ? "team-inflate(panel+query)" : "team-inflate",
          nwin, wall, wall * q, idle,
          cpu[FD_FRAME] * q, cpu[FD_PACK] * q, cpu[FD_CHAIN] * q, cpu[FD_FILL] * q, cpu[FD_FMT] * q, cpu[FD_WRITE] * q,
          cpu[FD_INFL] * q, ths[0].wall[FD_FRAME] * q, rd50, rd90, ch50, ch90, fl50, fl90, kn50, kn90);
  fprintf(stderr,
          "[fpprof-kv] T=%d rule=%s rd50=%.3f rd90=%.3f ch50=%.3f ch90=%.3f fill50=%.3f fill90=%.3f kern50=%.3f kern90=%.3f"
          " wpw=%.3f idle=%.1f frame=%.3f pack=%.3f chain=%.3f fill=%.3f fmt=%.3f write=%.3f infl=%.3f reader=%s"
          " rdwall=%.3f team_cpu=%.3f proc_cpu=%.3f region=%.1f windows=%zu\n",
          p->T, "stream", rd50, rd90, ch50, ch90, fl50, fl90, kn50, kn90, wall * q, idle,
          cpu[FD_FRAME] * q, cpu[FD_PACK] * q, cpu[FD_CHAIN] * q, cpu[FD_FILL] * q, cpu[FD_FMT] * q, cpu[FD_WRITE] * q,
          cpu[FD_INFL] * q, p->raw ? "team" : "htslib", ths[0].wall[FD_FRAME] * q, team * q, pcpu * q, wall, nwin);
  if (fpp.ncol) {
    const double nc = (double)fpp.ncol, walk = (double)(fpp.ncol - fpp.noop) + 1;
    fprintf(stderr,
            "[fpprof] columns (fill): %llu; sparse %.1f%% constant %.1f%% dense %.1f%%; tracked rows per column walk %.0f\n",
            fpp.ncol, 100.0 * (double)fpp.nsparse / nc, 100.0 * (double)fpp.noop / nc,
            100.0 * (double)(fpp.ncol - fpp.nsparse - fpp.noop) / nc, (double)fpp.trk / walk);
  }
  free(rd);
  free(ch);
  free(fl);
  free(kl);
}
#endif

/* The driver: the plain scan (ctx == NULL) or a match mode. */
static void fp2_drive(mctx_t *ctx, void *fin, size_t nrow) {
  fd_t P, *p = &P;
  memset(p, 0, sizeof P);
  const size_t n = nrow;
  p->fin = fin;
  p->n = n;
  p->T = omp_get_max_threads();
  p->ctx = ctx;
  p->kern = ctx ? FP_KERN(ctx->algo) : NULL;
  p->unord = ctx && ctx->unordered && !ctx->count_only;
  p->L = (size_t)p->T + FP_LA;
  p->LR = p->L;
  const size_t L = p->L, L1 = L + 1;
  p->w = XMALLOC(L * sizeof *p->w, "the window ring");
  p->n1 = XMALLOC(L * sizeof *p->n1, "the window ring");
  p->nc = XCALLOC(L, sizeof *p->nc, "the window ring");
  p->packed = XCALLOC(L, sizeof *p->packed, "the window ring");
  p->done = XCALLOC(L, sizeof *p->done, "the window ring");
  for (size_t i = 0; i < L; i++)
    p->w[i] = XMALLOC(n * sizeof **p->w, "the window ring (64 columns x n rows)");
  p->frm = XMALLOC(p->LR * sizeof *p->frm, "the frame ring");
  for (size_t i = 0; i < p->LR; i++)
    p->frm[i] = iobcf_frame_new(fin);
  if (FP_RAW) /* the team inflates the panel; at most LR windows framed and not packed */
    p->raw = iobcf_raw_open(fin, FP_RAW, FP_RAWQ, p->LR, p->T);
  p->seed = XMALLOC(L1 * sizeof *p->seed, "the seed ring");
  for (size_t i = 0; i < L1; i++)
    p->seed[i] = pbwtad_new(n);
  for (size_t i = 0; i < n; i++) { /* seed 0: the state before column 0 */
    p->seed[0]->a[i] = (pbidx_t)i;
    p->seed[0]->d[i] = 0;
  }
  p->fstate = pbwtad_new(n);
  if (p->kern) {
    p->slot = XMALLOC(L * sizeof *p->slot, "the match slots");
    p->ckq = XCALLOC(L, sizeof *p->ckq, "the match slots");
    p->ckleft = XCALLOC(L, sizeof *p->ckleft, "the match slots");
    p->cknck = XCALLOC(L, sizeof *p->cknck, "the match slots");
    for (size_t i = 0; i < L; i++) {
      mslot_init(&p->slot[i].s);
      p->slot[i].k0 = p->slot[i].nc = 0;
    }
  }
  if (DO_DUMP) {
    p->dump = XMALLOC(L * sizeof *p->dump, "DUMP states");
    for (size_t i = 0; i < L; i++) {
      p->dump[i] = XMALLOC(W * sizeof **p->dump, "DUMP states");
      for (int t = 0; t < W; t++)
        p->dump[i][t] = pbwtad_new(n);
    }
  }
  atomic_store(&p->nwin, SIZE_MAX);
  atomic_store(&p->nfull, SIZE_MAX);
  omp_init_lock(&p->lk);
  omp_init_lock(&p->olk);
  omp_init_lock(&p->wlk);
  fd_thr_t *ths = XCALLOC((size_t)p->T, sizeof *ths, "the threads' state");
  for (int t = 0; t < p->T; t++) {
    ths[t].tid = t;
    fp2_init(&ths[t].f, n);
    if (p->kern)
      mscratch_init(&ths[t].x, n);
    if (p->kern && ctx->qpath) /* tracked query rows when Q <= n / 64 */
      fp2_qt_init(&ths[t].f, ctx->npanel);
    if (p->unord) {
      ths[t].ubuf = XMALLOC((size_t)FP_UCHUNK * MBSLOT_LINE_MAX + 256, "the -u text buffer");
      if (ctx->ofile) { /* -u -o: a file per thread */
        char nm[4096];
        snprintf(nm, sizeof nm, "%s.t%02d", ctx->ofile, t);
        if (!(ths[t].uout = fopen(nm, "w"))) {
          fprintf(stderr, "fp-pbwt: cannot open \"%s\": %s\n", nm, strerror(errno));
          exit(EXIT_FAILURE);
        }
        setvbuf(ths[t].uout, NULL, _IOFBF, 0);
      }
    }
  }
#ifdef FP_PROF
  FPP_INIT;
  const double tw0 = fpp_now(), pc0 = fd_pcpu();
#endif

#pragma omp parallel num_threads(p->T)
  {
    const int tid = omp_get_thread_num();
    fd_thr_t *th = &ths[tid];
    const int reader = tid == 0, chainer = tid == (p->T > 1 ? 1 : 0);
    fpc_t fc;
    memset(&fc, 0, sizeof fc);
#ifdef FP_PROF
    const double c_in = fd_tcpu();
#endif
    /* until every block is finished and, for the final step, every full
     * window is chained (the last seed is the state before column N when the
     * last window is full; the plain stream does not wait for it otherwise) */
    while (atomic_load(&p->tail) < atomic_load(&p->nwin) ||
           atomic_load(&p->nseed) < atomic_load(&p->nfull)) {
      int did = 0;
      if (reader)
        did = p->raw ? fd_read_raw(p, th) : fd_read(p, th);
      if (chainer && fd_chain(p, th, &fc))
        did = 1;
      if (!did && !fd_task(p, th)) {
#ifdef FP_PROF
        const double w0 = fpp_now();
#endif
#if defined(__x86_64__)
        for (int i = 0; i < 64; i++)
          __builtin_ia32_pause();
#endif
        const struct timespec ts = {0, 20000};
        nanosleep(&ts, NULL);
#ifdef FP_PROF
        th->wall[FD_IDLE] += fpp_now() - w0;
#endif
      }
    }
    fpc_free(&fc);
    iobcf_tls_free(); /* this thread's pack buffers (no leak at exit) */
#ifdef FP_PROF
    th->cpu_all = fd_tcpu() - c_in;
    fpp_cols(th->f.ncol, th->f.nsparse, th->f.noop, th->f.trk_sum);
#endif
  }
#ifdef FP_PROF
  fd_summary(p, ths, fpp_now() - tw0, fd_pcpu() - pc0);
#endif

  /* the final step: k == N, on the state before column N (as linc_match) */
  const size_t nwin = atomic_load(&p->nwin);
  const int nlast = nwin ? p->nc[(nwin - 1) % L] : W;
  if (p->kern) {
    const size_t N = nwin ? W * (nwin - 1) + (size_t)nlast : 0;
    const pbwtad *flast = nlast < W ? p->fstate : p->seed[nwin % L1]; /* nwin == nfull */
    mscratch_t x0;
    mscratch_init(&x0, n);
    mslot_t s0;
    mslot_init(&s0);
    FILE *out0 = ctx->out;
    if (p->unord && ctx->ofile)
      ctx->out = ths[0].uout;
    p->kern(ctx, &x0, &s0, n, (uint32_t)N, 1, flast->a, flast->d, NULL); /* final: y not read */
    if (s0.n)
      match_emit(ctx, &x0, &s0);
    ctx->out = out0;
    mscratch_reduce(ctx, &x0);
    mscratch_free(&x0);
    mslot_free(&s0);
  }

  for (int t = 0; t < p->T; t++) {
    fp2_free(&ths[t].f);
    if (p->kern) {
      mscratch_reduce(ctx, &ths[t].x);
      mscratch_free(&ths[t].x);
    }
    if (ths[t].uout && fclose(ths[t].uout)) {
      fprintf(stderr, "fp-pbwt: error writing matches\n");
      exit(EXIT_FAILURE);
    }
    FREE(ths[t].ubuf);
  }
  FREE(ths);
  omp_destroy_lock(&p->lk);
  omp_destroy_lock(&p->olk);
  omp_destroy_lock(&p->wlk);
  if (p->dump) {
    for (size_t i = 0; i < L; i++) {
      for (int t = 0; t < W; t++)
        PBWTAD_FREE(p->dump[i][t]);
      FREE(p->dump[i]);
    }
    FREE(p->dump);
  }
  if (p->kern) {
    for (size_t i = 0; i < L; i++)
      mslot_free(&p->slot[i].s);
    FREE(p->slot);
    FREE(p->ckq);
    FREE(p->ckleft);
    FREE(p->cknck);
  }
  PBWTAD_FREE(p->fstate);
  for (size_t i = 0; i < L1; i++)
    PBWTAD_FREE(p->seed[i]);
  FREE(p->seed);
  iobcf_raw_close(p->raw);
  for (size_t i = 0; i < p->LR; i++)
    iobcf_frame_free(p->frm[i]);
  FREE(p->frm);
  for (size_t i = 0; i < L; i++)
    FREE(p->w[i]);
  FREE(p->w);
  FREE(p->n1);
  FREE(p->nc);
  FREE(p->packed);
  FREE(p->done);
}

pbwtad **fillparc(void *fin, size_t nrow, size_t ncol) {
  (void)ncol; /* EOF-driven, as the other BCF modes */
  fp2_drive(MCTX, fin, nrow);
  return NULL;
}
#endif

#if defined(BF2IOMODE_BCF)
/* fillpar -t P on the htslib path: T team threads
 * and N = P - T htslib decompression threads.  The model per 64-column window
 * is wall ~= max(R, C, I / N, (R + C + F) / T) (R framing, C chain, F pack +
 * fill + format, I inflate in the pool); the balanced split is T = rho P with
 * rho = (R + C + F) / (R + C + F + I), at least 3 team threads (reader,
 * chain, filler) and one pool thread.  rho was measured on the plain scan:
 * 0.299 on the 150k panel, 0.232 on chr20 (5008 rows), interpolated on log2
 * rows (they differ by more than 0.05).  With a libdeflate htslib (the same
 * htslib 1.21 tarball built with libdeflate): 0.458 and 0.599 (the
 * pool's inflate is 0.50x zlib's on the 150k panel, 0.19x on chr20). */
#ifndef FP_RHO_BIG
#define FP_RHO_BIG 0.299 /* 150,000 rows */
#endif
#ifndef FP_RHO_SMALL
#define FP_RHO_SMALL 0.232 /* 5,008 rows */
#endif
#ifndef FP_RHO_LD_BIG
#define FP_RHO_LD_BIG 0.458
#endif
#ifndef FP_RHO_LD_SMALL
#define FP_RHO_LD_SMALL 0.599
#endif
static double fp_log2(size_t v) { /* log2, piecewise linear between powers of 2 */
  const int e = 63 - __builtin_clzll((unsigned long long)(v | 1));
  return (double)e + ((double)v / (double)(1ULL << e) - 1.0);
}
static void fp_split(int P, size_t nrow, int *T, int *N) {
  double x = (fp_log2(nrow) - fp_log2(5008)) / (fp_log2(150000) - fp_log2(5008));
  x = x < 0 ? 0 : x > 1 ? 1 : x;
  const int ld = (hts_features() & HTS_FEATURE_LIBDEFLATE) != 0;
  const double rs = ld ? FP_RHO_LD_SMALL : FP_RHO_SMALL, rb = ld ? FP_RHO_LD_BIG : FP_RHO_BIG;
  const double rho = rs + (rb - rs) * x;
  if (P <= 1) {
    *T = 1;
  } else if (P <= 3) {
    *T = P - 1;
  } else {
    *T = (int)(rho * P + 0.5);
    *T = *T < 3 ? 3 : *T > P - 1 ? P - 1 : *T;
  }
  *N = P - *T;
}
#endif

#ifndef FP_PBWT_VERSION
#define FP_PBWT_VERSION "unknown"
#endif
#if defined(BF2IOMODE_BM)
#define FP_PBWT_NAME "fp-pbwt-bm"
#else
#define FP_PBWT_NAME "fp-pbwt-bcf"
#endif

int main(int argc, char *argv[]) {
#if defined(BF2IOMODE_BM)
  static const char _usage_args_[] =
      "[linear|sample|blockpar|stagpar]-[syscall|mmap] FILE [DUMP]\n";
#elif defined(BF2IOMODE_BCF)
  static const char _usage_args_[] =
      "[-L LEN | -S] [-q QUERY] [-o OUT] [-c] [-u] [-w] [-@ N] [-t P] [--htslib-read] "
      "[sampled|linear|blockpar|stagpar|fillpar] FILE [DUMP]\n"
      "  -L LEN  every pairwise maximal match of length >= LEN (Durbin "
      "Alg. 3)\n"
      "  -S      set-maximal matches (Durbin Alg. 4)\n"
      "  -q QUERY  external matches of the QUERY file's haplotypes against "
      "FILE (panel\n"
      "          haplotypes only; same sites required): set-maximal (the "
      "default, -S),\n"
      "          or with -L LEN every maximal match of length >= LEN\n"
      "  -o OUT  write the MATCH lines to OUT (default stdout)\n"
      "  -c      count only: no text, no output, totals on stderr\n"
      "  -u      fillpar: unordered text, written in chunks as blocks finish "
      "(lines whole,\n"
      "          blocks interleaved; LC_ALL=C sort -s -t$'\\t' -k5,5n restores "
      "the order);\n"
      "          with -o OUT one file per thread, OUT.t00, OUT.t01, ... "
      "(default off)\n"
      "  -w      linear: format and write the matches on one extra thread "
      "(default off)\n"
      "  -@ N    N htslib decompression threads per BCF reader, N in [1, 64] "
      "(any mode; default off).\n"
      "          fillpar ignores it when its team inflates the file (below)\n"
      "  -t P    fillpar: P threads in all (default: OMP_NUM_THREADS, plus "
      "-@).  When the team\n"
      "          inflates FILE, the team has P threads; with --htslib-read "
      "(or an input\n"
      "          htslib must read) P is split into team threads and -@ "
      "decompression\n"
      "          threads by the measured model (-@ N given: N of them, the "
      "rest the team)\n"
      "  --htslib-read  fillpar: read FILE through htslib (and its -@ pool) "
      "instead of\n"
      "          the default for a local BGZF-compressed BCF file: the "
      "OMP_NUM_THREADS team\n"
      "          inflates the blocks itself (CRC checked; the -q QUERY file "
      "too, when it is\n"
      "          one; other inputs, e.g. VCF, .vcf.gz, stdin, always read "
      "through htslib)\n"
      "  DUMP    print every column's prefix and divergence arrays to stdout\n"
      "  -L/-S/-q need mode linear, blockpar, stagpar or fillpar; threads come "
      "from "
      "OMP_NUM_THREADS\n";
#endif
  if (argc == 2 && strcmp(argv[1], "--version") == 0) {
    printf("%s %s\n", FP_PBWT_NAME, FP_PBWT_VERSION);
    return EXIT_SUCCESS;
  }
  if (argc == 2 && (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0)) {
    printf("Usage: %s %s", argv[0], _usage_args_);
    return EXIT_SUCCESS;
  }
#if defined(BF2IOMODE_BCF)
  mctx_t mctx;
  if (match_parse_args(&argc, &argv, &mctx) != 0)
    return EXIT_FAILURE;
#endif
  if (argc < 2) { /* no arguments: only the usage */
    fprintf(stderr, "Usage: %s %s", argv[0], _usage_args_);
    return EXIT_FAILURE;
  }
#if defined(BF2IOMODE_BM)
  if (strcmp(argv[1], "linear-syscall") == 0) {
  } else if (strcmp(argv[1], "linear-mmap") == 0) {
  } else if (strcmp(argv[1], "sample-syscall") == 0) {
  } else if (strcmp(argv[1], "sample-mmap") == 0) {
  } else if (strcmp(argv[1], "blockpar-syscall") == 0) {
  } else if (strcmp(argv[1], "blockpar-mmap") == 0) {
  } else if (strcmp(argv[1], "stagpar-syscall") == 0) {
  } else if (strcmp(argv[1], "stagpar-mmap") == 0) {
#elif defined(BF2IOMODE_BCF)
  if (strcmp(argv[1], "linear") == 0) {
  } else if (strcmp(argv[1], "sampled") == 0) {
  } else if (strcmp(argv[1], "blockpar") == 0) {
  } else if (strcmp(argv[1], "stagpar") == 0) {
  } else if (strcmp(argv[1], "fillpar") == 0) {
#endif
  } else {
    fprintf(stderr, "Wrong mode \"%s\"\nUsage: %s %s", argv[1], argv[0],
            _usage_args_);
    return EXIT_FAILURE;
  }
  if (argc < 3) {
    fprintf(stderr, "Missing input file\nUsage: %s %s", argv[0], _usage_args_);
    return EXIT_FAILURE;
  }
  /* The only positional after FILE is DUMP (exact, upper case); anything
   * else is an error. */
  if (argc > 3) {
    const char *bad = strcmp(argv[3], "DUMP") != 0 ? argv[3]
                      : argc > 4                  ? argv[4]
                                                  : NULL;
    if (bad) {
      fprintf(stderr,
              "Unknown argument \"%s\" (only DUMP may follow FILE)\n"
              "Usage: %s %s",
              bad, argv[0], _usage_args_);
      return EXIT_FAILURE;
    }
    DO_DUMP = 1;
  }
#if defined(BF2IOMODE_BM) || defined(BF2IOMODE_ENC)
  FILE *fin = fopen(argv[2], "r");
  int fd = open(argv[2], O_RDONLY);
  if (!fin) {
    perror("[main]");
    return EXIT_FAILURE;
  }
#elif defined(BF2IOMODE_BCF)
  if (mctx.tbudget && strcmp(argv[1], "fillpar") != 0) {
    fprintf(stderr, "fp-pbwt: -t is for mode \"fillpar\" only (the other modes "
                    "take OMP_NUM_THREADS)\n");
    return EXIT_FAILURE;
  }
  if (mctx.htslib_read && strcmp(argv[1], "fillpar") != 0) {
    fprintf(stderr, "fp-pbwt: --htslib-read is for mode \"fillpar\" only (the "
                    "other modes always read through htslib)\n");
    return EXIT_FAILURE;
  }
  /* fillpar: the team inflates a local BGZF BCF itself (and a -q
   * query file that is one too), unless --htslib-read; then -@ has nothing to
   * do (a query file that is not one is read through htslib without a pool) */
  if (strcmp(argv[1], "fillpar") == 0 && !mctx.htslib_read && iobcf_raw_probe(argv[2])) {
    FP_RAW = argv[2];
    if (mctx.qpath && iobcf_raw_probe(mctx.qpath))
      FP_RAWQ = mctx.qpath;
    if (mctx.nthreads)
      fprintf(stderr, "fp-pbwt: fillpar: -@ %d ignored: the team inflates the BGZF blocks "
                      "itself (--htslib-read reads through htslib and uses -@)\n", mctx.nthreads);
    mctx.nthreads = 0;
  }
  if (mctx.tbudget) { /* fillpar -t P: the team and, on the htslib path, the -@ pool */
    int T = mctx.tbudget, N = 0;
    if (!FP_RAW) {
      if (mctx.nthreads) { /* -@ N given: N of the P, the rest the team */
        N = mctx.nthreads;
        T = mctx.tbudget > N ? mctx.tbudget - N : 1;
      } else {
        size_t nr = 150000; /* stdin cannot be opened twice: the large-panel rho */
        if (strcmp(argv[2], "-") != 0) { /* the rows: the panel's haplotypes */
          bcf_srs_t *s0 = iobcf_open(argv[2]); /* -q and -@ are not set yet */
          nr = 2 * (size_t)bcf_hdr_nsamples(s0->readers[0].header);
          iobcf_close(s0);
        }
        fp_split(mctx.tbudget, nr, &T, &N);
      }
      fprintf(stderr, "fp-pbwt: fillpar -t %d: %d team + %d htslib decompression threads\n",
              mctx.tbudget, T, N);
    }
    omp_set_num_threads(T);
    mctx.nthreads = N;
  }
  iobcf_set_threads(mctx.nthreads);
  iobcf_set_query(mctx.qpath); /* -q: NULL = off */
  bcf_srs_t *sr = iobcf_open(argv[2]);
  if (mctx.qpath) /* rows 0..Mp-1 panel, Mp..R-1 queries */
    mctx.npanel = (pbidx_t)(2 * bcf_hdr_nsamples(sr->readers[0].header));

  int fd = -1;
  (void)fd;
  void *fin = sr;
#else
#error BF2IOMODE is not specified
#endif

  size_t nrow, ncol;
  TRACE(fgetrc(fin, &nrow, &ncol));
  if (ncol == (size_t)-1)
    DPRINT("[%s] row: %5zu, col: unknown\n", __func__, nrow);
  else
    DPRINT("[%s] row: %5zu, col: %5zu\n", __func__, nrow, ncol);
  if (nrow > PBIDX_MAX) {
    fprintf(stderr,
            "fp-pbwt: nrow (%zu) exceeds pbidx_t capacity (%u); rebuild "
            "with a wider pbidx_t\n",
            nrow, (unsigned)PBIDX_MAX);
    return EXIT_FAILURE;
  }
  pbwtad **r;

#if defined(BF2IOMODE_BCF)
  if (match_validate(&mctx, argv[1], DO_DUMP) != 0 ||
      match_open(&mctx, nrow) != 0)
    return EXIT_FAILURE;
  MCTX = mctx.algo != MATCH_NONE ? &mctx : NULL;
#endif

#if defined(BF2IOMODE_BM)
  if (strcmp(argv[1], "linear-syscall") == 0) {
    TRACE(sblinc(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "linear-mmap") == 0) {
    TRACE(mblinc(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "sample-syscall") == 0) {
    TRACE(swbapproxc_rrs(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "sample-mmap") == 0) {
    TRACE(mwbapproxc_rrs(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "blockpar-syscall") == 0) {
    TRACE(sbwparc_rrs(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "blockpar-mmap") == 0) {
    TRACE(mbwparc_rrs(fd, nrow, ncol), r);
  } else if (strcmp(argv[1], "stagpar-syscall") == 0) {
    TRACE(swstagparc_rrs(argv[2], nrow, ncol), r);
  } else if (strcmp(argv[1], "stagpar-mmap") == 0) {
    TRACE(mwstagparc_rrs(argv[2], nrow, ncol), r);
#elif defined(BF2IOMODE_BCF)
  if (strcmp(argv[1], "linear") == 0) {
    TRACE(linc(fin, nrow, ncol), r);
  } else if (strcmp(argv[1], "sampled") == 0) {
    TRACE(wapproxc_rrs(fin, nrow, ncol), r);
  } else if (strcmp(argv[1], "blockpar") == 0) {
    TRACE(wparc_rrs(fin, nrow, ncol), r);
  } else if (strcmp(argv[1], "stagpar") == 0) {
    TRACE(wstagparc_rrs(argv[2], nrow, ncol), r);
  } else if (strcmp(argv[1], "fillpar") == 0) {
    TRACE(fillparc(fin, nrow, ncol), r);
#endif
  }
  (void)r;
#if defined(BF2IOMODE_BCF)
  iobcf_close(sr);
  if (match_close(&mctx) != 0)
    return EXIT_FAILURE;
#endif
  return EXIT_SUCCESS;
}
