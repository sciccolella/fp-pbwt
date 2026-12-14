/* fpprof.h -- -DFP_PROF instrumentation of fillpar.  Included by fp-pbwt.c only
 * under FP_PROF; the default build does not see it (the FPP_* macros are empty).
 * Per window k: the read (framing) time and the chain time (fpp_rd, fpp_ch).  Per block k: fill time, kernel included,
 * and the match kernel's share (fpp_blk, FPP_K_BEGIN / FPP_K_END).  Per thread: the fill's column classes
 * (fpp_cols).  fp2_drive's fd_summary prints the human lines and the `[fpprof-kv]` line. */
#ifndef FPPROF_H
#define FPPROF_H
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define FPP_MAXWIN (1u << 20)

typedef struct {
  double *rd, *ch, *fill, *kn;  /* [window / block] ms; kn = the match kernel's share of the block's fill */
  size_t nwin, nblk;            /* one past the largest window / block index seen */
  unsigned long long ncol, nsparse, noop, trk; /* fill column classes, summed over the team */
} fpprof_t;
static fpprof_t fpp;

static inline double fpp_now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec * 1e3 + (double)t.tv_nsec * 1e-6;
}
static void fpp_init(void) {
  fpp.rd = calloc(FPP_MAXWIN, sizeof(double));
  fpp.ch = calloc(FPP_MAXWIN, sizeof(double));
  fpp.fill = calloc(FPP_MAXWIN, sizeof(double));
  fpp.kn = calloc(FPP_MAXWIN, sizeof(double));
}
/* the read of window k (reader) and its chain (chain thread), separately */
static void fpp_rd(size_t k, double t) {
  if (k < FPP_MAXWIN) {
    fpp.rd[k] = t;
    if (k + 1 > fpp.nwin)
      fpp.nwin = k + 1;
  }
}
static void fpp_ch(size_t k, double t) {
  if (k < FPP_MAXWIN)
    fpp.ch[k] = t;
}
/* kernel time accumulated by the thread inside the current block (FPP_K_BEGIN / FPP_K_END) */
static __thread double fpp_kt;
static void fpp_blk(size_t k, double t) {
  if (k < FPP_MAXWIN) {
    fpp.fill[k] = t;
    fpp.kn[k] = fpp_kt;
    fpp_kt = 0;
    if (k + 1 > fpp.nblk)
      fpp.nblk = k + 1;
  }
}
/* a thread's fp2_t statistics (columns, sparse, constant, tracked rows summed per walk), once per thread */
static void fpp_cols(unsigned long long ncol, unsigned long long nsparse, unsigned long long noop,
                     unsigned long long trk) {
#pragma omp critical(fpp_cols)
  {
    fpp.ncol += ncol;
    fpp.nsparse += nsparse;
    fpp.noop += noop;
    fpp.trk += trk;
  }
}

static int fpp_cmp(const void *a, const void *b) {
  const double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}
/* quantile q of v[0..n) (sorts v) */
static double fpp_q(double *v, size_t n, double q) {
  if (!n)
    return 0;
  qsort(v, n, sizeof *v, fpp_cmp);
  return v[(size_t)(q * (double)(n - 1) + 0.5)];
}

#endif
