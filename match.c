/* vim: set ft=c */
#include "match.h"
#include <errno.h>
#include <getopt.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#define LINE_MAX_BYTES 64 /* "MATCH\t" + 5 numbers (<= 10 digits) + 5 separators */
#define TXT_SLACK 32      /* the formatter stores 16 bytes past a number */

/* ---- command line ------------------------------------------------------ */

int match_parse_args(int *argc, char ***argv, mctx_t *ctx) {
  memset(ctx, 0, sizeof *ctx);
  int c;
  int nL = 0, nS = 0;
  opterr = 0;
  static const struct option lopt[] = {{"htslib-read", no_argument, NULL, 'H'},
                                       {NULL, 0, NULL, 0}};
  while ((c = getopt_long(*argc, *argv, "L:So:c@:wq:ut:", lopt, NULL)) != -1) {
    switch (c) {
    case 't': {
      char *end;
      errno = 0;
      long v = strtol(optarg, &end, 10);
      if (*optarg < '0' || *optarg > '9' || *end != '\0' || errno || v < 1 ||
          v > 1024) {
        fprintf(stderr, "fp-pbwt: -t needs an integer in [1, 1024], got \"%s\"\n",
                optarg);
        return -1;
      }
      ctx->tbudget = (int)v;
      break;
    }
    case 'H':
      ctx->htslib_read = 1;
      break;
    case 'L': {
      char *end;
      errno = 0;
      unsigned long long v = strtoull(optarg, &end, 10);
      if (*optarg == '-' || *optarg == '\0' || *end != '\0' || errno ||
          v == 0 || v > UINT32_MAX) {
        fprintf(stderr, "fp-pbwt: -L needs an integer in [1, %u], got \"%s\"\n",
                (unsigned)UINT32_MAX, optarg);
        return -1;
      }
      ctx->L = (uint32_t)v;
      nL = 1;
      break;
    }
    case 'S':
      nS = 1;
      break;
    case 'o':
      ctx->ofile = optarg;
      break;
    case 'c':
      ctx->count_only = 1;
      break;
    case 'w':
      ctx->writer = 1;
      break;
    case 'q':
      ctx->qpath = optarg;
      break;
    case 'u':
      ctx->unordered = 1;
      break;
    case '@': { /* any mode, with or without -L/-S */
      char *end;
      errno = 0;
      long v = strtol(optarg, &end, 10);
      if (*optarg < '0' || *optarg > '9' || *end != '\0' || errno || v < 1 ||
          v > 64) {
        fprintf(stderr,
                "fp-pbwt: -@ needs an integer in [1, 64], got \"%s\"\n",
                optarg);
        return -1;
      }
      ctx->nthreads = (int)v;
      break;
    }
    default:
      if (!optopt) { /* a long option */
        fprintf(stderr, "fp-pbwt: unknown option \"%s\"\n", (*argv)[optind - 1]);
        return -1;
      }
      fprintf(stderr, "fp-pbwt: %s option \"-%c\"\n",
              (optopt == 'L' || optopt == 'o' || optopt == '@' ||
               optopt == 'q' || optopt == 't') ? "missing argument for"
                                               : "unknown",
              optopt);
      return -1;
    }
  }
  if (nL && nS) {
    fprintf(stderr, "fp-pbwt: -L and -S are mutually exclusive\n");
    return -1;
  }
  /* -q: external matches, set-maximal (-S is redundant with it) or, with
   * -L LEN, every match of length >= LEN */
  ctx->algo = ctx->qpath ? (nL ? MATCH_LONGQ : MATCH_SMEMQ)
              : nL       ? MATCH_LONG
              : nS       ? MATCH_SETMAX
                         : MATCH_NONE;
  if (ctx->algo == MATCH_NONE && (ctx->count_only || ctx->ofile || ctx->writer || ctx->unordered)) {
    fprintf(stderr, "fp-pbwt: -c, -o, -u and -w need -L LEN, -S or -q QUERY\n");
    return -1;
  }
  if (ctx->count_only && ctx->ofile) {
    fprintf(stderr, "fp-pbwt: -c writes no output, it cannot be used with -o\n");
    return -1;
  }
  /* shift: argv[0] stays the program name, argv[1..] are the positionals */
  (*argv)[optind - 1] = (*argv)[0];
  *argv += optind - 1;
  *argc -= optind - 1;
  return 0;
}

int match_validate(const mctx_t *ctx, const char *mode, int do_dump) {
  if (ctx->algo == MATCH_NONE)
    return 0;
  if (strcmp(mode, "sampled") == 0) {
    fprintf(stderr, "fp-pbwt: -L/-S/-q are not supported with mode \"sampled\" "
                    "(it only materialises every 64th state)\n");
    return -1;
  }
  if (ctx->writer && strcmp(mode, "linear") != 0) {
    fprintf(stderr, "fp-pbwt: -w (writer thread) is for mode \"linear\" only; "
                    "blockpar, stagpar and fillpar write from their own team\n");
    return -1;
  }
  if (ctx->unordered && strcmp(mode, "fillpar") != 0) {
    fprintf(stderr, "fp-pbwt: -u (unordered output) is for mode \"fillpar\" only\n");
    return -1;
  }
  if (do_dump && !ctx->ofile) {
    fprintf(stderr, "fp-pbwt: DUMP and matches would both go to stdout, "
                    "give the matches a file with -o\n");
    return -1;
  }
  return 0;
}

int match_open(mctx_t *ctx, size_t M) {
  if (ctx->algo == MATCH_NONE || ctx->count_only)
    return 0;
  match_fmt_init(M);
  if (ctx->unordered && ctx->ofile) /* -u -o: fillpar opens OUT.tNN itself */
    return 0;
  ctx->out = ctx->ofile ? fopen(ctx->ofile, "w") : stdout;
  if (!ctx->out) {
    fprintf(stderr, "fp-pbwt: cannot open \"%s\": %s\n", ctx->ofile,
            strerror(errno));
    return -1;
  }
  /* Full buffering (also for a terminal), stdio's own buffer: glibc ignores
   * the size when the buffer is NULL (st_blksize, 4 KiB for a pipe), so big
   * slots go straight to write(2).  A real 8 MiB buffer
   * was 2-4 % slower on chr21 -L 1000 text. */
  setvbuf(ctx->out, NULL, _IOFBF, 0);
  return 0;
}

int match_close(mctx_t *ctx) {
  int rc = 0;
  if (ctx->out) {
    rc = fflush(ctx->out);
    if (ctx->ofile)
      rc |= fclose(ctx->out);
    ctx->out = NULL;
    if (rc)
      fprintf(stderr, "fp-pbwt: error writing matches\n");
  }
  match_fmt_free();
  if (ctx->algo != MATCH_NONE && ctx->count_only)
    fprintf(stderr, "[matches] n=%llu sumlen=%llu\n",
            (unsigned long long)ctx->nmatch, (unsigned long long)ctx->sumlen);
  return rc ? -1 : 0;
}

/* ---- slots, scratch ---------------------------------------------------- */

void mslot_init(mslot_t *s) { memset(s, 0, sizeof *s); }

void mslot_free(mslot_t *s) {
  free(s->rec);
  free(s->txt);
  free(s->cklen);
  memset(s, 0, sizeof *s);
}

static void *xmalloc_chk(size_t n, const char *what) {
  void *p = malloc(n);
  if (!p) {
    fprintf(stderr, "fp-pbwt: out of memory (%zu bytes for the %s)\n", n, what);
    exit(EXIT_FAILURE);
  }
  return p;
}

static void *xrealloc(void *p, size_t n) {
  p = realloc(p, n);
  if (!p) {
    fprintf(stderr, "fp-pbwt: out of memory (%zu bytes)\n", n);
    exit(EXIT_FAILURE);
  }
  return p;
}

mrec_t *mslot_reserve(mslot_t *s, size_t extra) {
  if (__builtin_expect(s->n + extra > s->cap, 0)) {
    size_t cap = s->cap ? s->cap : 256;
    while (cap < s->n + extra)
      cap *= 2;
    s->rec = xrealloc(s->rec, cap * sizeof *s->rec);
    s->cap = cap;
  }
  return s->rec + s->n;
}

void mscratch_init(mscratch_t *x, size_t M) {
  memset(x, 0, sizeof *x);
  x->M = M;
  x->nw = (M + 63) / 64 + 1; /* +1 word: shifted-in bits at the end */
  uint64_t *bits = calloc(5 * x->nw, sizeof *bits);
  /* 2 (M + 1): MATCH_LONGQ's packed lists (the other kernels use M + 1;
   * the rest is never touched) */
  x->cand = malloc(2 * (M + 1) * sizeof *x->cand);
  x->yblk = malloc(M + 1);
  if (!bits || !x->cand || !x->yblk) {
    fprintf(stderr, "fp-pbwt: out of memory (match scratch)\n");
    exit(EXIT_FAILURE);
  }
  x->inner = bits;
  x->ge = bits + x->nw;
  x->le = bits + 2 * x->nw;
  x->pos = bits + 3 * x->nw;
  x->y = bits + 4 * x->nw;
}

void mscratch_free(mscratch_t *x) {
  free(x->inner); /* the five bitsets are one allocation */
  free(x->cand);
  free(x->yblk);
  memset(x, 0, sizeof *x);
}

void mscratch_reduce(mctx_t *ctx, mscratch_t *x) {
  __atomic_fetch_add(&ctx->nmatch, x->nmatch, __ATOMIC_RELAXED);
  __atomic_fetch_add(&ctx->sumlen, x->sumlen, __ATOMIC_RELAXED);
  x->nmatch = x->sumlen = 0;
}

/* ---- formatting and writing -------------------------------------------- */

/* Grow the text buffer to hold n lines (one allocation per slot, reused). */
static void mslot_txt_reserve(mslot_t *s) {
  size_t need = s->n * LINE_MAX_BYTES + TXT_SLACK;
  if (need > s->txtcap) {
    size_t cap = s->txtcap ? s->txtcap : 4096;
    while (cap < need)
      cap *= 2;
    s->txt = xrealloc(s->txt, cap);
    s->txtcap = cap;
  }
}

/* ---- haplotype text table ----------------------------------------------
 * a and b (haplotype indices < M) are formatted by one 8-byte load and store
 * from a table built once; start and len (both <= k) by one 8-digit SWAR word
 * (match_u8_ascii) when k < 10^8.  Both are chosen once per column, so the
 * per-record loop has no branch.  ~3x faster than four match_u32_to_ascii
 * per record (16 vs 53 ns/record in a microbenchmark). */
#ifndef MATCH_HAPTAB_MAX
#define MATCH_HAPTAB_MAX 10000000u /* "<h>\t" fits 8 bytes for h < 10^7 */
#endif
static uint64_t *hap_txt; /* "<h>\t", little-endian, zero-padded */
static uint8_t *hap_len;  /* its length, 2..8 */

void match_fmt_free(void) {
  free(hap_txt);
  free(hap_len);
  hap_txt = NULL;
  hap_len = NULL;
}

void match_fmt_init(size_t M) {
  match_fmt_free();
  if (M == 0 || M > MATCH_HAPTAB_MAX)
    return;
  uint64_t *t = malloc(M * sizeof *t);
  uint8_t *l = malloc(M);
  if (!t || !l) { /* optional: the formatter works without it */
    free(t);
    free(l);
    return;
  }
  for (size_t h = 0; h < M; h++) {
    char b[32];
    char *e = match_u32_to_ascii(b, (uint32_t)h);
    *e++ = '\t';
    uint64_t w = 0;
    memcpy(&w, b, (size_t)(e - b));
    t[h] = w;
    l[h] = (uint8_t)(e - b);
  }
  hap_txt = t;
  hap_len = l;
}

/* v < 10^8: its digits, then sep; returns the end.  Stores 8 bytes at p and
 * one at p + digits (<= p + 8).  Branchless. */
static inline char *mfmt_u8d_sep(char *p, uint32_t v, char sep) {
  static const uint32_t p10[9] = {1,      10,      100,      1000,     10000,
                                  100000, 1000000, 10000000, 100000000};
  const uint32_t u = v | 1; /* same digit count as v, and u > 0 */
  const uint32_t t = ((32 - (uint32_t)__builtin_clz(u)) * 1233) >> 12;
  const uint32_t nd = t + 1 - (u < p10[t]); /* 1..8 */
  const uint64_t w = match_u8_ascii(v) >> (8 * (8 - nd)); /* zeros off */
  memcpy(p, &w, 8);
  p[nd] = sep;
  return p + nd + 1;
}

/* MATCH lines of n records ending at column k, from p; returns the end.
 * A line is <= 61 bytes and every store of a line ends before its start +
 * 66 (the last 16-byte store starts at most 50 bytes in), so the stores of n
 * lines stay below p + 61 (n - 1) + 66 <= p + n * LINE_MAX_BYTES for n >= 2:
 * chunk regions of MSLOT_CHUNK * LINE_MAX_BYTES bytes never overlap (a last
 * chunk of 1 record is covered by TXT_SLACK). */
static inline char *mfmt_records(char *p, const mrec_t *rec, size_t n,
                                 uint32_t k) {
  /* "<end>\t", the same for every record of the column */
  char endbuf[32];
  char *e = match_u32_to_ascii(endbuf, k);
  *e++ = '\t';
  size_t elen = (size_t)(e - endbuf);

  if (hap_txt && k < 100000000u) { /* a, b < M: table; start, len <= k */
    const uint64_t *const ht = hap_txt;
    const uint8_t *const hl = hap_len;
    for (size_t i = 0; i < n; i++) {
      const mrec_t r = rec[i];
      const uint64_t ta = ht[r.a], tb = ht[r.b];
      memcpy(p, "MATCH\t\0", 8); /* one wide store, advance by 6 */
      p += 6;
      memcpy(p, &ta, 8);
      p += hl[r.a];
      memcpy(p, &tb, 8);
      p += hl[r.b];
      p = mfmt_u8d_sep(p, r.start, '\t');
      memcpy(p, endbuf, 16); /* elen <= 9 */
      p += elen;
      p = mfmt_u8d_sep(p, k - r.start, '\n');
    }
    return p;
  }
  for (size_t i = 0; i < n; i++) {
    const mrec_t r = rec[i];
    memcpy(p, "MATCH\t\0", 8); /* one wide store, advance by 6 */
    p += 6;
    p = match_u32_to_ascii(p, r.a);
    *p++ = '\t';
    p = match_u32_to_ascii(p, r.b);
    *p++ = '\t';
    p = match_u32_to_ascii(p, r.start);
    *p++ = '\t';
    memcpy(p, endbuf, 16); /* elen <= 11 */
    p += elen;
    p = match_u32_to_ascii(p, k - r.start);
    *p++ = '\n';
  }
  return p;
}

void mslot_format(mslot_t *s) {
  mslot_txt_reserve(s);
  s->txtlen = (size_t)(mfmt_records(s->txt, s->rec, s->n, s->k) - s->txt);
}

/* Size the text buffer for chunked formatting and set nck. */
static void mslot_split(mslot_t *s) {
  mslot_txt_reserve(s);
  const size_t nck = (s->n + MSLOT_CHUNK - 1) / MSLOT_CHUNK;
  if (nck > s->ckcap) {
    s->cklen = xrealloc(s->cklen, nck * sizeof *s->cklen);
    s->ckcap = nck;
  }
  s->nck = (uint32_t)nck;
}

void mslot_format_pass(mslot_t *set, size_t n) {
  /* chunks of set[i] are items [cum[i], cum[i+1]); every thread computes the
   * same prefix sums (the caller's barrier made nck visible) */
  long cum[65];
  cum[0] = 0;
  for (size_t i = 0; i < n; i++)
    cum[i + 1] = cum[i] + set[i].nck;
  const long nit = cum[n]; /* long: no _ull libgomp entry points */
  size_t i = 0;
#pragma omp for schedule(dynamic, 1) nowait
  for (long it = 0; it < nit; it++) {
    if (it < cum[i]) /* not assumed monotonic */
      i = 0;
    while (cum[i + 1] <= it)
      i++;
    mslot_t *const s = &set[i];
    const size_t c = (size_t)(it - cum[i]), r0 = c * MSLOT_CHUNK;
    const size_t m = s->n - r0 < MSLOT_CHUNK ? s->n - r0 : MSLOT_CHUNK;
    char *const p = s->txt + r0 * LINE_MAX_BYTES;
    s->cklen[c] = (uint32_t)(mfmt_records(p, s->rec + r0, m, s->k) - p);
  }
}

void mslot_count(mscratch_t *x, const mslot_t *s) {
  uint64_t sum = 0;
  for (size_t i = 0; i < s->n; i++)
    sum += s->rec[i].start;
  x->nmatch += s->n;
  x->sumlen += (uint64_t)s->n * s->k - sum;
}

static void mwriter_put(mctx_t *ctx, const char *p, size_t len) {
  if (len && fwrite(p, 1, len, ctx->out) != len) {
    fprintf(stderr, "fp-pbwt: write error: %s\n", strerror(errno));
    exit(EXIT_FAILURE);
  }
}

void mwriter_write(mctx_t *ctx, const mslot_t *s) {
  if (s->nck) {
    for (size_t c = 0; c < s->nck; c++)
      mwriter_put(ctx, s->txt + c * MSLOT_CHUNK * LINE_MAX_BYTES, s->cklen[c]);
  } else {
    mwriter_put(ctx, s->txt, s->txtlen);
  }
}

void mwriter_flush_slots(mctx_t *ctx, mslot_t *slots, size_t n) {
  for (size_t i = 0; i < n; i++) {
    if (!ctx->count_only)
      mwriter_write(ctx, &slots[i]);
    slots[i].n = 0;
    slots[i].txtlen = 0;
    slots[i].nck = 0;
  }
}

void mslot_finish(const mctx_t *ctx, mscratch_t *x, mslot_t *s) {
  if (ctx->count_only)
    mslot_count(x, s);
  else
    mslot_format(s);
}

void mslot_finish_split(const mctx_t *ctx, mscratch_t *x, mslot_t *s) {
  if (ctx->count_only)
    mslot_count(x, s);
  else if (s->n <= MSLOT_CHUNK)
    mslot_format(s);
  else
    mslot_split(s);
}

/* A slot's text is formatted into a buffer of n * LINE_MAX_BYTES
 * bytes, kept for reuse.  A slot with more than MATCH_EMIT_CHUNK records (the
 * final step k = N at Q = 50000 holds millions) is instead formatted and
 * written MATCH_EMIT_CHUNK records at a time through one fixed buffer: the
 * same bytes, no worst-case text buffer. */
#ifndef MATCH_EMIT_CHUNK
#define MATCH_EMIT_CHUNK 16384u /* records: 1 MiB of text at most */
#endif
void match_emit(mctx_t *ctx, mscratch_t *x, mslot_t *s) {
  if (ctx->count_only || s->n <= MATCH_EMIT_CHUNK) {
    mslot_finish(ctx, x, s);
    mwriter_flush_slots(ctx, s, 1);
    return;
  }
  char *const buf = xmalloc_chk((size_t)MATCH_EMIT_CHUNK * LINE_MAX_BYTES + TXT_SLACK,
                                "match text chunk");
  for (size_t r0 = 0; r0 < s->n; r0 += MATCH_EMIT_CHUNK) {
    const size_t m = s->n - r0 < MATCH_EMIT_CHUNK ? s->n - r0 : MATCH_EMIT_CHUNK;
    mwriter_put(ctx, buf, (size_t)(mfmt_records(buf, s->rec + r0, m, s->k) - buf));
  }
  free(buf);
  s->n = 0;
  s->txtlen = 0;
  s->nck = 0;
}

/* Give back a slot's buffers when they hold more than MSLOT_KEEP bytes
 * (records and text are reallocated on the next large block): the ring of
 * block slots does not keep the worst block's buffers in every slot. */
#ifndef MSLOT_KEEP
#define MSLOT_KEEP ((size_t)4 << 20)
#endif
static void mslot_trim(mslot_t *s) {
  if (s->txtcap > MSLOT_KEEP) {
    free(s->txt);
    s->txt = NULL;
    s->txtcap = 0;
  }
  if (s->cap * sizeof *s->rec > MSLOT_KEEP) {
    free(s->rec);
    s->rec = NULL;
    s->cap = 0;
  }
}

/* ---- linear -w: background writer thread -------------------------------- */

#ifndef MWBG_BATCH
#define MWBG_BATCH (1u << 15) /* records per hand-off (384 KiB of records) */
#endif
#define MWBG_STAGE (64u << 10) /* the writer's fwrite size, >= this */
#define MWBG_PIECE 1024u        /* records formatted per step */
#define MWBG_STAGE_CAP (MWBG_STAGE + MWBG_PIECE * LINE_MAX_BYTES + TXT_SLACK)

typedef struct {
  mslot_t s;    /* records of consecutive columns, in column order */
  uint32_t *ck; /* closed columns: their k ... */
  size_t *cend; /* ... and the end of their records in s.rec */
  size_t nc, ccap, mark; /* mark = cend of the last closed column */
} mbatch_t;

struct mwbg {
  mctx_t *ctx;
  pthread_t tid;
  pthread_mutex_t mu;
  pthread_cond_t cv;     /* one waiter at a time: the scan or the writer */
  mbatch_t b[2];
  int full[2], stop, err; /* under mu; err = errno of the failed write */
  int cur;                /* the scan's batch (scan thread only) */
  char *stage;            /* writer thread only */
};

static void mbatch_free(mbatch_t *b) {
  mslot_free(&b->s);
  free(b->ck);
  free(b->cend);
}

/* Format a batch column by column into the stage and write it in pieces of
 * >= MWBG_STAGE bytes.  Returns 0 or the errno of the failed write. */
static int mwbg_write_batch(mwbg_t *w, const mbatch_t *b) {
  FILE *const out = w->ctx->out;
  char *const st = w->stage;
  size_t fill = 0, i = 0;
  for (size_t c = 0; c < b->nc; c++) {
    const uint32_t k = b->ck[c];
    const size_t end = b->cend[c];
    while (i < end) {
      const size_t m = end - i < MWBG_PIECE ? end - i : MWBG_PIECE;
      fill = (size_t)(mfmt_records(st + fill, b->s.rec + i, m, k) - st);
      i += m;
      if (fill >= MWBG_STAGE) {
        if (fwrite(st, 1, fill, out) != fill)
          return errno ? errno : EIO;
        fill = 0;
      }
    }
  }
  if (fill && fwrite(st, 1, fill, out) != fill)
    return errno ? errno : EIO;
  return 0;
}

static void *mwbg_main(void *arg) {
  mwbg_t *const w = arg;
  for (int i = 0;; i ^= 1) { /* batches arrive alternately, 0 first */
    pthread_mutex_lock(&w->mu);
    while (!w->full[i] && !w->stop)
      pthread_cond_wait(&w->cv, &w->mu);
    const int have = w->full[i], failed = w->err;
    pthread_mutex_unlock(&w->mu);
    if (!have) /* stopped and everything handed off is written */
      return NULL;
    mbatch_t *const b = &w->b[i];
    const int e = failed ? 0 : mwbg_write_batch(w, b); /* after an error:
                                                          drain, no writes */
    b->s.n = 0;
    b->nc = b->mark = 0;
    pthread_mutex_lock(&w->mu);
    if (e)
      w->err = e;
    w->full[i] = 0;
    pthread_cond_signal(&w->cv);
    pthread_mutex_unlock(&w->mu);
  }
}

mwbg_t *mwbg_start(mctx_t *ctx) {
  mwbg_t *w = calloc(1, sizeof *w);
  char *stage = malloc(MWBG_STAGE_CAP);
  if (!w || !stage) {
    fprintf(stderr, "fp-pbwt: out of memory (writer thread)\n");
    exit(EXIT_FAILURE);
  }
  w->ctx = ctx;
  w->stage = stage;
  w->mu = (pthread_mutex_t)PTHREAD_MUTEX_INITIALIZER;
  w->cv = (pthread_cond_t)PTHREAD_COND_INITIALIZER;
  int rc = pthread_create(&w->tid, NULL, mwbg_main, w);
  if (rc) {
    fprintf(stderr, "fp-pbwt: cannot start the writer thread (%s), "
                    "writing from the main thread\n", strerror(rc));
    free(stage);
    free(w);
    return NULL;
  }
  return w;
}

mslot_t *mwbg_slot(mwbg_t *w) { return &w->b[w->cur].s; }

/* Give batch cur to the writer and wait until the other one is free. */
static mslot_t *mwbg_handoff(mwbg_t *w) {
  pthread_mutex_lock(&w->mu);
  w->full[w->cur] = 1;
  pthread_cond_signal(&w->cv);
  w->cur ^= 1;
  while (w->full[w->cur])
    pthread_cond_wait(&w->cv, &w->mu);
  const int err = w->err;
  pthread_mutex_unlock(&w->mu);
  return err ? NULL : &w->b[w->cur].s;
}

mslot_t *mwbg_column(mwbg_t *w, uint32_t k) {
  mbatch_t *const b = &w->b[w->cur];
  if (b->s.n == b->mark) /* no records in column k */
    return &b->s;
  if (b->nc == b->ccap) {
    b->ccap = b->ccap ? 2 * b->ccap : 1024;
    b->ck = xrealloc(b->ck, b->ccap * sizeof *b->ck);
    b->cend = xrealloc(b->cend, b->ccap * sizeof *b->cend);
  }
  b->ck[b->nc] = k;
  b->cend[b->nc++] = b->mark = b->s.n;
  return b->s.n >= MWBG_BATCH ? mwbg_handoff(w) : &b->s;
}

int mwbg_finish(mwbg_t *w) {
  if (w->b[w->cur].nc)
    mwbg_handoff(w);
  pthread_mutex_lock(&w->mu);
  w->stop = 1;
  pthread_cond_signal(&w->cv);
  pthread_mutex_unlock(&w->mu);
  pthread_join(w->tid, NULL);
  const int err = w->err;
  mbatch_free(&w->b[0]);
  mbatch_free(&w->b[1]);
  free(w->stage);
  free(w);
  if (err) {
    fprintf(stderr, "fp-pbwt: write error: %s\n", strerror(err));
    return -1;
  }
  return 0;
}

/* ---- kernels ------------------------------------------------------------
 *
 * Conventions.  The scan at step k sees the PBWT state
 * *before* column k: a = sort order a_k; len(i) = length of the common suffix
 * (ending at column k-1) of the haplotypes at sorted positions i-1 and i, for
 * i in [1, M-1]; y[i] = allele of a[i] at column k (undefined when final,
 * k == N).  len(0) = len(M) = -1 are *virtual* sentinels: d[0] is never read
 * (its bits are patched), d[M] is out of bounds and never touched, and the
 * scans use explicit bounds.  The kernels never write a/d: in the parallel
 * modes other threads read the same state concurrently.
 *
 * Two state forms; every comparison is rewritten for the form instead of
 * converting d (no conversion pass, nothing copied):
 *
 *                      S-form (start, Durbin d)     L-form (LCP)
 *   len(i)             k - d[i]                     d[i]
 *   len(i) >= L        d[i] <= k - L  (k >= L)      d[i] >= L
 *   len(x) >= len(y)   d[x] <= d[y]                 d[x] >= d[y]
 *   len(i) > 0         d[i] < k                     d[i] > 0
 *   start(i)           d[i]                         k - d[i]
 *   y of haplotype h   c0[h]                        (w[h] >> t) & 1
 *
 * The match of sorted positions p < q starts at max(start(p+1..q)): a running
 * max of d in S-form, a running min of the LCP in L-form, written once as a
 * running max of start().
 *
 * Both algorithms are generated from one macro body: _S_bytes (linear,
 * initial 64-column passes), _L_words (window rounds,
 * stagpar lanes) and _P_ybits (fillpar).
 *
 * Every column lookup is F##_YAT(i, h): the allele at column k of haplotype
 * h = a[i], sitting at sorted position i.  The S and L forms look it up by
 * haplotype (c0[h], (w[h] >> t) & 1) and ignore i; the P form is the S form
 * (start-form d, the same comparisons) with the column given as a POSITIONAL
 * bitset y (bit i = allele of a[i], as the block fill makes it): BIT(y, i),
 * ignoring h.  MATCH_YBITS, the pass that builds that bitset in x->y for the
 * S / L forms, is empty in the P form, which reads the caller's y instead
 * (F##_YBUF).  The caller's y has M / 64 + 2 words (as x->y), bits at and
 * above M are 0 and the last word is 0 (the set-maximal kernel reads
 * y[wi + 1]); it is not read when final (pass NULL).
 */

#define S_CPARAMS const uint8_t *c0
#define S_LEN_GE_CONST(i) (d[i] <= kL)
#define S_LEN_GE(xx, yy) (d[xx] <= d[yy])
#define S_LEN_POS(i) (d[i] < k)
#define S_START(i) ((uint32_t)d[i])
#define S_YAT(i, h) ((unsigned)c0[h])
#define S_YBUF (x->y)
#define S_YBITS MATCH_YBITS_PASS(S)
#define S_QBT ((const uint64_t *)0)

#define L_CPARAMS const uint64_t *w, unsigned t
#define L_LEN_GE_CONST(i) (d[i] >= Lmin)
#define L_LEN_GE(xx, yy) (d[xx] >= d[yy])
#define L_LEN_POS(i) (d[i] > 0)
#define L_START(i) (k - (uint32_t)d[i])
#define L_YAT(i, h) ((unsigned)(w[h] >> t) & 1u)
#define L_YBUF (x->y)
#define L_YBITS MATCH_YBITS_PASS(L)
#define L_QBT ((const uint64_t *)0)

/* P: S-form comparisons, positional bitset ypos (the caller's y) */
#define P_CPARAMS const uint64_t *ypos
#define P_LEN_GE_CONST(i) S_LEN_GE_CONST(i)
#define P_LEN_GE(xx, yy) S_LEN_GE(xx, yy)
#define P_LEN_POS(i) S_LEN_POS(i)
#define P_START(i) S_START(i)
#define P_YAT(i, h) BIT(ypos, (i))
#define P_YBUF (ypos)
#define P_YBITS ((void)0)
#define P_QBT (x->qbt) /* the caller's tracked QB, or NULL */

/* Algorithm 3 builds the full y bitset when INNER covers >= M / MATCH_DENSE_DIV
 * positions (tuned on panel.mid / chr20.200k; -DMATCH_DENSE_DIV=... to try). */
#ifndef MATCH_DENSE_DIV
#define MATCH_DENSE_DIV 8
#endif

#define CTZ64(v) ((size_t)__builtin_ctzll(v))
#define BIT(bs, j) ((unsigned)((bs)[(j) >> 6] >> ((j) & 63)) & 1u)

/* ---- AVX2 bitset passes (8 int32 lanes: cmpgt + movemask_ps) ------------
 * gcc does not vectorize the scalar `bits |= (cmp) << t` loops
 * (-fopt-info-vec: "relevant stmt not supported"), and perf on panel.mid put
 * the GE/LE/POS pass and the y pass at ~90% of the -S kernel time, so these
 * passes get an AVX2 path for the full 64-position words; the tail words use
 * the scalar code.  -DMATCH_NO_AVX2 builds the scalar path only, for
 * byte-for-byte comparison.  The values are < 2^31 (column indices), so the
 * signed compares are exact. */
#if defined(__AVX2__) && !defined(MATCH_NO_AVX2)
#include <immintrin.h>
#define MATCH_USE_AVX2 1
#define AVX2_ONLY(...) __VA_ARGS__
#define MM8(v) ((unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(v)))
#define GT(x, y) _mm256_cmpgt_epi32((x), (y))
#define LDU(p) _mm256_loadu_si256((const __m256i *)(const void *)(p))
/* INNER: S: d <= kL = !(d > kL);  L: d >= L = !(L > d) */
#define S_VINNER_CV _mm256_set1_epi32((int)kL)
#define S_VINNER(dv, cv) (~MM8(GT(dv, cv)) & 0xffu)
#define L_VINNER_CV _mm256_set1_epi32((int)Lmin)
#define L_VINNER(dv, cv) (~MM8(GT(cv, dv)) & 0xffu)
/* GE/LE/POS from dc = d[i..i+7], dn = d[i+1..i+8] */
#define S_VKV _mm256_set1_epi32((int)k)
#define S_VGE(dc, dn) (~MM8(GT(dc, dn)) & 0xffu)
#define S_VLE(dc, dn) (~MM8(GT(dn, dc)) & 0xffu)
#define S_VPOS(dc, dn, kv) MM8(_mm256_or_si256(GT(kv, dc), GT(kv, dn)))
#define L_VKV _mm256_setzero_si256()
#define L_VGE(dc, dn) S_VLE(dc, dn)
#define L_VLE(dc, dn) S_VGE(dc, dn)
#define L_VPOS(dc, dn, kv) MM8(_mm256_or_si256(GT(dc, kv), GT(dn, kv)))
/* P = S */
#define P_VINNER_CV S_VINNER_CV
#define P_VINNER(dv, cv) S_VINNER(dv, cv)
#define P_VKV S_VKV
#define P_VGE(dc, dn) S_VGE(dc, dn)
#define P_VLE(dc, dn) S_VLE(dc, dn)
#define P_VPOS(dc, dn, kv) S_VPOS(dc, dn, kv)
#else
#define AVX2_ONLY(...)
#endif

/* Bitset over positions [64*w0, n): bit i = PRED (an expression in `i`), fixed
 * 64-trip inner loop per word (branchless), words from n up to nwtot zeroed
 * (the run/candidate iterations rely on zero tail words). */
#define MATCH_BITS(dst, w0, n, nwtot, PRED)                                    \
  do {                                                                         \
    const size_t mb_n = (n), mb_full = mb_n >> 6;                              \
    size_t mb_w;                                                               \
    for (mb_w = (w0); mb_w < mb_full; mb_w++) {                                \
      uint64_t mb_b = 0;                                                       \
      for (unsigned mb_t = 0; mb_t < 64; mb_t++) {                             \
        const size_t i = (mb_w << 6) + mb_t;                                   \
        mb_b |= (uint64_t)(PRED) << mb_t;                                      \
      }                                                                        \
      (dst)[mb_w] = mb_b;                                                      \
    }                                                                          \
    if (mb_n & 63) {                                                           \
      uint64_t mb_b = 0;                                                       \
      for (unsigned mb_t = 0; mb_t < (mb_n & 63); mb_t++) {                    \
        const size_t i = (mb_w << 6) + mb_t;                                   \
        mb_b |= (uint64_t)(PRED) << mb_t;                                      \
      }                                                                        \
      (dst)[mb_w++] = mb_b;                                                    \
    }                                                                          \
    for (; mb_w < (nwtot); mb_w++)                                             \
      (dst)[mb_w] = 0;                                                         \
  } while (0)

/* Three bitsets from one pass over d (same contract as MATCH_BITS). */
#define MATCH_BITS3(d1, d2, d3, w0, n, nwtot, P1, P2, P3)                      \
  do {                                                                         \
    const size_t mb_n = (n), mb_full = mb_n >> 6;                              \
    size_t mb_w;                                                               \
    for (mb_w = (w0); mb_w < mb_full; mb_w++) {                                \
      uint64_t mb_1 = 0, mb_2 = 0, mb_3 = 0;                                   \
      for (unsigned mb_t = 0; mb_t < 64; mb_t++) {                             \
        const size_t i = (mb_w << 6) + mb_t;                                   \
        mb_1 |= (uint64_t)(P1) << mb_t;                                        \
        mb_2 |= (uint64_t)(P2) << mb_t;                                        \
        mb_3 |= (uint64_t)(P3) << mb_t;                                        \
      }                                                                        \
      (d1)[mb_w] = mb_1, (d2)[mb_w] = mb_2, (d3)[mb_w] = mb_3;                 \
    }                                                                          \
    if (mb_n & 63) {                                                           \
      uint64_t mb_1 = 0, mb_2 = 0, mb_3 = 0;                                   \
      for (unsigned mb_t = 0; mb_t < (mb_n & 63); mb_t++) {                    \
        const size_t i = (mb_w << 6) + mb_t;                                   \
        mb_1 |= (uint64_t)(P1) << mb_t;                                        \
        mb_2 |= (uint64_t)(P2) << mb_t;                                        \
        mb_3 |= (uint64_t)(P3) << mb_t;                                        \
      }                                                                        \
      (d1)[mb_w] = mb_1, (d2)[mb_w] = mb_2, (d3)[mb_w] = mb_3;                 \
      mb_w++;                                                                  \
    }                                                                          \
    for (; mb_w < (nwtot); mb_w++)                                             \
      (d1)[mb_w] = (d2)[mb_w] = (d3)[mb_w] = 0;                                \
  } while (0)

/* y (column k in sorted order) as a bitset in x->y, words up to nw zeroed.
 * AVX2: gather to bytes first (no dependency chain), then pack 32 at once.
 * MATCH_YBITS(F) is F##_YBITS: this pass for S and L, nothing for P (the
 * kernel reads the caller's bitset through F##_YBUF). */
#define MATCH_YBITS_PASS(F)                                                    \
  do {                                                                         \
    size_t yw0 = 0;                                                            \
    AVX2_ONLY({                                                                \
      uint8_t *const yb = x->yblk;                                             \
      const size_t Mf = M & ~(size_t)63;                                       \
      for (size_t i = 0; i < Mf; i++)                                          \
        yb[i] = (uint8_t)F##_YAT(i, a[i]);                                     \
      for (; yw0 < (M >> 6); yw0++) {                                          \
        const __m256i v0 = _mm256_slli_epi16(LDU(yb + (yw0 << 6)), 7);         \
        const __m256i v1 = _mm256_slli_epi16(LDU(yb + (yw0 << 6) + 32), 7);    \
        x->y[yw0] = (uint64_t)(uint32_t)_mm256_movemask_epi8(v0) |             \
                    (uint64_t)(uint32_t)_mm256_movemask_epi8(v1) << 32;        \
      }                                                                        \
    })                                                                         \
    MATCH_BITS(x->y, yw0, M, x->nw, F##_YAT(i, a[i]) & 1u);                    \
  } while (0)
#define MATCH_YBITS(F) F##_YBITS

/* number of set bits of b in positions [lo, hi), lo < hi */
static inline size_t bits_count(const uint64_t *b, size_t lo, size_t hi) {
  const size_t wl = lo >> 6, wh = (hi - 1) >> 6;
  const uint64_t ml = ~(uint64_t)0 << (lo & 63);
  const uint64_t mh = ~(uint64_t)0 >> (63 - ((hi - 1) & 63));
  if (wl == wh)
    return (size_t)__builtin_popcountll(b[wl] & ml & mh);
  size_t c = (size_t)__builtin_popcountll(b[wl] & ml);
  for (size_t w = wl + 1; w < wh; w++)
    c += (size_t)__builtin_popcountll(b[w]);
  return c + (size_t)__builtin_popcountll(b[wh] & mh);
}

/* ---- Algorithm 3: long matches, len >= L --------------------------------
 * INNER[i] = len(i) >= L (i >= 1).  Every maximal run [p, q) of set bits is a
 * block of sorted positions [p-1, q-1] in which every pair matches with
 * len >= L; pairs in different blocks do not.  Not final: a pair ends at k iff
 * its two y differ.  Each cross-allele pair is emitted once, from its member
 * of the minority allele (tie -> allele 1), so the cost is O(minor * size) <=
 * 2 * output + size per block.  Final (k == N): every pair of every block.
 * Records are (lower sorted position, higher sorted position, start), the same
 * orientation as Durbin's.  Emission is compress-store: the record is written
 * unconditionally and the pointer advanced by the predicate; capacity is
 * reserved once per block.  Unlike `pbwt -longWithin`, the last block of each
 * column is flushed too.
 *
 * Finding the blocks where y is not constant (the only ones that emit), chosen
 * once per column from the INNER coverage:
 *   - sparse (cover < M / MATCH_DENSE_DIV): iterate the runs, gather y of each
 *     block's members only, skip the block if popcount is 0 or size;
 *   - dense: one y bitset pass, then DIFF = INNER & (Y ^ Y<<1) marks positions
 *     inside a block whose y differs from the previous one; only the blocks
 *     holding a DIFF bit are visited (their bounds found with clz/ctz on
 *     INNER), so constant blocks cost nothing beyond the word pass.
 * Both ways visit the active blocks in increasing position with the same y,
 * so the records (and their order) do not depend on the choice. */

/* Emit the cross-allele pairs of block [lo, lo + sz): y in yb[0..sz),
 * 0 < ones < sz. */
#define MATCH_LONG_EMIT(F)                                                     \
  do {                                                                         \
    /* restrict: the record stores alias neither a, d nor yb, so au, minor and \
     * the running max stay in registers */                                    \
    mrec_t *restrict const r =                                                 \
        mslot_reserve(s, (2 * ones <= sz ? ones : sz - ones) * (sz - 1));     \
    const pbidx_t *restrict const abr = ab;                                    \
    const uint8_t *restrict const ybr = yb;                                    \
    const uint8_t minor = 2 * ones <= sz;                                      \
    size_t n = 0;                                                              \
    for (size_t u = 0; u < sz; u++) {                                          \
      if (ybr[u] != minor)                                                     \
        continue;                                                              \
      const uint32_t au = abr[u];                                              \
      uint32_t run = 0;                                                        \
      for (size_t v = u + 1; v < sz; v++) { /* partners above */               \
        const uint32_t st = F##_START(lo + v);                                 \
        run = st > run ? st : run;                                             \
        r[n].a = au, r[n].b = abr[v], r[n].start = run;                        \
        n += ybr[v] != minor;                                                  \
      }                                                                        \
      run = 0;                                                                 \
      for (size_t v = u; v-- > 0;) { /* partners below */                      \
        const uint32_t st = F##_START(lo + v + 1);                             \
        run = st > run ? st : run;                                             \
        r[n].a = abr[v], r[n].b = au, r[n].start = run;                        \
        n += ybr[v] != minor;                                                  \
      }                                                                        \
    }                                                                          \
    s->n += n;                                                                 \
  } while (0)

#define MATCH_LONG_KERNEL(F, SFX)                                              \
  void match_long_##F##_##SFX(const mctx_t *ctx, mscratch_t *x, mslot_t *s,    \
                              size_t M, uint32_t k, int final,                 \
                              const pbidx_t *a, const pbidx_t *d,              \
                              F##_CPARAMS) {                                   \
    s->k = k;                                                                  \
    const uint32_t Lmin = ctx->L;                                              \
    if (k < Lmin || M < 2) /* no match can be that long yet */                 \
      return;                                                                  \
    const uint32_t kL = k - Lmin;                                              \
    (void)kL;                                                                  \
    const size_t nw = x->nw, nwM = (M + 63) >> 6;                              \
    uint64_t *const inner = x->inner;                                          \
    uint8_t *const yb = x->yblk;                                               \
    size_t w0 = 0;                                                             \
    AVX2_ONLY({                                                                \
      const __m256i cv = F##_VINNER_CV;                                        \
      for (; w0 < (M >> 6); w0++) {                                            \
        uint64_t b = 0;                                                        \
        for (unsigned j = 0; j < 8; j++)                                       \
          b |= (uint64_t)F##_VINNER(LDU(d + (w0 << 6) + 8 * j), cv) << (8 * j); \
        inner[w0] = b;                                                         \
      }                                                                        \
    })                                                                         \
    MATCH_BITS(inner, w0, M, nw, F##_LEN_GE_CONST(i));                         \
    inner[0] &= ~(uint64_t)1; /* len(0) is the virtual -1 */                   \
    if (!final) {                                                              \
      size_t cover = 0;                                                        \
      for (size_t w = 0; w < nwM; w++)                                         \
        cover += (size_t)__builtin_popcountll(inner[w]);                       \
      if (cover == 0)                                                          \
        return;                                                                \
      if (cover * MATCH_DENSE_DIV >= M) { /* dense: DIFF bits */               \
        MATCH_YBITS(F);                                                        \
        const uint64_t *const y = F##_YBUF;                                    \
        size_t from = 0; /* DIFF bits below `from` are done */                 \
        for (size_t wi = from >> 6; wi < nwM; wi++) {                          \
          if (wi < (from >> 6))                                                \
            continue;                                                          \
          const uint64_t yw = y[wi];                                           \
          const uint64_t yp = (yw << 1) | (wi ? y[wi - 1] >> 63 : 0);          \
          uint64_t dw = inner[wi] & (yw ^ yp);                                 \
          if (wi == (from >> 6))                                               \
            dw &= ~(uint64_t)0 << (from & 63);                                 \
          while (dw) {                                                         \
            const size_t i = (wi << 6) + CTZ64(dw);                            \
            size_t wb = wi; /* run start: after the last 0 of INNER below i */ \
            uint64_t zb = ~inner[wb] & (((uint64_t)1 << (i & 63)) - 1);        \
            while (!zb) /* INNER bit 0 is 0: terminates */                     \
              zb = ~inner[--wb];                                               \
            const size_t p = (wb << 6) + 64 - (size_t)__builtin_clzll(zb);     \
            size_t wq = wi; /* run end: first 0 of INNER above i */            \
            uint64_t zq = ~inner[wq] & (~(uint64_t)0 << (i & 63));             \
            while (!zq) /* the zero slack word ends it */                      \
              zq = ~inner[++wq];                                               \
            const size_t q = (wq << 6) + CTZ64(zq);                            \
            const size_t lo = p - 1, sz = q - p + 1;                           \
            const pbidx_t *const ab = a + lo;                                  \
            const size_t ones = bits_count(y, lo, lo + sz);                    \
            for (size_t u = 0; u < sz; u++)                                    \
              yb[u] = (uint8_t)BIT(y, lo + u);                                 \
            MATCH_LONG_EMIT(F);                                                \
            from = q;                                                          \
            if (wq != wi)                                                      \
              break;                                                           \
            dw &= ~(uint64_t)0 << (q & 63);                                    \
          }                                                                    \
        }                                                                      \
        return;                                                                \
      }                                                                        \
    }                                                                          \
    /* final, or sparse: iterate the runs of INNER */                          \
    size_t wi = 0;                                                             \
    uint64_t cur = inner[0];                                                   \
    for (;;) {                                                                 \
      while (!cur) {                                                           \
        if (++wi == nw)                                                        \
          return;                                                              \
        cur = inner[wi];                                                       \
      }                                                                        \
      const size_t p = (wi << 6) + CTZ64(cur);                                 \
      uint64_t z = ~cur & (~(uint64_t)0 << (p & 63));                          \
      while (!z) /* ends at the latest in the zero slack word */               \
        z = ~inner[++wi];                                                      \
      const size_t q = (wi << 6) + CTZ64(z);                                   \
      cur = inner[wi] & (~(uint64_t)0 << (q & 63));                            \
      const size_t lo = p - 1, sz = q - p + 1; /* block [lo, lo + sz) */       \
      const pbidx_t *const ab = a + lo;                                        \
      if (final) {                                                             \
        mrec_t *restrict const r = mslot_reserve(s, sz * (sz - 1) / 2);        \
        size_t n = 0;                                                          \
        for (size_t u = 0; u + 1 < sz; u++) {                                  \
          const uint32_t au = ab[u];                                           \
          uint32_t run = 0;                                                    \
          for (size_t v = u + 1; v < sz; v++) {                                \
            const uint32_t st = F##_START(lo + v);                             \
            run = st > run ? st : run;                                         \
            r[n].a = au, r[n].b = ab[v], r[n].start = run;                     \
            n++;                                                               \
          }                                                                    \
        }                                                                      \
        s->n += n;                                                             \
        continue;                                                              \
      }                                                                        \
      size_t ones = 0; /* sparse: gather y of this block only */               \
      for (size_t u = 0; u < sz; u++) {                                        \
        const unsigned yv = F##_YAT(lo + u, ab[u]) & 1u;                       \
        yb[u] = (uint8_t)yv;                                                   \
        ones += yv;                                                            \
      }                                                                        \
      if (ones == 0 || ones == sz) /* nobody breaks at k */                    \
        continue;                                                              \
      MATCH_LONG_EMIT(F);                                                      \
    }                                                                          \
  }

/* ---- Algorithm 4: set-maximal matches -----------------------------------
 * Durbin's per-i scan (pbwtMatch.c matchMaximalWithin), with the sentinels
 * replaced by bounds:
 *   lo = i;  if len(i) >= len(i+1): while lo > 0 && len(lo) >= len(i):
 *                                     if !final && y[lo-1] == y[i]: next i
 *                                     lo--
 *   hi = i+1; if len(i) <= len(i+1): while hi < M && len(hi) >= len(i+1):
 *                                     if !final && y[hi] == y[i]: next i
 *                                     hi++
 *   emit (a[i], a[j], start(i))   for j in [lo, i)    if len(i) > 0
 *   emit (a[i], a[j], start(i+1)) for j in (i, hi)    if len(i+1) > 0
 * Almost every i fails at its first examined neighbour, so that test is done
 * 64 positions at a time on bitsets first:
 *   GE[i] = len(i) >= len(i+1)   (first loop taken; i=0 -> 0, i=M-1 -> 1)
 *   LE[i] = len(i) <= len(i+1)   (second loop taken; i=0 -> 1, i=M-1 -> 0)
 *   POS[i] = len(i) > 0 | len(i+1) > 0   (otherwise nothing is emitted)
 *   EQP[i] = y[i] == y[i-1],  EQN[i] = y[i] == y[i+1]
 *   CAND = final ? POS : POS & ~((GE & EQP) | (LE & EQN))
 * and the scans run only for the set bits of CAND (ctz).  The record count of
 * a candidate is known after its scans: reserved once, then plain stores. */
#define MATCH_SETMAX_KERNEL(F, SFX)                                            \
  void match_setmax_##F##_##SFX(const mctx_t *ctx, mscratch_t *x, mslot_t *s,  \
                                size_t M, uint32_t k, int final,               \
                                const pbidx_t *a, const pbidx_t *d,            \
                                F##_CPARAMS) {                                 \
    (void)ctx;                                                                 \
    s->k = k;                                                                  \
    if (M < 2)                                                                 \
      return;                                                                  \
    const size_t nw = x->nw, M1 = M - 1, nwM = (M + 63) >> 6;                  \
    uint64_t *const ge = x->ge, *const le = x->le, *const pos = x->pos;        \
    const uint64_t *const y = F##_YBUF;                                        \
    /* positions [0, M-1): len(i) and len(i+1) are both real except at i=0 */  \
    size_t w0 = 0;                                                             \
    AVX2_ONLY({                                                                \
      const __m256i kv = F##_VKV;                                              \
      for (; w0 < (M1 >> 6); w0++) {                                           \
        uint64_t g = 0, l = 0, o = 0;                                          \
        for (unsigned j = 0; j < 8; j++) {                                     \
          const pbidx_t *dp = d + (w0 << 6) + 8 * j;                           \
          const __m256i dc = LDU(dp), dn = LDU(dp + 1);                        \
          g |= (uint64_t)F##_VGE(dc, dn) << (8 * j);                           \
          l |= (uint64_t)F##_VLE(dc, dn) << (8 * j);                           \
          o |= (uint64_t)F##_VPOS(dc, dn, kv) << (8 * j);                      \
        }                                                                      \
        ge[w0] = g, le[w0] = l, pos[w0] = o;                                   \
      }                                                                        \
    })                                                                         \
    MATCH_BITS3(ge, le, pos, w0, M1, nw, F##_LEN_GE(i, i + 1),                 \
                F##_LEN_GE(i + 1, i), F##_LEN_POS(i) | F##_LEN_POS(i + 1));    \
    /* virtual sentinels len(0) = len(M) = -1 */                               \
    ge[0] &= ~(uint64_t)1;                                                     \
    le[0] |= 1;                                                                \
    pos[0] = (pos[0] & ~(uint64_t)1) | (uint64_t)F##_LEN_POS(1);               \
    {                                                                          \
      const uint64_t bm = (uint64_t)1 << (M1 & 63);                            \
      ge[M1 >> 6] |= bm;                                                       \
      le[M1 >> 6] &= ~bm;                                                      \
      pos[M1 >> 6] =                                                           \
          (pos[M1 >> 6] & ~bm) | ((uint64_t)F##_LEN_POS(M1) << (M1 & 63));    \
    }                                                                          \
    if (!final)                                                                \
      MATCH_YBITS(F);                                                          \
    for (size_t wi = 0; wi < nwM; wi++) {                                      \
      uint64_t cand = pos[wi];                                                 \
      if (!final) {                                                            \
        const uint64_t yw = y[wi];                                             \
        const uint64_t yp = (yw << 1) | (wi ? y[wi - 1] >> 63 : 0);            \
        const uint64_t yn = (yw >> 1) | (y[wi + 1] << 63);                     \
        cand &= ~((ge[wi] & ~(yw ^ yp)) | (le[wi] & ~(yw ^ yn)));              \
      }                                                                        \
      while (cand) {                                                           \
        const size_t i = (wi << 6) + CTZ64(cand);                              \
        cand &= cand - 1;                                                      \
        const unsigned yi = final ? 0u : BIT(y, i);                            \
        size_t lo = i, hi = i + 1;                                             \
        if (BIT(ge, i)) {                                                      \
          while (lo > 0 && F##_LEN_GE(lo, i)) {                                \
            if (!final && BIT(y, lo - 1) == yi)                                \
              goto next;                                                       \
            lo--;                                                              \
          }                                                                    \
        }                                                                      \
        if (BIT(le, i)) {                                                      \
          while (hi < M && F##_LEN_GE(hi, i + 1)) {                            \
            if (!final && BIT(y, hi) == yi)                                    \
              goto next;                                                       \
            hi++;                                                              \
          }                                                                    \
        }                                                                      \
        {                                                                      \
          /* lo < i implies i >= 1, hi > i+1 implies i+1 <= M-1 */             \
          const size_t n1 = (lo < i && F##_LEN_POS(i)) ? i - lo : 0;           \
          const size_t n2 =                                                    \
              (hi > i + 1 && F##_LEN_POS(i + 1)) ? hi - i - 1 : 0;             \
          if (n1 + n2) {                                                       \
            mrec_t *restrict const r = mslot_reserve(s, n1 + n2);              \
            const uint32_t ai = a[i];                                          \
            if (n1) {                                                          \
              const uint32_t st = F##_START(i);                                \
              for (size_t j = 0; j < n1; j++)                                  \
                r[j].a = ai, r[j].b = a[lo + j], r[j].start = st;              \
            }                                                                  \
            if (n2) {                                                          \
              const uint32_t st = F##_START(i + 1);                            \
              for (size_t j = 0; j < n2; j++)                                  \
                r[n1 + j].a = ai, r[n1 + j].b = a[i + 1 + j],                  \
                r[n1 + j].start = st;                                          \
            }                                                                  \
            s->n += n1 + n2;                                                   \
          }                                                                    \
        }                                                                      \
      next:;                                                                   \
      }                                                                        \
    }                                                                          \
  }

MATCH_LONG_KERNEL(S, bytes)
MATCH_LONG_KERNEL(L, words)
MATCH_LONG_KERNEL(P, ybits)
MATCH_SETMAX_KERNEL(S, bytes)
MATCH_SETMAX_KERNEL(L, words)
MATCH_SETMAX_KERNEL(P, ybits)

/* ---- fillpar block slots -------------------------------------------------
 */

/* MATCH lines of records [r0, r0 + m) of block slot b, column by column, from
 * p; returns the end.  Each column piece is formatted by mslot_format on a
 * view slot over the records and the text at p (txtcap = SIZE_MAX: it never
 * reallocates), i.e. by mfmt_records with the piece's k.  The pieces are back
 * to back, so the stores stay below p + 61 (m - 1) + 66 as for one
 * mfmt_records call (see there): the same buffer bounds hold.  (Not a direct
 * mfmt_records call: a further reference to it, even its address, makes GCC
 * stop inlining it into the linear -w writer, mwbg_main.) */
static char *__attribute__((noinline))
mbfmt_range(char *p, const mbslot_t *b, size_t r0, size_t m) {
  const size_t end = r0 + m;
  size_t i = r0, t = 0;
  while (i < end) {
    while (b->cend[t] <= i) /* skip the columns ending at or before i */
      t++;
    const size_t e = b->cend[t] < end ? b->cend[t] : end;
    mslot_t v;
    memset(&v, 0, sizeof v);
    v.rec = b->s.rec + i;
    v.n = e - i;
    v.k = b->k0 + (uint32_t)t;
    v.txt = p;
    v.txtcap = SIZE_MAX;
    mslot_format(&v);
    p += v.txtlen;
    i = e;
  }
  return p;
}

void mbslot_finish_split(const mctx_t *ctx, mscratch_t *x, mbslot_t *b) {
  mslot_t *const s = &b->s;
  if (ctx->count_only) { /* sum over columns of n_t * k_t, minus the starts */
    uint64_t nk = 0, sum = 0;
    size_t b0 = 0;
    for (uint32_t t = 0; t < b->nc; t++) {
      nk += (uint64_t)(b->cend[t] - b0) * (b->k0 + t);
      b0 = b->cend[t];
    }
    for (size_t i = 0; i < s->n; i++)
      sum += s->rec[i].start;
    x->nmatch += s->n;
    x->sumlen += nk - sum;
  } else if (s->n <= MSLOT_CHUNK) {
    mslot_txt_reserve(s);
    s->txtlen = (size_t)(mbfmt_range(s->txt, b, 0, s->n) - s->txt);
  } else {
    mslot_split(s);
  }
}

void mbslot_format_pass(mbslot_t *set, size_t n) {
  /* as mslot_format_pass: chunks of set[i] are items [cum[i], cum[i+1]) */
  long cum[n + 1];
  cum[0] = 0;
  for (size_t i = 0; i < n; i++)
    cum[i + 1] = cum[i] + set[i].s.nck;
  const long nit = cum[n];
  size_t i = 0;
#pragma omp for schedule(dynamic, 1) nowait
  for (long it = 0; it < nit; it++) {
    if (it < cum[i]) /* not assumed monotonic */
      i = 0;
    while (cum[i + 1] <= it)
      i++;
    mbslot_t *const b = &set[i];
    const size_t c = (size_t)(it - cum[i]), r0 = c * MSLOT_CHUNK;
    const size_t m = b->s.n - r0 < MSLOT_CHUNK ? b->s.n - r0 : MSLOT_CHUNK;
    char *const p = b->s.txt + r0 * LINE_MAX_BYTES;
    b->s.cklen[c] = (uint32_t)(mbfmt_range(p, b, r0, m) - p);
  }
}

void mbslot_format_chunk(mbslot_t *b, size_t c) {
  const size_t r0 = c * MSLOT_CHUNK;
  const size_t m = b->s.n - r0 < MSLOT_CHUNK ? b->s.n - r0 : MSLOT_CHUNK;
  char *const p = b->s.txt + r0 * LINE_MAX_BYTES;
  b->s.cklen[c] = (uint32_t)(mbfmt_range(p, b, r0, m) - p);
}

size_t mbslot_format_range(char *p, const mbslot_t *b, size_t r0, size_t m) {
  return (size_t)(mbfmt_range(p, b, r0, m) - p);
}

void mbslot_flush(mctx_t *ctx, mbslot_t *set, size_t n) {
  for (size_t i = 0; i < n; i++) {
    mwriter_flush_slots(ctx, &set[i].s, 1);
    mslot_trim(&set[i].s);
    set[i].nc = 0;
  }
}

/* ---- external set-maximal matches (-q) -----------------------------------
 *
 * R = M rows: panel rows have a[i] < Mp = ctx->npanel, query rows a[i] >= Mp.
 * For a query at sorted position i, the partners are panel rows only; query
 * rows are passed over (their start still folded into the running max) but
 * never checked or emitted.  Same conventions as the kernels above (start()
 * and y per form, d[0] never read, no sentinels stored).
 *   p = nearest panel row above i, su = max(start(p+1..i)) (k + 1 if none)
 *   q = nearest panel row below i, sd = max(start(i+1..q)) (k + 1 if none)
 *   s* = min(su, sd); nothing if s* >= k (no panel match of length > 0)
 *   UP   = panel rows j <= p with max(start(j+1..i)) <= s* (only if su == s*)
 *   DOWN = panel rows j >= q with max(start(i+1..j)) <= s* (only if sd == s*)
 * Not final: the query is skipped as soon as one row of UP or DOWN has
 * y == y[i] (the nearest neighbours p and q are tested first: for a query
 * between two panel rows this is Algorithm 4's first-neighbour test).
 * Otherwise (always when final) emit (a[i] - Mp, a[j], s*) for j in UP
 * ascending, then DOWN ascending.  Since su (resp. sd) == s*, the running max
 * stays s* inside a block, so extending it only tests start() <= s*.
 *
 * Queries come in runs [r0, r1) of consecutive query rows that share p = r0 -
 * 1 and q = r1: su is a prefix max over the run, sd a suffix max (in
 * x->cand), O(run).  Records per query are reserved once (upper bound: the
 * block spans, queries included) and written by compress-store.  The runs are
 * found on a QB bitset (a[i] >= Mp; AVX2 compare + movemask, 8 rows per
 * instruction, scalar MATCH_BITS twin under -DMATCH_NO_AVX2) with ctz, so a
 * column without queries nearby costs one word test per 64 rows. */
#define MATCH_SMEMQ_KERNEL(F, SFX)                                             \
  void match_smemq_##F##_##SFX(const mctx_t *ctx, mscratch_t *x, mslot_t *s,   \
                               size_t M, uint32_t k, int final,                \
                               const pbidx_t *a, const pbidx_t *d,             \
                               F##_CPARAMS) {                                  \
    s->k = k;                                                                  \
    if (M < 2 || k == 0) /* k == 0: every common suffix is empty */            \
      return;                                                                  \
    const pbidx_t Mp = ctx->npanel;                                            \
    const uint32_t miss = k + 1; /* start of a missing side: never wins */     \
    uint32_t *const sdx = x->cand;                                             \
    /* QB[i] = a[i] >= Mp (query row), words up to x->nw zeroed */             \
    const uint64_t *qb = F##_QBT; /* tracked QB (P form), or scan */          \
    const size_t nw = x->nw;                                                   \
    if (!qb) {                                                                 \
      uint64_t *const qbw = x->inner;                                          \
      size_t w0 = 0;                                                           \
      AVX2_ONLY({ /* a[i] < 2^31: signed a > Mp - 1 (Mp == 0: -1) is exact */  \
        const __m256i mv = _mm256_set1_epi32((int)Mp - 1);                     \
        for (; w0 < (M >> 6); w0++) {                                          \
          uint64_t b = 0;                                                      \
          for (unsigned j = 0; j < 8; j++)                                     \
            b |= (uint64_t)MM8(GT(LDU(a + (w0 << 6) + 8 * j), mv)) << (8 * j); \
          qbw[w0] = b;                                                         \
        }                                                                      \
      })                                                                       \
      MATCH_BITS(qbw, w0, M, nw, a[i] >= Mp);                                  \
      qb = qbw;                                                                \
    }                                                                          \
    size_t wi = 0;                                                             \
    uint64_t cur = qb[0];                                                      \
    for (;;) { /* runs [r0, r1) of QB, as Algorithm 3's runs of INNER */       \
      while (!cur) {                                                           \
        if (++wi == nw)                                                        \
          return;                                                              \
        cur = qb[wi];                                                          \
      }                                                                        \
      const size_t r0 = (wi << 6) + CTZ64(cur);                                \
      uint64_t z = ~cur & (~(uint64_t)0 << (r0 & 63));                         \
      while (!z) /* ends at the latest in the zero slack word */               \
        z = ~qb[++wi];                                                         \
      const size_t r1 = (wi << 6) + CTZ64(z);                                  \
      cur = qb[wi] & (~(uint64_t)0 << (r1 & 63));                              \
      /* run [r0, r1): p = r0 - 1 exists iff r0 > 0, q = r1 iff r1 < M */      \
      if (r1 < M) { /* sdx[u - r0] = max(start(u+1..r1)) */                    \
        uint32_t m = F##_START(r1);                                            \
        for (size_t u = r1 - 1;; u--) {                                        \
          sdx[u - r0] = m;                                                     \
          if (u == r0)                                                         \
            break;                                                             \
          const uint32_t st = F##_START(u); /* u >= 1 */                       \
          m = st > m ? st : m;                                                 \
        }                                                                      \
      } else {                                                                 \
        for (size_t u = r0; u < r1; u++)                                       \
          sdx[u - r0] = miss;                                                  \
      }                                                                        \
      uint32_t su = miss;                                                      \
      for (size_t i = r0; i < r1; i++) {                                       \
        if (r0 > 0) { /* su = max(start(r0..i)), r0 >= 1 */                    \
          const uint32_t st = F##_START(i);                                    \
          su = (i == r0 || st > su) ? st : su;                                 \
        }                                                                      \
        const uint32_t sd = sdx[i - r0];                                       \
        const uint32_t ss = su < sd ? su : sd;                                 \
        if (ss >= k) /* longest panel match is empty (or no panel row) */     \
          continue;                                                            \
        const int up = su == ss, dn = sd == ss;                                \
        const size_t p = r0 - 1, q = r1; /* valid when up / dn */              \
        size_t lo = r0, hi = r1; /* UP = [lo, p], DOWN = [q, hi) */            \
        if (!final) {                                                          \
          const unsigned yi = F##_YAT(i, a[i]) & 1u;                           \
          if ((up && (F##_YAT(p, a[p]) & 1u) == yi) ||                         \
              (dn && (F##_YAT(q, a[q]) & 1u) == yi))                           \
            continue; /* the longest match goes on at k */                     \
          if (up) {                                                            \
            lo = p;                                                            \
            for (size_t j = p; j-- > 0 && F##_START(j + 1) <= ss;) {           \
              if (a[j] < Mp && (F##_YAT(j, a[j]) & 1u) == yi)                  \
                goto next;                                                     \
              lo = j;                                                          \
            }                                                                  \
          }                                                                    \
          if (dn) {                                                            \
            hi = q + 1;                                                        \
            for (size_t j = q + 1; j < M && F##_START(j) <= ss; j++) {         \
              if (a[j] < Mp && (F##_YAT(j, a[j]) & 1u) == yi)                  \
                goto next;                                                     \
              hi = j + 1;                                                      \
            }                                                                  \
          }                                                                    \
        } else {                                                               \
          if (up) {                                                            \
            lo = p;                                                            \
            while (lo > 0 && F##_START(lo) <= ss)                              \
              lo--;                                                            \
          }                                                                    \
          if (dn) {                                                            \
            hi = q + 1;                                                        \
            while (hi < M && F##_START(hi) <= ss)                              \
              hi++;                                                            \
          }                                                                    \
        }                                                                      \
        {                                                                      \
          const size_t nu = up ? p + 1 - lo : 0, nd = dn ? hi - q : 0;         \
          mrec_t *restrict const r = mslot_reserve(s, nu + nd);                \
          const uint32_t qa = (uint32_t)(a[i] - Mp);                           \
          size_t n = 0;                                                        \
          for (size_t j = 0; j < nu; j++) {                                    \
            const uint32_t b = a[lo + j];                                      \
            r[n].a = qa, r[n].b = b, r[n].start = ss;                          \
            n += b < Mp;                                                       \
          }                                                                    \
          for (size_t j = 0; j < nd; j++) {                                    \
            const uint32_t b = a[q + j];                                       \
            r[n].a = qa, r[n].b = b, r[n].start = ss;                          \
            n += b < Mp;                                                       \
          }                                                                    \
          s->n += n;                                                           \
        }                                                                      \
      next:;                                                                   \
      }                                                                        \
    }                                                                          \
  }

MATCH_SMEMQ_KERNEL(S, bytes)
MATCH_SMEMQ_KERNEL(L, words)
MATCH_SMEMQ_KERNEL(P, ybits)

/* ---- external L-long matches (-q -L) --------------------------------------
 *
 * Algorithm 3 (MATCH_LONG_KERNEL) restricted to query x panel pairs, on the
 * -q PBWT over R = M rows (panel rows a[i] < Mp = ctx->npanel, query rows
 * a[i] >= Mp).  The blocks are the maximal runs of INNER (len >= L), as in
 * MATCH_LONG_KERNEL: every pair of a block matches with len >= L, pairs of
 * different blocks do not.  Inside a block the rows fall in four groups,
 * query / panel (q / p) x y = 0 / 1.  Not final, a pair ends at k iff its y
 * differ, so the block emits the pairings (q0 x p1) and (q1 x p0); final
 * (k == N), every query x panel pair.  Record (a[q] - Mp, a[p], start), start
 * = max(start(u+1..v)) for the sorted positions u < v of the two rows (the
 * running max of MATCH_LONG_EMIT), so each (q, p, start, k) once.
 *
 * Blocks without a query are never visited: the seeds are INNER & (QB | QB <<
 * 1) (QB[i] = a[i] >= Mp, the AVX2 compare of match_smemq, fused with the
 * INNER pass), i.e. an INNER bit of a run [p, q) whose block [p - 1, q - 1]
 * holds a query row; each seeded block is visited once (its bounds by clz /
 * ctz on INNER, then the rest of the block is skipped), the others cost only
 * the word AND.  This plays the role of Algorithm 3's dense DIFF prefilter
 * (y is gathered for the members of seeded blocks only, so there is no
 * sparse / dense choice).
 *
 * Per seeded block [lo, lo + sz):
 *  1. gather (not final): yb[u] = list of row u, 1 for (q0, p1) (isq ^ y ==
 *     1), 0 for (q1, p0), and the group counts; final: every row in list 1
 *     (the query count from QB).  No pair in either list -> next block.
 *  2. compaction, one O(sz) pass: list 1 to [0, n1), list 0 to [n1, sz) of
 *     the packed array lst (x->cand as uint64: haplotype | gap << 32), where
 *     gap = max(start()) over the raw positions after the list's previous
 *     row up to this row (a running max per list, reset when the list takes
 *     a row; mask selects, one store per row, no branch).
 *  3. per list with nq queries and np panel rows (nq, np > 0; nq * np pairs,
 *     reserved once, + 1 slack for the compress-store): every row of the
 *     smaller group walks the whole list up and then down, folding the gaps
 *     into a running max, and stores a record per step, kept iff the other
 *     row is of the other group (compress-store, MATCH_LONGQ_WALK, one
 *     loop per walking group).  The walks cost min(nq, np) * (nq + np) <= 2
 *     nq np steps, so a block costs O(sz + 2 * output).
 * Records: blocks in increasing position, list 1 then list 0, the walking
 * rows ascending, each with its partners above (ascending) then below
 * (descending).  The order depends only on the PBWT state, so it is the same
 * in every mode (S and L forms give the same values). */
#define MATCH_LONGQ_KERNEL(F, SFX)                                             \
  void match_longq_##F##_##SFX(const mctx_t *ctx, mscratch_t *x, mslot_t *s,   \
                               size_t M, uint32_t k, int final,                \
                               const pbidx_t *a, const pbidx_t *d,             \
                               F##_CPARAMS) {                                  \
    s->k = k;                                                                  \
    const uint32_t Lmin = ctx->L;                                              \
    if (k < Lmin || M < 2) /* no match can be that long yet */                 \
      return;                                                                  \
    const uint32_t kL = k - Lmin;                                              \
    (void)kL;                                                                  \
    const pbidx_t Mp = ctx->npanel;                                            \
    const size_t nw = x->nw, nwM = (M + 63) >> 6;                              \
    uint64_t *const inner = x->inner;                                          \
    const uint64_t *qb = F##_QBT; /* tracked QB (P form), or scan */          \
    uint8_t *const yb = x->yblk;                                               \
    uint64_t *const lst = (uint64_t *)(void *)x->cand; /* M + 1 entries */     \
    size_t w0 = 0;                                                             \
    if (qb) { /* INNER only */                                                 \
      AVX2_ONLY({                                                              \
        const __m256i cv = F##_VINNER_CV;                                      \
        for (; w0 < (M >> 6); w0++) {                                          \
          uint64_t b = 0;                                                      \
          for (unsigned j = 0; j < 8; j++)                                     \
            b |= (uint64_t)F##_VINNER(LDU(d + (w0 << 6) + 8 * j), cv)          \
                 << (8 * j);                                                   \
          inner[w0] = b;                                                       \
        }                                                                      \
      })                                                                       \
      MATCH_BITS(inner, w0, M, nw, F##_LEN_GE_CONST(i));                       \
    } else {                                                                   \
      uint64_t *const qbw = x->ge;                                             \
      AVX2_ONLY({ /* a[i] < 2^31: signed a > Mp - 1 is exact (as smemq) */     \
        const __m256i cv = F##_VINNER_CV;                                      \
        const __m256i mv = _mm256_set1_epi32((int)Mp - 1);                     \
        for (; w0 < (M >> 6); w0++) {                                          \
          uint64_t b = 0, bq = 0;                                              \
          for (unsigned j = 0; j < 8; j++) {                                   \
            b |= (uint64_t)F##_VINNER(LDU(d + (w0 << 6) + 8 * j), cv)          \
                 << (8 * j);                                                   \
            bq |= (uint64_t)MM8(GT(LDU(a + (w0 << 6) + 8 * j), mv)) << (8 * j); \
          }                                                                    \
          inner[w0] = b;                                                       \
          qbw[w0] = bq;                                                        \
        }                                                                      \
      })                                                                       \
      MATCH_BITS(inner, w0, M, nw, F##_LEN_GE_CONST(i));                       \
      MATCH_BITS(qbw, w0, M, nw, a[i] >= Mp);                                  \
      qb = qbw;                                                                \
    }                                                                          \
    inner[0] &= ~(uint64_t)1; /* len(0) is the virtual -1 */                   \
    size_t from = 0; /* seeds below `from` are done */                         \
    for (size_t wi = 0; wi < nwM; wi++) {                                      \
      if (wi < (from >> 6))                                                    \
        continue;                                                              \
      const uint64_t qw = qb[wi];                                              \
      uint64_t sw =                                                            \
          inner[wi] & (qw | (qw << 1) | (wi ? qb[wi - 1] >> 63 : 0));          \
      if (wi == (from >> 6))                                                   \
        sw &= ~(uint64_t)0 << (from & 63);                                     \
      while (sw) {                                                             \
        const size_t i = (wi << 6) + CTZ64(sw);                                \
        size_t wb = wi; /* run start: after the last 0 of INNER below i */     \
        uint64_t zb = ~inner[wb] & (((uint64_t)1 << (i & 63)) - 1);            \
        while (!zb) /* INNER bit 0 is 0: terminates */                         \
          zb = ~inner[--wb];                                                   \
        const size_t p = (wb << 6) + 64 - (size_t)__builtin_clzll(zb);         \
        size_t wq = wi; /* run end: first 0 of INNER above i */                \
        uint64_t zq = ~inner[wq] & (~(uint64_t)0 << (i & 63));                 \
        while (!zq) /* the zero slack word ends it */                          \
          zq = ~inner[++wq];                                                   \
        const size_t q = (wq << 6) + CTZ64(zq);                                \
        const size_t lo = p - 1, sz = q - p + 1; /* block [lo, lo + sz) */     \
        const pbidx_t *restrict const ab = a + lo;                             \
        size_t n1, nq1, nq; /* list 1 rows, its queries; block queries */      \
        if (final) {                                                           \
          memset(yb, 1, sz);                                                   \
          n1 = sz;                                                             \
          nq1 = nq = bits_count(qb, lo, lo + sz);                              \
        } else {                                                               \
          uint8_t *restrict const ybr = yb;                                    \
          n1 = nq1 = nq = 0;                                                   \
          for (size_t u = 0; u < sz; u++) {                                    \
            const uint32_t h = ab[u];                                          \
            const unsigned isq = h >= Mp;                                      \
            const unsigned c = isq ^ (F##_YAT(lo + u, h) & 1u);                \
            ybr[u] = (uint8_t)c;                                               \
            n1 += c;                                                           \
            nq1 += isq & c;                                                    \
            nq += isq;                                                         \
          }                                                                    \
        }                                                                      \
        const size_t n0 = sz - n1, nq0 = nq - nq1;                             \
        if (nq1 * (n1 - nq1) + nq0 * (n0 - nq0)) {                             \
          /* 2. compaction: list 1 at [0, n1), list 0 at [n1, sz) */           \
          uint64_t *restrict const lr = lst;                                   \
          const uint8_t *restrict const ybr = yb;                              \
          size_t i1, i0;                                                       \
          uint32_t g1 = 0, g0 = 0; /* running max since the list's last row */ \
          {                        /* row 0: no gap (start(lo) is outside) */  \
            const unsigned c = ybr[0];                                         \
            lr[c ? 0 : n1] = (uint64_t)ab[0];                                  \
            i1 = c;                                                            \
            i0 = n1 + (c ^ 1u);                                                \
          }                                                                    \
          for (size_t u = 1; u < sz; u++) { /* masks: GCC made ?: a branch */ \
            const uint32_t st = F##_START(lo + u); /* lo + u >= 1 */           \
            g1 = st > g1 ? st : g1;                                            \
            g0 = st > g0 ? st : g0;                                            \
            const uint32_t c = ybr[u], m = 0u - c; /* m: ~0 iff list 1 */      \
            const size_t ix = i0 ^ ((i0 ^ i1) & ((size_t)0 - c));              \
            lr[ix] = (uint64_t)ab[u] | (uint64_t)((g1 & m) | (g0 & ~m)) << 32; \
            i1 += c;                                                           \
            i0 += c ^ 1u;                                                      \
            g1 &= ~m;                                                          \
            g0 &= m;                                                           \
          }                                                                    \
          /* 3. pairs of each list */                                          \
          for (unsigned l = 0; l < 2; l++) {                                   \
            const size_t ln = l ? n0 : n1, lq = l ? nq0 : nq1, lp = ln - lq;   \
            if (!lq || !lp)                                                    \
              continue;                                                        \
            const uint64_t *restrict const lv = lst + (l ? n1 : 0);            \
            mrec_t *restrict const r = mslot_reserve(s, lq * lp + 1);          \
            size_t n = 0;                                                      \
            if (lq <= lp) /* the queries walk */                               \
              MATCH_LONGQ_WALK(hu >= Mp, hu - Mp, hv, hv < Mp);                \
            else /* the panel rows walk */                                     \
              MATCH_LONGQ_WALK(hu < Mp, hv - Mp, hu, hv >= Mp);                \
            s->n += n;                                                         \
          }                                                                    \
        }                                                                      \
        from = q;                                                              \
        if (wq != wi)                                                          \
          break;                                                               \
        sw &= ~(uint64_t)0 << (q & 63);                                        \
      }                                                                        \
    }                                                                          \
  }

/* The pairs of one list lv[0, ln) (MATCH_LONGQ_KERNEL step 3; expanded
 * where the kernels below are instantiated): every row u
 * with WHO (a test of hu) walks the list up, then down, folding the gaps into
 * run, and stores the record (RA, RB, run) per step (hv = the other row),
 * kept iff KEEP (a test of hv): compress-store into r[n], no branch. */
#define MATCH_LONGQ_WALK(WHO, RA, RB, KEEP)                                    \
  do {                                                                         \
    for (size_t u = 0; u < ln; u++) {                                          \
      const uint32_t hu = (uint32_t)lv[u];                                     \
      if (!(WHO))                                                              \
        continue;                                                              \
      uint32_t run = 0;                                                        \
      for (size_t v = u + 1; v < ln; v++) { /* partners above */               \
        const uint64_t e = lv[v];                                              \
        const uint32_t g = (uint32_t)(e >> 32), hv = (uint32_t)e;              \
        run = g > run ? g : run;                                               \
        r[n].a = (RA), r[n].b = (RB), r[n].start = run;                        \
        n += (KEEP);                                                           \
      }                                                                        \
      run = 0;                                                                 \
      for (size_t v = u; v > 0; v--) { /* partners below */                    \
        const uint32_t g = (uint32_t)(lv[v] >> 32);                            \
        const uint32_t hv = (uint32_t)lv[v - 1];                               \
        run = g > run ? g : run;                                               \
        r[n].a = (RA), r[n].b = (RB), r[n].start = run;                        \
        n += (KEEP);                                                           \
      }                                                                        \
    }                                                                          \
  } while (0)

MATCH_LONGQ_KERNEL(S, bytes)
MATCH_LONGQ_KERNEL(L, words)
MATCH_LONGQ_KERNEL(P, ybits)
