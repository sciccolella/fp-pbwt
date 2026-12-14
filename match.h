/* vim: set ft=c */
#ifndef MATCH_H
#define MATCH_H

/*
 * Within-panel match reporting (Durbin 2014, Algorithms 3 and 4) for
 * fp-pbwt-bcf.  Compiled into the BCF binary only.
 *
 *   -L LEN : Algorithm 3, every pairwise maximal match of length >= LEN
 *   -S     : Algorithm 4, set-maximal matches (ordered pairs, as in `pbwt`)
 *
 * Output (one line per match, canonical `pbwt -maxWithin` text):
 *   MATCH\t<hapA>\t<hapB>\t<start>\t<end>\t<len>\n
 * end is exclusive, len = end - start, hap = 2*sample + allele, columns are
 * 0-based record indices.
 *
 * Data flow: a kernel scans one column's PBWT state and appends fixed-size
 * binary records (mrec_t) to an mslot_t; end (= k) is implicit per column.
 * The thread that produced a column then either counts the records (-c) or
 * formats them to text in the slot, and a single writer appends the slot
 * text to the output stream in column order.
 */

#include "pbidx.h"
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error match.h formatter assumes a little-endian target
#endif

/* MATCH_SMEMQ (-q): set-maximal matches of each query row against the panel
 * rows only (external SMEMs, as `pbwt -matchDynamic`).
 * MATCH_LONGQ (-q -L LEN): every maximal match of length >= LEN between a
 * query row and a panel row (external L-long matches; Algorithm 3 restricted
 * to query x panel pairs).  The -q modes are the values >= MATCH_SMEMQ. */
enum {
  MATCH_NONE = 0,
  MATCH_LONG = 1,
  MATCH_SETMAX = 2,
  MATCH_SMEMQ = 3,
  MATCH_LONGQ = 4
};

typedef struct {
  int algo;          /* MATCH_NONE / _LONG / _SETMAX / _SMEMQ / _LONGQ */
  uint32_t L;        /* minimum length for MATCH_LONG and MATCH_LONGQ */
  int count_only;    /* -c: count, do not format or write */
  int nthreads;      /* -@ N: htslib decompression threads per BCF reader,
                        0 = off (default) */
  int writer;        /* -w: linear formats and writes on a background thread
                        (opt-in, one extra thread; no-op with -c) */
  int unordered;     /* -u (fillpar): text in chunks as blocks finish,
                        order of blocks not fixed; with -o a file per thread */
  int tbudget;       /* -t P (fillpar): P threads in all, 0 = off
                        (OMP_NUM_THREADS and -@ as given) */
  int htslib_read;   /* --htslib-read (fillpar): read the panel
                        through htslib, not by the team inflating it */
  const char *ofile; /* -o, NULL = stdout */
  FILE *out;         /* writer stream (NULL while count_only) */
  uint64_t nmatch;   /* totals, reduced from per-thread mscratch_t */
  uint64_t sumlen;
  const char *qpath; /* -q QUERY: external queries, NULL = off */
  pbidx_t npanel;    /* -q: panel haplotypes Mp (rows 0..Mp-1 are the panel,
                        Mp..R-1 the queries); 0 without -q */
} mctx_t;

/* one match: end is implicit (the column k of the slot) */
typedef struct {
  uint32_t a, b, start;
} mrec_t;

/* Parallel modes: a slot with more than MSLOT_CHUNK records is formatted in
 * chunks of MSLOT_CHUNK records by the whole team (mslot_split +
 * mslot_format_pass) instead of by the one thread that scanned the column. */
#ifndef MSLOT_CHUNK
#define MSLOT_CHUNK 2048
#endif

/* per-column staging: records, then the text they format to */
typedef struct {
  mrec_t *rec;
  size_t n, cap;
  char *txt;
  size_t txtlen, txtcap;
  uint32_t k;
  /* nck > 0: the text is in nck chunks, chunk c (records [c, c+1) *
   * MSLOT_CHUNK) at txt + c * MSLOT_CHUNK * LINE_MAX_BYTES (match.c),
   * cklen[c] bytes;
   * nck == 0: one piece, txt[0, txtlen) */
  uint32_t nck;
  uint32_t *cklen;
  size_t ckcap;
} mslot_t;

/* per-thread scratch for the kernels, sized for M haplotypes */
typedef struct {
  size_t M, nw;                      /* haplotypes, 64-bit words per bitset */
  uint64_t *inner, *ge, *le, *pos, *y; /* bitsets over sorted positions */
  uint32_t *cand;                    /* candidate / block position lists,
                                        2 (M + 1) entries (MATCH_LONGQ reads
                                        them as M + 1 packed uint64) */
  uint8_t *yblk;                     /* y gathered for one block */
  uint64_t nmatch, sumlen;           /* -c per-thread totals */
  /* (fillpar -q, P form only): when non-NULL, the query bitset QB of this
   * column (bit i = a[i] >= npanel, nw words, zero past M), built by the
   * caller from the tracked query positions; the -q kernels then skip their
   * scan of a.  The caller sets it before a kernel call and clears it after;
   * NULL (default, and always for the S / L forms): the kernel scans a. */
  const uint64_t *qbt;
} mscratch_t;

/* ---- command line ------------------------------------------------------ */

/* Parse -L/-S/-o/-c/-@/-w with GNU option permutation, then shift *argv so that
 * argv[0] is the program and argv[1..] the positionals.  Returns 0 or -1
 * (message already printed). */
int match_parse_args(int *argc, char ***argv, mctx_t *ctx);
/* Cross-checks against the mode name and DUMP.  Returns 0 or -1. */
int match_validate(const mctx_t *ctx, const char *mode, int do_dump);
/* Open the output stream (fully buffered) and, for text, build the
 * formatter's table for M haplotypes (match_fmt_init).  Returns 0 or -1. */
int match_open(mctx_t *ctx, size_t M);
/* Flush/close the stream; in count mode print `[matches] n=.. sumlen=..`. */
int match_close(mctx_t *ctx);

/* ---- slots, scratch ---------------------------------------------------- */

void mslot_init(mslot_t *s);
void mslot_free(mslot_t *s);
/* Ensure room for `extra` more records and return the write pointer
 * (s->rec + s->n).  Capacity is reserved once per block/candidate, never per
 * record.  Slots grow by realloc and persist across rounds. */
mrec_t *mslot_reserve(mslot_t *s, size_t extra);

void mscratch_init(mscratch_t *x, size_t M);
void mscratch_free(mscratch_t *x);
/* add a thread's -c totals into the context (call once per thread) */
void mscratch_reduce(mctx_t *ctx, mscratch_t *x);

/* ---- formatting and writing -------------------------------------------- */

/* 8 ASCII digits of x (< 1e8), most significant digit in the lowest byte,
 * computed entirely in registers (no table, no stack round trip). */
static inline uint64_t match_u8_ascii(uint32_t x) {
  uint64_t t = ((uint64_t)(x % 10000u) << 32) | (x / 10000u);
  uint64_t q = ((t * 10486u) >> 20) & 0x0000007F0000007FULL; /* t / 100 */
  t = ((t - 100u * q) << 16) | q;
  q = ((t * 103u) >> 10) & 0x000F000F000F000FULL; /* t / 10 */
  t = ((t - 10u * q) << 8) | q;
  return t + 0x3030303030303030ULL;
}

/* Branchless u32 -> ASCII: digit count from clz + table, the 16 ASCII digits
 * built in registers and shifted so the leading zeros fall off, one 16-byte
 * store.  Writes 16 bytes at p (the caller guarantees the slack) and returns
 * p + ndigits. */
static inline char *match_u32_to_ascii(char *p, uint32_t v) {
  static const uint32_t p10[10] = {1,      10,      100,      1000,      10000,
                                   100000, 1000000, 10000000, 100000000,
                                   1000000000};
  uint32_t u = v | 1; /* same digit count as v (10^k is even), and u > 0 */
  uint32_t t = ((32 - (uint32_t)__builtin_clz(u)) * 1233) >> 12;
  uint32_t nd = t + 1 - (u < p10[t]);
  uint32_t hi = v / 100000000u, lo = v - hi * 100000000u; /* hi < 43 */
  unsigned __int128 s = ((unsigned __int128)match_u8_ascii(lo) << 64) |
                        match_u8_ascii(hi); /* 16 chars, number right-aligned */
  s >>= 8 * (16 - nd);
  memcpy(p, &s, 16);
  return p + nd;
}

/* Haplotype text table of the formatter: "<h>\t" for h < M, built once when
 * M <= MATCH_HAPTAB_MAX (else, or before it is built, every number goes
 * through match_u32_to_ascii).  After match_fmt_init(M) every record
 * formatted must have a, b < M (true for the kernels' records, M = nrow).
 * Called by match_open / match_close; public for the tests. */
void match_fmt_init(size_t M);
void match_fmt_free(void);
/* Format all records of the slot to text (MATCH lines) into s->txt. */
void mslot_format(mslot_t *s);
/* -c: accumulate nmatch and sumlen = sum(end - start) into the scratch. */
void mslot_count(mscratch_t *x, const mslot_t *s);
/* Append the slot text to the output stream. */
void mwriter_write(mctx_t *ctx, const mslot_t *s);
/* Write the slots in order and reset them. */
void mwriter_flush_slots(mctx_t *ctx, mslot_t *slots, size_t n);
/* Per-column epilogue: count (-c) or format (text), run by the thread that
 * produced the column.  Does not write. */
void mslot_finish(const mctx_t *ctx, mscratch_t *x, mslot_t *s);
/* Parallel modes' epilogue: as mslot_finish, except that a slot with more
 * than MSLOT_CHUNK records is only split (text buffer sized, nck set); its
 * chunks are then formatted by mslot_format_pass. */
void mslot_finish_split(const mctx_t *ctx, mscratch_t *x, mslot_t *s);
/* Called by every thread of the team (orphaned `omp for nowait`, dynamic):
 * formats the chunks of the split slots among set[0..n), n <= 64.  No
 * barrier at the end: the caller must pass one before the slots are written
 * or reused, and must not change set[*].nck / n until then. */
void mslot_format_pass(mslot_t *set, size_t n);
/* Sequential convenience: finish + write + reset. */
void match_emit(mctx_t *ctx, mscratch_t *x, mslot_t *s);

/* ---- linear -w: background writer thread --------------------------------
 * Opt-in (one thread more than linear's one).  The scan appends the records
 * of consecutive columns to one batch slot (the kernels append, never reset)
 * and calls mwbg_column after each column's kernel; a batch of at least
 * MWBG_BATCH records is handed to the writer thread, which formats it column
 * by column and writes it, in order, while the scan fills the other batch
 * (double buffering).  Same bytes, same order as match_emit per column. */
typedef struct mwbg mwbg_t;
/* Start the writer on ctx->out (open, text mode).  NULL if the thread cannot
 * be created (message printed; the caller writes from its own thread). */
mwbg_t *mwbg_start(mctx_t *ctx);
/* The slot the kernels append to now. */
mslot_t *mwbg_slot(mwbg_t *w);
/* After the kernel of column k (which appended to mwbg_slot): closes the
 * column, may hand the batch off.  Returns the slot for the next column, or
 * NULL once the writer has failed (stop scanning and call mwbg_finish). */
mslot_t *mwbg_column(mwbg_t *w, uint32_t k);
/* Hand off the rest, stop and join the writer, free it.  Returns 0, or -1
 * after printing the write error. */
int mwbg_finish(mwbg_t *w);

/* ---- kernels (match.c documents the algorithms and the S/L rewrites) -----
 * Scan the PBWT state before column k (k == N: the final step) and append
 * the matches to the slot.  S = start-form d (len = k - d), column given as
 * bytes indexed by haplotype; L = LCP-form d (len = d), column given as bit t
 * of 64-bit words indexed by haplotype (w unused when final).  Sets s->k = k
 * and appends to s (does not reset it).  Never writes the state arrays.
 * x must come from mscratch_init(x, M) with the same M.  d[0] is never read
 * as a length (patched), d[M] never touched. */
void match_long_S_bytes(const mctx_t *ctx, mscratch_t *x, mslot_t *s, size_t M,
                        uint32_t k, int final, const pbidx_t *a,
                        const pbidx_t *d, const uint8_t *c0);
void match_long_L_words(const mctx_t *ctx, mscratch_t *x, mslot_t *s, size_t M,
                        uint32_t k, int final, const pbidx_t *a,
                        const pbidx_t *d, const uint64_t *w, unsigned t);
void match_setmax_S_bytes(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                          size_t M, uint32_t k, int final, const pbidx_t *a,
                          const pbidx_t *d, const uint8_t *c0);
void match_setmax_L_words(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                          size_t M, uint32_t k, int final, const pbidx_t *a,
                          const pbidx_t *d, const uint64_t *w, unsigned t);
/* -q: M = R = Mp + Q rows, rows with a[i] >= ctx->npanel are queries; records
 * (a[i] - npanel, panel haplotype, start), per query in sorted order, UP then
 * DOWN partners ascending (match.c: MATCH_SMEMQ_KERNEL). */
void match_smemq_S_bytes(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint8_t *c0);
void match_smemq_L_words(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint64_t *w, unsigned t);
/* -q -L: M = R rows as for match_smemq_*; every maximal match of length >=
 * ctx->L between a query row and a panel row that ends at k (all of them
 * when final), records (a[q] - npanel, panel haplotype, start), block by
 * block in sorted order (match.c: MATCH_LONGQ_KERNEL). */
void match_longq_S_bytes(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint8_t *c0);
void match_longq_L_words(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint64_t *w, unsigned t);
/* P = S-form d with the column as a POSITIONAL bitset y (bit i = allele of
 * a[i]), the one the fillpar block fill makes: no y pass
 * in the kernel.  y has M / 64 + 2 words (as mscratch_t's), bits at and above
 * M are 0, the last word is 0; not read when final (NULL).  Same records, in
 * the same order, as the _S_bytes kernel on the same state and column. */
void match_long_P_ybits(const mctx_t *ctx, mscratch_t *x, mslot_t *s, size_t M,
                        uint32_t k, int final, const pbidx_t *a,
                        const pbidx_t *d, const uint64_t *y);
void match_setmax_P_ybits(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                          size_t M, uint32_t k, int final, const pbidx_t *a,
                          const pbidx_t *d, const uint64_t *y);
void match_smemq_P_ybits(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint64_t *y);
void match_longq_P_ybits(const mctx_t *ctx, mscratch_t *x, mslot_t *s,
                         size_t M, uint32_t k, int final, const pbidx_t *a,
                         const pbidx_t *d, const uint64_t *y);

/* ---- fillpar: one slot per block ----------------------------------------
 * A block slot holds the records of consecutive columns k0, k0 + 1, ...,
 * k0 + nc - 1 (nc <= MBSLOT_MAXC), appended by the kernels to s in column
 * order; cend[t] = end of column k0 + t's records in s.rec (nondecreasing,
 * cend[nc - 1] = s.n).  It is formatted to the same text layout as an
 * mslot_t (one piece, or nck chunks of MSLOT_CHUNK records, a chunk may span
 * columns), so the writer is the same one: mwriter_flush_slots(ctx, &b->s,
 * 1).  Text and -c totals equal those of match_emit per column. */
#define MBSLOT_MAXC 64
typedef struct {
  mslot_t s;
  uint32_t k0, nc;
  size_t cend[MBSLOT_MAXC];
} mbslot_t;
/* As mslot_finish_split, for a block slot: count (-c), or format (at most
 * MSLOT_CHUNK records), or only split (chunks formatted by mbslot_format_pass). */
void mbslot_finish_split(const mctx_t *ctx, mscratch_t *x, mbslot_t *b);
/* As mslot_format_pass, for block slots set[0..n) (any n). */
void mbslot_format_pass(mbslot_t *set, size_t n);
/* Write set[0..n) in order (text) and reset them. */
void mbslot_flush(mctx_t *ctx, mbslot_t *set, size_t n);
/* fillpar: format chunk c of a split block slot (any thread,
 * once per chunk: the work item of mbslot_format_pass). */
void mbslot_format_chunk(mbslot_t *b, size_t c);
/* -u: format records [r0, r0 + m) of a block slot into p (room for
 * m * MBSLOT_LINE_MAX bytes); returns the bytes written. */
#define MBSLOT_LINE_MAX 64
size_t mbslot_format_range(char *p, const mbslot_t *b, size_t r0, size_t m);

#endif /* MATCH_H */
