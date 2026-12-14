// vim:ft=c
#ifndef _GNU_SOURCE
#define _GNU_SOURCE /* memfd_create (the ring) */
#endif
#include "htslib/synced_bcf_reader.h"
#include "htslib/vcf.h"
#include "io.h"
#include <err.h>
#include <stdio.h>
#include <string.h>

/* -q errors: "fp-pbwt: ..." on stderr (as match.c), exit status 1 */
#define IOBCF_DIE(...)                                                         \
  do {                                                                         \
    fprintf(stderr, "fp-pbwt: " __VA_ARGS__);                                  \
    fputc('\n', stderr);                                                       \
    exit(EXIT_FAILURE);                                                        \
  } while (0)

/* checked allocation (fillpar's readers and packs) */
static void *iobcf_chk(void *p, size_t n, const char *what) {
  if (__builtin_expect(!p && n, 0))
    IOBCF_DIE("out of memory: %zu bytes for %s (the memory model is in "
              "README.md, section \"Memory\"; fewer threads, -t, need less)",
              n, what);
  return p;
}

#ifndef IOBCF_UNUSED_EXITCODE
#define IOBCF_UNUSED_EXITCODE 3
#endif

#define IOBCF_ASSUME_WELLFORMED
#ifndef IOBCF_ASSUME_WELLFORMED
#define IOBCF_WELLFORMED_CHECK(ptr)                                            \
  do {                                                                         \
    if ((ptr) == bcf_int32_vector_end)                                         \
      exit(-2);                                                                \
    if (bcf_gt_is_missing((ptr)))                                              \
      exit(-1);                                                                \
  } while (0)
#else
#define IOBCF_WELLFORMED_CHECK(ptr)
#endif
// NOTE on IOBCF_ASSUME_WELLFORMED / IOBCF_WELLFORMED_CHECK:
// Left disabled (no-op) on purpose. A real per-genotype check is two extra
// branches (a compare + a shift-and-compare) per allele, i.e. per element of
// the hottest loop in the whole BCF decode path (called 2 * nsamples times
// per record). Enabling it would both cost cycles and change behavior on
// malformed input. If this is ever enabled:
//   - On the fast native-width path in `bcf_decode_gt_row` below, `ptr` is a
//     *native-width* value (normally `int8_t`, promoted to `int` by C's
//     integer promotion rules), NOT the `int32_t` that `bcf_get_genotypes`
//     would have produced. `bcf_gt_is_missing` still works correctly at any
//     width (real missing genotype alleles are encoded as raw value 0
//     regardless of storage width), but the `== bcf_int32_vector_end` check
//     does NOT — a genuine vector-end pad byte shows up as
//     `bcf_int8_vector_end` (-127) at this width, not `bcf_int32_vector_end`.
//     Re-enabling the check on the fast path requires comparing against the
//     sentinel of the field's *actual* `fmt->type`, not always the int32 one.
//   - The fallback path (`bcf_get_genotypes`) already produces genuinely
//     int32-widened values, so the existing check is correct there as-is.

/* ---- -q QUERY: a query file read in lockstep with every panel reader -----
 *
 * htslib's synced reader cannot stream two unindexed files side by side, so
 * the pairing is done here.  iobcf_set_query() is called once by main()
 * before the first iobcf_open() (like iobcf_set_threads); NULL, the default,
 * is the code path of a build without -q.  With a query set, every
 * iobcf_open() also opens the query file (own bcf_srs_t, streaming, own -@
 * pool of the same size) and registers the pair here; iobcf_close() destroys
 * both.  The readers that serve the match/no-match drivers (fgetcoli,
 * iobcf_read_window behind fgetcoliw*r / fgetcoliwgr) then step both files
 * by one record at a time: panel GT into row[0, np), query GT into
 * row[np, np + nq), after checking that the two records are the same site.
 * Every other record reader aborts when a query is set.
 *
 * Registry: a few slots (at most two readers are open at a time today: main's
 * and a driver's prologue/scan reader), keyed by the panel reader.  Opens and
 * closes happen on the master thread; a scan reads its own reader, so the only
 * cross-thread accesses are the key/claim words, which are atomics (no lock,
 * no new imports).  Lookups scan the slots once per call (per record in
 * fgetcoli, per window in iobcf_read_window), never per haplotype; the slot
 * is not cached across calls because a closed reader's address can be
 * reused by the next bcf_sr_init(). */
static const char *iobcf_qpath = NULL;

void iobcf_set_query(const char *qpath) { iobcf_qpath = qpath; }

typedef struct {
  bcf_srs_t *p;           /* key: the panel reader, NULL = free (atomic) */
  int used;               /* slot claimed (atomic) */
  bcf_srs_t *q;           /* its query reader */
  bcf_hdr_t *phdr, *qhdr; /* fixed for the life of the pair (no re-open) */
  int pgt, qgt;           /* GT format ids, one per header: the two-header
                             form of bcf_decode_gt_row's cache */
  size_t np, nq;          /* haplotypes in panel / query */
  size_t rec;             /* records read so far (error messages) */
  int prid, qrid;         /* contigs last checked (names compared on change) */
} iobcf_pair_t;

#define IOBCF_MAXPAIRS 8
static iobcf_pair_t iobcf_pairs[IOBCF_MAXPAIRS];

static iobcf_pair_t *iobcf_pair_find(const bcf_srs_t *sr) {
  for (int i = 0; i < IOBCF_MAXPAIRS; i++)
    if (__atomic_load_n(&iobcf_pairs[i].p, __ATOMIC_ACQUIRE) == sr)
      return &iobcf_pairs[i];
  IOBCF_DIE("internal error: BCF reader without its -q query reader");
}

void fgetrc(void *fd, size_t *nr, size_t *nc) {
  // bcf_srs_t *sr = bcf_sr_init();
  // bcf_sr_add_reader(sr, ((bcf_srs_t *)fd)->readers[0].fname);
  // bcf_hdr_t *hdr = sr->readers[0].header;

  bcf_hdr_t *hdr = ((bcf_srs_t *)fd)->readers[0].header;

  *nr = bcf_hdr_nsamples(hdr) * 2;
  if (iobcf_qpath) /* rows Mp..R-1 are the query haplotypes */
    *nr += iobcf_pair_find(fd)->nq;
  *nc = -1;

  // // NOTE: maybe some parts might be rewritten to avoid doing this,
  // // however there is not much overhead. For chr10 it takes ~5 secs
  // while (bcf_sr_next_line(sr)) {
  //   (*nc)++;
  // }
  //
  // bcf_sr_destroy(sr);
}

/* ---- strict genotypes ----------------------------------------------------
 * Every mode reads a record as 2 * nsamples haplotypes with allele 0 or 1.
 * Anything else (an allele > 1 of a multiallelic record, a missing allele,
 * a haploid or other non-diploid genotype, no GT field) is an error with the
 * record's CHROM:POS, the sample, the haplotype and what was found, instead of
 * a silent wrong answer.  Cost on clean panels: none.  The hot paths already
 * detect any byte outside {0, 1} (the fused int8 decode, iobcf_pack_bitrow)
 * and leave for a fallback; the checks below run only in those fallbacks and
 * in the decode branch for non-int8 / non-diploid encodings.  Not covered:
 * the byte-per-haplotype readers of the non-window modes (fgetcoli /
 * bfgetcoln: linear, blockpar, stagpar without -q, int8 diploid records),
 * whose decode loop has no such test; adding one would cost a compare per
 * haplotype there, so they do not check (see README). */
static void __attribute__((noreturn, cold, noinline))
iobcf_gt_die(const bcf_hdr_t *hdr, bcf1_t *line, size_t j, const char *which,
             const char *found_fmt, long found_val) {
  const int ns = bcf_hdr_nsamples(hdr);
  char found[160], who[400] = "";
  snprintf(found, sizeof found, found_fmt, found_val);
  if (j != SIZE_MAX && j / 2 < (size_t)ns)
    snprintf(who, sizeof who, "sample %s, haplotype %zu: ", hdr->samples[j / 2], j % 2 + 1);
  IOBCF_DIE("%s record %s:%lld (%d alleles): %s%s; every genotype must be "
            "diploid with allele 0 or 1 (biallelic sites, no missing calls).  "
            "Prepare the file first, e.g. `bcftools view -m2 -M2 -v snps` "
            "(biallelic SNPs) or `bcftools norm -m-` (split multiallelic "
            "records), and impute / phase missing genotypes",
            which, bcf_hdr_id2name(hdr, line->rid), (long long)line->pos + 1,
            (int)line->n_allele, who, found);
}

/* The record's GT, read again through htslib to say what haplotype j holds */
static void __attribute__((noreturn, cold, noinline))
iobcf_gt_explain(bcf_hdr_t *hdr, bcf1_t *line, size_t n, size_t j,
                 const char *which) {
  int32_t *gt = NULL;
  int ngt = 0;
  const int ns = bcf_hdr_nsamples(hdr);
  const int r = bcf_get_genotypes(hdr, line, &gt, &ngt);
  if (r <= 0)
    iobcf_gt_die(hdr, line, SIZE_MAX, which, "no GT field%.0ld", 0);
  if (ns <= 0 || r != 2 * ns) {
    const long pl = ns > 0 ? r / ns : 0;
    iobcf_gt_die(hdr, line, SIZE_MAX, which, "%ld alleles per sample (need 2)", pl);
  }
  (void)n;
  const int32_t v = gt[j];
  if (v == bcf_int32_vector_end)
    iobcf_gt_die(hdr, line, j, which, "haploid genotype%.0ld (need 2 alleles)", 0);
  if (bcf_gt_is_missing(v))
    iobcf_gt_die(hdr, line, j, which, "missing allele%.0ld", 0);
  iobcf_gt_die(hdr, line, j, which, "allele %ld (multiallelic record)",
               (long)bcf_gt_allele(v));
}

/* Fallback paths only: die on the first haplotype of row[0, n) outside {0,1} */
static void __attribute__((noinline))
iobcf_gt_strict(bcf_hdr_t *hdr, bcf1_t *line, const uint8_t *row, size_t n,
                const char *which) {
  for (size_t j = 0; j < n; j++)
    if (row[j] > 1)
      iobcf_gt_explain(hdr, line, n, j, which);
}

// Decode one BCF record's GT field into `out[n]` (`n` = 2 * nsamples, one
// byte per haplotype allele, same values `bcf_gt_allele()` would produce).
//
// Fast path: read the raw `bcf_fmt_t` for "GT" and decode `fmt->p` directly
// in its native on-disk width, skipping the int32 expansion that
// `bcf_get_genotypes()` (== `bcf_get_format_values(..., BCF_HT_INT)`) always
// performs regardless of source width. `bcf_get_fmt_id()` calls
// `bcf_unpack(line, BCF_UN_FMT)` internally (unavoidable — any FORMAT field
// access needs the per-record FMT block decoded), but does not additionally
// expand every genotype to int32.
//
// The GT format tag id is cached across calls (thread-local) to avoid the
// per-call khash string lookup overhead of bcf_get_fmt(). The cache is
// invalidated if the header pointer changes (which happens when fgetcolwgri
// re-opens a BCF file).
//
// This fast path is only taken for the common case: biallelic, diploid,
// BCF_BT_INT8-encoded GT (which is what typical phase3-scale panels with a
// few thousand samples use). Anything else (multiallelic — more bits needed
// per genotype means htslib promotes to BCF_BT_INT16/32 — or non-diploid
// ploidy, fmt->n != 2) falls back to the original `bcf_get_genotypes()` path
// so those records still decode correctly.
//
// The body is split out (bcf_decode_gt_fmt, given the record's GT bcf_fmt_t)
// so that the -q pair step can pass the GT field it has already looked up
// with the GT id of its own header, instead of thrashing the one-header cache
// by alternating panel and query records.
static inline __attribute__((always_inline)) void
bcf_decode_gt_fmt(bcf_hdr_t *hdr, bcf1_t *line, bcf_fmt_t *fmt, size_t n,
                  uint8_t *restrict out) {
  if (fmt && fmt->type == BCF_BT_INT8 && fmt->n == 2) {
    uint8_t *p = fmt->p;
    for (size_t i = 0; i < n / 2; i++) {
      int8_t a0 = (int8_t)p[0];
      int8_t a1 = (int8_t)p[1];
      IOBCF_WELLFORMED_CHECK(a0);
      out[2 * i] = (uint8_t)bcf_gt_allele(a0);

      IOBCF_WELLFORMED_CHECK(a1);
      out[2 * i + 1] = (uint8_t)bcf_gt_allele(a1);

      p += fmt->size;
    }
    return;
  }

  // Fallback: multiallelic / non-diploid / wider-than-int8 GT encoding.
  // `gt_arr`/`ngt_arr` persist across calls (thread-local) instead of being
  // malloc'd and freed per record — see the "hoisted genotype buffer" note
  // at the top of this file.
  static __thread int32_t *gt_arr = NULL;
  static __thread int ngt_arr = 0;
  /* no GT, or not 2 alleles per sample (haploid / polyploid): an error
   * (the loop below would read past the values or misplace them) */
  if (bcf_get_genotypes(hdr, line, &gt_arr, &ngt_arr) != (int)n)
    iobcf_gt_explain(hdr, line, n, 0, "the");

  for (size_t i = 0; i < n / 2; i++) {
    int32_t *ptr = gt_arr + i * 2;
    IOBCF_WELLFORMED_CHECK(ptr[0]);
    out[2 * i] = bcf_gt_allele(ptr[0]);

    IOBCF_WELLFORMED_CHECK(ptr[1]);
    out[2 * i + 1] = bcf_gt_allele(ptr[1]);
  }
}

static inline void bcf_decode_gt_row(bcf_hdr_t *hdr, bcf1_t *line, size_t n,
                                      uint8_t *restrict out) {
  // Cached GT format tag id; invalidated if header pointer changes.
  // Thread-local because fgetcolwgri calls this concurrently from stagpar lanes.
  static __thread int gt_fmt_id = -1;
  static __thread const bcf_hdr_t *gt_hdr_cache = NULL;

  // Recompute the GT format id if the header changed (e.g., file re-open in fgetcolwgri).
  if (hdr != gt_hdr_cache) {
    gt_fmt_id = bcf_hdr_id2int(hdr, BCF_DT_ID, "GT");
    gt_hdr_cache = hdr;
  }

  bcf_decode_gt_fmt(hdr, line, bcf_get_fmt_id(line, gt_fmt_id), n, out);
}

/* -q: one lockstep step.  Reads the next record of the panel and of the
 * query, checks they are the same site, and decodes panel GT into
 * row[0, np), query GT into row[np, np + nq).  Returns 0 at the end of both
 * files; one file ending before the other, or any site difference, is a
 * fatal error (record index = 0-based position in both files). */
static void __attribute__((noreturn))
iobcf_pair_mismatch(const iobcf_pair_t *pr, const bcf1_t *pl, const bcf1_t *ql,
                    const char *what) {
  fprintf(stderr,
          "fp-pbwt: -q: record %zu differs between panel and query (%s): "
          "panel %s:%lld",
          pr->rec, what, bcf_hdr_id2name(pr->phdr, pl->rid),
          (long long)pl->pos + 1);
  for (int a = 0; a < pl->n_allele; a++)
    fprintf(stderr, "%c%s", a ? ',' : ' ', pl->d.allele[a]);
  fprintf(stderr, ", query %s:%lld", bcf_hdr_id2name(pr->qhdr, ql->rid),
          (long long)ql->pos + 1);
  for (int a = 0; a < ql->n_allele; a++)
    fprintf(stderr, "%c%s", a ? ',' : ' ', ql->d.allele[a]);
  fputc('\n', stderr);
  exit(EXIT_FAILURE);
}

/* -q: the site checks of one record pair (contig, position, alleles; the
 * alleles are unpacked, BCF_UN_STR).  Shared by the htslib record step and
 * the raw framer of the team-inflate path. */
static inline __attribute__((always_inline)) void
iobcf_pair_site(iobcf_pair_t *pr, const bcf1_t *pl, const bcf1_t *ql) {
  if (pl->rid != pr->prid || ql->rid != pr->qrid) {
    if (strcmp(bcf_hdr_id2name(pr->phdr, pl->rid),
               bcf_hdr_id2name(pr->qhdr, ql->rid)))
      iobcf_pair_mismatch(pr, pl, ql, "contig");
    pr->prid = pl->rid;
    pr->qrid = ql->rid;
  }
  if (pl->pos != ql->pos)
    iobcf_pair_mismatch(pr, pl, ql, "position");
  if (pl->n_allele != ql->n_allele)
    iobcf_pair_mismatch(pr, pl, ql, "number of alleles");
  for (int a = 0; a < pl->n_allele; a++)
    if (strcmp(pl->d.allele[a], ql->d.allele[a]))
      iobcf_pair_mismatch(pr, pl, ql, "alleles");
}

/* -q: GT missing (0) or not diploid (2) in the panel (gp) or the query (gq);
 * 1 = diploid */
static void __attribute__((noreturn))
iobcf_pair_nogt(const iobcf_pair_t *pr, const bcf1_t *pl, int gp, int gq) {
  const int inp = gp != 1;
  IOBCF_DIE("-q: record %zu (%s:%lld): %s GT is %s, need diploid", pr->rec,
            bcf_hdr_id2name(pr->phdr, pl->rid), (long long)pl->pos + 1,
            inp ? "panel" : "query", (inp ? gp : gq) ? "not diploid" : "missing");
}

/* The record step of iobcf_pair_next without the decode (the
 * -q window reader decodes int8 GT straight to bits): steps both readers,
 * checks the site and the diploid GT, returns the two records and GT fields.
 * The caller decodes, then does pr->rec++. */
static inline __attribute__((always_inline)) int
iobcf_pair_step(iobcf_pair_t *pr, bcf1_t **plo, bcf1_t **qlo, bcf_fmt_t **fpo,
                bcf_fmt_t **fqo) {
  const int hp = bcf_sr_next_line(pr->p);
  const int hq = bcf_sr_next_line(pr->q);
  if (!hp | !hq) {
    if (hp | hq)
      IOBCF_DIE(
           "-q: the %s file ends after %zu records, the %s file has more",
           hp ? "query" : "panel", pr->rec, hp ? "panel" : "query");
    return 0;
  }
  bcf1_t *pl = bcf_sr_get_line(pr->p, 0);
  bcf1_t *ql = bcf_sr_get_line(pr->q, 0);
  iobcf_pair_site(pr, pl, ql);
  bcf_fmt_t *fp = bcf_get_fmt_id(pl, pr->pgt);
  bcf_fmt_t *fq = bcf_get_fmt_id(ql, pr->qgt);
  if (!fp || fp->n != 2 || !fq || fq->n != 2)
    iobcf_pair_nogt(pr, pl, fp ? 1 + (fp->n != 2) : 0, fq ? 1 + (fq->n != 2) : 0);
  *plo = pl;
  *qlo = ql;
  *fpo = fp;
  *fqo = fq;
  return 1;
}

static int __attribute__((noinline))
iobcf_pair_next(iobcf_pair_t *pr, uint8_t *restrict row) {
  bcf1_t *pl, *ql;
  bcf_fmt_t *fp, *fq;
  if (!iobcf_pair_step(pr, &pl, &ql, &fp, &fq))
    return 0;
  bcf_decode_gt_fmt(pr->phdr, pl, fp, pr->np, row);
  bcf_decode_gt_fmt(pr->qhdr, ql, fq, pr->nq, row + pr->np);
  pr->rec++;
  return 1;
}

int fgetcoli(void *fd, size_t i, size_t n, uint8_t *restrict c, size_t nc) {
  // NOTE: nc is used as a flag.
  // If nc == 0, ignore _li and assume sequential read
  // also since it might invalidate hdr, reset that as well from fd
  bcf_srs_t *sr = fd;
  static bcf_hdr_t *hdr = NULL;
  if (!hdr || !nc)
    hdr = sr->readers[0].header;

  static ssize_t _li = -1;
  // NOTE: I am doing a bit of trickery here assuming that
  // 1. htslib reads lines with incrementing iterator;
  // 2. tipically cols (BCF-row) are read sequentially;
  // I am keeping track of the last position requested and if
  // i == _li+1, then I can just read the next position,
  // otherwise real seeking is necessary
  if (i == (size_t)(_li + 1) || !nc) {
    if (__builtin_expect(iobcf_qpath != NULL, 0)) { /* -q: n = np + nq */
      if (!iobcf_pair_next(iobcf_pair_find(sr), c))
        return 0;
    } else {
    // this check should not be necessary
    if (!bcf_sr_next_line(sr))
      return 0;
    bcf1_t *line = bcf_sr_get_line(sr, 0);
    bcf_decode_gt_row(hdr, line, n, c);
    // bcf_destroy(line);
    }
  } else {
    // WARN: this does not work, at the moment.
    // If we do not fix this, it will be a bloodbath
    // bcf_sr_seek(sr, NULL, 0);
    errno = EPERM;
    perror("NOT IMPLMENTED YET");
    exit(24);
  }
  _li = i;
  return 1;
}

/* -q: readers that do not step the query file in lockstep */
#define IOBCF_NO_QUERY()                                                       \
  do {                                                                         \
    if (iobcf_qpath)                                                           \
      IOBCF_DIE("-q is not supported by the %s reader", __func__);   \
  } while (0)

void bfgetcoln(void *fd, size_t n, uint8_t *restrict c, size_t nc) {
  IOBCF_NO_QUERY();
  // NOTE: nc is not used here.
  (void)nc;
  bcf_srs_t *sr = fd;
  static bcf_hdr_t *hdr = NULL;
  if (!hdr)
    hdr = sr->readers[0].header;

  static size_t bufn = BFGETCOLI_BUF_SIZE;
  static uint8_t *buf = NULL;
  if (!buf)
    buf = malloc(BFGETCOLI_BUF_SIZE * n * sizeof *buf);

  if (bufn == BFGETCOLI_BUF_SIZE) {
    for (size_t r = 0; r < BFGETCOLI_BUF_SIZE; r++) {
      if (!bcf_sr_next_line(sr))
        break;
      bcf1_t *line = bcf_sr_get_line(sr, 0);
      bcf_decode_gt_row(hdr, line, n, buf + r * n);
    }
    bufn = 0;
  }
  memcpy(c, buf + (bufn * n), n);
  bufn++;
}

void sbfgetcoln(int fd, size_t n, uint8_t *restrict c, size_t nc) {
  (void)fd;
  (void)n;
  (void)c;
  (void)nc;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}

void mbfgetcoln(int fd, size_t n, uint8_t *restrict c, size_t nc) {
  (void)fd;
  (void)n;
  (void)c;
  (void)nc;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}

// Ensure the per-thread `W x n` staging buffer (one uint8_t allele per
// (window-row, sample-haplotype) pair) is large enough, growing it lazily.
// Kept as a macro so each window-reader (compile-time W instantiation, and
// the two runtime-w variants below) gets its own independently-sized,
// independently-thread-local staging buffer.
#define IOBCF_ENSURE_STAGE(stage, stage_cap, need)                            \
  do {                                                                        \
    if ((stage_cap) < (need)) {                                               \
      (stage) = iobcf_chk(realloc((stage), (need)), (need), "a GT stage");   \
      (stage_cap) = (need);                                                   \
    }                                                                         \
  } while (0)

// ---------------------------------------------------------------------------
// Window packing: byte rows -> bit-packed columns.
//
// All window readers below produce, for each haplotype row `r`, a word
// `c[r]` whose bit `k` is the allele of BCF record `k` of the window (LSB =
// first record read). The scalar way to build that is the loop
//
//   for r in 0..n:  for k in 0..wix:  c[r] |= stage[k*n + r] << k
//
// which strides the `w x n` staging buffer by `n` and costs ~64n operations
// per window. Instead the window is packed by the classic two-stage transpose:
//   1. right after each record is decoded (while its 5 KB byte row is still
//      hot in L1) compress it to a bitmap row of ceil(n/64) words, one bit
//      per haplotype -- 32 bytes -> 32 bits in ~4 AVX2 instructions, with a
//      portable scalar fallback;
//   2. once the window is complete, zero the unused rows and transpose the
//      resulting 64 x n bit matrix in 64x64 blocks with the Hacker's Delight
//      bit transpose (6 shift/mask/xor rounds), ~11 ops per output word
//      instead of 64.
//
// FIDELITY NOTE: the scalar loop ORs the *whole allele byte* shifted left by
// k, so an allele value > 1 (multiallelic record) would bleed into higher
// bits. A bitmap cannot reproduce that. `iobcf_pack_bitrow` therefore reports
// whether it saw any byte outside {0,1}; if so the caller falls back to the
// scalar loop over the staging buffer, keeping output bit-identical to it
// on every input, not just biallelic ones. (Missing genotypes decode to
// 0xff via bcf_gt_allele(0) == -1 and are caught by the same check.)

#include <stdint.h>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

// Compress one decoded byte row (`n` allele bytes) into `dst[0..ceil(n/64))`,
// bit j of word j/64 set iff row[j] != 0. Bits past `n` in the tail word are
// zeroed. Returns nonzero iff any byte was outside {0,1} (see FIDELITY NOTE).
static inline int iobcf_pack_bitrow(const uint8_t *restrict row, size_t n,
                                    uint64_t *restrict dst) {
  size_t nw = (n + 63) >> 6;
  int bad = 0;
  for (size_t wj = 0; wj < nw; wj++) {
    size_t base = wj << 6;
    size_t lim = (n - base) < 64 ? (n - base) : 64;
    uint64_t v = 0;
    size_t k = 0;
#if defined(__AVX2__)
    const __m256i zero = _mm256_setzero_si256();
    const __m256i one = _mm256_set1_epi8(1);
    for (; k + 32 <= lim; k += 32) {
      __m256i x = _mm256_loadu_si256((const __m256i *)(row + base + k));
      /* bit set where byte != 0 */
      uint32_t zm = (uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(x, zero));
      /* saturating x-1 == 0 exactly for unsigned bytes <= 1 */
      uint32_t gm = (uint32_t)_mm256_movemask_epi8(
          _mm256_cmpeq_epi8(_mm256_subs_epu8(x, one), zero));
      v |= (uint64_t)(uint32_t)(~zm) << k;
      bad |= (gm != 0xffffffffu);
    }
#endif
    for (; k < lim; k++) {
      uint8_t b = row[base + k];
      bad |= (b > 1);
      v |= (uint64_t)(b != 0) << k;
    }
    dst[wj] = v;
  }
  return bad;
}

// In-place 64x64 bit-matrix transpose (Hacker's Delight, fig. 7-6 scaled to
// 64 bits): on exit bit k of A[j] is bit j of the original A[k].
static inline void iobcf_transpose64(uint64_t A[64]) {
  uint64_t m = 0x00000000ffffffffull;
  for (int j = 32; j != 0; j >>= 1, m ^= m << j) {
    for (int k = 0; k < 64; k = ((k | j) + 1) & ~j) {
      uint64_t t = ((A[k] >> j) ^ A[k + j]) & m;
      A[k + j] ^= t;
      A[k] ^= (t << j);
    }
  }
}

// Transpose the `w x n` bitmap in `bits` (row-major, `nw` words per row;
// rows >= w are treated as zero) into `c[0..n)`, bit k of c[r] = bit r of
// bitmap row k.
static void iobcf_transpose_window(const uint64_t *restrict bits, size_t nw,
                                   size_t n, size_t w, uint64_t *restrict c) {
  for (size_t wj = 0; wj < nw; wj++) {
    uint64_t A[64];
    for (size_t k = 0; k < 64; k++)
      A[k] = (k < w) ? bits[k * nw + wj] : 0;
    iobcf_transpose64(A);
    size_t base = wj << 6;
    size_t lim = (n - base) < 64 ? (n - base) : 64;
    for (size_t j = 0; j < lim; j++)
      c[base + j] = A[j];
  }
}

// Per-column ones of a window: n1[k] = popcount of bitmap row k (the
// record k of the window), 0 for k >= w.  Rows are the bitmap `bits`, nw words
// each, with every bit >= n clear.
static inline void iobcf_count_bits(const uint64_t *restrict bits, size_t nw,
                                    size_t w, uint32_t *restrict n1) {
  for (size_t k = 0; k < w; k++) {
    uint32_t s = 0;
    for (size_t j = 0; j < nw; j++)
      s += (uint32_t)__builtin_popcountll(bits[k * nw + j]);
    n1[k] = s;
  }
  for (size_t k = w; k < 64; k++)
    n1[k] = 0;
}

// The same from the window words c[0..n) (byte-mode / scalar fallback only).
static void iobcf_count_cols(const uint64_t *restrict c, size_t n, size_t w,
                             uint32_t *restrict n1) {
  for (size_t t = 0; t < w; t++) {
    uint32_t s = 0;
    for (size_t r = 0; r < n; r++)
      s += (uint32_t)((c[r] >> t) & 1);
    n1[t] = s;
  }
  for (size_t t = w; t < 64; t++)
    n1[t] = 0;
}

// Original scalar packing, kept as the exact-fidelity fallback.
static void iobcf_pack_scalar(const uint8_t *restrict stage, size_t n,
                              size_t wix, uint64_t *restrict c) {
  for (size_t r = 0; r < n; r++) {
    uint64_t val = 0;
    for (size_t k = 0; k < wix; k++)
      val |= (uint64_t)stage[k * n + r] << k;
    c[r] = val;
  }
}

// Read up to `w` (<= 64) consecutive records from `sr` and write them into
// `c[0..n)` bit-packed as described above. Returns the number of records
// actually read (< w only at end of file).
//
// NOTE: every buffer kept across calls here is `static __thread`, because
// `fgetcolwgri` (and hence this helper) is called concurrently by `stagpar`'s
// per-lane threads, each with its own `bcf_srs_t *`.
//
// `pr` (-q) is a compile-time NULL in iobcf_read_window and the record step is
// then the original one; iobcf_read_window_pair instantiates the same body
// with the lockstep step (n = np + nq).  The thread-local buffers are shared
// by both instantiations (one function-scope static each).
static inline __attribute__((always_inline)) size_t
iobcf_read_window_impl(bcf_srs_t *sr, bcf_hdr_t *hdr, size_t n, size_t w,
                       uint64_t *restrict c, iobcf_pair_t *pr,
                       uint32_t *restrict n1) {
  static __thread uint8_t *stage = NULL;
  static __thread size_t stage_cap = 0;
  static __thread uint64_t *bits = NULL;
  static __thread size_t bits_cap = 0;

  size_t nw = (n + 63) >> 6;
  IOBCF_ENSURE_STAGE(stage, stage_cap, w * n);
  size_t need = 64 * nw * sizeof(uint64_t);
  if (bits_cap < need) {
    bits = iobcf_chk(realloc(bits, need), need, "the GT bitmap rows");
    bits_cap = need;
  }

  int bad = (w > 64);
  size_t wix;
  for (wix = 0; wix < w; wix++) {
    uint8_t *row = stage + wix * n;
    if (pr) {
      if (!iobcf_pair_next(pr, row))
        break;
    } else {
    if (!bcf_sr_next_line(sr))
      break;
    bcf1_t *line = bcf_sr_get_line(sr, 0);
    bcf_decode_gt_row(hdr, line, n, row);
    }
    if (!bad && iobcf_pack_bitrow(row, n, bits + wix * nw)) {
      /* a haplotype outside {0, 1} is an error (the record is current) */
      if (pr) {
        iobcf_gt_strict(pr->phdr, bcf_sr_get_line(pr->p, 0), row, pr->np, "panel");
        iobcf_gt_strict(pr->qhdr, bcf_sr_get_line(pr->q, 0), row + pr->np, pr->nq, "query");
      } else {
        iobcf_gt_strict(hdr, bcf_sr_get_line(sr, 0), row, n, "the");
      }
      bad = 1;
    }
  }

  if (bad) {
    iobcf_pack_scalar(stage, n, wix, c);
    if (n1)
      iobcf_count_cols(c, n, wix, n1);
    return wix;
  }
  iobcf_transpose_window(bits, nw, n, wix, c);
  if (n1)
    iobcf_count_bits(bits, nw, wix, n1);
  return wix;
}

/* ---- -q window reader: no byte stage on the common path --------------------
 *
 * iobcf_read_window_impl keeps every record of the window as bytes (a w x n
 * stage, 9.6 MB at n = 150,010) only for the rare fallback.  The -q reader
 * below decodes each record into one n-byte scratch row (hot in L2), packs it
 * to its bitmap row and reuses the row for the next record.  On the first
 * record with a byte outside {0,1}, at window index j, it switches to byte
 * mode: rows 0..j-1 passed the check, so their bytes equal their bits and are
 * rebuilt exactly from the bitmap (iobcf_window_bytemode); row j and the rest
 * of the window are kept as bytes, and the window is packed by
 * iobcf_pack_scalar as before.  Output is identical to the impl's on every
 * input.  Only -q runs this (no-query readers keep iobcf_read_window_impl).
 *
 * The fused decode below decodes the common int8 GT straight to bits, so on the common
 * path there is no byte row at all; the scratch row is then used only for
 * other encodings and for the byte-mode entry.
 *
 * The buffers live per pair slot (index pr - iobcf_pairs), not in TLS: a pair
 * is read by one thread at a time, iobcf_pair_t and the TLS block keep their
 * layout (so do the no-query readers' code), and a slot reused by a later
 * pair reuses (grows) them. */
typedef struct {
  uint8_t *row;    /* one decoded record, n bytes */
  uint64_t *bits;  /* 64 bitmap rows of nw words */
  uint8_t *stage;  /* byte mode only: w x n */
  size_t row_cap, bits_cap, stage_cap;
} iobcf_qbuf_t;
static iobcf_qbuf_t iobcf_qbufs[IOBCF_MAXPAIRS];

/* Byte mode (rare: a record with an allele byte outside {0,1}, i.e.
 * multiallelic, missing or a vector-end pad), entered at window index j with
 * rows 0..j-1 in the bitmap (all 0/1, so byte = bit) and, if `cur`, record j's
 * bytes in `cur`.  Rebuilds those bytes, reads the rest of the window as
 * bytes and packs it with iobcf_pack_scalar, exactly as the impl does.  Kept
 * out of line. */
static size_t __attribute__((noinline))
iobcf_window_bytemode(iobcf_pair_t *pr, iobcf_qbuf_t *qb, size_t n, size_t w,
                      size_t j, const uint8_t *cur, uint64_t *restrict c) {
  const size_t nw = (n + 63) >> 6;
  IOBCF_ENSURE_STAGE(qb->stage, qb->stage_cap, w * n);
  uint8_t *restrict stage = qb->stage;
  const uint64_t *restrict bits = qb->bits;
  for (size_t k = 0; k < j; k++)
    for (size_t r = 0; r < n; r++)
      stage[k * n + r] = (uint8_t)((bits[k * nw + (r >> 6)] >> (r & 63)) & 1);
  size_t wix = j;
  if (cur)
    memcpy(stage + wix++ * n, cur, n);
  for (; wix < w; wix++)
    if (!iobcf_pair_next(pr, stage + wix * n))
      break;
  iobcf_pack_scalar(stage, n, wix, c);
  return wix;
}

/* ---- fused decode + pack of int8 diploid GT (the common encoding) ----------
 *
 * For fmt->type == BCF_BT_INT8 and fmt->n == 2 (fmt->size == 2) the GT bytes
 * of a record are contiguous: haplotype j is raw byte v = p[j], allele
 * (v >> 1) - 1 (bcf_gt_allele), so allele 0 <-> v in {2,3}, allele 1 <-> v in
 * {4,5}.  With y = (uint8_t)(v - 2): the byte is 0/1 iff y <= 3 (no bit of
 * 0xFC; this catches missing 0/1 -> 0xff, the vector-end pad and alleles > 1),
 * and then its bit is (y >> 1) & 1.  So 64 bytes give one bitmap word with
 * no byte row at all; a row with any y & 0xFC goes to byte mode (exact bytes
 * from bcf_decode_gt_fmt).  The query's bits follow the panel's at bit np
 * (shift s = np & 63, carried across words).  -DIOBCF_NO_AVX2 builds the
 * scalar twin (same bits, same `bad`). */
#if defined(__AVX2__) && !defined(IOBCF_NO_AVX2)
typedef __m256i iobcf_acc_t; /* OR of every y */
#define IOBCF_ACC0 _mm256_setzero_si256()
static inline __attribute__((always_inline)) uint64_t
iobcf_gt8_word(const uint8_t *restrict p, iobcf_acc_t *acc) {
  const __m256i two = _mm256_set1_epi8(2);
  const __m256i y0 =
      _mm256_sub_epi8(_mm256_loadu_si256((const __m256i *)p), two);
  const __m256i y1 =
      _mm256_sub_epi8(_mm256_loadu_si256((const __m256i *)(p + 32)), two);
  *acc = _mm256_or_si256(*acc, _mm256_or_si256(y0, y1));
  /* bit 1 of each byte -> its sign bit (16-bit shift: the low byte's bits
   * 2..7 land in the high byte's bits 0..5, never in its bit 7) */
  const uint32_t b0 = (uint32_t)_mm256_movemask_epi8(_mm256_slli_epi16(y0, 6));
  const uint32_t b1 = (uint32_t)_mm256_movemask_epi8(_mm256_slli_epi16(y1, 6));
  return (uint64_t)b0 | (uint64_t)b1 << 32;
}
static inline int iobcf_acc_bad(iobcf_acc_t a) {
  return !_mm256_testz_si256(a, _mm256_set1_epi8((char)0xFC));
}
#else
typedef uint64_t iobcf_acc_t;
#define IOBCF_ACC0 0
static inline __attribute__((always_inline)) uint64_t
iobcf_gt8_word(const uint8_t *restrict p, iobcf_acc_t *acc) {
  uint64_t v = 0, o = 0;
  for (unsigned k = 0; k < 64; k++) {
    const uint8_t y = (uint8_t)(p[k] - 2);
    o |= y;
    v |= (uint64_t)((y >> 1) & 1) << k;
  }
  *acc |= o;
  return v;
}
static inline int iobcf_acc_bad(iobcf_acc_t a) { return (a & 0xFC) != 0; }
#endif

/* the last len < 64 bytes: bits 0..len-1, zero above */
static inline __attribute__((always_inline)) uint64_t
iobcf_gt8_tail(const uint8_t *restrict p, size_t len, unsigned *restrict bad) {
  uint64_t v = 0;
  unsigned o = 0;
  for (size_t k = 0; k < len; k++) {
    const uint8_t y = (uint8_t)(p[k] - 2);
    o |= y;
    v |= (uint64_t)((y >> 1) & 1) << k;
  }
  *bad |= o;
  return v;
}

/* Bitmap row of one record from the panel's and the query's int8 GT bytes
 * (np and nq of them) into dst (nw words, plus up to two words past them:
 * the caller's slack).  Returns nonzero iff any byte is not 0/1. */
static inline __attribute__((always_inline)) int
iobcf_gt8_row(const uint8_t *restrict p, size_t np, const uint8_t *restrict q,
              size_t nq, uint64_t *restrict dst) {
  iobcf_acc_t acc = IOBCF_ACC0;
  unsigned tb = 0;
  const size_t nf = np >> 6, nqf = nq >> 6;
  for (size_t i = 0; i < nf; i++)
    dst[i] = iobcf_gt8_word(p + (i << 6), &acc);
  const unsigned s = (unsigned)(np & 63);
  uint64_t carry = iobcf_gt8_tail(p + (nf << 6), s, &tb);
  uint64_t *restrict d = dst + nf;
  for (size_t i = 0; i < nqf; i++) {
    const uint64_t x = iobcf_gt8_word(q + (i << 6), &acc);
    d[i] = carry | (x << s);
    carry = (x >> 1) >> (63 - s); /* x >> (64 - s), 0 for s = 0 */
  }
  const uint64_t x = iobcf_gt8_tail(q + (nqf << 6), nq & 63, &tb);
  d[nqf] = carry | (x << s);
  d[nqf + 1] = (x >> 1) >> (63 - s);
  return iobcf_acc_bad(acc) | ((tb & 0xFC) != 0);
}

/* ---- AVX2 transpose of the window, four 64x64 tiles at once ---------------
 *
 * Lane t of V[k] is word k of tile wj + t: one unaligned 256-bit load of
 * bits[k * nw + wj .. + 3] per bitmap row (rows >= w are zero), so the
 * gather is one strided pass instead of 64 scalar loads per tile.  The six
 * Hacker's Delight rounds of iobcf_transpose64 run lane-wise on V (the same
 * shift/mask/xor per word, so the same bits), and a 4x4 transpose of 64-bit
 * lanes stores 4 consecutive output words of each tile.  Tiles wj < nw - 1
 * are full (64 output rows); the last tile and the < 4 leftover tiles use
 * the scalar iobcf_transpose64.  -DIOBCF_NO_AVX2: iobcf_transpose_window. */
#if defined(__AVX2__) && !defined(IOBCF_NO_AVX2)
#define IOBCF_TR_ROUND(V, J, M)                                                \
  do {                                                                         \
    const __m256i m_ = _mm256_set1_epi64x((long long)(M));                     \
    for (int k = 0; k < 64; k = ((k | (J)) + 1) & ~(J)) {                      \
      const __m256i t_ = _mm256_and_si256(                                     \
          _mm256_xor_si256(_mm256_srli_epi64((V)[k], (J)), (V)[k + (J)]), m_); \
      (V)[k + (J)] = _mm256_xor_si256((V)[k + (J)], t_);                       \
      (V)[k] = _mm256_xor_si256((V)[k], _mm256_slli_epi64(t_, (J)));           \
    }                                                                          \
  } while (0)

static void __attribute__((noinline))
iobcf_transpose_window_q(const uint64_t *restrict bits, size_t nw, size_t n,
                         size_t w, uint64_t *restrict c) {
  const size_t nfull = nw - 1;      /* tiles with 64 output rows */
  const size_t ng = nfull & ~(size_t)3; /* tiles done 4 at a time */
  if (!ng) { /* n < 320: no group of 4 */
    iobcf_transpose_window(bits, nw, n, w, c);
    return;
  }
  __m256i V[64];
  for (size_t wj = 0; wj < ng; wj += 4) {
    size_t k = 0;
    for (; k < w; k++)
      V[k] = _mm256_loadu_si256((const __m256i *)(bits + k * nw + wj));
    for (; k < 64; k++)
      V[k] = _mm256_setzero_si256();
    IOBCF_TR_ROUND(V, 32, 0x00000000ffffffffull);
    IOBCF_TR_ROUND(V, 16, 0x0000ffff0000ffffull);
    IOBCF_TR_ROUND(V, 8, 0x00ff00ff00ff00ffull);
    IOBCF_TR_ROUND(V, 4, 0x0f0f0f0f0f0f0f0full);
    IOBCF_TR_ROUND(V, 2, 0x3333333333333333ull);
    IOBCF_TR_ROUND(V, 1, 0x5555555555555555ull);
    uint64_t *restrict o = c + (wj << 6);
    for (int j = 0; j < 64; j += 4) {
      const __m256i a = _mm256_unpacklo_epi64(V[j], V[j + 1]);
      const __m256i b = _mm256_unpackhi_epi64(V[j], V[j + 1]);
      const __m256i e = _mm256_unpacklo_epi64(V[j + 2], V[j + 3]);
      const __m256i f = _mm256_unpackhi_epi64(V[j + 2], V[j + 3]);
      _mm256_storeu_si256((__m256i *)(o + j), _mm256_permute2x128_si256(a, e, 0x20));
      _mm256_storeu_si256((__m256i *)(o + 64 + j), _mm256_permute2x128_si256(b, f, 0x20));
      _mm256_storeu_si256((__m256i *)(o + 128 + j), _mm256_permute2x128_si256(a, e, 0x31));
      _mm256_storeu_si256((__m256i *)(o + 192 + j), _mm256_permute2x128_si256(b, f, 0x31));
    }
  }
  for (size_t wj = ng; wj < nw; wj++) {
    uint64_t A[64];
    for (size_t k = 0; k < 64; k++)
      A[k] = (k < w) ? bits[k * nw + wj] : 0;
    iobcf_transpose64(A);
    size_t base = wj << 6;
    size_t lim = (n - base) < 64 ? (n - base) : 64;
    for (size_t j = 0; j < lim; j++)
      c[base + j] = A[j];
  }
}
#else
#define iobcf_transpose_window_q iobcf_transpose_window
#endif

static size_t __attribute__((noinline))
iobcf_read_window_pair(bcf_srs_t *sr, size_t n, size_t w,
                       uint64_t *restrict c, uint32_t *restrict n1) {
  iobcf_pair_t *pr = iobcf_pair_find(sr);
  iobcf_qbuf_t *qb = &iobcf_qbufs[pr - iobcf_pairs];
  const size_t nw = (n + 63) >> 6;
  if (qb->row_cap < n) {
    qb->row = iobcf_chk(realloc(qb->row, n), n, "a GT row");
    qb->row_cap = n;
  }
  /* + 2 words: iobcf_gt8_row writes up to two words past a row (into the
   * next row, written after it, or past the last one) */
  const size_t need = (64 * nw + 2) * sizeof(uint64_t);
  if (qb->bits_cap < need) {
    qb->bits = iobcf_chk(realloc(qb->bits, need), need, "the GT bitmap rows");
    qb->bits_cap = need;
  }
  uint8_t *restrict row = qb->row;
  uint64_t *restrict bits = qb->bits;
  const size_t np = pr->np, nq = pr->nq;

  if (w > 64) { /* as the impl: no bitmap path (never with -q today) */
    const size_t m = iobcf_window_bytemode(pr, qb, n, w, 0, NULL, c);
    if (n1)
      iobcf_count_cols(c, n, m, n1);
    return m;
  }
  size_t wix;
  for (wix = 0; wix < w; wix++) {
    bcf1_t *pl, *ql;
    bcf_fmt_t *fp, *fq;
    if (!iobcf_pair_step(pr, &pl, &ql, &fp, &fq))
      break;
    uint64_t *restrict brow = bits + wix * nw;
    const int f8 = (fp->type == BCF_BT_INT8) & (fq->type == BCF_BT_INT8);
    int bad = 1;
    if (f8) /* diploid (checked), so fmt->size == 2: contiguous bytes */
      bad = iobcf_gt8_row(fp->p, np, fq->p, nq, brow);
    if (bad) { /* another encoding, or not 0/1: the exact bytes */
      bcf_decode_gt_fmt(pr->phdr, pl, fp, np, row);
      bcf_decode_gt_fmt(pr->qhdr, ql, fq, nq, row + np);
      if (!f8)
        bad = iobcf_pack_bitrow(row, n, brow);
    }
    pr->rec++;
    if (bad) { /* row wix is not 0/1: its bytes are in `row` */
      iobcf_gt_strict(pr->phdr, pl, row, np, "panel"); /* an error */
      iobcf_gt_strict(pr->qhdr, ql, row + np, nq, "query");
      const size_t m = iobcf_window_bytemode(pr, qb, n, w, wix, row, c);
      if (n1)
        iobcf_count_cols(c, n, m, n1);
      return m;
    }
  }
  iobcf_transpose_window_q(bits, nw, n, wix, c);
  if (n1)
    iobcf_count_bits(bits, nw, wix, n1);
  return wix;
}

static size_t iobcf_read_window(bcf_srs_t *sr, bcf_hdr_t *hdr, size_t n,
                                size_t w, uint64_t *restrict c,
                                uint32_t *restrict n1) {
  if (__builtin_expect(iobcf_qpath != NULL, 0)) /* -q: once per window */
    return iobcf_read_window_pair(sr, n, w, c, n1);
  return iobcf_read_window_impl(sr, hdr, n, w, c, NULL, n1);
}

/* ---- fillpar: frame on the reader, pack in the team ------------------------
 *
 * iobcf_read_window / _pair do both on the caller.  fillpar's task loop runs
 * them on different threads: thread 0 frames (takes the records out of the
 * reader), any team thread packs (decode GT, bitmap rows, transpose, counts).
 * The synced reader keeps its current record in readers[0].buffer[0] and only
 * ever rotates the buffer[] pointers (synced_bcf_reader.c / bcf_sr_sort.c), so
 * framing swaps that pointer with one of the frame's own bcf1_t: the frame
 * holds the record, the reader gets an equivalent empty record to read the
 * next one into.  No copy; every record object is owned by exactly one side.
 * With -q the record step (iobcf_pair_step: same site, diploid GT) runs on the
 * framer, record by record, so its errors are reported in the same
 * order.  The pack is the -q reader's (int8 diploid GT straight to bits,
 * nq = 0 without a query), and a window with any byte outside {0,1} or another
 * GT encoding is packed from the exact bytes by iobcf_pack_scalar, as both
 * readers do: same words, same counts, on every input. */
struct iobcf_frame {
  bcf1_t *p[64], *q[64]; /* panel / query records (q: -q only) */
  int m;                 /* records in the frame */
  uint64_t roff[65];     /* team-inflate path: the records' offsets in the
                            uncompressed stream, and the end of the last one */
  uint64_t qoff[65];     /* the same in the -q query's stream (when it is one) */
};

iobcf_frame_t *iobcf_frame_new(void *fd) {
  (void)fd;
  iobcf_frame_t *f = calloc(1, sizeof *f);
  if (!f)
    IOBCF_DIE("out of memory");
  for (int t = 0; t < 64; t++) {
    f->p[t] = bcf_init();
    f->q[t] = iobcf_qpath ? bcf_init() : NULL;
    if (!f->p[t] || (iobcf_qpath && !f->q[t]))
      IOBCF_DIE("out of memory");
  }
  return f;
}

void iobcf_frame_free(iobcf_frame_t *f) {
  if (!f)
    return;
  for (int t = 0; t < 64; t++) {
    bcf_destroy(f->p[t]);
    if (f->q[t])
      bcf_destroy(f->q[t]);
  }
  free(f);
}

/* take the reader's current record (buffer[0]) into *slot */
static inline void iobcf_take(bcf_srs_t *sr, bcf1_t **slot) {
  bcf1_t *cur = sr->readers[0].buffer[0];
  (*slot)->max_unpack = cur->max_unpack;
  sr->readers[0].buffer[0] = *slot;
  *slot = cur;
}

int iobcf_frame64(void *fd, iobcf_frame_t *f) {
  bcf_srs_t *sr = fd;
  int t = 0;
  if (__builtin_expect(iobcf_qpath != NULL, 0)) {
    iobcf_pair_t *pr = iobcf_pair_find(sr);
    for (; t < 64; t++) {
      bcf1_t *pl, *ql;
      bcf_fmt_t *fp, *fq;
      if (!iobcf_pair_step(pr, &pl, &ql, &fp, &fq))
        break;
      iobcf_take(pr->p, &f->p[t]);
      iobcf_take(pr->q, &f->q[t]);
      pr->rec++;
    }
  } else {
    for (; t < 64; t++) {
      if (!bcf_sr_next_line(sr))
        break;
      iobcf_take(sr, &f->p[t]);
    }
  }
  f->m = t;
  return t;
}

/* The packs' per-thread buffers (file scope, so iobcf_tls_free can give them
 * back, or ASan reports them as leaks when the OpenMP workers end) */
static __thread uint64_t *iobcf_pk_bits = NULL, *iobcf_rpk_bits = NULL;
static __thread size_t iobcf_pk_bits_cap = 0, iobcf_rpk_bits_cap = 0;
static __thread uint8_t *iobcf_pk_stage = NULL, *iobcf_rpk_stage = NULL;
static __thread size_t iobcf_pk_stage_cap = 0, iobcf_rpk_stage_cap = 0;
static __thread bcf1_t *iobcf_rpk_tb = NULL, *iobcf_rpk_tq = NULL;

void iobcf_tls_free(void) {
  free(iobcf_pk_bits);
  free(iobcf_pk_stage);
  free(iobcf_rpk_bits);
  free(iobcf_rpk_stage);
  if (iobcf_rpk_tb)
    bcf_destroy(iobcf_rpk_tb);
  if (iobcf_rpk_tq)
    bcf_destroy(iobcf_rpk_tq);
  iobcf_pk_bits = iobcf_rpk_bits = NULL;
  iobcf_pk_stage = iobcf_rpk_stage = NULL;
  iobcf_pk_bits_cap = iobcf_rpk_bits_cap = iobcf_pk_stage_cap = iobcf_rpk_stage_cap = 0;
  iobcf_rpk_tb = iobcf_rpk_tq = NULL;
}

void iobcf_pack64(void *fd, const iobcf_frame_t *f, size_t n, uint64_t *c,
                  uint32_t *n1) {
#define bits iobcf_pk_bits
#define bits_cap iobcf_pk_bits_cap
#define stage iobcf_pk_stage
#define stage_cap iobcf_pk_stage_cap
  bcf_srs_t *sr = fd;
  const size_t m = (size_t)f->m, nw = (n + 63) >> 6;
  iobcf_pair_t *pr = iobcf_qpath ? iobcf_pair_find(sr) : NULL;
  bcf_hdr_t *phdr = pr ? pr->phdr : sr->readers[0].header;
  const int pgt = pr ? pr->pgt : bcf_hdr_id2int(phdr, BCF_DT_ID, "GT");
  const size_t np = pr ? pr->np : n, nq = pr ? pr->nq : 0;
  /* + 2 words: iobcf_gt8_row writes up to two words past a row */
  const size_t need = (64 * nw + 2) * sizeof(uint64_t);
  if (bits_cap < need) {
    bits = iobcf_chk(realloc(bits, need), need, "the GT bitmap rows");
    bits_cap = need;
  }
  IOBCF_ENSURE_STAGE(stage, stage_cap, n); /* one row (non-int8 encodings) */
  int bad = 0;
  for (size_t t = 0; t < m && !bad; t++) {
    bcf1_t *pl = f->p[t], *ql = pr ? f->q[t] : NULL;
    bcf_fmt_t *fp = pgt < 0 ? NULL : bcf_get_fmt_id(pl, pgt);
    bcf_fmt_t *fq = pr ? bcf_get_fmt_id(ql, pr->qgt) : NULL;
    uint64_t *restrict brow = bits + t * nw;
    const int f8 = fp && fp->type == BCF_BT_INT8 && fp->n == 2 &&
                   (!pr || (fq->type == BCF_BT_INT8 && fq->n == 2));
    if (f8) { /* diploid int8, so fmt->size == 2: contiguous bytes */
      bad = iobcf_gt8_row(fp->p, np, pr ? fq->p : fp->p, nq, brow);
    } else { /* another encoding: the exact bytes, then their bits */
      if (pr) {
        bcf_decode_gt_fmt(pr->phdr, pl, fp, np, stage);
        bcf_decode_gt_fmt(pr->qhdr, ql, fq, nq, stage + np);
      } else {
        bcf_decode_gt_row(phdr, pl, n, stage);
      }
      bad = iobcf_pack_bitrow(stage, n, brow);
    }
  }
  if (bad) { /* a byte outside {0,1}: the whole window from its bytes */
    IOBCF_ENSURE_STAGE(stage, stage_cap, m * n);
    for (size_t t = 0; t < m; t++) {
      uint8_t *row = stage + t * n;
      if (pr) {
        bcf_decode_gt_fmt(pr->phdr, f->p[t], bcf_get_fmt_id(f->p[t], pr->pgt),
                          np, row);
        bcf_decode_gt_fmt(pr->qhdr, f->q[t], bcf_get_fmt_id(f->q[t], pr->qgt),
                          nq, row + np);
        iobcf_gt_strict(pr->phdr, f->p[t], row, np, "panel");
        iobcf_gt_strict(pr->qhdr, f->q[t], row + np, nq, "query");
      } else {
        bcf_decode_gt_row(phdr, f->p[t], n, row);
        iobcf_gt_strict(phdr, f->p[t], row, n, "the");
      }
    }
    iobcf_pack_scalar(stage, n, m, c);
    if (n1)
      iobcf_count_cols(c, n, m, n1);
    return;
  }
  iobcf_transpose_window_q(bits, nw, n, m, c);
  if (n1)
    iobcf_count_bits(bits, nw, m, n1);
}
#undef bits
#undef bits_cap
#undef stage
#undef stage_cap

#define FGETCOLIW_IMPL(W)                                                      \
  void fgetcoliw##W(void *fd, size_t i, size_t n, uint64_t *restrict c,        \
                    size_t nc) {                                               \
    (void)fd;                                                                  \
    (void)i;                                                                   \
    (void)n;                                                                   \
    (void)c;                                                                   \
    (void)nc;                                                                  \
    fprintf(stderr, "\e[0;33m[%s] Not Implemented Yet.\e[0m\n", __func__);     \
  }                                                                            \
  void w##W##mrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,           \
                   uint64_t *restrict c, size_t i) {                           \
    uint64_t c1;                                                               \
    for (size_t r = 0; r < n; r++) {                                           \
      c1 = wp[r] & ((1 << i) - 1);                                             \
      c[r] = (c1 << (W - i)) | (wc[r] >> i);                                   \
    }                                                                          \
  }                                                                            \
  int fgetcoliw##W##r(void *fd, size_t i, size_t n, uint64_t *restrict c,      \
                      size_t nc) {                                             \
    return fgetcoliw##W##rn(fd, i, n, c, nc, NULL);                            \
  }                                                                            \
  int fgetcoliw##W##rn(void *fd, size_t i, size_t n, uint64_t *restrict c,     \
                       size_t nc, uint32_t *n1) {                              \
    bcf_srs_t *sr = fd;                                                        \
    static bcf_hdr_t *hdr = NULL;                                              \
    if (!hdr)                                                                  \
      hdr = sr->readers[0].header;                                             \
                                                                               \
    static ssize_t _li = -1;                                                   \
    if (i == (size_t)(_li + 1) || !nc) {                                       \
      size_t wix = iobcf_read_window(sr, hdr, n, (size_t)W, c, n1);            \
      if (wix < W) {                                                           \
        _li = i;                                                               \
        return wix;                                                            \
      }                                                                        \
    } else {                                                                   \
      errno = EPERM;                                                           \
      perror("NOT IMPLMENTED YET");                                            \
      exit(26);                                                                \
    }                                                                          \
    _li = i;                                                                   \
    return W;                                                                  \
  }                                                                            \
  void wr##W##mrgsi(size_t n, uint64_t const *wc, uint64_t const *wp,          \
                    uint64_t *restrict c, size_t i) {                          \
    static const uint64_t mask = (UINT64_MAX >> (64 - W));                     \
    for (size_t r = 0; r < n; r++) {                                           \
      c[r] = (wp[r] >> (W - i)) | ((wc[r] << i) & mask);                       \
    }                                                                          \
  }                                                                            \
  void bfgetcolw##W##rn(void *fd, size_t n, uint64_t *restrict c, size_t nc) { \
    (void)fd;                                                                  \
    (void)n;                                                                   \
    (void)c;                                                                   \
    (void)nc;                                                                  \
    fprintf(stderr, "\e[0;33m[%s] Not Implemented Yet.\e[0m\n", __func__);     \
  }                                                                            \
  int sbfgetcolw##W##rn(int fd, size_t n, uint64_t *restrict c, size_t nc) {   \
    (void)fd;                                                                  \
    (void)n;                                                                   \
    (void)c;                                                                   \
    (void)nc;                                                                  \
    fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n",      \
          stderr);                                                             \
    exit(IOBCF_UNUSED_EXITCODE);                                               \
    return 0;                                                                  \
  }                                                                            \
  void sbfgetcolw##W##rn_mmap(int fd, size_t n, uint64_t *restrict c,          \
                              size_t nc) {                                     \
    (void)fd;                                                                  \
    (void)n;                                                                   \
    (void)c;                                                                   \
    (void)nc;                                                                  \
    fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n",      \
          stderr);                                                             \
    exit(IOBCF_UNUSED_EXITCODE);                                               \
  }

FGETCOLIW_IMPL(8)
FGETCOLIW_IMPL(16)
FGETCOLIW_IMPL(32)
FGETCOLIW_IMPL(64)

void fgetcoliwg(void *fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                uint8_t w) {
  (void)fd;
  (void)i;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
}

int fgetcoliwgr(void *fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                uint8_t w) {
  // NOTE: nc is not used here.
  bcf_srs_t *sr = fd;
  static bcf_hdr_t *hdr = NULL;
  if (!hdr)
    hdr = sr->readers[0].header;

  static ssize_t _li = -1;
  // NOTE: Same trickery here as in `fgetcoli`, however
  // _li is not the last index or row, but the last index of window.
  // Current BCF row is (_li * w)
  if (i == (size_t)(_li + 1) || !nc) {
    size_t wix = iobcf_read_window(sr, hdr, n, (size_t)w, c, NULL);
    if (wix < w) {
      _li = i;
      return wix;
    }
  } else {
    // WARN: this does not work, at the moment.
    // If we do not fix this, it will be a bloodbath
    // bcf_sr_seek(sr, NULL, 0);
    errno = EPERM;
    perror("NOT IMPLMENTED YET");
    exit(25);
  }
  _li = i;
  return w;
}

void bfgetcolwgrn(void *fd, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w) {
  (void)fd;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}
void sbfgetcolwgrn(int fd, size_t n, uint64_t *restrict c, size_t nc,
                   uint8_t w) {
  (void)fd;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}

int fgetcolwgri(void *fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                uint8_t w) {

  // NOTE: NC not used here, can be used as thread-safe _li
  //
  // NOTE: this function is called *concurrently* by `stagpar`'s per-lane
  // threads (one `bcf_srs_t *fd` per lane/thread), so every persistent
  // buffer used here (the staging buffer below, and `gt_arr`/`ngt_arr`
  // inside `bcf_decode_gt_row`) MUST be thread-local (`static __thread`),
  // not plain `static`, or concurrent lanes would race on the same buffer.

  /* -q: skips and re-opens the panel only (the query would fall out of step) */
  IOBCF_NO_QUERY();
  bcf_srs_t *sr = fd;
  bcf_hdr_t *hdr = NULL;
  if (!hdr)
    hdr = sr->readers[0].header;
  if (nc > i) {
    // bcf_sr_seek does not work, maybe it does not work only without index.
    // either way we cannot use it reliably
    char *fname = strdup(sr->readers[0].fname);
    bcf_sr_remove_reader(sr, 0);
    if (!bcf_sr_add_reader(sr, fname)) {
      fprintf(stderr, "Failed to re-open: %s\n", fname);
      exit(24);
    }
    free(fname);
    hdr = sr->readers[0].header;
    nc = 0;
  }

  for (; nc < i; nc++) {
    if (!bcf_sr_next_line(sr)) {
      fprintf(stderr, "frror seeking to BCF to i=%zu, nc = %zu\n", i, nc);
      exit(22);
    }
  }

  size_t wix = iobcf_read_window(sr, hdr, n, (size_t)w, c, NULL);
  if (wix < w)
    return i + wix;
  return i + w;
}

void sfgetcolwgri(int fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w) {
  (void)fd;
  (void)i;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}
void spfgetcolwgri(int fd, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w) {
  (void)fd;
  (void)i;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}
void fgetcolwgri_mmap(uint8_t *fdmm, size_t i, size_t n, uint64_t *restrict c, size_t nc,
                  uint8_t w) {
  (void)fdmm;
  (void)i;
  (void)n;
  (void)c;
  (void)nc;
  (void)w;
  fputs("\e[0;33mMode not used for this type of file. Exiting.\e[0m\n", stderr);
  exit(IOBCF_UNUSED_EXITCODE);
}

/* -@ N: htslib decompression threads for every BCF reader, opt-in (0 = off).
 * Set once by main() before the first reader is opened; read only here, at
 * reader open, so the scan loops never test it.
 *
 * One pool per reader (bcf_sr_set_threads): htslib owns it and
 * bcf_sr_destroy() frees it after closing the file.  No two readers ever
 * decompress at the same time: blockpar's prologue reader runs while main's
 * reader is idle, and stagpar destroys its prologue reader before opening the
 * scan reader (main's reader only gives the header).  So one pool shared by
 * every reader would only save starting N idle threads per extra reader, and
 * was measured no faster. */
static int iobcf_nthreads = 0;

void iobcf_set_threads(int n) { iobcf_nthreads = n; }

static void iobcf_pair_open(bcf_srs_t *p);
static void iobcf_pair_close(bcf_srs_t *p);

bcf_srs_t *iobcf_open(const char *fname) {
  bcf_srs_t *sr = bcf_sr_init();
  /* the pool must exist before bcf_sr_add_reader: htslib attaches it to the
   * BGZF stream there (also on fgetcolwgri's re-open after remove_reader) */
  if (iobcf_nthreads && bcf_sr_set_threads(sr, iobcf_nthreads) < 0) {
    fprintf(stderr, "fp-pbwt: cannot start %d decompression threads\n",
            iobcf_nthreads);
    exit(EXIT_FAILURE);
  }
  /* htslib has already printed why */
  if (!bcf_sr_add_reader(sr, fname))
    errx(EXIT_FAILURE, "cannot read \"%s\"", fname);
  if (iobcf_qpath) /* -q: the query reader, in lockstep with this one */
    iobcf_pair_open(sr);
  return sr;
}

void iobcf_close(bcf_srs_t *sr) {
  if (iobcf_qpath)
    iobcf_pair_close(sr);
  bcf_sr_destroy(sr);
}

static int iobcf_gt_id(bcf_hdr_t *hdr, const char *what, const char *fname) {
  const int id = bcf_hdr_id2int(hdr, BCF_DT_ID, "GT");
  if (id < 0 || !bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, id))
    IOBCF_DIE("-q: %s \"%s\" has no FORMAT/GT", what, fname);
  return id;
}

static void iobcf_pair_open(bcf_srs_t *p) {
  bcf_srs_t *q = bcf_sr_init();
  if (p->p) { /* -@: one pool of N threads for panel and query;
               * it belongs to the panel reader (iobcf_pair_close detaches it) */
    q->p = calloc(1, sizeof *q->p);
    if (!q->p)
      IOBCF_DIE("out of memory");
    q->p->pool = p->p->pool;
    q->p->qsize = p->p->qsize;
  }
  if (!bcf_sr_add_reader(q, iobcf_qpath))
    IOBCF_DIE("cannot read query \"%s\"", iobcf_qpath);
  bcf_hdr_t *phdr = p->readers[0].header, *qhdr = q->readers[0].header;
  const size_t nq = (size_t)bcf_hdr_nsamples(qhdr) * 2;
  if (!nq)
    IOBCF_DIE("-q: query \"%s\" has no samples", iobcf_qpath);
  const int pgt = iobcf_gt_id(phdr, "panel", p->readers[0].fname);
  const int qgt = iobcf_gt_id(qhdr, "query", iobcf_qpath);

  for (int i = 0; i < IOBCF_MAXPAIRS; i++) {
    iobcf_pair_t *pr = &iobcf_pairs[i];
    int z = 0;
    if (!__atomic_compare_exchange_n(&pr->used, &z, 1, 0, __ATOMIC_ACQ_REL,
                                     __ATOMIC_RELAXED))
      continue;
    pr->q = q;
    pr->phdr = phdr;
    pr->qhdr = qhdr;
    pr->pgt = pgt;
    pr->qgt = qgt;
    pr->np = (size_t)bcf_hdr_nsamples(phdr) * 2;
    pr->nq = nq;
    pr->rec = 0;
    pr->prid = pr->qrid = -1;
    __atomic_store_n(&pr->p, p, __ATOMIC_RELEASE); /* publish */
    return;
  }
  IOBCF_DIE("internal error: more than %d BCF readers open with -q",
       IOBCF_MAXPAIRS);
}

static void iobcf_pair_close(bcf_srs_t *p) {
  iobcf_pair_t *pr = iobcf_pair_find(p);
  __atomic_store_n(&pr->p, NULL, __ATOMIC_RELEASE);
  free(pr->q->p); /* the pool is the panel reader's (n_threads is 0: htslib leaves it) */
  pr->q->p = NULL;
  bcf_sr_destroy(pr->q);
  pr->q = NULL;
  __atomic_store_n(&pr->used, 0, __ATOMIC_RELEASE);
}


/* ---- fillpar: the team inflates BGZF itself -------------------------------
 *
 * No htslib on the panel's data
 * path and no -@ pool: thread 0 maps the file and walks the BGZF block
 * headers (BSIZE and ISIZE place every block in the uncompressed stream before
 * it is inflated: iobcf_raw_discover) and the BCF record headers over the
 * inflated prefix (iobcf_raw_frame64); inflating a block (zlib, or libdeflate
 * under -DPP_LIBDEFLATE; CRC32 and ISIZE always checked) is a team task
 * (iobcf_raw_task) that writes straight into a ring mapped twice in a row (a
 * memfd), so a record never wraps; the pack (iobcf_raw_pack64) reads the GT
 * bytes from the ring in place.  The headers are still parsed by htslib
 * (main's reader); the sample counts and GT ids come from them.
 *
 * Only for what it parses (iobcf_raw_probe): a local regular file,
 * BGZF with the standard BC extra field (the header htslib's check_header
 * accepts), BCF 2.2, on Linux.  Anything else reads through htslib.  A
 * file that turns out irregular after the first block (another gzip header,
 * a truncated block or record, a bad CRC, a malformed record) stops with a
 * message naming the byte offset; --htslib-read reads it through htslib.
 *
 * -q: the panel is stream 0.  A query file that passes the probe is stream 1
 * and is inflated by the team the same way (a large query file read on
 * thread 0 through htslib without a pool would be the floor, e.g. 4.8 ms
 * per window at Q = 50,000 on the 150k panel); otherwise the framer steps the
 * htslib query reader record by record.  Either way the framer makes the site
 * checks of the htslib path (iobcf_pair_site) on the two records' shared
 * parts, and the pack reads the query GT next to the panel's.
 *
 * Records whose GT is not diploid int8, or a window with a byte outside
 * {0, 1}, are copied into a bcf1_t (iobcf_raw_rec, as bcf_read1_core fills
 * it) and decoded by the htslib path's own functions: same words, same counts
 * as iobcf_pack64 on every input.
 *
 * A stream's ring holds its uncompressed bytes from the oldest window not yet
 * packed (or the window being framed) to the last block discovered.  Its size
 * is (look-ahead windows x 64 x (haplotypes + 4096) + 64 MB, rounded up to a
 * power of two); if one window does not fit (records much larger than the
 * haplotype count: other FORMAT fields), thread 0 doubles it while nothing
 * else touches it (iobcf_raw_grow). */
#if defined(__linux__) && !defined(IOBCF_NO_RAW)
#include <fcntl.h>
#include <pthread.h>
#include <stdatomic.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef PP_LIBDEFLATE
#include <libdeflate.h>
#else
#include <zlib.h>
#endif

#define IOBCF_NB ((size_t)1 << 16) /* ring of block descriptors */
#define IOBCF_BGZF_HDR 18          /* the standard BGZF header (XLEN = 6) */

typedef struct { /* one BGZF block */
  uint64_t coff, uoff;
  uint32_t clen, ulen;
} iobcf_rblk_t;

typedef struct { /* one BGZF stream: the panel (0) or the -q query file (1) */
  const char *path;
  int cfd, mfd;
  const uint8_t *cfile; /* the file, mapped */
  size_t csize;
  uint8_t *ring;        /* the uncompressed stream, mirrored ring of rsize bytes */
  size_t rsize, rmask;  /* ring / rmask change only in iobcf_raw_grow (quiescent) */
  iobcf_rblk_t *blk;
  _Atomic unsigned char *bdone;
  _Atomic size_t nblk, bclaim, bpref, upref; /* discovered, claimed, inflated prefix (blocks, bytes) */
  pthread_mutex_t lk;
  size_t nhap;          /* haplotypes: 2 x the header's samples */
  /* thread 0 only */
  size_t cpos, unext, ulow, fu, wstart;
  size_t cdrop;         /* file bytes below this were given back (madvise) */
  int eof, hdr_done, full;
} iobcf_bgz_t;

struct iobcf_raw {
  iobcf_bgz_t s[2];
  int ns;               /* streams: 1, or 2 (-q, the query file inflated by the team too) */
  _Atomic int want;     /* the stream the framer waits for: inflated first */
  int T;
#ifdef PP_LIBDEFLATE
  struct libdeflate_decompressor **ld; /* per thread, made on first use */
#else
  z_stream *zs;
  unsigned char *zok;
#endif
  bcf_hdr_t *hdr;
  int gt_id;
  iobcf_pair_t *pr;     /* -q */
  /* thread 0 only */
  int frec;
  bcf1_t *pl, *ql;      /* -q: the panel's (and a raw query's) shared part */
};

static inline uint32_t iobcf_le32(const uint8_t *p) {
  uint32_t v;
  memcpy(&v, p, 4);
  return v;
}
static inline uint16_t iobcf_le16(const uint8_t *p) {
  uint16_t v;
  memcpy(&v, p, 2);
  return v;
}

/* off: a byte of the file, or with IOBCF_UNC set, of the uncompressed stream */
#define IOBCF_UNC (1ULL << 63)
static void __attribute__((noreturn))
iobcf_raw_die(const iobcf_bgz_t *s, unsigned long long off, const char *what) {
  fprintf(stderr,
          "fp-pbwt: \"%s\": %s (%s %llu); the file is damaged, or not a "
          "regular BGZF-compressed BCF (try --htslib-read)\n",
          s->path, what, off & IOBCF_UNC ? "uncompressed byte" : "byte",
          off & ~IOBCF_UNC);
  exit(EXIT_FAILURE);
}

/* the BGZF header htslib accepts (bgzf.c check_header): gzip, deflate,
 * FEXTRA, XLEN 6, subfield BC of length 2 */
static inline int iobcf_bgzf_hdr_ok(const uint8_t *h) {
  return h[0] == 31 && h[1] == 139 && h[2] == 8 && (h[3] & 4) &&
         iobcf_le16(h + 10) == 6 && h[12] == 'B' && h[13] == 'C' &&
         iobcf_le16(h + 14) == 2;
}

/* inflate one BGZF block (data in[0, clen)) into out[0, ulen) and check its
 * CRC32 and size; 0 = ok, 1 = inflate failed, 2 = CRC mismatch */
#ifdef PP_LIBDEFLATE
static int iobcf_bgzf_inflate(struct libdeflate_decompressor *ld,
                              const uint8_t *in, size_t clen, uint8_t *out,
                              uint32_t ulen) {
  size_t got = 0;
  if (libdeflate_deflate_decompress(ld, in + IOBCF_BGZF_HDR,
                                    clen - IOBCF_BGZF_HDR - 8, out, ulen,
                                    &got) != LIBDEFLATE_SUCCESS ||
      got != ulen)
    return 1;
  return libdeflate_crc32(0, out, ulen) != iobcf_le32(in + clen - 8) ? 2 : 0;
}
#else
static int iobcf_bgzf_inflate(z_stream *zs, const uint8_t *in, size_t clen,
                              uint8_t *out, uint32_t ulen) {
  inflateReset(zs);
  zs->next_in = (Bytef *)(in + IOBCF_BGZF_HDR);
  zs->avail_in = (uInt)(clen - IOBCF_BGZF_HDR - 8);
  zs->next_out = out;
  zs->avail_out = ulen;
  if (inflate(zs, Z_FINISH) != Z_STREAM_END || zs->avail_out)
    return 1;
  return (uint32_t)crc32(crc32(0L, Z_NULL, 0), out, ulen) !=
                 iobcf_le32(in + clen - 8)
             ? 2
             : 0;
}
#endif

int iobcf_raw_probe(const char *path) {
  if (!path || !strcmp(path, "-"))
    return 0;
  const int fd = open(path, O_RDONLY);
  if (fd < 0)
    return 0;
  struct stat st;
  uint8_t h[IOBCF_BGZF_HDR], *blk = NULL, out[65536];
  int ok = 0;
  if (fstat(fd, &st) || !S_ISREG(st.st_mode) || st.st_size < 28 ||
      pread(fd, h, sizeof h, 0) != (ssize_t)sizeof h || !iobcf_bgzf_hdr_ok(h))
    goto done;
  const size_t bsize = (size_t)iobcf_le16(h + 16) + 1;
  if (bsize < IOBCF_BGZF_HDR + 8 || bsize > (size_t)st.st_size ||
      !(blk = malloc(bsize)) || pread(fd, blk, bsize, 0) != (ssize_t)bsize)
    goto done;
  const uint32_t ulen = iobcf_le32(blk + bsize - 4);
  if (ulen < 5 || ulen > sizeof out)
    goto done;
#ifdef PP_LIBDEFLATE
  struct libdeflate_decompressor *ld = libdeflate_alloc_decompressor();
  const int bad = !ld || iobcf_bgzf_inflate(ld, blk, bsize, out, ulen);
  if (ld)
    libdeflate_free_decompressor(ld);
#else
  z_stream zs;
  memset(&zs, 0, sizeof zs);
  if (inflateInit2(&zs, -15) != Z_OK)
    goto done;
  const int bad = iobcf_bgzf_inflate(&zs, blk, bsize, out, ulen);
  inflateEnd(&zs);
#endif
  ok = !bad && !memcmp(out, "BCF\2\2", 5);
done:
  free(blk);
  close(fd);
  return ok;
}

/* a mirrored ring of size bytes (a power of two); NULL on failure */
static uint8_t *iobcf_ring_map(size_t size, int *mfd) {
  *mfd = memfd_create("fp-pbwt-ring", 0);
  if (*mfd < 0 || ftruncate(*mfd, (off_t)size))
    return NULL;
  uint8_t *p = mmap(NULL, 2 * size, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (p == MAP_FAILED)
    return NULL;
  if (mmap(p, size, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_FIXED, *mfd, 0) == MAP_FAILED ||
      mmap(p + size, size, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_FIXED, *mfd, 0) == MAP_FAILED)
    return NULL;
  return p;
}

static void iobcf_bgz_open(iobcf_bgz_t *s, const char *path, size_t nhap, size_t nwin) {
  s->path = path;
  s->nhap = nhap;
  struct stat st;
  s->cfd = open(path, O_RDONLY);
  if (s->cfd < 0 || fstat(s->cfd, &st))
    IOBCF_DIE("cannot open \"%s\": %s", path, strerror(errno));
  s->csize = (size_t)st.st_size;
  s->cfile = mmap(NULL, s->csize, PROT_READ, MAP_SHARED, s->cfd, 0);
  if (s->cfile == MAP_FAILED)
    IOBCF_DIE("cannot map \"%s\": %s", path, strerror(errno));
  /* the ring: the look-ahead of nwin windows, the window being framed, the
   * blocks in flight */
  const size_t need = (nwin + 4) * 64 * (nhap + 4096) + ((size_t)64 << 20);
  for (s->rsize = (size_t)1 << 26; s->rsize < need; s->rsize <<= 1)
    ;
#ifdef IOBCF_RING_TEST /* test build: start from one page, so iobcf_raw_grow runs */
  s->rsize = 4096;
#endif
  s->rmask = s->rsize - 1;
  if (!(s->ring = iobcf_ring_map(s->rsize, &s->mfd)))
    IOBCF_DIE("cannot map a ring of %zu MB: %s (the memory model is in README.md, section \"Memory\"; --htslib-read needs less)", s->rsize >> 20, strerror(errno));
  s->blk = iobcf_chk(malloc(IOBCF_NB * sizeof *s->blk), IOBCF_NB * sizeof *s->blk, "the BGZF block table");
  s->bdone = iobcf_chk(calloc(IOBCF_NB, 1), IOBCF_NB, "the BGZF block table");
  if (!s->blk || !s->bdone)
    IOBCF_DIE("out of memory");
  pthread_mutex_init(&s->lk, NULL);
}

static void iobcf_bgz_close(iobcf_bgz_t *s) {
  pthread_mutex_destroy(&s->lk);
  munmap(s->ring, 2 * s->rsize);
  close(s->mfd);
  munmap((void *)s->cfile, s->csize);
  close(s->cfd);
  free(s->blk);
  free((void *)s->bdone);
}

iobcf_raw_t *iobcf_raw_open(void *fd, const char *path, const char *qpath,
                            size_t nwin, int T) {
  bcf_srs_t *sr = fd;
  iobcf_raw_t *r = iobcf_chk(calloc(1, sizeof *r), sizeof *r, "the BGZF reader");
  if (!r)
    IOBCF_DIE("out of memory");
  r->T = T;
  r->hdr = sr->readers[0].header;
  r->gt_id = bcf_hdr_id2int(r->hdr, BCF_DT_ID, "GT");
  r->pr = iobcf_qpath ? iobcf_pair_find(sr) : NULL;
  if (r->pr && !(r->pl = bcf_init()))
    IOBCF_DIE("out of memory");
  iobcf_bgz_open(&r->s[0], path, 2 * (size_t)bcf_hdr_nsamples(r->hdr), nwin);
  r->ns = 1;
  if (r->pr && qpath) { /* the query file through the team too */
    if (!(r->ql = bcf_init()))
      IOBCF_DIE("out of memory");
    iobcf_bgz_open(&r->s[1], qpath, r->pr->nq, nwin);
    r->ns = 2;
  }
#ifdef PP_LIBDEFLATE
  r->ld = iobcf_chk(calloc((size_t)T, sizeof *r->ld), (size_t)T * sizeof *r->ld, "the inflaters");
  if (!r->ld)
#else
  r->zs = iobcf_chk(calloc((size_t)T, sizeof *r->zs), (size_t)T * sizeof *r->zs, "the inflaters");
  r->zok = iobcf_chk(calloc((size_t)T, 1), (size_t)T, "the inflaters");
  if (!r->zs || !r->zok)
#endif
    IOBCF_DIE("out of memory");
  return r;
}

void iobcf_raw_close(iobcf_raw_t *r) {
  if (!r)
    return;
  for (int t = 0; t < r->T; t++) {
#ifdef PP_LIBDEFLATE
    if (r->ld[t])
      libdeflate_free_decompressor(r->ld[t]);
#else
    if (r->zok[t])
      inflateEnd(&r->zs[t]);
#endif
  }
#ifdef PP_LIBDEFLATE
  free(r->ld);
#else
  free(r->zs);
  free(r->zok);
#endif
  for (int i = 0; i < r->ns; i++)
    iobcf_bgz_close(&r->s[i]);
  if (r->pl)
    bcf_destroy(r->pl);
  if (r->ql)
    bcf_destroy(r->ql);
  free(r);
}

int iobcf_raw_streams(const iobcf_raw_t *r) { return r->ns; }

/* thread 0: the rings are needed from the first record of f on (the oldest
 * window not yet packed), or with f == NULL from the window being framed */
void iobcf_raw_setlow(iobcf_raw_t *r, const iobcf_frame_t *f) {
  r->s[0].ulow = f ? (size_t)f->roff[0] : r->s[0].wstart;
  if (r->ns == 2)
    r->s[1].ulow = f ? (size_t)f->qoff[0] : r->s[1].wstart;
}

/* thread 0: the next BGZF block's descriptor of stream s, if its ring has room */
static int iobcf_bgz_discover(iobcf_bgz_t *s) {
  for (;;) {
    if (s->eof)
      return 0;
    if (s->cpos == s->csize) {
      s->eof = 1;
      return 0;
    }
    if (s->cpos + IOBCF_BGZF_HDR > s->csize)
      iobcf_raw_die(s, s->cpos, "truncated BGZF block header");
    const uint8_t *h = s->cfile + s->cpos;
    if (!iobcf_bgzf_hdr_ok(h))
      iobcf_raw_die(s, s->cpos, "not a standard BGZF block header");
    const size_t bsize = (size_t)iobcf_le16(h + 16) + 1;
    if (bsize < IOBCF_BGZF_HDR + 8)
      iobcf_raw_die(s, s->cpos, "corrupt BGZF block (BSIZE too small)");
    if (s->cpos + bsize > s->csize)
      iobcf_raw_die(s, s->cpos, "truncated BGZF block");
    const uint32_t ulen = iobcf_le32(h + bsize - 4);
    if (ulen > 65536)
      iobcf_raw_die(s, s->cpos, "corrupt BGZF block (ISIZE > 64 KiB)");
    if (!ulen) { /* the EOF marker or an empty block */
      s->cpos += bsize;
      continue;
    }
    const size_t b = atomic_load(&s->nblk);
    /* live bytes: from the oldest window still needed, or the oldest block
     * not yet inflated if that is lower (the header's blocks) */
    const size_t up = atomic_load(&s->upref), lo = s->ulow < up ? s->ulow : up;
    s->full = s->unext + ulen - lo > s->rsize;
    if (b - atomic_load(&s->bpref) >= IOBCF_NB - 1 || s->full)
      return 0;
    s->blk[b % IOBCF_NB] = (iobcf_rblk_t){s->cpos, s->unext, (uint32_t)bsize, ulen};
    atomic_store(&s->bdone[b % IOBCF_NB], 0);
    s->cpos += bsize;
    s->unext += ulen;
    atomic_store(&s->nblk, b + 1);
    return 1;
  }
}

/* The mapped file's pages count in the process's RSS once read
 * (1.4 GB of the 150k panel and 0.5 GB of its Q = 50000 query file after 90 s
 * at -t 24).  Compressed bytes are read once, by the block's inflater: give
 * back every page below the oldest block not yet inflated, 32 MB at a time
 * (the page cache keeps them; only the mapping drops them). */
#define IOBCF_CDROP ((size_t)32 << 20)
static void iobcf_bgz_drop(iobcf_bgz_t *s) {
  const size_t p = atomic_load(&s->bpref);
  const size_t lo = p < atomic_load(&s->nblk) ? (size_t)s->blk[p % IOBCF_NB].coff : s->cpos;
  const size_t pg = (size_t)sysconf(_SC_PAGESIZE);
  const size_t hi = lo & ~(pg - 1);
  if (hi >= s->cdrop + IOBCF_CDROP) {
    madvise((void *)(s->cfile + s->cdrop), hi - s->cdrop, MADV_DONTNEED);
    s->cdrop = hi;
  }
}

/* thread 0: up to 64 blocks of every stream; nonzero if any */
int iobcf_raw_discover(iobcf_raw_t *r) {
  int did = 0;
  for (int i = 0; i < r->ns; i++) {
    iobcf_bgz_drop(&r->s[i]);
    for (int k = 0; k < 64 && iobcf_bgz_discover(&r->s[i]); k++)
      did = 1;
  }
  return did;
}

/* thread 0, when it is stuck: a window being framed does not fit in a ring.
 * `quiet`: every framed window is packed (no pack reads a ring).  Doubles a
 * full ring whose discovered blocks are all inflated. */
int iobcf_raw_grow(iobcf_raw_t *r, int quiet) {
  int did = 0;
  /* Only the stream the framer waits for (`want`, set by the
   * last iobcf_raw_frame64 that returned -1).  The other stream's ring may be
   * full of read-ahead while the framer waits for this one; growing it then
   * doubled the -q query ring on every stall: 150k panel, -q
   * Q = 50000, -t 24 ended with 2 GB + 1.9 GB of rings (RSS 4.7-7 GB). */
  const int want = r->ns == 2 ? atomic_load_explicit(&r->want, memory_order_relaxed) : 0;
  for (int i = 0; i < r->ns && quiet; i++) {
    iobcf_bgz_t *s = &r->s[i];
    if (i != want || !s->full || s->eof || atomic_load(&s->bpref) != atomic_load(&s->nblk))
      continue;
    const size_t up = atomic_load(&s->upref), lo = s->ulow < up ? s->ulow : up;
    const size_t ns = 2 * s->rsize;
#ifdef IOBCF_GROW_DEBUG
    fprintf(stderr, "[grow] stream %d rsize %zu unext %zu ulow %zu upref %zu wstart %zu fu %zu lo %zu nblk %zu cpos %zu\n", i,
            s->rsize, s->unext, s->ulow, (size_t)atomic_load(&s->upref), s->wstart, s->fu, lo, (size_t)atomic_load(&s->nblk), s->cpos);
#endif
    int mfd;
    uint8_t *ring = iobcf_ring_map(ns, &mfd);
    if (!ring)
      IOBCF_DIE("cannot map a ring of %zu MB: %s (the memory model is in README.md, section \"Memory\"; --htslib-read needs less)", ns >> 20, strerror(errno));
    memcpy(ring + (lo & (ns - 1)), s->ring + (lo & s->rmask), s->unext - lo);
    munmap(s->ring, 2 * s->rsize);
    close(s->mfd);
    s->ring = ring; /* published to the team by the next nblk / nframed store */
    s->mfd = mfd;
    s->rsize = ns;
    s->rmask = ns - 1;
    s->full = 0;
    did = 1;
  }
  return did;
}

/* inflate one discovered block of stream s, if one is unclaimed */
static int iobcf_bgz_task(iobcf_raw_t *r, iobcf_bgz_t *s, int tid) {
  size_t k = atomic_load(&s->bclaim);
  while (k < atomic_load(&s->nblk))
    if (atomic_compare_exchange_weak(&s->bclaim, &k, k + 1)) {
      const iobcf_rblk_t b = s->blk[k % IOBCF_NB];
      uint8_t *out = s->ring + (b.uoff & s->rmask);
#ifdef PP_LIBDEFLATE
      if (!r->ld[tid] && !(r->ld[tid] = libdeflate_alloc_decompressor()))
        IOBCF_DIE("out of memory");
      const int bad = iobcf_bgzf_inflate(r->ld[tid], s->cfile + b.coff, b.clen, out, b.ulen);
#else
      if (!r->zok[tid]) {
        if (inflateInit2(&r->zs[tid], -15) != Z_OK)
          IOBCF_DIE("cannot start zlib");
        r->zok[tid] = 1;
      }
      const int bad = iobcf_bgzf_inflate(&r->zs[tid], s->cfile + b.coff, b.clen, out, b.ulen);
#endif
      if (bad)
        iobcf_raw_die(s, b.coff, bad == 2 ? "corrupt BGZF block (CRC32 mismatch)"
                                          : "corrupt BGZF block (inflate failed)");
      atomic_store(&s->bdone[k % IOBCF_NB], 1);
      pthread_mutex_lock(&s->lk);
      size_t p = atomic_load(&s->bpref);
      while (p < atomic_load(&s->nblk) && atomic_load(&s->bdone[p % IOBCF_NB])) {
        atomic_store(&s->upref, s->blk[p % IOBCF_NB].uoff + s->blk[p % IOBCF_NB].ulen);
        atomic_store(&s->bpref, ++p);
      }
      pthread_mutex_unlock(&s->lk);
      return 1;
    }
  return 0;
}

/* any thread: inflate one block, the framer's stream first */
int iobcf_raw_task(iobcf_raw_t *r, int tid) {
  if (r->ns == 1)
    return iobcf_bgz_task(r, &r->s[0], tid);
  const int w = atomic_load_explicit(&r->want, memory_order_relaxed);
  return iobcf_bgz_task(r, &r->s[w], tid) || iobcf_bgz_task(r, &r->s[!w], tid);
}

/* a BCF typed integer at *pp, inside [.., end); -1 past the end */
static inline int iobcf_tint(const uint8_t **pp, const uint8_t *end, int32_t *v) {
  const uint8_t *p = *pp;
  if (p >= end)
    return -1;
  const unsigned t = *p++ & 0xF;
  if (t == BCF_BT_INT8 && p + 1 <= end) {
    *v = (int8_t)*p, p += 1;
  } else if (t == BCF_BT_INT16 && p + 2 <= end) {
    int16_t x;
    memcpy(&x, p, 2), *v = x, p += 2;
  } else if (t == BCF_BT_INT32 && p + 4 <= end) {
    int32_t x;
    memcpy(&x, p, 4), *v = x, p += 4;
  } else {
    return -1;
  }
  *pp = p;
  return 0;
}

/* the first FORMAT field with key id of a raw record of stream s (pp_raw_gt):
 * its data, *type and *len (values per sample); NULL if there is none.  Dies
 * on a field that runs past the record. */
static const uint8_t *iobcf_raw_fmt(const iobcf_bgz_t *s, const uint8_t *rec,
                                    uint64_t off, int id, int *type, int *len) {
  const uint32_t ls = iobcf_le32(rec), li = iobcf_le32(rec + 4);
  const uint32_t nfs = iobcf_le32(rec + 28); /* n_fmt << 24 | n_sample */
  const size_t ns = nfs & 0xFFFFFF;
  unsigned nfmt = nfs >> 24;
  if (!li || !ns) /* bcf_read1_core's silent fix */
    nfmt = 0;
  const uint8_t *p = rec + 8 + ls, *end = p + li;
  static const unsigned sz[16] = {0, 1, 2, 4, 0, 4, 0, 1}; /* bytes per value by type */
  off |= IOBCF_UNC;
  for (unsigned j = 0; j < nfmt; j++) {
    int32_t key, l;
    if (iobcf_tint(&p, end, &key) || p >= end)
      iobcf_raw_die(s, off, "malformed BCF record (FORMAT)");
    const unsigned b = *p++, t = b & 0xF;
    l = (int32_t)(b >> 4);
    if (l == 15 && iobcf_tint(&p, end, &l))
      iobcf_raw_die(s, off, "malformed BCF record (FORMAT length)");
    if (l < 0 || (t && !sz[t]))
      iobcf_raw_die(s, off, "malformed BCF record (FORMAT type)");
    const size_t bytes = ns * (size_t)l * sz[t];
    if (bytes > (size_t)(end - p))
      iobcf_raw_die(s, off, "malformed BCF record (FORMAT runs past the record)");
    if (key == id) {
      *type = (int)t;
      *len = (int)l;
      return p;
    }
    p += bytes;
  }
  return NULL;
}

/* the raw record -> v, as bcf_read1_core fills it (shared part only: indiv 0) */
static void iobcf_raw_rec(const uint8_t *rec, bcf1_t *v, int indiv) {
  bcf_clear(v);
  const uint32_t sl = iobcf_le32(rec) - 24, il = indiv ? iobcf_le32(rec + 4) : 0;
  if (ks_resize(&v->shared, sl ? sl : 1) || ks_resize(&v->indiv, il ? il : 1))
    IOBCF_DIE("out of memory");
  int32_t i32;
  uint32_t u32;
  float q;
  memcpy(&i32, rec + 8, 4), v->rid = i32;
  memcpy(&u32, rec + 12, 4), v->pos = u32 == UINT32_MAX ? -1 : (hts_pos_t)u32;
  memcpy(&i32, rec + 16, 4), v->rlen = i32;
  memcpy(&q, rec + 20, 4), v->qual = q;
  v->n_info = iobcf_le16(rec + 24);
  v->n_allele = iobcf_le16(rec + 26);
  v->n_sample = iobcf_le32(rec + 28) & 0xFFFFFF;
  v->n_fmt = rec[31];
  v->shared.l = sl;
  v->indiv.l = il;
  if ((!v->indiv.l || !v->n_sample) && v->n_fmt)
    v->n_fmt = 0;
  memcpy(v->shared.s, rec + 32, sl);
  if (il)
    memcpy(v->indiv.s, rec + 8 + iobcf_le32(rec), il);
}

/* thread 0: the record at stream s's frame position fu (pp_framer's step):
 * 1 with *rec and its end *e once it is inflated, 0 at the end of the stream
 * (on a record boundary), -1 while it is not inflated yet */
static int iobcf_bgz_next(iobcf_bgz_t *s, const uint8_t **rec, size_t *e) {
  /* `end` first: the inflater stores upref before bpref, so once every block
   * is seen inflated, upref is the final one */
  const int end = s->eof && atomic_load(&s->bpref) == atomic_load(&s->nblk);
  const size_t up = atomic_load(&s->upref);
  if (!s->hdr_done) {
    if (up < 9) {
      if (end)
        iobcf_raw_die(s, IOBCF_UNC, "the stream ends inside the BCF header");
      return -1;
    }
    if (memcmp(s->ring, "BCF\2\2", 5))
      iobcf_raw_die(s, IOBCF_UNC, "not a BCF 2.2 stream");
    s->fu = s->wstart = 9 + (size_t)iobcf_le32(s->ring + 5);
    s->hdr_done = 1;
  }
  if (s->fu + 32 > up) { /* the record's fixed part */
    if (!end)
      return -1;
    if (s->fu != up)
      iobcf_raw_die(s, s->fu | IOBCF_UNC, "truncated BCF record at the end of the stream");
    return 0;
  }
  const uint8_t *p = s->ring + (s->fu & s->rmask);
  const uint32_t ls = iobcf_le32(p), li = iobcf_le32(p + 4);
  if (ls < 24)
    iobcf_raw_die(s, s->fu | IOBCF_UNC, "malformed BCF record (shared length < 24)");
  const size_t x = s->fu + 8 + (size_t)ls + (size_t)li;
  if (x > up) {
    if (!end)
      return -1;
    iobcf_raw_die(s, s->fu | IOBCF_UNC, "truncated BCF record at the end of the stream");
  }
  if ((size_t)(iobcf_le32(p + 28) & 0xFFFFFF) * 2 != s->nhap)
    iobcf_raw_die(s, s->fu | IOBCF_UNC, "a record's sample count differs from the header's");
  *rec = p;
  *e = x;
  return 1;
}

/* thread 0: frame the next window (pp_framer).  Returns -1 while its records
 * are not all inflated, else the records of the window (< 64 only at the end
 * of the file; 0: the file ended on a window boundary). */
int iobcf_raw_frame64(iobcf_raw_t *r, iobcf_frame_t *f) {
  iobcf_pair_t *pr = r->pr;
  iobcf_bgz_t *s0 = &r->s[0], *s1 = &r->s[1];
  const int qraw = r->ns == 2;
  while (r->frec < 64) {
    const uint8_t *rec = NULL, *qrec = NULL;
    size_t e = 0, qe = 0;
    const int hp = iobcf_bgz_next(s0, &rec, &e);
    if (hp < 0) {
      atomic_store_explicit(&r->want, 0, memory_order_relaxed);
      return -1;
    }
    if (qraw) {
      const int hq = iobcf_bgz_next(s1, &qrec, &qe);
      if (hq < 0) {
        atomic_store_explicit(&r->want, 1, memory_order_relaxed);
        return -1;
      }
      if (!hp | !hq) {
        if (hp | hq)
          IOBCF_DIE("-q: the %s file ends after %zu records, the %s file has more",
                    hp ? "query" : "panel", pr->rec, hp ? "panel" : "query");
        break;
      }
    } else if (!hp) {
      break;
    }
    if (pr) { /* -q: the query's record, the site checks of the htslib path */
      bcf1_t *ql;
      int qtp = 0, qln = 0;
      const uint8_t *qg = NULL;
      bcf_fmt_t *fq = NULL;
      if (qraw) {
        iobcf_raw_rec(qrec, r->ql, 0);
        bcf_unpack(r->ql, BCF_UN_STR);
        ql = r->ql;
      } else {
        if (!bcf_sr_next_line(pr->q))
          IOBCF_DIE("-q: the query file ends after %zu records, the panel file has more", pr->rec);
        ql = bcf_sr_get_line(pr->q, 0);
      }
      iobcf_raw_rec(rec, r->pl, 0);
      bcf_unpack(r->pl, BCF_UN_STR);
      iobcf_pair_site(pr, r->pl, ql);
      int tp, ln;
      const uint8_t *g = iobcf_raw_fmt(s0, rec, s0->fu, pr->pgt, &tp, &ln);
      if (qraw)
        qg = iobcf_raw_fmt(s1, qrec, s1->fu, pr->qgt, &qtp, &qln);
      else if ((fq = bcf_get_fmt_id(ql, pr->qgt)))
        qg = fq->p, qln = fq->n;
      if (!g || ln != 2 || !qg || qln != 2)
        iobcf_pair_nogt(pr, r->pl, g ? 1 + (ln != 2) : 0, qg ? 1 + (qln != 2) : 0);
      if (qraw)
        f->qoff[r->frec] = s1->fu;
      else
        iobcf_take(pr->q, &f->q[r->frec]);
      pr->rec++;
    }
    f->roff[r->frec++] = s0->fu;
    s0->fu = e;
    if (qraw)
      s1->fu = qe;
  }
  const int m = r->frec;
  if (m < 64 && pr && !qraw && bcf_sr_next_line(pr->q)) /* the panel ended */
    IOBCF_DIE("-q: the panel file ends after %zu records, the query file has more", pr->rec);
  f->roff[m] = s0->fu;
  s0->wstart = s0->fu;
  if (qraw) {
    f->qoff[m] = s1->fu;
    s1->wstart = s1->fu;
  }
  f->m = m;
  r->frec = 0;
  return m;
}

/* any thread: pack a framed window from the rings (iobcf_pack64's contract) */
void iobcf_raw_pack64(iobcf_raw_t *r, const iobcf_frame_t *f, size_t n,
                      uint64_t *c, uint32_t *n1) {
#define bits iobcf_rpk_bits
#define bits_cap iobcf_rpk_bits_cap
#define stage iobcf_rpk_stage
#define stage_cap iobcf_rpk_stage_cap
#define tb iobcf_rpk_tb /* records copied out of a ring */
#define tq iobcf_rpk_tq
  const size_t m = (size_t)f->m, nw = (n + 63) >> 6;
  iobcf_pair_t *pr = r->pr;
  const iobcf_bgz_t *s0 = &r->s[0], *s1 = &r->s[1];
  const int qraw = r->ns == 2;
  const size_t np = s0->nhap, nq = pr ? pr->nq : 0;
  const int pgt = r->gt_id;
  const size_t need = (64 * nw + 2) * sizeof(uint64_t);
  if (bits_cap < need) {
    bits = iobcf_chk(realloc(bits, need), need, "the GT bitmap rows");
    bits_cap = need;
  }
  if ((!tb && !(tb = bcf_init())) || (qraw && !tq && !(tq = bcf_init())))
    IOBCF_DIE("out of memory");
  IOBCF_ENSURE_STAGE(stage, stage_cap, n);
  int bad = 0;
  for (size_t t = 0; t < m && !bad; t++) {
    const uint8_t *rec = s0->ring + (f->roff[t] & s0->rmask);
    const uint8_t *qrec = qraw ? s1->ring + (f->qoff[t] & s1->rmask) : NULL;
    int tp = 0, ln = 0, qtp = 0, qln = 0;
    const uint8_t *g = pgt < 0 ? NULL : iobcf_raw_fmt(s0, rec, f->roff[t], pgt, &tp, &ln);
    const uint8_t *qg = NULL;
    if (qraw) {
      qg = iobcf_raw_fmt(s1, qrec, f->qoff[t], pr->qgt, &qtp, &qln);
    } else if (pr) {
      const bcf_fmt_t *fq = bcf_get_fmt_id(f->q[t], pr->qgt);
      qg = fq->p, qtp = fq->type, qln = fq->n;
    }
    uint64_t *restrict brow = bits + t * nw;
    const int f8 = g && tp == BCF_BT_INT8 && ln == 2 &&
                   (!pr || (qtp == BCF_BT_INT8 && qln == 2));
    if (f8) { /* diploid int8: contiguous bytes */
      bad = iobcf_gt8_row(g, np, pr ? qg : g, nq, brow);
    } else { /* another encoding: the record through htslib's decode */
      iobcf_raw_rec(rec, tb, 1);
      if (pr) {
        bcf1_t *ql = f->q[t];
        if (qraw)
          iobcf_raw_rec(qrec, ql = tq, 1);
        bcf_decode_gt_fmt(pr->phdr, tb, bcf_get_fmt_id(tb, pr->pgt), np, stage);
        bcf_decode_gt_fmt(pr->qhdr, ql, bcf_get_fmt_id(ql, pr->qgt), nq, stage + np);
      } else {
        bcf_decode_gt_row(r->hdr, tb, n, stage);
      }
      bad = iobcf_pack_bitrow(stage, n, brow);
    }
  }
  if (bad) { /* a byte outside {0,1}: the whole window from its bytes */
    IOBCF_ENSURE_STAGE(stage, stage_cap, m * n);
    for (size_t t = 0; t < m; t++) {
      uint8_t *row = stage + t * n;
      iobcf_raw_rec(s0->ring + (f->roff[t] & s0->rmask), tb, 1);
      if (pr) {
        bcf1_t *ql = f->q[t];
        if (qraw)
          iobcf_raw_rec(s1->ring + (f->qoff[t] & s1->rmask), ql = tq, 1);
        bcf_decode_gt_fmt(pr->phdr, tb, bcf_get_fmt_id(tb, pr->pgt), np, row);
        bcf_decode_gt_fmt(pr->qhdr, ql, bcf_get_fmt_id(ql, pr->qgt), nq, row + np);
        iobcf_gt_strict(pr->phdr, tb, row, np, "panel");
        iobcf_gt_strict(pr->qhdr, ql, row + np, nq, "query");
      } else {
        bcf_decode_gt_row(r->hdr, tb, n, row);
        iobcf_gt_strict(r->hdr, tb, row, n, "the");
      }
    }
    iobcf_pack_scalar(stage, n, m, c);
    if (n1)
      iobcf_count_cols(c, n, m, n1);
    return;
  }
  iobcf_transpose_window_q(bits, nw, n, m, c);
  if (n1)
    iobcf_count_bits(bits, nw, m, n1);
}
#undef bits
#undef bits_cap
#undef stage
#undef stage_cap
#undef tb
#undef tq

#else /* no team-inflate path: every input reads through htslib */
int iobcf_raw_probe(const char *path) {
  (void)path;
  return 0;
}
iobcf_raw_t *iobcf_raw_open(void *fd, const char *path, const char *qpath,
                            size_t nwin, int T) {
  (void)fd, (void)path, (void)qpath, (void)nwin, (void)T;
  IOBCF_DIE("internal error: team-inflate path not built");
}
void iobcf_raw_close(iobcf_raw_t *r) { (void)r; }
int iobcf_raw_streams(const iobcf_raw_t *r) { (void)r; return 0; }
void iobcf_raw_setlow(iobcf_raw_t *r, const iobcf_frame_t *f) { (void)r, (void)f; }
int iobcf_raw_discover(iobcf_raw_t *r) { (void)r; return 0; }
int iobcf_raw_grow(iobcf_raw_t *r, int quiet) { (void)r, (void)quiet; return 0; }
int iobcf_raw_task(iobcf_raw_t *r, int tid) { (void)r, (void)tid; return 0; }
int iobcf_raw_frame64(iobcf_raw_t *r, iobcf_frame_t *f) { (void)r, (void)f; return 0; }
void iobcf_raw_pack64(iobcf_raw_t *r, const iobcf_frame_t *f, size_t n,
                      uint64_t *c, uint32_t *n1) {
  (void)r, (void)f, (void)n, (void)c, (void)n1;
}
#endif
