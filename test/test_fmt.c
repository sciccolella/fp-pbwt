/* Unit test for the match text formatter against snprintf.  make test-fmt */
#include "../match.h"
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

static int fails = 0;

static void check_u32(uint32_t v) {
  char got[48], want[16];
  memset(got, 'X', sizeof got);
  char *e = match_u32_to_ascii(got, v);
  int n = snprintf(want, sizeof want, "%" PRIu32, v);
  if (e - got != n || memcmp(got, want, n) != 0) {
    printf("FAIL u32 %" PRIu32 ": got %.*s (%td digits), want %s\n", v,
           (int)(e - got), got, e - got, want);
    fails++;
  }
}

static void check_slot(uint32_t k, const mrec_t *r, size_t n) {
  mslot_t s;
  mslot_init(&s);
  mrec_t *w = mslot_reserve(&s, n);
  memcpy(w, r, n * sizeof *r);
  s.n = n;
  s.k = k;
  mslot_format(&s);
  char want[64 * 8], *p = want;
  for (size_t i = 0; i < n; i++)
    p += sprintf(p, "MATCH\t%u\t%u\t%u\t%u\t%u\n", r[i].a, r[i].b, r[i].start,
                 k, k - r[i].start);
  if (s.txtlen != (size_t)(p - want) || memcmp(s.txt, want, s.txtlen) != 0) {
    printf("FAIL slot k=%u: got [%.*s] want [%.*s]\n", k, (int)s.txtlen, s.txt,
           (int)(p - want), want);
    fails++;
  }
  /* count */
  mscratch_t x;
  mscratch_init(&x, 8);
  mslot_count(&x, &s);
  uint64_t sl = 0;
  for (size_t i = 0; i < n; i++)
    sl += k - r[i].start;
  if (x.nmatch != n || x.sumlen != sl) {
    printf("FAIL count k=%u: %llu/%llu vs %zu/%llu\n", k,
           (unsigned long long)x.nmatch, (unsigned long long)x.sumlen, n,
           (unsigned long long)sl);
    fails++;
  }
  mscratch_free(&x);
  mslot_free(&s);
}

/* any n: slot text (whole, and in chunks as the parallel modes do) against
 * sprintf */
static void check_slot_n(uint32_t k, const mrec_t *r, size_t n) {
  mslot_t s;
  mslot_init(&s);
  memcpy(mslot_reserve(&s, n), r, n * sizeof *r);
  s.n = n;
  s.k = k;
  mslot_format(&s);
  char *want = malloc(n * 64 + 1), *p = want;
  for (size_t i = 0; i < n; i++)
    p += sprintf(p, "MATCH\t%u\t%u\t%u\t%u\t%u\n", r[i].a, r[i].b, r[i].start,
                 k, k - r[i].start);
  const size_t wl = (size_t)(p - want);
  if (s.txtlen != wl || memcmp(s.txt, want, wl) != 0) {
    printf("FAIL slot_n k=%u n=%zu\n", k, n);
    fails++;
  }
  /* chunked: split (n > MSLOT_CHUNK) + the chunk pass, then the chunks in
   * order must give the same bytes */
  mctx_t ctx;
  memset(&ctx, 0, sizeof ctx);
  s.txtlen = 0;
  mslot_finish_split(&ctx, NULL, &s);
  if (n > MSLOT_CHUNK) {
    if (s.nck != (n + MSLOT_CHUNK - 1) / MSLOT_CHUNK) {
      printf("FAIL split k=%u n=%zu nck=%u\n", k, n, s.nck);
      fails++;
    }
    mslot_format_pass(&s, 1);
    size_t off = 0;
    for (size_t c = 0; c < s.nck; c++) {
      const char *ct = s.txt + c * MSLOT_CHUNK * 64;
      if (off + s.cklen[c] > wl || memcmp(ct, want + off, s.cklen[c]) != 0) {
        printf("FAIL chunk %zu k=%u n=%zu\n", c, k, n);
        fails++;
        break;
      }
      off += s.cklen[c];
    }
    if (off != wl) {
      printf("FAIL chunks total %zu != %zu (k=%u n=%zu)\n", off, wl, k, n);
      fails++;
    }
  } else if (s.nck != 0 || s.txtlen != wl || memcmp(s.txt, want, wl) != 0) {
    printf("FAIL finish_split (small) k=%u n=%zu\n", k, n);
    fails++;
  }
  free(want);
  mslot_free(&s);
}

/* formatter with and without the haplotype table (match_fmt_init) */
static void check_table(uint32_t M) {
  static const uint32_t ks[] = {0,        1,        9,         10,        99,
                                100,      1000,     99999,     100000,    1054447,
                                9999999,  10000000, 99999998,  99999999,  100000000,
                                100000001, 999999999, 1000000000, UINT32_MAX};
  const size_t n = 3 * MSLOT_CHUNK + 7;
  mrec_t *r = malloc(n * sizeof *r);
  for (size_t ki = 0; ki < sizeof ks / sizeof *ks; ki++) {
    const uint32_t k = ks[ki];
    for (size_t i = 0; i < n; i++) {
      /* haps on digit boundaries and random, all < M; start <= k */
      uint32_t h1 = (uint32_t)(i % 9 == 0 ? 0 : i % 7 == 0 ? M - 1 : (uint32_t)rand() % M);
      uint32_t h2 = (uint32_t)((i * 2654435761u) % M);
      uint32_t p10 = 1;
      for (size_t d = i % 8; d; d--)
        p10 *= 10;
      if (i % 5 == 0 && p10 < M)
        h2 = p10 - (i & 1); /* 10^d and 10^d - 1 */
      uint32_t st = k ? (uint32_t)(((uint64_t)rand() * rand()) % ((uint64_t)k + 1)) : 0;
      if (i % 11 == 0)
        st = k;
      if (i % 13 == 0)
        st = 0;
      r[i] = (mrec_t){h1, h2, st};
    }
    check_slot_n(k, r, n);
    check_slot_n(k, r, 1);
    check_slot_n(k, r, MSLOT_CHUNK + 1); /* last chunk of 1 record */
  }
  free(r);
}

int main(void) {
  uint32_t v = 1;
  for (int i = 0; i < 10; i++, v *= 10) {
    check_u32(v - 1);
    check_u32(v);
    check_u32(v + 1);
    check_u32(v * 9);
    check_u32(v * 9 - 1);
    check_u32(v * 9 + 1);
  }
  check_u32(0);
  check_u32(UINT32_MAX);
  check_u32(UINT32_MAX - 1);
  check_u32(4294967289u);
  check_u32(99999999u);
  check_u32(100000000u);
  check_u32(4200000000u);
  check_u32(4299999999u > UINT32_MAX ? UINT32_MAX : 4299999999u);
  for (uint32_t i = 0; i <= 2000000; i++)
    check_u32(i);
  srand(1);
  for (int i = 0; i < 20000000; i++) {
    uint32_t r = ((uint32_t)rand() << 16) ^ (uint32_t)rand() ^ ((uint32_t)rand() << 31);
    check_u32(r >> (rand() % 32));
    check_u32(r);
  }
  mrec_t e1[] = {{0, 0, 0}};
  check_slot(0, e1, 1);
  mrec_t e2[] = {{UINT32_MAX, UINT32_MAX, 0}, {1, 2, UINT32_MAX - 1}};
  check_slot(UINT32_MAX, e2, 2);
  mrec_t e3[] = {{9, 10, 99}, {99, 100, 100}, {999, 1000, 0}, {5, 6, 7}};
  check_slot(100, e3, 4);
  check_slot(10, e3 + 3, 0);
  check_slot(123456789, e3, 4);
  /* many records: growth of the slot */
  mrec_t big[5000];
  for (int i = 0; i < 5000; i++)
    big[i] = (mrec_t){(uint32_t)i * 7919u, (uint32_t)i * 104729u, (uint32_t)i};
  mslot_t s;
  mslot_init(&s);
  for (int i = 0; i < 5000; i++) {
    mrec_t *w = mslot_reserve(&s, 1);
    *w = big[i];
    s.n++;
  }
  assert(s.n == 5000 && s.cap >= 5000);
  mslot_free(&s);
  /* generic path (no table), then the table for M haplotypes */
  check_table(5008);
  check_table(10000000);
  match_fmt_init(5008);
  check_table(5008);
  match_fmt_init(10000000); /* 7-digit haplotypes: "<h>\t" fills 8 bytes */
  check_table(10000000);
  match_fmt_init(10000001); /* above MATCH_HAPTAB_MAX: no table */
  check_table(10000001);
  match_fmt_free();
  if (fails) {
    printf("%d FAILURES\n", fails);
    return 1;
  }
  puts("test_fmt: OK");
  return 0;
}
