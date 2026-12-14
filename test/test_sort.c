/* Unit test for rrsortx / rrsortx_src (the rsx_sort rank sort of fp-pbwt.c)
 * against a plain stable insertion sort.  make test-unit
 *
 * fp-pbwt.c is included whole (main renamed, linked with iobcf.o, match.o and
 * HTSlib), so the test runs the real functions, including the static rsx_*
 * helpers and the per-thread scratch rsx_ctx. */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-variable" /* fp-pbwt.c's own */
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#define main fp_pbwt_main
#include "../fp-pbwt.c"
#undef main
#pragma GCC diagnostic pop

#define GUARD 8 /* sentinel words after every array: catches overruns */
#define SENT 0xA5A5A5A5u

static int fails = 0;
static uint64_t rng = 0x9E3779B97F4A7C15ULL;

static uint64_t rnd(void) { /* xorshift64* */
  rng ^= rng >> 12;
  rng ^= rng << 25;
  rng ^= rng >> 27;
  return rng * 0x2545F4914F6CDD1DULL;
}

static void stable_isort(size_t n, const uint64_t *c, const pbidx_t *src,
                         pbidx_t *dst) {
  for (size_t i = 0; i < n; i++) {
    pbidx_t v = src[i];
    size_t p = i;
    while (p && c[dst[p - 1]] > c[v]) {
      dst[p] = dst[p - 1];
      p--;
    }
    dst[p] = v;
  }
}

static int guard_ok(const pbidx_t *a, size_t n) {
  for (size_t g = 0; g < GUARD; g++)
    if (a[n + g] != SENT)
      return 0;
  return 1;
}

/* both forms on (c, perm) against exp; returns 0 if ok */
static int check_one(size_t n, uint64_t *c, const pbidx_t *perm,
                     const pbidx_t *exp, pbidx_t *s, pbidx_t *src,
                     pbidx_t *dst, pbidx_t *aux) {
  int bad = 0;
  for (size_t i = 0; i < n + GUARD; i++)
    s[i] = src[i] = dst[i] = aux[i] = SENT;
  memcpy(s, perm, n * sizeof *s);
  rrsortx(n, c, s, aux);
  bad |= memcmp(s, exp, n * sizeof *s) != 0;
  memcpy(src, perm, n * sizeof *src);
  rrsortx_src(n, c, src, dst, aux);
  bad |= (memcmp(dst, exp, n * sizeof *dst) != 0) << 1;
  bad |= (memcmp(src, perm, n * sizeof *src) != 0) << 2; /* src unwritten */
  bad |= !(guard_ok(s, n) && guard_ok(src, n) && guard_ok(dst, n) &&
           guard_ok(aux, n))
         << 3;
  return bad;
}

enum { P_EQUAL, P_RANDOM, P_FEW, P_SPARSE, P_ZEROONES, P_RUNS, P_LIMIT,
       P_LIMIT1, P_MANY, NPAT };
static const char *PATNAME[NPAT] = {"all-equal", "random",   "few-distinct",
                                    "sparse",    "0/~0",     "runs",
                                    "n/4",       "n/4+1",    "n/8"};

/* keys of pattern pat in c[0..n), start permutation in perm (random) */
static void fill(size_t n, int pat, uint64_t *c, pbidx_t *perm) {
  uint64_t few[3] = {rnd(), rnd(), 0}, same = rnd(), cur = rnd();
  size_t lim = n / RSX_FALLBACK_DIV; /* the rank path's distinct-key limit */
  for (size_t r = 0; r < n; r++) {
    switch (pat) {
    case P_EQUAL: c[r] = same; break;
    case P_RANDOM: c[r] = rnd(); break;
    case P_FEW: c[r] = few[rnd() % 3]; break;
    case P_SPARSE: c[r] = rnd() & rnd() & rnd() & rnd() & rnd(); break;
    case P_ZEROONES: c[r] = (rnd() & 1) ? ~0ULL : 0; break;
    /* exactly lim (rank path) or lim + 1 (fallback) distinct keys, each
     * used at least once; and ~n/8 distinct keys (m > 32: radix key sort) */
    case P_LIMIT: c[r] = lim ? (r % lim) * 0x0123456789ABCDEFULL : 7; break;
    case P_LIMIT1: c[r] = (r % (lim + 1)) * 0x0123456789ABCDEFULL; break;
    case P_MANY: c[r] = (rnd() % (n / 8 + 1)) << (rnd() % 8); break;
    default: break;
    }
    perm[r] = (pbidx_t)r;
  }
  for (size_t r = n; r > 1; r--) { /* random start permutation */
    size_t q = rnd() % r;
    pbidx_t tv = perm[r - 1];
    perm[r - 1] = perm[q];
    perm[q] = tv;
  }
  if (pat == P_RUNS) { /* PBWT-like: runs of equal keys in start order */
    for (size_t r = 0; r < n; r++) {
      if (rnd() % 10 == 0)
        cur = (rnd() & 1) ? rnd() : rnd() & 0xFF;
      c[perm[r]] = cur;
    }
  }
}

int main(void) {
  const size_t nmax = 5008;
  pbidx_t *s = malloc((nmax + GUARD) * sizeof *s);
  pbidx_t *src = malloc((nmax + GUARD) * sizeof *src);
  pbidx_t *dst = malloc((nmax + GUARD) * sizeof *dst);
  pbidx_t *aux = malloc((nmax + GUARD) * sizeof *aux);
  pbidx_t *perm = malloc(nmax * sizeof *perm);
  pbidx_t *exp = malloc(nmax * sizeof *exp);
  uint64_t *c = malloc(nmax * sizeof *c);
  size_t ntrial = 0;

  /* n = 0: nothing read or written */
  for (size_t i = 0; i < GUARD; i++)
    s[i] = src[i] = dst[i] = aux[i] = SENT;
  rrsortx(0, c, s, aux);
  rrsortx_src(0, c, src, dst, aux);
  if (!(guard_ok(s, 0) && guard_ok(src, 0) && guard_ok(dst, 0) &&
        guard_ok(aux, 0))) {
    printf("FAIL n=0 wrote memory\n");
    fails++;
  }

  /* n = 1..130 and 5008, every pattern, 20 trials (2 at 5008 x 10 reps) */
  for (size_t n = 1; n <= 131; n++) {
    size_t nn = (n == 131) ? nmax : n;
    for (int pat = 0; pat < NPAT; pat++)
      for (int trial = 0; trial < 20; trial++) {
        fill(nn, pat, c, perm);
        stable_isort(nn, c, perm, exp);
        int bad = check_one(nn, c, perm, exp, s, src, dst, aux);
        if (bad) {
          printf("FAIL n=%zu pattern %s trial %d (code %d)\n", nn,
                 PATNAME[pat], trial, bad);
          fails++;
        }
        ntrial++;
      }
  }

  /* generation stamp wrap-around: the table must be cleared once. Stamp 1
   * inserts keys K in one first-appearance order (ids), stamp MAX other keys,
   * then the stamp wraps to 1 with K in another order: a slot left over from
   * the first stamp 1 would give a stale id. Steps 0 and 1 are one call each
   * (in place), step 2 both forms (stamps 1 and 2). */
  {
    const uint64_t K[3] = {0x1111, 0xFFFF000000000000ULL, 0x7};
    const size_t n = 65;
    for (int step = 0; step < 3; step++) {
      rsx_ctx.gen = step == 0 ? 0 : step == 1 ? UINT32_MAX - 1 : rsx_ctx.gen;
      for (size_t r = 0; r < n; r++) {
        c[r] = step == 1 ? rnd() % 5 : K[r % 3];
        perm[r] = (pbidx_t)(step == 2 ? n - 1 - r : r); /* K1 first */
      }
      stable_isort(n, c, perm, exp);
      int bad;
      if (step < 2) {
        memcpy(s, perm, n * sizeof *s);
        rrsortx(n, c, s, aux);
        bad = memcmp(s, exp, n * sizeof *s) != 0;
      } else {
        bad = check_one(n, c, perm, exp, s, src, dst, aux);
      }
      if (bad) {
        printf("FAIL gen wrap step %d (gen %u)\n", step, rsx_ctx.gen);
        fails++;
      }
      ntrial++;
    }
    if (rsx_ctx.gen != 2) {
      printf("FAIL gen wrap: stamp %u, expected 2\n", rsx_ctx.gen);
      fails++;
    }
  }

  /* OpenMP: per-thread scratch, grown at different n in every thread */
  int tfails = 0;
#pragma omp parallel num_threads(8) reduction(+ : tfails)
  {
    size_t tn = 1 + 977 * (size_t)omp_get_thread_num();
    pbidx_t *ts = malloc((nmax + GUARD) * sizeof *ts);
    pbidx_t *tsrc = malloc((nmax + GUARD) * sizeof *tsrc);
    pbidx_t *tdst = malloc((nmax + GUARD) * sizeof *tdst);
    pbidx_t *taux = malloc((nmax + GUARD) * sizeof *taux);
    pbidx_t *tperm = malloc(nmax * sizeof *tperm);
    pbidx_t *texp = malloc(nmax * sizeof *texp);
    uint64_t *tc = malloc(nmax * sizeof *tc);
    for (int t = 0; t < 40; t++) {
      size_t n = (tn + 613 * (size_t)t) % nmax + 1;
      for (size_t r = 0; r < n; r++) { /* thread-local rng, few keys */
        tc[r] = (r * 2654435761u + (size_t)t) % (1 + (t % 7) * 50);
        tperm[r] = (pbidx_t)(n - 1 - r);
      }
      stable_isort(n, tc, tperm, texp);
      tfails += check_one(n, tc, tperm, texp, ts, tsrc, tdst, taux) != 0;
    }
    free(ts), free(tsrc), free(tdst), free(taux);
    free(tperm), free(texp), free(tc);
  }
  if (tfails) {
    printf("FAIL omp: %d trials\n", tfails);
    fails += tfails;
  }

  free(s), free(src), free(dst), free(aux);
  free(perm), free(exp), free(c);
  if (fails) {
    printf("test_sort: %d FAILED (of %zu + 320 trials)\n", fails, ntrial);
    return 1;
  }
  puts("test_sort: OK");
  return 0;
}
