#ifndef SCAN_VIEW_H
#define SCAN_VIEW_H

/*
 * Opt-in "scan view" (query -V / --scan-view, mode 0 only).
 *
 * A flat, uncompressed per-column copy of the information needed by the
 * hot run lookups, built once after pbwt_deserialize():
 *
 *   start[r] : first PBWT position of run r        (== c_arr_get(&col->p, r))
 *   tgt[r]   : FL image of start[r] in column c+1   (== fl(col, start[r], r))
 *
 * Every position of one run moves by the same amount under FL, so
 *   fl(col, i, r) == tgt[r] + (i - start[r])
 * and, conversely, LF (from column c+1 back to column c) is a search over
 * the tgt[] values of the runs with the right allele (targets of 0-runs are
 * increasing and tile [0, n_zeros), targets of 1-runs tile [n_zeros, n)).
 *
 * Run lookup (get_r equivalent, "how many starts <= i, excluding run 0"):
 *   n <= SV_SMALL : one linear, branch-free count over start[1..n-1]
 *   n >  SV_SMALL : (S6) binary search over a sampled index holding every
 *                   SV_BLK-th start, then a linear count inside one block of
 *                   SV_BLK contiguous starts.
 *
 * The original pbwt_col data is untouched and still used by every other
 * code path; the default (no -V) query path never reads this structure.
 */

#include "pbwt_col.h"
#include "utils.h"
#include <stdint.h>
#include <stdlib.h>

#define SV_SMALL 16u
#define SV_BLK 16u

typedef struct {
  uint64_t off;     /* offset of this column's runs in start[]/tgt[] */
  uint32_t n;       /* number of runs */
  uint32_t soff;    /* offset of this column's samples in smp[] (n > SV_SMALL) */
  uint32_t n_zeros; /* number of zeros in the column (== col->n_zeros) */
  uint32_t zero;    /* col->zero */
} sv_col;

typedef struct {
  uint32_t n_cols;
  sv_col *h;
  uint32_t *start;
  uint32_t *tgt;
  uint32_t *smp;
  uint64_t n_runs;
  uint64_t n_smp;
} pbwt_sv;

int pbwt_sv_build(pbwt_sv *sv, const pbwt_col *cols, uint32_t n_cols);
void pbwt_sv_free(pbwt_sv *sv);
/* Exhaustive self-check against get_r / fl / lf (debug aid). */
int pbwt_sv_selfcheck(const pbwt_sv *sv, const column_vec *cols,
                      uint32_t n_haps, uint32_t stride);

static inline __attribute__((always_inline)) uint32_t
sv_count_le(const uint32_t *a, uint32_t n, uint32_t i) {
  uint32_t c = 0;
  for (uint32_t k = 0; k < n; k++)
    c += (a[k] <= i);
  return c;
}

/* Equivalent of get_r(col, i): largest r with start[r] <= i, or 0. */
static inline __attribute__((always_inline)) uint32_t
sv_get_r(const pbwt_sv *sv, uint32_t c, uint32_t i) {
  const sv_col *h = &sv->h[c];
  const uint32_t n = h->n;
  const uint32_t *st = sv->start + h->off;
  if (n <= SV_SMALL) {
    if (n <= 1)
      return 0;
    return sv_count_le(st + 1, n - 1, i);
  }
  /* sampled index: smp[j] = st[j*SV_BLK], j in [0, ns) */
  const uint32_t *sm = sv->smp + h->soff;
  uint32_t ns = (n + SV_BLK - 1) / SV_BLK;
  /* largest j with sm[j] <= i (or 0) -- branchless lower-bound style */
  uint32_t base = 0, len = ns;
  while (len > 1) {
    uint32_t half = len >> 1;
    base = (sm[base + half] <= i) ? base + half : base;
    len -= half;
  }
  uint32_t b0 = base * SV_BLK;
  uint32_t e = b0 + SV_BLK;
  if (e > n)
    e = n;
  return b0 + sv_count_le(st + b0 + 1, e - b0 - 1, i);
}

/* Equivalent of fl(col_c, i, r). */
static inline __attribute__((always_inline)) uint32_t
sv_fl(const pbwt_sv *sv, uint32_t c, uint32_t i, uint32_t r) {
  const uint64_t o = sv->h[c].off + r;
  return sv->tgt[o] + (i - sv->start[o]);
}

/* Equivalent of lf(cols, c, x) for c > 0, additionally returning the run of
 * the result in column c-1 (so the caller needs no get_r on column c-1). */
static inline __attribute__((always_inline)) uint32_t
sv_lf_r(const pbwt_sv *sv, uint32_t c, uint32_t x, uint32_t *r_out) {
  const sv_col *h = &sv->h[c - 1];
  const uint32_t n = h->n;
  const uint32_t *st = sv->start + h->off;
  const uint32_t *tg = sv->tgt + h->off;
  uint32_t a = (x >= h->n_zeros);
  /* first run with allele a */
  uint32_t r0 = (get_ns(h->zero, 0) == a) ? 0 : 1;
  uint32_t m = (n > r0) ? (n - r0 + 1) / 2 : 0;
  uint32_t k;
  if (m <= SV_SMALL) {
    k = 0;
    for (uint32_t j = 1; j < m; j++)
      k += (tg[r0 + 2 * j] <= x);
  } else {
    uint32_t base = 0, len = m;
    while (len > 1) {
      uint32_t half = len >> 1;
      base = (tg[r0 + 2 * (base + half)] <= x) ? base + half : base;
      len -= half;
    }
    k = base;
  }
  uint32_t r = r0 + 2 * k;
  *r_out = r;
  return st[r] + (x - tg[r]);
}

#endif
