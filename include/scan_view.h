#ifndef SCAN_VIEW_H
#define SCAN_VIEW_H

#include "pbwt_col.h"
#include "utils.h"
#include <stdint.h>
#include <stdlib.h>

#define SV_SMALL 16u
#define SV_BLK 16u

typedef struct {
  uint64_t off;
  uint32_t n;
  uint32_t soff;
  uint32_t n_zeros;
  uint32_t zero;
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
int pbwt_sv_selfcheck(const pbwt_sv *sv, const column_vec *cols,
                      uint32_t n_haps, uint32_t stride);

static inline __attribute__((always_inline)) uint32_t
sv_count_le(const uint32_t *a, uint32_t n, uint32_t i) {
  uint32_t c = 0;
  for (uint32_t k = 0; k < n; k++)
    c += (a[k] <= i);
  return c;
}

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
  const uint32_t *sm = sv->smp + h->soff;
  uint32_t ns = (n + SV_BLK - 1) / SV_BLK;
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

static inline __attribute__((always_inline)) uint32_t
sv_fl(const pbwt_sv *sv, uint32_t c, uint32_t i, uint32_t r) {
  const uint64_t o = sv->h[c].off + r;
  return sv->tgt[o] + (i - sv->start[o]);
}

static inline __attribute__((always_inline)) uint32_t
sv_lf_r(const pbwt_sv *sv, uint32_t c, uint32_t x, uint32_t *r_out) {
  const sv_col *h = &sv->h[c - 1];
  const uint32_t n = h->n;
  const uint32_t *st = sv->start + h->off;
  const uint32_t *tg = sv->tgt + h->off;
  uint32_t a = (x >= h->n_zeros);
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
