#include "scan_view.h"
#include "pbwt.h"
#include <stdio.h>
#include <string.h>

int pbwt_sv_build(pbwt_sv *sv, const pbwt_col *cols, uint32_t n_cols) {
  memset(sv, 0, sizeof(*sv));
  sv->n_cols = n_cols;
  sv->h = (sv_col *)malloc(sizeof(sv_col) * (size_t)n_cols);
  if (!sv->h)
    return -1;
  uint64_t nr = 0, ns = 0;
  for (uint32_t c = 0; c < n_cols; c++) {
    uint32_t n = (uint32_t)cols[c].p.n;
    sv->h[c].off = nr;
    sv->h[c].n = n;
    sv->h[c].n_zeros = cols[c].n_zeros;
    sv->h[c].zero = cols[c].zero ? 1 : 0;
    sv->h[c].soff = (uint32_t)ns;
    nr += n;
    if (n > SV_SMALL)
      ns += (n + SV_BLK - 1) / SV_BLK;
  }
  if (ns > UINT32_MAX) {
    fprintf(stderr, "scan view: too many samples\n");
    return -1;
  }
  sv->n_runs = nr;
  sv->n_smp = ns;
  sv->start = (uint32_t *)malloc(sizeof(uint32_t) * (nr ? nr : 1));
  sv->tgt = (uint32_t *)malloc(sizeof(uint32_t) * (nr ? nr : 1));
  sv->smp = (uint32_t *)malloc(sizeof(uint32_t) * (ns ? ns : 1));
  if (!sv->start || !sv->tgt || !sv->smp)
    return -1;

#pragma omp parallel for schedule(dynamic, 1024)
  for (uint32_t c = 0; c < n_cols; c++) {
    const pbwt_col *col = &cols[c];
    uint32_t n = sv->h[c].n;
    uint32_t *st = sv->start + sv->h[c].off;
    uint32_t *tg = sv->tgt + sv->h[c].off;
    for (uint32_t r = 0; r < n; r++) {
      uint32_t s = c_arr_get(&col->p, r);
      st[r] = s;
      /* the last column has no successor; its tgt is never read */
      tg[r] = (c + 1 < n_cols) ? fl(col, s, r) : 0;
    }
    if (n > SV_SMALL) {
      uint32_t *sm = sv->smp + sv->h[c].soff;
      for (uint32_t j = 0; j * SV_BLK < n; j++)
        sm[j] = st[j * SV_BLK];
    }
  }
  return 0;
}

void pbwt_sv_free(pbwt_sv *sv) {
  free(sv->h);
  free(sv->start);
  free(sv->tgt);
  free(sv->smp);
  memset(sv, 0, sizeof(*sv));
}

int pbwt_sv_selfcheck(const pbwt_sv *sv, const column_vec *cols,
                      uint32_t n_haps, uint32_t stride) {
  uint64_t bad = 0, tested = 0;
#pragma omp parallel for schedule(dynamic, 256) reduction(+ : bad, tested)
  for (uint32_t c = 0; c < sv->n_cols; c++) {
    const pbwt_col *col = &cols->a[c];
    for (uint32_t i = (c * 7919u) % stride; i < n_haps; i += stride) {
      tested++;
      uint32_t r = get_r(col, i);
      if (sv_get_r(sv, c, i) != r) {
        bad++;
        continue;
      }
      if (c + 1 < sv->n_cols && sv_fl(sv, c, i, r) != fl(col, i, r))
        bad++;
      if (c > 0) {
        uint32_t rr;
        uint32_t x = sv_lf_r(sv, c, i, &rr);
        if (x != lf(cols, c, i) || rr != get_r(&cols->a[c - 1], x))
          bad++;
      }
    }
  }
  fprintf(stderr, "scan view selfcheck: %lu positions tested, %lu mismatches\n",
          (unsigned long)tested, (unsigned long)bad);
  return bad ? -1 : 0;
}
