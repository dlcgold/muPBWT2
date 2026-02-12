#include "pbwt.h"
#include "c_arr.h"
#include "kvec.h"
#include "match.h"
#include "pbwt_col.h"
#include "phi.h"
#include "utils.h"
#include <stdint.h>
#include <stdio.h>
#include <sys/types.h>

void pbwt_build(char *filename, pbwt *pbwt, int threads) {
  omp_set_num_threads(threads);
  htsFile *fp = hts_open(filename, "rb");

  fprintf(stderr, "Reading %s\n", filename);

  if (fp == NULL) {
    fprintf(stderr, "%s NOT FOUND\n", filename);
    exit(-1);
  }

  bcf_hdr_t *hdr = bcf_hdr_read(fp);
  bcf1_t *rec = bcf_init();

  pbwt->n_haps = bcf_hdr_nsamples(hdr) * 2;
  pbwt->n_sites = 0;

  fprintf(stderr, "# haplotypes = %d\n", pbwt->n_haps);

  uint32_t *pa = (uint32_t *)malloc(pbwt->n_haps * sizeof(uint32_t));
  uint32_t *da = (uint32_t *)malloc(pbwt->n_haps * sizeof(uint32_t));
  uint32_t *l_pa = (uint32_t *)malloc(pbwt->n_haps * sizeof(uint32_t));
  uint32_t *l_da = (uint32_t *)malloc(pbwt->n_haps * sizeof(uint32_t));

  // uint32_t *thr = (uint32_t *)malloc(pbwt.n_haps * sizeof(uint32_t));
  // uint32_t *thr = NULL;

  int_vec *supp_b = (int_vec *)malloc(pbwt->n_haps * sizeof(int_vec));
  int_vec *supp_e = (int_vec *)malloc(pbwt->n_haps * sizeof(int_vec));

  int_vec *supp_pa_b = (int_vec *)malloc(pbwt->n_haps * sizeof(int_vec));
  int_vec *supp_da_b = (int_vec *)malloc(pbwt->n_haps * sizeof(int_vec));
  int_vec *supp_pa_e = (int_vec *)malloc(pbwt->n_haps * sizeof(int_vec));

  for (unsigned int i = 0; i < pbwt->n_haps; i++) {
    pa[i] = i;
    da[i] = 0;
    kv_init(supp_b[i]);
    kv_init(supp_e[i]);
    kv_init(supp_pa_b[i]);
    kv_init(supp_pa_e[i]);
    kv_init(supp_da_b[i]);
  }

  uint32_t c = 0;

  uint8_t *c_col = (uint8_t *)malloc(pbwt->n_haps * sizeof(uint8_t));

  column_vec pbwt_cols;
  kv_init(pbwt_cols);

  kv_init(pbwt->cols);
  while (bcf_read(fp, hdr, rec) >= 0) {
    pbwt_col ds_col = {0};

    pbwt->n_sites++;
    fprintf(stderr, "reading site = %d\r", c);

    bcf_unpack(rec, BCF_UN_ALL);
    uint32_t n_c = 0;
    int32_t *gt_arr = NULL, ngt_arr = 0;
    int i, j, ngt, nsmpl = bcf_hdr_nsamples(hdr);
    ngt = bcf_get_genotypes(hdr, rec, &gt_arr, &ngt_arr);
    int max_ploidy = ngt / nsmpl;

    for (i = 0; i < nsmpl; i++) {
      int32_t *ptr = gt_arr + i * max_ploidy;
      for (j = 0; j < max_ploidy; j++) {
        if (ptr[j] == bcf_int32_vector_end)
          break;

        if (bcf_gt_is_missing(ptr[j]))
          exit(-1);

        uint32_t idx = i + i + j;
        c_col[idx] = bcf_gt_allele(ptr[j]);
      }
    }
    free(gt_arr);
    pbwt_col col = build_col(c_col, pa, da, pbwt->n_haps);
    for (size_t r = 0; r < col.p.n; r++) {
      kv_push(uint32_t, supp_b[c_arr_get(&col.b_pa, r)], c);
      kv_push(uint32_t, supp_e[c_arr_get(&col.e_pa, r)], c);
      if (r == 0) {
        kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], pbwt->n_haps);
        kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], 0);
      } else {
        kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)],
                pa[c_arr_get(&col.p, r) - 1]);
        kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)],
                da[c_arr_get(&col.p, r)]);
      }
      if (r == col.p.n - 1) {
        kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], pbwt->n_haps);
      } else {
        kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)],
                pa[c_arr_get(&col.p, r + 1)]);
      }
    }

    memcpy(l_pa, pa, pbwt->n_haps * sizeof(uint32_t));
    memcpy(l_da, da, pbwt->n_haps * sizeof(uint32_t));

    KV_PUSH_COL_VEC(pbwt->cols, col);

    pbwt_update(c_col, &pa, &da, pbwt->n_haps);
    // free_pbwt_col(&col);
    c++;
  }

  // pbwt->cols = pbwt_cols;
  pbwt_col col = build_col(c_col, pa, da, pbwt->n_haps);
  KV_PUSH_COL_VEC(pbwt->cols, col);

  fprintf(stderr, "Building phi\n");
  memcpy(l_pa, pa, pbwt->n_haps * sizeof(uint32_t));
  memcpy(l_da, da, pbwt->n_haps * sizeof(uint32_t));
  for (size_t r = 0; r < col.p.n; r++) {
    kv_push(uint32_t, supp_b[c_arr_get(&col.b_pa, r)], c);
    kv_push(uint32_t, supp_e[c_arr_get(&col.e_pa, r)], c);
    if (r == 0) {
      kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], pbwt->n_haps);
      kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], 0);
    } else {
      kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)],
              pa[c_arr_get(&col.p, r) - 1]);
      kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)],
              da[c_arr_get(&col.p, r)]);
    }
    if (r == col.p.n - 1) {
      kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], pbwt->n_haps);
    } else {
      kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)],
              pa[c_arr_get(&col.p, r + 1)]);
    }
  }

  for (size_t i = 0; i < pbwt->n_haps; i++) {
    if (i == 0) {
      if (supp_pa_b[l_pa[i]].n == 0 ||
          supp_pa_b[l_pa[i]].a[supp_pa_b[l_pa[i]].n - 1] != pbwt->n_haps) {
        kv_push(uint32_t, supp_pa_b[l_pa[i]], pbwt->n_haps);
        kv_push(uint32_t, supp_da_b[l_pa[i]], 0);
      }
    } else {
      if (supp_pa_b[l_pa[i]].n == 0 ||
          supp_pa_b[l_pa[i]].a[supp_pa_b[l_pa[i]].n - 1] != l_pa[i - 1]) {
        kv_push(uint32_t, supp_pa_b[l_pa[i]], l_pa[i - 1]);
        kv_push(uint32_t, supp_da_b[l_pa[i]], l_da[i]);
      }
    }

    if (i == pbwt->n_haps - 1) {
      if (supp_pa_e[l_pa[i]].n == 0 ||
          supp_pa_e[l_pa[i]].a[supp_pa_b[l_pa[i]].n - 1] != pbwt->n_haps) {
        kv_push(uint32_t, supp_pa_e[l_pa[i]], pbwt->n_haps);
      }
    } else {
      if (supp_pa_e[l_pa[i]].n == 0 ||
          supp_pa_e[l_pa[i]].a[supp_pa_e[l_pa[i]].n - 1] != l_pa[i + 1]) {
        kv_push(uint32_t, supp_pa_e[l_pa[i]], l_pa[i + 1]);
      }
    }
  }

  build_phi(&pbwt->phi, supp_b, supp_e, supp_pa_b, supp_pa_e, supp_da_b,
            pbwt->n_haps, pbwt->n_sites + 1);

  for (size_t i = 0; i < pbwt->n_haps; i++) {
    kv_destroy(supp_b[i]);
    kv_destroy(supp_e[i]);
    kv_destroy(supp_pa_b[i]);
    kv_destroy(supp_pa_e[i]);
    kv_destroy(supp_da_b[i]);
  }
  free(supp_b);
  free(supp_e);
  free(supp_da_b);
  free(supp_pa_b);
  free(supp_pa_e);

  fprintf(stderr, "\n# sites = %d\n", pbwt->n_sites);

  free(c_col);
  free(pa);
  free(da);
  free(l_pa);
  free(l_da);

  bcf_destroy(rec);
  bcf_hdr_destroy(hdr);
  hts_close(fp);
}

void pbwt_update(uint8_t *col, uint32_t **pa, uint32_t **da, uint32_t n_h) {
  uint32_t *n_pa = malloc(n_h * sizeof(uint32_t));
  uint32_t *n_da = malloc(n_h * sizeof(uint32_t));

  uint32_t c_z = 0;
  uint32_t lcs = -1;

  for (size_t i = 0; i < n_h; i++) {
    lcs = U32_MIN(lcs, (*da)[i]);
    if (col[(*pa)[i]] == 0) {
      n_pa[c_z] = (*pa)[i];
      n_da[c_z] = lcs + 1;
      c_z++;
      lcs = UINT32_MAX;
    }
  }
  uint32_t c_o = 0;
  lcs = -1;
  for (size_t i = 0; i < n_h; i++) {
    lcs = U32_MIN(lcs, (*da)[i]);
    if (col[(*pa)[i]] == 1) {
      n_pa[c_z + c_o] = (*pa)[i];
      n_da[c_z + c_o] = lcs + 1;
      c_o++;
      lcs = UINT32_MAX;
    }
  }
  n_da[0] = 0;
  if (c_z != n_h) {
    n_da[c_z] = 0;
  }
  /* DBG_PRINT_ARRAY("%d", n_pa, n_h); */
  /* DBG_PRINT_ARRAY("%d", n_da, n_h); */
  free(*pa);
  free(*da);
  *da = n_da;
  *pa = n_pa;
}

void get_pbwt_col(uint8_t *col, uint32_t **pa, uint8_t **p_col, uint32_t n_h) {
  for (size_t i = 0; i < n_h; i++) {
    (*p_col)[i] = col[(*pa)[i]];
  }
}

uv_res get_uv(const pbwt_col *col, uint32_t r) {
  if (r == 0)
    return (uv_res){0, 0};

  uint32_t a = c_arr_get(&col->uv, r);
  uint32_t b = c_arr_get(&col->uv, r - 1);

  uint32_t u, v;
  if (r & 1) {
    u = a;
    v = b;
  } else {
    u = b;
    v = a;
  }

  if (!col->zero) {
    return (uv_res){v, u};
  }

  return (uv_res){u, v};
}

// assuming s is always the current run symboil, hence s is removed
uint32_t fl(const pbwt_col *col, uint32_t i, uint32_t r) {
  uv_res uv = get_uv(col, r);
  uint32_t run_start = c_arr_get(&col->p, r);
  uint32_t offset = i - run_start;
  uint8_t s = get_ns(col->zero, r);
  if (s == 0) {
    return uv.u + offset;
  } else {
    return col->n_zeros + uv.v + offset;
  }
}

uint32_t lf(const column_vec *cols, uint32_t col_idx, uint32_t i) {
  if (col_idx == 0)
    return 0;

  const pbwt_col *prev_col = &cols->a[col_idx - 1];
  uint32_t c0 = prev_col->n_zeros;

  int is_one = (i >= c0);
  uint32_t target_rank = is_one ? (i - c0) : i;

  size_t pos = 0;
  size_t n = prev_col->p.n;
  if (n > 0) {
    size_t step = 1ULL << (31 - __builtin_clz((uint32_t)n));
    for (; step > 0; step >>= 1) {
      size_t next_pos = pos + step;
      if (next_pos < n) {
        uv_res uv = get_uv(prev_col, (uint32_t)next_pos);
        uint32_t val = is_one ? uv.v : uv.u;
        if (val <= target_rank) {
          pos = next_pos;
        }
      }
    }
  }

  uv_res final_uv = get_uv(prev_col, (uint32_t)pos);
  uint32_t base_rank = is_one ? final_uv.v : final_uv.u;
  uint32_t offset = target_rank - base_rank;

  return c_arr_get(&prev_col->p, (uint32_t)pos) + offset;
}

/* uint32_t get_l(const pbwt *pbwt, const uint8_t *q, uint32_t i, uint32_t c_i)
 * { */
/*   int32_t t_i = (int32_t)i; */
/*   uint32_t t_lf = c_i; */
/*   uint32_t t_l = 0; */
/**/
/*   while (t_i >= 0) { */
/*     const pbwt_col *col = &pbwt->cols.a[t_i]; */
/*     uint32_t r = get_r(col, t_lf); */
/**/
/*     uint8_t s = get_ns(col->zero, r); */
/*     if (q[t_i] != s) { */
/*       break; */
/*     } */
/**/
/*     if (t_i > 0) { */
/*       t_lf = lf(&pbwt->cols, (uint32_t)t_i, t_lf); */
/*     } */
/**/
/*     t_i--; */
/*     t_l++; */
/*   } */
/**/
/*   return t_l; */
/* } */

/* uint32_t get_l(const pbwt *pbwt, const uint8_t *q, uint32_t i, uint32_t c_i)
 * { */
/*   int32_t t_i = (int32_t)i; */
/*   uint32_t t_lf = c_i; */
/*   uint32_t t_l = 0; */
/**/
/*   const pbwt_col *all_cols = pbwt->cols.a; */
/**/
/*   while (t_i >= 0) { */
/*     const pbwt_col *col = &all_cols[t_i]; */
/**/
/*     uint32_t r = get_r(col, t_lf); */
/*     if (q[t_i] != get_ns(col->zero, r)) { */
/*       break; */
/*     } */
/**/
/*     if (t_i > 0) { */
/*       t_lf = lf(&pbwt->cols, (uint32_t)t_i, t_lf); */
/*     } */
/**/
/*     t_i--; */
/*     t_l++; */
/*   } */
/**/
/*   return t_l; */
/* } */
uint32_t get_l(const pbwt *pbwt, const uint8_t *q, uint32_t i, uint32_t c_i) {
  int32_t t_i = (int32_t)i;
  uint32_t t_lf = c_i;
  uint32_t t_l = 0;
  uint32_t last_r = 0;

  const pbwt_col *all_cols = pbwt->cols.a;

  while (t_i >= 0) {
    __builtin_prefetch(&all_cols[t_i - 1], 0, 3);
    const pbwt_col *col = &all_cols[t_i];

    uint32_t r = get_r_with_hint(col, t_lf, last_r);
    last_r = r;

    if (q[t_i] != get_ns(col->zero, r)) {
      break;
    }

    if (t_i > 0) {
      t_lf = lf(&pbwt->cols, (uint32_t)t_i, t_lf);
    }

    t_i--;
    t_l++;
  }

  return t_l;
}

match_vec compute_smem(const pbwt *pbwt, const uint8_t *q, uint32_t q_n) {
  match_vec res;
  kv_init(res);

  uint32_t p = 0, p_p = 0;
  uint32_t l = 0, p_l = 0;

  pbwt_col *all_cols = pbwt->cols.a;
  uint32_t n_haps = pbwt->n_haps;
  uint32_t n_sites = pbwt->n_sites;

  pbwt_col *c_col = &all_cols[0];
  uint32_t c_p = c_arr_get(&c_col->e_pa, c_col->e_pa.n - 1);
  uint32_t c_i = n_haps - 1;
  uint32_t c_r = c_col->e_pa.n - 1;
  uint8_t c_s = get_ns(c_col->zero, c_r);
  uint32_t p_i = c_i;

  for (size_t i = 0; i < n_sites; i++) {
    c_col = &all_cols[i];
    uint8_t q_s = q[i];

    if (q_s == c_s) {
      DBG("match");
      p = c_p;
      l = (i != 0 && p_p == p) ? p_l + 1 : 1;
    } else {
      uint32_t t = c_arr_get(&c_col->t, c_r);
      uint32_t p_n = c_col->p.n;

      if (p_n == 1) {
        p = n_haps;
        l = 0;
        if (i < n_sites - 1) {
          pbwt_col *next = &all_cols[i + 1];
          c_p = c_arr_get(&next->e_pa, next->e_pa.n - 1);
          c_i = n_haps - 1;
          c_r = next->e_pa.n - 1;
          c_s = get_ns(next->zero, c_r);
        }
        goto check_match;
      }

      if (c_r != 0 && ((c_i < t) || (c_r == p_n - 1))) {
        // UP
        p_i = c_i;
        c_i = c_arr_get(&c_col->p, c_r) - 1;
        c_p = c_arr_get(&c_col->e_pa, c_r - 1);
        c_r--;
        uint32_t d = p_i - c_i;
        // l = MIN(get_l_u(pbwt, p_p, d, i), p_l) + 1;
        DBG("up at c = %d, pi = %d, ci = %d, d = %d, pp = %d, cp = %d, l = %d",
            i, p_i, c_i, d, p_p, c_p, l);
      } else {
        // DOWN
        p_i = c_i;
        c_i = c_arr_get(&c_col->p, c_r + 1);
        c_p = c_arr_get(&c_col->b_pa, c_r + 1);
        c_r++;
        uint32_t d = c_i - p_i;
        // l = MIN(get_l_d(pbwt, p_p, d, i), p_l) + 1;
        DBG("down at c = %d, pi = %d, ci = %d, d = %d, pp = %d, cp = %d, l = "
            "%d",
            i, p_i, c_i, d, p_p, c_p, l);
      }
      p = c_p;
      l = get_l(pbwt, q, i, c_i);
    }

    if (i < n_sites - 1) {
      pbwt_col *next = &all_cols[i + 1];
      c_i = fl(c_col, c_i, c_r);
      c_r = get_r(next, c_i);
      c_s = get_ns(next->zero, c_r);
    }

  check_match:
    if (i > 0 && p_p != p && p_l > 0 && p_l >= l) {
      match m = {.l = p_l,
                 .q_n = q_n,
                 .e = (uint32_t)(i - 1),
                 .h = get_haps_ms(pbwt, p_p, p_l, i - 1)};
      KV_PUSH_MATCH_VEC(res, m);
    }

    if (i == n_sites - 1 && l != 0) {
      match m = {.l = l,
                 .q_n = q_n,
                 .e = (uint32_t)i,
                 .h = get_haps_ms(pbwt, p, l, i)};
      KV_PUSH_MATCH_VEC(res, m);
    }
    DBG("update p = %d, l = %d", p, l);
    p_p = p;
    p_l = l;
  }
  return res;
}
/* match_vec compute_smem(const pbwt *pbwt, const uint8_t *q, uint32_t q_n) { */
/*   match_vec res; */
/*   kv_init(res); */
/**/
/*   uint32_t p = 0, p_p = 0; */
/*   uint32_t l = 0, p_l = 0; */
/**/
/*   pbwt_col *cols = pbwt->cols.a; */
/*   pbwt_col *curr_col = &cols[0]; */
/**/
/*   uint32_t c_p = c_arr_get(&curr_col->e_pa, curr_col->e_pa.n - 1); */
/*   uint32_t c_i = pbwt->n_haps - 1; */
/*   uint32_t c_r = curr_col->e_pa.n - 1; */
/*   uint8_t c_s = get_ns(curr_col->zero, c_r); */
/**/
/*   for (size_t i = 0; i < pbwt->n_sites; i++) { */
/*     curr_col = &cols[i]; */
/*     uint8_t q_s = q[i]; */
/**/
/*     if (q_s == c_s) { */
/*       p = c_p; */
/*       l = (i != 0 && p_p == p) ? p_l + 1 : 1; */
/**/
/*       if (i < pbwt->n_sites - 1) { */
/*         pbwt_col *next_col = &cols[i + 1]; */
/*         c_i = fl(curr_col, c_i, c_r); */
/*         c_r = get_r(next_col, c_i); */
/*         c_s = get_ns(next_col->zero, c_r); */
/*       } */
/*     } else { */
/*       uint32_t t = c_arr_get(&curr_col->t, c_r); */
/*       uint32_t p_n = curr_col->p.n; */
/**/
/*       if (p_n == 1) { */
/*         p = pbwt->n_haps; */
/*         l = 0; */
/*         if (i < pbwt->n_sites - 1) { */
/*           pbwt_col *next_col = &cols[i + 1]; */
/*           c_p = c_arr_get(&next_col->e_pa, next_col->e_pa.n - 1); */
/*           c_i = pbwt->n_haps - 1; */
/*           c_r = next_col->e_pa.n - 1; */
/*           c_s = get_ns(next_col->zero, c_r); */
/*         } */
/*       } else if (c_r != 0 && ((c_i < t) || (c_r == p_n - 1))) { */
/*         c_i = c_arr_get(&curr_col->p, c_r) - 1; */
/*         c_p = c_arr_get(&curr_col->e_pa, c_r - 1); */
/*         c_r--; */
/*         p = c_p; */
/*         l = get_l(pbwt, q, i, c_i); */
/**/
/*         if (i < pbwt->n_sites - 1) { */
/*           pbwt_col *next_col = &cols[i + 1]; */
/*           c_i = fl(curr_col, c_i, c_r); */
/*           c_r = get_r(next_col, c_i); */
/*           c_s = get_ns(next_col->zero, c_r); */
/*         } */
/*       } else { */
/*         c_i = c_arr_get(&curr_col->p, c_r + 1); */
/*         c_p = c_arr_get(&curr_col->b_pa, c_r + 1); */
/*         c_r++; */
/*         p = c_p; */
/*         l = get_l(pbwt, q, i, c_i); */
/**/
/*         if (i < pbwt->n_sites - 1) { */
/*           pbwt_col *next_col = &cols[i + 1]; */
/*           c_i = fl(curr_col, c_i, c_r); */
/*           c_r = get_r(next_col, c_i); */
/*           c_s = get_ns(next_col->zero, c_r); */
/*         } */
/*       } */
/*     } */
/**/
/*     if (i > 0 && p_l > 0 && p_l >= l) { */
/*       match m = {.l = p_l, */
/*                  .q_n = q_n, */
/*                  .e = (uint32_t)(i - 1), */
/*                  .h = get_haps_ms(pbwt, p_p, p_l, i - 1)}; */
/*       KV_PUSH_MATCH_VEC(res, m); */
/*     } */
/**/
/*   t  if (i == pbwt->n_sites - 1 && l != 0) { */
/*       match m = {.l = l, */
/*                  .q_n = q_n, */
/*                  .e = (uint32_t)i, */
/*                  .h = get_haps_ms(pbwt, p, l, i)}; */
/*       KV_PUSH_MATCH_VEC(res, m); */
/*     } */
/**/
/*     p_p = p; */
/*     p_l = l; */
/*   } */
/*   return res; */
/* } */
/* match_vec compute_smem(const pbwt *pbwt, const uint8_t *q, uint32_t q_n) { */
/**/
/*   match_vec res; */
/*   kv_init(res); */
/**/
/*   uint32_t p = 0; */
/*   uint32_t p_p = 0; */
/*   uint32_t l = 0; */
/*   uint32_t p_l = 0; */
/**/
/*   uint32_t c_p = c_arr_get(&pbwt->cols.a[0].e_pa, pbwt->cols.a[0].e_pa.n -
 * 1); */
/*   uint32_t c_i = pbwt->n_haps - 1; */
/*   uint32_t c_r = pbwt->cols.a[0].e_pa.n - 1; */
/*   uint8_t c_s = get_ns(pbwt->cols.a[0].zero, c_r); */
/*   DBG("start c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r, c_s);
 */
/**/
/*   uint32_t p_i = 0; */
/*   uint32_t p_r = 0; */
/*   uint8_t p_s = 0; */
/**/
/*   uint8_t q_s = 0; */
/**/
/*   for (size_t i = 0; i < pbwt->n_sites; i++) { */
/*     q_s = q[i]; */
/*     DBG("considering %d at column %zu", q_s, i); */
/**/
/*     if (q_s == c_s) { */
/*       DBG("match:\n"); */
/**/
/*       p = c_p; */
/**/
/*       if (i != 0 && p_p == p) { */
/*         l = p_l + 1; */
/*       } else { */
/*         l = 1; */
/*       } */
/*       DBG("update p = %d, l = %d", p, l); */
/**/
/*       if (i != pbwt->n_sites - 1) { */
/*         c_i = fl(&pbwt->cols.a[i], c_i, c_r); */
/*         c_r = get_r(&pbwt->cols.a[i + 1], c_i); */
/*         c_s = get_ns(pbwt->cols.a[i + 1].zero, c_r); */
/*         DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 */
/*             c_s); */
/*       } */
/*     } else { */
/*       uint32_t t = c_arr_get(&pbwt->cols.a[i].t, c_r); */
/*       if (pbwt->cols.a[i].p.n == 1) { */
/*         DBG("complete mismatch:\n"); */
/*         p = pbwt->n_haps; */
/**/
/*         l = 0; */
/*         DBG("update p = %d, l = %d", p, l); */
/**/
/*         if (i != pbwt->n_sites - 1) { */
/*           c_p = c_arr_get(&pbwt->cols.a[i + 1].e_pa, */
/*                           pbwt->cols.a[i + 1].e_pa.n - 1); */
/*           c_i = pbwt->n_haps - 1; */
/*           c_r = pbwt->cols.a[i + 1].e_pa.n - 1; */
/*           c_s = get_ns(pbwt->cols.a[i + 1].zero, c_r); */
/*           DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 */
/*               c_s); */
/*         } */
/*       } else if (c_r != 0 && ((c_i < t) || (c_r == pbwt->cols.a[i].p.n - 1)))
 * { */
/*         DBG("mismatch up:\n"); */
/*         c_i = c_arr_get(&pbwt->cols.a[i].p, c_r) - 1; */
/*         c_p = c_arr_get(&pbwt->cols.a[i].e_pa, c_r - 1); */
/*         c_r--; */
/*         DBG("up: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 * c_s); */
/**/
/*         p = c_p; */
/*         l = get_l(pbwt, q, i, c_i); */
/*         DBG("update p = %d, l = %d", p, l); */
/*         if (i != pbwt->n_sites - 1) { */
/*           c_i = fl(&pbwt->cols.a[i], c_i, c_r); */
/*           c_r = get_r(&pbwt->cols.a[i + 1], c_i); */
/*           c_s = get_ns(pbwt->cols.a[i + 1].zero, c_r); */
/*           DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 */
/*               c_s); */
/*         } */
/*       } else { */
/*         DBG("mismatch down:\n"); */
/*         c_i = c_arr_get(&pbwt->cols.a[i].p, c_r + 1); */
/*         c_p = c_arr_get(&pbwt->cols.a[i].b_pa, c_r + 1); */
/*         c_r++; */
/*         DBG("down: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 */
/*             c_s); */
/**/
/*         p = c_p; */
/*         l = get_l(pbwt, q, i, c_i); */
/*         DBG("update p = %d, l = %d", p, l); */
/**/
/*         if (i != pbwt->n_sites - 1) { */
/*           c_i = fl(&pbwt->cols.a[i], c_i, c_r); */
/*           c_r = get_r(&pbwt->cols.a[i + 1], c_i); */
/*           c_s = get_ns(pbwt->cols.a[i + 1].zero, c_r); */
/*           DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
 */
/*               c_s); */
/*         } */
/*       } */
/*     } */
/*     if (i != 0 && (p_l > 0 && p_l >= l)) { */
/*       DBG("match ending in %ld: row = %d, len = %d", i - 1, p_p, p_l); */
/*       int_vec haps = get_haps_ms(pbwt, p_p, p_l, i - 1); */
/*       DBG_PRINT_KARRAY("%d", haps); */
/*       match m; */
/*       m.l = p_l; */
/*       m.q_n = q_n; */
/*       m.e = i - 1; */
/*       m.h = haps; */
/*       KV_PUSH_MATCH_VEC(res, m); */
/*     } */
/*     if (i == pbwt->n_sites - 1 && l != 0) { */
/*       DBG("match ending in %ld: row = %d, len = %d", i, p, l); */
/*       int_vec haps = get_haps_ms(pbwt, p, l, i); */
/*       DBG_PRINT_KARRAY("%d", haps); */
/*       match m; */
/*       m.l = l; */
/*       m.q_n = q_n; */
/*       m.e = i; */
/*       m.h = haps; */
/*       KV_PUSH_MATCH_VEC(res, m); */
/*     } */
/*     DBG("p = %d, l = %d\n", p, l); */
/*     p_p = p; */
/*     p_l = l; */
/*     p_i = c_i; */
/*     p_r = c_r; */
/*     DBG("end cycle\n"); */
/*   } */
/*   return res; */
/* } */

int_vec get_haps_ms(const pbwt *pbwt, uint32_t p, uint32_t l, uint32_t c) {
  int_vec res;
  kv_init(res);

  kv_push(uint32_t, res, p);
  uint32_t t_p = p;

  bool d = true;
  uint32_t d_p = 0;
  bool u = true;
  uint32_t u_p = 0;

  /* map_res d_m = pbwt_for(pbwt, c_i, c_r, c); */
  /* d_m.i += 1; */
  /* map_res u_m = pbwt_for(pbwt, c_i, c_r, c); */

  while (d) {
    d_p = phi_inv_f(&pbwt->phi, t_p, c + 1);
    DBG("testing down %d", d_p);
    if (d_p == pbwt->n_haps)
      break;
    if (phi_l(&pbwt->phi, d_p, c + 1) >= l) {
      kv_push(uint32_t, res, d_p);
      t_p = d_p;
    } else {
      d = false;
    }
  }

  t_p = p;

  while (u) {
    u_p = phi_f(&pbwt->phi, t_p, c + 1);
    DBG("testing up %d", u_p);

    if (u_p == pbwt->n_haps)
      break;
    if (phi_l(&pbwt->phi, t_p, c + 1) >= l) {
      kv_push(uint32_t, res, u_p);
      t_p = u_p;
    } else {
      u = false;
    }
  }

  // sort_int_vec(&res);
  return res;
}
uint32_t get_l_u(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c) {
  if (p >= pbwt->n_haps || n == 0)
    return 0;

  uint32_t m = UINT32_MAX;
  uint32_t t_p = p;
  const uint32_t sentinel = pbwt->n_haps;

  for (uint32_t i = 0; i < n; i++) {
    uint32_t t_l = phi_l(&pbwt->phi, t_p, c);
    if (t_l < m)
      m = t_l;
    if (m == 0)
      return 0;

    t_p = phi_f(&pbwt->phi, t_p, c);

    if (t_p >= sentinel)
      break;
  }
  return m;
}
uint32_t get_l_d(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c) {
  uint32_t m = UINT32_MAX;
  uint32_t t_p = p;
  uint32_t sentinel = pbwt->n_haps;

  for (size_t i = 0; i < n; i++) {
    uint32_t next_p = phi_inv_f(&pbwt->phi, t_p, c);

    if (next_p >= sentinel)
      break;

    uint32_t t_l = phi_l(&pbwt->phi, next_p, c);

    if (t_l < m)
      m = t_l;
    if (m == 0)
      break;

    t_p = next_p;
  }
  return (m == UINT32_MAX) ? 0 : m;
}
/* uint32_t get_l_u(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c) { */
/*   int32_t m = INT32_MAX; */
/*   uint32_t u_p = 0; */
/*   uint32_t t_p = p; */
/*   for (size_t i = 0; i < n && m > 0; i++) { */
/*     u_p = phi_f(&pbwt->phi, t_p, c); */
/*     DBG("new up to %d", u_p); */
/*     if (u_p == pbwt->n_haps) */
/*       break; */
/*     uint32_t t_l = phi_l(&pbwt->phi, t_p, c); */
/*     DBG("new up l %d", t_l); */
/**/
/*     if (t_l < m) { */
/*       m = t_l; */
/*     } */
/*     t_p = u_p; */
/*   } */
/*   return m; */
/* } */
/**/
/* uint32_t get_l_d(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c) { */
/*   int32_t m = INT32_MAX; */
/*   uint32_t d_p = 0; */
/*   uint32_t t_p = p; */
/*   for (size_t i = 0; i < n && m > 0; i++) { */
/*     d_p = phi_inv_f(&pbwt->phi, t_p, c); */
/*     DBG("new down to %d", d_p); */
/**/
/*     if (d_p == pbwt->n_haps) */
/*       break; */
/*     uint32_t t_l = phi_l(&pbwt->phi, d_p, c); */
/*     DBG("new down l %d", t_l); */
/**/
/*     if (t_l < m) { */
/*       m = t_l; */
/*     } */
/*     t_p = d_p; */
/*   } */
/*   return m; */
/* } */

void pbwt_query(const pbwt *pbwt, const char *filename, int threads) {
  omp_set_num_threads(threads);
  htsFile *fp = hts_open(filename, "rb");

  fprintf(stderr, "Reading %s\n", filename);

  if (fp == NULL) {
    fprintf(stderr, "%s NOT FOUND\n", filename);
    exit(-1);
  }

  bcf_hdr_t *hdr = bcf_hdr_read(fp);
  bcf1_t *rec = bcf_init();

  uint32_t n = bcf_hdr_nsamples(hdr) * 2;

  fprintf(stderr, "Found %d queries\n", n);
  uint32_t check_s = 0;

  // c_bv *q_p = (c_bv *)malloc(n * sizeof(c_bv));
  uint8_t **q_p = malloc(n * sizeof(uint8_t *));

  match_vec *matches = (match_vec *)malloc(n * sizeof(match_vec));

  for (size_t i = 0; i < n; i++) {
    // q_p[i] = c_bv_init(pbwt->n_sites);
    q_p[i] = malloc(pbwt->n_sites * sizeof(uint8_t));
    kv_init(matches[i]);
  }
  fprintf(stderr, "Allocated arrays for queries\n");
  bool check = true;

  while (bcf_read(fp, hdr, rec) >= 0) {

    check_s++;

    bcf_unpack(rec, BCF_UN_ALL);
    uint32_t n_c = 0;
    int32_t *gt_arr = NULL, ngt_arr = 0;
    int i, j, ngt, nsmpl = bcf_hdr_nsamples(hdr);
    ngt = bcf_get_genotypes(hdr, rec, &gt_arr, &ngt_arr);
    int max_ploidy = ngt / nsmpl;
    /* if (check && max_ploidy < n) { */
    /*   n = max_ploidy; */
    /*   check = false; */
    /*   q_p = (c_bv *)realloc(q_p, n * sizeof(c_bv)); */
    /*   matches = (match_vec *)realloc(matches, n * sizeof(match_vec)); */
    /* } */

    for (i = 0; i < nsmpl; i++) {
      int32_t *ptr = gt_arr + i * max_ploidy;
      for (j = 0; j < max_ploidy; j++) {
        if (ptr[j] == bcf_int32_vector_end)
          break;

        if (bcf_gt_is_missing(ptr[j]))
          exit(-1);

        uint32_t idx = i + i + j;
        uint32_t b = bcf_gt_allele(ptr[j]);
        if (b == 1) {
          // c_bv_set(&q_p[idx], check_s - 1);
          q_p[idx][check_s - 1] = 1;
        } else {
          q_p[idx][check_s - 1] = 0;
        }
      }
    }
    free(gt_arr);
  }
  bcf_destroy(rec);
  bcf_hdr_destroy(hdr);
  bcf_close(fp);

  if (check_s != pbwt->n_sites) {
    fprintf(stderr, "ERROR: pbwt sites = %d and query sites = %d",
            pbwt->n_sites, check_s);
    exit(-1);
  }

  fprintf(stderr, "Loaded queries\n");
  // #pragma omp parallel for
#pragma omp parallel for default(none) shared(matches, pbwt, q_p, n)
  for (size_t i = 0; i < n; i++) {
    matches[i] = compute_smem(pbwt, q_p[i], i);
  }

  for (size_t i = 0; i < n; i++) {
    free(q_p[i]);
  }
  free(q_p);

  for (size_t i = 0; i < n; i++) {
    match_vec_print(&matches[i]);
    match_vec_free(&matches[i]);
  }
  free(matches);
}

void free_pbwt(pbwt *p) {
  if (!p)
    return;

  for (size_t i = 0; i < p->n_sites + 1; i++) {
    free_pbwt_col(&p->cols.a[i]);
  }
  kv_destroy(p->cols);

  phi_free(&p->phi);
  p->n_haps = 0;
  p->n_sites = 0;
}

int pbwt_serialize_gz(const char *path, const pbwt *p) {
  if (!path || !p)
    return -1;

  gzFile fp = gzopen(path, "wb");
  if (fp == NULL)
    return -1;

  gzwrite(fp, &p->n_haps, sizeof(uint32_t));
  gzwrite(fp, &p->n_sites, sizeof(uint32_t));

  for (size_t i = 0; i < p->cols.n; i++) {
    pbwt_col_serialize_gz(fp, &p->cols.a[i]);
  }

  phi_serialize_gz(&p->phi, fp);

  gzclose(fp);
  return 0;
}

int pbwt_deserialize_gz(const char *path, pbwt *p) {
  if (!path || !p)
    return -1;

  gzFile fp = gzopen(path, "rb");
  if (fp == NULL)
    return -1;

  if (gzread(fp, &p->n_haps, sizeof(uint32_t)) != sizeof(uint32_t))
    goto error;
  if (gzread(fp, &p->n_sites, sizeof(uint32_t)) != sizeof(uint32_t))
    goto error;

  p->cols.n = p->n_sites + 1;
  p->cols.m = p->n_sites + 1;
  p->cols.a = (pbwt_col *)malloc(sizeof(pbwt_col) * p->cols.n);

  for (size_t i = 0; i < p->cols.n; i++) {
    if (pbwt_col_deserialize_gz(fp, &p->cols.a[i]) != 0)
      goto error;
  }

  if (phi_deserialize_gz(&p->phi, fp) != 0)
    goto error;

  gzclose(fp);
  return 0;

error:
  gzclose(fp);
  return -1;
}

int pbwt_serialize(FILE *fp, const pbwt *p) {
  if (!fp || !p)
    return -1;
  fwrite(&p->n_haps, sizeof(uint32_t), 1, fp);
  fwrite(&p->n_sites, sizeof(uint32_t), 1, fp);
  for (size_t i = 0; i < p->cols.n; i++) {
    pbwt_col_serialize(fp, &p->cols.a[i]);
  }
  phi_serialize(&p->phi, fp);
  return 0;
}

int pbwt_deserialize(FILE *fp, pbwt *p) {
  if (!fp || !p)
    return -1;
  fread(&p->n_haps, sizeof(uint32_t), 1, fp);
  fread(&p->n_sites, sizeof(uint32_t), 1, fp);
  p->cols.n = p->n_sites + 1;
  p->cols.m = p->n_sites + 1;
  p->cols.a = (pbwt_col *)malloc(sizeof(pbwt_col) * (p->n_sites + 1));
  for (size_t i = 0; i < p->cols.n; i++) {
    // printf("column %zu\n", i);
    pbwt_col_deserialize(fp, &p->cols.a[i]);
  }
  phi_deserialize(&p->phi, fp);
  return 0;
}

void print_pbwt(const pbwt *p) {
  if (!p)
    return;

  printf("Number of haplotypes: %u\n", p->n_haps);
  printf("Number of sites: %u\n", p->n_sites);

  for (size_t i = 0; i < p->cols.n; ++i) {
    printf("\n--- Column %zu ---\n", i);
    print_pbwt_col(&p->cols.a[i], p->n_haps);
  }
  phi_print(&p->phi);
}

void print_pa(const pbwt *p, uint32_t c) {
  int_vec pa;
  kv_init(pa);

  uint32_t s = c_arr_get(&p->cols.a[c].b_pa, 0);
  DBG("considering %d", s);
  kv_push(uint32_t, pa, s);
  uint32_t n = phi_inv_f(&p->phi, s, c);
  DBG("considering %d", n);
  while (n != p->n_haps) {
    kv_push(uint32_t, pa, n);
    n = phi_inv_f(&p->phi, n, c);
    DBG("considering %d", n);
  }
  print_kvec_uint32(&pa);
}

void print_da(const pbwt *p, uint32_t c) {
  int_vec da;
  kv_init(da);

  uint32_t s = c_arr_get(&p->cols.a[c].b_pa, 0);
  /* printf("considering %d\n", s); */
  kv_push(uint32_t, da, phi_l(&p->phi, s, c));
  uint32_t n = phi_inv_f(&p->phi, s, c);
  /* printf("considering %d\n", n); */
  while (n != p->n_haps) {
    kv_push(uint32_t, da, phi_l(&p->phi, n, c));
    n = phi_inv_f(&p->phi, n, c);
    /* printf("considering %d\n", n); */
  }
  print_kvec_uint32(&da);
}

#if 0
void print_lce(const pbwt *pbwt, uint32_t c) {
  const pbwt_col *col = &pbwt->cols.a[c];
  uint32_t n_haps = pbwt->n_haps;

  for (uint32_t i = 0; i < n_haps; i++) {
    for (uint32_t j = i + 1; j < n_haps; j++) {

      uint32_t r_i = c_arr_rank(&col->b_s, i + 1) - 1;

      uint32_t r_j = c_arr_rank(&col->b_s, j + 1) - 1;
      /* printf("%d %d\n", r_i, r_j); */

      uint32_t lce = pbwt_lce(pbwt, i, r_i, j, r_j, c);

      printf("(%d, %d, %d)\n", i, j, lce);
    }
  }
  printf("\n");
}

void print_row(const pbwt *pbwt, uint32_t r) {
  uint32_t n_sites = pbwt->n_sites;
  uint32_t p = r;
  uint32_t run = c_arr_rank(&pbwt->cols.a[0].f_s, r + 1) - 1;

  for (uint32_t c = 0; c < n_sites; c++) {
    const pbwt_col *col = &pbwt->cols.a[c];
    uint32_t bit = c_bv_get(&col->b_bits, run);
    printf("%u", bit);

    if (col->cf_ds > 0) {
      map_res m = pbwt_for(pbwt, p, run, c);
      if (m.i == UINT32_MAX)
        break;
      p = m.i;
      run = m.r;
    }
  }

  printf("\n");
}
#endif
