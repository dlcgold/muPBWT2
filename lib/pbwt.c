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
    /* for (size_t r = 0; r < col.p.n; r++) { */
    /*   kv_push(uint32_t, supp_b[c_arr_get(&col.b_pa, r)], c); */
    /*   kv_push(uint32_t, supp_e[c_arr_get(&col.e_pa, r)], c); */
    /*   if (r == 0) { */
    /*     kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], pbwt->n_haps);
     */
    /*     kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], 0); */
    /*   } else { */
    /*     kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], */
    /*             pa[c_arr_get(&col.p, r - 1)]); */
    /*     kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], */
    /*             da[c_arr_get(&col.p, r)]); */
    /*   } */
    /*   if (r == col.p.n - 1) { */
    /*     kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], pbwt->n_haps);
     */
    /*   } else { */
    /*     kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], */
    /*             pa[c_arr_get(&col.p, r + 1)]); */
    /*   } */
    /* } */

    for (size_t r = 0; r < col.p.n; r++) {
      size_t b = col.b_pa.a[r];
      size_t e = col.e_pa.a[r];
      size_t prev_p = (r > 0) ? col.p.a[r - 1] : 0;
      size_t curr_p = col.p.a[r];

      kv_push(uint32_t, supp_b[b], c);
      kv_push(uint32_t, supp_e[e], c);

      if (r == 0) {
        kv_push(uint32_t, supp_pa_b[b], pbwt->n_haps);
        kv_push(uint32_t, supp_da_b[b], 0);
      } else {
        kv_push(uint32_t, supp_pa_b[b], pa[prev_p]);
        kv_push(uint32_t, supp_da_b[b], da[curr_p]);
      }

      if (r == col.p.n - 1) {
        kv_push(uint32_t, supp_pa_e[e], pbwt->n_haps);
      } else {
        kv_push(uint32_t, supp_pa_e[e], pa[col.p.a[r + 1]]);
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
  /* for (size_t r = 0; r < col.p.n; r++) { */
  /*   kv_push(uint32_t, supp_b[c_arr_get(&col.b_pa, r)], c); */
  /*   kv_push(uint32_t, supp_e[c_arr_get(&col.e_pa, r)], c); */
  /*   if (r == 0) { */
  /*     kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], pbwt->n_haps); */
  /*     kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], 0); */
  /*   } else { */
  /*     kv_push(uint32_t, supp_pa_b[c_arr_get(&col.b_pa, r)], */
  /*             pa[c_arr_get(&col.p, r - 1)]); */
  /*     kv_push(uint32_t, supp_da_b[c_arr_get(&col.b_pa, r)], */
  /*             da[c_arr_get(&col.p, r)]); */
  /*   } */
  /*   if (r == col.p.n - 1) { */
  /*     kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], pbwt->n_haps); */
  /*   } else { */
  /*     kv_push(uint32_t, supp_pa_e[c_arr_get(&col.e_pa, r)], */
  /*             pa[c_arr_get(&col.p, r + 1)]); */
  /*   } */
  /* } */

  for (size_t r = 0; r < col.p.n; r++) {
    size_t b = col.b_pa.a[r];
    size_t e = col.e_pa.a[r];
    size_t prev_p = (r > 0) ? col.p.a[r - 1] : 0;
    size_t curr_p = col.p.a[r];

    kv_push(uint32_t, supp_b[b], c);
    kv_push(uint32_t, supp_e[e], c);

    if (r == 0) {
      kv_push(uint32_t, supp_pa_b[b], pbwt->n_haps);
      kv_push(uint32_t, supp_da_b[b], 0);
    } else {
      kv_push(uint32_t, supp_pa_b[b], pa[prev_p]);
      kv_push(uint32_t, supp_da_b[b], da[curr_p]);
    }

    if (r == col.p.n - 1) {
      kv_push(uint32_t, supp_pa_e[e], pbwt->n_haps);
    } else {
      kv_push(uint32_t, supp_pa_e[e], pa[col.p.a[r + 1]]);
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

uv_res get_uv(const pbwt_col *col, uint32_t r) {
  if (r == 0)
    return (uv_res){0, 0};

  uint32_t a = col->uv.a[r];
  uint32_t b = col->uv.a[r - 1];

  uint32_t u = b ^ ((b ^ a) & (r & 1 ? 1U : 0));
  uint32_t v = a ^ ((a ^ b) & (r & 1 ? 1U : 0));

  uint32_t swap_mask = (uint32_t)(!col->zero);
  return (uv_res){(u & ~swap_mask) | (v & swap_mask),
                  (v & ~swap_mask) | (u & swap_mask)};
}

uint32_t get_r(const pbwt_col *col, uint32_t i) {
  if (col->p.n == 0)
    return 0;

  size_t l = 0;
  size_t r = col->p.n - 1;
  size_t pos = 0;

  uint32_t last = col->p.a[col->p.n - 1];
  pos = col->p.n - 1;
  pos = pos - ((i < last) ? (pos) : 0);
  if (i < last) {
    l = 0;
    r = col->p.n - 1;
    while (l <= r) {
      size_t m = l + ((r - l) >> 1);
      uint32_t val = col->p.a[m];
      size_t take_left = (val > i);
      size_t take_right = !take_left;
      pos = take_right ? m : pos;
      l = take_right ? m + 1 : l;
      r = take_left ? m - 1 : r;
    }
  }

  return (uint32_t)pos;
}
#if 0
uint32_t pbwt_lce(const pbwt *pbwt, uint32_t i1, uint32_t r1, uint32_t i2,
                  uint32_t r2, uint32_t c_start) {
  uint32_t c = c_start;

  uint32_t p1 = i1, pr1 = r1;
  uint32_t p2 = i2, pr2 = r2;

  const pbwt_col *col = &pbwt->cols.a[c];
  uint32_t bit1 = c_bv_get(&col->b_bits, r1);
  uint32_t bit2 = c_bv_get(&col->b_bits, r2);

  /* printf("%d: (%d, %d) -> %d vs (%d, %d)-> %d\n", c, i1, r1, bit1, i2, r2, */
  /*        bit2); */

  if (bit1 != bit2)
    return 0;

  uint32_t len = 1;
  while (c > 0) {

    map_res m1 = pbwt_back(pbwt, p1, pr1, c);
    map_res m2 = pbwt_back(pbwt, p2, pr2, c);
    c--;
    col = &pbwt->cols.a[c];

    if (m1.i == UINT32_MAX || m2.i == UINT32_MAX)
      break;

    bit1 = c_bv_get(&col->b_bits, m1.r);
    bit2 = c_bv_get(&col->b_bits, m2.r);
    /* printf("%d: (%d, %d) -> %d vs (%d, %d)-> %d\n", c, m1.i, m1.r, bit1,
     * m2.i, */
    /*        m2.r, bit2); */

    if (bit1 != bit2)
      break;

    len++;

    p1 = m1.i;
    pr1 = m1.r;

    p2 = m2.i;
    pr2 = m2.r;
  }

  return len;
}

lce_res pbwt_lce_best(const pbwt *pbwt, uint32_t i1, uint32_t r1, uint32_t i2,
                      uint32_t r2, uint32_t i3, uint32_t r3, uint32_t c_start) {
  uint32_t c = c_start;

  uint32_t p1 = i1, pr1 = r1;
  uint32_t p2 = i2, pr2 = r2;
  uint32_t p3 = i3, pr3 = r3;

  uint32_t len1 = 0, len2 = 0;
  bool active1 = true, active2 = true;

  const pbwt_col *col = &pbwt->cols.a[c];
  uint32_t bit1 = c_bv_get(&col->b_bits, r1);
  uint32_t bit2 = c_bv_get(&col->b_bits, r2);
  uint32_t bit3 = c_bv_get(&col->b_bits, r3);

  if (bit1 != bit2)
    active1 = false;
  else
    len1 = 1;
  if (bit1 != bit3)
    active2 = false;
  else
    len2 = 1;

  while (c > 0 && (active1 || active2)) {
    map_res m1 = pbwt_back(pbwt, p1, pr1, c);
    map_res m2 = pbwt_back(pbwt, p2, pr2, c);
    map_res m3 = pbwt_back(pbwt, p3, pr3, c);
    c--;

    col = &pbwt->cols.a[c];

    if (active1) {
      if (m1.i == UINT32_MAX || m2.i == UINT32_MAX ||
          c_bv_get(&col->b_bits, m1.r) != c_bv_get(&col->b_bits, m2.r)) {
        active1 = false;
      } else {
        len1++;
        p1 = m1.i;
        pr1 = m1.r;
      }
    }

    if (active2) {
      if (m1.i == UINT32_MAX || m3.i == UINT32_MAX ||
          c_bv_get(&col->b_bits, m1.r) != c_bv_get(&col->b_bits, m3.r)) {
        active2 = false;
      } else {
        len2++;
        p3 = m3.i;
        pr3 = m3.r;
      }
    }

    p2 = m2.i;
    pr2 = m2.r;
  }

  lce_res res;
  if (len1 >= len2) {
    res.r = i2;
    res.l = len1;
  } else {
    res.r = i3;
    res.l = len2;
  }
  return res;
}

match_vec compute_smem(const pbwt *pbwt, const uint8_t *q, uint32_t q_n) {
  /* if (pbwt->n_sites != q->nbits) { */
  /*   fprintf(stderr, "ERROR: pbwt sites = %d and query sites = %ld", */
  /*           pbwt->n_sites, q->nbits); */
  /*   exit(-1); */
  /* } */

  match_vec res;
  kv_init(res);

  uint32_t p = 0;
  uint32_t p_p = 0;
  uint32_t l = 0;
  uint32_t p_l = 0;

  uint32_t c_p = c_arr_get(&pbwt->cols.a[0].e_pa, pbwt->cols.a[0].e_pa.n - 1);
  uint32_t c_i = pbwt->n_haps - 1;
  uint32_t c_r = pbwt->cols.a[0].e_pa.n - 1;
  uint8_t c_s = c_bv_get(&pbwt->cols.a[0].f_bits, c_r);

  uint32_t p_i = 0;
  uint32_t p_r = 0;
  uint8_t p_s = 0;

  uint8_t q_s = 0;

  for (size_t i = 0; i < pbwt->n_sites; i++) {
    // q_s = c_bv_get(q, i);
    q_s = q[i];
    DBG("at %ld qith q_b = %d: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", i,
        q_s, c_p, c_i, c_r, c_s);
    if (q_s == c_s) {
      DBG("match:\n");

      p = c_p;

      if (i != 0 && p_p == p) {
        l = p_l + 1;
      } else {
        l = 1;
      }

      if (i != pbwt->n_sites - 1) {
        map_res map = pbwt_for(pbwt, c_i, c_r, i);
        c_i = map.i;
        c_r = map.r;
        c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
        DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
            c_s);
      }
    } else {
      uint32_t c_d = c_bv_count_eq_bit(&pbwt->cols.a[i].f_bits, q_s);
      if (c_d == 0) {
        DBG("complete mismatch:\n");
        /* c_bv_print(&pbwt->cols.a[i].f_bits); */
        /* for (size_t j = 0; j < pbwt->cols.a[i].f_bits.nbits; j++) { */
        /*   printf("%d", c_bv_get(&pbwt->cols.a[i].f_bits, j)); */
        /* } */
        /* printf("\n"); */

        p = pbwt->n_haps;

        l = 0;

        if (i != pbwt->n_sites - 1) {
          c_p = c_arr_get(&pbwt->cols.a[i + 1].e_pa,
                          pbwt->cols.a[i + 1].e_pa.n - 1);
          c_i = pbwt->n_haps - 1;
          c_r = pbwt->cols.a[i + 1].e_pa.n - 1;
          c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
          DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
              c_s);
        }
      } else {

        if (c_r == pbwt->cols.a[i].f_bits.nbits - 1) {
          DBG("mismatch at last run:\n");
          uint32_t t_r = c_bv_prev_diff(&pbwt->cols.a[i].f_bits, c_r);
          uint32_t t_i = c_arr_get(&pbwt->cols.a[i].f_s, t_r + 1) - 1;
          uint32_t t_p = c_arr_get(&pbwt->cols.a[i].e_pa, t_r);

          p = t_p;

          if (i == 0) {
            l = 1;
          } else {
            if (p_l == 0) {
              l = 1;
            } else {
              uint32_t c_rb = c_arr_rank(&pbwt->cols.a[i].b_s, c_i + 1) - 1;
              uint32_t t_rb = c_arr_rank(&pbwt->cols.a[i].b_s, t_i + 1) - 1;

              map_res c = pbwt_back(pbwt, c_i, c_rb, i);
              map_res t = pbwt_back(pbwt, t_i, t_rb, i);

              uint32_t lce_r = pbwt_lce(pbwt, c.i, c.r, t.i, t.r, i - 1);

              DBG("lce_l = %d\n", lce_r);
              l = MIN(p_l, lce_r) + 1;
            }
          }

          c_p = t_p;
          c_i = t_i;
          c_r = t_r;

          if (i != pbwt->n_sites - 1) {
            map_res map = pbwt_for(pbwt, c_i, c_r, i);
            c_i = map.i;
            c_r = map.r;
            c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
            DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
                c_s);
          }

        } else if (c_r == 0) {
          DBG("mismatch at first run:\n");
          uint32_t t_r = c_bv_next_diff(&pbwt->cols.a[i].f_bits, c_r);
          uint32_t t_i = c_arr_get(&pbwt->cols.a[i].f_s, t_r);
          uint32_t t_p = c_arr_get(&pbwt->cols.a[i].b_pa, t_r);

          p = t_p;

          if (i == 0) {
            l = 1;
          } else {
            if (p_l == 0) {
              l = 1;
            } else {

              uint32_t c_rb = c_arr_rank(&pbwt->cols.a[i].b_s, c_i + 1) - 1;
              uint32_t t_rb = c_arr_rank(&pbwt->cols.a[i].b_s, t_i + 1) - 1;

              map_res c = pbwt_back(pbwt, c_i, c_rb, i);
              map_res t = pbwt_back(pbwt, t_i, t_rb, i);

              uint32_t lce_r = pbwt_lce(pbwt, c.i, c.r, t.i, t.r, i - 1);

              DBG("lce_l = %d\n", lce_r);
              l = MIN(p_l, lce_r) + 1;
            }
          }

          c_p = t_p;
          c_i = t_i;
          c_r = t_r;

          if (i != pbwt->n_sites - 1) {
            map_res map = pbwt_for(pbwt, c_i, c_r, i);
            c_i = map.i;
            c_r = map.r;
            c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
            DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i, c_r,
                c_s);
          }

        } else {
          DBG("mismatch in the middle:\n");
          uint32_t t1_r = c_bv_prev_diff(&pbwt->cols.a[i].f_bits, c_r);
          uint32_t t1_i = c_arr_get(&pbwt->cols.a[i].f_s, t1_r + 1) - 1;

          uint32_t t2_r = c_bv_next_diff(&pbwt->cols.a[i].f_bits, c_r);
          uint32_t t2_i = c_arr_get(&pbwt->cols.a[i].f_s, t2_r);

          uint32_t c_rb = c_arr_rank(&pbwt->cols.a[i].b_s, c_i + 1) - 1;
          uint32_t t1_rb = c_arr_rank(&pbwt->cols.a[i].b_s, t1_i + 1) - 1;
          uint32_t t2_rb = c_arr_rank(&pbwt->cols.a[i].b_s, t2_i + 1) - 1;

          map_res c = pbwt_back(pbwt, c_i, c_rb, i);
          map_res t1 = pbwt_back(pbwt, t1_i, t1_rb, i);
          map_res t2 = pbwt_back(pbwt, t2_i, t2_rb, i);

          uint32_t lce1 = pbwt_lce(pbwt, c.i, c.r, t1.i, t1.r, i - 1);

          uint32_t lce2 = pbwt_lce(pbwt, c.i, c.r, t2.i, t2.r, i - 1);
          /* lce_res lce_r = */
          /*     pbwt_lce_best(pbwt, c.i, c.r, t1.i, t1.r, t2.i, t2.r, i - 1);
           */

          /* c_arr_print(&pbwt->cols.a[i].b_s); */
          /* DBG("LCE at %d: (%d, %d) vs (%d, %d) and (%d, %d)\n", i, c.i, c.r,
           */
          /*     t1.i, t1.r, t2.i, t2.r); */
          // DBG("lce_l = %d\n", lce_r.l);
          DBG("lce_l1 = %d\n", lce1);
          DBG("lce_l2 = %d\n", lce2);

          /* if (lce_r.r == t1.i) { */
          if (lce1 > lce2) {

            DBG("best up:\n");
            c_i = t1_i;
            c_r = t1_r;
            c_p = c_arr_get(&pbwt->cols.a[i].e_pa, c_r);

            p = c_p;

            if (i == 0) {
              l = 1;
            } else {
              if (p_l == 0) {
                l = 1;
              } else {
                // l = MIN(p_l, lce_r.l) + 1;
                l = MIN(p_l, lce1) + 1;
              }
            }

            if (i != pbwt->n_sites - 1) {
              map_res map = pbwt_for(pbwt, c_i, c_r, i);
              c_i = map.i;
              c_r = map.r;
              c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
              DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i,
                  c_r, c_s);
            }

          } else {
            DBG("best down:\n");
            c_i = t2_i;
            c_r = t2_r;
            c_p = c_arr_get(&pbwt->cols.a[i].b_pa, c_r);

            p = c_p;

            if (i == 0) {
              l = 1;
            } else {
              if (p_l == 0) {
                l = 1;
              } else {
                /* l = MIN(p_l, lce_r.l) + 1; */
                l = MIN(p_l, lce2) + 1;
              }
            }

            if (i != pbwt->n_sites - 1) {
              map_res map = pbwt_for(pbwt, c_i, c_r, i);
              c_i = map.i;
              c_r = map.r;
              c_s = c_bv_get(&pbwt->cols.a[i + 1].f_bits, c_r);
              DBG("new: c_p = %d, c_i = %d, c_r = %d, c_s = %d\n", c_p, c_i,
                  c_r, c_s);
            }
          }
        }
      }
    }
    if (i != 0 && (p_l > 0 && p_l >= l)) {
      DBG("match ending in %ld: row = %d, len = %d", i - 1, p_p, p_l);
      int_vec haps = get_haps_ms(pbwt, p_p, p_l, i - 1);
      DBG_PRINT_KARRAY("%d", haps);
      match m;
      m.l = p_l;
      m.q_n = q_n;
      m.e = i - 1;
      m.h = haps;
      KV_PUSH_MATCH_VEC(res, m);
    }
    if (i == pbwt->n_sites - 1 && l != 0) {
      DBG("match ending in %ld: row = %d, len = %d", i, p, l);
      int_vec haps = get_haps_ms(pbwt, p, l, i);
      DBG_PRINT_KARRAY("%d", haps);
      match m;
      m.l = l;
      m.q_n = q_n;
      m.e = i;
      m.h = haps;
      KV_PUSH_MATCH_VEC(res, m);
    }
    DBG("p = %d, l = %d\n", p, l);
    p_p = p;
    p_l = l;
    p_i = c_i;
    p_r = c_r;
    p_s = c_s;
  }
  return res;
}
#endif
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

#if 0 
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
#endif
void free_pbwt(pbwt *p) {
  if (!p)
    return;

  for (size_t i = 0; i < p->n_sites + 1; i++) {
    free_pbwt_col(&p->cols.a[i]);
  }
  kv_destroy(p->cols);

  /* for (uint32_t i = 0; i < p->n_sites; i++) { */
  /*   free_pbwt_col(&p->cols.a[i]); */
  /* } */
  /**/
  /* free(p->cols.a); */
  /* p->cols.a = NULL; */
  /* p->cols.n = 0; */
  /* p->cols.m = 0; */
  phi_free(&p->phi);
  p->n_haps = 0;
  p->n_sites = 0;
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
    printf("%d\n", i);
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
  kv_push(uint32_t, pa, s);
  uint32_t n = phi_inv_f(&p->phi, s, c);
  while (n != p->n_haps) {
    kv_push(uint32_t, pa, n);
    n = phi_inv_f(&p->phi, n, c);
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
