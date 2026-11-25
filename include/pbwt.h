#ifndef PBWT_H
#define PBWT_H

#include "htslib/vcf.h"
#include "kvec.h"
#include "match.h"
#include "pbwt_col.h"
#include "phi.h"
#include "scan_view.h"
#include "utils.h"
#include <htslib/synced_bcf_reader.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <zlib.h>

typedef struct {
  uint32_t p_p;
  uint32_t p_l;
  uint32_t c_i;
  uint32_t c_r;
  uint32_t c_p;
  uint8_t c_s;
} q_state;

typedef struct {
  uint32_t n_haps;
  uint32_t n_sites;
  column_vec cols;
  phi phi;
  uint32_t thr90;
} pbwt;

void pbwt_build(char *filename, pbwt *pbwt, int threads);
void pbwt_update(uint8_t *col, uint32_t **pa, uint32_t **da,
                 uint32_t **spare_pa, uint32_t **spare_da, uint32_t n_h);

uv_res get_uv(const pbwt_col *col, uint32_t r);
static inline __attribute__((always_inline)) uint32_t get_r(const pbwt_col *col,
                                                            uint32_t i) {
  const c_arr *p = &col->p;
  uint32_t n = (uint32_t)p->n;
  if (n == 0)
    return 0;

  const uint8_t bits = p->bits;
  const uint32_t *data = p->data;

  if (i < c_arr_get(p, 0))
    return 0;
  if (i >= c_arr_get(p, n - 1))
    return n - 1;

  uint32_t pos = 0;
  uint32_t step = 1U << (31 - __builtin_clz(n));

  for (; step > 0; step >>= 1) {
    uint32_t next_pos = pos + step;
    if (next_pos < n) {
      uint64_t bit_off = (uint64_t)next_pos * bits;
      uint32_t idx = bit_off >> 5;
      uint32_t shift = bit_off & 31;

      uint32_t val = (data[idx] >> shift);
      if (shift + bits > 32) {
        val |= (data[idx + 1] << (32 - shift));
      }
      val &= ((1U << bits) - 1);

      if (val <= i) {
        pos = next_pos;
      }
    }
  }
  return pos;
}
static inline __attribute__((always_inline)) uint32_t
get_r_with_hint(const pbwt_col *col, uint32_t i, uint32_t hint) {
  const c_arr *p = &col->p;
  uint32_t n = (uint32_t)p->n;
  if (n == 0)
    return 0;

  uint32_t cur_val = c_arr_get(p, hint);
  if (cur_val <= i) {
    if (hint + 1 < n && c_arr_get(p, hint + 1) > i)
      return hint;
  } else {
    if (hint > 0 && c_arr_get(p, hint - 1) <= i)
      return hint - 1;
  }

  return get_r(col, i);
}
uint32_t fl(const pbwt_col *col, uint32_t i, uint32_t r);
uint32_t lf(const column_vec *cols, uint32_t col_idx, uint32_t i);

uint32_t get_l(const pbwt *pbwt, const c_arr *q, size_t q_base, uint32_t i,
              uint32_t c_i);
uint32_t get_l_u(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c);
uint32_t get_l_d(const pbwt *pbwt, uint32_t p, uint32_t n, uint32_t c);

match_vec compute_smem(const pbwt *pbwt, const c_arr *q, size_t q_base,
                       uint32_t q_n);
match_vec compute_smem_sv(const pbwt *pbwt, const pbwt_sv *sv, const c_arr *q,
                          size_t q_base, uint32_t q_n);

int_vec get_haps_ms(const pbwt *pbwt, uint32_t p, uint32_t l, uint32_t c);
#define MUPBWT_THR90_DEFAULT 60

void pbwt_query(const char *pbwt_filename, const char *filename, int threads,
                int thr90, int unordered, int scan_view);
void pbwt_query_m(const char *pbwt_filename, const char *filename, int threads);
void pbwt_query_q(const char *pbwt_filename, const char *filename, int threads);
void pbwt_query_mq(const char *pbwt_filename, const char *filename,
                   int threads);
void free_pbwt(pbwt *p);
int pbwt_serialize(FILE *fp, const pbwt *p);
int pbwt_deserialize(FILE *fp, pbwt *p);
int pbwt_serialize_gz(const char *path, const pbwt *p);
int pbwt_deserialize_gz(const char *path, pbwt *p);
void print_pbwt(const pbwt *p);
void pbwt_opt(const char *filename, pbwt *pbwt);
void print_pa(const pbwt *p, uint32_t c);
void print_da(const pbwt *p, uint32_t c);
void print_back(const pbwt *pbwt, uint32_t c);
void print_for(const pbwt *pbwt, uint32_t c);
void print_lce(const pbwt *pbwt, uint32_t c);
void print_row(const pbwt *pbwt, uint32_t r);

static size_t arr_bytes(const c_arr *a) { return c_arr_buffer_bytes(a); }

static void pbwt_print_size(const pbwt *p) {
  if (!p)
    return;

  uint64_t b_p = 0, b_uv = 0, b_t = 0, b_bpa = 0, b_bda = 0, b_epa = 0;
  uint64_t rho = 0, r_max = 0, col_struct = 0;
  for (uint32_t i = 0; i < p->n_sites; ++i) {
    const pbwt_col *c = &p->cols.a[i];
    b_p += arr_bytes(&c->p);
    b_uv += arr_bytes(&c->uv);
    b_t += arr_bytes(&c->t);
    b_bpa += arr_bytes(&c->b_pa);
    b_bda += arr_bytes(&c->b_da);
    b_epa += arr_bytes(&c->e_pa);
    col_struct += sizeof(pbwt_col);
    rho += c->p.n;
    if (c->p.n > r_max)
      r_max = c->p.n;
  }

  const phi *f = &p->phi;
  uint64_t f_pos = arr_bytes(&f->pos), f_ipos = arr_bytes(&f->inv_pos);
  uint64_t f_supp = arr_bytes(&f->supp), f_isupp = arr_bytes(&f->inv_supp);
  uint64_t f_lsupp = arr_bytes(&f->l_supp);
  uint64_t f_off = 5ull * (f->n_h + 1) * sizeof(uint32_t);
  uint64_t rp_max = 0, rp_sum = 0, ri_max = 0, ri_sum = 0;
  for (uint32_t x = 0; x < f->n_h; ++x) {
    uint64_t a = f->pos_off[x + 1] - f->pos_off[x];
    uint64_t b = f->inv_pos_off[x + 1] - f->inv_pos_off[x];
    rp_sum += a;
    ri_sum += b;
    if (a > rp_max)
      rp_max = a;
    if (b > ri_max)
      ri_max = b;
  }

  uint64_t sv_bytes = 0, sv_runs = 0;
  pbwt_sv sv;
  if (pbwt_sv_build(&sv, p->cols.a, p->n_sites) == 0) {
    sv_runs = sv.n_runs;
    sv_bytes = sv.n_runs * 2ull * sizeof(uint32_t) +
               sv.n_smp * sizeof(uint32_t) +
               (uint64_t)sv.n_cols * sizeof(sv_col);
    pbwt_sv_free(&sv);
  }

  uint64_t cols_total = b_p + b_uv + b_t + b_bpa + b_bda + b_epa + col_struct;
  uint64_t phi_total = f_pos + f_ipos + f_supp + f_isupp + f_lsupp + f_off +
                       sizeof(phi);
  uint64_t total = cols_total + phi_total + sizeof(pbwt);

  printf("PBWT Memory Usage Breakdown:\n");
  printf("----------------------------\n");
  printf("Number of Haplotypes: %u\n", p->n_haps);
  printf("Number of Sites:      %u\n", p->n_sites);
  printf("Number of Runs:       %llu\n", (unsigned long long)rho);
  printf("Columns (BWT/RLE):    %.4f MB\n", cols_total / 1048576.0);
  printf("Phi Structures:       %.4f MB\n", phi_total / 1048576.0);
  printf("Struct Overhead:      %.4f MB\n", sizeof(pbwt) / 1048576.0);
  printf("----------------------------\n");
  printf("Total PBWT Size:      %.4f MB\n", total / 1048576.0);
  printf("\ncomponent,bytes\n");
  printf("columns_run_heads,%llu\n", (unsigned long long)b_p);
  printf("columns_lf_fl,%llu\n", (unsigned long long)b_uv);
  printf("columns_thresholds,%llu\n", (unsigned long long)b_t);
  printf("columns_sample_begin_pa,%llu\n", (unsigned long long)b_bpa);
  printf("columns_sample_begin_da,%llu\n", (unsigned long long)b_bda);
  printf("columns_sample_end_pa,%llu\n", (unsigned long long)b_epa);
  printf("columns_struct,%llu\n", (unsigned long long)col_struct);
  printf("columns_total,%llu\n", (unsigned long long)cols_total);
  printf("phi_pos,%llu\n", (unsigned long long)f_pos);
  printf("phi_inv_pos,%llu\n", (unsigned long long)f_ipos);
  printf("phi_supp,%llu\n", (unsigned long long)f_supp);
  printf("phi_inv_supp,%llu\n", (unsigned long long)f_isupp);
  printf("phi_l_supp,%llu\n", (unsigned long long)f_lsupp);
  printf("phi_offsets,%llu\n", (unsigned long long)f_off);
  printf("phi_total,%llu\n", (unsigned long long)phi_total);
  printf("index_total,%llu\n", (unsigned long long)total);
  printf("scan_view,%llu\n", (unsigned long long)sv_bytes);
  printf("\nstatistic,value\n");
  printf("haplotypes,%u\n", p->n_haps);
  printf("sites,%u\n", p->n_sites);
  printf("rho,%llu\n", (unsigned long long)rho);
  printf("rho_over_hw,%.8f\n", (double)rho / ((double)p->n_haps * p->n_sites));
  printf("runs_per_column_mean,%.4f\n", (double)rho / p->n_sites);
  printf("runs_per_column_max,%llu\n", (unsigned long long)r_max);
  printf("phi_heads_per_row_mean,%.4f\n", (double)rp_sum / f->n_h);
  printf("phi_heads_per_row_max,%llu\n", (unsigned long long)rp_max);
  printf("phi_tails_per_row_mean,%.4f\n", (double)ri_sum / f->n_h);
  printf("phi_tails_per_row_max,%llu\n", (unsigned long long)ri_max);
  printf("scan_view_runs,%llu\n", (unsigned long long)sv_runs);
}

#endif
