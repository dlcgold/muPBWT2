#ifndef PBWT_H
#define PBWT_H

#include "bfm.h"
#include "c_bv.h"
#include "htslib/vcf.h"
#include "interval.h"
#include "khash.h"
#include "kvec.h"
#include "match.h"
#include "norm.h"
#include "p_hash.h"
#include "pbwt_col.h"
#include "penta.h"
#include "phi.h"
#include "quad.h"
#include "utils.h"
#include <htslib/synced_bcf_reader.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

typedef struct {
  uint32_t n_haps;
  uint32_t n_sites;
  column_vec cols;
  phi phi;
} pbwt;

typedef struct {
  uint32_t pos;
  match_vec matches;
  c_bv bv;
} query_res;

void pbwt_build(char *filename, pbwt *pbwt, int threads);
void pbwt_update(uint8_t *col, uint32_t **pa, uint32_t **da, uint32_t n_h);
void get_thrs(uint8_t *col, uint32_t **pa, uint32_t **da, uint32_t n_h,
              uint32_t **thr);
int_vec get_head_runs(uint8_t *col, uint32_t n_h, uint32_t n_c);
int_vec get_back(interval_vec int_i, int_vec p_f, uint32_t n_h);

int_vec thrs_int(interval_vec sub, uint32_t *thr, uint32_t n_h);
c_bv get_for_bits(const c_arr a_vec, const c_bv bv, const c_arr b_vec,
                  uint32_t n_h);
void fix_for_pa(pbwt *pbwt);
interval_vec fore(const bfm *b, uint8_t *col, interval_vec int_i);
interval_vec back(const bfm *b, interval_vec int_i);
interval_vec subif(const bfm *b, uint8_t *col, interval_vec int_i,
                   interval_vec sub);
interval_vec subif_fore(interval_vec int_i, interval_vec tmp);
interval_vec subib_fore(interval_vec int_i, interval_vec tmp);
interval_vec subib(const bfm *b, uint8_t *col, interval_vec int_i,
                   interval_vec sub);
void get_pbwt_col(uint8_t *col, uint32_t **pa, uint8_t **p_col, uint32_t n_h);

map_res pbwt_back(const pbwt *pbwt, uint32_t p, uint32_t p_r, uint32_t c);
map_res pbwt_for(const pbwt *pbwt, uint32_t p, uint32_t p_r, uint32_t c);
uint32_t pbwt_lce(const pbwt *pbwt, uint32_t i1, uint32_t r1, uint32_t i2,
                  uint32_t r2, uint32_t c_start);
lce_res pbwt_lce_best(const pbwt *pbwt, uint32_t i1, uint32_t r1, uint32_t i2,
                      uint32_t r2, uint32_t i3, uint32_t r3, uint32_t c_start);

// match_vec compute_smem(const pbwt *pbwt, const c_bv *q, uint32_t q_n);
match_vec compute_smem(const pbwt *pbwt, const uint8_t *q, uint32_t q_n);

// int_vec get_haps_ms(const pbwt *pbwt, uint32_t p, uint32_t l, uint32_t c_i,
//                     uint32_t c_r, uint32_t c_s, uint32_t c);
int_vec get_haps_ms(const pbwt *pbwt, uint32_t p, uint32_t l, uint32_t c);
void pbwt_query(const pbwt *pbwt, const char *filename, int threads);
void free_pbwt(pbwt *p);
int pbwt_serialize(FILE *fp, const pbwt *p);
int pbwt_deserialize(FILE *fp, pbwt *p);
void print_pbwt(const pbwt *p);
void pbwt_opt(const char *filename, pbwt *pbwt);
void print_pa(const pbwt *p, uint32_t c);
void print_da(const pbwt *p, uint32_t c);
void print_back(const pbwt *pbwt, uint32_t c);
void print_for(const pbwt *pbwt, uint32_t c);
void print_lce(const pbwt *pbwt, uint32_t c);
void print_row(const pbwt *pbwt, uint32_t r);
#endif
