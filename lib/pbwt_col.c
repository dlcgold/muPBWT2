#include "pbwt_col.h"
#include "kvec.h"
#include "utils.h"
#include <stdio.h>

pbwt_col build_col(const uint8_t *c, const uint32_t *pa, const uint32_t *da,
                   uint32_t n_h) {
  uint32_t count0 = 0;
  uint32_t count0tmp = 0;
  uint32_t count1 = 0;
  uint32_t u = 0, v = 0;

  pbwt_col col;
  kv_init(col.p);
  kv_init(col.uv);
  kv_init(col.t);
  kv_init(col.b_pa);
  kv_init(col.e_pa);
  kv_init(col.b_da);

  bool start = true;

  for (size_t i = 0; i < n_h; ++i) {
    if (i == 0 && c[pa[i]] == 1)
      start = false;
    if (c[i] == 0)
      count0++;
  }

  uint32_t lcs = 0;

  uint32_t p_tmp = 0;
  uint32_t tmp_beg = 0;
  uint32_t tmp_lcp = 0;
  uint32_t tmp_thr = 0;

  bool begrun = true;
  bool pushz = false;
  bool pusho = false;

  if (start)
    pusho = true;
  else
    pushz = true;

  for (size_t i = 0; i < n_h; i++) {
    if (begrun) {
      tmp_beg = pa[i];
      tmp_lcp = da[i];
      u = count0tmp;
      v = count1;
      begrun = false;
    }
    if (c[pa[i]] == 1)
      count1++;
    else
      count0tmp++;

    if (i == 0 || c[pa[i]] != c[pa[i - 1]]) {
      tmp_thr = i;
      lcs = da[i];
    }
    if (da[i] < lcs) {
      tmp_thr = i;
      lcs = da[i];
    }

    if (i == 0 || c[pa[i]] != c[pa[i - 1]]) {
      p_tmp = i;
    }

    if (i == n_h - 1 || c[pa[i]] != c[pa[i + 1]]) {

      if (pusho) {
        kv_push(uint32_t, col.p, p_tmp);
        kv_push(uint32_t, col.uv, v);
        bool tmp = pusho;
        pusho = pushz;
        pushz = tmp;
      } else {
        kv_push(uint32_t, col.p, p_tmp);
        kv_push(uint32_t, col.uv, u);
        bool tmp = pusho;
        pusho = pushz;
        pushz = tmp;
      }

      if (i + 1 != n_h && da[i + 1] < da[tmp_thr])
        kv_push(uint32_t, col.t, i + 1);
      else
        kv_push(uint32_t, col.t, tmp_thr);

      kv_push(uint32_t, col.b_pa, tmp_beg);
      kv_push(uint32_t, col.e_pa, pa[i]);
      kv_push(uint32_t, col.b_da, tmp_lcp);

      begrun = true;
    }
  }
  col.zero = start;
  col.n_zeros = count0;

  return col;
}
void print_pbwt_col(const pbwt_col *col, uint32_t n_h) {
  if (!col)
    return;

  printf("Having zero = %d, and zero_c = %d\n", col->zero, col->n_zeros);

  printf("p:\n");
  print_kvec_uint32(&col->p);

  printf("uv:\n");
  print_kvec_uint32(&col->uv);

  printf("t:\n");
  print_kvec_uint32(&col->t);

  printf("b_pa:\n");
  print_kvec_uint32(&col->b_pa);

  printf("e_pa:\n");
  print_kvec_uint32(&col->e_pa);

  printf("b_da:\n");
  print_kvec_uint32(&col->b_da);
}
void free_pbwt_col(pbwt_col *col) {
  if (!col)
    return;

  kv_destroy(col->p);
  kv_destroy(col->uv);
  kv_destroy(col->t);
  kv_destroy(col->b_pa);
  kv_destroy(col->b_da);
  kv_destroy(col->e_pa);
}

int pbwt_col_serialize(FILE *fp, const pbwt_col *col) {
  if (!fp || !col)
    return -1;

  int_vec_serialize(&col->p, fp);
  int_vec_serialize(&col->uv, fp);
  int_vec_serialize(&col->t, fp);
  int_vec_serialize(&col->b_pa, fp);
  int_vec_serialize(&col->e_pa, fp);
  int_vec_serialize(&col->b_da, fp);

  fwrite(&col->zero, sizeof(bool), 1, fp);
  fwrite(&col->n_zeros, sizeof(uint32_t), 1, fp);

  return 0;
}

int pbwt_col_deserialize(FILE *fp, pbwt_col *col) {
  if (!fp || !col)
    return -1;

  if (int_vec_deserialize(fp, &col->p) != 0)
    return -1;
  if (int_vec_deserialize(fp, &col->uv) != 0)
    return -1;
  if (int_vec_deserialize(fp, &col->t) != 0)
    return -1;
  if (int_vec_deserialize(fp, &col->b_pa) != 0)
    return -1;
  if (int_vec_deserialize(fp, &col->e_pa) != 0)
    return -1;
  if (int_vec_deserialize(fp, &col->b_da) != 0)
    return -1;

  if (fread(&col->zero, sizeof(bool), 1, fp) != 1)
    return -1;
  if (fread(&col->n_zeros, sizeof(uint32_t), 1, fp) != 1)
    return -1;

  return 0;
}
