#ifndef UTILS_H
#define UTILS_H

#include "kvec.h"
#include "stdlib.h"
#include "string.h"
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

#define MAX(x, y) (((x) > (y)) ? (x) : (y))
#define MIN(x, y) (((x) < (y)) ? (x) : (y))

#ifdef DEBUG
#define DBG(fmt, ...)                                                          \
  do {                                                                         \
    printf(fmt "\n", ##__VA_ARGS__);                                           \
  } while (0)
#else
#define DBG(fmt, ...)
#endif

#ifdef DEBUG
#define DBGL(fmt, ...)                                                         \
  do {                                                                         \
    printf(fmt " ", ##__VA_ARGS__);                                            \
  } while (0)
#else
#define DBGL(fmt, ...)
#endif

#define PRINT_ARRAY(fmt, arr, len)                                             \
  do {                                                                         \
    printf("[");                                                               \
    for (size_t _i = 0; _i < (len); _i++) {                                    \
      printf(fmt, (arr)[_i]);                                                  \
      if (_i + 1 < (len))                                                      \
        printf(", ");                                                          \
    }                                                                          \
    printf("]\n");                                                             \
  } while (0)

#ifdef DEBUG
#define DBG_PRINT_ARRAY(fmt, arr, len)                                         \
  do {                                                                         \
    DBGL("[");                                                                 \
    for (size_t _i = 0; _i < (len); _i++) {                                    \
      DBGL(fmt, (arr)[_i]);                                                    \
    }                                                                          \
    DBG("]\n");                                                                \
  } while (0)
#else
#define DBG_PRINT_ARRAY(fmt, arr, len)
#endif

#ifdef DEBUG
#define DBG_PRINT_KARRAY(fmt, arr)                                             \
  do {                                                                         \
    DBGL("[");                                                                 \
    for (size_t _i = 0; _i < (arr.n); _i++) {                                  \
      DBGL(fmt, (arr.a)[_i]);                                                  \
    }                                                                          \
    DBG("]");                                                                  \
  } while (0)
#else
#define DBG_PRINT_KARRAY(fmt, arr)
#endif

#define U32_MIN(a, b) ((uint32_t)((a) < (b) ? (a) : (b)))

typedef kvec_t(uint32_t) int_vec;
typedef kvec_t(uint8_t) int8_vec;
typedef kvec_t(int_vec) int_mat;

#define KV_PUSH_INT_VEC(mat, vec)                                              \
  do {                                                                         \
    kv_push(int_vec, mat, vec);                                                \
    kv_init(vec);                                                              \
  } while (0)

static void print_kvec_uint32_name(const int_vec *v, const char *name) {
  printf("%s: ", name);
  for (size_t i = 0; i < v->n; i++) {
    printf("%u ", v->a[i]);
  }
  printf("\n");
}

static void print_kvec_uint32(const int_vec *v) {
  for (size_t i = 0; i < v->n; i++) {
    printf("%u ", v->a[i]);
  }
  printf("\n");
}

static int int_vec_serialize(const int_vec *v, FILE *fp) {
  if (!v || !fp)
    return -1;

  if (fwrite(&v->n, sizeof(v->n), 1, fp) != 1)
    return -1;

  if (v->n > 0) {
    if (fwrite(v->a, sizeof(uint32_t), v->n, fp) != v->n)
      return -1;
  }

  return 0;
}

static int int_vec_deserialize(FILE *fp, int_vec *v) {
  if (!v || !fp)
    return -1;

  size_t n;
  if (fread(&n, sizeof(n), 1, fp) != 1)
    return -1;

  kv_init(*v);
  if (n > 0) {
    kv_resize(uint32_t, *v, n);
    v->n = n;
    if (fread(v->a, sizeof(uint32_t), n, fp) != n)
      return -1;
  }

  return 0;
}

static int cmp_uint32_t(const void *a, const void *b) {
  uint32_t ua = *(const uint32_t *)a;
  uint32_t ub = *(const uint32_t *)b;
  return (ua > ub) - (ua < ub);
}

static void sort_int_vec(int_vec *v) {
  if (v->n > 1) {
    qsort(v->a, v->n, sizeof(uint32_t), cmp_uint32_t);
  }
}

static inline uint8_t get_ns(bool z, uint32_t r) { return (r & 1) ^ (!z); }

static uint32_t rank(const int_vec *a, uint32_t v) {
  if (!a || a->n == 0)
    return 0;

  ssize_t l = 0;
  ssize_t r = (ssize_t)a->n - 1;
  ssize_t ret = -1;

  while (l <= r) {
    ssize_t m = l + ((r - l) >> 1);

    ssize_t cond = (a->a[m] < v);
    ret = cond ? m : ret;
    l = cond ? m + 1 : l;
    r = cond ? r : m - 1;
  }

  return (ret == -1) ? 0 : (uint32_t)(ret + 1);
}

typedef struct {
  uint32_t i;
  uint32_t r;
} map_res;

typedef struct {
  uint32_t r;
  uint32_t l;
} lce_res;

typedef struct {
  uint32_t u;
  uint32_t v;
} uv_res;
#endif
