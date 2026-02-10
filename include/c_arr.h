#ifndef C_ARR_H
#define C_ARR_H

#include "kvec.h"
#include "utils.h"
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef struct {
  uint32_t *data;
  size_t n;
  uint8_t bits;
} c_arr;

c_arr *c_arr_create(size_t n, uint32_t max_val);
c_arr *c_arr_from_array(const uint32_t *a, size_t n);
c_arr *c_arr_from_kvec(const int_vec kv);
c_arr *c_arr_from_array_max(const uint32_t *a, size_t n, uint32_t max_val);
c_arr *c_arr_from_kvec_max(const int_vec kv, uint32_t max_val);
void c_arr_free(c_arr *a);
void c_arr_set(c_arr *a, size_t i, uint32_t val);
uint32_t c_arr_get(const c_arr *a, size_t i);
bool c_arr_equal(const c_arr *a, const c_arr *b);
void c_arr_print(const c_arr *a);
uint32_t c_arr_rank(const c_arr *a, uint32_t v);

static void print_c_arr_as_quad(const c_arr *a) {
  for (size_t i = 0; i + 3 < a->n; i += 4)
    printf("[%u %u %u %u] ", c_arr_get(a, i), c_arr_get(a, i + 1),
           c_arr_get(a, i + 2), c_arr_get(a, i + 3));
  printf("\n");
}

static void print_c_arr_as_penta(const c_arr *a) {
  for (size_t i = 0; i + 4 < a->n; i += 5)
    printf("[%u %u %u %u %u] ", c_arr_get(a, i), c_arr_get(a, i + 1),
           c_arr_get(a, i + 2), c_arr_get(a, i + 3), c_arr_get(a, i + 4));
  printf("\n");
}

int c_arr_serialize(const c_arr *arr, FILE *fp);
c_arr *c_arr_deserialize(FILE *fp);
#endif
