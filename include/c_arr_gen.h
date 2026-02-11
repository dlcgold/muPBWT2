#ifndef c_arr_gen_H
#define c_arr_gen_H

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
} c_arr_gen;

c_arr_gen *c_arr_gen_create(size_t n, uint32_t max_val);
c_arr_gen *c_arr_gen_from_array(const uint32_t *a, size_t n);
c_arr_gen *c_arr_gen_from_kvec(const int_vec kv);
c_arr_gen *c_arr_gen_from_array_max(const uint32_t *a, size_t n,
                                    uint32_t max_val);
c_arr_gen *c_arr_gen_from_kvec_max(const int_vec kv, uint32_t max_val);
void c_arr_gen_free(c_arr_gen *a);
void c_arr_gen_set(c_arr_gen *a, size_t i, uint32_t val);
uint32_t c_arr_gen_get(const c_arr_gen *a, size_t i);
bool c_arr_gen_equal(const c_arr_gen *a, const c_arr_gen *b);
void c_arr_gen_print(const c_arr_gen *a);
uint32_t c_arr_gen_rank(const c_arr_gen *a, uint32_t v);

static void print_c_arr_gen_as_quad(const c_arr_gen *a) {
  for (size_t i = 0; i + 3 < a->n; i += 4)
    printf("[%u %u %u %u] ", c_arr_gen_get(a, i), c_arr_gen_get(a, i + 1),
           c_arr_gen_get(a, i + 2), c_arr_gen_get(a, i + 3));
  printf("\n");
}

static void print_c_arr_gen_as_penta(const c_arr_gen *a) {
  for (size_t i = 0; i + 4 < a->n; i += 5)
    printf("[%u %u %u %u %u] ", c_arr_gen_get(a, i), c_arr_gen_get(a, i + 1),
           c_arr_gen_get(a, i + 2), c_arr_gen_get(a, i + 3),
           c_arr_gen_get(a, i + 4));
  printf("\n");
}

int c_arr_gen_serialize(const c_arr_gen *arr, FILE *fp);
c_arr_gen *c_arr_gen_deserialize(FILE *fp);

static size_t c_arr_gen_buffer_bytes(const c_arr_gen *a) {
  if (a->n == 0 || a->bits == 0)
    return 0;
  uint64_t total_bits = (uint64_t)a->n * a->bits;
  uint64_t num_words = (total_bits + 31) / 32;
  return (size_t)num_words * sizeof(uint32_t);
}

static size_t c_arr_gen_total_bytes(const c_arr_gen *a) {
  if (!a)
    return 0;

  size_t header_size = sizeof(c_arr_gen);

  uint64_t total_bits = (uint64_t)a->n * a->bits;
  uint64_t num_words = (total_bits + 31) / 32;
  size_t buffer_size = (size_t)num_words * sizeof(uint32_t);

  return header_size + buffer_size;
}

static double c_arr_gen_size_mb(const c_arr_gen *a) {
  if (!a)
    return 0.0;

  size_t struct_size = sizeof(c_arr_gen);

  uint64_t total_bits = (uint64_t)a->n * a->bits;
  uint64_t num_words = (total_bits + 31) / 32;
  size_t buffer_size = (size_t)num_words * sizeof(uint32_t);

  size_t total_bytes = struct_size + buffer_size;

  return (double)total_bytes / (1024.0 * 1024.0);
}
#endif
