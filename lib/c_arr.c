#include "c_arr.h"

c_arr *c_arr_create(size_t n, uint32_t max_delta) {
  c_arr *a = (c_arr *)calloc(1, sizeof(c_arr));
  if (!a)
    return NULL;

  a->n = n;
  a->bits = get_bits_needed(max_delta);
  a->k_shift = K_BLOCK_SHIFT;

  size_t n_anchors = (n + K_BLOCK_MASK) >> K_BLOCK_SHIFT;
  a->anchors = (uint32_t *)calloc(n_anchors, sizeof(uint32_t));

  uint64_t total_bits = (uint64_t)n * a->bits;
  uint64_t num_words = (total_bits + 31) / 32;
  // Usiamo +1 per sicurezza nei casi in cui l'ultimo bit scavalca la parola
  a->data = (uint32_t *)calloc(num_words + 1, sizeof(uint32_t));

  return a;
}

void c_arr_set(c_arr *a, size_t i, uint32_t val) {
  size_t anchor_idx = i >> a->k_shift;

  // Al primo elemento del blocco, fissiamo l'ancora
  if ((i & K_BLOCK_MASK) == 0) {
    a->anchors[anchor_idx] = val;
  }

  // Delta garantito positivo o zero perché l'array è monotono
  uint32_t delta = val - a->anchors[anchor_idx];

  uint64_t bit_pos = (uint64_t)i * a->bits;
  uint32_t word_idx = (uint32_t)(bit_pos >> 5);
  uint32_t bit_offset = (uint32_t)(bit_pos & 31);
  uint32_t mask = SAFE_MASK(a->bits);
  delta &= mask;

  // Pulisce e scrive la prima parte
  a->data[word_idx] &= ~(mask << bit_offset);
  a->data[word_idx] |= (delta << bit_offset);

  // Se scavalca i 32 bit della parola corrente
  if (bit_offset + a->bits > 32) {
    uint32_t bits_written = 32 - bit_offset;
    a->data[word_idx + 1] &= ~(mask >> bits_written);
    a->data[word_idx + 1] |= (delta >> bits_written);
  }
}

uint32_t c_arr_get(const c_arr *a, size_t i) {
  uint32_t anchor = a->anchors[i >> a->k_shift];

  uint64_t bit_pos = (uint64_t)i * a->bits;
  uint32_t word_idx = (uint32_t)(bit_pos >> 5);
  uint32_t bit_offset = (uint32_t)(bit_pos & 31);
  uint32_t mask = SAFE_MASK(a->bits);

  uint32_t delta = (a->data[word_idx] >> bit_offset);
  if (bit_offset + a->bits > 32) {
    delta |= (a->data[word_idx + 1] << (32 - bit_offset));
  }
  return anchor + (delta & mask);
}

c_arr *c_arr_from_array(const uint32_t *arr, size_t n) {
  if (n == 0)
    return NULL;

  uint32_t max_delta = 0;
  for (size_t i = 0; i < n; i++) {
    // L'ancora del blocco è l'elemento all'indice start_of_block
    uint32_t anchor = arr[(i >> K_BLOCK_SHIFT) << K_BLOCK_SHIFT];
    uint32_t d = arr[i] - anchor;
    if (d > max_delta)
      max_delta = d;
  }

  c_arr *res = c_arr_create(n, max_delta);
  for (size_t i = 0; i < n; i++) {
    c_arr_set(res, i, arr[i]);
  }
  return res;
}

c_arr *c_arr_from_kvec(const int_vec kv) {
  return c_arr_from_array(kv.a, kv.n);
}

c_arr *c_arr_from_array_max(const uint32_t *src, size_t n, uint32_t max_val) {
  if (n == 0)
    return NULL;
  c_arr *arr = c_arr_create(n, max_val);
  if (!arr)
    return NULL;
  for (size_t i = 0; i < n; ++i)
    c_arr_set(arr, i, src[i]);
  return arr;
}

c_arr *c_arr_from_kvec_max(const int_vec kv, uint32_t max_val) {
  return c_arr_from_array_max(kv.a, kv.n, max_val);
}

bool c_arr_equal(const c_arr *a, const c_arr *b) {
  if (a->n != b->n || a->bits != b->bits)
    return false;
  for (size_t i = 0; i < a->n; i++) {
    if (c_arr_get(a, i) != c_arr_get(b, i))
      return false;
  }
  return true;
}

/* void c_arr_free(c_arr *a) { */
/*   if (a != NULL) { */
/*     if (a->data != NULL) { */
/*       free(a->data); */
/*       a->data = NULL; */
/*     } */
/*     if (a->anchors != NULL) { */
/*       free(a->anchors); */
/*       a->anchors = NULL; */
/*     } */
/*     free(a); */
/*   } */
/* } */
void c_arr_free_content(c_arr *a) {
  if (!a)
    return;

  if (a->data) {
    free(a->data);
    a->data = NULL;
  }
  if (a->anchors) {
    free(a->anchors);
    a->anchors = NULL;
  }
}

void c_arr_free(c_arr *a) {
  if (!a)
    return;
  c_arr_free_content(a);
  free(a);
}

void c_arr_print(const c_arr *a) {
  for (size_t i = 0; i < a->n; i++) {
    printf("%d ", c_arr_get(a, i));
  }
  printf("\n");
}

uint32_t c_arr_rank(const c_arr *a, uint32_t v) {
  if (!a || a->n == 0)
    return 0;
  size_t n_anchors = (a->n + K_BLOCK_MASK) >> K_BLOCK_SHIFT;
  size_t low = 0, high = n_anchors;

  while (low < high) {
    size_t mid = low + (high - low) / 2;
    if (a->anchors[mid] < v)
      low = mid + 1;
    else
      high = mid;
  }
  size_t start = (low > 0) ? (low - 1) << a->k_shift : 0;
  size_t end = (low << a->k_shift < a->n) ? low << a->k_shift : a->n;

  for (size_t i = start; i < end; i++) {
    if (c_arr_get(a, i) >= v)
      return (uint32_t)i;
  }
  return (uint32_t)end;
}

int c_arr_serialize(const c_arr *arr, FILE *fp) {
  if (!arr || !fp)
    return -1;
  fwrite(&arr->n, sizeof(size_t), 1, fp);
  fwrite(&arr->bits, sizeof(uint8_t), 1, fp);
  fwrite(&arr->k_shift, sizeof(uint8_t), 1, fp);

  size_t n_anchors = (arr->n + K_BLOCK_MASK) >> K_BLOCK_SHIFT;
  fwrite(arr->anchors, sizeof(uint32_t), n_anchors, fp);

  uint64_t n_words = ((uint64_t)arr->n * arr->bits + 31) / 32;
  fwrite(arr->data, sizeof(uint32_t), n_words, fp);
  return 0;
}

c_arr *c_arr_deserialize(FILE *fp) {
  c_arr *a = (c_arr *)malloc(sizeof(c_arr));
  fread(&a->n, sizeof(size_t), 1, fp);
  fread(&a->bits, sizeof(uint8_t), 1, fp);
  fread(&a->k_shift, sizeof(uint8_t), 1, fp);

  size_t n_anchors = (a->n + K_BLOCK_MASK) >> K_BLOCK_SHIFT;
  a->anchors = (uint32_t *)malloc(n_anchors * sizeof(uint32_t));
  fread(a->anchors, sizeof(uint32_t), n_anchors, fp);

  uint64_t n_words = ((uint64_t)a->n * a->bits + 31) / 32;
  a->data = (uint32_t *)malloc(n_words * sizeof(uint32_t));
  fread(a->data, sizeof(uint32_t), n_words, fp);
  return a;
}
