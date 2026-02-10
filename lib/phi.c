#include "phi.h"
#include "utils.h"

void build_phi(phi *phi, int_vec *supp_b, int_vec *supp_e, int_vec *supp_pa_b,
               int_vec *supp_pa_e, int_vec *supp_da_b, uint32_t n_h,
               uint32_t n_w) {
  phi->n_h = n_h;
  phi->n_w = n_w;

  phi->phi_pos = malloc(n_h * sizeof(int_vec));
  phi->phi_inv_pos = malloc(n_h * sizeof(int_vec));
  phi->phi_supp = malloc(n_h * sizeof(int_vec));
  phi->phi_inv_supp = malloc(n_h * sizeof(int_vec));
  phi->phi_l_supp = malloc(n_h * sizeof(int_vec));

  for (size_t i = 0; i < n_h; i++) {
    if (supp_b[i].n > 0) {
      phi->phi_pos[i].n = supp_b[i].n;
      phi->phi_pos[i].m = supp_b[i].n; // capacità = dimensione
      phi->phi_pos[i].a = malloc(supp_b[i].n * sizeof(uint32_t));
      memcpy(phi->phi_pos[i].a, supp_b[i].a, supp_b[i].n * sizeof(uint32_t));
    } else {
      phi->phi_pos[i] = (int_vec){0, 0, NULL};
    }

    if (supp_e[i].n > 0) {
      phi->phi_inv_pos[i].n = supp_e[i].n;
      phi->phi_inv_pos[i].m = supp_e[i].n;
      phi->phi_inv_pos[i].a = malloc(supp_e[i].n * sizeof(uint32_t));
      memcpy(phi->phi_inv_pos[i].a, supp_e[i].a,
             supp_e[i].n * sizeof(uint32_t));
    } else {
      phi->phi_inv_pos[i] = (int_vec){0, 0, NULL};
    }

    if (supp_pa_b[i].n > 0) {
      phi->phi_supp[i].n = supp_pa_b[i].n;
      phi->phi_supp[i].m = supp_pa_b[i].n;
      phi->phi_supp[i].a = malloc(supp_pa_b[i].n * sizeof(uint32_t));
      memcpy(phi->phi_supp[i].a, supp_pa_b[i].a,
             supp_pa_b[i].n * sizeof(uint32_t));
    } else {
      phi->phi_supp[i] = (int_vec){0, 0, NULL};
    }

    if (supp_pa_e[i].n > 0) {
      phi->phi_inv_supp[i].n = supp_pa_e[i].n;
      phi->phi_inv_supp[i].m = supp_pa_e[i].n;
      phi->phi_inv_supp[i].a = malloc(supp_pa_e[i].n * sizeof(uint32_t));
      memcpy(phi->phi_inv_supp[i].a, supp_pa_e[i].a,
             supp_pa_e[i].n * sizeof(uint32_t));
    } else {
      phi->phi_inv_supp[i] = (int_vec){0, 0, NULL};
    }

    if (supp_da_b[i].n > 0) {
      phi->phi_l_supp[i].n = supp_da_b[i].n;
      phi->phi_l_supp[i].m = supp_da_b[i].n;
      phi->phi_l_supp[i].a = malloc(supp_da_b[i].n * sizeof(uint32_t));
      memcpy(phi->phi_l_supp[i].a, supp_da_b[i].a,
             supp_da_b[i].n * sizeof(uint32_t));
    } else {
      phi->phi_l_supp[i] = (int_vec){0, 0, NULL};
    }
  }
}

void phi_print(const phi *p) {
  if (!p)
    return;
  for (size_t i = 0; i < p->n_h; i++) {
    printf("phi stuff for row %d\n", i);
    if (p->phi_pos[i].n > 0)
      print_kvec_uint32(&p->phi_pos[i]);
    else
      printf("\n");

    if (p->phi_inv_pos[i].n > 0)
      print_kvec_uint32(&p->phi_inv_pos[i]);
    else
      printf("\n");

    if (p->phi_supp[i].n > 0)
      print_kvec_uint32(&p->phi_supp[i]);
    else
      printf("\n");

    if (p->phi_inv_supp[i].n > 0)
      print_kvec_uint32(&p->phi_inv_supp[i]);
    else
      printf("\n");

    if (p->phi_l_supp[i].n > 0)
      print_kvec_uint32(&p->phi_l_supp[i]);
    else
      printf("\n");
    printf("\n");
  }
}

void phi_free(phi *p) {
  if (!p)
    return;

  for (uint32_t i = 0; i < p->n_h; i++) {
    kv_destroy(p->phi_pos[i]);
    kv_destroy(p->phi_inv_pos[i]);
    kv_destroy(p->phi_supp[i]);
    kv_destroy(p->phi_inv_supp[i]);
    kv_destroy(p->phi_l_supp[i]);
  }

  free(p->phi_pos);
  p->phi_pos = NULL;
  free(p->phi_inv_pos);
  p->phi_inv_pos = NULL;
  free(p->phi_supp);
  p->phi_supp = NULL;
  free(p->phi_inv_supp);
  p->phi_inv_supp = NULL;
  free(p->phi_l_supp);
  p->phi_l_supp = NULL;

  p->n_h = 0;
  p->n_w = 0;
}

uint32_t phi_f(const phi *p, uint32_t pa_v, uint32_t c) {
  uint32_t t_c = rank(&p->phi_pos[pa_v], c);
  t_c -= (t_c == p->phi_supp[pa_v].n) & (t_c > 0);
  return p->phi_supp[pa_v].a[t_c];
}

uint32_t phi_inv_f(const phi *p, uint32_t pa_v, uint32_t c) {
  uint32_t t_c = rank(&p->phi_inv_pos[pa_v], c);
  t_c -= (t_c == p->phi_inv_supp[pa_v].n) & (t_c > 0);
  return p->phi_inv_supp[pa_v].a[t_c];
}

uint32_t phi_l(const phi *p, uint32_t pa_v, uint32_t c) {
  if (c == 0 || phi_f(p, pa_v, c) == p->n_h)
    return 0;

  uint32_t t_c = rank(&p->phi_pos[pa_v], c);
  t_c -= (t_c == p->phi_supp[pa_v].n) & (t_c > 0);

  uint32_t e_c = p->n_w - 1;
  e_c = e_c -
        ((t_c < p->phi_supp[pa_v].n - 1) ? e_c - p->phi_pos[pa_v].a[t_c] : 0) +
        ((t_c < p->phi_supp[pa_v].n - 1) ? 0 : e_c - e_c);

  return p->phi_l_supp[pa_v].a[t_c] - (e_c - c);
}

int phi_serialize(const phi *p, FILE *fp) {
  if (!p || !fp)
    return -1;

  if (fwrite(&p->n_h, sizeof(uint32_t), 1, fp) != 1)
    return -1;
  if (fwrite(&p->n_w, sizeof(uint32_t), 1, fp) != 1)
    return -1;

  for (uint32_t i = 0; i < p->n_h; i++) {
    if (int_vec_serialize(&p->phi_pos[i], fp) != 0)
      return -1;
    if (int_vec_serialize(&p->phi_inv_pos[i], fp) != 0)
      return -1;
    if (int_vec_serialize(&p->phi_supp[i], fp) != 0)
      return -1;
    if (int_vec_serialize(&p->phi_inv_supp[i], fp) != 0)
      return -1;
    if (int_vec_serialize(&p->phi_l_supp[i], fp) != 0)
      return -1;
  }

  return 0;
}

int phi_deserialize(phi *p, FILE *fp) {
  if (!p || !fp)
    return -1;

  if (fread(&p->n_h, sizeof(uint32_t), 1, fp) != 1)
    return -1;
  if (fread(&p->n_w, sizeof(uint32_t), 1, fp) != 1)
    return -1;

  p->phi_pos = malloc(p->n_h * sizeof(int_vec));
  p->phi_inv_pos = malloc(p->n_h * sizeof(int_vec));
  p->phi_supp = malloc(p->n_h * sizeof(int_vec));
  p->phi_inv_supp = malloc(p->n_h * sizeof(int_vec));
  p->phi_l_supp = malloc(p->n_h * sizeof(int_vec));
  if (!p->phi_pos || !p->phi_inv_pos || !p->phi_supp || !p->phi_inv_supp ||
      !p->phi_l_supp)
    return -1;

  for (uint32_t i = 0; i < p->n_h; i++) {
    if (int_vec_deserialize(fp, &p->phi_pos[i]) != 0)
      return -1;
    if (int_vec_deserialize(fp, &p->phi_inv_pos[i]) != 0)
      return -1;
    if (int_vec_deserialize(fp, &p->phi_supp[i]) != 0)
      return -1;
    if (int_vec_deserialize(fp, &p->phi_inv_supp[i]) != 0)
      return -1;
    if (int_vec_deserialize(fp, &p->phi_l_supp[i]) != 0)
      return -1;
  }

  return 0;
}
