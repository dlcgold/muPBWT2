#ifndef PHI_H
#define PHI_H

#include "c_arr.h"
#include "kvec.h"
#include "phi_row.h"
#include "utils.h"

typedef struct {
  c_arr *phi_pos;
  c_arr *phi_inv_pos;
  c_arr *phi_supp;
  c_arr *phi_inv_supp;
  c_arr *phi_l_supp;
  uint32_t n_h;
  uint32_t n_w;
} phi;

void build_phi(phi *phi, int_vec *supp_b, int_vec *supp_e, int_vec *supp_pa_b,
               int_vec *supp_pa_e, int_vec *supp_da_b, uint32_t n_h,
               uint32_t n_w);

void phi_print(const phi *p);
void phi_free(phi *p);

int phi_serialize(const phi *p, FILE *fp);
int phi_deserialize(phi *p, FILE *fp);

uint32_t phi_f(const phi *p, uint32_t pa_v, uint32_t c);
uint32_t phi_inv_f(const phi *p, uint32_t pa_v, uint32_t c);
uint32_t phi_l(const phi *p, uint32_t pa_v, uint32_t c);
#endif
