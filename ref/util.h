#ifndef UTILS_H
#define UTILS_H

#include "fips202.h"

#include "config.h"
#include "matrixmod.h"

void XOF(uint8_t **buf, size_t *length, const uint8_t *seed, size_t seed_len, int num);

GFq_t rnd_GF();

void rnd_sys_mat(pmod_mat_t *M, int M_r, int M_c, const uint8_t *seed, size_t seed_len);

void rnd_inv_matrix(pmod_mat_t *M, int M_r, int M_c);

void print_h_bits(const char *label, const uint8_t *h_packed, int t);

int get_h_bit(const uint8_t *h_packed, int i);

void pack_first_t_bits(uint8_t *out, const uint8_t digest[32], int t);

void serialize_tensor_u16le(uint8_t *dst, const pmod_mat_t *T, int n);


#endif

