#ifndef __KEY_GEN_H
#define  __KEY_GEN_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "config.h"
#include "GFq.h"
#include "util.h"
#include "matrixmod.h"

/* -------------------- Key types -------------------- */

typedef struct {
    pmod_mat_t A1_inv[N*N];
} secret_key_t;

typedef struct {
    pmod_mat_t C0[N*N*N];
    pmod_mat_t C1_tensor[N*N*N];
} public_key_t;

void make_normalized_tensor(pmod_mat_t *M, int n);

int keygen(public_key_t *pk, secret_key_t *sk);

#endif

