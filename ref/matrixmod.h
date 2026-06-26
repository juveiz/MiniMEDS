#ifndef MATRIXMOD_H
#define MATRIXMOD_H

#include <stdio.h>
#include <stdint.h>
#include <assert.h>

#include "config.h"


typedef GFq_t pmod_mat_t;

static inline GFq_t pmod_mat_entry(const pmod_mat_t *M, int M_r, int M_c, int r, int c)
{
   assert(r >= 0 && r < M_r);
   assert(c >= 0 && c < M_c);
   return M[(size_t)M_c * (size_t)r + (size_t)c];
}

static inline void pmod_mat_set_entry(pmod_mat_t *M, int M_r, int M_c, int r, int c, GFq_t v)
{
   assert(r >= 0 && r < M_r);
   assert(c >= 0 && c < M_c);

   M[(size_t)M_c * (size_t)r + (size_t)c] = v;
}


void pmod_mat_print(pmod_mat_t *M, int M_r, int M_c);
void pmod_mat_fprint(FILE *stream, pmod_mat_t *M, int M_r, int M_c);

void pmod_mat_zero(pmod_mat_t *A, int r, int c);
void pmod_mat_copy(pmod_mat_t *Dst, const pmod_mat_t *Src, int r, int c);

void pmod_mat_mul(pmod_mat_t *C, int C_r, int C_c, const pmod_mat_t *A, int A_r, int A_c, const pmod_mat_t *B, int B_r, int B_c);

void pmod_mat_vec_mul(GFq_t *y, const pmod_mat_t *A, int n, const GFq_t *x);

void pmod_mat_scale_add(pmod_mat_t *A, const pmod_mat_t *M, GFq_t scalar, int n);

GFq_t pmod_mat_trace(const pmod_mat_t *A, int n);

int pmod_mat_rank_ct_strict(pmod_mat_t *A_in, int M_r, int M_c);

int pmod_mat_syst_ct(pmod_mat_t *M, int M_r, int M_c);

int pmod_mat_inv(pmod_mat_t *B, const pmod_mat_t *A, int A_r, int A_c);

/*
 * Compute D = TT(C, A, B, Cmat) per Definition 10:
 *   For each j in 0..N-1:
 *     D_j = sum_i A_{i,j} * (B^T * C_i * Cmat)
 *
 * All are N×N; tensor has N slices.
 */
void TT_NNN(GFq_t * restrict Dm,
            const GFq_t * restrict Cten,
            const GFq_t * restrict A,
            const GFq_t * restrict B,
            const GFq_t * restrict Cmat
    );

void TT_MMM(GFq_t * restrict Dm,
            const GFq_t * restrict Cten,
            const GFq_t * restrict A,
            const GFq_t * restrict B,
            const GFq_t * restrict Cmat
    );

void TT_MMM_colmaj(
    GFq_t * restrict Dm,          /* [m*m*m] */
    const GFq_t * restrict Cten,  /* [n*n*n] abc */
    const GFq_t * restrict A,     /* [n*m]   col-major (n×m) */
    const GFq_t * restrict B,     /* [n*m]   col-major (n×m) */
    const GFq_t * restrict Cmat   /* [n*m]   col-major (n×m) */
);

#endif

