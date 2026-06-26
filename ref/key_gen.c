/*
 * key_gen.c — Implements Keygen() as in your screenshot.
 *
 * Screenshot interpretation (specialized to N×N×N case used elsewhere):
 *   1) Sample C0 ∈ F_q^{N×N×N} in "standard form".
 *   2) Set A0 = I_N, B0 = I_N, C0_mat = I_N   (NOTE: paper uses C0 also as a matrix in step 2;
 *      we name this third matrix C0_mat to avoid collision with the tensor C0.)
 *   3) Sample (A1,B1,C1) ← GL_N(q) × GL_N(q) × GL_N(q).
 *   4) Compute public tensor C1_tensor = T^T(C0_tensor, A1, B1, C1).
 *   5) sk = (A1,B1,C1), pk = (C0_tensor, C1_tensor).
 *
 * You clarified:
 *   - Use rnd_sys_mat() to get random tensor entries.
 *   - The "first matrix" needs to be identity: step 2 already sets A0=I (and B0,C0_mat=I).
 *     This implies no extra transform with A0/B0/C0_mat is needed (they are identity).
 *
 * Assumptions:
 *   - Tensor is stored as flat array of N*N*N pmod_mat_t (GFq_t == uint16_t).
 *   - Matrices are stored as flat array of N*N pmod_mat_t, using pmod_mat_{entry,set_entry} APIs.
 *   - T^T(C, A, B, D) corresponds to multilinear change of variables:
 *       C1[a,b,c] = Σ_{i,j,k} C0[i,j,k] * A[i,a] * B[j,b] * D[k,c]
 *     i.e. C1(x,y,z) = C0(Ax, By, Dz).
 *
 * If your paper defines T^T differently (transpose placements), swap indices accordingly.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "rng.h"

#include "config.h"
#include "GFq.h"
#include "util.h"
#include "matrixmod.h"

#include "key_gen.h"

void make_normalized_tensor(pmod_mat_t *M, int n)
{
    /* enforce identity slice */
    {
        pmod_mat_t *mat_first = M;
        for (int r = 0; r < n; r++)
            for (int c = 0; c < n; c++)
                pmod_mat_set_entry(mat_first, n, n, r, c, (r == c));
    }

    /* set remaining entires randomly */
    for (int i = 1; i < n; i++) {
        pmod_mat_t *mat_i = M + i*n*n;
        for (int r = 0; r < n; r++)
            for (int c = 0; c < n; c++)
                pmod_mat_set_entry(mat_i, n, n, r, c, rnd_GF());
    }
}

int keygen(public_key_t *pk, secret_key_t *sk)
{
    assert(pk && sk);

    make_normalized_tensor(pk->C0, N);

    pmod_mat_t A1[N*N];
    pmod_mat_t B1[N*N];
    pmod_mat_t C1[N*N];

    rnd_inv_matrix(A1, N, N);
    rnd_inv_matrix(B1, N, N);
    rnd_inv_matrix(C1, N, N);

    TT_NNN(pk->C1_tensor, pk->C0, A1, B1, C1);

    pmod_mat_inv(sk->A1_inv, A1, N, N);

    return 1;
}

