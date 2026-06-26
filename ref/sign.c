#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "fips202.h"

#include "config.h"
#include "GFq.h"
#include "matrixmod.h"
#include "corankone.h"
#include "contract.h"

#include "kernel.h"
#include "algo3.h"

#include "key_gen.h"
#include "sign.h"

/* --------------------------------------------------------------------------
 * Helpers
 * -------------------------------------------------------------------------- */

static inline const GFq_t *colptr(const GFq_t *L, int n, int col)
{
    return &L[(size_t)col * (size_t)n];
}

static inline GFq_t modp_u64(uint64_t x)
{
    return (GFq_t)(x % MINI_MEDS_P);
}

/* out[i] = <L[:,i], r>, with L column-major n x m */
static void basis_dot_all_cols(
    const GFq_t *restrict L,
    int n,
    int m,
    const GFq_t *restrict r,
    GFq_t *restrict out)
{
    for (int i = 0; i < m; i++) {
        const GFq_t *restrict col = colptr(L, n, i);
        uint64_t acc = 0;
        for (int a = 0; a < n; a++) {
            acc += (uint64_t)col[a] * (uint64_t)r[a];
        }
        out[i] = modp_u64(acc);
    }
}

/* --------------------------------------------------------------------------
 * Partial TT helpers
 *
 * Full TT would do:
 *   T1[a,b,k] = sum_c C[a,b,c] * W[c,k]
 *   T2[a,j,k] = sum_b T1[a,b,k] * V[b,j]
 *   out[i,j,k]= sum_a T2[a,j,k] * U[a,i]
 *
 * For scaling we only need:
 *   a_i = out[i,1,0]
 *   b_j = out[0,j,0]
 *   c_k = out[0,1,k]
 *   d2  = out[1,2,4]
 *   d3  = out[0,2,1]
 *   d4  = out[1,0,1]
 * -------------------------------------------------------------------------- */

/* T1_k0[a,b] = sum_c C[a,b,c] * W[c,0]
   Uses Cabc[a,b,c], where c is contiguous. */
static void build_T1_k0_ab(
    const GFq_t *restrict Cabc,
    int n,
    const GFq_t *restrict w0,
    GFq_t *restrict T1_k0_ab)   /* n*n row-major [a*n + b] */
{
    for (int a = 0; a < n; a++) {
        GFq_t *restrict out_row = T1_k0_ab + (size_t)a * (size_t)n;
        const GFq_t *restrict Ca = Cabc + (size_t)a * (size_t)n * (size_t)n;

        for (int b = 0; b < n; b++) {
            const GFq_t *restrict row = Ca + (size_t)b * (size_t)n;
            uint64_t acc = 0;
            for (int c = 0; c < n; c++) {
                acc += (uint64_t)row[c] * (uint64_t)w0[c];
            }
            out_row[b] = modp_u64(acc);
        }
    }
}

/* tmp_a[a] = sum_b T1_k0[a,b] * v1[b]
   This is T2[a,1,0]. */
static void build_T2_j1k0_a(
    const GFq_t *restrict T1_k0_ab,
    int n,
    const GFq_t *restrict v1,
    GFq_t *restrict tmp_a)      /* length n */
{
    for (int a = 0; a < n; a++) {
        const GFq_t *restrict row = T1_k0_ab + (size_t)a * (size_t)n;
        uint64_t acc = 0;
        for (int b = 0; b < n; b++) {
            acc += (uint64_t)row[b] * (uint64_t)v1[b];
        }
        tmp_a[a] = modp_u64(acc);
    }
}

/* tmp_b[b] = sum_a u0[a] * T1_k0[a,b]
   This is the a-projection needed for b_j = out[0,j,0]. */
static void build_R_i0k0_b(
    const GFq_t *restrict T1_k0_ab,
    int n,
    const GFq_t *restrict u0,
    GFq_t *restrict tmp_b)      /* length n */
{
    for (int b = 0; b < n; b++) {
        uint64_t acc = 0;
        for (int a = 0; a < n; a++) {
            acc += (uint64_t)u0[a] * (uint64_t)T1_k0_ab[(size_t)a * (size_t)n + (size_t)b];
        }
        tmp_b[b] = modp_u64(acc);
    }
}

/* N_j1[a,c] = sum_b C[a,b,c] * v1[b]
   Uses Cacb[a,c,b], where b is contiguous. */
static void build_N_j1_ac(
    const GFq_t *restrict Cacb,
    int n,
    const GFq_t *restrict v1,
    GFq_t *restrict N_j1_ac)    /* n*n row-major [a*n + c] */
{
    for (int a = 0; a < n; a++) {
        GFq_t *restrict out_row = N_j1_ac + (size_t)a * (size_t)n;

        for (int c = 0; c < n; c++) {
            const GFq_t *restrict vec =
                &Cacb[((size_t)a * (size_t)n + (size_t)c) * (size_t)n]; /* b-run */

            uint64_t acc = 0;
            for (int b = 0; b < n; b++) {
                acc += (uint64_t)vec[b] * (uint64_t)v1[b];
            }
            out_row[c] = modp_u64(acc);
        }
    }
}

/* T2_j1[a,k] = sum_c N_j1[a,c] * W[c,k]
   Computes the whole j=1 slice of T2, shape n x m. */
static void build_T2_j1_ak(
    const GFq_t *restrict N_j1_ac,
    int n,
    const GFq_t *restrict W,     /* n x m, column-major */
    int m,
    GFq_t *restrict T2_j1_ak)    /* n x m, row-major [a*m + k] */
{
    for (int a = 0; a < n; a++) {
        const GFq_t *restrict row = N_j1_ac + (size_t)a * (size_t)n;
        GFq_t *restrict out_row = T2_j1_ak + (size_t)a * (size_t)m;

        for (int k = 0; k < m; k++) {
            const GFq_t *restrict wcol = colptr(W, n, k);
            uint64_t acc = 0;
            for (int c = 0; c < n; c++) {
                acc += (uint64_t)row[c] * (uint64_t)wcol[c];
            }
            out_row[k] = modp_u64(acc);
        }
    }
}

/* c_k = sum_a u0[a] * T2_j1[a,k] */
static void extract_c_vals_from_T2_j1(
    const GFq_t *restrict T2_j1_ak,
    int n,
    int m,
    const GFq_t *restrict u0,
    GFq_t *restrict c_vals)
{
    for (int k = 0; k < m; k++) {
        uint64_t acc = 0;
        for (int a = 0; a < n; a++) {
            acc += (uint64_t)u0[a] * (uint64_t)T2_j1_ak[(size_t)a * (size_t)m + (size_t)k];
        }
        c_vals[k] = modp_u64(acc);
    }
}

/* Single scalar trilinear evaluation.
   We keep this for the 3 anchor values since there are only O(1) of them. */
static GFq_t tensor_eval_uvw(
    const GFq_t *restrict Cabc,
    int n,
    const GFq_t *restrict u,
    const GFq_t *restrict v,
    const GFq_t *restrict w)
{
    uint64_t acc = 0;

    for (int a = 0; a < n; a++) {
        uint64_t ua = (uint64_t)u[a];
        const GFq_t *restrict Ca = &Cabc[(size_t)a * (size_t)n * (size_t)n];

        for (int b = 0; b < n; b++) {
            uint64_t uavb = ua * (uint64_t)v[b];
            const GFq_t *restrict row = &Ca[(size_t)b * (size_t)n];

            for (int c = 0; c < n; c++) {
                acc += uavb * (uint64_t)w[c] * (uint64_t)row[c];
            }
        }
    }

    return modp_u64(acc);
}

/* --------------------------------------------------------------------------
 * Complete partial-TT scaling extraction
 * -------------------------------------------------------------------------- */

/*
 * Computes f,g,h using only the partial TT data needed by the current formulas,
 * without materializing the full reduced tensor tildeC.
 *
 * Inputs:
 *   Cabc : tensor layout [a,b,c]
 *   Cbca : tensor layout [b,c,a]   (currently not needed in this implementation,
 *                                   but kept for symmetry / future optimization)
 *   Cacb : tensor layout [a,c,b]
 *   LU,LV,LW : n x m basis matrices, column-major
 *
 * Outputs:
 *   f,g,h : length m
 *
 * Requires m >= 5.
 * Returns 1 on success, 0 on failure.
 */
int compute_fgh_from_partial_TT_layouts(
    const GFq_t *restrict Cabc,
    const GFq_t *restrict Cbca,
    const GFq_t *restrict Cacb,
    const GFq_t *restrict LU,   /* n x m, col-major */
    const GFq_t *restrict LV,   /* n x m, col-major */
    const GFq_t *restrict LW,   /* n x m, col-major */
    int n,
    int m,
    GFq_t *restrict f,
    GFq_t *restrict g,
    GFq_t *restrict h)
{
    (void)Cbca; /* not used in this particular partial-TT implementation */

    if (m < 5) return 0;

    for (int i = 0; i < m; i++) {
        f[i] = 0;
        g[i] = 0;
        h[i] = 0;
    }

    GFq_t T1_k0_ab[N * N];   /* [a,b] */
    GFq_t tmp_a[N];          /* T2[a,1,0] */
    GFq_t tmp_b[N];          /* a-projected T1_k0 for b-line */
    GFq_t N_j1_ac[N * N];    /* [a,c] = sum_b C[a,b,c] v1[b] */
    GFq_t T2_j1_ak[N * MM];  /* [a,k] */

    GFq_t a_vals[MM];
    GFq_t b_vals[MM];
    GFq_t c_vals[MM];

    const GFq_t *u0 = colptr(LU, n, 0);
    const GFq_t *u1 = colptr(LU, n, 1);

    const GFq_t *v0 = colptr(LV, n, 0);
    const GFq_t *v1 = colptr(LV, n, 1);
    const GFq_t *v2 = colptr(LV, n, 2);

    const GFq_t *w0 = colptr(LW, n, 0);
    const GFq_t *w1 = colptr(LW, n, 1);
    const GFq_t *w4 = colptr(LW, n, 4);

    /* --------------------------------------------------
     * a_i = out[i,1,0], b_j = out[0,j,0]
     * shared through T1_k0[a,b] = sum_c C[a,b,c] w0[c]
     * -------------------------------------------------- */
    build_T1_k0_ab(Cabc, n, w0, T1_k0_ab);

    build_T2_j1k0_a(T1_k0_ab, n, v1, tmp_a);
    basis_dot_all_cols(LU, n, m, tmp_a, a_vals);

    build_R_i0k0_b(T1_k0_ab, n, u0, tmp_b);
    basis_dot_all_cols(LV, n, m, tmp_b, b_vals);

    /* --------------------------------------------------
     * c_k = out[0,1,k]
     * via the j=1 slice:
     *   N_j1[a,c]   = sum_b C[a,b,c] v1[b]
     *   T2_j1[a,k]  = sum_c N_j1[a,c] W[c,k]
     *   c_k         = sum_a u0[a] T2_j1[a,k]
     * -------------------------------------------------- */
    build_N_j1_ac(Cacb, n, v1, N_j1_ac);
    build_T2_j1_ak(N_j1_ac, n, LW, m, T2_j1_ak);
    extract_c_vals_from_T2_j1(T2_j1_ak, n, m, u0, c_vals);

    /* --------------------------------------------------
     * Anchor values
     * -------------------------------------------------- */
    GFq_t d1 = a_vals[0]; /* out[0,1,0] */
    GFq_t d2 = tensor_eval_uvw(Cabc, n, u1, v2, w4); /* out[1,2,4] */
    GFq_t d3 = tensor_eval_uvw(Cabc, n, u0, v2, w1); /* out[0,2,1] */
    GFq_t d4 = tensor_eval_uvw(Cabc, n, u1, v0, w1); /* out[1,0,1] */

    if (gf_is_zero(d1) || gf_is_zero(d2) || gf_is_zero(d3) || gf_is_zero(d4))
        return 0;

    /* Degrees of freedom: g[1] = 1, h[0] = 1 */
    g[1] = (GFq_t)1;
    h[0] = (GFq_t)1;

    /* f[0] = d1^{-1} */
    GFq_t d1_inv = GFq_inv(d1);
    f[0] = d1_inv;

    /* Need b2 and c4 */
    GFq_t b2 = b_vals[2];
    GFq_t c4 = c_vals[4];
    if (gf_is_zero(b2) || gf_is_zero(c4)) return 0;

    /* f[1] = (d1^2 * d2)^{-1} * (b2 * c4) */
    GFq_t d1_sq    = GFq_mul(d1, d1);
    GFq_t denom_f1 = GFq_mul(d1_sq, d2);
    if (gf_is_zero(denom_f1)) return 0;
    f[1] = GFq_mul(GFq_inv(denom_f1), GFq_mul(b2, c4));

    /* h[1] = b2 / d3 */
    h[1] = GFq_mul(b2, GFq_inv(d3));

    /* g[0] = (f[1] * h[1] * d4)^{-1} */
    GFq_t prod = GFq_mul(f[1], GFq_mul(h[1], d4));
    if (gf_is_zero(prod)) return 0;
    g[0] = GFq_inv(prod);

    /* For i >= 2:
       f[i] = a[i]^{-1}
       g[i] = d1 * b[i]^{-1}
       h[i] = d1 * c[i]^{-1}
    */
    for (int i = 2; i < m; i++) {
        GFq_t ai = a_vals[i];
        GFq_t bi = b_vals[i];
        GFq_t ci = c_vals[i];

        if (gf_is_zero(ai) || gf_is_zero(bi) || gf_is_zero(ci)) return 0;

        f[i] = GFq_inv(ai);
        g[i] = GFq_mul(d1, GFq_inv(bi));
        h[i] = GFq_mul(d1, GFq_inv(ci));
    }

    return 1;
}


int sign_sk(signature_t *sig_out,
            const secret_key_t *sk,
            const public_key_t *pk,
            const uint8_t *msg, size_t msglen)
{
    assert(sig_out && sk && pk && pk->C0);
    const int n = N;
    const int m = MM;

    /* store q_i for mu computation */
    GFq_t q_all[MINI_MEDS_T*N];

    /* temporaries */
    GFq_t q[N];

    GFq_t LU[n*m];
    GFq_t LV[n*m];
    GFq_t LW[n*m];

    pmod_mat_t tildeC[m*m*m];
    pmod_mat_t Cp[m*m*m];

    GFq_t f[MM];
    GFq_t g[MM];
    GFq_t h[MM];

    keccak_state keccak;
    shake256_init(&keccak);

    pmod_mat_t A[N*N];
    pmod_mat_t B[N*N];
    pmod_mat_t C[N*N];

    rnd_inv_matrix(A, N, N);
    rnd_inv_matrix(B, N, N);
    rnd_inv_matrix(C, N, N);

    pmod_mat_t C0p[N*N*N];

    TT_NNN(C0p, pk->C0, A, B, C);


    pmod_mat_t C0p_bca[N*N*N];
    pmod_mat_t C0p_acb[N*N*N];

    tensor_build_bca(C0p_bca, C0p, n);
    tensor_build_acb(C0p_acb, C0p, n);


    pmod_mat_t A_inv[N*N];

    pmod_mat_inv(A_inv, A, N, N);

    /* 1) For each i */
    for (int i = 0; i < MINI_MEDS_T; i++) {
        int ok = 0;

        for (int tries = 0; tries < MAX_TRIES_PER_I; tries++) {
            timing_acc_t acc = (timing_acc_t){0};

            GFq_t *x = q_all + (size_t)i * (size_t)n;

            /* a) sample q_i as corank1 point of C0p */
            flv_sampler_ct(pk->C0, x, FLV_TRIALS, &acc, n);

            // map q over to C0p
            pmod_mat_vec_mul(q, A_inv, n, x);

            /* b) algo 4.3.1 phase 1 on C0p with q_i */
            if (!algo3_first_part(right_kernel_corank1_ct_fixed_piv, C0p, C0p_bca, C0p_acb, n, m, q, LU, LV, LW))
            {
              printf("algo3_first_part failed!\n");
                continue;
            }

            /* build tildeC = C0p(LU x, LV y, LW z) */
            TT_MMM(tildeC, C0p, LU, LV, LW);

            /* c) scaling from Eq (4.11)-(4.13) */
            if (!compute_fgh_from_tildeC(tildeC, m, f, g, h))
            {
              printf("compute_fgh_from_tildeC failed!\n");
                continue;
            }

            /* d) C' = tildeC(Fx,Gy,Hz) */
            tensor_apply_diag_scalings(Cp, tildeC, m, f, g, h);

//            if (!compute_fgh_from_partial_TT_layouts(C0p, C0p_bca, C0p_acb,
//                  LU, LV, LW, n, m, f, g, h)) {
//              printf("compute_fgh_from_partial_TT_layouts failed!\n");
//              continue;
//            }
//
//            for (int col = 0; col < m; col++) {
//              GFq_t sf = f[col];
//              GFq_t sg = g[col];
//              GFq_t sh = h[col];
//
//              GFq_t *u_col = &LU[(size_t)col * (size_t)n];
//              GFq_t *v_col = &LV[(size_t)col * (size_t)n];
//              GFq_t *w_col = &LW[(size_t)col * (size_t)n];
//
//              for (int r = 0; r < n; r++) {
//                u_col[r] = GFq_mul(u_col[r], sf);
//                v_col[r] = GFq_mul(v_col[r], sg);
//                w_col[r] = GFq_mul(w_col[r], sh);
//              }
//            }
//
//            /* directly compute the canonical tensor */
//            TT_MMM(Cp, C0p, LU, LV, LW);

            /* 2) h = sha3_256( C'_0 || ... || C'_{t-1} || msg ) */
            uint8_t inbuf[MM*MM*MM*sizeof(GFq_t)];

            serialize_tensor_u16le(inbuf, Cp, m);

            shake256_absorb(&keccak, inbuf, sizeof(inbuf));

            ok = 1;
            break;
        }

        if (!ok) {
            /* retry budget exceeded */

            printf("do!\n");
            return 0;
        }
    }

    uint8_t digest[32];

    /* 2) h = sha3_256( C'_0 || ... || C'_{t-1} || msg ) cont. */
    shake256_absorb(&keccak, msg, msglen);
    shake256_finalize(&keccak);
    shake256_squeeze(digest, sizeof(digest), &keccak);


    /* 3) Parse first t bits */
    pack_first_t_bits(sig_out->h_packed, digest, MINI_MEDS_T);

    /* 4) mu_i = A_{h_i}^{-1} q_i, with A0=I and A1=A */
    for (int i = 0; i < MINI_MEDS_T; i++) {
        const GFq_t *q_i = q_all + (size_t)i * (size_t)n;
        GFq_t *mu_i      = sig_out->mu + (size_t)i * (size_t)n;

        int hi = get_h_bit(sig_out->h_packed, i);
        if (hi == 0)
          memcpy(mu_i, q_i, (size_t)n*sizeof(GFq_t));
        else
          pmod_mat_vec_mul(mu_i, sk->A1_inv, n, q_i);
    }

    print_h_bits("sign h", sig_out->h_packed, MINI_MEDS_T);

    return 1;
}

