#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>

#include "GFq.h"
#include "matrixmod.h"
#include "kernel.h"

#include "contract.h"

#include "algo3.h"

/* ============================================================
   Tensor access + contractions (C is flat: C[(a*n+b)*n+c])
   ============================================================ */
static inline GFq_t tentry(const pmod_mat_t *C, int n, int a, int b, int c)
{
    return C[((size_t)a*(size_t)n + (size_t)b)*(size_t)n + (size_t)c];
}

///* out[c,b] = sum_a u[a] * C[a,b,c]   ==> C(u, -, -) (transpose) */
//static void contract_mode1_u(const pmod_mat_t *C, int n, const GFq_t *u, pmod_mat_t *out)
//{
//    for (int b = 0; b < n; b++) {
//        for (int c = 0; c < n; c++) {
//            GFq_t acc = 0;
//            for (int a = 0; a < n; a++) {
//                acc = GFq_add(acc, GFq_mul(u[a], tentry(C,n,a,b,c)));
//            }
//            pmod_mat_set_entry(out, n, n, c, b, acc);
//        }
//    }
//}
//
///* out[a,c] = sum_b v[b] * C[a,b,c]   ==> C(-, v, -)  (NO transpose) */
//static void contract_mode2_v(const pmod_mat_t *C, int n, const GFq_t *v, pmod_mat_t *out)
//{
//    for (int a = 0; a < n; a++) {
//        for (int c = 0; c < n; c++) {
//            GFq_t acc = 0;
//            for (int b = 0; b < n; b++) {
//                acc = GFq_add(acc, GFq_mul(v[b], tentry(C,n,a,b,c)));
//            }
//            pmod_mat_set_entry(out, n, n, a, c, acc);
//        }
//    }
//}
//
///* out[b,a] = sum_c w[c] * C[a,b,c]   ==> C(-, -, w) (transpose) */
//static void contract_mode3_w(const pmod_mat_t *C, int n, const GFq_t *w, pmod_mat_t *out)
//{
//    for (int a = 0; a < n; a++) {
//        for (int b = 0; b < n; b++) {
//            GFq_t acc = 0;
//            for (int c = 0; c < n; c++) {
//                acc = GFq_add(acc, GFq_mul(w[c], tentry(C,n,a,b,c)));
//            }
//            pmod_mat_set_entry(out, n, n, b, a, acc);
//        }
//    }
//}
//
///* out[c,b] = sum_a u[a] * C[a,b,c]   with C[a,b,c] contiguous per a-slice */
//static void contract_mode1_u_fast(
//    const pmod_mat_t *restrict C,
//    int n,
//    const GFq_t *restrict u,
//    pmod_mat_t *restrict out
//){
//    /* out is n×n (stored row-major as out[row=c][col=b]) */
//    memset(out, 0, (size_t)n * (size_t)n * sizeof(*out));
//
//    for (int a = 0; a < n; a++) {
//        GFq_t ua = u[a];
//        //if (ua == 0) continue;              /* non-CT skip */
//
//        const pmod_mat_t *Sa = C + (size_t)a * (size_t)n * (size_t)n; /* C[a,:,:] */
//
//        /* Sa is laid out as Sa[b*n + c], but we want out[c*n + b].
//           So we stream Sa in its natural order and update out transposed. */
//        for (int b = 0; b < n; b++) {
//            const pmod_mat_t *row = Sa + (size_t)b * (size_t)n; /* Sa[b,0..n-1] */
//            for (int c = 0; c < n; c++) {
//                GFq_t add = GFq_mul(ua, (GFq_t)row[c]);
//                out[(size_t)c * (size_t)n + (size_t)b] = GFq_add(
//                    out[(size_t)c * (size_t)n + (size_t)b], add
//                );
//            }
//        }
//    }
//}
//
//static void contract_mode2_v_fast(
//    const pmod_mat_t *restrict C,
//    int n,
//    const GFq_t *restrict v,
//    pmod_mat_t *restrict out
//){
//    memset(out, 0, (size_t)n*(size_t)n*sizeof(*out)); /* out[a,c] */
//
//    for (int a = 0; a < n; a++) {
//        const pmod_mat_t *Sa = C + (size_t)a*(size_t)n*(size_t)n; /* C[a,:,:] */
//
//        for (int b = 0; b < n; b++) {
//            GFq_t vb = v[b];
//            //if (vb == 0) continue; /* non-CT skip */
//
//            const pmod_mat_t *row = Sa + (size_t)b*(size_t)n; /* C[a,b,0..] */
//
//            /* out[a,c] += vb * row[c] */
//            pmod_mat_t *out_row = out + (size_t)a*(size_t)n;
//            for (int c = 0; c < n; c++) {
//                GFq_t add = GFq_mul(vb, (GFq_t)row[c]);
//                out_row[c] = GFq_add(out_row[c], add);
//            }
//        }
//    }
//}
//
//static void contract_mode3_w_fast(
//    const pmod_mat_t *restrict C,
//    int n,
//    const GFq_t *restrict w,
//    pmod_mat_t *restrict out
//){
//    memset(out, 0, (size_t)n*(size_t)n*sizeof(*out)); /* out[b,a] */
//
//    for (int a = 0; a < n; a++) {
//        const pmod_mat_t *Sa = C + (size_t)a*(size_t)n*(size_t)n; /* C[a,:,:] */
//
//        for (int b = 0; b < n; b++) {
//            const pmod_mat_t *row = Sa + (size_t)b*(size_t)n; /* C[a,b,0..] */
//
//            GFq_t acc = 0;
//            for (int c = 0; c < n; c++) {
//                GFq_t wc = w[c];
//                //if (wc == 0) continue; /* non-CT skip (only if allowed!) */
//                acc = GFq_add(acc, GFq_mul(wc, (GFq_t)row[c]));
//            }
//
//            out[(size_t)b*(size_t)n + (size_t)a] = acc; /* out[b,a] */
//        }
//    }
//}


/*
 * Implements Eq (4.11)-(4.13) with degrees of freedom fixed to:
 *   h1 = 1, g2 = 1
 *
 * 0-based arrays:
 *   f[0]=f1, f[1]=f2, ...
 *   g[0]=g1, g[1]=g2, ...
 *   h[0]=h1, h[1]=h2, ...
 *
 * Requires n >= 5.
 * Returns 1 on success, 0 on failure (needed inverse doesn't exist).
 */
int compute_fgh_from_tildeC(const pmod_mat_t *tildeC, int n,
                                        GFq_t *f, GFq_t *g, GFq_t *h)
{
    if (n < 5) return 0;

    /* Zero outputs first (helps debugging). */
    for (int i = 0; i < n; i++) { f[i] = 0; g[i] = 0; h[i] = 0; }

    /* a[i] = tildeC[i,1,0] */
    /* b[j] = tildeC[0,j,0] */
    /* c[k] = tildeC[0,1,k] */
    GFq_t d1 = tentry(tildeC, n, 0, 1, 0);
    GFq_t d2 = tentry(tildeC, n, 1, 2, 4);
    GFq_t d3 = tentry(tildeC, n, 0, 2, 1);
    GFq_t d4 = tentry(tildeC, n, 1, 0, 1);

    if (gf_is_zero(d1) || gf_is_zero(d2) || gf_is_zero(d3) || gf_is_zero(d4)) {
        /* these are required nonzero in the Python derivation */
        return 0;
    }

    /* degrees of freedom: g[1]=1, h[0]=1 */
    g[1] = (GFq_t)1;
    h[0] = (GFq_t)1;

    /* f[0] = d1^-1 */
    if (gf_is_zero(d1)) return 0;
    GFq_t d1_inv = GFq_inv(d1);

    f[0] = d1_inv;

    /* Need b2 and c4 */
    GFq_t b2 = tentry(tildeC, n, 0, 2, 0); /* b[2] */
    GFq_t c4 = tentry(tildeC, n, 0, 1, 4); /* c[4] */
    if (gf_is_zero(b2) || gf_is_zero(c4)) return 0;

    /* f[1] = (d1^2 * d2)^-1 * (b2*c4) */
    GFq_t d1_sq   = GFq_mul(d1, d1);
    GFq_t denom_f1 = GFq_mul(d1_sq, d2);
    if (gf_is_zero(denom_f1)) return 0;
    GFq_t denom_f1_inv = GFq_inv(denom_f1);
    f[1] = GFq_mul(denom_f1_inv, GFq_mul(b2, c4));

    /* h[1] = b2 / d3 = b2 * d3^-1 */
    if (gf_is_zero(d3)) return 0;
    GFq_t d3_inv = GFq_inv(d3);
    h[1] = GFq_mul(b2, d3_inv);

    /* g[0] = (f[1]*h[1]*d4)^-1 */
    GFq_t prod = GFq_mul(f[1], GFq_mul(h[1], d4));
    if (gf_is_zero(prod)) return 0;
    GFq_t prod_inv = GFq_inv(prod);
    g[0] = prod_inv;

    /* For i >= 2:
       f[i] = a[i]^-1 where a[i] = tildeC[i,1,0]
       g[i] = d1 * b[i]^-1 where b[i] = tildeC[0,i,0]
       h[i] = d1 * c[i]^-1 where c[i] = tildeC[0,1,i]
    */
    for (int i = 2; i < n; i++) {
        GFq_t ai = tentry(tildeC, n, i, 1, 0);
        GFq_t bi = tentry(tildeC, n, 0, i, 0);
        GFq_t ci = tentry(tildeC, n, 0, 1, i);

        if (gf_is_zero(ai)) return 0;
        if (gf_is_zero(bi)) return 0;
        if (gf_is_zero(ci)) return 0;

        GFq_t ai_inv = GFq_inv(ai);
        GFq_t bi_inv = GFq_inv(bi);
        GFq_t ci_inv = GFq_inv(ci);

        f[i] = ai_inv;
        g[i] = GFq_mul(d1, bi_inv); //GFq_mul(g[1], GFq_mul(d1, bi_inv)); -> g[1] = 1
        h[i] = GFq_mul(d1, ci_inv);
    }

    return 1;
}

/* ============================================================
   Algorithm 3 (first part) using RIGHT kernels only
   Matches Python std_dir=False
   ============================================================ */
int algo3_first_part(
    int (*right_kernel)(GFq_t *, GFq_t*),
    const pmod_mat_t *C,   /* tensor: n*n*n */
    const pmod_mat_t *C0p_bca,
    const pmod_mat_t *C0p_acb,
    int n,
    int m,
    const GFq_t *u1,       /* length n */
    pmod_mat_t *LU,        /* n×n matrix: columns are u_i */
    pmod_mat_t *LV,        /* n×n matrix: columns are v_i */
    pmod_mat_t *LW         /* n×n matrix: columns are w_i */
)
{
    assert(C && u1 && LU && LV && LW);
    assert(n == N);
//    assert(m == MM);

    pmod_mat_t A0[N*N];
    pmod_mat_t A1[N*N];

    GFq_t u_i   [N];
    GFq_t v_i   [N];
    GFq_t w_i   [N];

    memset(LU, 0, (size_t)n*(size_t)m*sizeof(pmod_mat_t));
    memset(LV, 0, (size_t)n*(size_t)m*sizeof(pmod_mat_t));
    memset(LW, 0, (size_t)n*(size_t)m*sizeof(pmod_mat_t));

    memcpy(u_i, u1, (size_t)n*sizeof(GFq_t));
    //for (int r = 0; r < n; r++) pmod_mat_set_entry(LU, n, m, r, 0, u1[r]);
    //for (int r = 0; r < n; r++) LU[(size_t)r] = u1[r];
    memcpy(LU, u1, (size_t)n*sizeof(GFq_t));

    int LU_cnt = 1, LV_cnt = 0, LW_cnt = 0;

    for (int iter = 1; iter <= m; iter++) {

        /* === v: right kernel of (C(u,-,-))^T  (std_dir=False, index=0) === */
        contract_mode1_u_bca_fast(C0p_bca, n, u_i, A0);
        //contract_mode1_u_fast(C, n, u_i, A0);
        //contract(1, C, n, u_i, A0);

        if (!right_kernel(A0, v_i)) return 0;

        //for (int r = 0; r < n; r++) pmod_mat_set_entry(LV, n, m, r, LV_cnt, v_i[r]);
        //for (int r = 0; r < n; r++) LV[(size_t)LV_cnt*n + r] = v_i[r];
        memcpy(&LV[(size_t)LV_cnt*(size_t)n], v_i, (size_t)n*sizeof(GFq_t));
        LV_cnt++;

        /* === w: right kernel of C(-,v,-) (std_dir=False, index=1) === */
        contract_mode2_v_acb_fast(C0p_acb, n, v_i, A1);
        //contract_mode2_v_fast(C, n, v_i, A1);
        //contract(2, C, n, v_i, A1);

        if (!right_kernel(A1, w_i)) return 0;

        //for (int r = 0; r < n; r++) pmod_mat_set_entry(LW, n, m, r, LW_cnt, w_i[r]);
        //for (int r = 0; r < n; r++) LW[(size_t)LW_cnt*n + r] = w_i[r];
        memcpy(&LW[(size_t)LW_cnt*(size_t)n], w_i, (size_t)n*sizeof(GFq_t));
        LW_cnt++;

        /* === u_i next: right kernel of (C(-,-,w))^T (std_dir=False, index=2) === */
        contract_mode3_w_fast(C, n, w_i, A0);
        //contract(3, C, n, w_i, A0);

        if (!right_kernel(A0, u_i)) return 0;

        if (iter == m) break;

        //for (int r = 0; r < n; r++) pmod_mat_set_entry(LU, n, m, r, LU_cnt, u_i[r]);
        //for (int r = 0; r < n; r++) LU[(size_t)LU_cnt*n + r] = u_i[r];
        memcpy(&LU[(size_t)LU_cnt*(size_t)n], u_i, (size_t)n*sizeof(GFq_t));
        LU_cnt++;
    }

    return 1;
}

/*
 * Given \tilde C and diagonal f,g,h, compute C' where:
 *   C'[a,b,c] = \tildeC[a,b,c] * f[a] * g[b] * h[c]
 */
void tensor_apply_diag_scalings(
    pmod_mat_t *restrict Cp,
    const pmod_mat_t *restrict tildeC,
    int n,
    const GFq_t *restrict f,
    const GFq_t *restrict g,
    const GFq_t *restrict h
)
{
    for (int a = 0; a < n; a++) {
        uint64_t fa = (uint64_t)f[a];

        for (int b = 0; b < n; b++) {
            uint64_t fab = fa * (uint64_t)g[b];
            const size_t base = ((size_t)a * (size_t)n + (size_t)b) * (size_t)n;

            for (int c = 0; c < n; c++) {
                uint64_t x = (uint64_t)tildeC[base + (size_t)c];
                uint64_t s = fab * (uint64_t)h[c];
                Cp[base + (size_t)c] = (GFq_t)((x * s) % MINI_MEDS_P);
            }
        }
    }
}

