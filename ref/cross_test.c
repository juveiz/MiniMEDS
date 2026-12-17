/** cross_test.c -- C side of scripts/cross_check.py (miniMEDS-Sage). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "fips202.h"
#include "rng.h"
#include "config.h"
#include "GFq.h"
#include "util.h"
#include "matrixmod.h"
#include "contract.h"
#include "kernel.h"
#include "algo3.h"
#include "key_gen.h"
#include "sign.h"
#include "verify.h"

#define MSG_LEN 16

static void print_params(int with_t)
{
    /* Print `params q N MM` (plus MINI_MEDS_T for sign/verify). */
    if (with_t)
        printf("params %d %d %d %d\n", MINI_MEDS_P, N, MM, MINI_MEDS_T);
    else
        printf("params %d %d %d\n", MINI_MEDS_P, N, MM);
}

static void print_vec(const char *key, const GFq_t *v, size_t len)
{
    /* Print one `key v1 v2 ...` line. */
    printf("%s", key);
    for (size_t i = 0; i < len; i++)
        printf(" %u", (unsigned)v[i]);
    printf("\n");
}

static int read_vec(GFq_t *v, size_t len)
{
    /* Read len ints in [0, q) from stdin; return 0 on bad input. */
    for (size_t i = 0; i < len; i++) {
        unsigned x;
        if (scanf("%u", &x) != 1 || x >= MINI_MEDS_P) {
            fprintf(stderr, "bad input at value %zu\n", i);
            return 0;
        }
        v[i] = (GFq_t)x;
    }
    return 1;
}

static int read_bytes(uint8_t *v, size_t len)
{
    /* Read len ints in [0, 256) from stdin as bytes; return 0 on bad input. */
    for (size_t i = 0; i < len; i++) {
        unsigned x;
        if (scanf("%u", &x) != 1 || x > 255) {
            fprintf(stderr, "bad byte at value %zu\n", i);
            return 0;
        }
        v[i] = (uint8_t)x;
    }
    return 1;
}

static int read_h_bits(uint8_t *h_packed)
{
    /* Read MINI_MEDS_T bits (one int each) and pack them as sign_sk does. */
    memset(h_packed, 0, (MINI_MEDS_T + 7) / 8);
    for (int i = 0; i < MINI_MEDS_T; i++) {
        unsigned x;
        if (scanf("%u", &x) != 1 || x > 1) {
            fprintf(stderr, "bad bit at value %d\n", i);
            return 0;
        }
        h_packed[i >> 3] |= (uint8_t)(x << (i & 7));
    }
    return 1;
}

static int read_public_key(public_key_t *pk)
{
    /* Read T0 then T1, each N^3 ints in abc order. */
    return read_vec(pk->C0, (size_t)N * N * N)
        && read_vec(pk->C1_tensor, (size_t)N * N * N);
}

static void scale_and_print(const pmod_mat_t *R)
{
    /* Alg 7: print scale_ok and, on success, f, g, h and CF = (F,G,H) * R. */
    GFq_t f[MM], g[MM], h[MM];
    static pmod_mat_t CF[MM * MM * MM];

    int ok = compute_fgh_from_tildeC(R, MM, f, g, h);
    printf("scale_ok %d\n", ok);
    if (!ok)
        return;

    tensor_apply_diag_scalings(CF, R, MM, f, g, h);
    print_vec("f", f, MM);
    print_vec("g", g, MM);
    print_vec("h", h, MM);
    print_vec("CF", CF, (size_t)MM * MM * MM);
}

static int run_walk(int (*right_kernel)(GFq_t *, GFq_t *))
{
    /* Alg 5-7 (Ecanon): Corank1Walk(T, u, l), R = (LU,LV,LW) * T, Scale(R).

       in:  T (N^3, abc order), u (N)
       out: params | walk_ok | LU LV LW (N*MM each, column by column) |
            scale_ok | f g h | CF */
    static pmod_mat_t C[N * N * N], Cbca[N * N * N], Cacb[N * N * N];
    static pmod_mat_t R[MM * MM * MM];
    static pmod_mat_t LU[N * N], LV[N * N], LW[N * N];
    GFq_t u[N];

    if (!read_vec(C, (size_t)N * N * N) || !read_vec(u, N))
        return 1;

    print_params(0);
    tensor_build_bca(Cbca, C, N);
    tensor_build_acb(Cacb, C, N);

    int ok = algo3_first_part(right_kernel, C, Cbca, Cacb, N, MM, u, LU, LV, LW);
    printf("walk_ok %d\n", ok);
    if (!ok)
        return 0;

    print_vec("LU", LU, (size_t)N * MM);
    print_vec("LV", LV, (size_t)N * MM);
    print_vec("LW", LW, (size_t)N * MM);

    TT_MMM(R, C, LU, LV, LW);
    scale_and_print(R);
    return 0;
}

static int run_scale(void)
{
    /* Alg 7 on a given R.

       in:  R (MM^3, abc order)
       out: params | scale_ok | f g h | CF */
    static pmod_mat_t R[MM * MM * MM];

    if (!read_vec(R, (size_t)MM * MM * MM))
        return 1;

    print_params(0);
    scale_and_print(R);
    return 0;
}

static int sign_with_points(signature_t *sig, const secret_key_t *sk,
                            const public_key_t *pk, const uint8_t *msg,
                            size_t msglen, const GFq_t *points)
{
    /* Alg 11 as sign_sk, but with the corank-1 points u_i given (no FLV
       sampler) and no retry: return 0 if a round fails. The blinding
       (A,B,C) is random; it does not change the commitments. */
    static pmod_mat_t A[N * N], B[N * N], C[N * N], A_inv[N * N];
    static pmod_mat_t C0p[N * N * N], C0p_bca[N * N * N], C0p_acb[N * N * N];
    static pmod_mat_t tildeC[MM * MM * MM], Cp[MM * MM * MM];
    static GFq_t LU[N * MM], LV[N * MM], LW[N * MM];
    GFq_t u[N], f[MM], g[MM], h[MM];
    uint8_t inbuf[MM * MM * MM * sizeof(GFq_t)];
    uint8_t digest[32];
    keccak_state keccak;

    shake256_init(&keccak);

    rnd_inv_matrix(A, N, N);
    rnd_inv_matrix(B, N, N);
    rnd_inv_matrix(C, N, N);
    TT_NNN(C0p, pk->C0, A, B, C);
    tensor_build_bca(C0p_bca, C0p, N);
    tensor_build_acb(C0p_acb, C0p, N);
    pmod_mat_inv(A_inv, A, N, N);

    for (int i = 0; i < MINI_MEDS_T; i++) {
        const GFq_t *u_i = points + (size_t)i * N;

        pmod_mat_vec_mul(u, A_inv, N, u_i);
        if (!algo3_first_part(right_kernel_corank1_ct_fixed_piv, C0p, C0p_bca,
                              C0p_acb, N, MM, u, LU, LV, LW))
            return 0;
        TT_MMM(tildeC, C0p, LU, LV, LW);
        if (!compute_fgh_from_tildeC(tildeC, MM, f, g, h))
            return 0;
        tensor_apply_diag_scalings(Cp, tildeC, MM, f, g, h);

        serialize_tensor_u16le(inbuf, Cp, MM);
        shake256_absorb(&keccak, inbuf, sizeof(inbuf));
    }

    shake256_absorb(&keccak, msg, msglen);
    shake256_finalize(&keccak);
    shake256_squeeze(digest, sizeof(digest), &keccak);
    pack_first_t_bits(sig->h_packed, digest, MINI_MEDS_T);

    for (int i = 0; i < MINI_MEDS_T; i++) {
        const GFq_t *u_i = points + (size_t)i * N;
        GFq_t *mu_i = sig->mu + (size_t)i * N;

        if (get_h_bit(sig->h_packed, i) == 0)
            memcpy(mu_i, u_i, N * sizeof(GFq_t));
        else
            pmod_mat_vec_mul(mu_i, sk->A1_inv, N, u_i);
    }
    return 1;
}

static int run_sign(void)
{
    /* Alg 11 with fixed points.

       in:  T0 (N^3), T1 (N^3), A1^-1 (N*N, row-major), msg (MSG_LEN bytes),
            u_0 .. u_{t-1} (t*N)
       out: params (with t) | sign_ok | h (t bits, one int each) | mu (t*N) */
    static public_key_t pk;
    static secret_key_t sk;
    static signature_t sig;
    static GFq_t points[MINI_MEDS_T * N];
    uint8_t msg[MSG_LEN];
    unsigned char entropy[48];

    if (!read_public_key(&pk) || !read_vec(sk.A1_inv, (size_t)N * N)
        || !read_bytes(msg, MSG_LEN) || !read_vec(points, (size_t)MINI_MEDS_T * N))
        return 1;

    for (int i = 0; i < 48; i++)
        entropy[i] = (unsigned char)i;
    randombytes_init(entropy, sizeof(entropy));

    print_params(1);
    int ok = sign_with_points(&sig, &sk, &pk, msg, MSG_LEN, points);
    printf("sign_ok %d\n", ok);
    if (!ok)
        return 0;

    printf("h");
    for (int i = 0; i < MINI_MEDS_T; i++)
        printf(" %d", get_h_bit(sig.h_packed, i));
    printf("\n");
    print_vec("mu", sig.mu, (size_t)MINI_MEDS_T * N);
    return 0;
}

static int run_verify(void)
{
    /* Alg 12 via verify_pk.

       in:  T0 (N^3), T1 (N^3), msg (MSG_LEN bytes), h (t bits, one int each),
            mu (t*N)
       out: params (with t) | verify_ok */
    static public_key_t pk;
    static signature_t sig;
    uint8_t msg[MSG_LEN];

    if (!read_public_key(&pk) || !read_bytes(msg, MSG_LEN)
        || !read_h_bits(sig.h_packed) || !read_vec(sig.mu, (size_t)MINI_MEDS_T * N))
        return 1;

    print_params(1);
    printf("verify_ok %d\n", verify_pk(&pk, msg, MSG_LEN, &sig));
    return 0;
}

int main(int argc, char **argv)
{
    /* Usage (build with `make BIN=cross_test LEVEL=1`; the level must match
       --level of cross_check.py):

       cross_test walk [fast|fixed_piv] < in_walk.txt   > out_walk.txt
       cross_test scale                 < in_scale.txt  > out_scale.txt
       cross_test sign                  < in_sign.txt   > out_sign.txt
       cross_test verify                < in_verify.txt > out_verify.txt */
    if (argc < 2) {
        fprintf(stderr, "usage: %s walk [fast|fixed_piv] | scale | sign | verify\n",
                argv[0]);
        return 2;
    }

    if (strcmp(argv[1], "scale") == 0)
        return run_scale();
    if (strcmp(argv[1], "sign") == 0)
        return run_sign();
    if (strcmp(argv[1], "verify") == 0)
        return run_verify();

    if (strcmp(argv[1], "walk") == 0) {
        const char *kernel = argc > 2 ? argv[2] : "fast";
        if (strcmp(kernel, "fast") == 0)
            return run_walk(right_kernel_corank1_fast);
        if (strcmp(kernel, "fixed_piv") == 0)
            return run_walk(right_kernel_corank1_ct_fixed_piv);
        fprintf(stderr, "unknown kernel '%s'\n", kernel);
        return 2;
    }

    fprintf(stderr, "unknown mode '%s'\n", argv[1]);
    return 2;
}
