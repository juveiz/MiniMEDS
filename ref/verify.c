#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#include "fips202.h"

#include "config.h"
#include "GFq.h"
#include "matrixmod.h"
#include "contract.h"

#include "kernel.h"
#include "algo3.h"

#include "key_gen.h"
#include "sign.h"
#include "verify.h"

int verify_pk(const public_key_t *pk,
              const uint8_t *msg, size_t msglen,
              const signature_t *sig)
{
    assert(pk && sig && sig->h_packed && sig->mu);

    int n = N;
    int m = MM;

    GFq_t LU[N*N];
    GFq_t LV[N*N];
    GFq_t LW[N*N];
    pmod_mat_t tildeC[N*N*N];
    pmod_mat_t Cp[N*N*N];
    GFq_t f[N];
    GFq_t g[N];
    GFq_t h[N];

    keccak_state keccak;
    shake256_init(&keccak);

    pmod_mat_t C0_bca[N*N*N];
    pmod_mat_t C0_acb[N*N*N];

    tensor_build_bca(C0_bca, pk->C0, n);
    tensor_build_acb(C0_acb, pk->C0, n);

    pmod_mat_t C1_bca[N*N*N];
    pmod_mat_t C1_acb[N*N*N];

    tensor_build_bca(C1_bca, pk->C1_tensor, n);
    tensor_build_acb(C1_acb, pk->C1_tensor, n);


    /* 2) For all i: rebuild Ĉ_i from (C_{h_i}, mu_i) */
    for (int i = 0; i < MINI_MEDS_T; i++)
    {
        int hi = get_h_bit(sig->h_packed, i);

        const pmod_mat_t *C_hi = hi ? pk->C1_tensor : pk->C0;
        const pmod_mat_t *C_hi_bca = hi ? C1_bca : C0_bca;
        const pmod_mat_t *C_hi_acb = hi ? C1_acb : C0_acb;


        const GFq_t *mu_i = sig->mu + (size_t)i * (size_t)n;

        /* 2a) algo 4.3.1 phase 1 */
        if (!algo3_first_part(right_kernel_corank1_fast, C_hi, C_hi_bca, C_hi_acb, n, m, mu_i, LU, LV, LW)) return 0;

        /* 2b) scaling matrices from Eq 4.11-4.13 */
        TT_MMM(tildeC, C_hi, LU, LV, LW);
        if (!compute_fgh_from_tildeC(tildeC, m, f, g, h)) return 0;

        /* 2c) Ĉ_i = T^T(C_hi, LU F, LV G, LW H)
              In our decomposition: Cp = tildeC(Fx,Gy,Hz). */
        tensor_apply_diag_scalings(Cp, tildeC, m, f, g, h);

        /* 3) h' = hash(Ĉ0..Ĉ_{t-1}, msg) */
        uint8_t inbuf[MM*MM*MM*sizeof(GFq_t)];

        serialize_tensor_u16le(inbuf, Cp, m);
        shake256_absorb(&keccak, inbuf, sizeof(inbuf));
    }

    uint8_t digest[32];

    /* 3) h' = hash(Ĉ0..Ĉ_{t-1}, msg) cont. */
    shake256_absorb(&keccak, msg, msglen);
    shake256_finalize(&keccak);
    shake256_squeeze(digest, sizeof(digest), &keccak);

    /* parse first t bits into packed buffer and compare */
    uint8_t *hp = (uint8_t*)malloc((size_t)((MINI_MEDS_T + 7) / 8));
    if (!hp) return 0;

    pack_first_t_bits(hp, digest, MINI_MEDS_T);

    print_h_bits("verify h(sig)", sig->h_packed, MINI_MEDS_T);
    print_h_bits("verify h(recomputed)", hp, MINI_MEDS_T);


    int ok = 1;
    for (int i = 0; i < (MINI_MEDS_T + 7) / 8; i++) {
        if (hp[i] != sig->h_packed[i]) { ok = 0; break; }
    }

    return ok ? 1 : 0;
}

