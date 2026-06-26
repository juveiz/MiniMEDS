#ifndef __CONTRACT_H
#define __CONTRACT_H

void contract_mode1_u_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict u,
    pmod_mat_t *restrict out
);

void contract_mode2_v_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict v,
    pmod_mat_t *restrict out
);

void contract_mode3_w_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict w,
    pmod_mat_t *restrict out
);

void contract_mode1_u_bca_fast(
    const GFq_t *restrict Cbca,  /* [b,c,a] */
    int n,
    const GFq_t *restrict u,
    GFq_t *restrict out          /* out[c*n + b] */
);

void contract_mode2_v_acb_fast(
    const GFq_t *restrict Cacb,  /* [a,c,b] */
    int n,
    const GFq_t *restrict v,
    GFq_t *restrict out          /* out[a*n + c] */
);

void tensor_build_bca(GFq_t *restrict Cbca,
                             const GFq_t *restrict Cabc,
                             int n);

void tensor_build_acb(GFq_t *restrict Cacb,
                             const GFq_t *restrict Cabc,
                             int n);

void contract(int mode, const pmod_mat_t *C, int n, const GFq_t *w, pmod_mat_t *out);

#endif

