#ifndef __ALFO3_H
#define __ALFO3_H

/* Eq (4.11)-(4.13) scaling with h1=1, g2=1 (same as Sign) */
int compute_fgh_from_tildeC(const pmod_mat_t *tildeC, int n,
                                        GFq_t *f, GFq_t *g, GFq_t *h);


/* Algorithm 4.3.1 phase-1 (your algo3_first_part) */
int algo3_first_part(
    int (*right_kernel)(GFq_t *, GFq_t*),
    const pmod_mat_t *C,
    const pmod_mat_t *C0p_bca,
    const pmod_mat_t *C0p_acb,
    int n, int m,
    const GFq_t *u1,          /* length n */
    GFq_t *LU, GFq_t *LV, GFq_t *LW  /* each n*n */
);

/*
 * Given \tilde C and diagonal f,g,h, compute C' where:
 *   C'[a,b,c] = \tildeC[a,b,c] * f[a] * g[b] * h[c]
 */
void tensor_apply_diag_scalings(
    pmod_mat_t *Cp,
    const pmod_mat_t *tildeC,
    int n,
    const GFq_t *f, const GFq_t *g, const GFq_t *h
);

#endif

