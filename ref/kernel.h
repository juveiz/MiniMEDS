#ifndef __KERNEL_H
#define __KERNEL_H

int right_kernel_corank1_ct_fixedN(GFq_t *A, GFq_t *x_out);
int right_kernel_corank1_fast(GFq_t *A_in, GFq_t *x_out);

int right_kernel_corank1_ct_fixed_piv(pmod_mat_t *M, GFq_t *x_out);

#endif

