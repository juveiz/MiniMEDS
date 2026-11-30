/**
 * cross_test.c -- C side of scripts/cross_check.py (miniMEDS-Sage).
 *
 * Usage:
 *     cross_test walk  [fast|fixed_piv] < in_walk.txt  > out_walk.txt
 *     cross_test scale                  < in_scale.txt > out_scale.txt
 *
 * Build (the level must match --level of cross_check.py):
 *     make BIN=cross_test LEVEL=1
 *
 * Input (whitespace separated integers in [0, q)):
 *     walk : T[a][b][c] (N^3 values, abc order), then u (N values)
 *     scale: R[a][b][c] (MM^3 values, abc order)
 *
 * Output (one "key v1 v2 ..." line per item):
 *     params   q N MM
 *     walk_ok  0|1
 *     LU LV LW N*MM values each, column by column (column j = entries
 *              j*N .. j*N+N-1)                                  [walk, ok]
 *     scale_ok 0|1
 *     f g h    MM values each                                   [scale ok]
 *     CF       MM^3 values, abc order: (diag f, diag g, diag h) * R
 *
 * walk mode  = Corank1Walk(T, u, l) -> R = (LU,LV,LW) *_{n->l} T -> Scale(R),
 *              exactly the sequence of verify_pk()/sign_sk().
 * scale mode = Scale(R) on the given R.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "config.h"
#include "GFq.h"
#include "matrixmod.h"
#include "contract.h"
#include "kernel.h"
#include "algo3.h"

static void print_vec(const char *key, const GFq_t *v, size_t len)
{
    printf("%s", key);
    for (size_t i = 0; i < len; i++)
        printf(" %u", (unsigned)v[i]);
    printf("\n");
}

static int read_vec(GFq_t *v, size_t len)
{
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

/* Scale(R) and, on success, prints f, g, h and the canonical tensor CF. */
static void scale_and_print(const pmod_mat_t *R)
{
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
    static pmod_mat_t C[N * N * N], Cbca[N * N * N], Cacb[N * N * N];
    static pmod_mat_t R[MM * MM * MM];
    static pmod_mat_t LU[N * N], LV[N * N], LW[N * N];
    GFq_t u[N];

    if (!read_vec(C, (size_t)N * N * N) || !read_vec(u, N))
        return 1;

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
    static pmod_mat_t R[MM * MM * MM];

    if (!read_vec(R, (size_t)MM * MM * MM))
        return 1;

    scale_and_print(R);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s walk [fast|fixed_piv] | scale\n", argv[0]);
        return 2;
    }

    printf("params %d %d %d\n", MINI_MEDS_P, N, MM);

    if (strcmp(argv[1], "scale") == 0)
        return run_scale();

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
