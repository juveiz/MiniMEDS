#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include "rng.h"
#include "fips202.h"

#include "config.h"
#include "util.h"
#include "corankone.h"

#include "GFq.h"
#include "matrixmod.h"

#include "key_gen.h"
#include "algo3.h"

void A_from_u(const pmod_mat_t *u, pmod_mat_t *A, const pmod_mat_t *basis, int n)
{
    pmod_mat_zero(A, n, n);
    for(int i=0;i<n;i++){
        if(u[i]!=0) pmod_mat_scale_add(A, &basis[i*n*n], u[i], n);
    }
}

int mat_rank(const pmod_mat_t *A, int n)
{
    pmod_mat_t B[n*n];
    pmod_mat_copy(B, A, n, n);

    int rank = 0;
    int row = 0;

    for (int col = 0; col < n && row < n; col++) {
        int pivot = -1;
        for (int r = row; r < n; r++) {
            if (B[r*n + col] != 0) {
                pivot = r;
                break;

            }
        }
        if (pivot < 0)
            continue;

        /* Swap rows row and pivot */
        if (pivot != row) {
            for (int c = 0; c < n; c++) {
                GFq_t tmp = B[row*n + c];
                B[row*n + c] = B[pivot * n + c];
                B[pivot * n + c] = tmp;
            }
        }

        /* Normalize pivot row */
        GFq_t inv = GFq_inv(B[row*n+col]);
        for (int c = col; c < n; c++)
            B[row*n+c] = GFq_mul(B[row*n+c], inv);

        /* Eliminate downward */
        for (int r = row + 1; r < n; r++) {
            GFq_t factor = B[r*n+col];
            if (factor != 0) {
                for (int c = col; c < n; c++)
                    B[r*n+c] = GFq_sub(B[r*n+c], GFq_mul(factor, B[row*n+c]));
            }
        }

        row++;
        rank++;
    }

    return rank;
}

static int cmp_double(const void *a, const void *b){
    double x=*(const double*)a, y=*(const double*)b;
    return (x<y)?-1:(x>y);
}

int main(void)
{
    unsigned char entropy[48] = {0};

    randombytes_init(entropy, sizeof(entropy));

    /* =====================
       Parameters
       ===================== */
    const int NUM_RUNS = 1001;
    const int WARMUP   = 10;
    const int TRIALS   = 128;   /* FLV internal trials */

    printf("Algorithm-3 benchmark (FLV -> algo3_first_part)\n");
#ifdef USE_FORWARD_DIFF_SCAN
    printf("  scan = forward-diff\n");
#else
    printf("  scan = horner\n");
#endif
    printf("  N=%d, MINI_MEDS_P=%d, TRIALS=%d\n\n", N, MINI_MEDS_P, TRIALS);

    /* =====================
       Storage
       ===================== */
    double t_flv[NUM_RUNS];
    double t_algo3[NUM_RUNS];
    double t_total[NUM_RUNS];

    pmod_mat_t M[N*N*N];

    GFq_t u1[N];

    GFq_t LU[N*N];
    GFq_t LV[N*N];
    GFq_t LW[N*N];

    /* =====================
        Warm-up (not timed)
        ===================== */
    for (int w = 0; w < WARMUP; w++) {
        make_normalized_tensor(M, N);

        timing_acc_t acc = (timing_acc_t){0};
        flv_sampler_ct(M, u1, TRIALS, &acc, N);

        pmod_mat_t A[N * N];
        A_from_u(u1, A, M, N);
        int r = mat_rank(A, N);
        printf("rank(A(u)) = %d (expected %d)\n", r, N - 1);

        (void)algo3_first_part(M, N, u1, LU, LV, LW);
    }

    /* =====================
       Benchmark
       ===================== */
    int ok_cnt = 0;
    int fail_cnt = 0;

    for (int run = 0; run < NUM_RUNS; run++) {
        make_normalized_tensor(M, N);

        timing_acc_t acc = (timing_acc_t){0};

        double t0 = now_sec();

        /* FLV sampler */
        double t_flv0 = now_sec();
        flv_sampler_ct(M, u1, TRIALS, &acc, N);
        double t_flv1 = now_sec();

        /* Algorithm 3 */
        double t_a0 = now_sec();
        int ok = algo3_first_part(M, N, u1, LU, LV, LW);
        double t_a1 = now_sec();

        double t1 = now_sec();

        t_total[run] = t1 - t0;
        t_flv[run]   = t_flv1 - t_flv0;
        t_algo3[run] = t_a1 - t_a0;

        if (ok) ok_cnt++;
        else    fail_cnt++;
    }

    /* =====================
       Sort copies
       ===================== */
    double tot[NUM_RUNS], flv[NUM_RUNS], a3[NUM_RUNS];
    memcpy(tot, t_total, sizeof(tot));
    memcpy(flv, t_flv,   sizeof(flv));
    memcpy(a3,  t_algo3, sizeof(a3));

    qsort(tot, NUM_RUNS, sizeof(double), cmp_double);
    qsort(flv, NUM_RUNS, sizeof(double), cmp_double);
    qsort(a3,  NUM_RUNS, sizeof(double), cmp_double);

    int q1 = NUM_RUNS / 4;
    int q2 = NUM_RUNS / 2;
    int q3 = (3 * NUM_RUNS) / 4;

    /* =====================
       Report
       ===================== */
    printf("Success rate:\n");
    printf("  ok   = %d / %d\n", ok_cnt, NUM_RUNS);
    printf("  fail = %d / %d\n\n", fail_cnt, NUM_RUNS);

    printf("Total time (FLV + algo3) (s):\n");
    printf("  median = %.6f\n", tot[q2]);
    printf("  Q1     = %.6f\n", tot[q1]);
    printf("  Q3     = %.6f\n\n", tot[q3]);

    printf("FLV time only (s):\n");
    printf("  median = %.6f\n", flv[q2]);
    printf("  Q1     = %.6f\n", flv[q1]);
    printf("  Q3     = %.6f\n\n", flv[q3]);

    printf("algo3_first_part time only (s):\n");
    printf("  median = %.6f\n", a3[q2]);
    printf("  Q1     = %.6f\n", a3[q1]);
    printf("  Q3     = %.6f\n\n", a3[q3]);

    /* Optional: show typical fraction */
    printf("Median fractions:\n");
    printf("  FLV / total   = %.2f %%\n", 100.0 * (flv[q2] / tot[q2]));
    printf("  algo3 / total = %.2f %%\n", 100.0 * (a3[q2]  / tot[q2]));

    return 0;
}

