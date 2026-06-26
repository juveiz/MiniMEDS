#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#include "rng.h"
#include "fips202.h"

#include "config.h"
#include "util.h"
#include "GFq.h"
#include "corankone.h"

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
    const int TRIALS  = 128;   /* FLV internal trials */

    printf("FLV-only benchmark\n");
#ifdef USE_FORWARD_DIFF_SCAN
    printf("  scan = forward-diff\n");
#else
    printf("  scan = horner\n");
#endif
    printf("  N=%d, MINI_MEDS_P=%d, TRIALS=%d\n\n", N, MINI_MEDS_P, TRIALS);

    /* =====================
       Storage
       ===================== */
    double t_total[NUM_RUNS];
    double t_scan[NUM_RUNS];
    double t_frac[NUM_RUNS];

    pmod_mat_t M[N*N*N];
    GFq_t u[N];


    uint32_t seed = 0xC0FFEE;

    keccak_state shake;

    shake256_absorb_once(&shake, (uint8_t*)&seed, sizeof(seed));


    /* =====================
        Warm-up (not timed)
        ===================== */
    for (unsigned int w = 0; w < WARMUP; w++) {
        srand(0xBEEF + w);
        /* enforce identity slice */
        {
            pmod_mat_t *mat_first = M;
            for (int r = 0; r < N; r++)
                for (int c = 0; c < N; c++)
                    pmod_mat_set_entry(mat_first, N, N, r, c, (r == c));
        }
        for (int i = 1; i < N; i++) {
            pmod_mat_t *mat_i = M + i*N*N;
            for (int r = 0; r < N; r++)
                for (int c = 0; c < N; c++)
                    pmod_mat_set_entry(mat_i, N, N, r, c, (GFq_t)(rand() % MINI_MEDS_P));
        }

        timing_acc_t acc = {0};
        flv_sampler_ct(M, u, TRIALS, &acc, N);

        pmod_mat_t A[N * N];
        A_from_u(u, A, M, N);
        int r = mat_rank(A, N);
        printf("rank(A(u)) = %d (expected %d)\n", r, N - 1);
    }

    /* =====================
       Benchmark
       ===================== */
    for (int run = 0; run < NUM_RUNS; run++) {

        /* deterministic per-run basis */
        seed = 0xC0FFEE ^ (uint32_t)run * 0x9e3779b9u;

        shake256_absorb_once(&shake, (uint8_t*)&seed, sizeof(seed));

        /* enforce identity slice */
        {
            pmod_mat_t *mat_first = M;
            for (int r = 0; r < N; r++)
                for (int c = 0; c < N; c++)
                    pmod_mat_set_entry(mat_first, N, N, r, c, (r == c));
        }
        for (int i = 1; i < N; i++) {
            pmod_mat_t *mat_i = M + i*N*N;
            for (int r = 0; r < N; r++)
                for (int c = 0; c < N; c++)
                    pmod_mat_set_entry(mat_i, N, N, r, c, rnd_GF(&shake));
        }

        timing_acc_t acc = {0};



        double t0 = now_sec();
        flv_sampler_ct(M, u, TRIALS, &acc, N);
        double t1 = now_sec();

        t_total[run] = t1 - t0;
        t_scan[run]  = acc.scan_sec;
        t_frac[run]  = acc.scan_sec / t_total[run];
    }

    /* =====================
       Sort copies
       ===================== */
    double tot[NUM_RUNS], sc[NUM_RUNS], fr[NUM_RUNS];
    memcpy(tot, t_total, sizeof(tot));
    memcpy(sc,  t_scan,  sizeof(sc));
    memcpy(fr,  t_frac,  sizeof(fr));

    qsort(tot, NUM_RUNS, sizeof(double), cmp_double);
    qsort(sc,  NUM_RUNS, sizeof(double), cmp_double);
    qsort(fr,  NUM_RUNS, sizeof(double), cmp_double);

    int q1 = NUM_RUNS / 4;
    int q2 = NUM_RUNS / 2;
    int q3 = (3 * NUM_RUNS) / 4;

    /* =====================
       Report
       ===================== */
    printf("Total FLV time (s):\n");
    printf("  median = %.6f\n", tot[q2]);
    printf("  Q1     = %.6f\n", tot[q1]);
    printf("  Q3     = %.6f\n\n", tot[q3]);

    printf("Root-scan time (s):\n");
    printf("  median = %.6f\n", sc[q2]);
    printf("  Q1     = %.6f\n", sc[q1]);
    printf("  Q3     = %.6f\n\n", sc[q3]);

    printf("Root-scan fraction:\n");
    printf("  median = %.2f %%\n", 100.0 * fr[q2]);
    printf("  Q1     = %.2f %%\n", 100.0 * fr[q1]);
    printf("  Q3     = %.2f %%\n", 100.0 * fr[q3]);

    return 0;
}


