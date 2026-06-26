#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>

#include "GFq.h"
#include "matrixmod.h"
#include "kernel.h"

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

/* out[c,b] = sum_a u[a] * C[a,b,c]   with C[a,b,c] contiguous per a-slice */
void contract_mode1_u_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict u,
    pmod_mat_t *restrict out
)
{
  assert (n == N);
  for (int a = 0; a < N; a++) {
    GFq_t ua = u[a];
    //if (ua == 0) continue;              /* non-CT skip */

    const pmod_mat_t *Sa = C + (size_t)a * (size_t)N * (size_t)N; /* C[a,:,:] */

    /* Sa is laid out as Sa[b*n + c], but we want out[c*n + b].
       So we stream Sa in its natural order and update out transposed. */
    for (int b = 0; b < N; b++) {
      const pmod_mat_t *row = Sa + (size_t)b * (size_t)N; /* Sa[b,0..n-1] */
      for (int c = 0; c < N; c++) {
        uint64_t add = ua * row[c];
        out[(size_t)c * (size_t)N + (size_t)b] = (GFq_t)
          ((out[(size_t)c * (size_t)N + (size_t)b] + add) % MINI_MEDS_P);
      }
    }
  }
}

void contract_mode2_v_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict v,
    pmod_mat_t *restrict out
)
{
  assert (n == N);

  for (int a = 0; a < N; a++) {
    const pmod_mat_t *Sa = C + (size_t)a*(size_t)N*(size_t)N; /* C[a,:,:] */

    for (int b = 0; b < N; b++) {
      GFq_t vb = v[b];
      //if (vb == 0) continue; /* non-CT skip */

      const pmod_mat_t *row = Sa + (size_t)b*(size_t)N; /* C[a,b,0..] */

      /* out[a,c] += vb * row[c] */
      pmod_mat_t *out_row = out + (size_t)a*(size_t)N;
      for (int c = 0; c < N; c++) {
        uint64_t add = vb * row[c];
        out_row[c] = (GFq_t)((out_row[c] + add) % MINI_MEDS_P);
      }
    }
  }
}

void contract_mode3_w_fast(
    const pmod_mat_t *restrict C,
    int n,
    const GFq_t *restrict w,
    pmod_mat_t *restrict out
){
    for (int a = 0; a < N; a++) {
        const pmod_mat_t *Sa = C + (size_t)a*(size_t)N*(size_t)N; /* C[a,:,:] */

        for (int b = 0; b < n; b++) {
            const pmod_mat_t *row = Sa + (size_t)b*(size_t)N; /* C[a,b,0..] */

            uint64_t acc = 0;
            for (int c = 0; c < N; c++) {
                GFq_t wc = w[c];
                //if (wc == 0) continue; /* non-CT skip (only if allowed!) */
                acc = acc + (wc * row[c]);
            }

            out[(size_t)b*(size_t)N + (size_t)a] = (GFq_t)(acc % MINI_MEDS_P); /* out[b,a] */
        }
    }
}

void contract_mode1_u_bca_fast(
    const GFq_t *restrict Cbca,  /* [b,c,a] */
    int n,
    const GFq_t *restrict u,
    GFq_t *restrict out          /* out[c*n + b] */
){
    for (int b = 0; b < n; b++) {
        for (int c = 0; c < n; c++) {
            const GFq_t *restrict vec = &Cbca[((size_t)b*(size_t)n + (size_t)c)*(size_t)n]; /* a-run */
            uint64_t acc = 0;
            for (int a = 0; a < n; a++) {
                acc += u[a] * vec[a];
            }
            out[(size_t)c*(size_t)n + (size_t)b] = (GFq_t)(acc % MINI_MEDS_P);
        }
    }
}

void contract_mode2_v_acb_fast(
    const GFq_t *restrict Cacb,  /* [a,c,b] */
    int n,
    const GFq_t *restrict v,
    GFq_t *restrict out          /* out[a*n + c] */
){
    for (int a = 0; a < n; a++) {
        for (int c = 0; c < n; c++) {
            const GFq_t *restrict vec = &Cacb[((size_t)a*(size_t)n + (size_t)c)*(size_t)n]; /* b-run */
            uint64_t acc = 0;
            for (int b = 0; b < n; b++) {
                acc += v[b] * vec[b];
            }
            out[(size_t)a*(size_t)n + (size_t)c] = (GFq_t)(acc % MINI_MEDS_P);
        }
    }
}


void contract(int mode, const pmod_mat_t *C, int n, const GFq_t *w, pmod_mat_t *out)
{
  switch (mode)
  {
    case 1: contract_mode1_u_fast(C, n, w, out); break;
    case 2: contract_mode2_v_fast(C, n, w, out); break;
    case 3: contract_mode3_w_fast(C, n, w, out); break;
  }
}


static inline GFq_t ten_get_abc(const GFq_t *C, int n, int a, int b, int c) {
    return C[((size_t)a*(size_t)n + (size_t)b)*(size_t)n + (size_t)c];
}
static inline void ten_set_bca(GFq_t *T, int n, int b, int c, int a, GFq_t v) {
    T[((size_t)b*(size_t)n + (size_t)c)*(size_t)n + (size_t)a] = v;
}
static inline void ten_set_acb(GFq_t *T, int n, int a, int c, int b, GFq_t v) {
    T[((size_t)a*(size_t)n + (size_t)c)*(size_t)n + (size_t)b] = v;
}

/* Build Cbca[b,c,a] from Cabc[a,b,c] */
void tensor_build_bca(GFq_t *restrict Cbca,
                             const GFq_t *restrict Cabc,
                             int n)
{
    for (int a = 0; a < n; a++) {
        for (int b = 0; b < n; b++) {
            const GFq_t *row = Cabc + ((size_t)a*(size_t)n + (size_t)b)*(size_t)n; /* c-run */
            for (int c = 0; c < n; c++) {
                ten_set_bca(Cbca, n, b, c, a, row[c]);
            }
        }
    }
}

/* Build Cacb[a,c,b] from Cabc[a,b,c] */
void tensor_build_acb(GFq_t *restrict Cacb,
                             const GFq_t *restrict Cabc,
                             int n)
{
    for (int a = 0; a < n; a++) {
        for (int b = 0; b < n; b++) {
            const GFq_t *row = Cabc + ((size_t)a*(size_t)n + (size_t)b)*(size_t)n; /* c-run */
            for (int c = 0; c < n; c++) {
                ten_set_acb(Cacb, n, a, c, b, row[c]);
            }
        }
    }
}



