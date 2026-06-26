#include <stdio.h>
#include <string.h>

#include"matrixmod.h"
#include "GFq.h"

void pmod_mat_print(pmod_mat_t *M, int M_r, int M_c)
{
  pmod_mat_fprint(stdout, M, M_r, M_c);
}

void pmod_mat_fprint(FILE *stream, pmod_mat_t *M, int M_r, int M_c)
{
  for (int r = 0; r < M_r; r++)
  {
    fprintf(stream, "[");
    for (int c = 0; c < M_c-1; c++)
      fprintf(stream, "%4i ", pmod_mat_entry(M, M_r, M_c, r, c));
    fprintf(stream, "%4i", pmod_mat_entry(M, M_r, M_c, r, M_c-1));
    fprintf(stream, "]\n");
  }
}

void pmod_mat_zero(pmod_mat_t *A, int r, int c)
{
  memset(A,0,sizeof(pmod_mat_t)*(size_t)(r*c));
}

void pmod_mat_copy(pmod_mat_t *Dst, const pmod_mat_t *Src, int r, int c)
{
  memcpy(Dst,Src,sizeof(pmod_mat_t)*(size_t)(r*c));
}

void pmod_mat_mul(pmod_mat_t *restrict C, int C_r, int C_c, const pmod_mat_t *restrict A, int A_r, int A_c, const pmod_mat_t *restrict B, int B_r, int B_c)
{
  GFq_t tmp[C_r*C_c];

  for (int c = 0; c < C_c; c++)
    for (int r = 0; r < C_r; r++)
    {
      uint64_t val = 0;

      for (int i = 0; i < A_r; i++)
        val = (val + (uint64_t)pmod_mat_entry(A, A_r, A_c, r, i) * (uint64_t)pmod_mat_entry(B, B_r, B_c, i, c));

      tmp[r*C_c + c] = (GFq_t)(val % MINI_MEDS_P);
    }

  //  for (int c = 0; c < C_c; c++)
  //    for (int r = 0; r < C_r; r++)
  //      pmod_mat_set_entry(C, C_r, C_c, r, c, tmp[r*C_c + c]);

  pmod_mat_copy(C, tmp, C_r, C_c);
}

void pmod_mat_vec_mul(GFq_t *y, const pmod_mat_t *A, int n, const GFq_t *x)
{
    for (int r = 0; r < n; r++) {
        GFq_t acc = 0;
        for (int c = 0; c < n; c++) {
            GFq_t a_rc = pmod_mat_entry(A, n, n, r, c);
            acc = GFq_add(acc, GFq_mul(a_rc, x[c]));
        }
        y[r] = acc;
    }
}

void pmod_mat_scale_add(pmod_mat_t *A, const pmod_mat_t *M, GFq_t scalar, int n)
{
  if(scalar==0) return;
  for(int i=0;i<n;i++)
    for(int j=0;j<n;j++)
    {
      pmod_mat_set_entry(A, n, n, i, j, GFq_add(pmod_mat_entry(A, n, n, i, j), GFq_mul(scalar, pmod_mat_entry(M, n, n, i, j))));
    }
}

GFq_t pmod_mat_trace(const pmod_mat_t *A, int n)
{
  GFq_t tr = 0;
  for(int i=0;i<n;i++) tr = GFq_add(tr, pmod_mat_entry(A, n, n, i, i));
  return tr;
}

/* CT masked swap of two rows */
static inline void ct_swap_rows_old(pmod_mat_t *A, int r1, int r2, int mask01, int n)
{
  int m = -mask01;
  for(int c=0;c<n;c++){
    GFq_t x = pmod_mat_entry(A, n, n, r1, c);
    GFq_t y = pmod_mat_entry(A, n, n, r2, c);
    pmod_mat_set_entry(A, n, n, r1, c, (GFq_t)((x & ~m) | (y & m)));
    pmod_mat_set_entry(A, n, n, r2, c, (GFq_t)((y & ~m) | (x & m)));
  }
}

int ppmod_mat_rank_ct_strict(pmod_mat_t *A_in, int n, int c)
{
  pmod_mat_t A[n*n];
  pmod_mat_copy(A, A_in, n, n);

  int rank = 0;
  int row  = 0;

  for(int col=0; col<n; col++){
    int row_ltn = (row < n);

    int found = 0;
    for(int r=row; r<n; r++){
      int nz = (pmod_mat_entry(A, n, n, r, col) != 0);
      int do_swap = nz & (1 - found) & row_ltn;
      ct_swap_rows_old(A, row, r, do_swap, n);
      found |= nz;
    }

    int use = found & row_ltn;

    GFq_t piv = row_ltn ? pmod_mat_entry(A, n, n, row, col) : 0;
    GFq_t eff = (piv != 0) ? piv : 1;
    GFq_t invp = GFq_inv(eff);

    for(int c=col; c<n; c++){
      GFq_t old = row_ltn ? pmod_mat_entry(A, n, n, row, c) : 0;
      GFq_t scaled = GFq_mul(old, invp);
      if(row_ltn) pmod_mat_set_entry(A, n, n, row, c, ct_sel_GFq(old, scaled, use));
    }

    for(int r=0; r<n; r++){
      GFq_t *A_r = &A[r*n];

      int active = use & (r != row);
      GFq_t factor = A_r[col];
      GFq_t efff = active ? (MINI_MEDS_P - factor) : 0;
      for(int c=col; c<n; c++){
        uint64_t sub = efff * pmod_mat_entry(A, n, n, row, c);
        A_r[c] = (GFq_t)((A_r[c] + sub) % MINI_MEDS_P);
      }
    }

    rank += use;
    row  += use;
  }
  return rank;
}



static inline void ct_swap_rows(pmod_mat_t *A, int r1, int r2, int mask01, int nr, int nc)
{
  int m = mask01;
  for(int c=0;c<nc;c++){
    GFq_t x = pmod_mat_entry(A, nr, nc, r1, c);
    GFq_t y = pmod_mat_entry(A, nr, nc, r2, c);
    pmod_mat_set_entry(A, nr, nc, r1, c, (GFq_t)((x & ~m) | (y & m)));
    pmod_mat_set_entry(A, nr, nc, r2, c, (GFq_t)((y & ~m) | (x & m)));
  }
}


static inline GFq_t gf_is_zero_mask(GFq_t x)
{
    uint32_t u = (uint32_t)x;
    return (GFq_t)-((((u | -u) >> 31) ^ 1));
}

static inline uint32_t ct_is_nonzero_u32(uint32_t x) {
    /* (x | -x) has MSB set iff x != 0 */
    return (uint32_t)((x | (0u - x)) >> 31);
}

static inline uint32_t ct_is_nonzero_gf(GFq_t a) {
    return ct_is_nonzero_u32((uint32_t)a);
}


int pmod_mat_rank_ct_strict(pmod_mat_t *M, int M_r, int M_c)
{
  int rank = M_c;

  for (int r = 0; r < M_c; r++)
  {
    // swap
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      uint64_t Mrr = pmod_mat_entry(M, M_r, M_c, r, r);

      //GFq_t mask = ct_is_nonzero_gf(Mrr);
      GFq_t mask = gf_is_zero_mask(Mrr);

      ct_swap_rows(M, r, r2, mask, M_r, M_c);
    }

//    GFq_t *M_row = &M[r*M_c];
//
//    // swap
//    for (int r2 = r+1; r2 < M_r; r2++)
//    {
//      GFq_t Mrr = pmod_mat_entry(M, M_r, M_c, r, r);
//
//      GFq_t noswap = ct_is_nonzero_gf(Mrr);
//
//      GFq_t *M_row2 = &M[r2*M_c];
//
//      for (int c = r; c < M_c; c++)
//      {
//        //uint64_t val = M_row2[c]; //pmod_mat_entry(M, M_r, M_c, r2, c);
//        uint64_t val = pmod_mat_entry(M, M_r, M_c, r2, c);
//
//        uint64_t Mrc = pmod_mat_entry(M, M_r, M_c, r, c);
//        //uint64_t Mrc = M_row[c];
//
//        pmod_mat_set_entry(M, M_r, M_c, r,  c, (GFq_t)((Mrc * (noswap) + val * (1-noswap))));
//        pmod_mat_set_entry(M, M_r, M_c, r2, c, (GFq_t)((Mrc * (1-noswap) + val * (noswap))));
//        //M_row[c] = (GFq_t)((Mrc * (noswap) + val * (1-noswap)));
//        //M_row2[c] = (GFq_t)((Mrc * (1-noswap) + val * (noswap)));
//      }
//    }


//    GFq_t *M_row = &M[r*M_r];
//
//    // swap
//    for (int r2 = r+1; r2 < M_r; r2++)
//    {
//      GFq_t Mrr = pmod_mat_entry(M, M_r, M_c, r, r);
//
//      for (int c = r; c < M_c; c++)
//      {
//        uint64_t val = pmod_mat_entry(M, M_r, M_c, r2, c);
//
//        //uint64_t Mrc = pmod_mat_entry(M, M_r, M_c, r, c);
//        uint64_t Mrc = M_row[c];
//
//        //pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)((Mrc + val * (1-ct_is_nonzero_gf(Mrr))) % MINI_MEDS_P));
//        M_row[c] = (GFq_t)((Mrc * ct_is_nonzero_gf(Mrr) + val * (1-ct_is_nonzero_gf(Mrr))));
//      }
//    }


    {
      uint64_t val = pmod_mat_entry(M, M_r, M_c, r, r);

      rank -= gf_is_zero(val);

      val = GFq_inv((GFq_t)val);

      // normalize
      for (int c = r; c < M_c; c++)
      {
        uint64_t tmp = ((uint64_t)pmod_mat_entry(M, M_r, M_c, r, c) * val) % MINI_MEDS_P;
        pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)tmp);
      }
    }

    // eliminate
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      uint64_t factor = pmod_mat_entry(M, M_r, M_c, r2, r);

      for (int c = r; c < M_c; c++)
      {
        uint64_t tmp0 = pmod_mat_entry(M, M_r, M_c, r, c);
        int64_t tmp1 = pmod_mat_entry(M, M_r, M_c, r2, c);

        int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

        val = tmp1 - val;

        val += MINI_MEDS_P * (val < 0);

        pmod_mat_set_entry(M, M_r, M_c,  r2, c, (GFq_t)val);
      }
    }
  }

  return rank;
}

int pmod_mat_syst_ct(pmod_mat_t *M, int M_r, int M_c)
{
  for (int r = 0; r < M_r; r++)
  {
    // swap
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      uint64_t Mrr = pmod_mat_entry(M, M_r, M_c, r, r);

      for (int c = r; c < M_c; c++)
      {
        uint64_t val = pmod_mat_entry(M, M_r, M_c, r2, c);

        uint64_t Mrc = pmod_mat_entry(M, M_r, M_c, r, c);

        pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)((Mrc + val * (Mrr == 0)) % MINI_MEDS_P));
      }
    }

    {
      uint64_t val = pmod_mat_entry(M, M_r, M_c, r, r);

      if (val == 0)
        return -1;

      val = GFq_inv((GFq_t)val);

      // normalize
      for (int c = r; c < M_c; c++)
      {
        uint64_t tmp = ((uint64_t)pmod_mat_entry(M, M_r, M_c, r, c) * val) % MINI_MEDS_P;
        pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)tmp);
      }
    }

    // eliminate
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      uint64_t factor = pmod_mat_entry(M, M_r, M_c, r2, r);

      for (int c = r; c < M_c; c++)
      {
        uint64_t tmp0 = pmod_mat_entry(M, M_r, M_c, r, c);
        int64_t tmp1 = pmod_mat_entry(M, M_r, M_c, r2, c);

        int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

        val = tmp1 - val;

        val += MINI_MEDS_P * (val < 0);

        pmod_mat_set_entry(M, M_r, M_c,  r2, c, (GFq_t)val);
      }
    }
  }

  // back substitution
  for (int r = M_r - 1; r >= 0; r--)
    for (int r2 = 0; r2 < r; r2++)
    {
      uint64_t factor = pmod_mat_entry(M, M_r, M_c, r2, r);

      uint64_t tmp0 = pmod_mat_entry(M, M_r, M_c, r, r);
      int64_t tmp1 = pmod_mat_entry(M, M_r, M_c, r2, r);

      int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

      val = tmp1 - val;

      val += MINI_MEDS_P * (val < 0);

      pmod_mat_set_entry(M, M_r, M_c,  r2, r, (GFq_t)val);

      for (int c = M_r; c < M_c; c++)
      {
        tmp0 = pmod_mat_entry(M, M_r, M_c, r, c);
        tmp1 = pmod_mat_entry(M, M_r, M_c, r2, c);

        val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

        val = tmp1 - val;

        val += MINI_MEDS_P * (val < 0);

        pmod_mat_set_entry(M, M_r, M_c,  r2, c, (GFq_t)val);
      }
    }

  return 0;
}

int pmod_mat_inv(pmod_mat_t *B, const pmod_mat_t *A, int A_r, int A_c)
{
  pmod_mat_t M[A_r * A_c*2];

  for (int r = 0; r < A_r; r++)
  {
    memcpy(&M[r * A_c*2], &A[r * A_c], (size_t)A_c * sizeof(GFq_t));

    for (int c = 0; c < A_c; c++)
      pmod_mat_set_entry(M, A_r, A_c*2, r, A_c + c, r==c ? 1 : 0);
  }

  int ret = pmod_mat_syst_ct(M, A_r, A_c*2);

  if ((ret == 0) && B)
    for (int r = 0; r < A_r; r++)
      memcpy(&B[r * A_c], &M[r * A_c*2 + A_c], (size_t)A_c * sizeof(GFq_t));

  return ret;
}


static inline GFq_t ten_get(const GFq_t *T, int n, int a, int b, int c) {
    return T[((size_t)a*(size_t)n + (size_t)b)*(size_t)n + (size_t)c];
}

static inline void ten_set(GFq_t *T, int n, int a, int b, int c, GFq_t v) {
    T[((size_t)a*(size_t)n + (size_t)b)*(size_t)n + (size_t)c] = v;
}

/* Fast CT TT: D = TT(Cten, A, B, Cmat)
 * D[i,j,k] = sum_{a,b,c} A[a,i] * B[b,j] * Cmat[c,k] * Cten[a,b,c]
 */
void TT_NNN(GFq_t * restrict Dm,
            const GFq_t * restrict Cten,
            const GFq_t * restrict A,
            const GFq_t * restrict B,
            const GFq_t * restrict Cmat
    )
{
    static const int n = N;
   
    GFq_t T1[n*n*n];
    GFq_t T2[n*n*n];

    /* ---- Step 1: T1[a,b,k] = sum_c Cten[a,b,c] * Cmat[c,k] ---- */
    for (int a = 0; a < n; a++) {
        for (int b = 0; b < n; b++) {
            for (int k = 0; k < n; k++) {
                GFq_t acc = 0;
                /* dot over c */
                for (int c = 0; c < n; c++) {
                    GFq_t x = ten_get(Cten, n, a, b, c);
                    GFq_t y = pmod_mat_entry(Cmat, n, n, c, k);
                    acc = GFq_add(acc, GFq_mul(x, y));
                }
                ten_set(T1, n, a, b, k, acc);
            }
        }
    }

    /* ---- Step 2: T2[a,j,k] = sum_b T1[a,b,k] * B[b,j] ---- */
    for (int a = 0; a < n; a++) {
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) {
                GFq_t acc = 0;
                for (int b = 0; b < n; b++) {
                    GFq_t x = ten_get(T1, n, a, b, k);
                    GFq_t y = pmod_mat_entry(B, n, n, b, j);
                    acc = GFq_add(acc, GFq_mul(x, y));
                }
                ten_set(T2, n, a, j, k, acc);
            }
        }
    }

    /* ---- Step 3: Dm[i,j,k] = sum_a T2[a,j,k] * A[a,i] ---- */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) {
                GFq_t acc = 0;
                for (int a = 0; a < n; a++) {
                    GFq_t x = ten_get(T2, n, a, j, k);
                    GFq_t y = pmod_mat_entry(A, n, n, a, i);
                    acc = GFq_add(acc, GFq_mul(x, y));
                }
                ten_set(Dm, n, i, j, k, acc);
            }
        }
    }
}


//static inline GFq_t Uget(const GFq_t *U, int n, int col, int row) {
//    /* U is n×M, column-major: U[row + n*col] */
//    return U[(size_t)row + (size_t)n*(size_t)col];
//}
//
//static inline GFq_t out_get(const GFq_t *T, int M, int i, int j, int k) {
//    return T[((size_t)i*(size_t)M + (size_t)j)*(size_t)M + (size_t)k];
//}
//static inline void out_set(GFq_t *T, int M, int i, int j, int k, GFq_t v) {
//    T[((size_t)i*(size_t)M + (size_t)j)*(size_t)M + (size_t)k] = v;
//}
//
//void TT_MMM(
//    GFq_t *outMMM,            /* M*M*M */
//    const pmod_mat_t *Cnnn,   /* n*n*n */
//    const GFq_t *U,           /* n×M */
//    const GFq_t *V,           /* n×M */
//    const GFq_t *W            /* n×M */
//) {
//    static const int n = N;
//    static const int m = MM;
//
//    /* T1[a,b,k] : n*n*M */
//    GFq_t T1[n*n*m];
//    /* T2[a,j,k] : n*M*M */
//    GFq_t T2[n*m*m];
//
//    /* 1) T1[a,b,k] = sum_c C[a,b,c]*W[c,k] */
//    for (int a = 0; a < n; a++) {
//        for (int b = 0; b < n; b++) {
//            const pmod_mat_t *base = &Cnnn[((size_t)a*(size_t)n + (size_t)b)*(size_t)n];
//            for (int k = 0; k < m; k++) {
//                GFq_t acc = 0;
//                for (int c = 0; c < n; c++) {
//                    GFq_t Cabc = (GFq_t)base[c];      /* C[a,b,c] */
//                    GFq_t Wck  = pmod_mat_entry(W, n, n, k, c);    /* W[c,k] */
//                    acc = GFq_add(acc, GFq_mul(Cabc, Wck));
//                }
//                T1[(((size_t)a*(size_t)n + (size_t)b)*(size_t)m) + (size_t)k] = acc;
//            }
//        }
//    }
//
//    /* 2) T2[a,j,k] = sum_b V[b,j]*T1[a,b,k] */
//    for (int a = 0; a < n; a++) {
//        for (int j = 0; j < m; j++) {
//            for (int k = 0; k < m; k++) {
//                GFq_t acc = 0;
//                for (int b = 0; b < n; b++) {
//                    GFq_t Vbj = pmod_mat_entry(V, n, n, j, b);
//                    GFq_t t   = T1[(((size_t)a*(size_t)n + (size_t)b)*(size_t)m) + (size_t)k];
//                    acc = GFq_add(acc, GFq_mul(Vbj, t));
//                }
//                T2[(((size_t)a*(size_t)m + (size_t)j)*(size_t)m) + (size_t)k] = acc;
//            }
//        }
//    }
//
//    /* 3) out[i,j,k] = sum_a U[a,i]*T2[a,j,k] */
//    memset(outMMM, 0, (size_t)m*(size_t)m*(size_t)m*sizeof(GFq_t));
//    for (int i = 0; i < m; i++) {
//        for (int j = 0; j < m; j++) {
//            for (int k = 0; k < m; k++) {
//                GFq_t acc = 0;
//                for (int a = 0; a < n; a++) {
//                    GFq_t Uai = pmod_mat_entry(U, n, n, i, a);
//                    GFq_t t   = T2[(((size_t)a*(size_t)m + (size_t)j)*(size_t)m) + (size_t)k];
//                    acc = GFq_add(acc, GFq_mul(Uai, t));
//                }
//                ten_set(outMMM, m, i, j, k, acc);
//            }
//        }
//    }
//}

/* TT_MMM: D(i,j,k) = sum_{a,b,c} Cten[a,b,c] * A[a,i] * B[b,j] * Cmat[c,k]
 *
 * Dimensions:
 *   Cten : n×n×n  (flat tensor, same layout as ten_get/ten_set expect)
 *   A    : n×m   (row-major matrix, accessed via pmod_mat_entry(A, n, m, r, c))
 *   B    : n×m
 *   Cmat : n×m
 *   Dm   : m×m×m (output tensor)
 *
 * This matches the 3-stage contraction pattern of TT_NNN but produces an M×M×M tensor.
 */
void TT_MMM(GFq_t * restrict Dm,
            const GFq_t * restrict Cten,
            const GFq_t * restrict A,
            const GFq_t * restrict B,
            const GFq_t * restrict Cmat)
{
    static const int n = N;
    static const int m = MM;

    /* You can make these VLAs if you’re compiling with C99 and m is small:
       GFq_t T1[n*n*m];
       GFq_t T2[n*m*m];
       Otherwise, allocate statically for a chosen MAX_M. */

    GFq_t T1[n*n*m];
    GFq_t T2[n*m*m];

    /* ---- Step 1: T1[a,b,k] = sum_c Cten[a,b,c] * Cmat[c,k] ----
       T1 is n×n×m
    */
    for (int a = 0; a < n; a++) {
        for (int b = 0; b < n; b++) {
            for (int k = 0; k < m; k++) {
                //GFq_t acc = 0;
                uint64_t acc = 0;
                for (int c = 0; c < n; c++) {
                    GFq_t x = ten_get(Cten, n, a, b, c);
                    GFq_t y = Cmat[(size_t)(k*n + c)]; //pmod_mat_entry(Cmat, n, m, c, k);
                    //acc = GFq_add(acc, GFq_mul(x, y));
                    acc += x * y;
                }
                /* store in tensor with dims (n,n,m) */
                T1[((size_t)a*(size_t)n + (size_t)b)*(size_t)m + (size_t)k] = (GFq_t)(acc % MINI_MEDS_P);
            }
        }
    }

    /* ---- Step 2: T2[a,j,k] = sum_b T1[a,b,k] * B[b,j] ----
       T2 is n×m×m
    */
    for (int a = 0; a < n; a++) {
        for (int j = 0; j < m; j++) {
            for (int k = 0; k < m; k++) {
                //GFq_t acc = 0;
                uint64_t acc = 0;
                for (int b = 0; b < n; b++) {
                    GFq_t x = T1[((size_t)a*(size_t)n + (size_t)b)*(size_t)m + (size_t)k];
                    GFq_t y = B[(size_t)(j*n + b)];//pmod_mat_entry(B, n, m, b, j);
                    //acc = GFq_add(acc, GFq_mul(x, y));
                    acc += x * y;
                }
                T2[((size_t)a*(size_t)m + (size_t)j)*(size_t)m + (size_t)k] = (GFq_t)(acc % MINI_MEDS_P);
            }
        }
    }

    /* ---- Step 3: Dm[i,j,k] = sum_a T2[a,j,k] * A[a,i] ----
       Dm is m×m×m
    */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            for (int k = 0; k < m; k++) {
                //GFq_t acc = 0;
                uint64_t acc = 0;
                for (int a = 0; a < n; a++) {
                    GFq_t x = T2[((size_t)a*(size_t)m + (size_t)j)*(size_t)m + (size_t)k];
                    GFq_t y = A[(size_t)(i*n + a)]; //pmod_mat_entry(A, n, m, a, i);
                    //acc = GFq_add(acc, GFq_mul(x, y));
                    acc += x * y;
                }
                /* store in tensor with dims (m,m,m) */
                Dm[((size_t)i*(size_t)m + (size_t)j)*(size_t)m + (size_t)k] = (GFq_t)(acc % MINI_MEDS_P);
            }
        }
    }
}


/* Tensor in (a,b,c) order: C[(a*n+b)*n + c] */
static inline GFq_t ten_get_abc(const GFq_t *Cten, int n, int a, int b, int c) {
    return Cten[((size_t)a*(size_t)n + (size_t)b)*(size_t)n + (size_t)c];
}

/* Column-major n×m matrix: M[col*n + row] */
static inline GFq_t mat_colmaj(const GFq_t *M, int n, int col, int row) {
    return M[(size_t)col*(size_t)n + (size_t)row];
}

/* Reduce (cheap + correct). If you want faster, swap for Barrett/Montgomery. */
static inline GFq_t modp_u64(uint64_t x) {
    return (GFq_t)(x % (uint64_t)MINI_MEDS_P);
}

/*
 * TT_MMM:
 *   D[i,j,k] = sum_{a,b,c} Cten[a,b,c] * A[a,i] * B[b,j] * Cmat[c,k]
 *
 * Inputs:
 *   Cten: n×n×n tensor in abc layout
 *   A,B,Cmat: n×m matrices, COLUMN-MAJOR: M[col*n + row]
 *
 * Output:
 *   Dm: m×m×m tensor in ijk layout: D[((i*m + j)*m + k)]
 */
void TT_MMM_colmaj(
    GFq_t * restrict Dm,          /* [m*m*m] */
    const GFq_t * restrict Cten,  /* [n*n*n] abc */
    const GFq_t * restrict A,     /* [n*m]   col-major (n×m) */
    const GFq_t * restrict B,     /* [n*m]   col-major (n×m) */
    const GFq_t * restrict Cmat   /* [n*m]   col-major (n×m) */
){
    static const int n = N;
    static const int m = MM;

    /* T1[i,b,c] = sum_a A[a,i] * C[a,b,c]   => dims m×n×n  */
    /* T2[i,j,c] = sum_b B[b,j] * T1[i,b,c]  => dims m×m×n  */
    /* D[i,j,k]  = sum_c C[c,k] * T2[i,j,c]  => dims m×m×m  */

    /* If your compiler doesn’t like VLAs, replace with malloc or MAX bounds. */
    GFq_t T1[(size_t)m*(size_t)n*(size_t)n];
    GFq_t T2[(size_t)m*(size_t)m*(size_t)n];

    /* ---------------- Step 1: build T1 ----------------
       For each i, accumulate over a:
         T1[i,:,:] += A[a,i] * C[a,:,:]
       C[a,:,:] is contiguous (n*n).
    */
    memset(T1, 0, sizeof(T1));

    for (int i = 0; i < m; i++) {
        GFq_t * restrict T1_i = &T1[(size_t)i*(size_t)n*(size_t)n];

        const GFq_t * restrict Acol = &A[(size_t)i*(size_t)n]; /* A[a,i], a=0..n-1 contiguous */

        for (int a = 0; a < n; a++) {
            GFq_t alpha = Acol[a];
            /* Optional non-CT skip:
               if (alpha == 0) continue;
               Keep it if A is public; remove if you need strict CT. */

            const GFq_t * restrict Ca = &Cten[(size_t)a*(size_t)n*(size_t)n]; /* C[a,:,:] */

            /* T1_i[b*n + c] += alpha * Ca[b*n + c] */
            /* Use u64 accum with late reduction: accumulate in u64 and reduce at end of this (a) iteration? */
            for (int bc = 0; bc < n*n; bc++) {
                uint32_t cur = (uint32_t)T1_i[bc];
                uint32_t add = (uint32_t)alpha * (uint32_t)Ca[bc];
                uint32_t sum = cur + add;
                /* keep bounded: since values are small, this is fine; final mod later */
                T1_i[bc] = (GFq_t)sum;
            }
        }

        /* Final reduction mod p for T1_i */
        for (int bc = 0; bc < n*n; bc++) {
            T1_i[bc] = modp_u64((uint64_t)T1_i[bc]);
        }
    }

    /* ---------------- Step 2: build T2 ----------------
       For each (i,j), accumulate over b:
         T2[i,j,:] += B[b,j] * T1[i,b,:]
       Here T1 row slices T1[i,b,:] are contiguous in c.
       Bcol j is contiguous in b.
    */
    memset(T2, 0, sizeof(T2));

    for (int i = 0; i < m; i++) {
        const GFq_t * restrict T1_i = &T1[(size_t)i*(size_t)n*(size_t)n];

        for (int j = 0; j < m; j++) {
            GFq_t * restrict T2_ij = &T2[((size_t)i*(size_t)m + (size_t)j)*(size_t)n];

            const GFq_t * restrict Bcol = &B[(size_t)j*(size_t)n]; /* B[b,j], b contiguous */

            for (int b = 0; b < n; b++) {
                GFq_t beta = Bcol[b];
                /* Optional non-CT skip:
                   if (beta == 0) continue;
                */

                const GFq_t * restrict T1_ib = &T1_i[(size_t)b*(size_t)n]; /* length n over c */

                for (int c = 0; c < n; c++) {
                    uint32_t cur = (uint32_t)T2_ij[c];
                    uint32_t add = (uint32_t)beta * (uint32_t)T1_ib[c];
                    T2_ij[c] = (GFq_t)(cur + add);
                }
            }

            /* Reduce mod p */
            for (int c = 0; c < n; c++) {
                T2_ij[c] = modp_u64((uint64_t)T2_ij[c]);
            }
        }
    }

    /* ---------------- Step 3: build D ----------------
       For each (i,j,k):
         D[i,j,k] = dot( T2[i,j,:], Ccol[k] )
       Ccol[k] is contiguous in c because Cmat is column-major.
    */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < m; j++) {
            const GFq_t * restrict T2_ij = &T2[((size_t)i*(size_t)m + (size_t)j)*(size_t)n];

            for (int k = 0; k < m; k++) {
                const GFq_t * restrict Ccol = &Cmat[(size_t)k*(size_t)n]; /* C[c,k], c contiguous */

                uint64_t acc = 0;
                for (int c = 0; c < n; c++) {
                    acc += (uint64_t)T2_ij[c] * (uint64_t)Ccol[c];
                }

                Dm[((size_t)i*(size_t)m + (size_t)j)*(size_t)m + (size_t)k] = modp_u64(acc);
            }
        }
    }
}
