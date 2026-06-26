#include <stdint.h>
#include <stddef.h>
#include <string.h>

#include "util.h"
#include "GFq.h"

/* ---------------- CT helpers ---------------- */

static inline uint32_t ct_is_nonzero_u32(uint32_t x) {
    /* (x | -x) has MSB set iff x != 0 */
    return (uint32_t)((x | (0u - x)) >> 31);
}

static inline uint32_t ct_is_nonzero_gf(GFq_t a) {
    return ct_is_nonzero_u32((uint32_t)a);
}

static inline uint32_t ct_mask_u32(uint32_t bit01) {
    return 0u - (bit01 & 1u); /* 0xFFFFFFFF if 1 else 0 */
}

static inline uint32_t ct_cmov_u32(uint32_t a, uint32_t b, uint32_t mask) {
    return (a & ~mask) | (b & mask);
}

static inline GFq_t ct_select_gf_mask(GFq_t a, GFq_t b, uint32_t mask) {
    uint32_t x = (uint32_t)a;
    uint32_t y = (uint32_t)b;
    uint32_t r = (x & ~mask) | (y & mask);
    return (GFq_t)r;
}

static inline GFq_t ct_select_gf_bit(GFq_t a, GFq_t b, uint32_t bit01) {
    return ct_select_gf_mask(a, b, ct_mask_u32(bit01));
}

static inline uint32_t ct_mask_eq_u32(uint32_t a, uint32_t b) {
    /* 0xFFFFFFFF if a==b else 0 */
    uint32_t x = a ^ b;              /* 0 if equal */
    uint32_t nz = ct_is_nonzero_u32(x); /* 1 if !=0 */
    return ct_mask_u32(nz ^ 1u);
}

static inline uint32_t ct_lt_u32(uint32_t a, uint32_t b) {
    /* returns 1 if a < b else 0, branchless */
    return (uint32_t)((a - b) >> 31);
}

static inline uint32_t ct_ge_u32(uint32_t a, uint32_t b) {
    return ct_lt_u32(a, b) ^ 1u;
}

static inline uint32_t ct_gt_u32(uint32_t a, uint32_t b) {
    /* a > b  <=>  b < a */
    return ct_lt_u32(b, a);
}

/* row-major access */
static inline GFq_t Aget(const GFq_t *A, int n, int r, int c) {
    return A[(size_t)r*(size_t)n + (size_t)c];
}

static inline void Aset(GFq_t *A, int n, int r, int c, GFq_t v) {
    A[(size_t)r*(size_t)n + (size_t)c] = v;
}

/* Full-matrix masked swap of two rows r1 and r2.
   r1/r2 may be secret-derived. No secret addressing. */
static void ct_swap_rows_full(GFq_t *A, int n, int r1, int r2, uint32_t do_swap_bit01)
{
    uint32_t do_swap_mask = ct_mask_u32(do_swap_bit01);

    for (int rr = 0; rr < n; rr++) {
        uint32_t rr_is_r1 = ct_mask_eq_u32((uint32_t)rr, (uint32_t)r1);
        uint32_t rr_is_r2 = ct_mask_eq_u32((uint32_t)rr, (uint32_t)r2);

        for (int c = 0; c < n; c++) {
            /* Read A[r1,c] and A[r2,c] via scan (still CT, n is tiny) */
            GFq_t a_r1c = 0, a_r2c = 0;
            for (int rscan = 0; rscan < n; rscan++) {
                uint32_t eq1 = ct_mask_eq_u32((uint32_t)rscan, (uint32_t)r1);
                uint32_t eq2 = ct_mask_eq_u32((uint32_t)rscan, (uint32_t)r2);
                GFq_t v = Aget(A, n, rscan, c);
                a_r1c = ct_select_gf_mask(a_r1c, v, eq1);
                a_r2c = ct_select_gf_mask(a_r2c, v, eq2);
            }

            size_t idx = (size_t)rr*(size_t)n + (size_t)c;
            GFq_t cur = A[idx];

            /* If rr==r1 => write a_r2c; if rr==r2 => write a_r1c; else keep cur.
               All gated by do_swap_mask. */
            GFq_t w = cur;
            w = ct_select_gf_mask(w, a_r2c, rr_is_r1 & do_swap_mask);
            w = ct_select_gf_mask(w, a_r1c, rr_is_r2 & do_swap_mask);

            A[idx] = w;
        }
    }
}

/* Pick pivot row sel for given col among r>=prow with A[r,col]!=0.
   “First such row” selection, CT. Returns sel and found_bit (0/1). */
static void ct_select_pivot_row(const GFq_t *A, int n, int prow, int col,
                                int *sel_out, uint32_t *found_out_bit)
{
    uint32_t found = 0;
    uint32_t sel = (uint32_t)prow;

    for (int r = 0; r < n; r++) {
        uint32_t ge = ct_ge_u32((uint32_t)r, (uint32_t)prow); /* 1 if r >= prow */
        GFq_t v = Aget(A, n, r, col);
        uint32_t nz = ct_is_nonzero_gf(v);

        uint32_t take = nz & ge & (found ^ 1u); /* take first candidate */
        uint32_t m = ct_mask_u32(take);

        sel = ct_cmov_u32(sel, (uint32_t)r, m);
        found |= (nz & ge);
    }

    *sel_out = (int)sel;
    *found_out_bit = found;
}

/* Extract row prow into a buffer pivot_row[c] (CT, no secret addressing) */
static void ct_gather_row(const GFq_t *A, int n, int prow, GFq_t *pivot_row_out)
{
    for (int c = 0; c < n; c++) {
        GFq_t acc = 0;
        for (int rr = 0; rr < n; rr++) {
            uint32_t eq = ct_mask_eq_u32((uint32_t)rr, (uint32_t)prow);
            GFq_t v = Aget(A, n, rr, c);
            acc = ct_select_gf_mask(acc, v, eq);
        }
        pivot_row_out[c] = acc;
    }
}

/* Write back pivot_row buffer into row prow, but only for columns c>=col_start,
   gated by found (bit). CT, no secret addressing. */
static void ct_scatter_row_cols(GFq_t *A, int n, int prow, int col_start,
                                const GFq_t *pivot_row, uint32_t found_bit)
{
    uint32_t m_found = ct_mask_u32(found_bit);

    for (int rr = 0; rr < n; rr++) {
        uint32_t rr_is_prow = ct_mask_eq_u32((uint32_t)rr, (uint32_t)prow);

        for (int c = 0; c < n; c++) {
            uint32_t ge = ct_ge_u32((uint32_t)c, (uint32_t)col_start); /* 1 if c>=col_start */
            uint32_t m_do = rr_is_prow & m_found & ct_mask_u32(ge);

            size_t idx = (size_t)rr*(size_t)n + (size_t)c;
            GFq_t cur = A[idx];
            GFq_t newv = pivot_row[c];
            A[idx] = ct_select_gf_mask(cur, newv, m_do);
        }
    }
}

/* Update pivot_col[prow] = col when found=1 (CT, no secret indexing) */
static void ct_set_pivot_col(int *pivot_col, int n, int prow, int col, uint32_t found_bit)
{
    uint32_t m_found = ct_mask_u32(found_bit);
    for (int r = 0; r < n; r++) {
        uint32_t eq = ct_mask_eq_u32((uint32_t)r, (uint32_t)prow);
        uint32_t m = eq & m_found;
        uint32_t oldv = (uint32_t)pivot_col[r];
        uint32_t newv = (uint32_t)col;
        pivot_col[r] = (int)ct_cmov_u32(oldv, newv, m);
    }
}

/* ---------------- Strict-CT kernel extractor core ---------------- */

/* A is mutable n×n row-major.
   x_out is length n.
   Returns 1 iff rank == n-1 (corank 1), but does NOT early-return on failure (CT). */
int right_kernel_corank1_ct_fixedN(GFq_t *A, GFq_t *x_out)
{
    const int n = N;

    int pivot_col[N];
    for (int r = 0; r < n; r++) pivot_col[r] = MINI_MEDS_P;

    int prow = 0; /* secret-derived over time, but never used for bounds */

    /* Forward elimination */
    for (int col = 0; col < n; col++)
    {
        int sel = 0;
        uint32_t found = 0;
        ct_select_pivot_row(A, n, prow, col, &sel, &found);

        /* Swap prow <-> sel if found and sel != prow (both may be secret-derived) */
        uint32_t sel_ne_prow = ct_is_nonzero_u32((uint32_t)(sel ^ prow)); /* 1 if != */
        uint32_t do_swap = found & sel_ne_prow;
        ct_swap_rows_full(A, n, prow, sel, do_swap);

        /* Gather pivot row (now at prow), normalize it, and scatter back */
        GFq_t pivot_row[N];
        ct_gather_row(A, n, prow, pivot_row);

        GFq_t pv = pivot_row[col];
        GFq_t invpv = GFq_inv(pv); /* inv(0)=0 OK */

        /* normalize pivot_row[c] for c>=col, gated by found */
        for (int c = 0; c < n; c++) {
            uint32_t ge = ct_ge_u32((uint32_t)c, (uint32_t)col);
            GFq_t cur = pivot_row[c];
            GFq_t scaled = GFq_mul(cur, invpv);
            GFq_t outv = ct_select_gf_bit(cur, scaled, found & ge);
            pivot_row[c] = outv;
        }

        ct_scatter_row_cols(A, n, prow, col, pivot_row, found);

        /* Eliminate rows r>prow (masked by r>prow and found) */
        for (int r = 0; r < n; r++) {
            uint32_t r_gt = ct_gt_u32((uint32_t)r, (uint32_t)prow); /* 1 if r > prow */
            uint32_t do_elim = found & r_gt;

            GFq_t f = Aget(A, n, r, col);

            for (int c = 0; c < n; c++) {
                uint32_t c_ge = ct_ge_u32((uint32_t)c, (uint32_t)col);
                uint32_t do_cell = do_elim & c_ge;

                GFq_t rr = Aget(A, n, r, c);
                GFq_t pr = pivot_row[c]; /* already normalized in buffer */

                GFq_t sub = GFq_mul(f, pr);
                GFq_t newv = GFq_sub(rr, sub);

                Aset(A, n, r, c, ct_select_gf_bit(rr, newv, do_cell));
            }
        }

        /* record pivot column for prow */
        ct_set_pivot_col(pivot_col, n, prow, col, found);

        /* prow += found (CT) */
        prow += (int)found;
    }

    int rank = prow; /* secret-derived */

    /* Build is_pivot[c] without secret indexing */
    uint32_t is_pivot[N];
    for (int c = 0; c < n; c++) is_pivot[c] = 0;

    for (int r = 0; r < n; r++) {
        uint32_t active = ct_lt_u32((uint32_t)r, (uint32_t)rank); /* r < rank */
        uint32_t pc = (uint32_t)pivot_col[r];
        for (int c = 0; c < n; c++) {
            uint32_t eq = ct_mask_eq_u32((uint32_t)c, pc) >> 31;
            /* OR in: active & eq */
            is_pivot[c] |= (active & eq);
        }
    }

    /* Choose first free column (CT) */
    uint32_t free_found = 0;
    uint32_t free_col = 0;
    for (uint32_t c = 0; c < (uint32_t)n; c++) {
        uint32_t is_free = (is_pivot[c] ^ 1u);
        uint32_t take = is_free & (free_found ^ 1u);
        uint32_t m = ct_mask_u32(take);
        free_col = ct_cmov_u32(free_col, c, m);
        free_found |= is_free;
    }

    /* x_out = e_free_col (CT, no secret indexing) */
    for (uint32_t c = 0; c < (uint32_t)n; c++) {
        uint32_t eq_mask = ct_mask_eq_u32(c, free_col);
        /* eq_mask is 0xFFFFFFFF or 0 */
        x_out[c] = ct_select_gf_mask((GFq_t)0, (GFq_t)1, eq_mask);
    }

    /* Back substitution: for rr = n-1..0 (fixed),
       apply only when rr < rank (masked) */
    for (int rr = n - 1; rr >= 0; rr--) {
        uint32_t active = ct_lt_u32((uint32_t)rr, (uint32_t)rank); /* rr < rank */

        int pc = pivot_col[rr];

        /* sum_{cc>pc} A[rr,cc]*x[cc] */
        GFq_t sum = 0;
        for (int cc = 0; cc < n; cc++) {
            uint32_t gt = ct_gt_u32((uint32_t)cc, (uint32_t)pc); /* cc > pc */
            GFq_t term = GFq_mul(Aget(A, n, rr, cc), x_out[cc]);
            sum = GFq_add(sum, ct_select_gf_bit((GFq_t)0, term, gt));
        }

        /* neg = -sum mod p, CT */
        uint32_t nz = ct_is_nonzero_gf(sum);
        GFq_t ps = (GFq_t)(MINI_MEDS_P - sum);
        GFq_t neg = ct_select_gf_bit((GFq_t)0, ps, nz);

        /* x_out[pc] = active ? neg : x_out[pc], but pc is secret-derived -> masked loop */
        for (int c = 0; c < n; c++) {
            uint32_t eq = ct_mask_eq_u32((uint32_t)c, (uint32_t)pc) >> 31;
            uint32_t do_write = eq & active;
            x_out[c] = ct_select_gf_bit(x_out[c], neg, do_write);
        }
    }

    /* success iff rank == n-1 (CT-ish: returns public bool derived from secret) */
    /* If you need to avoid leaking success via timing/control-flow, do NOT early-exit elsewhere. */
    return (rank == n - 1);
}

static inline void row_swap(GFq_t *A, int n, int r1, int r2) {
    if (r1 == r2) return;
    GFq_t *p1 = &A[(size_t)r1*(size_t)n];
    GFq_t *p2 = &A[(size_t)r2*(size_t)n];
    for (int c = 0; c < n; c++) {
        GFq_t t = p1[c];
        p1[c] = p2[c];
        p2[c] = t;
    }
}

/* Fast non-CT kernel for corank-1 matrices.
   Returns 1 on success (rank == n-1), 0 otherwise.
   x_out gets a kernel vector (length n) when success==1. */
int right_kernel_corank1_fast(GFq_t *A, GFq_t *x_out)
{
    const int n = N;

//  pmod_mat_print(A, N, N);
//  printf("\n");


    GFq_t pivot_col[N];

    for (int r = 0; r < n; r++) pivot_col[r] = 0;

    int prow = 0;

    /* Forward elimination to (almost) row echelon form */
    for (int col = 0; col < n && prow < n; col++) {

        /* Find pivot row: first nonzero in rows [prow..n-1] */
        int piv = -1;
        for (int r = prow; r < n; r++) {
            if (Aget(A, n, r, col) != 0) { piv = r; break; }
        }
        if (piv < 0) continue; /* free column */

        row_swap(A, n, prow, piv);

        GFq_t pv = Aget(A, n, prow, col);
        if (pv == 0) return 0; /* shouldn't happen */

        GFq_t invpv = GFq_inv(pv);

        /* Normalize pivot row: make pivot 1 */
        for (int c = col; c < n; c++) {
            GFq_t v = Aget(A, n, prow, c);
            Aset(A, n, prow, c, GFq_mul(v, invpv));
        }

        /* Eliminate below */
        for (int r = prow + 1; r < n; r++) {
            GFq_t f = Aget(A, n, r, col);
            if (f == 0) continue;

            /* row_r -= f * row_pivot */
            for (int c = col; c < n; c++) {
                GFq_t rr = Aget(A, n, r, c);
                GFq_t pr = Aget(A, n, prow, c); /* already normalized */
                GFq_t sub = GFq_mul(f, pr);
                Aset(A, n, r, c, GFq_sub(rr, sub));
            }
        }

        pivot_col[prow] = (GFq_t)col;
        prow++;
    }

    int rank = prow;

    /* We want corank 1: rank == n-1 */
    if (rank != n - 1) return 0;

    /* Find the unique free column (first not a pivot) */
    GFq_t is_piv[N] = {0};
    for (int r = 0; r < rank; r++) {
        GFq_t pc = pivot_col[r];
        if (pc < MINI_MEDS_P) is_piv[pc] = 1;
    }

    int free_col = -1;
    for (int c = 0; c < n; c++) {
        if (!is_piv[c]) { free_col = c; break; }
    }
    if (free_col < 0) return 0;

    /* Set x[free_col] = 1, others 0, then back-substitute */
    for (int c = 0; c < n; c++) x_out[c] = 0;
    x_out[free_col] = 1;

    /* Back substitution from last pivot row up */
    for (int rr = rank - 1; rr >= 0; rr--) {
        int pc = pivot_col[rr];
        /* x[pc] = -sum_{cc>pc} A[rr,cc]*x[cc] (since pivot is 1) */
        GFq_t sum = 0;
        for (int cc = pc + 1; cc < n; cc++) {
            GFq_t term = GFq_mul(Aget(A, n, rr, cc), x_out[cc]);
            sum = GFq_add(sum, term);
        }
        if (sum == 0) {
            x_out[pc] = 0;
        } else {
            x_out[pc] = (GFq_t)(MINI_MEDS_P - sum);
        }
    }

//  pmod_mat_print(A, N, N);
//  printf("\n");

    return 1;
}

int right_kernel_corank1_ct_fixed_piv(pmod_mat_t *M, GFq_t *x_out)
{
  const int M_r = N;
  const int M_c = N;

  for (int r = 0; r < M_r - 1; r++)
  {
    GFq_t *M_row = &M[r*M_r];

    // swap
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      GFq_t Mrr = pmod_mat_entry(M, M_r, M_c, r, r);

      for (int c = r; c < M_c; c++)
      {
        uint64_t val = pmod_mat_entry(M, M_r, M_c, r2, c);

        //uint64_t Mrc = pmod_mat_entry(M, M_r, M_c, r, c);
        uint64_t Mrc = M_row[c];

        //pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)((Mrc + val * (1-ct_is_nonzero_gf(Mrr))) % MINI_MEDS_P));
        M_row[c] = (GFq_t)((Mrc + val * (1-ct_is_nonzero_gf(Mrr))) % MINI_MEDS_P);
      }
    }

    {
      //uint64_t val = pmod_mat_entry(M, M_r, M_c, r, r);
      uint64_t val = M_row[r];

      if (val == 0)
        return 0;

      val = GFq_inv((GFq_t)val);

      // normalize
      for (int c = r; c < M_c; c++)
      {
        //uint64_t tmp = ((uint64_t)pmod_mat_entry(M, M_r, M_c, r, c) * val) % MINI_MEDS_P;
        uint64_t tmp = ((uint64_t)M_row[c] * val) % MINI_MEDS_P;
        //pmod_mat_set_entry(M, M_r, M_c, r, c, (GFq_t)tmp);
        M_row[c] = (GFq_t)tmp;
      }
    }

    // eliminate
    for (int r2 = r+1; r2 < M_r; r2++)
    {
      GFq_t *M_r2 = &M[r2*M_r];

      //uint64_t factor = pmod_mat_entry(M, M_r, M_c, r2, r);
      uint64_t factor = M_r2[r];

      for (int c = r; c < M_c; c++)
      {
        //uint64_t tmp0 = pmod_mat_entry(M, M_r, M_c, r, c);
        uint64_t tmp0 = M_row[c];// pmod_mat_entry(M, M_r, M_c, r, c);
        int64_t tmp1 = pmod_mat_entry(M, M_r, M_c, r2, c);

        int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

        val = tmp1 - val;

        val += MINI_MEDS_P * (val < 0);

        //pmod_mat_set_entry(M, M_r, M_c,  r2, c, (GFq_t)val);
        M_r2[c] = (GFq_t)val;
      }
    }
  }

  {
    uint64_t val = pmod_mat_entry(M, M_r, M_c, N-1, N-1);

    if (val != 0)
      return 0;
  }

  // back substitution
  for (int r = M_r - 2; r >= 0; r--)
  {
    for (int r2 = 0; r2 < r; r2++)
    {
      GFq_t *M_r2 = &M[r2*M_r];

      //uint64_t factor = pmod_mat_entry(M, M_r, M_c, r2, r);
      uint64_t factor = M_r2[r];

      for (int c = M_r-1; c < M_c; c++)
      {
        uint64_t tmp0 = pmod_mat_entry(M, M_r, M_c, r, c);
        int64_t tmp1 = pmod_mat_entry(M, M_r, M_c, r2, c);

        int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

        val = tmp1 - val;

        val += MINI_MEDS_P * (val < 0);

        //pmod_mat_set_entry(M, M_r, M_c,  r2, c, (GFq_t)val);
        M_r2[c] = (GFq_t)val;
      }
    }
  }

  for (int r = 0; r < M_r - 1; r++)
    x_out[r] = MINI_MEDS_P - pmod_mat_entry(M, M_r, M_c, r, M_c-1);

  x_out[M_r-1] = 1;

  return 1;
}

