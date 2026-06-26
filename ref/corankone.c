/* FLV/BSGS sampler (charpoly)

   Shared root scan function scan_roots(), with macro switches:
     - USE_FORWARD_DIFF_SCAN : scan roots using forward differences (add-only sweep)
     - USE_HORNER_SCAN       : scan roots using Horner each point

   Constant-time components included:
     - CT pivoting Gaussian rank: pmod_mat_rank_ct_strict()
     - CT root selection among valid roots (no secret-indexed loads):
         select_uniform_root_ct_strict()

   Switches:
     Root scan:
       -DUSE_FORWARD_DIFF_SCAN   (default)
       -DUSE_HORNER_SCAN
*/

#include <stdio.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#include "rng.h"

#include "config.h"
#include "GFq.h"
#include "util.h"
#include "matrixmod.h"

#include "corankone.h"

#if !defined(USE_FORWARD_DIFF_SCAN) && !defined(USE_HORNER_SCAN)
#define USE_FORWARD_DIFF_SCAN
#endif

#if defined(USE_FORWARD_DIFF_SCAN) && defined(USE_HORNER_SCAN)
#error "Choose only one of USE_FORWARD_DIFF_SCAN or USE_HORNER_SCAN"
#endif

double now_sec(void){
    return (double)clock() / (double)CLOCKS_PER_SEC;
}


/* =========================================================
   Strict CT primitives
   ========================================================= */
static inline int ct_sel_int(int a, int b, int mask01)
{
  int m = -mask01;
  return (a & ~m) | (b & m);
}

static inline int ct_eq_int(int a, int b)
{
  unsigned x = (unsigned)(a ^ b);
  x = (x | (0u - x)) >> 31;   /* 0 if equal else 1 */
  return (int)(x ^ 1u);
}

static inline int ct_load_idx(const int *arr, int len, int idx)
{
  int out = 0;

  for (int i=0;i<len;i++)
  {
    int m = ct_eq_int(i, idx);
    out = ct_sel_int(out, arr[i], m);
  }

  return out;
}

/* =========================================================
   Polynomial eval (Horner)
   ========================================================= */
static inline GFq_t poly_eval_horner_deg(const GFq_t *coeff, int deg, GFq_t x){
  GFq_t acc=0;

  for (int i=deg;i>=0;i--)
  {
    acc = GFq_add(coeff[i], GFq_mul(x, acc));
  }

  return acc;
}

/* =========================================================
   Root scanning: shared function with macro switches
   - Collect up to MAX_ROOTS roots of coeff[0..deg] over all x in F_MINI_MEDS_P
   - Constant-time-ish masked store; scan always runs 0..MINI_MEDS_P-1.
   ========================================================= */
#ifdef USE_FORWARD_DIFF_SCAN
static inline void init_delta_from_vals(const GFq_t *vals, int deg, GFq_t *delta){
  GFq_t tmp[NUM_PTS];

  for (int i=0;i<=deg;i++)
    tmp[i]=vals[i];

  delta[0]=tmp[0];

  for (int k=1;k<=deg;k++)
  {
    for (int i=0;i<=deg-k;i++)
      tmp[i]=GFq_sub(tmp[i+1], tmp[i]);

    delta[k]=tmp[0];
  }
}

static void scan_roots(
    const GFq_t *coeff, int deg,
    int roots[MAX_ROOTS], int *rcount_out,
    timing_acc_t *acc
    )
{
  double t0 = 0.0;
  if (acc) t0 = now_sec();

  int count=0;
  for (int i=0;i<MAX_ROOTS;i++)
    roots[i]=0;

  GFq_t vals[NUM_PTS];
  GFq_t delta[NUM_PTS];

  for (GFq_t j=0;j<=deg;j++) vals[j]=poly_eval_horner_deg(coeff, deg, j);
  init_delta_from_vals(vals, deg, delta);

  for (int x=0;x<MINI_MEDS_P;x++)
  {
    int fx = delta[0];
    int is_root = (fx==0);
    int can_store = (count < MAX_ROOTS);
    int take = is_root & can_store;

    for (int i=0;i<MAX_ROOTS;i++)
    {
      int is_slot = ct_eq_int(i, count);
      int write = is_slot & take;
      roots[i] = ct_sel_int(roots[i], x, write);
    }
    count += take;

    for (int k=0;k<deg;k++){
      delta[k]=GFq_add(delta[k], delta[k+1]);
    }
  }

  *rcount_out=count;

  if (acc) acc->scan_sec += (now_sec() - t0);
}
#endif // USE_FORWARD_DIFF_SCAN

#ifdef USE_HORNER_SCAN
static void scan_roots(
    const GFq_t *coeff, int deg,
    int roots[MAX_ROOTS], int *rcount_out,
    timing_acc_t *acc
    )
{
  double t0 = 0.0;
  if (acc) t0 = now_sec();

  int count=0;
  for (int i=0;i<MAX_ROOTS;i++)
    roots[i]=0;

  for (GFq_t x=0;x<MINI_MEDS_P;x++){
    int fx = poly_eval_horner_deg(coeff, deg, x);
    int is_root = (fx==0);
    int can_store = (count < MAX_ROOTS);
    int take = is_root & can_store;

    for (int i=0;i<MAX_ROOTS;i++)
    {
      int is_slot = ct_eq_int(i, count);
      int write = is_slot & take;
      roots[i] = ct_sel_int(roots[i], x, write);
    }
    count += take;
  }

  *rcount_out=count;

  if (acc) acc->scan_sec += (now_sec() - t0);
}
#endif // USE_HORNER_SCAN

/* =========================================================
   Strict CT selection among valid roots (no secret-indexed loads)
   - Draw index in [0..rcount-1] using fixed attempts and nibble proposals.
   ========================================================= */
static int ct_draw_index_lt_rcount(int rcount)
{
  int r = 0;
  int have = 0;
  const int ATTEMPTS = 256; /* worst-case failure ~(15/16)^256 ~ 1e-7 for rcount=1 */

  for (int iter=0; iter<ATTEMPTS; iter++)
  {
    uint8_t rand;

    randombytes(&rand, sizeof(rand));

    int cand = (rand & 15);
    int ok = (cand < rcount);
    int take = ok & (1 - have);
    r = ct_sel_int(r, cand, take);
    have |= ok;
  }

  r = ct_sel_int(r, 0, 1 - have);

  return r;
}

static int select_uniform_root_ct_strict(const int roots[MAX_ROOTS], int rcount)
{
  int idx = ct_draw_index_lt_rcount(rcount);
  return ct_load_idx(roots, MAX_ROOTS, idx);
}


/* =========================================================
   FLV/BSGS sampler:
   - basis[N-1] must be I
   - BSGS traces (fixed m=4) + Newton identities charpoly
   - root scan via scan_roots() (macro-switched)
   - CT rank test, uniform selection among valid roots (strict CT)
   ========================================================= */
static void compute_power_traces_bsgs(const pmod_mat_t *M, GFq_t *p, int n)
{
  const int m=4;
  pmod_mat_t baby[(m+1)*n*n];
  pmod_mat_t G[((n+m-1)/m + 1)*n*n];

  pmod_mat_zero(baby, n, n);
  for (int i=0;i<n;i++) pmod_mat_set_entry(baby, n, n, i, i, 1);

  pmod_mat_copy(&baby[n*n], M, n, n);
  for (int r=2;r<=m;r++) pmod_mat_mul(&baby[r*n*n], n, n, &baby[(r-1)*n*n], n, n, M, n, n);

  pmod_mat_t Mm[n*n]; pmod_mat_copy(Mm, &baby[m*n*n], n, n);

  pmod_mat_zero(G, n, n);
  for (int i=0;i<n;i++) pmod_mat_set_entry(G, n, n, i, i, 1);

  int Jmax=(n+m-1)/m;
  for (int j=1;j<=Jmax;j++) pmod_mat_mul(&G[j*n*n], n, n, &G[(j-1)*n*n], n, n, Mm, n, n);

  for (int k=1;k<=n;k++)
  {
    int j = k / m;
    int r = k % m;
    if(r==0){ j--; r=m; }
    pmod_mat_t T[n*n];
    pmod_mat_mul(T, n, n, &G[j*n*n], n, n, &baby[r*n*n], n, n);
    p[k]=pmod_mat_trace(T, n);
  }
}

static void charpoly_from_traces_newton(const GFq_t *p, GFq_t *chi, int n){
  GFq_t e[n+1];
  e[0]=1;

  for (int k=1;k<=n;k++)
  {
    GFq_t s=0;
    for (int i=1;i<=k;i++){
      GFq_t term = GFq_mul(e[k-i], p[i]);
      if((i & 1)==0) term = GFq_sub(0, term); /* (-1)^{i-1} */
      s = GFq_add(s, term);
    }
    e[k] = GFq_mul(s, GFq_inv((GFq_t)k));
  }

  for (int i=0;i<=n;i++) chi[i]=0;
  chi[n]=1;
  for (int k=1;k<=n;k++){
    GFq_t sign = (k & 1) ? GFq_sub(0,1) : 1; /* (-1)^k */
    chi[n-k] = GFq_mul(sign, e[k]);
  }
}

/* =========================================================
   Helpers for original BSGS–Faddeev–LeVerrier
   ========================================================= */

/* I_n */
static void pmod_mat_identity(pmod_mat_t *A, int n)
{
  pmod_mat_zero(A, n, n);
  for (int i = 0; i < n; i++)
    pmod_mat_set_entry(A, n, n, i, i, 1);
}

/* Tr(A * B) for square n x n matrices */
static GFq_t pmod_mat_trace_of_product(const pmod_mat_t *A, const pmod_mat_t *B, int n)
{
  GFq_t s = 0;

  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      s = GFq_add(s,
          GFq_mul(pmod_mat_entry(A, n, n, i, j),
            pmod_mat_entry(B, n, n, j, i)));
    }
  }

  return s;
}

/* Small integer ceil(sqrt(n)) */
static int ceil_sqrt_int(int n)
{
  int m = 0;
  while (m * m < n) m++;
  return m;
}

/* =========================================================
   Original BSGS–Faddeev–LeVerrier algorithm (Algorithm 2)
   Input:
     A   : n x n matrix over GF(q)
   Output:
     c[0..n] such that
       chi_A(x) = c[0] + c[1] x + ... + c[n] x^n
   Notes:
     - This is the "proper" block BSGS–FLV recurrence.
     - Uses the same matrix primitives as the rest of your code.
     - Characteristic must be coprime to 1,2,...,n (true in your setting).
   ========================================================= */
static void charpoly_bsgs_flv(const pmod_mat_t *A, GFq_t *c, int n)
{
  const int m0 = ceil_sqrt_int(n);

  /* Precompute A^0, A^1, ..., A^m0 */
  pmod_mat_t Ap[(m0 + 1) * n * n];
  pmod_mat_identity(&Ap[0], n);
  pmod_mat_copy(&Ap[n*n], A, n, n);
  for (int r = 2; r <= m0; r++)
    pmod_mat_mul(&Ap[r*n*n], n, n, &Ap[(r-1)*n*n], n, n, A, n, n);

  /* Precompute traces t_k = Tr(A^k), k=1..m0 */
  GFq_t t[m0 + 1];
  t[0] = 0;
  for (int k = 1; k <= m0; k++)
    t[k] = pmod_mat_trace(&Ap[k*n*n], n);

  /* Coefficients c_0..c_n; initialize c_n = 1 */
  for (int i = 0; i <= n; i++) c[i] = 0;
  c[n] = 1;

  /* Auxiliary matrix B in Algorithm 2 */
  pmod_mat_t Baux[n*n];
  pmod_mat_identity(Baux, n);

  int k = 1;

  while (k <= n - 1)
  {
    int m = m0;
    if (m > n - k) m = n - k;

    /* Line 7:
       c_{n-k} <- -(1/k) Tr(A, B)
       Here Tr(A,B) means Tr(A * B).
    */
    {
      GFq_t trAB = pmod_mat_trace_of_product(A, Baux, n);
      GFq_t minus_inv_k = GFq_sub(0, GFq_inv((GFq_t)k));
      c[n - k] = GFq_mul(minus_inv_k, trAB);
    }

    /* Lines 8--14:
       for j = 1..m-1:
         c_{n-k-j} <- Tr(A^{j+1}, B)
         for i = 0..j-1:
             c_{n-k-j} <- c_{n-k-j} + t_{j-i} c_{n-k-i}
         c_{n-k-j} <- c_{n-k-j} / (-(k+j))
    */
    for (int j = 1; j <= m - 1; j++)
    {
      GFq_t s = pmod_mat_trace_of_product(&Ap[(j+1)*n*n], Baux, n);

      for (int i = 0; i <= j - 1; i++)
      {
        /* t_{j-i} * c_{n-k-i} */
        s = GFq_add(s, GFq_mul(t[j - i], c[n - k - i]));
      }

      GFq_t minus_kj = GFq_sub(0, (GFq_t)(k + j));
      c[n - k - j] = GFq_mul(s, GFq_inv(minus_kj));
    }

    /* Lines 15--18:
       B <- A^m B
       for j = 0..m-1:
           B <- B + c_{n-k-j} A^{m-j-1}
    */
    {
      pmod_mat_t Bnew[n*n];
      pmod_mat_mul(Bnew, n, n, &Ap[m*n*n], n, n, Baux, n, n);

      for (int j = 0; j <= m - 1; j++)
      {
        int pow_idx = m - j - 1;  /* A^{m-j-1}, includes A^0 = I */
        pmod_mat_scale_add(Bnew, &Ap[pow_idx*n*n], c[n - k - j], n);
      }

      pmod_mat_copy(Baux, Bnew, n, n);
    }

    /* Line 19: k <- k + m */
    k += m;
  }

  /* Line 21:
     c_0 <- -(1/n) Tr(A, B)
  */
  {
    GFq_t trAB = pmod_mat_trace_of_product(A, Baux, n);
    GFq_t minus_inv_n = GFq_sub(0, GFq_inv((GFq_t)n));
    c[0] = GFq_mul(minus_inv_n, trAB);
  }
}


int flv_sampler_ct(const pmod_mat_t *basis, GFq_t *u_out, int trials, timing_acc_t *acc, int n)
//{
//  for (int t = 0; t < trials; t++)
//  {
//    GFq_t u[N];
//    u[0] = 0;
//
//    for (int i = 1; i < N; i++)
//      u[i] = rnd_GF();
//
//    pmod_mat_t M[n*n];
//    pmod_mat_zero(M, n, n);
//    for (int i = 1; i < n; i++)
//      pmod_mat_scale_add(M, &basis[i*n*n], u[i], n);
//
//    /* characteristic polynomial chi_M(x) */
//    GFq_t chi[n + 1];
//    charpoly_bsgs_flv(M, chi, n);
//
//    int roots[MAX_ROOTS], rcount = 0;
//    scan_roots(chi, N, roots, &rcount, acc);
//    if (rcount == 0)
//      continue;
//
//    /* pick one root uniformly from roots[0..rcount-1] in constant time */
//    int lambda = select_uniform_root_ct_strict(roots, rcount);
//    int x = (lambda == 0) ? 0 : (MINI_MEDS_P - lambda);
//
//    pmod_mat_t A[n*n];
//    pmod_mat_copy(A, M, n, n);
//    for (int d = 0; d < n; d++)
//      pmod_mat_set_entry(A, n, n, d, d,
//                         GFq_add(pmod_mat_entry(A, n, n, d, (GFq_t)d),
//                                 (GFq_t)x));
//
//    if (pmod_mat_rank_ct_strict(A, n) == n - 1)
//    {
//      for (int i = 1; i < N; i++)
//        u_out[i] = u[i];
//      u_out[0] = (GFq_t)x;
//      return 1;
//    }
//  }
//
//  return 0;
//}
{
  for (int t=0;t<trials;t++)
  {
    GFq_t u[N];

    u[0]=0;

    for (int i=1;i<N;i++)
      u[i] = rnd_GF();

    pmod_mat_t M[n*n]; pmod_mat_zero(M, n, n);
    for (int i=1;i<n;i++) pmod_mat_scale_add(M, &basis[i*n*n], u[i], n);

//    GFq_t p[n+1], chi[n+1];
//    compute_power_traces_bsgs(M, p, n);
//    charpoly_from_traces_newton(p, chi, n);

    /* characteristic polynomial chi_M(x) */
    GFq_t chi[n + 1];
    charpoly_bsgs_flv(M, chi, n);

    int roots[MAX_ROOTS], rcount=0;
    scan_roots(chi, N, roots, &rcount, acc);
    if(rcount==0) continue;

    /* valid x = -lambda with corank-1 */
    int valid[MAX_ROOTS]; for (int i=0;i<MAX_ROOTS;i++) valid[i]=0;
    int vcount=0;

    for (int i=0;i<MAX_ROOTS;i++)
    {
      int active = (i < rcount);
      int lambda = roots[i];
      int x = (lambda==0) ? 0 : (MINI_MEDS_P - lambda);

      pmod_mat_t A[(N+1)*N] = {0};
      pmod_mat_copy(A, M, n, n);
      for (int d=0; d<n; d++)
        pmod_mat_set_entry(A, n, n, d, d, GFq_add(pmod_mat_entry(A, n, n, d, (GFq_t)d), (GFq_t)x));

      int rk = pmod_mat_rank_ct_strict(A, n+1, n);
      int ok = (rk == n-1) & active;

      //if (active)
      //  printf("rank: %i   n: %i\n", rk, N);

      int can_store = (vcount < MAX_ROOTS);
      int take = ok & can_store;

      for (int j=0;j<MAX_ROOTS;j++)
      {
        int is_slot = ct_eq_int(j, vcount);
        int write = is_slot & take;
        valid[j] = ct_sel_int(valid[j], x, write);
      }
      vcount += take;
    }

    if(vcount==0) continue;

    int xsel = select_uniform_root_ct_strict(valid, vcount);

    for (int i=1;i<N;i++) u_out[i]=u[i];
    u_out[0]=(GFq_t)xsel;

    return 1;
  }

  return 0;
}

