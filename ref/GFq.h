#ifndef __GF_Q_H
#define __GF_Q_H

#include "config.h"

typedef uint16_t GFq_t;

static inline uint32_t gf_is_zero(const GFq_t x)
{
    /* Works for unsigned integers */
    return (GFq_t)((((uint64_t)x | (uint64_t)(-x)) >> 63) ^ 1);
}

/* =========================================================
   Field ops mod prime MINI_MEDS_P
   ========================================================= */
static inline GFq_t GFq_add(GFq_t a, GFq_t b)
{
   uint32_t sum  = (uint32_t)a + (uint32_t)b;
   uint32_t tmp  = sum - (uint32_t)MINI_MEDS_P;
   uint32_t mask = (uint32_t)-(tmp >> 31);

   return (GFq_t)(tmp + (mask & (uint32_t)MINI_MEDS_P));
}

static inline GFq_t GFq_sub(GFq_t a, GFq_t b)
{
   uint32_t diff = (uint32_t)a - (uint32_t)b;
   uint32_t mask = (uint32_t)-(diff >> 31);

   return (GFq_t)(diff + (mask & (uint32_t)MINI_MEDS_P));
}

static inline GFq_t GFq_mul(GFq_t a, GFq_t b)
{
   long long r = (long long)a * b;
   r %= MINI_MEDS_P;
   return (GFq_t)r;
}

static inline GFq_t GFq_pow(GFq_t a, int e)
{
   GFq_t r = 1;
   GFq_t x = a;
   while (e > 0)
   {
      if (e & 1)
         r = GFq_mul(r, x);
      x = GFq_mul(x, x);
      e >>= 1;
   }
   return r;
}

static inline GFq_t GFq_inv(GFq_t a)
{
   /* caller should avoid a==0 for non-masked use */
  if (MINI_MEDS_P == 8191)
  {
    // Use optimal addition chain...
    uint64_t tmp_0  = a;
    uint64_t tmp_1  = (tmp_0 * tmp_0) % MINI_MEDS_P;
    uint64_t tmp_2  = (tmp_1 * tmp_0) % MINI_MEDS_P;
    uint64_t tmp_3  = (tmp_2 * tmp_1) % MINI_MEDS_P;
    uint64_t tmp_4  = (tmp_3 * tmp_3) % MINI_MEDS_P;
    uint64_t tmp_5  = (tmp_4 * tmp_3) % MINI_MEDS_P;
    uint64_t tmp_6  = (tmp_5 * tmp_5) % MINI_MEDS_P;
    uint64_t tmp_7  = (tmp_6 * tmp_6) % MINI_MEDS_P;
    uint64_t tmp_8  = (tmp_7 * tmp_7) % MINI_MEDS_P;
    uint64_t tmp_9  = (tmp_8 * tmp_8) % MINI_MEDS_P;
    uint64_t tmp_10 = (tmp_9 * tmp_5) % MINI_MEDS_P;
    uint64_t tmp_11 = (tmp_10 * tmp_10) % MINI_MEDS_P;
    uint64_t tmp_12 = (tmp_11 * tmp_11) % MINI_MEDS_P;
    uint64_t tmp_13 = (tmp_12 * tmp_2) % MINI_MEDS_P;
    uint64_t tmp_14 = (tmp_13 * tmp_13) % MINI_MEDS_P;
    uint64_t tmp_15 = (tmp_14 * tmp_14) % MINI_MEDS_P;
    uint64_t tmp_16 = (tmp_15 * tmp_15) % MINI_MEDS_P;
    uint64_t tmp_17 = (tmp_16 * tmp_3) % MINI_MEDS_P;

    return (GFq_t)tmp_17;
  }

  if (MINI_MEDS_P == (4093))
  {
    uint64_t tmp_0  = a;
    uint64_t tmp_1  = (tmp_0 * tmp_0);
    uint64_t tmp_2  = (tmp_1 * tmp_1);
    uint64_t tmp_3  = (tmp_2 * tmp_0) % MINI_MEDS_P;
    uint64_t tmp_4  = (tmp_3 * tmp_3);
    uint64_t tmp_5  = (tmp_4 * tmp_3) % MINI_MEDS_P;
    uint64_t tmp_6  = (tmp_5 * tmp_5);
    uint64_t tmp_7  = (tmp_6 * tmp_6) % MINI_MEDS_P;
    uint64_t tmp_8  = (tmp_7 * tmp_7);
    uint64_t tmp_9  = (tmp_8 * tmp_8) % MINI_MEDS_P;
    uint64_t tmp_10 = (tmp_9 * tmp_5) % MINI_MEDS_P;
    uint64_t tmp_11 = (tmp_10 * tmp_10);
    uint64_t tmp_12 = (tmp_11 * tmp_11) % MINI_MEDS_P;
    uint64_t tmp_13 = (tmp_12 * tmp_12);
    uint64_t tmp_14 = (tmp_13 * tmp_3) % MINI_MEDS_P;
    uint64_t tmp_15 = (tmp_14 * tmp_14);
    uint64_t tmp_16 = (tmp_15 * tmp_0) % MINI_MEDS_P;

    return (GFq_t)tmp_16;
  }

  return GFq_pow(a, MINI_MEDS_P-2);
}

static inline GFq_t ct_sel_GFq(GFq_t a, GFq_t b, int mask01)
{
   int m = -mask01;
   return (GFq_t)((a & ~m) | (b & m));
}

#endif

