#include <stdint.h>
#include <string.h>

#include "rng.h"
#include "fips202.h"

//#include "log.h"

#include "util.h"

#include "GFq.h"
#include "matrixmod.h"


//void XOF(uint8_t **buf, size_t *length, const uint8_t *seed, size_t seed_len, int num)
//{
//  keccak_state shake;
//
//  shake256_absorb_once(&shake, seed, seed_len);
//
//  for (int i = 0; i < num; i++)
//    shake256_squeeze(buf[i], length[i], &shake);
//}

GFq_t rnd_GF()
{
  GFq_t val = MINI_MEDS_P;

  int att = 0;

  while (val >= MINI_MEDS_P)
  {
    uint8_t data[sizeof(GFq_t)];
    
    randombytes(data, sizeof(GFq_t));

    val = 0;
    for (size_t i = 0; i < sizeof(GFq_t); i++)
      val |= data[i] << (i*8);

    val = val & ((1 << GFq_bits) - 1);

    att += 1;
  }

  if (att > 10)
    printf("att: %i\n", att);

  return val;
}

//void rnd_sys_mat(pmod_mat_t *M, int M_r, int M_c, const uint8_t *seed, size_t seed_len)
//{
//  keccak_state shake;
//  shake256_absorb_once(&shake, seed, seed_len);
//
//  for (int r = 0; r < M_r; r++)
//    for (int c = M_r; c < M_c; c++)
//      pmod_mat_set_entry(M, M_r, M_c, r, c, rnd_GF(&shake));
//
//  for (int r = 0; r < M_r; r++)
//    for (int c = 0; c < M_r; c++)
//      if (r == c)
//        pmod_mat_set_entry(M, M_r, M_c, r, c, 1);
//      else
//        pmod_mat_set_entry(M, M_r, M_c, r, c, 0);
//}

void rnd_inv_matrix(pmod_mat_t *M, int M_r, int M_c)
{
  while (0==0)
  {
redo:
    for (int r = 0; r < M_r; r++)
      for (int c = 0; c < M_c; c++)
        pmod_mat_set_entry(M, M_r, M_c, r, c, rnd_GF());

    pmod_mat_t tmp[M_r * M_c];

    memcpy(tmp, M, (size_t)(M_r * M_c) * sizeof(GFq_t));

    {
      for (int r = 0; r < M_r; r++)
      {
        // swap
        for (int r2 = r+1; r2 < M_r; r2++)
        {
          uint64_t Mrr = pmod_mat_entry(tmp, M_r, M_c, r, r);

          for (int c = r; c < M_c; c++)
          {
            uint64_t val = pmod_mat_entry(tmp, M_r, M_c, r2, c);

            uint64_t Mrc = pmod_mat_entry(tmp, M_r, M_c, r, c);

            pmod_mat_set_entry(tmp, M_r, M_c, r, c, (GFq_t)((Mrc + val * (Mrr == 0)) % MINI_MEDS_P));
          }
        }

        {
          uint64_t val = pmod_mat_entry(tmp, M_r, M_c, r, r);

          if (val == 0)
            goto redo;

          val = GFq_inv((GFq_t)val);

          // normalize
          for (int c = r; c < M_c; c++)
          {
            uint64_t tmp0 = ((uint64_t)pmod_mat_entry(tmp, M_r, M_c, r, c) * val) % MINI_MEDS_P;
            pmod_mat_set_entry(tmp, M_r, M_c, r, c, (GFq_t)tmp0);
          }
        }

        // eliminate
        for (int r2 = r+1; r2 < M_r; r2++)
        {
          uint64_t factor = pmod_mat_entry(tmp, M_r, M_c, r2, r);

          for (int c = r; c < M_c; c++)
          {
            uint64_t tmp0 = pmod_mat_entry(tmp, M_r, M_c, r, c);
            int64_t tmp1 = pmod_mat_entry(tmp, M_r, M_c, r2, c);

            int64_t val = (int64_t)((tmp0 * factor) % MINI_MEDS_P);

            val = tmp1 - val;

            val += MINI_MEDS_P * (val < 0);

            pmod_mat_set_entry(tmp, M_r, M_c,  r2, c, (GFq_t)val);
          }
        }
      }

      return;
    }
  }
}

void print_h_bits(const char *label,
                         const uint8_t *h_packed,
                         int t)
{
    printf("%s: ", label);
    for (int i = 0; i < t; i++) {
        int byte = i >> 3;
        int bit  = i & 7;
        int hi   = (h_packed[byte] >> bit) & 1;
        putchar(hi ? '1' : '0');
    }
    putchar('\n');
}

static inline void store_u16_le(uint8_t out[2], uint16_t x) {
    out[0] = (uint8_t)(x & 0xFFu);
    out[1] = (uint8_t)((x >> 8) & 0xFFu);
}

/* LSB-first bit extraction (same as Sign) */
int get_h_bit(const uint8_t *h_packed, int i) {
    return (h_packed[i >> 3] >> (i & 7)) & 1;
}


/* Parse first t bits from digest, LSB-first within each byte */
void pack_first_t_bits(uint8_t *out, const uint8_t digest[32], int t) {
    int out_bytes = (t + 7) / 8;
    memset(out, 0, (size_t)out_bytes);
    for (int i = 0; i < t; i++) {
        int bit = (digest[i >> 3] >> (i & 7)) & 1;
        out[i >> 3] |= (uint8_t)(bit << (i & 7));
    }
}

void serialize_tensor_u16le(uint8_t *serialize_dst, const pmod_mat_t *T, int n) {
    size_t nn = (size_t)n * (size_t)n * (size_t)n;
    for (size_t i = 0; i < nn; i++) {
        store_u16_le(serialize_dst + 2u*i, (uint16_t)T[i]);
    }
}

