#include "fips202.h"
#include "rng.h"

keccak_state shake;

void randombytes_init(unsigned char *entropy_input, size_t entropy_len)
{
  shake256_absorb_once(&shake, entropy_input, entropy_len);
}

int randombytes(unsigned char *x, unsigned long long xlen)
{
  shake256_squeeze(x, xlen, &shake);

  return 0;
}

