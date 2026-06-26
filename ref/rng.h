#ifndef rng_h
#define rng_h

void randombytes_init(unsigned char *entropy_input, size_t entropy_len);

int randombytes(unsigned char *x, unsigned long long xlen);

#endif

