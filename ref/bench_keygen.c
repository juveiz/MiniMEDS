#include <stdio.h>
#include <stdint.h>
#include <time.h>

#include "rng.h"
#include "fips202.h"
#include "config.h"
#include "key_gen.h"

#ifndef REPS
#define REPS 1000
#endif

static inline uint64_t now_ns(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}

int main(void)
{
    unsigned char entropy[48] = {0};
    uint64_t t = now_ns();

    for (int i = 0; i < 8; i++)
        entropy[i] = (t >> (i * 8)) & 0xff;

    randombytes_init(entropy, sizeof(entropy));

    for (int i = 0; i < REPS; i++) {
        public_key_t pk;
        secret_key_t sk;

        if (!keygen(&pk, &sk)) {
            fprintf(stderr, "keygen failed at iter %d\n", i);
            return 1;
        }
    }

    printf("bench_keygen ok (%d reps)\n", REPS);
    return 0;
}

