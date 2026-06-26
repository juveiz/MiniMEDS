#include <stdio.h>
#include <stdint.h>
#include <time.h>

#include "rng.h"
#include "fips202.h"
#include "config.h"
#include "key_gen.h"
#include "sign.h"
#include "verify.h"

#ifndef REPS
#define REPS 500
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

    public_key_t pk;
    secret_key_t sk;
    signature_t sig = {0};

    if (!keygen(&pk, &sk)) {
        fprintf(stderr, "keygen failed\n");
        return 1;
    }

    const uint8_t msg[] = "hello world";
    const size_t msglen = sizeof(msg) - 1;

    if (!sign_sk(&sig, &sk, &pk, msg, msglen)) {
        fprintf(stderr, "sign failed during setup\n");
        return 1;
    }

    if (!verify_pk(&pk, msg, msglen, &sig)) {
        fprintf(stderr, "verify failed during setup\n");
        return 1;
    }

    for (int i = 0; i < REPS; i++) {
        if (!verify_pk(&pk, msg, msglen, &sig)) {
            fprintf(stderr, "verify failed at iter %d\n", i);
            return 1;
        }
    }

    printf("bench_verify ok (%d reps)\n", REPS);
    return 0;
}

