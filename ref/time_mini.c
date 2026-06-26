#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#include "rng.h"
#include "fips202.h"

#include "config.h"

#include "key_gen.h"
#include "sign.h"
#include "verify.h"

/* -------- timing helpers -------- */
static inline uint64_t now_ns(void)
{
  struct timespec ts;
  /* CLOCK_MONOTONIC is stable for benchmarking durations. */
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}

static inline uint64_t cpucycles(void) {
  uint64_t result;

  __asm__ volatile ("rdtsc; shlq $32,%%rdx; orq %%rdx,%%rax"
    : "=a" (result) : : "%rdx");

  return result;
}

void print_array(char *label, uint64_t *data, size_t len)
{
  printf("%s: [%.3f", label, (double)data[0]/1e6);
  for (size_t i = 1; i < len; i++)
    printf(", %.3f", (double)data[i]/1e6);
  printf("]\n");
}

int cmp_uint64(const void *a, const void *b) {
    uint64_t ua = *(const uint64_t *)a;
    uint64_t ub = *(const uint64_t *)b;

    if (ua < ub) return -1;
    if (ua > ub) return 1;
    return 0;
}

static inline double ns_to_ms(uint64_t ns) { return (double)ns / 1e6; }

#define REP 11

int main(void)
{
  unsigned char entropy[48] = {0};

  uint64_t t_keygen[REP];
  uint64_t t_sign[REP];
  uint64_t t_verify[REP];

  for (int rep = 0; rep < REP; rep++)
  {
    uint64_t t = now_ns();

    for (int i = 0; i < 8; i++)
      entropy[i] = (t >> (i*8)) & 0xff;

    randombytes_init(entropy, sizeof(entropy));

    printf("test: N=%d, p=%d, t=%d    seed=%lu\n", N, MINI_MEDS_P, MINI_MEDS_T, t);
    printf("signature size: %lu\n", sizeof(signature_t));

    public_key_t pk;
    secret_key_t sk;

    /* key gen */
    uint64_t t0 = now_ns();
    if (!keygen(&pk, &sk)) {
        printf("keygen failed\n");
        return 1;
    }
    t_keygen[rep] = now_ns() - t0;
    printf("keygen ok\n");
    printf("keygen time: %.3f ms\n", (double)(t_keygen[rep]) / 1e6);


    /* message */
    const uint8_t msg[] = "hello world";
    const size_t msglen = sizeof(msg) - 1;


    /* sign */
    signature_t sig = {0};
    t0 = now_ns();
    int ok = sign_sk(&sig, &sk, &pk, msg, msglen);
    t_sign[rep] = now_ns() - t0;
    if (!ok) {
      printf("sign_sk failed\n");
      return 1;
    }
    printf("sign ok\n");
    printf("sign time: %.3f ms\n", (double)(t_sign[rep]) / 1e6);


    /* verify */
    t0 = now_ns();
    int v = verify_pk(&pk, msg, msglen, &sig);
    t_verify[rep] = now_ns() - t0;
    if (v) {
      printf("verify: ACCEPT\n");
    } else {
      printf("verify: REJECT\n");
      return 2;
    }

    printf("verify time: %.3f ms\n", (double)(t_verify[rep]) / 1e6);
    printf("\n");
  }

  qsort(t_keygen, REP, sizeof(uint64_t), cmp_uint64);
  qsort(t_sign,   REP, sizeof(uint64_t), cmp_uint64);
  qsort(t_verify, REP, sizeof(uint64_t), cmp_uint64);

  print_array("keygen", t_keygen, REP);
  print_array("sign  ", t_sign  , REP);
  print_array("verify", t_verify, REP);
  printf("\n");

  printf("%i runs\n\n", REP);

  printf("Level %d\n", LEVEL);
  printf("n=%d, n'=%d, p=%d, t=%d\n\n", N, MM, MINI_MEDS_P, MINI_MEDS_T);

  printf("median time:\n\n");

  printf("keygen: %8.3f ms\n", (double)(t_keygen[(REP-1)>>1]) / 1e6);
  printf("sign:   %8.3f ms\n", (double)(t_sign[(REP-1)>>1]  ) / 1e6);
  printf("verify: %8.3f ms\n", (double)(t_verify[(REP-1)>>1]) / 1e6);
  printf("\n");
}

