#include <stdio.h>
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

static inline double ns_to_ms(uint64_t ns) { return (double)ns / 1e6; }

int main(void)
{
  unsigned char entropy[48] = {0};

  uint64_t t = now_ns();

  for (int i = 0; i < 8; i++)
    entropy[i] = (t >> (i*8)) & 0xff;

  randombytes_init(entropy, sizeof(entropy));


//  for (int rep = 0; rep < 1; rep++)
  for (int rep = 0; rep < 2; rep++)
  {
    printf("test: N=%d, p=%d, t=%d\n", N, MINI_MEDS_P, MINI_MEDS_T);
    printf("signature size: %lu\n", sizeof(signature_t));

    public_key_t pk;
    secret_key_t sk;

    /* key gen */
    uint64_t t0 = now_ns();
    if (!keygen(&pk, &sk)) {
        printf("keygen failed\n");
        return 1;
    }
    uint64_t t1 = now_ns();
    printf("keygen ok\n");
    printf("keygen time: %.3f ms\n", (double)(t1 - t0) / 1e6);


//    for (int sigs = 0; sigs < 1; sigs++)
    for (int sigs = 0; sigs < 2; sigs++)
    {
      /* message */
      const uint8_t msg[] = "hello world";
      const size_t msglen = sizeof(msg) - 1;


      /* sign */
      signature_t sig = {0};
      t0 = now_ns();
      int ok = sign_sk(&sig, &sk, &pk, msg, msglen);
      t1 = now_ns();
      if (!ok) {
        printf("sign_sk failed\n");
        return 1;
      }
      printf("sign ok\n");
      printf("sign time: %.3f ms\n", (double)(t1 - t0) / 1e6);


      /* verify */
      t0 = now_ns();
      int v = verify_pk(&pk, msg, msglen, &sig);
      t1 = now_ns();
      if (v) {
        printf("verify: ACCEPT\n");
      } else {
        printf("verify: REJECT\n");
        return 2;
      }
      printf("verify time: %.3f ms\n", (double)(t1 - t0) / 1e6);

      const uint8_t msg2[] = "Hello world";
      v = verify_pk(&pk, msg2, msglen, &sig);
      if (v) {
        printf("modified verify: ACCEPT -> MUST REJECT!\n");
        return 2;
      } else {
        printf("modified verify: REJECT -> OK\n");
      }

      ((uint8_t*)&sig)[0] += 1;
      v = verify_pk(&pk, msg, msglen, &sig);
      if (v) {
        printf("modified verify: ACCEPT -> MUST REJECT!\n");
        return 2;
      } else {
        printf("modified verify: REJECT -> OK\n");
      }
    }

  }
}

