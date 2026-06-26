#ifndef __SIGN_H
#define __SIGN_H

typedef struct {
    uint8_t h_packed[(MINI_MEDS_T + 7) / 8];
    GFq_t   mu[MINI_MEDS_T * N];
} signature_t;


int sign_sk(signature_t *sig_out,
            const secret_key_t *sk,
            const public_key_t *pk,
            const uint8_t *msg, size_t msglen);

#endif

