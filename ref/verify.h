#ifndef __VERIFY_H
#define __VERIFY_H

int verify_pk(const public_key_t *pk,
              const uint8_t *msg, size_t msglen,
              const signature_t *sig);

#endif

