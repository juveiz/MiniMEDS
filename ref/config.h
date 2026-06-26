#ifndef __CONFIG_H
#define __CONFIG_H

#if LEVEL==1
  #define N 25
  #define MM 9
  #define MINI_MEDS_T 128
#endif

#if LEVEL==3
  #define N 34
  #define MM 11
  #define MINI_MEDS_T 192
#endif

#if LEVEL==5
  #define N 44
  #define MM 12
  #define MINI_MEDS_T 256
#endif


#define D N
#define NUM_PTS (D+1)
#define MAX_ROOTS N

#define FLV_TRIALS 128
#define MAX_TRIES_PER_I 2048


#define MINI_MEDS_P 4093

typedef uint16_t GFq_t;

#define GFq_bits 12
#define GFq_bytes 2


#endif

