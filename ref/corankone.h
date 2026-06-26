#ifndef __RANKONE_H
#define __RANKONE_H

#include <time.h>

#include "config.h"
#include "matrixmod.h"

typedef struct {
    double scan_sec;
} timing_acc_t;

double now_sec(void);

//inline double now_sec(void){
//    return (double)clock() / (double)CLOCKS_PER_SEC;
//}

int flv_sampler_ct(const pmod_mat_t *basis, GFq_t *u_out, int trials, timing_acc_t *acc, int n);

#endif

