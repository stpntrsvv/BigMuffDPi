#pragma once
#include <stdint.h>

enum { NQ=13, NX=20, WIDTH=NQ+1+NX, BLOCK=32, LENGTH=4800 };
typedef struct {
    uint32_t nq, nx, end_a, end_b;
    float laws[NQ][6];
    float map[NQ+NX+1][WIDTH];
} model_t;

typedef struct {
    float history[NX], older[NX], q[NQ];
    uint32_t corrections, evaluations, shortened;
} state_t;

int process(const model_t *m, state_t *s, unsigned split, const float *x, float *y, int n);
