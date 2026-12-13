#ifndef MODELS_H
#define MODELS_H

#include "types.h"
#include "matrix.h"

typedef struct { 
    const char *name;
    double (*f)(void *state);
} ObsDef;

typedef struct {
    const char *name;

    void *(*init)(void *params);
    void (*free)(void *state);

    int (*update)(void *state, double *dh);
    void (*fix)(void *state);

    const ObsDef *obs;
    int nobs;
} Model;

typedef struct { double omega2; double h; int nsteps; } QMParams;
typedef struct { double beta; int nside; double h; int nsteps; } SpinParams;

extern const Model plain_spin;

#endif
