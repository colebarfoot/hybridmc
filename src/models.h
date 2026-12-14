#ifndef MODELS_H
#define MODELS_H

#include "obs.h"

typedef struct {
    const char *name;

    void *(*init)(void *params);
    void (*free)(void *state);

    int (*update)(void *state, double *dh);
    void (*fix)(void *state);

    const ObsDef *obs;
    int nobs;
} Model;

typedef struct { 
    double omega2; 
    int nsites; 

    double h; 
    int nsteps; 

    int nbins;
    double xmin;
    double xmax;
} QMParams;

typedef struct { 
    double beta; 
    int nside; 

    double h; 
    int nsteps; 
} SpinParams;

extern const Model plain_qm;
extern const Model fa_qm;
extern const Model plain_spin;

#endif
