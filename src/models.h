#ifndef MODELS_H
#define MODELS_H

#include "obs.h"
#include <stddef.h>

#define ARRAY_LEN(a) ((int)(sizeof (a) / sizeof (a)[0]))

typedef enum { P_INT, P_DOUBLE } ParamType;

typedef struct {
    const char *name;
    ParamType type;
    size_t offset;
} ParamDef;

typedef struct {
    const char *name;

    void *(*init)(void *params);
    void (*free)(void *state);

    int (*update)(void *state, double *dh);
    void (*fix)(void *state);

    const ObsDef *obs;
    int nobs;

    const ParamDef *params;
    int nparams;
    size_t psize;
    const void *pdefault;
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

typedef struct {
    double beta;
    int nside;

    double h;
    int nsteps;

    double mass2;

    int accel;
} FASpinParams;

extern const Model fa_spin;
extern const Model plain_qm;
extern const Model fa_qm;
extern const Model plain_spin;

#endif
