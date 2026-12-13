#ifndef MEASUREMENTS_H
#define MEASUREMENTS_H

#include "models.h"

typedef struct {
    int nobs;
    int ntraj;
    const char **name;
    double **data;
    double *dh;
    long acc;
} Measurements;

Measurements meas_alloc(const Model *m, int ntraj);
void meas_free(Measurements *meas);
void meas_write(const char *file, Measurements *meas);

#endif
