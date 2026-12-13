#ifndef DYNAMICS_H
#define DYNAMICS_H

#include "models.h"
#include "measurements.h"

void run_hmc(const Model *m, void *st, int ntraj, int ntherm, Measurements *meas);
int hmc_accept(double dh);

#endif
