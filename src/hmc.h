#ifndef HMC_H
#define HMC_H

#include "models.h"
#include "obs.h"

void run_hmc(const Model *m, void *st, int ntherm, int ntraj, ObsTable *run);

int hmc_accept(double dh);

#endif
