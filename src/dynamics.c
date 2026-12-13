#include "dynamics.h"
#include "types.h"
#include "fft.h"
#include "rng.h"
#include "analysis.h"
#include "models.h"
#include "measurements.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

void run_hmc(const Model *m, void *st, int ntherm, int ntraj, Measurements *meas)
{
    for (int t = 0; t < ntherm + ntraj; t++){
        double dh;
        
        int acc = m->update(st, &dh);

        if (m->fix && t % 100 == 0)
            m->fix(st);

        if (t < ntherm) 
            continue;

        int k = t - ntherm;
        meas->dh[k] = dh;
        meas->acc  += acc;

        for (int i = 0; i < m->nobs; i++)
            meas->data[i][k] = m->obs[i].f(st);
    }
}

int hmc_accept(double dh)
{
    double r = rand_metropolis();
    if (exp(-dh) > r)
        return 1;
    return 0;
}
