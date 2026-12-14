#include "hmc.h"
#include "rng.h"
#include <math.h>

void run_hmc(const Model *m, void *st, int ntherm, int ntraj, ObsTable *run)
{
    for (int t = 0; t < ntherm + ntraj; t++){
        double dh;
        
        int acc = m->update(st, &dh);

        if (m->fix && t % 100 == 0)
            m->fix(st);

        if (t < ntherm) 
            continue;

        int k = t - ntherm;
        run->dh[k] = dh;
        run->acc  += acc;
        obs_record(run, st, k);
    }
}

int hmc_accept(double dh)
{
    double r = rand_metropolis();
    if (exp(-dh) > r)
        return 1;
    return 0;
}
