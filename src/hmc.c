/**
 * Author: Cole Barfoot
 * Date: 12-11-2026
 *
 * Description:
 *   Model-independent HMC driver. run_hmc() calls the model's update for
 *   ntherm thermalisation trajectories and then ntraj production 
 *   trajectories, recording dH, the acceptance count, and the requested 
 *   observables, calling the model's fix periodically. 
 *
 *   hmc_accept() is the Metropolis accept/reject step on dH.
 **/

#include "hmc.h"
#include "rng.h"
#include <math.h>

// main hmc loop
void run_hmc(const Model *m, void *st, int ntherm, int ntraj, ObsTable *run)
{
    // loop over ntherm thermalisation trajectories
    // and ntraj production trajectories
    for (int t = 0; t < ntherm + ntraj; t++){
        double dh;
        
        // perform hmc update
        int acc = m->update(st, &dh);
    
        // perform fix every 100 steps if 
        // model requires it
        if (m->fix && t % 100 == 0)
            m->fix(st);
        
        // do no measurements if thermalising
        if (t < ntherm) 
            continue;
        
        // perform measurements
        int k = t - ntherm;
        run->dh[k] = dh;
        run->acc  += acc;
        obs_record(run, st, k);
    }
}

// update metropolis step 
int hmc_accept(double dh)
{
    double r = rand_metropolis();
    if (exp(-dh) > r)
        return 1;
    return 0;
}
