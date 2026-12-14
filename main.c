/**
 * Author: Cole Barfoot
 * Date: 02-10-2026
 *
 * Description:
 **/

#include "rng.h"
#include "hmc.h"
#include "stats.h"
#include "obs.h"
#include "io.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NTHERM 1000
#define NTRAJ 10000

static void print_stats(const char *name, Stats s);

int main(void)
{
    seed_rng();

    // set simulation params
    SpinParams sp = { .beta = 0.3, .nside = 4, .h = 0.1, .nsteps = 10 };
    const Model *m = &plain_spin;
    
    void *st = m->init(&sp);
    ObsTable run = obs_alloc(m->obs, m->nobs, st, NTRAJ);
    
    // reversibility(...);
    
    run_hmc(m, st, NTHERM, NTRAJ, &run);
    
    
    printf("model:      %s\n", m->name);
    printf("acceptance: %.3f\n", (double)run.acc/NTRAJ);

    double *dhexp = malloc(NTRAJ * (sizeof *dhexp));
    for (int t = 0; t < NTRAJ; t++)
        dhexp[t] = exp(-run.dh[t]);
    print_stats("<e^{-dh}>", stats(dhexp, NTRAJ));
    free(dhexp);

    printf("\n");
    for (int i = 0; i < run.nspec; i++) {
        const ObsSpec *sp_i = &run.spec[i];
        if (sp_i->ncols != 1)
            continue;
        print_stats(run.name[sp_i->col0],
                stats(run.data[sp_i->col0], sp_i->nrows));
    }

    obs_write(&run, "data/o3");
    
    obs_free(&run);
    m->free(st);

    return 0;
}

static void print_stats(const char *name, Stats s)
{
    printf("%-12s %12.5e ± %.2e    tau = %6.2f ± %.2f\n",
            name, s.mean, s.err, s.tau, s.tau_err);
}
