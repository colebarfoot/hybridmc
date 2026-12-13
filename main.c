/**
 * Author: Cole Barfoot
 * Date: 02-10-2026
 *
 * Description:
 **/

#include "src/types.h"
#include "src/rng.h"
#include "src/dynamics.h"
#include "src/fft.h"
#include "src/analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define NTHERM 1000
#define NTRAJ (int)1e4

double mean(double *x, int n);

int main(void)
{
    seed_rng();

    // set simulation params
    SpinParams sp = { .beta = 0.3, .nside = 4, .h = 0.1, .nsteps = 10 };
    const Model *m = &plain_spin;
    
    void *st = m->init(&sp);
    Measurements meas = meas_alloc(m, NTRAJ);
    
    // reversibility(...);
    
    run_hmc(m, st, NTHERM, NTRAJ, &meas);
    
    double dhexp = 0.0;
    for (int t = 0; t < NTRAJ; t++)
        dhexp += exp(-meas.dh[t]);
    
    printf("model:      %s\n", m->name);
    printf("acceptance: %.3f\n", (double)meas.acc/NTRAJ);
    printf("<e^{-dh}>:  %.5f\n", dhexp/NTRAJ);
    for (int i = 0; i < meas.nobs; i++) 
        printf("<%s>: %.4e\n", meas.name[i], mean(meas.data[i], NTRAJ));

    meas_write("data/plain_spin.dat", &meas);
    
    meas_free(&meas);
    m->free(st);

    return 0;
}

double mean(double *x, int n)
{
    double sum = 0.0;
    for (int i = 0; i < n; i++)
        sum += x[i];
    return sum / n;
}
