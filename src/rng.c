/**
 * Author: Cole Barfoot
 * Date: 12-11-2026
 *
 * Description:
 *   Random numbers. 
 *
 *   Seeds drand48, generates pairs of independent Gaussians by the 
 *   Box-Muller method (for momentum refresh) and uniform numbers 
 *   for the Metropolis test.
 **/

#include "rng.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

void seed_rng(long seed)
{
    // initialise rng
    srand48(seed);
    printf("rng seed: %ld\n", seed);
}

// gaussian random number generator
// using box muller algorithm
void box_muller(double *p, double *q)
{
    double r, s;

    // uniform random numbers in (0,1]
    r = 1.0 - drand48();
    s = 1.0 - drand48();

    // gaussian random numbers 
    // with weights proportional to e^{-p^2/2} and e^{-q^2/2}
    *p = sqrt(-2.0*log(r)) * sin(2.0*M_PI*s);
    *q = sqrt(-2.0*log(r)) * cos(2.0*M_PI*s);
}

// update metropolis step 
int hmc_accept(double dh)
{
    double r = rand_metropolis();
    if (exp(-dh) > r)
        return 1;
    return 0;
}

// generate random number for metropolis step
double rand_metropolis(void)
{
    return 1.0 - drand48();
}
