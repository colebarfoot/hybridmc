#ifndef RNG_H
#define RNG_H

void seed_rng(long seed);
void box_muller(double *p, double *q);
double rand_metropolis(void);

#endif
