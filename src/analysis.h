#ifndef ANALYSIS_H
#define ANALYSIS_H

#include "types.h"
#include "dynamics.h"

// ----- typedef -----

// observable statistics
typedef struct {
    double avg;
    double std;
    double tau;
    int m;
    double dtau;
    double err;
} Estimate;

// histogram data
typedef struct {
    long nhist;
    double max;
    double min;
    double w;
    cmplx *hist;
} Hist;

// ----- analysis -----
double latt_avg(int n, double *x);
void hist_count(int n, int nbins, double min, Hist *h, double *x);
void hist_norm(int nbins, Hist *h);
double tau_int(int n, double *x, int *mp);
double covariance(int n, double *x, int a, double obs_avg);
Estimate analyse(int n, double *x);

#endif
