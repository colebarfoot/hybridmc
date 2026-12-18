#ifndef STATS_H 
#define STATS_H

typedef struct {
    double mean;
    double var;
    double tau;
    double err;
    double tau_err;
} Stats;

Stats stats(const double *x, int n);

double mean(const double *x, int n);
double variance(const double *x, int n);
void autocorr(const double *x, int n, double *rho, int len);
double tau_int(const double *x, int n, int *window);

double mean_err(double var, double tau, int n);
double tau_err(double tau, int window, int n);

#endif
