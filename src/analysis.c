#include "types.h"
#include "dynamics.h"
#include "analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// ----- analysis -----


// allocate memory for a histogram
static Hist hist_alloc(int nbins, double max, double min)
{
    Hist h;

    h.nhist = 0;
    h.max = max;
    h.min = min;
    h.w = (max-min)/nbins;
    h.hist = calloc(nbins, sizeof *h.hist);

    return h;
}

static void hist_free(Hist *h)
{
    free(h->hist);
}

// returns average value of observable over lattice
double latt_avg(int n, double *x)
{
    double avg = 0.0;
    for (int i = 0; i < n; i++)
        avg += x[i]/n;

    return avg;
}

// bins values of an observable for some configuration
void hist_count(int n, int nbins, double min, Hist *h, double *x)
{
    for (int i = 0; i < n; i++) {
        int b = (int)floor((creal(x[i])-min)/h->w);
        if (b >= 0 && b < nbins)
            h->hist[b] += 1.0;
        h->nhist++;
    }
}

// normalises histogram
void hist_norm(int nbins, Hist *h)
{
    double x_norm = h->w * (double)h->nhist;
    for (int i = 0; i < nbins; i++)
        h->hist[i] /= x_norm;
}

// integrated autocorrelation time from Joseph
double tau_int(int n, double *x, int *mp)
{
    double avg = latt_avg(n, x);

    int m = *mp;
    double gamma0 = covariance(n, x, 0, avg);
    double tau = 0.5;
    for (m = 1; m < n; m++) {
        tau += covariance(n, x, m, avg)/gamma0;
        if (m >= 4.0*tau + 1.0)
            break;
    }

    *mp = m;

    return tau;
}

double covariance(int n, double *x, int a, double avg)
{
    double sum = 0.0;
    for (int i = 0; i < (n-a); i++)
        sum += (x[i] - avg)*(x[i+a] - avg);
    return sum/(n-a);
}

Estimate analyse(int n, double *x)
{
    Estimate est;
 
    est.avg = latt_avg(n, x);

    double avg2 = 0.0;
    for (int i = 0; i < n; i++) {
        avg2 += x[i]*x[i];
    }
    avg2 /= n;

    est.std = sqrt((avg2 - est.avg*est.avg)/n);

    est.tau = tau_int(n, x, &est.m);
    est.dtau = sqrt((4.0*est.m + 2.0)/n) * est.tau;
    est.err = est.std * sqrt(2.0*est.tau);

    return est;
}
