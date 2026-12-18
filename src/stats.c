/**
 * Author: Cole Barfoot
 * Date: 14-12-2026
 *
 * Description:
 *   Statistical analysis of Monte Carlo time series: mean, variance,
 *   normalised autocorrelation function, integrated autocorrelation time
 *   with automatic windowing, and errors on the mean and on tau
 *   (Madras-Sokal). 
 *
 *   stats() bundles stats for one series (an array of doubles).
 **/

#include "stats.h"
#include <stdio.h>
#include <math.h>

// stats helpers
static double autocov(const double *x, int n, int a, double xbar);

// calculate scalar observable statistics
Stats stats(const double *x, int n)
{
    Stats st;

    st.mean = mean(x, n);
    st.var = variance(x, n);

    int window;
    st.tau = tau_int(x, n, &window);
    st.err = mean_err(st.var, st.tau, n);
    st.tau_err = tau_err(st.tau, window, n);

    return st;
}

// mean of an array of doubles
double mean(const double *x, int n)
{
    double mean = 0.0;
    for (int i = 0; i < n; i++)
        mean += x[i]/n;

    return mean ;
}

// variance of an array of doubles
double variance(const double *x, int n)
{
    double xbar = mean(x, n);

    double s = 0.0;
    for (int i = 0; i < n; i++)
        s += (x[i] - xbar)*(x[i] - xbar);

    return s/n;
}

// autocovariance helper of array of doubles
static double autocov(const double *x, int n, int a, double xbar)
{
    double sum = 0.0;

    for (int i = 0; i < (n-a); i++)
        sum += (x[i] - xbar)*(x[i+a] - xbar);

    return sum/(n-a);
}

// autocorrelation function of an array of doubles
void autocorr(const double *x, int n, double *rho, int len)
{
    double xbar = mean(x, n);

    double gamma0 = autocov(x, n, 0, xbar);

    for (int t = 0; t < len; t++)
        rho[t] = autocov(x, n, t, xbar)/gamma0;
}

// integrated autocorrelation time of an array of 
// doubles
double tau_int(const double *x, int n, int *window)
{
    double xbar = mean(x, n);

    double gamma0 = autocov(x, n, 0, xbar);

    if (gamma0 <= 0.0) {
        *window = 0;
        return 0.5;
    }

    int m;
    double tau = 0.5;

    for (m = 1; m < n/2; m++) {
        tau += autocov(x, n, m, xbar)/gamma0;
        if (m >= 4.0*tau + 1.0)
            break;
    }

    if (m == n/2) {
        fprintf(stderr, "integrated autocorrelation time not converged\n");
        *window = m;
        return NAN;
    }

    *window = m;

    return tau;
}

// error on the mean taking integrated 
// autocorrelation time into account
double mean_err(double var, double tau, int n)
{
    return sqrt(2.0*tau*var/n);
}

// error on integrated autocorrelation time
double tau_err(double tau, int window, int n)
{
    return sqrt((4.0*window + 2.0)/n) * tau;
}
