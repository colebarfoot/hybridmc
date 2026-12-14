#include "models.h"
#include "fft.h"
#include "rng.h"
#include "hmc.h"
#include "stats.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct {
    double omega2;
    int nsites;
    double h;
    int nsteps;

    cmplx *x;
    cmplx *p;

    cmplx *pi;

    cmplx *x_prev;
    cmplx *force;
} AQMState;

static inline int idxp(int i, int n) { return (i+1) % n; }
static inline int idxm(int i, int n) { return (i-1+n) % n; }

static int fa_qm_update(void *state, double *dh);
static void traj(AQMState *st);
static void force(AQMState *st);
static double ham(AQMState *st);
static void sample(AQMState *st);

static void xbar(const void *state, double *out);
static void x2bar(const void *state, double *out);

static void *fa_qm_init(void *params);
static void fa_qm_free(void *state);
static void cold_start(AQMState *st);

static inline double D(AQMState *st, int k);

static const ObsDef fa_qm_obs[] = {
    { "xbar",  NULL, xbar },
    { "x2bar", NULL, x2bar },
};

const Model fa_qm = {
    .name = "fa_qm",
    .init = fa_qm_init,
    .free = fa_qm_free,
    .update = fa_qm_update,
    .fix = NULL,
    .obs = fa_qm_obs,
    .nobs = (sizeof fa_qm_obs) / (sizeof fa_qm_obs[0]),
};

static int fa_qm_update(void *state, double *dh)
{
    AQMState *st = state;

    sample(st);

    double hi = ham(st);

    memcpy(st->x_prev, st->x, st->nsites * (sizeof *st->x));

    traj(st);

    double hf = ham(st);

    *dh = hf - hi;
    if (hmc_accept(*dh))
        return 1;

    memcpy(st->x, st->x_prev, st->nsites * (sizeof *st->x));

    return 0;
}

static void traj(AQMState *st)
{
    int n = st->nsites;

    double h = st->h;
    
    // initial step
    force(st);
    for (int i = 0; i < n; i++)
        st->p[i] += -0.5*h*st->force[i];

    // stepping through..
    for (int step = 1; step <= st->nsteps; step++) {
        fft(st->x, st->nsites, FFT_FORWARD);
        fft(st->p, st->nsites, FFT_FORWARD);
        for (int k = 0; k < n; k++)
            st->x[k] += h*st->p[k]/D(st, k);
        fft(st->x, st->nsites, FFT_INV);
        fft(st->p, st->nsites, FFT_INV);
        force(st);
        double c = (step == st->nsteps) ? 0.5 : 1.0;
        for (int i = 0; i < n; i++)
            st->p[i] += -c*h*st->force[i];
    }
}

static void force(AQMState *st)
{
    int n = st->nsites;

    for (int i = 0; i < n; i++) {
        cmplx d2 = st->x[idxp(i, n)] - 2.0*st->x[i] + st->x[idxm(i, n)];
        st->force[i] = -1.0*d2 + st->omega2*st->x[i];
    }
}

static double ham(AQMState *st)
{
    int n = st->nsites;

    double tot = 0.0;
    
    fft(st->p, st->nsites, FFT_FORWARD);

    for (int i = 0; i < n; i++) {
        double kin = 0.5*creal(st->p[i]*conj(st->p[i]))/(n*D(st, i));
        
        double xi  = creal(st->x[i]);
        double xip = creal(st->x[idxp(i, n)]);

        double dx = xi - xip;

        double pot = 0.5*(dx*dx + st->omega2*xi*xi);

        tot += kin + pot;
    }

    fft(st->p, st->nsites, FFT_INV);
    
    return tot;
}

static void sample(AQMState *st)
{
    int n = st->nsites;

    double p, q; 

    for (int i = 0; i < n/2; i++) {
        box_muller(&p, &q);
        st->pi[i] = sqrt(n * D(st, i)) * p;
        st->pi[i+(n/2)] = sqrt(n * D(st, i+(n/2))) * q;
    }

    st->p[0] = st->pi[0];
    st->p[n/2] = st->pi[n/2];

    for (int k = 1; k < n/2; k++) {
        st->p[k] = (st->pi[k] + I * st->pi[n-k])/sqrt(2.0);
        st->p[n-k] = conj(st->p[k]);
    }

    fft(st->p, st->nsites, FFT_INV);
}

static void xbar(const void *state, double *out)
{
    const AQMState *st = state;
    
    double s = 0.0;
    for (int i = 0; i < st->nsites; i++) 
        s += creal(st->x[i]);

    out[0] = s / st->nsites;
}

static void x2bar(const void *state, double *out)
{
    const AQMState *st = state;
    
    double s = 0.0;
    for (int i = 0; i < st->nsites; i++) {
        double xi = creal(st->x[i]);
        s += xi*xi;
    } 

    out[0] = s / st->nsites;
}

static void *fa_qm_init(void *params)
{
    QMParams *qp = params;
    AQMState *st = malloc(sizeof *st);

    st->omega2 = qp->omega2;
    st->nsites = qp->nsites;
    st->h = qp->h;
    st->nsteps = qp->nsteps;

    st->x = malloc(st->nsites * (sizeof *st->x));
    st->p = malloc(st->nsites * (sizeof *st->p));
    st->pi = malloc(st->nsites * (sizeof *st->pi));
    st->x_prev = malloc(st->nsites * (sizeof *st->x_prev));
    st->force = malloc(st->nsites * (sizeof *st->force));
    
    phase_init(st->nsites);

    cold_start(st);

    return st;
}

static void fa_qm_free(void *state)
{
    AQMState *st = state;
    free(st->x);
    free(st->p);
    free(st->pi);
    free(st->x_prev);
    free(st->force);
    free(st);
}

static void cold_start(AQMState *st)
{
    for (int i = 0; i < st->nsites; i++)
        st->x[i] = 0.0;
}


static inline double D(AQMState *st, int k)
{
    double s = sin((M_PI*k) / st->nsites);
    return 4.0*s*s + st->omega2;
}
