/**
 * Author: Cole Barfoot
 * Date: 14-12-2026
 *
 * Description:
 *   Fourier-accelerated HMC for the 1D quantum harmonic 
 *   oscillator. Same physics and observables as plain_qm.
 *
 *   Registered as fa_qm.
 **/

#include "models.h"
#include "fft.h"
#include "rng.h"
#include "hmc.h"
#include "stats.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* fa qm model 'state':
 *  - free param (omega2), 
 *  - lattice size (note: 1d lattice)
 *  - molecular dynamics settings
 *  - complex position array
 *  - complex conjugate momentum array
 *  - complex temporary sampling array
 *  - complex previous config array
 *  - complex force array
 */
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
} FAQMState;

// molecular dynamics
static int fa_qm_update(void *state, double *dh);
static void traj(FAQMState *st);
static void force(FAQMState *st);
static void sample(FAQMState *st);

// hamiltonian
static double ham(FAQMState *st);

// observables
static void xbar(const void *state, double *out);
static void x2bar(const void *state, double *out);

// fa qm state
static void *fa_qm_init(void *params);
static void fa_qm_free(void *state);
static void cold_start(FAQMState *st);

// fourier acceleration helpers
static inline double D(FAQMState *st, int k);

// periodic boundary condition helpers
static inline int idxp(int i, int n) { return (i+1) % n; }
static inline int idxm(int i, int n) { return (i-1+n) % n; }

/* list of observables with associated
 * functions
 *
 * note: scalar observables have NULL
 * column functions */
static const ObsDef fa_qm_obs[] = {
    { "xbar",  NULL,       xbar  },
    { "x2bar", NULL,       x2bar },
};

// default parameters
static const QMParams fa_qm_defaults = {
    .omega2 = 0.3,
    .nsites = 128,
    .h      = 0.1,
    .nsteps = 10,
};

// list of parameter keywords with associated
// type (either int or double) and memory 
// position within struct
static const ParamDef fa_qm_params[] = {
    { "omega2", P_DOUBLE, offsetof(QMParams, omega2) },
    { "nsites", P_INT,    offsetof(QMParams, nsites) },
    { "h",      P_DOUBLE, offsetof(QMParams, h)      },
    { "nsteps", P_INT,    offsetof(QMParams, nsteps) },
};

/* model definition (only public signature):
 *  - model name
 *  - fa_qm 'state' initialise function
 *  - fa_qm 'state' free function
 *  - fa_qm hmc configuration update function
 *  - NULL fix function (not required)
 *  - list of fa_qm observables
 *  - number of fa_qm observables
 *  - list of fa_qm parameters
 *  - number of fa_qm parameters
 *  - size of fa_qm parameter struct
 *  - default fa_qm parameters 
 */
const Model fa_qm = {
    .name = "fa_qm",

    .init   = fa_qm_init,
    .free   = fa_qm_free,
    .update = fa_qm_update,
    .fix    = NULL,

    .obs  = fa_qm_obs,
    .nobs = (sizeof fa_qm_obs) / (sizeof fa_qm_obs[0]),

    .params   = fa_qm_params,
    .nparams  = ARRAY_LEN(fa_qm_params),
    .psize    = sizeof(QMParams),
    .pdefault = &fa_qm_defaults,
};

// fa qm hmc configuration update
static int fa_qm_update(void *state, double *dh)
{
    FAQMState *st = state;
    
    // sample conjugate momentun
    sample(st);
    
    // calculate initial hamiltonian
    double hi = ham(st);
    
    // save initial configuration
    memcpy(st->x_prev, st->x, st->nsites * (sizeof *st->x));

    // perform molecular dynamics trajectory
    traj(st);
    
    // calculate final hamiltonian
    double hf = ham(st);
    
    // metropolis step
    *dh = hf - hi;
    if (hmc_accept(*dh))
        return 1;
    
    // recover initial config if rejection
    memcpy(st->x, st->x_prev, st->nsites * (sizeof *st->x));

    return 0;
}

// fa qm molecular dynamics trajectory
static void traj(FAQMState *st)
{
    int n = st->nsites;

    double h = st->h;
    
    // initial step
    force(st);
    for (int i = 0; i < n; i++)
        st->p[i] += -0.5*h*st->force[i];

    // stepping through...
    //
    // note: fourier acceleration procedure
    // requires two fft pairs for each full
    // position update 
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

// fa qm force
static void force(FAQMState *st)
{
    int n = st->nsites;

    for (int i = 0; i < n; i++) {
        // d2 is the 1d discrete laplacian acting on x
        cmplx d2 = st->x[idxp(i, n)] - 2.0*st->x[i] + st->x[idxm(i, n)];
        st->force[i] = -1.0*d2 + st->omega2*st->x[i];
    }
}

// fa qm hamiltonian
static double ham(FAQMState *st)
{
    int n = st->nsites;

    double tot = 0.0;
    
    // evaluate kinetic portion of hamiltonian
    // in momentum space where D is diagonal
    //
    // note: hamiltonian calculation requires
    // one fft pair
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

// fa qm sample conjugate momentum
static void sample(FAQMState *st)
{
    int n = st->nsites;

    double p, q; 
    
    // sample conjugate momentum in momentum
    // space from gaussian with mean zero
    // and variance=n*D
    //
    // note: sample in momentum space where 
    // D is diagonal
    for (int i = 0; i < n/2; i++) {
        box_muller(&p, &q);
        st->pi[i] = sqrt(n * D(st, i)) * p;
        st->pi[i+(n/2)] = sqrt(n * D(st, i+(n/2))) * q;
    }
    
    // reorder sampled momenta to ensure
    // momenta are real when inverse transformed
    // into position space
    st->p[0] = st->pi[0];
    st->p[n/2] = st->pi[n/2];
    for (int k = 1; k < n/2; k++) {
        st->p[k] = (st->pi[k] + I * st->pi[n-k])/sqrt(2.0);
        st->p[n-k] = conj(st->p[k]);
    }

    fft(st->p, st->nsites, FFT_INV);
}

// average of position over lattice
static void xbar(const void *state, double *out)
{
    const FAQMState *st = state;
   
    // note: doing sum directly is more 
    // efficient than storing in temporary
    // array
    double s = 0.0;
    for (int i = 0; i < st->nsites; i++) 
        // convert complex entry to double
        s += creal(st->x[i]);   

    out[0] = s / st->nsites;
}

// average of position squared over lattice
static void x2bar(const void *state, double *out)
{
    const FAQMState *st = state;
    
    // note: doing sum directly is more 
    // efficient than storing in temporary
    // array
    double s = 0.0;
    for (int i = 0; i < st->nsites; i++) {
        // convert type complex to double
        double xi = creal(st->x[i]);
        s += xi*xi;
    } 

    out[0] = s / st->nsites;
}

// fa qm 'state' initialise
static void *fa_qm_init(void *params)
{
    QMParams *qp = params;
    FAQMState *st = malloc(sizeof *st);
    
    // set free, lattice, and
    // molecular dynamics parameters
    st->omega2 = qp->omega2;
    st->nsites = qp->nsites;
    st->h = qp->h;
    st->nsteps = qp->nsteps;
    
    // allocate memory for complex position,
    // conjugate momentum, temporary sampling, 
    // previous configuration, and force arrays
    st->x = malloc(st->nsites * (sizeof *st->x));
    st->p = malloc(st->nsites * (sizeof *st->p));
    st->pi = malloc(st->nsites * (sizeof *st->pi));
    st->x_prev = malloc(st->nsites * (sizeof *st->x_prev));
    st->force = malloc(st->nsites * (sizeof *st->force));
    
    // initiate complex phase table for
    // more efficient fourier transforms
    phase_init(st->nsites);
    
    // set all positions to zero
    cold_start(st);

    return st;
}

static void fa_qm_free(void *state)
{
    FAQMState *st = state;
    free(st->x);
    free(st->p);
    free(st->pi);
    free(st->x_prev);
    free(st->force);
    free(st);
}

// cold start helper
static void cold_start(FAQMState *st)
{
    for (int i = 0; i < st->nsites; i++)
        st->x[i] = 0.0;
}

// momentum space kernel helper
static inline double D(FAQMState *st, int k)
{
    double s = sin((M_PI*k) / st->nsites);
    return 4.0*s*s + st->omega2;
}
