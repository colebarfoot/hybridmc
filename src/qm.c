/**
 * Author: Cole Barfoot
 * Date: 04-12-2026
 *
 * Description:
 *   1D quantum harmonic oscillator in Euclidean time on a periodic lattice
 *   of nsites points, simulated by standard HMC with leapfrog. 
 *
 *   Observables: 
 *    - <x> 
 *    - <x^2> 
 *    - histogram of x (vector nbins columns)
 *
 *   Registered as plain_qm.
 **/

#include "models.h"
#include "rng.h"
#include "stats.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* qm model 'state':
 *  - free param (omega2), 
 *  - lattice size (note: 1d lattice)
 *  - molecular dynamics settings
 *  - position array
 *  - conjugate momentum array
 *  - previous config array
 *  - force array
 *  - position histogram settings
 */
typedef struct {
    double omega2;
    int nsites;

    double h;
    int nsteps;

    double *x;
    double *p;

    double *x_prev;
    double *force;

    int nbins;
    double xmin;
    double xmax;
} QMState;

// molecular dynamics
static int qm_update(void *state, double *dh);
static void traj(QMState *st);
static void force(QMState *st);
static void sample(QMState *st);

// hamiltonian
static double ham(QMState *st);

// observables
static void xbar(const void *state, double *out);
static void x2bar(const void *state, double *out);
static int hist_ncols(const void *state);
static void hist(const void *state, double *out);

// 'state'
static void *qm_init(void *params);
static void qm_free(void *state);
static void cold_start(QMState *st);

// periodic boundary conditions helpers
static inline int idxp(int i, int n) { return (i+1) % n; }
static inline int idxm(int i, int n) { return (i-1+n) % n; }

/* list of observables with associated
 * functions
 *
 * note: scalar observables have NULL
 * column functions */
static const ObsDef qm_obs[] = {
    { "xbar",  NULL,       xbar  },
    { "x2bar", NULL,       x2bar },
    { "xhist", hist_ncols, hist  },
};

// default parameters
static const QMParams qm_defaults = {
    .omega2 = 0.3,
    .nsites = 128,

    .h      = 0.1,
    .nsteps = 10,
    
    .nbins  = 100,
    .xmin   = -5.0,
    .xmax   = 5.0,
};

// list of parameter keywords with associated
// type (either int or double) and memory 
// position within struct
static const ParamDef qm_params[] = {
    { "omega2", P_DOUBLE, offsetof(QMParams, omega2) },
    { "nsites", P_INT,    offsetof(QMParams, nsites) },
    { "h",      P_DOUBLE, offsetof(QMParams, h)      },
    { "nsteps", P_INT,    offsetof(QMParams, nsteps) },
    { "nbins",  P_INT,    offsetof(QMParams, nbins)  },
    { "xmin",   P_DOUBLE, offsetof(QMParams, xmin)   },
    { "xmax",   P_DOUBLE, offsetof(QMParams, xmax)   },
};

/* model definition (only public signature):
 *  - model name
 *  - 'state' initialise function
 *  - 'state' free function
 *  - qm hmc configuration update function
 *  - NULL fix function (not required)
 *  - list of qm observables
 *  - number of qm observables
 *  - list of qm parameters
 *  - number of qm parameters
 *  - size of qm parameter struct
 *  - default qm parameters 
 */
const Model plain_qm = {
    .name = "plain_qm",

    .init   = qm_init,
    .free   = qm_free,
    .update = qm_update,
    .fix    = NULL,

    .obs  = qm_obs,
    .nobs = ARRAY_LEN(qm_obs),

    .params   = qm_params,
    .nparams  = ARRAY_LEN(qm_params),
    .psize    = sizeof(QMParams),
    .pdefault = &qm_defaults,
};

// qm hmc configuration update
static int qm_update(void *state, double *dh)
{
    QMState *st = state;
    
    // resample conjugate momenta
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

// qm molecular dynamics trajectory
static void traj(QMState *st)
{
    int n = st->nsites;
    double h = st->h;

    // initial half step
    for (int i = 0; i < n; i++)
        st->x[i] += 0.5*h*st->p[i];
 
    // stepping through...
    for (int step = 1; step < st->nsteps; step++) {
        force(st);
        for (int i = 0; i < n; i++)
            st->p[i] += -1.0*h*st->force[i];
        for (int i = 0; i < n; i++)
            st->x[i] += h*st->p[i];
    }

    // last step
    force(st);
    for (int i = 0; i < n; i++)
        st->p[i] += -1.0*h*st->force[i];
    for (int i = 0; i < n; i++)
        st->x[i] += 0.5*h*st->p[i];
}

// qm force
static void force(QMState *st)
{
    int n = st->nsites;

    for (int i = 0; i < n; i++) {
        // d2 is 1d discrete laplacian acting on x
        double d2 = st->x[idxp(i, n)] - 2.0*st->x[i] + st->x[idxm(i, n)];
        st->force[i] = -1.0*d2 + st->omega2*st->x[i];
    }
}

// calculate hamiltonian over lattice with 
//   H = (1/2) sum_{i} (p^2 + (x_{i+1} - x{i})^2 + w^2.x^2)
//
// note: idxp(i) enforces periodic boundary conditions
static double ham(QMState *st)
{
    int n = st->nsites;

    double tot = 0.0;

    for (int i = 0; i < n; i++) {
        double kin = 0.5*st->p[i]*st->p[i];
        
        double dx = st->x[idxp(i, n)] - st->x[i];
        double pot = 0.5*(dx*dx + st->omega2*st->x[i]*st->x[i]); 

        tot += kin + pot;
    }
    
    return tot;
}

static void sample(QMState *st)
{
    int n = st->nsites;

    double p, q;

    // lattice must be even-dimensional
    for (int i = 0; i < n/2; i++) {
        box_muller(&p, &q);
        st->p[i] = p;
        st->p[i+(n/2)] = q;
    }
}

// average value of position over lattice
static void xbar(const void *state, double *out)
{
    const QMState *st = state;
    
    out[0] = mean(st->x, st->nsites);
}

// average value of position squared over lattice
static void x2bar(const void *state, double *out)
{
    const QMState *st = state;
   
    // evaluating sum directly is more efficient
    // than using a temporary array
    double s = 0.0;
    for (int i = 0; i < st->nsites; i++)
        s += st->x[i]*st->x[i]; 

    out[0] = s / st->nsites;
}

// number of columns requested for the
// position histogram
static int hist_ncols(const void *state)
{
    const QMState *st = state;
    return st->nbins;
}

// position histogram count 
static void hist(const void *state, double *out)
{
    const QMState *st = state;

    double w = (st->xmax - st->xmin) / st->nbins;
    
    for (int b = 0; b < st->nbins; b++)
        out[b] = 0.0;
    
    // place values of position in appropriate bin
    for (int i = 0; i < st->nsites; i++) {
        int b = (int)floor((st->x[i] - st->xmin) / w);
        if (b >= 0 && b < st->nbins)
            out[b] += 1.0;  // discard if value out of range
    }
    
    // normalise count
    for (int b = 0; b < st->nbins; b++)
        out[b] /= st->nsites * w;
}

// initialise qm 'state'
static void *qm_init(void *params)
{
    QMParams *qp = params;
    QMState *st = malloc(sizeof *st);
    
    // set free, lattice, and 
    // molecular dynamics parameters
    st->omega2 = qp->omega2;
    st->nsites = qp->nsites;
    st->h = qp->h;
    st->nsteps = qp->nsteps;
    
    // allocate space for position, 
    // conjugate momentum, previous
    // configuration, and force arrays
    st->x = malloc(st->nsites * (sizeof *st->x));
    st->p = malloc(st->nsites * (sizeof *st->p));
    st->x_prev = malloc(st->nsites * (sizeof *st->x_prev));
    st->force = malloc(st->nsites * (sizeof *st->force));
    
    // set position histogram settings
    st->nbins = qp->nbins;
    st->xmin = qp->xmin;
    st->xmax = qp->xmax;
    
    // set all positions to zero
    cold_start(st);

    return st;
}

static void qm_free(void *state)
{
    QMState *st = state;
    free(st->x);
    free(st->p);
    free(st->x_prev);
    free(st->force);
    free(st);
}

// cold start helper
static void cold_start(QMState *st)
{
    for (int i = 0; i < st->nsites; i++)
        st->x[i] = 0.0;
}


/*
int reversibility(Mat x, ModelType model, const void *params)
{
    int rows = x.rows;
    int cols = x.cols;

    double tol = 1e-12;

    Model m = choose_model(model);
    m.model_params(params);
    
    Mat x0 = mat_alloc(rows, cols);

    mat_cpy(x0, x);

    Mat p = mat_alloc(rows, cols);
    Mat p0 = mat_alloc(rows, cols);

    m.sample(p);
    mat_cpy(p0, p);

    m.traj(x, p, md);
    
    scalar_mat_mul(-1.0, p);

    m.traj(x, p, md);

    scalar_mat_mul(-1.0, p);

    Mat dx = mat_alloc(rows, cols);
    Mat dp = mat_alloc(rows, cols);
    
    mat_abs_diff(dx, x, x0);
    mat_abs_diff(dp, p, p0);

    double dx_avg = mat_avg(dx);
    double dp_avg = mat_avg(dp);

    printf("reversibility: "
           "<(x-x0)> = %.3e "
           "<(p-p0)> = %.3e\n",
           dx_avg, dp_avg);

    if (dx_avg > tol || dp_avg > tol)
        printf("reversibility test failed\n");
    else
        printf("reversibility test passed\n");

    mat_free(&x0);
    mat_free(&p);
    mat_free(&p0);
    mat_free(&dx);
    mat_free(&dp);

    return 0;
}
*/
