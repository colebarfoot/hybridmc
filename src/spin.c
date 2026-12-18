/**
 * Author: Cole Barfoot
 * Date: 04-12-2026
 *
 * Description:
 *   2D O(3) spin model on an nside x nside periodic lattice, simulated 
 *   on SO(3) group manifold.
 *
 *   Each site carries a SO(3) rotation matrix whose first column 
 *   is the spin; momenta live in the Lie algebra with p1 = 0 
 *   (symplectic reduction to the sphere).
 *
 *   Molecular dynamics via leapfrog integrator.
 *
 *   Fix: periodic reorthonormalisation of rotation matrices
 *   to remove rounding drift. 
 *
 *   Observables: 
 *    - energy per bond
 *
 *   Registered as plain_spin.
 **/

#include "types.h"
#include "matrix.h"
#include "models.h"
#include "rng.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define ARRAY_LEN(a) ((int)(sizeof (a) / sizeof (a)[0]))

// neighbour directions
enum { RIGHT, LEFT, UP, DOWN };

/* o3 model 'state':
 *  - free param (beta), 
 *  - lattice size
 *  - molecular dynamics settings
 *  - position 'matrix'
 *  - conjugate momentum 'matrix'
 *  - previous config 'matrix'
 *  - force 'matrix'
 *  - neighbour field pointers
 */
typedef struct {
    double beta;
    int nside;
    int nsites;
    double h;
    int nsteps;
    
    Mat x;
    Mat p;

    Mat x_prev;
    Mat force;

    int (*nb)[4];
} SpinState;

// molecular dynamics 
static int spin_update(void *state, double *dh);
static void traj(SpinState *st);
static void kick(SpinState *st, double dt);
static void drift(SpinState *st);
static void force(SpinState *st);
static void neighbour_field(double *F, SpinState *st, int s);
static void rodrigues(Mat R, Mat P, int s, double h);
static void spin_reorthonormalise(void *state);
static void sample(SpinState *st);

// hamiltonian
static double ham(SpinState *st);

// observables
static void bond_energy(const void *state, double *out);
static void chi(const void *state, double *out);
static void mom_F(const void *state, double *out);
static int slice_ncols(const void *state);
static void slice_corr(const void *state, double *out);

// spin state functions
static void *spin_init(void *params);
static void spin_free(void *state);
static void neighbours(SpinState *st);
static void cold_start(SpinState *st);

// lattice functions
static inline int site(int n, int i, int j);
static inline cmplx *el(Mat m, int s, int i, int j);
static void set_P(Mat p, int s, double p1, double p2, double p3);
static void get_p(Mat p, int s, double *pvec);
static void get_s(Mat x, int s, double *svec);

// vector helpers
static inline double vec_dot(double *a, double *b);
static void vec_cross(double *c, double *a, double *b);
static void vec_norm(double *a);

/* list of observables with associated
 * functions
 *
 * note: scalar observables have NULL
 * column functions */
static const ObsDef spin_obs[] = {
    { "energy", NULL,        bond_energy },
    { "chi",    NULL,        chi         },
    { "F",      NULL,        mom_F       },
    { "G",      slice_ncols, slice_corr  },
};

// default o3 parameters
static const SpinParams spin_defaults = {
    .beta   = 0.3,
    .nside  = 4,
    .h      = 0.1,
    .nsteps = 10,
};

// list of parameter keywords with associated
// type (either int or double) and memory 
// position within struct
static const ParamDef spin_params[] = {
    { "beta",   P_DOUBLE, offsetof(SpinParams, beta)   },
    { "nside",  P_INT,    offsetof(SpinParams, nside)  },
    { "h",      P_DOUBLE, offsetof(SpinParams, h)      },
    { "nsteps", P_INT,    offsetof(SpinParams, nsteps) },
};

/* model definition (only public signature):
 *  - model name
 *  - 'state' initialise function
 *  - 'state' free function
 *  - o3 hmc configuration update function
 *  - matrix reorthonormalise
 *  - list of o3 observables
 *  - number of o3 observables
 *  - list of o3 parameters
 *  - number of o3 parameters
 *  - size of o3 parameter struct
 *  - default o3 parameters 
 */
const Model plain_spin = {
    .name   = "plain_spin",

    .init     = spin_init,
    .free     = spin_free,
    .update   = spin_update,
    .fix      = spin_reorthonormalise,

    .obs      = spin_obs,
    .nobs     = ARRAY_LEN(spin_obs),

    .params   = spin_params,
    .nparams  = ARRAY_LEN(spin_params),
    .psize    = sizeof(SpinParams),
    .pdefault = &spin_defaults,
};


// o3 hmc configuration update
static int spin_update(void *state, double *dh)
{
    SpinState *st = state;
    
    // resample conjugate momenta
    sample(st);
    
    // calculate initial hamiltonian
    double hi = ham(st);
    
    // store initial configuration
    mat_cpy(st->x_prev, st->x);

    // perform molecular dynamics trajectory
    traj(st);

    // calculate final hamiltonian
    double hf = ham(st);

    // metropolis step
    *dh = hf - hi;
    if (hmc_accept(*dh))
        return 1;
    
    // recover initial config if rejection
    mat_cpy(st->x, st->x_prev);

    return 0;
}

// o3 molecular dynamics trajectory
static void traj(SpinState *st)
{
    double h = st->h;
    
    // first half-kick
    force(st);
    kick(st, 0.5*h);

    // loop through full steps
    for (int step = 1; step < st->nsteps; step++) {
        drift(st);
        force(st);
        kick(st, h);
    }
    
    // final drift and half-kick 
    drift(st);
    force(st);
    kick(st, 0.5*h);
}

// o3 'kick' function
static void kick(SpinState *st, double dt)
{
    int n = st->nsites * 9;

    // iterate through lattice as flat array
    // since matrix addition and scalar-matrix
    // multiplication are linear operations
    for (int i = 0; i < n; i++)
        st->p.data[i] += dt * st->force.data[i];
}

// o3 'drift' function
static void drift(SpinState *st)
{
    int nsites = st->nsites;
    
    // iterate over sites since matrix
    // multiplication and exponention
    // need to be performed at each site
    for (int s = 0; s < nsites; s++) {
        // evaluate matrix exponential
        // where R = e^{dt P(dt)}
        cmplx Rdata[9];
        Mat R = { 3, 3, Rdata };

        rodrigues(R, st->p, s, st->h);

        Mat rho = { 3, 3, el(st->x, s, 0, 0) };

        cmplx tmpdata[9];
        Mat tmp = { 3, 3, tmpdata };
        
        // multiply 'position' matrix from
        // the right ('right derivative')
        //
        // note: multiplication inputs
        // must not overlap outputs
        mat_mul(tmp, rho, R);
        mat_cpy(rho, tmp);
    }
}

// matrix exponential by Rodrigues' formula
static void rodrigues(Mat R, Mat p, int s, double h)
{
    Mat P = { 3, 3, el(p, s, 0, 0) };

    cmplx P2data[9];
    Mat P2 = { 3, 3, P2data };
    
    double pvec[3];
    get_p(p, s, pvec);
    
    /*** note: see Tony's paper for proof ***/

    double xi = h*sqrt(vec_dot(pvec, pvec));
    double c1 = (xi > 1e-6) ? sin(xi)/xi : 1.0 - xi*xi/6.0;
    double c2 = (xi > 1e-6) ? (1.0 - cos(xi))/(xi*xi) : 0.5 - xi*xi/24.0;

    mat_mul(P2, P, P);

    for (int i = 0; i < P.rows; i++) {
        for (int j = 0; j < P.cols; j++) {
            *mat_at(R, i, j) = (i == j) 
                + c1*h*(*mat_at(P, i, j)) 
                + c2*h*h*(*mat_at(P2, i, j));
        }
    }

    /***************************************/
}

// o3 model 'force' function
static void force(SpinState *st)
{
    int nsites = st->nsites;

    for (int s = 0; s < nsites; s++) {
        /* 'force' = Pdot which is the 
         * antisymmetric matrix A(V'.rho)
         * where V' is the antisymmetric
         * 'matrix derivative' of V 
         *
         * note: neighbour field is just
         * the sum of the spins at the
         * four neighbouring sites */
        double F[3];
        neighbour_field(F, st, s);

        double u2 = 0.0;
        double u3 = 0.0;

        for (int a = 0; a < 3; a++) {
            u2 += creal(*el(st->x, s, a, 1))*F[a];
            u3 += creal(*el(st->x, s, a, 2))*F[a];
        }

        double g2 = 0.5*st->beta*u2;
        double g3 = 0.5*st->beta*u3;

        set_P(st->force, s, 0.0, g3, -g2);
    }
}

// neighbour field helper
static void neighbour_field(double *F, SpinState *st, int s)
{
    for (int a = 0; a < 3; a++)
        F[a] = 0.0;
    for (int d = 0; d < 4; d++)
        for (int a = 0; a < 3; a++)
            // pointers to neighbouring sites
            // contained in nb field of the 'state'
            F[a] += creal(*el(st->x, st->nb[s][d], a, 0));
}

// o3 model hamiltonian calculation
static double ham(SpinState *st)
{
    int nsites = st->nsites;
    
    double tot = 0.0;

    for (int s = 0; s < nsites; s++) {
        double p[3], s0[3], sr[3], su[3];

        double kin, pot;

        get_p(st->p, s, p);
        
        // note: chosen normalisation of SO(3) 
        // generators gives 2x 'normal' kinetic 
        // energy
        kin = vec_dot(p, p);

        get_s(st->x, s, s0);
        get_s(st->x, st->nb[s][RIGHT], sr);
        get_s(st->x, st->nb[s][UP], su);
        
        // regular expression for O(3) action
        pot = -1.0*st->beta*(vec_dot(s0, sr) + vec_dot(s0, su));

        tot += kin + pot;
    }

    return tot;
}

// O(3) resample conjugate momenta
static void sample(SpinState *st)
{
    int nsites = st->nsites;
   
    // note: chosen normalisation of SO(3) 
    // generators gives sampling from gaussian
    // of zero mean and variance=0.5
    for (int s = 0; s < nsites; s++) {
        double p2, p3;
        box_muller(&p2, &p3);
        p2 /= sqrt(2.0); 
        p3 /= sqrt(2.0);
        set_P(st->p, s, 0.0, p2, p3);
    }
}

// position matrix reorthonormalisation
// which prevents numerical instability
// by ensuring zero 'twist' momentum
static void spin_reorthonormalise(void *state)
{
    SpinState *st = state;

    int nsites = st->nsites;
    
    // Gram-Schmidt orthonormalisation procedure
    for (int s = 0; s < nsites; s++) { 
        double e1[3], e2[3], e3[3];
        
        // set e1, e2 equal to first two columns
        // of rho, i.e. the spin at site s and
        // one vector in the tangent plane to the
        // sphere at spin
        for (int i = 0; i < 3; i++) {
            e1[i] = creal(*el(st->x, s, i, 0));
            e2[i] = creal(*el(st->x, s, i, 1));
        }
        
        vec_norm(e1);

        double d = vec_dot(e1, e2);        
        for (int i = 0; i < 3; i++)
            e2[i] -= d*e1[i];
        vec_norm(e2);
       
        // e3 = e1 x e2 in right-handed
        // orthonormal basis
        vec_cross(e3, e1, e2);

        for (int i = 0; i < 3; i++) {
            *el(st->x, s, i, 0) = e1[i];
            *el(st->x, s, i, 1) = e2[i];
            *el(st->x, s, i, 2) = e3[i];
        }
    }
}

// bond energy average across lattice
static void bond_energy(const void *state, double *out)
{
    const SpinState *st = state;

    int nsites = st->nsites;

    double e = 0.0;

    for (int s = 0; s < nsites; s++) {
        double s0[3], sr[3], su[3];
        
        get_s(st->x, s, s0);
        get_s(st->x, st->nb[s][RIGHT], sr);
        get_s(st->x, st->nb[s][UP], su);
    
        // bond energy at site s is spin cdot neighbour
        // spins
        //
        // note: factor 1/2 to prevent overcounting
        e += 0.5*(vec_dot(s0, sr) + vec_dot(s0, su));
    }

    out[0] = e / nsites;
}

// magnetic susceptibility estimator |M|^2 / V
static void chi(const void *state, double *out)
{
    const SpinState *st = state;

    double M[3] = { 0.0, 0.0, 0.0 };

    for (int s = 0; s < st->nsites; s++) {
        double v[3];
        get_s(st->x, s, v);
        for (int a = 0; a < 3; a++)
            M[a] += v[a];
    }

    out[0] = vec_dot(M, M) / st->nsites;
}

// |M(p)|^2 / V at smallest nonzero momentum,
// averaged over both lattice directions
static void mom_F(const void *state, double *out)
{
    const SpinState *st = state;

    int n = st->nside;

    double cs[n], sn[n];
    for (int i = 0; i < n; i++) {
        cs[i] = cos(2.0*M_PI*i / n);
        sn[i] = sin(2.0*M_PI*i / n);
    }

    double c1[3] = { 0.0 }, s1[3] = { 0.0 };
    double c2[3] = { 0.0 }, s2[3] = { 0.0 };

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double v[3];
            get_s(st->x, site(n, i, j), v);
            for (int a = 0; a < 3; a++) {
                c1[a] += cs[i]*v[a];
                s1[a] += sn[i]*v[a];
                c2[a] += cs[j]*v[a];
                s2[a] += sn[j]*v[a];
            }
        }
    }

    double f = vec_dot(c1, c1) + vec_dot(s1, s1)
             + vec_dot(c2, c2) + vec_dot(s2, s2);

    out[0] = f / (2.0*st->nsites);
}

// one column per time separation t = 0, ..., nside-1
static int slice_ncols(const void *state)
{
    const SpinState *st = state;
    return st->nside;
}

// time-slice two-point function
// G(t) = (1/V) sum_j S(j).S(j+t), S(j) = sum_i s(i, j)
//
// note: sum over t of G(t) = chi
static void slice_corr(const void *state, double *out)
{
    const SpinState *st = state;

    int n = st->nside;

    double S[n][3];
    for (int j = 0; j < n; j++)
        for (int a = 0; a < 3; a++)
            S[j][a] = 0.0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double v[3];
            get_s(st->x, site(n, i, j), v);
            for (int a = 0; a < 3; a++)
                S[j][a] += v[a];
        }
    }

    for (int t = 0; t < n; t++) {
        double g = 0.0;
        for (int j = 0; j < n; j++)
            g += vec_dot(S[j], S[(j+t) % n]);
        out[t] = g / st->nsites;
    }
}

// spin 'state' initialise
static void *spin_init(void *params)
{
    SpinParams *sp = params;
    SpinState *st = malloc(sizeof *st);
    
    // set free, lattice, and 
    // molecular dynamics parameters
    st->beta = sp->beta;
    st->nside = sp->nside;
    st->nsites = sp->nside*sp->nside;
    st->h = sp->h;
    st->nsteps = sp->nsteps;
    
    // allocate memory for position,
    // momentum, previous position, and
    // force matrices
    st->x = mat_alloc(st->nsites, 9);
    st->p = mat_alloc(st->nsites, 9);
    st->x_prev = mat_alloc(st->nsites, 9);
    st->force = mat_alloc(st->nsites, 9);
   
    // find pointers to neighbouring sites
    neighbours(st);

    // set all spins pointing 'up'
    cold_start(st);
    
    return st;
}

void spin_free(void *state)
{
    SpinState *st = state;
    mat_free(&st->x);
    mat_free(&st->p);
    mat_free(&st->x_prev);
    mat_free(&st->force);
    free(st->nb);
    free(st);
}

// neighbouring sites helper
static void neighbours(SpinState *st)
{
    int n = st->nside;
    st->nb = malloc(st->nsites * (sizeof *st->nb));
    
    // store pointers to four neighbouring sites
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int s = site(n, i, j);
            st->nb[s][RIGHT] = site(n, i+1, j);
            st->nb[s][LEFT]  = site(n, i-1, j);
            st->nb[s][UP]    = site(n, i, j+1);
            st->nb[s][DOWN]  = site(n, i, j-1);
        }
    }
}

// cold start helper
static void cold_start(SpinState *st)
{
    int nsites = st->nsites;

    // all spins pointing up is equivalent
    // to setting all rho matrices = identity
    for (int s = 0; s < nsites; s++)
        for (int a = 0; a < 3; a++)
            *el(st->x, s, a, a) = 1.0;
}

// lattice site helper
static inline int site(int n, int i, int j)
{
    return ((i+n) % n)*n + (j+n) % n;
}

// matrix element at site s helper
static inline cmplx *el(Mat m, int s, int i, int j)
{
    return mat_at(m, s, 3*i+j);
}

// set conjugate momentum matrix with
// values of conjugate momentum vector:
// P = sum_i p_i T^i where T^i
// are the generators of SO(3)
//
// note: can use this function for setting
// the 'force' matrix since the two 
// matrices have the same structure
static void set_P(Mat p, int s, double p1, double p2, double p3)
{
    // row 1
    *el(p, s, 0, 0) = 0.0;
    *el(p, s, 0, 1) = p3;
    *el(p, s, 0, 2) = -p2;

    // row 2
    *el(p, s, 1, 0) = -p3;
    *el(p, s, 1, 1) = 0.0;
    *el(p, s, 1, 2) = p1;

    // row 3
    *el(p, s, 2, 0) = p2;
    *el(p, s, 2, 1) = -p1;
    *el(p, s, 2, 2) = 0.0;
}

// extract conjugate momentum vector
// from conjugate momentum matrix
static void get_p(Mat p, int s, double *pvec)
{
    pvec[0] = creal(*el(p, s, 1, 2));
    pvec[1] = creal(*el(p, s, 2, 0));
    pvec[2] = creal(*el(p, s, 0, 1));
}

// extract spin from position matrix
static void get_s(Mat x, int s, double *svec)
{
    svec[0] = creal(*el(x, s, 0, 0));
    svec[1] = creal(*el(x, s, 1, 0));
    svec[2] = creal(*el(x, s, 2, 0));
}

// vector dot product helper
static inline double vec_dot(double *a, double *b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

// vector cross product helper
//
// note: output must not overlap
// inputs
static void vec_cross(double *c, double *a, double *b)
{
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
}

// normalise vector helper
static void vec_norm(double *a)
{
    double n = sqrt(vec_dot(a, a));
    for (int i = 0; i < 3; i++)
        a[i] /= n;
}
