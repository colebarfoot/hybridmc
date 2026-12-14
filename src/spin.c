#include "types.h"
#include "hmc.h"
#include "matrix.h"
#include "models.h"
#include "rng.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

enum { RIGHT, LEFT, UP, DOWN };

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

// ----- md -----
static int spin_update(void *state, double *dh);
static void traj(SpinState *st);
static void kick(SpinState *st, double dt);
static void drift(SpinState *st);
static void force(SpinState *st);
static void neighbour_field(double *F, SpinState *st, int s);
static void rodrigues(Mat R, Mat P, int s, double h);
static void spin_reorthonormalise(void *state);
static double ham(SpinState *st);
static void sample(SpinState *st);

static void bond_energy(const void *state, double *out);

static void *spin_init(void *params);
static void spin_free(void *state);
static void neighbours(SpinState *st);
static void cold_start(SpinState *st);

// ----- lattice -----
static inline int site(int n, int i, int j);
static inline cmplx *el(Mat m, int s, int i, int j);
static void set_P(Mat p, int s, double p1, double p2, double p3);
static void get_p(Mat p, int s, double *pvec);
static void get_s(Mat x, int s, double *svec);
static inline double vec_dot(double *a, double *b);
static void vec_cross(double *c, double *a, double *b);
static void vec_norm(double *a);

static const ObsDef spin_obs[] = {
    { "energy", NULL, bond_energy },
};

const Model plain_spin = {
    .name   = "plain_spin",
    .init   = spin_init,
    .free   = spin_free,
    .update = spin_update,
    .fix    = spin_reorthonormalise,
    .obs    = spin_obs,
    .nobs   = (sizeof spin_obs) / (sizeof spin_obs[0]),
};

// -------------------
static int spin_update(void *state, double *dh)
{
    SpinState *st = state;

    sample(st);

    double hi = ham(st);

    mat_cpy(st->x_prev, st->x);

    traj(st);

    double hf = ham(st);

    *dh = hf - hi;
    if (hmc_accept(*dh))
        return 1;

    mat_cpy(st->x, st->x_prev);

    return 0;
}

static void traj(SpinState *st)
{
    double h = st->h;

    force(st);
    kick(st, 0.5*h);

    for (int step = 1; step < st->nsteps; step++) {
        drift(st);
        force(st);
        kick(st, h);
    }

    drift(st);
    force(st);
    kick(st, 0.5*h);
}

static void kick(SpinState *st, double dt)
{
    int n = st->nsites * 9;
    for (int i = 0; i < n; i++)
        st->p.data[i] += dt * st->force.data[i];
}

static void drift(SpinState *st)
{
    int nsites = st->nsites;

    for (int s = 0; s < nsites; s++) {
        cmplx Rdata[9];
        Mat R = { 3, 3, Rdata };

        rodrigues(R, st->p, s, st->h);

        Mat rho = { 3, 3, el(st->x, s, 0, 0) };

        cmplx tmpdata[9];
        Mat tmp = { 3, 3, tmpdata };

        mat_mul(tmp, rho, R);
        mat_cpy(rho, tmp);
    }
}

static void rodrigues(Mat R, Mat p, int s, double h)
{
    Mat P = { 3, 3, el(p, s, 0, 0) };

    cmplx P2data[9];
    Mat P2 = { 3, 3, P2data };

    double pvec[3];
    get_p(p, s, pvec);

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
}

static void force(SpinState *st)
{
    int nsites = st->nsites;

    for (int s = 0; s < nsites; s++) {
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

static void neighbour_field(double *F, SpinState *st, int s)
{
    for (int a = 0; a < 3; a++)
        F[a] = 0.0;
    for (int d = 0; d < 4; d++)
        for (int a = 0; a < 3; a++)
            F[a] += creal(*el(st->x, st->nb[s][d], a, 0));
}

static double ham(SpinState *st)
{
    int nsites = st->nsites;
    
    double tot = 0.0;

    for (int s = 0; s < nsites; s++) {
        double p[3], s0[3], sr[3], su[3];

        double kin, pot;

        get_p(st->p, s, p);

        kin = vec_dot(p, p);

        get_s(st->x, s, s0);
        get_s(st->x, st->nb[s][RIGHT], sr);
        get_s(st->x, st->nb[s][UP], su);

        pot = -1.0*st->beta*(vec_dot(s0, sr) + vec_dot(s0, su));

        tot += kin + pot;
    }

    return tot;
}

static void sample(SpinState *st)
{
    int nsites = st->nsites;
    
    for (int s = 0; s < nsites; s++) {
        double p2, p3;
        box_muller(&p2, &p3);
        p2 /= sqrt(2.0); 
        p3 /= sqrt(2.0);
        set_P(st->p, s, 0.0, p2, p3);
    }
}

static void spin_reorthonormalise(void *state)
{
    SpinState *st = state;

    int nsites = st->nsites;

    for (int s = 0; s < nsites; s++) { 
        double e1[3], e2[3], e3[3];

        for (int i = 0; i < 3; i++) {
            e1[i] = creal(*el(st->x, s, i, 0));
            e2[i] = creal(*el(st->x, s, i, 1));
        }
        
        vec_norm(e1);

        double d = vec_dot(e1, e2);        
        for (int i = 0; i < 3; i++)
            e2[i] -= d*e1[i];
        vec_norm(e2);
        
        vec_cross(e3, e1, e2);

        for (int i = 0; i < 3; i++) {
            *el(st->x, s, i, 0) = e1[i];
            *el(st->x, s, i, 1) = e2[i];
            *el(st->x, s, i, 2) = e3[i];
        }
    }
}

// ----- analysis -----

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

        e += 0.5*(vec_dot(s0, sr) + vec_dot(s0, su));
    }

    out[0] = e / nsites;
}

// -------------

static void *spin_init(void *params)
{
    SpinParams *sp = params;
    SpinState *st = malloc(sizeof *st);
    
    st->beta = sp->beta;
    st->nside = sp->nside;
    st->nsites = sp->nside*sp->nside;
    st->h = sp->h;
    st->nsteps = sp->nsteps;

    st->x = mat_alloc(st->nsites, 9);
    st->p = mat_alloc(st->nsites, 9);
    st->x_prev = mat_alloc(st->nsites, 9);
    st->force = mat_alloc(st->nsites, 9);
    
    neighbours(st);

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

static void neighbours(SpinState *st)
{
    int n = st->nside;
    st->nb = malloc(st->nsites * (sizeof *st->nb));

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

static void cold_start(SpinState *st)
{
    int nsites = st->nsites;
    for (int s = 0; s < nsites; s++)
        for (int a = 0; a < 3; a++)
            *el(st->x, s, a, a) = 1.0;
}

// ----- lattice -----
static inline int site(int n, int i, int j)
{
    return ((i+n) % n)*n + (j+n) % n;
}


static inline cmplx *el(Mat m, int s, int i, int j)
{
    return mat_at(m, s, 3*i+j);
}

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

static void get_p(Mat p, int s, double *pvec)
{
    pvec[0] = creal(*el(p, s, 1, 2));
    pvec[1] = creal(*el(p, s, 2, 0));
    pvec[2] = creal(*el(p, s, 0, 1));
}

static void get_s(Mat x, int s, double *svec)
{
    svec[0] = creal(*el(x, s, 0, 0));
    svec[1] = creal(*el(x, s, 1, 0));
    svec[2] = creal(*el(x, s, 2, 0));
}

static inline double vec_dot(double *a, double *b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static void vec_cross(double *c, double *a, double *b)
{
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
}

static void vec_norm(double *a)
{
    double n = sqrt(vec_dot(a, a));
    for (int i = 0; i < 3; i++)
        a[i] /= n;
}
