#include "models.h"
#include "fft.h"
#include "rng.h"
#include <stdio.h>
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
    double mass2;
    int accel;

    double (*x)[3];
    double (*p)[3];

    double (*x_prev)[3];
    double (*force)[3];

    cmplx *buf;
    double *kern;

    int (*nb)[4];
} FASpinState;

static int fa_spin_update(void *state, double *dh);
static void traj(FASpinState *st);
static void kick(FASpinState *st, double dt);
static void rotate(FASpinState *st, int a, double dt);
static void force(FASpinState *st);
static void neighbour_field(double *F, FASpinState *st, int s);
static void fa_spin_normalise(void *state);
static void sample(FASpinState *st);

static double ham(FASpinState *st);

static void bond_energy(const void *state, double *out);
static void chi(const void *state, double *out);
static void mom_F(const void *state, double *out);
static int slice_ncols(const void *state);
static void slice_corr(const void *state, double *out);

static void *fa_spin_init(void *params);
static void fa_spin_free(void *state);
static void neighbours(FASpinState *st);
static void kernel(FASpinState *st);
static void cold_start(FASpinState *st);

static void fft2(cmplx *a, int n, FFTDir dir);

static inline int site(int n, int i, int j);
static inline double vec_dot(const double *a, const double *b);
static void vec_cross(double *c, const double *a, const double *b);

static const ObsDef fa_spin_obs[] = {
    { "energy", NULL,        bond_energy },
    { "chi",    NULL,        chi         },
    { "F",      NULL,        mom_F       },
    { "G",      slice_ncols, slice_corr  },
};

static const FASpinParams fa_spin_defaults = {
    .beta   = 0.3,
    .nside  = 8,
    .h      = 0.1,
    .nsteps = 10,
    .mass2  = 1.0,
    .accel = 1,
};

static const ParamDef fa_spin_params[] = {
    { "beta",   P_DOUBLE, offsetof(FASpinParams, beta)   },
    { "nside",  P_INT,    offsetof(FASpinParams, nside)  },
    { "h",      P_DOUBLE, offsetof(FASpinParams, h)      },
    { "nsteps", P_INT,    offsetof(FASpinParams, nsteps) },
    { "mass2",  P_DOUBLE, offsetof(FASpinParams, mass2)  },
    { "accel",  P_INT,    offsetof(FASpinParams, accel)  },
};

const Model fa_spin = {
    .name = "fa_spin",

    .init   = fa_spin_init,
    .free   = fa_spin_free,
    .update = fa_spin_update,
    .fix    = fa_spin_normalise,

    .obs  = fa_spin_obs,
    .nobs = ARRAY_LEN(fa_spin_obs),

    .params   = fa_spin_params,
    .nparams  = ARRAY_LEN(fa_spin_params),
    .psize    = sizeof(FASpinParams),
    .pdefault = &fa_spin_defaults,
};

static int fa_spin_update(void *state, double *dh)
{
    FASpinState *st = state;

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

static void traj(FASpinState *st)
{
    int n = st->nsteps;
    double h = st->h;

    force(st);
    kick(st, 0.5*h);

    for (int step = 0; step < n; step++) {
        int mirror = n - 1 - step;

        if (step == mirror) {
            rotate(st, 0, 0.5*h);
            rotate(st, 1, 0.5*h);
            rotate(st, 2, h);
            rotate(st, 1, 0.5*h);
            rotate(st, 0, 0.5*h);
        } else {
            int j = (step < mirror) ? step : mirror;
            int fwd = (j % 2 == 0);
            if (step > mirror)
                fwd = !fwd;

            for (int k = 0; k < 3; k++)
                rotate(st, fwd ? k : 2 - k, h);
        }

        force(st);
        kick(st, (step == n - 1) ? 0.5*h : h);
    }
}

static void kick(FASpinState *st, double dt)
{
    for (int s = 0; s < st->nsites; s++)
        for (int a = 0; a < 3; a++)
            st->p[s][a] += dt * st->force[s][a];
}

static void rotate(FASpinState *st, int a, double dt)
{
    int nsites = st->nsites;
    int b = (a + 1) % 3;
    int c = (a + 2) % 3;

    for (int s = 0; s < nsites; s++)
        st->buf[s] = st->p[s][a];

    fft2(st->buf, st->nside, FFT_FORWARD);
    for (int k = 0; k < nsites; k++)
        st->buf[k] *= 2.0 / st->kern[k];
    fft2(st->buf, st->nside, FFT_INV);

    for (int s = 0; s < nsites; s++) {
        double phi = dt * creal(st->buf[s]);
        double cs = cos(phi);
        double sn = sin(phi);

        double xb = st->x[s][b];
        double xc = st->x[s][c];

        st->x[s][b] = cs*xb - sn*xc;
        st->x[s][c] = sn*xb + cs*xc;

        double pb = st->p[s][b];
        double pc = st->p[s][c];

        st->p[s][b] = cs*pb - sn*pc;
        st->p[s][c] = sn*pb + cs*pc;
    }
}

static void force(FASpinState *st)
{
    for (int s = 0; s < st->nsites; s++) {
        double F[3];
        neighbour_field(F, st, s);

        vec_cross(st->force[s], st->x[s], F);
        for (int a = 0; a < 3; a++)
            st->force[s][a] *= st->beta;
    }
}

static void neighbour_field(double *F, FASpinState *st, int s)
{
    for (int a = 0; a < 3; a++)
        F[a] = 0.0;
    for (int d = 0; d < 4; d++)
        for (int a = 0; a < 3; a++)
            F[a] += st->x[st->nb[s][d]][a];
}

static double ham(FASpinState *st)
{
    int nsites = st->nsites;

    double kin = 0.0;

    for (int a = 0; a < 3; a++) {
        for (int s = 0; s < nsites; s++)
            st->buf[s] = st->p[s][a];

        fft2(st->buf, st->nside, FFT_FORWARD);

        for (int k = 0; k < nsites; k++)
            kin += creal(st->buf[k]*conj(st->buf[k])) / st->kern[k];
    }
    kin /= nsites;

    double pot = 0.0;

    for (int s = 0; s < nsites; s++) {
        const double *s0 = st->x[s];
        const double *sr = st->x[st->nb[s][RIGHT]];
        const double *su = st->x[st->nb[s][UP]];

        pot += -1.0*st->beta*(vec_dot(s0, sr) + vec_dot(s0, su));
    }

    return kin + pot;
}

static void sample(FASpinState *st)
{
    int nsites = st->nsites;

    for (int a = 0; a < 3; a++) {
        for (int s = 0; s < nsites; s += 2) {
            double r, q;
            box_muller(&r, &q);
            st->buf[s] = r;
            st->buf[s+1] = q;
        }

        fft2(st->buf, st->nside, FFT_FORWARD);
        for (int k = 0; k < nsites; k++)
            st->buf[k] *= sqrt(0.5 * st->kern[k]);
        fft2(st->buf, st->nside, FFT_INV);

        for (int s = 0; s < nsites; s++)
            st->p[s][a] = creal(st->buf[s]);
    }
}

static void fa_spin_normalise(void *state)
{
    FASpinState *st = state;

    for (int s = 0; s < st->nsites; s++) {
        double r = sqrt(vec_dot(st->x[s], st->x[s]));
        for (int a = 0; a < 3; a++)
            st->x[s][a] /= r;
    }
}

static void bond_energy(const void *state, double *out)
{
    const FASpinState *st = state;

    int nsites = st->nsites;

    double e = 0.0;

    for (int s = 0; s < nsites; s++) {
        const double *s0 = st->x[s];
        const double *sr = st->x[st->nb[s][RIGHT]];
        const double *su = st->x[st->nb[s][UP]];

        e += 0.5*(vec_dot(s0, sr) + vec_dot(s0, su));
    }

    out[0] = e / nsites;
}

static void chi(const void *state, double *out)
{
    const FASpinState *st = state;

    double M[3] = { 0.0, 0.0, 0.0 };

    for (int s = 0; s < st->nsites; s++)
        for (int a = 0; a < 3; a++)
            M[a] += st->x[s][a];

    out[0] = vec_dot(M, M) / st->nsites;
}

static void mom_F(const void *state, double *out)
{
    const FASpinState *st = state;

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
            const double *v = st->x[site(n, i, j)];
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

static int slice_ncols(const void *state)
{
    const FASpinState *st = state;
    return st->nside;
}

static void slice_corr(const void *state, double *out)
{
    const FASpinState *st = state;

    int n = st->nside;

    double S[n][3];
    for (int j = 0; j < n; j++)
        for (int a = 0; a < 3; a++)
            S[j][a] = 0.0;

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int a = 0; a < 3; a++)
                S[j][a] += st->x[site(n, i, j)][a];

    for (int t = 0; t < n; t++) {
        double g = 0.0;
        for (int j = 0; j < n; j++)
            g += vec_dot(S[j], S[(j+t) % n]);
        out[t] = g / st->nsites;
    }
}

static void *fa_spin_init(void *params)
{
    FASpinParams *sp = params;

    int n = sp->nside;
    if (n < 2 || (n & (n - 1)) != 0) {
        fprintf(stderr, "fa_spin: nside must be a power of 2 (got %d)\n", n);
        exit(EXIT_FAILURE);
    }

    FASpinState *st = malloc(sizeof *st);

    st->beta = sp->beta;
    st->nside = n;
    st->nsites = n*n;
    st->h = sp->h;
    st->nsteps = sp->nsteps;
    st->mass2 = sp->mass2;
    st->accel = sp->accel;

    st->x = malloc(st->nsites * (sizeof *st->x));
    st->p = malloc(st->nsites * (sizeof *st->p));
    st->x_prev = malloc(st->nsites * (sizeof *st->x_prev));
    st->force = malloc(st->nsites * (sizeof *st->force));
    st->buf = malloc(st->nsites * (sizeof *st->buf));
    st->kern = malloc(st->nsites * (sizeof *st->kern));

    phase_init(n);

    neighbours(st);
    kernel(st);
    cold_start(st);

    return st;
}

static void fa_spin_free(void *state)
{
    FASpinState *st = state;

    free(st->x);
    free(st->p);
    free(st->x_prev);
    free(st->force);
    free(st->buf);
    free(st->kern);
    free(st->nb);
    free(st);
}

static void neighbours(FASpinState *st)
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

static void kernel(FASpinState *st)
{
    int n = st->nside;

    for (int k1 = 0; k1 < n; k1++) {
        for (int k2 = 0; k2 < n; k2++) {
            double s1 = sin(M_PI*k1 / n);
            double s2 = sin(M_PI*k2 / n);
            st->kern[site(n, k1, k2)] = st->accel ?
                4.0*s1*s1 + 4.0*s2*s2 + st->mass2 : 1.0;
        }
    }
}

static void cold_start(FASpinState *st)
{
    for (int s = 0; s < st->nsites; s++) {
        st->x[s][0] = 1.0;
        st->x[s][1] = 0.0;
        st->x[s][2] = 0.0;
    }
}

static void fft2(cmplx *a, int n, FFTDir dir)
{
    for (int i = 0; i < n; i++)
        fft(&a[i*n], n, dir);

    cmplx col[n];
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++)
            col[i] = a[i*n + j];
        fft(col, n, dir);
        for (int i = 0; i < n; i++)
            a[i*n + j] = col[i];
    }
}

static inline int site(int n, int i, int j)
{
    return ((i+n) % n)*n + (j+n) % n;
}

static inline double vec_dot(const double *a, const double *b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static void vec_cross(double *c, const double *a, const double *b)
{
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
}
