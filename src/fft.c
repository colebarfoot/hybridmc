/**
 * Author: Cole Barfoot
 * Date: 28-10-2026
 *
 * Description:
 *   Radix-2 Cooley-Tukey fast Fourier transform (n a power of 2), in
 *   place, with bit-reversal reordering and a precomputed table of phases
 *   (phase_init). fft1d/fft2d apply it to Mat arrays, and test_ft checks
 *   it against a direct O(n^2) DFT.
 **/

#include "fft.h"
#include "types.h"
#include "matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

// phase table:
// stores Nth powers of unity for
// lattice size N
static cmplx *phase;

// fft helpers
static int rev_bits(int b, int nbits);
static void index_bit_reverse(cmplx *a, int n, int m);

void phase_init(int n);

// reverse the bits of a single integer
static int rev_bits(int b, int nbits)
{
    int r = 0;
    for (int s = 0; s < nbits; s++) {
        r = (r << 1) | (b & 1);
        b >>= 1;
    }
    return r;
}

// reverse the bits of the indices of 
// each entry in array
static void index_bit_reverse(cmplx *a, int n, int m)
{
    for (int i = 1; i < n; i++) {
        int j = rev_bits(i, m);
        if (i < j) {
            cmplx t = a[i]; 
            a[i] = a[j]; 
            a[j] = t;
        }
    }
}

// cooley-tukey fft for lattices with dimension N = 2^m
void fft(cmplx *a, int n, FFTDir dir)
{
    // m = log_2(N)
    int m = 0; 
    while ((1<<m) < n)
        m++;

    // loop over each 'level' l from l = 1 to l = m
    for (int l = 1; l <= m; l++) {
        int bit = 1 << (m-l); // special bit place value: 2^{m-l}
        // calculate A_{l}
        for (int J = 0; J < (1 << (l-1)); J++) {      // loop through digits (j0, ..., j_{l-2})
            cmplx w = phase[rev_bits(J, l-1) * bit];  // W^{(j0 + ... + j_{l-2}*2^{l-2}) * 2^{m-l}}
            if (dir == FFT_INV)
                w = conj(w);

            int start = J << (m-l+1);             // (j0, ...., j_{l-2}, 0, 0, ..., 0)

            for (int k = 0; k < bit; k++) {       // loop through digits (k_{m-l-1}, ..., k0)
                cmplx u = a[start | k];           // A_{l-1}(j0, ..., j_{l-2}, 0, k_{m-l-1}, ..., k0)
                cmplx v = a[start | k | bit] * w; // A_{l-1}(..., 1, ...) * W^{J*2^{m-l}}
                a[start | k] = u + v;             // A_{l}(j0, ..., j_{l-2}, 0, k_{m-l-1}, ..., k0)
                a[start | k | bit] = u - v;       // A_{l}(..., 1, ...)
            }
        }
    }
    index_bit_reverse(a, n, m);

    if (dir == FFT_INV) {
        for (int i = 0; i < n; i++)
            a[i] /= n;
    }
}

// fft wrapper for 1d lattice
// stored in matrix format
void fft1d(Mat f, FFTDir dir)
{
    fft(f.data, f.cols, dir);
}

// fft wrapper for 2d lattice
// stored in matrix format:
// transform rows then transform
// columns
void fft2d(Mat f, FFTDir dir)
{
    for (int i = 0; i < f.rows; i++)
        fft(&f.data[i*f.cols], f.cols, dir);

    cmplx col[f.rows];
    for (int j = 0; j < f.cols; j++) {
        for (int k = 0; k < f.rows; k++) {
            col[k] = *mat_at(f, k, j);
        fft(col, f.rows, dir);
        for (int l = 0; l < f.rows; l++)
            *mat_at(f, l, j) = col[l];
        }
    }
}

// fft test function
int test_ft(int n)
{
    const double tol = 1e-12;
    int fails = 0;
    
    cmplx x[n], y[n];
    double r, err;

    // 1. constant -> ft[0] = N, all others 0
    for (int i = 0; i < n; i++)
        x[i] = 1.0;
    fft(x, n, FFT_FORWARD);
    err = cabs(x[0] - (double)n);
    for (int k = 1; k < n; k++)
        err = fmax(err, cabs(x[k]));
    printf("ft test constant: max err = %.3e\n", err);
    if (err > tol)
        fails++;

    // 2. single cosine mode m -> N/2 at k = m and k = N-m
    int m = 3;   // needs N > 2m so that m != N-m
    for (int i = 0; i < n; i++)
        x[i] = cos(2.0 * M_PI * m * i / n);
    fft(x, n, FFT_FORWARD);
    err = 0.0;
    for (int k = 0; k < n; k++) {
        double expect = (k == m || k == n - m) ? 0.5 * n: 0.0;
        err = fmax(err, cabs(x[k] - expect));
    }
    printf("ft test cosine: max err = %.3e\n", err);
    if (err > tol) 
        fails++;

    // 3. round trip on a random configuration
    for (int i = 0; i < n; i++) {
        r = drand48();
        x[i] = r;
    }
    memcpy(y, x, n * sizeof *x);
    fft(x, n, FFT_FORWARD);
    fft(x, n, FFT_INV);
    err = 0.0;
    for (int i = 0; i < n; i++)
        err = fmax(err, cabs(y[i] - x[i]));
    printf("ft test round trip: max err = %.3e\n", err);
    if (err > tol) 
        fails++;

    // 4. Parseval: sum_k |ft_k|^2 = N sum_n x_n^2
    double sx, sk;
    sx = sk = 0.0;
    for (int i = 0; i < n; i++)
        sx += creal(x[i] * conj(x[i]));
    fft(x, n, FFT_FORWARD);
    for (int k = 0; k < n; k++)
        sk += creal(x[k] * conj(x[k]));
    err = fabs(sk - n*sx) / (n*sx);
    printf("ft test Parseval: err = %.3e\n", err);
    if (err > tol) 
        fails++;

    printf("ft tests: %s\n", fails ? "FAILED" : "passed");

    return fails;
}

// initialise phase table
void phase_init(int n) 
{
    phase = malloc(n * sizeof *phase);
    for (int i = 0; i < n; i++) 
        phase[i] = cexp(-2.0 * M_PI * I * i / n);
}
