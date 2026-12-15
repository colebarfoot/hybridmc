/**
 * Author: Cole Barfoot
 * Date: 04-12-2026
 *
 * Description:
 *   Dense complex matrices stored row-major in a flat array: allocation,
 *   addition, subtraction, multiplication, scaling, Hermitian conjugate,
 *   copying and printing. 
 **/

#include "types.h"
#include "matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// allocate memory for a complex matrix
// with requested dimensions
Mat mat_alloc(int rows, int cols)
{
    Mat m = { rows, cols, calloc((size_t)rows*cols, sizeof(cmplx)) };

    return m;
}

void mat_free(Mat *m)
{
    free(m->data);
}

// matrix addition routine
void mat_add(Mat C, Mat A, Mat B)
{
    if (A.rows != B.rows || A.rows != C.rows 
            || A.cols != B.cols || A.cols != C.cols)
        printf("Dimensions must be compatible!\n");
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            *mat_at(C, i, j) = (*mat_at(A, i, j))+(*mat_at(B, i, j));
}

// matrix subtraction routine
void mat_sub(Mat C, Mat A, Mat B)
{
    if (A.rows != B.rows || A.rows != C.rows 
            || A.cols != B.cols || A.cols != C.cols)
        printf("Dimensions must be compatible!\n");
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            *mat_at(C, i, j) = (*mat_at(A, i, j))-(*mat_at(B, i, j));
}

// calculates matrix with elements
// C_{ij} = |A_{ij} - B{ij}| i.e. the
// absolute value of the difference of
// each element
void mat_abs_diff(Mat C, Mat A, Mat B)
{
    if (A.rows != B.rows || A.rows != C.rows 
            || A.cols != B.cols || A.cols != C.cols)
        printf("Dimensions must be compatible!\n");
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            *mat_at(C, i, j) = cabs((*mat_at(A, i, j))-(*mat_at(B, i, j)));
}

// matrix multiplication routine
void mat_mul(Mat C, Mat A, Mat B)
{
    if (A.cols != B.rows)
        printf("Dimensions must be compatible!\n");
    if (A.rows != C.rows || B.cols != C.cols)
        printf("Dimenstions must be compatible!\n");
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < B.cols; j++) {
            cmplx sum = 0.0;
            for (int k = 0; k < A.cols; k++)
                sum += (*mat_at(A, i, k))*(*mat_at(B, k, j));
            *mat_at(C, i, j) = sum;
        }
}

// multiply matrix with complex scalar
void scalar_mat_mul(cmplx z, Mat A)
{
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            *mat_at(A, i, j) = z*(*mat_at(A, i, j));
}

// matrix hermitian conjugate routine
void mat_dagg(Mat B, Mat A)
{
    if (A.cols != B.cols || A.rows != B.rows)
        printf("Dimensions must be compatible!\n");
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            *mat_at(B, j, i) = conj(*mat_at(A, i, j));
}

// compute mean of real parts of 
// matrix elements
double mat_avg(Mat A)
{
    cmplx sum = 0.0;
    for (int i = 0; i < A.rows; i++)
        for (int j = 0; j < A.cols; j++)
            sum += *mat_at(A, i, j);

    return creal(sum)/(A.rows*A.cols);
}

// copy elements of one matrix into another
void mat_cpy(Mat B, Mat A)
{
    if (A.rows != B.rows || A.cols != B.cols)
        printf("Dimensions must be compatible!\n");
    memcpy(B.data, A.data, (size_t)A.rows*A.cols * sizeof *A.data);
}

// matrix printing format
void print_mat(Mat A)
{
    printf("Matrix:\n");
    for (int i = 0; i < A.rows; i++) {
        for (int j = 0; j < A.cols; j++) {
            cmplx num = *mat_at(A, i, j);
            double re = creal(num);
            double im = cimag(num);
            printf("%.3e%+.3ei, ", re, im);
        }
        printf("\n");
    }
}
