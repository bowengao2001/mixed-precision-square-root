#ifndef MYSQRTM_H
#define MYSQRTM_H

#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

int mpsqrtm(int n, double *A, int ldA, int NB, float *works, int lwork, int *bwork, int maxiter, int info);
int dsqrtm(int n, double *A, int ldA, int NB, double *work, int lwork, int *bwork, int info);

int mpsymsqrtm(int n, double *A, int ldA, float *works, int lwork, int maxiter, int info);
int dsymsqrtm(int n, double *A, int ldA, double *work, int lwork, int info);

int cmpsqrtm(int n, double complex *A, int ldA, int NB, float complex *works,
    int lwork, int *bwork, float *rworks, int maxiter, int info);
int zsqrtm(int n, double complex *A, int ldA, int NB, double complex *works,
    int lwork, int *bwork, double *rwork, int info);

void sinner(int m, int n, int blks, float *A, int ldA, float *B, int ldB, float *C, int ldC, float *scale);    
void cinner(int m, int n, int blks, float complex *A, int ldA, float complex *B, int ldB, float complex *C, int ldC, float *scale);
int split_matrix(int n, float *A, int ldA);

void ssqrtm_base(int n, float *T, int ldT, float *U, int ldU);
void dsqrtm_base(int n, double *T, int ldT, double *U, int ldU);
void csqrtm_base(int n, float complex *T, int ldT, float complex *U, int ldU);
void zsqrtm_base(int n, double complex *T, int ldT, double complex *U, int ldU);

void ssqrt2(float *A, int ldA, float *U, int ldU);
void dsqrt2(double *A, int ldA, double *U, int ldU);

#ifdef __cplusplus
}
#endif

#endif