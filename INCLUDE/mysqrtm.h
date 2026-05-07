#ifndef MYSQRTM_H
#define MYSQRTM_H

#ifdef __cplusplus
extern "C" {
#endif

int mpsqrtm(int n, double *A, int ldA, int NB, float *works, int lwork, int *bwork, int maxiter, int info);

void inner(int m, int n, int blks, float *A, int ldA, float *B, int ldB, float *C, int ldC, float *works);

int split_matrix(int n, float *A, int ldA);

void sqrtm_base(int n, float *T, int ldT, float *U, int ldU);

void sqrt2(float *A, int ldA, float *U, int ldU);

#ifdef __cplusplus
}
#endif

#endif
