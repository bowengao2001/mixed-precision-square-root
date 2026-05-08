#ifndef MYSQRTM_H
#define MYSQRTM_H

#ifdef __cplusplus
extern "C" {
#endif

int mpsqrtm(int n, double *A, int ldA, int NB, float *works, int lwork, int *bwork, int maxiter, int info);
int dsqrtm(int n, double *A, int ldA, int NB, double *work, int lwork, int *bwork, int info);

int mpsymsqrtm(int n, double *A, int ldA, float *works, int lwork, int maxiter, int info);
int dsymsqrtm(int n, double *A, int ldA, double *work, int lwork, int info);

void inner(int m, int n, int blks, float *A, int ldA, float *B, int ldB, float *C, int ldC, float *works);
int split_matrix(int n, float *A, int ldA);

void ssqrtm_base(int n, float *T, int ldT, float *U, int ldU);
void dsqrtm_base(int n, double *T, int ldT, double *U, int ldU);

void ssqrt2(float *A, int ldA, float *U, int ldU);
void dsqrt2(double *A, int ldA, double *U, int ldU);

#ifdef __cplusplus
}
#endif

#endif
