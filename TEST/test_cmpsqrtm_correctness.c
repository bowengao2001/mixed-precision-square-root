#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include "testfunc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifndef N
#define N 1024
#endif
#ifndef NBLOCKS
#define NBLOCKS 16
#endif
#ifndef MAXITER
#define MAXITER 2
#endif

int main(int argc, char *argv[]){

    int n = N, ldA = N, NB = NBLOCKS, lwork = 10 * n, info = 0;
    double complex one = 1.0 + 0.0 * I, none = -1.0 + 0.0 * I;
    double normA, error_norm;

    double complex *A = (double complex *)malloc(ldA * n * sizeof(double complex));
    double complex *A1 = (double complex *)malloc(ldA * n * sizeof(double complex));
    double complex *A2 = (double complex *)malloc(ldA * n * sizeof(double complex));
    double complex *work = (double complex *)malloc(lwork * sizeof(double complex));
    float complex *works = (float complex *)malloc(lwork * sizeof(float complex));
    double *rwork = (double *)malloc(n * sizeof(double));
    float *rworks = (float *)malloc(n * sizeof(float));
    double *dwork = (double *)malloc(lwork * sizeof(double));
    int *bwork = (int *)malloc(lwork * sizeof(int));

    int maxiter = (int)(atoi(argv[1]));
    
    zgenmat(n, n, A, ldA);
    normA = zlange_("F", &n, &n, A, &ldA, dwork);
    zlacpy_("A", &n, &n, A, &ldA, A1, &ldA);
    zlacpy_("A", &n, &n, A, &ldA, A2, &ldA);
    printf("n = %d;\n", n);
    zsqrtm(n, A, ldA, NB, work, lwork, bwork, rwork, info);
    zgemm_("N", "N", &n, &n, &n, &one, A, &ldA, A, &ldA, &none, A2, &ldA);
    error_norm = zlange_("F", &n, &n, A2, &ldA, dwork) / normA;
    printf("Relative backward error of the computed square root = %.4e\n", error_norm);
    zlacpy_("A", &n, &n, A1, &ldA, A2, &ldA);
    cmpsqrtm(n, A2, ldA, NB, works, lwork, bwork, rworks, maxiter, info);
    zgemm_("N", "N", &n, &n, &n, &one, A2, &ldA, A2, &ldA, &none, A1, &ldA);
    error_norm = zlange_("F", &n, &n, A1, &ldA, dwork) / normA;
    printf("Relative backward error of the computed square root = %.4e\n", error_norm);
    normA = zlange_("F", &n, &n, A, &ldA, dwork);

    for (int i = 0; i < n * n; i++)
        A[i] -= A2[i];
    error_norm = zlange_("F", &n, &n, A, &ldA, dwork) / normA;
    printf("Relative forward error of the computed square root = %.4e\n", error_norm);

    if (info != 0)
        printf("Info = %d!\n", info);

    free(A);
    free(A1);
    free(A2);
    free(work);
    free(works);
    free(bwork);
    free(rwork);
    free(rworks);
    free(dwork);

    return 0;
}