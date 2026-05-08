#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include "testfunc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef N
#define N 2048
#endif
#ifndef NBLOCKS
#define NBLOCKS 32
#endif
#ifndef MAXITER
#define MAXITER 2
#endif

int main(int argc, char *argv[]){

    int n = N, ldA = N, NB = NBLOCKS, lwork = 10 * n, info = 0;
    double one = 1.0, none = -1.0;
    double normA, error_norm;

    double *A = (double *)malloc(ldA * n * sizeof(double));
    double *A1 = (double *)malloc(ldA * n * sizeof(double));
    double *A2 = (double *)malloc(ldA * n * sizeof(double));
    double *work = (double *)malloc(lwork * sizeof(double));
    float *works = (float *)malloc(lwork * sizeof(float));
    int *bwork = (int *)malloc(lwork * sizeof(int));

    int maxiter = (int)(atoi(argv[1]));
    
    dgenmat(n, n, A, ldA);
    normA = dlange_("F", &n, &n, A, &ldA, work);
    dlacpy_("A", &n, &n, A, &ldA, A1, &ldA);
    dlacpy_("A", &n, &n, A, &ldA, A2, &ldA);
    printf("n = %d;\n", n);
    dsqrtm(n, A, ldA, NB, work, lwork, bwork, info);
    dgemm_("N", "N", &n, &n, &n, &one, A, &ldA, A, &ldA, &none, A2, &ldA);
    error_norm = dlange_("F", &n, &n, A2, &ldA, work) / normA;
    printf("Relative backward error of the computed square root = %.4e\n", error_norm);
    dlacpy_("A", &n, &n, A1, &ldA, A2, &ldA);
    mpsqrtm(n, A2, ldA, NB, works, lwork, bwork, maxiter, info);
    dgemm_("N", "N", &n, &n, &n, &one, A2, &ldA, A2, &ldA, &none, A1, &ldA);
    error_norm = dlange_("F", &n, &n, A1, &ldA, work) / normA;
    printf("Relative backward error of the computed square root = %.4e\n", error_norm);
    normA = dlange_("F", &n, &n, A, &ldA, work);
    for (int i = 0; i < n * n; i++)
        A[i] -= A2[i];
    error_norm = dlange_("F", &n, &n, A, &ldA, work) / normA;
    printf("Relative forward error of the computed square root = %.4e\n", error_norm);

    if (info != 0)
        printf("Info = %d!\n", info);

    free(A);
    free(A1);
    free(A2);
    free(work);
    free(works);
    free(bwork);
    
    return 0;
}