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
#define NBLOCKS 16
#endif
#ifndef MAXITER
#define MAXITER 2
#endif

int main(int argc, char *argv[]){

    int n = N, ldA = N, NB = NBLOCKS, maxiter = MAXITER, lwork = 10 * n, info = 0;
    double one = 1.0, none = -1.0;
    double normA, error_norm;

    double *A = (double *)malloc(ldA * n * sizeof(double));
    double *Acopy = (double *)malloc(ldA * n * sizeof(double));
    double *work = (double *)malloc(lwork * sizeof(double));
    float *works = (float *)malloc(lwork * sizeof(float));
    int *bwork = (int *)malloc(lwork * sizeof(int));

    dgenmat(n, n, A, ldA);
    normA = dlange_("F", &n, &n, A, &ldA, work);
    dlacpy_("A", &n, &n, A, &ldA, Acopy, &ldA);
    printf("n = %d;\n", n);
    mpsqrtm(n, A, ldA, NB, works, lwork, bwork, maxiter, info);
    dgemm_("N", "N", &n, &n, &n, &one, A, &ldA, A, &ldA, &none, Acopy, &ldA);
    error_norm = dlange_("F", &n, &n, Acopy, &ldA, work) / normA;
    printf("Relative backward error of the computed square root = %.4e\n", error_norm);

    if (info != 0)
        printf("Info = %d!\n", info);

    free(A);
    free(Acopy);
    free(work);
    free(works);
    
    return 0;
}