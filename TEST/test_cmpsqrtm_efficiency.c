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
#define N 2048
#endif
#ifndef NBLOCKS
#define NBLOCKS 16
#endif
#ifndef MAXITER
#define MAXITER 2
#endif

int main(int argc, char *argv[]){

    int n = N, ldA = N, maxiter = MAXITER, NB = NBLOCKS, lwork = 10 * n, option, info = 0;
    double t1, t2, ave_time;

    double complex *A = (double complex *)malloc(ldA * n * sizeof(double complex));
    double complex *work = (double complex *)malloc(lwork * sizeof(double complex));
    float complex *works = (float complex *)malloc(lwork * sizeof(float complex));
    double *rwork = (double *)malloc(n * sizeof(double));
    float *rworks = (float *)malloc(n * sizeof(float));
    int *bwork = (int *)malloc(lwork * sizeof(int));

    int repeat = (int)(atoi(argv[2]));
    double *timelist = (double *)malloc(repeat * sizeof(double));
    double *timeout = (double *)calloc(8 * repeat, sizeof(double));

    if (*argv[1] == 'M') /* Mixed precision algorithm with qr in single */
        option = 1;
    else if (*argv[1] == 'D') /* Mixed precision with divide and conquer method in single */
        option = 2;
    else {
        printf("Wrong algorithm!\n");
        exit(-1);
    }

    printf("n = %d;\n", n);

    for (int i = 0; i < repeat; i ++){
        zgenmat(n, n, A, ldA);
        t1 = my_wtime();
        if (option == 1){
            cmpsqrtm(n, A, ldA, NB, works, lwork, bwork, rworks, maxiter, info);
            t2 = my_wtime();
            for (int j = 0; j < 8; j++)
                timeout[8 * i + j] = (double) rworks[j];
        } else {
            zsqrtm(n, A, ldA, NB, work, lwork, bwork, rwork, info);
            t2 = my_wtime();
            for (int j = 0; j < 3; j++)
                timeout[8 * i + j] = rwork[j];
        }
        timelist[i] = t2 - t1;
    }
    ave_time = dave(repeat, timelist);
    printf("time = %.4f;\n", ave_time);
    dprintmat("T", 8, repeat, timeout, 8);

    if (info != 0)
        printf("Info = %d!\n", info);

    free(A);
    free(work);
    free(works);
    free(bwork);
    free(rwork);
    free(rworks);

    return 0;
}