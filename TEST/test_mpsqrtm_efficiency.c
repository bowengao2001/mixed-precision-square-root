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

    int n = N, ldA = N, NB = NBLOCKS, maxiter = MAXITER, lwork = 10 * n, option, info = 0;
    double *A = (double *)malloc(ldA * n * sizeof(double));
    double *work = (double *)malloc(lwork * sizeof(double));
    float *works = (float *)malloc(lwork * sizeof(float));
    int *bwork = (int *)malloc(lwork * sizeof(int));
    double t1, t2, ave_time;

    if (argc < 3){
        printf("At least two args for method and repeat times!\n");
        exit(-1);
    }

    int repeat = (int)(atoi(argv[2]));
    double *timelist = (double *)malloc(repeat * sizeof(double));
    double *timeout = (double*) calloc(6 * repeat, sizeof(double));

    if (*argv[1] == 'M') /* Mixed precision algorithm with qr in single */
        option = 1;
    else if (*argv[1] == 'D') /* Mixed precision with divide and conquer method in single */
        option = 2;
    else {
        printf("Wrong algorithm!\n");
        exit(-1);
    }

    printf("n = %d;\n", n);

    /* Heatup */
    for (int i = 0; i < 1; i ++){
        dgenmat(n, n, A, ldA);
        if (option == 1){
            mpsqrtm(n, A, ldA, NB, works, lwork, bwork, maxiter, info);
        } else {
            dsqrtm(n, A, ldA, NB, work, lwork, bwork, info);
        }
    }

    /* Start tests */
    for (int i = 0; i < repeat; i ++){
        dgenmat(n, n, A, ldA);
        t1 = my_wtime();
        if (option == 1){
            mpsqrtm(n, A, ldA, NB, works, lwork, bwork, maxiter, info);
            t2 = my_wtime();
            for (int j = 0; j < 8; j++)
                timeout[11 * i + j] = (double) works[j];
        } else {
            dsqrtm(n, A, ldA, NB, work, lwork, bwork, info);
            t2 = my_wtime();
            for (int j = 8; j < 11; j++)
                timeout[11 * i + j] = work[j];
        }
        timelist[i] = t2 - t1;
    }
    ave_time = dave(repeat, timelist);
    printf("time = %.4f;\n", ave_time);
    //dprintmat("T", 11, repeat, timeout, 11);

    free(A);
    free(work);
    free(works);
    free(bwork);
    free(timelist);
    free(timeout);
    
    return 0;
}