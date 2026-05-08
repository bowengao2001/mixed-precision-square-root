#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MIN(a,b) (((a) < (b)) ? (a) : (b))

int dsymsqrtm(int n, double *A, int ldA, double *work, int lwork, int info){

    double *V = (double *)malloc(n * n * sizeof(double));
    double *VSig = (double *)malloc(n * ldA * sizeof(double));
    double *w = (double *)malloc(n * sizeof(double));
    double *temp = (double *)malloc(n * n * sizeof(double));

    double dalpha = 1.0, dbeta = 0.0, start, end, time[3] = {0.0}, s;

    start = my_wtime();
    dsyev_("V", "U", &n, A, &ldA, w, work, &lwork, &info);
    dlacpy_("A", &n, &n, A, &ldA, V, &ldA);
    end = my_wtime();
    time[0] = end - start;

    start = my_wtime();
    for (int j = 0; j < n; j++){
        s = sqrt(fmax(0.0, w[j]));
        for (int i = 0; i < n; i++)
            VSig[i + j * ldA] = V[i + j * ldA] * s;
    }
    end = my_wtime();
    time[1] = end - start;

    start = my_wtime();
    dgemm_("N", "T", &n, &n, &n, &dalpha, VSig, &ldA, V, &ldA, &dbeta, A, &ldA);
    end = my_wtime();
    time[2] = end - start;
    
    for (int i = 0; i < 3; i++)
        work[i] = time[i];

    free(V); free(VSig); free(w); free(temp);

    return 0;
}