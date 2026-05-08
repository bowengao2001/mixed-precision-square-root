#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MIN(a,b) (((a) < (b)) ? (a) : (b))

int mpsymsqrtm(int n, double *A, int ldA, float *works, int lwork, int maxiter, int info){

    double *X = (double *)malloc(n * n * sizeof(double));
    double *Acopy = (double *)malloc(n * n * sizeof(double));
    float *As = (float *)malloc(n * n * sizeof(float));
    float *V = (float *)malloc(n * n * sizeof(float));
    float *w = (float *)malloc(n * sizeof(float));
    float *temp = (float *)malloc(n * n * sizeof(float));

    double dalpha = 1.0, dgamma = -1.0, start, end, time[8] = {0.0};
    float salpha = 1.0, sbeta = 0.0, s;
    int ldX = n, incx = 1;

    start = my_wtime();
    dlacpy_("A", &n, &n, A, &ldA, Acopy, &ldA);
    dlag2s_(&n, &n, A, &ldA, As, &ldA, &info);
    ssyev_("V", "U", &n, As, &ldA, w, works, &lwork, &info);
    slacpy_("A", &n, &n, As, &ldA, V, &ldA);
    end = my_wtime();
    time[0] = end - start;

    start = my_wtime();
    for (int i = 0; i < n; i++){
        s = sqrtf(fmaxf(0.0, w[i]));
        sscal_(&n, &s, &As[i * n], &incx); 
    }
    end = my_wtime();
    time[1] = end - start;

    start = my_wtime();
    sgemm_("N", "T", &n, &n, &n, &salpha, As, &ldA, V, &ldA, &sbeta, temp, &ldA);
    slag2d_(&n, &n, temp, &ldA, X, &ldX, &info);
    end = my_wtime();
    time[2] = end - start;

    /* Iterative refinement */
    for (int iter = 0; iter < maxiter; iter++){
        start = my_wtime();
        dlacpy_("A", &n, &n, Acopy, &ldA, A, &ldA);
        dgemm_("N", "N", &n, &n, &n, &dgamma, X, &ldX, X, &ldX, &dalpha, A, &ldA);
        dlag2s_(&n, &n, A, &ldA, As, &ldA, &info);
        end = my_wtime();
        time[3] += end - start;

        start = my_wtime();
        sgemm_("T", "N", &n, &n, &n, &salpha, V, &ldA, As, &ldA, &sbeta, temp, &ldA);
        sgemm_("N", "N", &n, &n, &n, &salpha, temp, &ldA, V, &ldA, &sbeta, As, &ldA);
        end = my_wtime();
        time[4] += end - start;

        start = my_wtime();
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++)
                As[i + j * ldA] /= (sqrtf(fmaxf(0.0, w[i])) + sqrtf(fmaxf(0.0, w[j])));
        end = my_wtime();
        time[5] += end - start;

        start = my_wtime();
        sgemm_("N", "N", &n, &n, &n, &salpha, V, &ldA, As, &ldA, &sbeta, temp, &ldA);
        sgemm_("N", "T", &n, &n, &n, &salpha, temp, &ldA, V, &ldA, &sbeta, As, &ldA);
        end = my_wtime();
        time[6] += end - start;

        start = my_wtime();
        for (int i = 0; i < n * n; i++)
            X[i] += (double) As[i];
        end = my_wtime();
        time[7] += end - start;
    }
    dlacpy_("A", &n, &n, X, &ldX, A, &ldA);
    
    for (int i = 0; i < 8; i++)
        works[i] = (float) time[i];

    free(X); free(Acopy); free(As); free(V); free(w); free(temp);

    return 0;
}