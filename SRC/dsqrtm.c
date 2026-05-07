#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MIN(a,b) (((a) < (b)) ? (a) : (b))

int dsqrtm(int n, double *A, int ldA, int NB, double *work, int lwork, int *bwork, int info){

    double *X = (double *)malloc(n * n * sizeof(double));
    double *U = (double *)calloc(n * n, sizeof(double));
    double *wr = (double *)malloc(n * sizeof(double));
    double *wi = (double *)malloc(n * sizeof(double));
    double *vs = (double *)malloc(n * n * sizeof(double));
    double *temp = (double *)malloc(n * n * sizeof(double));
    double *C = (double *)malloc((NB + 1) * (NB + 1) * sizeof(double));
    int *pos = malloc((n + 1) * sizeof(int));
    int *sz = malloc(n * sizeof(int));

    double alpha = 1.0, beta = 0.0, gamma = -1.0, start, end, time[8] = {0.0}, scale;
    int ldvs = n, ldC = NB + 1, isgn = 1, split, num_blocks = 0, sdim, pi, pj, ni, nj, ks, kw;

    start = my_wtime();
    dgees_("V", "N", NULL, &n, A, &ldA, &sdim, wr, wi, vs, &ldvs, work, &lwork, bwork, &info);
    end = my_wtime();
    time[0] = end - start;

    start = my_wtime();
    for (int j = 0; j < n;){
        pos[num_blocks] = j;
        split = MIN(j + NB, n);
        if (split < n && A[split + (split - 1) * ldA] != 0.0)
            split = split + 1;
        sz[num_blocks] = split - j;        
        j = split;
        num_blocks = num_blocks + 1;
    }
    pos[num_blocks] = n;
    for (int j = 0; j < num_blocks; j++){
        pj = pos[j]; nj = sz[j];
        dsqrtm_base(nj, &A[pj + pj * ldA], ldA, &U[pj + pj * n], ldA);
        for (int i = j - 1; i >= 0; i--){
            pi = pos[i]; ni = sz[i];
            dlacpy_("A", &ni, &nj, &A[pi + pj * ldA], &ldA, C, &ldC);
            if (j > i + 1){
                ks = pos[i+1], kw = pos[j] - ks;
                dgemm_("N", "N", &ni, &nj, &kw, &gamma, &U[pi + ks * n], &ldA, &U[ks + pj * n], &ldA, &alpha, C, &ldC);
            }
            dtrsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * n], &n, &U[pj + pj * n], &n, C, &ldC, &scale, &info);
            dlacpy_("A", &ni, &nj, C, &ldC, &U[pi + pj * n], &n);
        }
    }
    end = my_wtime();
    time[1] = end - start;

    start = my_wtime();
    dgemm_("N", "N", &n, &n, &n, &alpha, vs, &ldvs, U, &n, &beta, temp, &ldA);
    dgemm_("N", "T", &n, &n, &n, &alpha, temp, &ldA, vs, &ldvs, &beta, A, &ldA);
    end = my_wtime();
    time[2] = end - start;
    
    for (int i = 0; i < 3; i++)
        work[i] = time[i];

    free(X); free(U); free(wr); free(wi); free(vs); free(temp); free(C); free(pos); free(sz);

    return 0;
}