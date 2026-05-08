#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>

int zsqrtm(int n, double complex *A, int ldA, int NB, double complex *work,
    int lwork, int *bwork, double *rwork, int info){

    double complex *U = (double complex *)calloc(n * n, sizeof(double complex));
    double complex *w = (double complex *)malloc(n * sizeof(double complex));
    double complex *vs = (double complex *)malloc(n * n * sizeof(double complex));
    double complex *temp = (double complex *)malloc(n * n * sizeof(double complex));
    double complex *C = malloc(NB * NB * sizeof(double complex));
    int *pos = malloc((n + 1) * sizeof(int));
    int *sz = malloc(n * sizeof(int));

    double complex zalpha = 1.0 + 0.0 * I, zbeta = 0.0 + 0.0 * I, zgamma = -1.0 + 0.0 * I;
    double start, end, time[3] = {0.0}, scale;
    int ldvs = n, ldU = n, ldC = NB, isgn = 1, split, num_blocks = 0, sdim, pi, pj, ni, nj, ks, kw;

    /* Compute the Schur decomposition of A in single precision. */
    start = my_wtime();
    zgees_("V", "N", NULL, &n, A, &ldA, &sdim, w, vs, &ldvs, work, &lwork, rwork, bwork, &info);
    end = my_wtime();
    time[0] = end - start;

    start = my_wtime();
    for (int j = 0; j < n;){ /* Block partition */
        pos[num_blocks] = j;
        split = (j + NB > n) ? n : (j + NB);
        sz[num_blocks] = split - j;
        j = split;
        num_blocks++;
    }
    pos[num_blocks] = n;

    for (int j = 0; j < num_blocks; j++) { /* Blocked Schur Iteration */
        pj = pos[j]; 
        nj = sz[j];
        zsqrtm_base(nj, &A[pj + pj * ldA], ldA, &U[pj + pj * ldU], ldU);
        for (int i = j - 1; i >= 0; i--) {
            pi = pos[i]; 
            ni = sz[i];
            zlacpy_("A", &ni, &nj, &A[pi + pj * ldA], &ldA, C, &ldC);
            if (j > i + 1){
                ks = pos[i+1]; 
                kw = pos[j] - ks;
                zgemm_("N", "N", &ni, &nj, &kw, &zgamma, &U[pi + ks * ldU], &ldU, &U[ks + pj * ldU], &ldU, &zalpha, C, &ldC);
            }
            ztrsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * ldU], &ldU, &U[pj + pj * ldU], &ldU, C, &ldC, &scale, &info);
            zlacpy_("A", &ni, &nj, C, &ldC, &U[pi + pj * ldU], &ldU);
        }
    }
    end = my_wtime();
    time[1] = end - start;

    /* Transform the square root of A and then convert to double precision. */
    start = my_wtime();
    zgemm_("N", "N", &n, &n, &n, &zalpha, vs, &ldvs, U, &n, &zbeta, temp, &ldA);
    zgemm_("N", "C", &n, &n, &n, &zalpha, temp, &ldA, vs, &ldvs, &zbeta, A, &ldA);
    end = my_wtime();
    time[2] = end - start;
    
    for (int i = 0; i < 3; i++)
        rwork[i] = time[i];

    free(U); free(w); free(vs); free(temp); free(C); free(pos); free(sz);

    return 0;
}