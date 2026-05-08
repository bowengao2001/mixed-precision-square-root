#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>

int cmpsqrtm(int n, double complex *A, int ldA, int NB, float complex *works,
    int lwork, int *bwork, float *rwork, int maxiter, int info){

    double complex *X = (double complex *)malloc(n * n * sizeof(double complex));
    double complex *Acopy = (double complex *)malloc(n * n * sizeof(double complex));
    float complex *As = (float complex *)malloc(n * n * sizeof(float complex));
    float complex *U = (float complex *)calloc(n * n, sizeof(float complex));
    float complex *w = (float complex *)malloc(n * sizeof(float complex));
    float complex *vs = (float complex *)malloc(n * n * sizeof(float complex));
    float complex *temp = (float complex *)malloc(n * n * sizeof(float complex));
    float complex *C = malloc(NB * NB * sizeof(float complex));
    int *pos = malloc((n + 1) * sizeof(int));
    int *sz = malloc(n * sizeof(int));

    double complex zalpha = 1.0 + 0.0 * I, zgamma = -1.0 + 0.0 * I;
    float complex calpha = 1.0 + 0.0 * I, cbeta = 0.0 + 0.0 * I, cgamma = -1.0 + 0.0 * I;
    double start, end, time[8] = {0.0};
    float scale;
    int ldvs = n, ldX = n, ldU = n, ldC = NB, isgn = 1, split, num_blocks = 0, sdim, pi, pj, ni, nj, ks, kw;

    /* Compute the Schur decomposition of A in single precision. */
    start = my_wtime();
    zlacpy_("A", &n, &n, A, &ldA, Acopy, &ldA);
    zlag2c_(&n, &n, A, &ldA, As, &ldA, &info);
    cgees_("V", "N", NULL, &n, As, &ldA, &sdim, w, vs, &ldvs, works, &lwork, rwork, bwork, &info);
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
        csqrtm_base(nj, &As[pj + pj * ldA], ldA, &U[pj + pj * ldU], ldU);
        for (int i = j - 1; i >= 0; i--) {
            pi = pos[i]; 
            ni = sz[i];
            clacpy_("A", &ni, &nj, &As[pi + pj * ldA], &ldA, C, &ldC);
            if (j > i + 1){
                ks = pos[i+1]; 
                kw = pos[j] - ks;
                cgemm_("N", "N", &ni, &nj, &kw, &cgamma, &U[pi + ks * ldU], &ldU, &U[ks + pj * ldU], &ldU, &calpha, C, &ldC);
            }
            ctrsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * ldU], &ldU, &U[pj + pj * ldU], &ldU, C, &ldC, &scale, &info);
            clacpy_("A", &ni, &nj, C, &ldC, &U[pi + pj * ldU], &ldU);
        }
    }
    end = my_wtime();
    time[1] = end - start;

    /* Transform the square root of A and then convert to double precision. */
    start = my_wtime();
    cgemm_("N", "N", &n, &n, &n, &calpha, vs, &ldvs, U, &n, &cbeta, temp, &ldA);
    cgemm_("N", "C", &n, &n, &n, &calpha, temp, &ldA, vs, &ldvs, &cbeta, As, &ldA);
    clag2z_(&n, &n, As, &ldA, X, &ldX, &info);
    end = my_wtime();
    time[2] = end - start;

    /* Iterative refinement */
    for (int iter = 0; iter < maxiter; iter++){
        /* Compute the residual R = A - X^2 in double precision. */
        start = my_wtime();
        zlacpy_("A", &n, &n, Acopy, &ldA, A, &ldA);
        zgemm_("N", "N", &n, &n, &n, &zgamma, X, &ldX, X, &ldX, &zalpha, A, &ldA);
        zlag2c_(&n, &n, A, &ldA, As, &ldA, &info);
        end = my_wtime();
        time[3] += end - start;

        /* Update R = Q^T * R * Q. */
        start = my_wtime();
        cgemm_("C", "N", &n, &n, &n, &calpha, vs, &ldvs, As, &ldA, &cbeta, temp, &ldA);
        cgemm_("N", "N", &n, &n, &n, &calpha, temp, &ldA, vs, &ldvs, &cbeta, As, &ldA);
        end = my_wtime();
        time[4] += end - start;

        /* Compute Sylvester equation with block recursion. */
        start = my_wtime();
        cinner(n, n, NB, U, ldA, U, ldA, As, ldA, &scale);
        end = my_wtime();
        time[5] += end - start;

        /* Update \Delta X = Q * \Delta Y * Q^T. */
        start = my_wtime();
        cgemm_("N", "N", &n, &n, &n, &calpha, vs, &ldvs, As, &ldA, &cbeta, temp, &ldA);
        cgemm_("N", "C", &n, &n, &n, &calpha, temp, &ldA, vs, &ldvs, &cbeta, As, &ldA);
        end = my_wtime();
        time[6] += end - start;

        /* Update the iteration matrix. */
        start = my_wtime();
        for (int i = 0; i < n * n; i++)
            X[i] += (double complex) As[i];
        end = my_wtime();
        time[7] += end - start;
    }
    zlacpy_("A", &n, &n, X, &ldX, A, &ldA);
    
    for (int i = 0; i < 8; i++)
        rwork[i] = (float) time[i];

    free(X); free(Acopy); free(As); free(U); free(w);
    free(vs); free(temp); free(C); free(pos); free(sz);

    return 0;
}