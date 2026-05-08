#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define MIN(a,b) (((a) < (b)) ? (a) : (b))

int mpsqrtm(int n, double *A, int ldA, int NB, float *works, int lwork, int *bwork, int maxiter, int info){

    double *X = (double *)malloc(n * n * sizeof(double));
    double *Acopy = (double *)malloc(n * n * sizeof(double));
    float *As = (float *)malloc(n * n * sizeof(float));
    float *U = (float *)calloc(n * n, sizeof(float));
    float *wr = (float *)malloc(n * sizeof(float));
    float *wi = (float *)malloc(n * sizeof(float));
    float *vs = (float *)malloc(n * n * sizeof(float));
    float *temp = (float *)malloc(n * n * sizeof(float));
    float *C = (float *)malloc((NB + 1) * (NB + 1) * sizeof(float));
    int *pos = malloc((n + 1) * sizeof(int));
    int *sz = malloc(n * sizeof(int));

    double dalpha = 1.0, dgamma = -1.0, start, end, time[8] = {0.0};
    float salpha = 1.0, sbeta = 0.0, sgamma = -1.0, scale;
    int ldvs = n, ldX = n, ldC = NB + 1, isgn = 1, split, num_blocks = 0, sdim, pi, pj, ni, nj, ks, kw;

    /* Compute the Schur decomposition of A in single precision. */
    start = my_wtime();
    dlacpy_("A", &n, &n, A, &ldA, Acopy, &ldA);
    dlag2s_(&n, &n, A, &ldA, As, &ldA, &info);
    sgees_("V", "N", NULL, &n, As, &ldA, &sdim, wr, wi, vs, &ldvs, works, &lwork, bwork, &info);
    end = my_wtime();
    time[0] = end - start;

    start = my_wtime();
    for (int j = 0; j < n;){ /* Block partition */
        pos[num_blocks] = j;
        split = MIN(j + NB, n);
        if (split < n && As[split + (split - 1) * ldA] != 0.0f)  /* Protection for 2 x 2 blocks */
            split = split + 1;
        sz[num_blocks] = split - j;        
        j = split;
        num_blocks = num_blocks + 1;
    }
    pos[num_blocks] = n;
    for (int j = 0; j < num_blocks; j++){
        pj = pos[j]; nj = sz[j];
        ssqrtm_base(nj, &As[pj + pj * ldA], ldA, &U[pj + pj * n], ldA); /* Compute each diagonal block of U */
        for (int i = j - 1; i >= 0; i--){ /* Compute each off-diagonal block of U */
            pi = pos[i]; ni = sz[i];
            slacpy_("A", &ni, &nj, &As[pi + pj * ldA], &ldA, C, &ldC);
            if (j > i + 1){ /* Use BLAS3 operations to compute the sum of block matrices' inner product. */
                ks = pos[i+1], kw = pos[j] - ks;
                sgemm_("N", "N", &ni, &nj, &kw, &sgamma, &U[pi + ks * n], &ldA, &U[ks + pj * n], &ldA, &salpha, C, &ldC);
            }
            /* Compute the Sylvester equation U_{ii}U_{ij} + U_{ij}U_{jj} = C. */
            strsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * n], &n, &U[pj + pj * n], &n, C, &ldC, &scale, &info);
            slacpy_("A", &ni, &nj, C, &ldC, &U[pi + pj * n], &n);  /* Copy the computed solution back to U. */
        }
    }
    end = my_wtime();
    time[1] = end - start;

    /* Transform the square root of A and then convert to double precision. */
    start = my_wtime();
    sgemm_("N", "N", &n, &n, &n, &salpha, vs, &ldvs, U, &n, &sbeta, temp, &ldA);
    sgemm_("N", "T", &n, &n, &n, &salpha, temp, &ldA, vs, &ldvs, &sbeta, As, &ldA);
    slag2d_(&n, &n, As, &ldA, X, &ldX, &info);
    end = my_wtime();
    time[2] = end - start;

    /* Iterative refinement */
    for (int iter = 0; iter < maxiter; iter++){
        /* Compute the residual R = A - X^2 in double precision. */

        start = my_wtime();
        dlacpy_("A", &n, &n, Acopy, &ldA, A, &ldA);
        dgemm_("N", "N", &n, &n, &n, &dgamma, X, &ldX, X, &ldX, &dalpha, A, &ldA);
        dlag2s_(&n, &n, A, &ldA, As, &ldA, &info);
        end = my_wtime();
        time[3] += end - start;

        /* Update R = Q^T * R * Q. */
        start = my_wtime();
        sgemm_("T", "N", &n, &n, &n, &salpha, vs, &ldvs, As, &ldA, &sbeta, temp, &ldA);
        sgemm_("N", "N", &n, &n, &n, &salpha, temp, &ldA, vs, &ldvs, &sbeta, As, &ldA);
        end = my_wtime();
        time[4] += end - start;

        /* Compute Sylvester equation with block recursion. */
        start = my_wtime();
        sinner(n, n, NB, U, ldA, U, ldA, As, ldA, &scale);
        end = my_wtime();
        time[5] += end - start;

        /* Update \Delta X = Q * \Delta Y * Q^T. */
        start = my_wtime();
        sgemm_("N", "N", &n, &n, &n, &salpha, vs, &ldvs, As, &ldA, &sbeta, temp, &ldA);
        sgemm_("N", "T", &n, &n, &n, &salpha, temp, &ldA, vs, &ldvs, &sbeta, As, &ldA);
        end = my_wtime();
        time[6] += end - start;

        /* Update the iteration matrix. */
        start = my_wtime();
        for (int i = 0; i < n * n; i++)
            X[i] += (double) As[i];
        end = my_wtime();
        time[7] += end - start;
    }
    dlacpy_("A", &n, &n, X, &ldX, A, &ldA);
    
    for (int i = 0; i < 8; i++)
        works[i] = (float) time[i];

    free(X); free(Acopy); free(As); free(U); free(wr); free(wi);
    free(vs); free(temp); free(C); free(pos); free(sz);

    return 0;
}