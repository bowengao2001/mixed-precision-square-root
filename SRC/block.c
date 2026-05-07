#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

void sqrtm_base(int n, float *T, int ldT, float *U, int ldU){

    int *position = malloc(n * sizeof(int));
    int *size = malloc(n * sizeof(int));
    int nb = 0, isgn = 1, ldC = 2, pi, pj, ni, nj, ks, kw, info;
    float salpha = 1.0, sgamma = -1.0, scale, local[4] = {0};

    /* Identify the number of blocks and their respective block sizes.
    Compute the square root of each diagonal block of U (either 1 x 1 or 2 x 2). */
    for (int j = 0; j < n;){
        position[nb] = j;
        if (j + 1 < n && T[(j+1) + j*ldT] != 0.0f){
            size[nb] = 2;
            sqrt2(&T[j + j*ldT], ldT, &U[j + j*ldU], ldU);
            j = j + 2;
        } else {
            size[nb] = 1;
            U[j + j*ldU] = sqrtf(T[j + j*ldT]);
            j = j + 1;
        }
        nb = nb + 1;
    }

    /* Compute the off-diagonal blocks of U. */
    for (int j = 1; j < nb; j++){
        for (int i = j - 1; i >= 0; i--){            
            pi = position[i]; pj = position[j]; ni = size[i]; nj = size[j];    
            slacpy_("A", &ni, &nj, &T[pi + pj * ldT], &ldT, local, &ldC); /* Copy the (i,j) block of T to C */
            if (j > i + 1){ /* Use BLAS3 operations to compute the sum of block matrices' inner product. */
                ks = position[i+1]; kw = position[j] - ks; 
                sgemm_("N", "N", &ni, &nj, &kw, &sgamma, &U[pi + ks * ldU], &ldU, &U[ks + pj * ldU], &ldU, &salpha, local, &ldC);
            }
            /* Compute the Sylvester equation U_{ii}U_{ij} + U_{ij}U_{jj} = local. */
            strsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * ldU], &ldU, &U[pj + pj * ldU], &ldU, local, &ldC, &scale, &info);
            slacpy_("A", &ni, &nj, local, &ldC, &U[pi + pj * ldU], &ldU); /* Copy the computed solution back to U. */
        }
    }
    free(position);
    free(size);
}

/* Compute the square root of a 2 x 2 matrix. */
void sqrt2(float *A, int ldA, float *U, int ldU){
        
    float a = A[0], b = A[ldA], c = A[1], d = A[1 + ldA];
    float s = sqrtf(a * d - b * c);
    float scale = sqrtf(a + d + 2.0f * s);
    
    U[0] = (a + s) / scale;
    U[1] = c / scale;
    U[ldU] = b / scale;
    U[1 + ldU] = (d + s) / scale;
}