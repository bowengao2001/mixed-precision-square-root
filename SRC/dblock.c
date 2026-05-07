#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

void dsqrtm_base(int n, double *T, int ldT, double *U, int ldU){

    int *position = malloc(n * sizeof(int));
    int *size = malloc(n * sizeof(int));
    int nb = 0, isgn = 1, ldC = 2, pi, pj, ni, nj, ks, kw, info;
    double alpha = 1.0, gamma = -1.0, scale, local[4] = {0.0};

    for (int j = 0; j < n;){
        position[nb] = j;
        if (j + 1 < n && T[(j+1) + j*ldT] != 0.0){
            size[nb] = 2;
            dsqrt2(&T[j + j*ldT], ldT, &U[j + j*ldU], ldU);
            j = j + 2;
        } else {
            size[nb] = 1;
            U[j + j*ldU] = sqrt(T[j + j*ldT]);
            j = j + 1;
        }
        nb = nb + 1;
    }

    for (int j = 1; j < nb; j++){
        for (int i = j - 1; i >= 0; i--){            
            pi = position[i]; pj = position[j]; ni = size[i]; nj = size[j];    
            dlacpy_("A", &ni, &nj, &T[pi + pj * ldT], &ldT, local, &ldC);
            if (j > i + 1){
                ks = position[i+1]; kw = position[j] - ks; 
                dgemm_("N", "N", &ni, &nj, &kw, &gamma, &U[pi + ks * ldU], &ldU, &U[ks + pj * ldU], &ldU, &alpha, local, &ldC);
            }
            dtrsyl_("N", "N", &isgn, &ni, &nj, &U[pi + pi * ldU], &ldU, &U[pj + pj * ldU], &ldU, local, &ldC, &scale, &info);
            dlacpy_("A", &ni, &nj, local, &ldC, &U[pi + pj * ldU], &ldU);
        }
    }
    free(position);
    free(size);
}

void dsqrt2(double *A, int ldA, double *U, int ldU){
        
    double a = A[0], b = A[ldA], c = A[1], d = A[1 + ldA];
    double s = sqrt(a * d - b * c);
    double scale = sqrt(a + d + 2.0f * s);
    
    U[0] = (a + s) / scale;
    U[1] = c / scale;
    U[ldU] = b / scale;
    U[1 + ldU] = (d + s) / scale;
}