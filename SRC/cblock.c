#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>

void csqrtm_base(int n, float complex *T, int ldT, float complex *U, int ldU){
    for (int j = 0; j < n; j++){
        U[j + j * ldU] = csqrtf(T[j + j * ldT]);
        if (crealf(U[j + j * ldU]) < 1e-7){ 
            if (cimagf(U[j + j * ldU]) < 0)
                U[j + j * ldU] = -U[j + j * ldU];
            else if (crealf(U[j + j * ldU]) < 0)
                U[j + j * ldU] = -U[j + j * ldU];
        }
    }
    for (int j = 1; j < n; j++){
        for (int i = j - 1; i >= 0; i--){
            float complex sum = 0.0f + 0.0f * I;
            for (int k = i + 1; k < j; k++)
                sum += U[i + k * ldU] * U[k + j * ldU];
            if (cabsf(U[i + i * ldU] + U[j + j * ldU]) > 1e-10f)
                U[i + j * ldU] = (T[i + j * ldT] - sum) / (U[i + i * ldU] + U[j + j * ldU]);
            else
                printf("Warning! Denominator too small at (%d, %d).\n", i, j);
        }
    }
}

void zsqrtm_base(int n, double complex *T, int ldT, double complex *U, int ldU){
    for (int j = 0; j < n; j++){
        U[j + j * ldU] = csqrt(T[j + j * ldT]);
        if (creal(U[j + j * ldU]) < 1e-7){ 
            if (cimag(U[j + j * ldU]) < 0)
                U[j + j * ldU] = -U[j + j * ldU];
            else if (creal(U[j + j * ldU]) < 0)
                U[j + j * ldU] = -U[j + j * ldU];
        }
    }
    for (int j = 1; j < n; j++){
        for (int i = j - 1; i >= 0; i--){
            double complex sum = 0.0 + 0.0 * I;
            for (int k = i + 1; k < j; k++)
                sum += U[i + k * ldU] * U[k + j * ldU];
            U[i + j * ldU] = (T[i + j * ldT] - sum) / (U[i + i * ldU] + U[j + j * ldU]);
        }
    }
}