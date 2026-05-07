#include "mysqrtm.h"
#include "f77blas_lapack.h"
#include "my_wtime.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int split_matrix(int n, float *A, int ldA){
    int m = n / 2;  
    if (m > 0 && A[m + (m - 1) * ldA] != 0.0f)
        m += 1;    
    return m;
}

void inner(int m, int n, int blks, float *A, int ldA, float *B, int ldB, float *C, int ldC, float *works){
    int isgn = 1, info;
    float salpha = 1.0, sgamma = -1.0;
    float *A11, *A12, *A22, *B11, *B12, *B22, *C11, *C12, *C21, *C22;

    if (m <= blks && n <= blks){
        strsyl_("N", "N", &isgn, &m, &n, A, &ldA, B, &ldB, C, &ldC, works, &info);
    } else {
        int kA = split_matrix(m, A, ldA);
        int kB = split_matrix(n, B, ldB);
        int mkA = m - kA, nkB = n - kB;

        A11 = &A[0];
        A12 = &A[kA * ldA];
        A22 = &A[kA * ldA + kA];
        B11 = &B[0];
        B12 = &B[kB * ldB];
        B22 = &B[kB * ldB + kB];
        C11 = &C[0];
        C12 = &C[kB * ldC];
        C21 = &C[kA];
        C22 = &C[kA + kB * ldC];

        inner(mkA, kB, blks, A22, ldA, B11, ldB, C21, ldC, works);
        sgemm_("N", "N", &kA, &kB, &mkA, &sgamma, A12, &ldA, C21, &ldC, &salpha, C11, &ldC);
        inner(kA, kB, blks, A11, ldA, B11, ldB, C11, ldC, works);
        sgemm_("N", "N", &mkA, &nkB, &kB, &sgamma, C21, &ldC, B12, &ldB, &salpha, C22, &ldC);
        inner(mkA, nkB, blks, A22, ldA, B22, ldB, C22, ldC, works);
        sgemm_("N", "N", &kA, &nkB, &mkA, &sgamma, A12, &ldA, C22, &ldC, &salpha, C12, &ldC);
        sgemm_("N", "N", &kA, &nkB, &kB, &sgamma, C11, &ldC, B12, &ldB, &salpha, C12, &ldC);
        inner(kA, nkB, blks, A11, ldA, B22, ldB, C12, ldC, works);
    }
}