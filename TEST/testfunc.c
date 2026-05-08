#include <math.h>
#include <complex.h>
#include "testfunc.h"
#include "f77blas_lapack.h"

/* Return a random number in [-1, 1] or [0, 1]. */
float srandunif(){
    float d = (float)rand()/(float)RAND_MAX;
    return 2.0f*d - 1.0f;
}

double drandunif(){
    double d = (double)rand()/(double)RAND_MAX;
    return d;
}

/* Generate a random test matrix. */
void sgenmat(int m, int n, float A[], int ldA){
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            A[i + j*ldA] = srandunif();
}

void dgenmat(int m, int n, double A[], int ldA){
    for (int j = 0; j < n; j++){
        for (int i = 0; i < m; i++){
            A[i + j*ldA] = drandunif() + ((i == j) ? 14.0 : 0.0);
        }
    }
}

void cgenmat(int m, int n, float complex A[], int ldA){
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            A[i + j*ldA] = srandunif() + srandunif() * I;
}

void zgenmat(int m, int n, double complex A[], int ldA){
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            A[i + j*ldA] = ((i==j) ? 10.0 : 0.0) + rand_normal() + 0.0 * I;
}

void sgenspdmat(char uplo, int n, float A[], int ldA, void *work){

    float one = 1.0, zero = 0.0;
    float *Awork = (float *)work;

    sgenmat(n, n, Awork, n);
    ssyrk_(&uplo, "T", &n, &n, &one, Awork, &n, &zero, A, &ldA);

    for (int j = 0; j < n; j++)
        for (int i = 0; i < j; i++)
            A[i + j*ldA] = A[j + i*ldA];
}

void dgenspdmat(char uplo, int n, double A[], int ldA, void *work){

    double one = 1.0, zero = 0.0;
    double *Awork = (double *)work;

    dgenmat(n, n, Awork, n);
    dsyrk_(&uplo, "T", &n, &n, &one, Awork, &n, &zero, A, &ldA);

    for (int j = 0; j < n; j++)
        for (int i = 0; i < j; i++)
            A[i + j*ldA] = 1.0 / (double) (i+j-1) + ((i==j) ? 1e-2 : 0.0);
}

/* Print a matrix. */
void iprintmat(char *name, int m, int n, int A[], int ldA){
    printf("%s = zeros(%d, %d);\n", name, m, n);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            printf("%s(%d, %d) = %d;\n", name, i + 1, j + 1, A[i + j*ldA]);
}

void sprintmat(char *name, int m, int n, float A[], int ldA){
    printf("%s = zeros(%d, %d);\n", name, m, n);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            printf("%s(%d, %d) = %+.8E;\n", name, i + 1, j + 1, A[i + j*ldA]);
}

void dprintmat(char *name, int m, int n, double A[], int ldA){
    printf("%s = zeros(%d, %d);\n", name, m, n);
    for (int j = 0; j < n; j++)
        for (int i = 0; i < m; i++)
            printf("%s(%d, %d) = %+.8E;\n", name, i + 1, j + 1, A[i + j*ldA]);
}

/* Compute the average of double precision scalars. */
double dave(int n, double *A){
    double sum = 0;
    for (int i = 0; i < n; i++)
        sum += A[i];
    return sum / n;
}

double rand_normal(){
    double u1, u2, radius, theta;
    u1 = ((double)rand() + 1.0) / ((double)RAND_MAX + 1.0);
    u2 = ((double)rand() + 1.0) / ((double)RAND_MAX + 1.0);
    radius = sqrt(-2.0 * log(u1));
    theta = 2.0 * M_PI * u2;
    return radius * cos(theta);
}