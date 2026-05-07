#include <math.h>
#include "testfunc.h"

/* Return a random number in [-1, 1]. */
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
            A[i + j*ldA] = (i == j) ? ((double) n/2.0) : 0.0;
            A[i + j*ldA] += drandunif();
        }
    }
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