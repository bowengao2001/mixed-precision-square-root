#ifndef TESTFUNC_H
#define TESTFUNC_H

#include <stdlib.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

float srandunif();
double drandunif();

void sgenmat(int m, int n, float A[], int ldA);
void dgenmat(int m, int n, double A[], int ldA);

void sgenspdmat(char uplo, int n, float A[], int ldA, void *work);
void dgenspdmat(char uplo, int n, double A[], int ldA, void *work);

void iprintmat(char *name, int m, int n, int A[], int ldA);
void sprintmat(char *name, int m, int n, float A[], int ldA);
void dprintmat(char *name, int m, int n, double A[], int ldA);

double dave(int n, double *A);

#ifdef __cplusplus
}
#endif
#endif