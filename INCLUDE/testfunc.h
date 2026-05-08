#ifndef TESTFUNC_H
#define TESTFUNC_H

#include <stdlib.h>
#include <stdio.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

float srandunif();
double drandunif();

void sgenmat(int m, int n, float A[], int ldA);
void dgenmat(int m, int n, double A[], int ldA);
void cgenmat(int m, int n, float complex A[], int ldA);
void zgenmat(int m, int n, double complex A[], int ldA);

void sgenspdmat(char uplo, int n, float A[], int ldA, void *work);
void dgenspdmat(char uplo, int n, double A[], int ldA, void *work);

void iprintmat(char *name, int m, int n, int A[], int ldA);
void sprintmat(char *name, int m, int n, float A[], int ldA);
void dprintmat(char *name, int m, int n, double A[], int ldA);
double rand_normal();

double dave(int n, double *A);

#ifdef __cplusplus
}
#endif
#endif