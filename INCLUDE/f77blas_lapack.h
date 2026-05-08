#ifndef F77BLAS_LAPACK_H
#define F77BLAS_LAPACK_H

#include <complex.h>
#include <string.h>
#ifdef __cplusplus
extern "C" {
#endif

void xerbla_(char *srname, int *info);

void sswap_(int *n, float x[], int *incx, float y[], int *incy);
void dswap_(int *n, double x[], int *incx, double y[], int *incy);

void sscal_(int *n, float *alpha, float x[], int *incx);
void dscal_(int *n, double *alpha, double x[], int *incx);

void slaset_(char *uplo, int *m, int *n, float *alpha, float *beta, float *A, int *ldA);
void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *A, int *ldA);

void scopy_(int *n, float x[], int *incx, float y[], int *incy);
void dcopy_(int *n, double x[], int *incx, double y[], int *incy);

void saxpy_(int *n, float *alpha, float x[], int *incx, float y[], int *incy);
void daxpy_(int *n, double *alpha, double x[], int *incx, double y[], int *incy);

float snrm2_(int *n, float x[], int *incx);
double dnrm2_(int *n, double x[], int *incx);

float sasum_(int *n, float x[], int *incx);
double dasum_(int *n, double x[], int *incx);

int isamax_(int *n, float x[], int *incx);
int idamax_(int *n, double x[], int *incx);

void sgemv_(char *trans, int *m, int *n, float *alpha, float A[], int *ldA,
        float x[], int *incx, float *beta, float y[], int *incy);
void dgemv_(char *trans, int *m, int *n, double *alpha, double A[], int *ldA,
        double x[], int *incx, double *beta, double y[], int *incy);

void stbsv_(char *uplo, char *trans, char *diag, int *n, int *k, float A[], int *ldA, float x[], int *incx);
void dtbsv_(char *uplo, char *trans, char *diag, int *n, int *k, double A[], int *ldA, double x[], int *incx);

void ssyrk_(char *uplo, char *trans, int *n, int *k, float *alpha,
        float *A, int *ldA, float *beta, float *C, int *ldC);
void dsyrk_(char *uplo, char *trans, int *n, int *k, double *alpha,
        double *A, int *ldA, double *beta, double *C, int *ldC);

void sgemm_(char *transA, char *transB, int *m, int *n, int *k, float *alpha, float *A,
        int *ldA, float *B, int *ldB, float *beta, float *C, int *ldC);
void dgemm_(char *transA, char *transB, int *m, int *n, int *k, double *alpha, double *A,
        int *ldA, double *B, int *ldB, double *beta, double *C, int *ldC);
void cgemm_(char *transA, char *transB, int *m, int *n, int *k, float complex *alpha, float complex *A,
        int *ldA, float complex *B, int *ldB, float complex *beta, float complex *C, int *ldC);
void zgemm_(char *transA, char *transB, int *m, int *n, int *k, double complex *alpha, double complex *A,
        int *ldA, double complex *B, int *ldB, double complex *beta, double complex *C, int *ldC);

void slacpy_(char *uplo, int *m, int *n, float *A, int *ldA, float *B, int *ldB);
void dlacpy_(char *uplo, int *m, int *n, double *A, int *ldA, double *B, int *ldB);
void clacpy_(char *uplo, int *m, int *n, float complex *A, int *ldA, float complex *B, int *ldB);
void zlacpy_(char *uplo, int *m, int *n, double complex *A, int *ldA, double complex *B, int *ldB);

float slange_(char *norm, int *m, int *n, float *A, int *ldA, float *work);
double dlange_(char *norm, int *m, int *n, double *A, int *ldA, double *work);
float clange_(char *norm, int *m, int *n, float complex *A, int *ldA, float *work);
double zlange_(char *norm, int *m, int *n, double complex *A, int *ldA, double *work);

void slascl2_(int *m, int *n, float *D, float *X, int *ldX);
void dlascl2_(int *m, int *n, double *D, double *X, int *ldX);

void slag2d_(int *m, int *n, float *As, int *ldAs, double *A, int *ldA, int *info);
void dlag2s_(int *m, int *n, double *Ad, int *ldAd, float *A, int *ldA, int *info);
void clag2z_(int *m, int *n, float complex *As, int *ldAs, double complex *A, int *ldA, int *info);
void zlag2c_(int *m, int *n, double complex *Ad, int *ldAd, float complex *A, int *ldA, int *info);

void ssyevd_(char *jobz, char *uplo, int *n, float *A, int *ldA, float *W,
        float *work, int *lwork, int *iwork, int *liwork, int *info);
void dsyevd_(char *jobz, char *uplo, int *n, double *A, int *ldA, double *W,
        double *work, int *lwork, int *iwork, int *liwork, int *info);

void sgeqrf_(int *m, int *n, float *A, int *ldA, float *tau, float *work, int *lwork, int *info);
void dgeqrf_(int *m, int *n, double *A, int *ldA, double *tau, double *work, int *lwork, int *info);

void sormqr_(char *side, char *trans, int *m, int *n, int *k, float *A, int *ldA,
        float *tau, float *C, int *ldC, float *work, int *lwork, int *info);
void dormqr_(char *side, char *trans, int *m, int *n, int *k, double *A, int *ldA,
        double *tau, double *C, int *ldC, double *work, int *lwork, int *info);

void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *A, int *ldA, float *S,
        float *U, int *ldU, float *VT, int *ldVT, float *work, int *lwork, int *info);
void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *A, int *ldA, double *S,
        double *U, int *ldU, double *VT, int *ldVT, double *work, int *lwork, int *info);

void sgees_(char *jobvs, char *sort, int (*select)(float*, float*), int *n,
        float *A, int *ldA, int *sdim, float *wr, float *wi, float *vs,
        int *ldvs, float *work, int *lwork, int *bwork, int *info);
void dgees_(char *jobvs, char *sort, int (*select)(double*, double*), int *n,
        double *A, int *ldA, int *sdim, double *wr, double *wi, double *vs,
        int *ldvs, double *work, int *lwork, int *bwork, int *info);
void cgees_(char *jobvs, char *sort, int (*select)(float complex*), int *n, float complex *A,
        int *ldA, int *sdim, float complex *w, float complex *vs, int *ldvs,
        float complex *work, int *lwork, float *rwork, int *bwork, int *info);        
void zgees_(char *jobvs, char *sort, int (*select)(double complex*), int *n, double complex *A,
        int *ldA, int *sdim, double complex *w, double complex *vs, int *ldvs,
        double complex *work, int *lwork, double *rwork, int *bwork, int *info);

void ssyev_(char *jobz, char *uplo, int *n, float *A, int *ldA,
        float *w, float *work, int *lwork, int *info);
void dsyev_(char *jobz, char *uplo, int *n, double *A, int *ldA,
        double *w, double *work, int *lwork, int *info);

void strsyl_(char *trana, char *tranb, int *isgn, int *m, int *n, float *A, int *ldA, 
        float *B, int *ldB, float *C, int *ldC, float *scale, int *info);
void dtrsyl_(char *trana, char *tranb, int *isgn, int *m, int *n, double *A, int *ldA, 
        double *B, int *ldB, double *C, int *ldC, double *scale, int *info);
void ctrsyl_(char *trana, char *tranb, int *isgn, int *m, int *n, float complex *A, int *ldA, 
        float complex *B, int *ldB, float complex *C, int *ldC, float *scale, int *info);
void ztrsyl_(char *trana, char *tranb, int *isgn, int *m, int *n, double complex *A, int *ldA, 
        double complex *B, int *ldB, double complex *C, int *ldC, double *scale, int *info);

#ifdef __cplusplus
}
#endif

#endif
