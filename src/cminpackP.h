/* Internal header file for cminpack, by Frederic Devernay. */
#ifndef __CMINPACKP_H__
#define __CMINPACKP_H__

#ifndef __CMINPACK_H__
#error "cminpackP.h is an internal cminpack header, and must be included after all other headers (including cminpack.h)"
#endif

#if (defined (USE_BLAS) || defined (USE_LAPACK)) && !defined (__cminpack_double__) && !defined (__cminpack_float__)
#error "cminpack can use cblas and lapack only in double or single precision mode"
#endif

#ifdef USE_BLAS
#ifndef __cminpack_blasint__
#define __cminpack_blasint__ int
#endif
/* sdot and snrm2 return double in Accelerate's Fortran BLAS (the f2c
   convention) and float in the others (OpenBLAS, reference BLAS, ...).
   CMake defines CMINPACK_BLAS_F2C to 1 for Accelerate and to 0 otherwise;
   without it, the f2c convention is assumed on Apple platforms (#245). */
#ifndef CMINPACK_BLAS_F2C
#ifdef __APPLE__
#define CMINPACK_BLAS_F2C 1
#else
#define CMINPACK_BLAS_F2C 0
#endif
#endif
#if CMINPACK_BLAS_F2C && defined(__cminpack_float__)
#define __cminpack_blasreal__ double
#else
#define __cminpack_blasreal__ __cminpack_real__
#endif
__cminpack_blasreal__ __cminpack_blas__(dot)(
  const __cminpack_blasint__ *N, const __cminpack_real__ *X, const __cminpack_blasint__ *incX,
  const __cminpack_real__ *Y, const __cminpack_blasint__ *incY);
__cminpack_blasreal__ __cminpack_blas__(nrm2)(
  const __cminpack_blasint__ *N, const __cminpack_real__ *X, const __cminpack_blasint__ *incX);
void __cminpack_blas__(swap)(
  const __cminpack_blasint__ *N, __cminpack_real__ *X, const __cminpack_blasint__ *incX,
  __cminpack_real__ *Y, const __cminpack_blasint__ *incY);
void __cminpack_blas__(rot)(
  const __cminpack_blasint__ *N, __cminpack_real__ *X, const __cminpack_blasint__ *incX,
  __cminpack_real__ *Y, const __cminpack_blasint__ *incY, const __cminpack_real__ *c, const __cminpack_real__ *s);
void __cminpack_blas__(trsv)(
  const char *Uplo,
  const char *TransA, const char *Diag,
  const __cminpack_blasint__ *N, const __cminpack_real__ *A, const __cminpack_blasint__ *lda, __cminpack_real__ *X,
  const __cminpack_blasint__ *incX);
#endif /* USE_BLAS */

#ifdef USE_LAPACK
#if defined(__LP64__) /* In LP64 match sizes with the 32 bit ABI */
typedef int 		__CLPK_integer;
typedef int 		__CLPK_logical;
typedef __CLPK_logical 	(*__CLPK_L_fp)();
typedef int 		__CLPK_ftnlen;
#else
typedef long int 	__CLPK_integer;
typedef long int 	__CLPK_logical;
typedef __CLPK_logical 	(*__CLPK_L_fp)();
typedef long int 	__CLPK_ftnlen;
#endif
void __cminpack_lapack__(lartg_)(
  __cminpack_real__ *f, __cminpack_real__ *g, __cminpack_real__ *cs,
  __cminpack_real__ *sn, __cminpack_real__ *r__);
void __cminpack_lapack__(geqp3_)(
  __CLPK_integer *m, __CLPK_integer *n, __cminpack_real__ *a, __CLPK_integer * lda,
  __CLPK_integer *jpvt, __cminpack_real__ *tau, __cminpack_real__ *work, __CLPK_integer *lwork,
  __CLPK_integer *info);
void __cminpack_lapack__(geqrf_)(
  __CLPK_integer *m, __CLPK_integer *n, __cminpack_real__ *a, __CLPK_integer * lda,
  __cminpack_real__ *tau, __cminpack_real__ *work, __CLPK_integer *lwork, __CLPK_integer *info);
#endif

/* CMINPACK_INTERNAL marks the functions below, shared between the source
   files of the library but not part of the API: with GCC and Clang on ELF
   and Mach-O, hidden visibility keeps them out of the shared library's
   exported symbols. A DLL built with MSVC or MinGW exports only the
   CMINPACK_EXPORT (and MINPACK_EXPORT) functions of cminpack.h and
   minpack.h, so nothing is needed there. On Cygwin, ld auto-exports every
   global of a DLL, these internals included: not handled. Static libraries
   keep them as global symbols. */
#if defined(__GNUC__) && !defined(_WIN32) && !defined(__CYGWIN__) && !defined(__CUDACC__)
#define CMINPACK_INTERNAL __attribute__((visibility("hidden")))
#else
#define CMINPACK_INTERNAL
#endif

/* lmcore and hybcore: the iterations shared by lmdif and lmder (in lmder.c),
   and by hybrd and hybrj (in hybrj.c). Internal: not part of the API. The
   callbacks are described in lmder.c and hybrj.c. lmcore also does the
   bounded iteration of lmder_bc and lmdif_bc: lb, ub and wab are NULL for
   lmder and lmdif. */
typedef int (*cminpack_lmcore_fcn)(void *data, int m, int n,
  const __cminpack_real__ *x, __cminpack_real__ *fvec, int iflag);
typedef int (*cminpack_lmcore_jac)(void *data, int m, int n,
  __cminpack_real__ *x, __cminpack_real__ *fvec, __cminpack_real__ *fjac,
  int ldfjac, __cminpack_real__ *wa);
__cminpack_attr__ CMINPACK_INTERNAL
int __cminpack_func__(lmcore)(cminpack_lmcore_fcn fcn, cminpack_lmcore_jac jac,
  void *data, int jac_nfev, int m, int n, __cminpack_real__ *x,
  __cminpack_real__ *fvec, __cminpack_real__ *fjac, int ldfjac,
  __cminpack_real__ ftol, __cminpack_real__ xtol, __cminpack_real__ gtol,
  int maxfev, __cminpack_real__ *diag, int mode, __cminpack_real__ factor,
  int nprint, int *nfev, int *njev, int *ipvt, __cminpack_real__ *qtf,
  __cminpack_real__ *wa1, __cminpack_real__ *wa2, __cminpack_real__ *wa3,
  __cminpack_real__ *wa4, const __cminpack_real__ *lb,
  const __cminpack_real__ *ub, __cminpack_real__ *wab);
__cminpack_attr__ CMINPACK_INTERNAL
int __cminpack_func__(lmbc_check)(int n, const __cminpack_real__ *x,
  const __cminpack_real__ *lb, const __cminpack_real__ *ub);
__cminpack_attr__ CMINPACK_INTERNAL
int __cminpack_func__(lmbc_frozen)(int j, const __cminpack_real__ *x,
  const __cminpack_real__ *lb, const __cminpack_real__ *ub,
  const __cminpack_real__ *g);
__cminpack_attr__ CMINPACK_INTERNAL
__cminpack_real__ __cminpack_func__(lmbc_step)(int n,
  const __cminpack_real__ *x, const __cminpack_real__ *lb,
  const __cminpack_real__ *ub, const __cminpack_real__ *diag,
  __cminpack_real__ delta, __cminpack_real__ deltap, __cminpack_real__ par,
  __cminpack_real__ *fjac, int ldfjac, int *ipvt, __cminpack_real__ *qtf,
  __cminpack_real__ fnorm, __cminpack_real__ epsmch, __cminpack_real__ *s,
  __cminpack_real__ *xs, __cminpack_real__ *prered,
  __cminpack_real__ *dirder, int *shortened, __cminpack_real__ *wab,
  __cminpack_real__ *wa, __cminpack_real__ *wa4);
/* with bounds, the longest step accepted from lmpar, as a multiple of its
   radius: a longer one (only after the 10 iterations of lmpar) is scaled
   back to this length */
#define LMBC_PMAX 1.1

typedef int (*cminpack_hybcore_fcn)(void *data, int n,
  const __cminpack_real__ *x, __cminpack_real__ *fvec, int iflag);
typedef int (*cminpack_hybcore_jac)(void *data, int n,
  __cminpack_real__ *x, __cminpack_real__ *fvec, __cminpack_real__ *fjac,
  int ldfjac, __cminpack_real__ *wa1, __cminpack_real__ *wa2);
__cminpack_attr__ CMINPACK_INTERNAL
int __cminpack_func__(hybcore)(cminpack_hybcore_fcn fcn, cminpack_hybcore_jac jac,
  void *data, int jac_nfev, int n, __cminpack_real__ *x,
  __cminpack_real__ *fvec, __cminpack_real__ *fjac, int ldfjac,
  __cminpack_real__ xtol, int maxfev, __cminpack_real__ *diag, int mode,
  __cminpack_real__ factor, int nprint, int *nfev, int *njev,
  __cminpack_real__ *r, int lr, __cminpack_real__ *qtf,
  __cminpack_real__ *wa1, __cminpack_real__ *wa2, __cminpack_real__ *wa3,
  __cminpack_real__ *wa4);

#include "minpackP.h"

#endif /* !__CMINPACKP_H__ */
