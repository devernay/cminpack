/* Internal header file for cminpack, by Frederic Devernay. */
#ifndef __MINPACKP_H__
#define __MINPACKP_H__

#ifndef __CMINPACK_H__
#error "minpackP.h in an internal cminpack header, and must be included after all other headers (including cminpack.h)"
#endif

#include <float.h>
/* declare the functions remapped below before defining the macros */
#include <math.h>
#include <stdlib.h>

#define double_EPSILON DBL_EPSILON
#define double_MIN DBL_MIN
#define double_MAX DBL_MAX
/* For the IBM double-double long double (e.g. Linux ppc64le), LDBL_EPSILON is
   the smallest denormal, since 1+x is representable for any x: its machine
   precision is 2^-105 (106-bit mantissa). */
#if LDBL_MANT_DIG == 106
#define long_double_EPSILON 0x1p-105L
#else
#define long_double_EPSILON LDBL_EPSILON
#endif
#define long_double_MIN LDBL_MIN
#define long_double_MAX LDBL_MAX
#define float_EPSILON FLT_EPSILON
#define float_MIN FLT_MIN
#define float_MAX FLT_MAX
#define half_EPSILON HALF_EPSILON
#define half_MIN HALF_NRM_MIN
#define half_MAX HALF_MAX

#define real __cminpack_real__
#ifdef __cminpack_long_double__
#define realm long_double
#define fabs(x) fabsl(x)
#define sqrt(x) sqrtl(x)
#define log(x) logl(x)
#define exp(x) expl(x)
#define sin(x) sinl(x)
#define cos(x) cosl(x)
#define tan(x) tanl(x)
#define asin(x) asinl(x)
#define acos(x) acosl(x)
#define atan(x) atanl(x)
#define floor(x) floorl(x)
#define ceil(x) ceill(x)
#else
#define realm real
#ifdef __cminpack_float__
#define fabs(x) fabsf(x)
#define sqrt(x) sqrtf(x)
#define log(x) logf(x)
#define exp(x) expf(x)
#define sin(x) sinf(x)
#define cos(x) cosf(x)
#define tan(x) tanf(x)
#define asin(x) asinf(x)
#define acos(x) acosf(x)
#define atan(x) atanf(x)
#define floor(x) floorf(x)
#define ceil(x) ceilf(x)
#endif
#endif
/* UCRT's stdlib.h (in C) and windows.h define min and max (C4005 on
   redefinition). #undef rather than #ifndef: theirs use <, ours <= and >=,
   which differ on ties and NaN, and ours were already the ones in effect. */
#undef min
#undef max
/* NOTE: these function-like macros evaluate their arguments more than once, so
   callers must pass side-effect-free, cheap expressions (cminpack's own code
   always passes plain variables or precomputed temporaries such as d1/d2). */
#define min(a,b) ((a) <= (b) ? (a) : (b))
#define max(a,b) ((a) >= (b) ? (a) : (b))
#define abs(x) ((x) >= 0 ? (x) : -(x))
/* qrfac and qform transform CMINPACK_BLOCK columns at a time (default 4).
   It can be set at compile time: e.g. -DCMINPACK_BLOCK=8 is faster on arm64,
   which has more floating-point registers. */
#ifndef CMINPACK_BLOCK
#define CMINPACK_BLOCK 4
#endif
#define TRUE_ (1)
#define FALSE_ (0)

#endif /* !__MINPACKP_H__ */
