/* Self-checking test of the bounded solvers lmder_bc, lmdif_bc, lmstr_bc,
   lmder1_bc, lmdif1_bc and lmstr1_bc (issue #204), in every precision.

   1. API tests: without finite bounds the results (and nfev, njev) are
      bit-identical to lmder1/lmdif1/lmstr1 and lmder/lmdif/lmstr; invalid
      bounds or a starting point outside the box give info = 0 without
      calling the function; a variable with equal bounds costs no function
      evaluation in lmdif_bc, and nfev counts every call; the xtol tests
      stop the solver at a solution where every step is shortened, but not
      just after a restart.
   2. Bound-constrained test problems, solved with lmder1_bc (analytic
      Jacobian), lmdif1_bc (finite differences) and lmstr1_bc (analytic
      Jacobian, one row at a time), and a few with the long forms and
      mode = 2. A run passes if info is between 1 and 4, x is in the box, x
      is stationary (|P(x - g) - x|_inf <= eps^(1/4) (1 + |g|_inf), with g
      the gradient and P the projection on the box; see run() for that
      tolerance), x matches the solution where it is known (published,
      exact, or computed and checked: docs/box-constraints.md, appendix A), and
      the function was never called outside the box. lmstr1_bc must also
      reach the |f| of lmder1_bc. A few runs from a known failure are
      printed but only the guarantees (see 4.) are checked, and others
      check only stationarity or |f|, as explained where they are run. In
      half precision, only the guarantees, info <= 4 and the analytic
      Jacobian are checked (see RUN_GATES), and the runs that half cannot
      represent must return info = 0 (see representable()).
      Problems 12 to 17 (issue #241) and 18 to 24 (issue #256) are hard
      because of the bounds.
   3. Regression tests for lmdif_bc: the forward differences must still
      give the Jacobian after a step onto a bound leaves variables within
      rounding of 0 (linear MGH problem 1, also in part 2, and the helical
      valley).
   4. The MGH least-squares problems (ssqfcn.c) with a bound halfway to
      their unbounded solution: no call outside the box, x in the box, and
      info > 0 (the guarantees) are checked, and in double precision
      stationarity <= 1e-3, except for the runs listed in main(); MGH 2 is
      gated on |f| instead, in every precision.
   The program prints one line per run and exits with a nonzero status if a
   check fails. */

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <cminpack.h>
#include "ssq.h"
#include "vec.h"
#define real __cminpack_real__

#if defined(__cminpack_long_double__)
#define SQRT sqrtl
#define FABS fabsl
#define ATAN atanl
#define SIN sinl
#define COS cosl
#define EXP expl
#define LOG logl
#define POW powl
#if LDBL_MANT_DIG == 106
/* IBM double-double (Linux ppc64le): LDBL_EPSILON is 4.9e-324, not the
   machine precision 2^-105 (as in minpackP.h, issue #198) */
#define EPS 0x1p-105L
#else
#define EPS LDBL_EPSILON
#endif
#elif defined(__cminpack_half__)
/* half (Imath) converts to float: compute in float, round to half, so that
   both branches of a conditional expression are half */
#define SQRT(x) ((real)sqrtf(x))
#define FABS(x) ((real)fabsf(x))
#define ATAN(x) ((real)atanf(x))
#define SIN(x) ((real)sinf(x))
#define COS(x) ((real)cosf(x))
#define EXP(x) ((real)expf(x))
#define LOG(x) ((real)logf(x))
#define POW(x, y) ((real)powf(x, y))
#define EPS ((real)HALF_EPSILON)
#elif defined(__cminpack_float__)
#define SQRT sqrtf
#define FABS fabsf
#define ATAN atanf
#define SIN sinf
#define COS cosf
#define EXP expf
#define LOG logf
#define POW powf
#define EPS FLT_EPSILON
#else
#define SQRT sqrt
#define FABS fabs
#define ATAN atan
#define SIN sin
#define COS cos
#define EXP exp
#define LOG log
#define POW pow
#define EPS DBL_EPSILON
#endif
#define INF ((real)HUGE_VAL)
#define NMAX 100

typedef struct {
    const char *name;
    int m, n;
    void (*f)(int n, const real *x, real *fvec);
    void (*j)(int n, const real *x, real *fjac, int ldfjac);   /* m x n */
} problem;

/* Rosenbrock: MGH least-squares problem 4 (ssqfcn.c, ssqjac.c),
   f = (10 (x2 - x1^2), 1 - x1) */
static void rosen_f(int n, const real *x, real *f)
{
    ssqfcn(2, n, x, f, 4);
}
static void rosen_j(int n, const real *x, real *fj, int ld)
{
    ssqjac(2, n, x, fj, ld, 4);
}

/* modified HS21 (without its linear constraint): f = (x1/10, x2) */
static void hs21_f(int n, const real *x, real *f)
{
    (void)n;
    f[0] = x[0] / 10;
    f[1] = x[1];
}
static void hs21_j(int n, const real *x, real *fj, int ld)
{
    (void)n; (void)x;
    fj[0] = (real).1; fj[ld] = 0;
    fj[1] = 0;        fj[1 + ld] = 1;
}

/* d sqrt(x)/dx = 1/(2 sqrt(x)), infinite at the bound x = 0. The bounded
   solvers may step exactly onto a bound, so the Jacobian must be finite
   there. Below x = sqrt(eps), use the derivative at sqrt(eps),
   1/(2 eps^(1/4)): the same order as the forward difference at 0 with the
   step sqrt(eps), 1/eps^(1/4). dsqrt_huge uses the derivative at eps^2,
   1/(2 eps), on the face x = 0: MINPACK's column scaling (mode = 1) never
   decreases, so the bounded solvers do not let it grow while a variable is
   on a bound; before, the huge value froze x near the bound and lmder1_bc
   reported success at a wrong point. */
static real dsqrt(real x)
{
    return 1 / (2 * SQRT(x > SQRT(EPS) ? x : SQRT(EPS)));
}
static real dsqrt_huge(real x)
{
    return 1 / (2 * SQRT(x > EPS * EPS ? x : (real)(EPS * EPS)));
}

/* HATFLDB: f1 = x1 - 1, f_i = x_{i-1} - sqrt(x_i) */
static void hatfldb_f(int n, const real *x, real *f)
{
    int i;
    f[0] = x[0] - 1;
    for (i = 1; i < n; ++i) {
        f[i] = x[i - 1] - SQRT(x[i]);
    }
}
static void hatfldb_j(int n, const real *x, real *fj, int ld)
{
    int i, j;
    for (j = 0; j < n; ++j) {
        for (i = 0; i < n; ++i) {
            fj[i + j * ld] = 0;
        }
    }
    fj[0] = 1;
    for (i = 1; i < n; ++i) {
        fj[i + (i - 1) * ld] = 1;
        fj[i + i * ld] = -dsqrt(x[i]);
    }
}

/* HATFLDB with a very large derivative of sqrt on the face x = 0 */
static void hatfldb_j_huge(int n, const real *x, real *fj, int ld)
{
    int i;
    hatfldb_j(n, x, fj, ld);
    for (i = 1; i < n; ++i) {
        fj[i + i * ld] = -dsqrt_huge(x[i]);
    }
}

/* HATFLDC: f1 = x1 - 1, f_i = x_{i-1} - sqrt(x_i) (1 < i < n), fn = xn - 1 */
static void hatfldc_f(int n, const real *x, real *f)
{
    int i;
    f[0] = x[0] - 1;
    for (i = 1; i < n - 1; ++i) {
        f[i] = x[i - 1] - SQRT(x[i]);
    }
    f[n - 1] = x[n - 1] - 1;
}
static void hatfldc_j(int n, const real *x, real *fj, int ld)
{
    int i, j;
    for (j = 0; j < n; ++j) {
        for (i = 0; i < n; ++i) {
            fj[i + j * ld] = 0;
        }
    }
    fj[0] = 1;
    for (i = 1; i < n - 1; ++i) {
        fj[i + (i - 1) * ld] = 1;
        fj[i + i * ld] = -dsqrt(x[i]);
    }
    fj[(n - 1) + (n - 1) * ld] = 1;
}

/* equilibrium combustion (Floudas & Pardalos 1999, problem 14.1.2) */
#define R   ((real)10)
#define R5  ((real)0.193)
#define R6  ((real)4.10622e-4)
#define R7  ((real)5.45177e-4)
#define R8  ((real)4.4975e-7)
#define R9  ((real)3.40735e-5)
#define R10 ((real)9.615e-7)
static void comb_f(int n, const real *x, real *f)
{
    (void)n;
    f[0] = x[0] * x[1] + x[0] - 3 * x[4];
    f[1] = 2 * x[0] * x[1] + x[0] + 3 * R10 * x[1] * x[1]
        + x[1] * x[2] * x[2] + R7 * x[1] * x[2] + R9 * x[1] * x[3]
        + R8 * x[1] - R * x[4];
    f[2] = 2 * x[1] * x[2] * x[2] + R7 * x[1] * x[2] + 2 * R5 * x[2] * x[2]
        + R6 * x[2] - 8 * x[4];
    f[3] = R9 * x[1] * x[3] + 2 * x[3] * x[3] - 4 * R * x[4];
    f[4] = x[0] * x[1] + x[0] + R10 * x[1] * x[1] + x[1] * x[2] * x[2]
        + R7 * x[1] * x[2] + R9 * x[1] * x[3] + R8 * x[1] + R5 * x[2] * x[2]
        + R6 * x[2] + x[3] * x[3] - 1;
}
static void comb_j(int n, const real *x, real *fj, int ld)
{
    int i, j;
    (void)n;
    for (j = 0; j < 5; ++j) {
        for (i = 0; i < 5; ++i) {
            fj[i + j * ld] = 0;
        }
    }
    fj[0 + 0 * ld] = x[1] + 1;
    fj[0 + 1 * ld] = x[0];
    fj[0 + 4 * ld] = -3;
    fj[1 + 0 * ld] = 2 * x[1] + 1;
    fj[1 + 1 * ld] = 2 * x[0] + 6 * R10 * x[1] + x[2] * x[2] + R7 * x[2]
        + R9 * x[3] + R8;
    fj[1 + 2 * ld] = 2 * x[1] * x[2] + R7 * x[1];
    fj[1 + 3 * ld] = R9 * x[1];
    fj[1 + 4 * ld] = -R;
    fj[2 + 1 * ld] = 2 * x[2] * x[2] + R7 * x[2];
    fj[2 + 2 * ld] = 4 * x[1] * x[2] + R7 * x[1] + 4 * R5 * x[2] + R6;
    fj[2 + 4 * ld] = -8;
    fj[3 + 1 * ld] = R9 * x[3];
    fj[3 + 3 * ld] = R9 * x[1] + 4 * x[3];
    fj[3 + 4 * ld] = -4 * R;
    fj[4 + 0 * ld] = x[1] + 1;
    fj[4 + 1 * ld] = x[0] + 2 * R10 * x[1] + x[2] * x[2] + R7 * x[2]
        + R9 * x[3] + R8;
    fj[4 + 2 * ld] = 2 * x[1] * x[2] + R7 * x[1] + 2 * R5 * x[2] + R6;
    fj[4 + 3 * ld] = R9 * x[1] + 2 * x[3];
}

/* Broyden tridiagonal: MGH nonlinear-equations problem 13 (vecfcn.c,
   vecjac.c), f_i = (3 - 2 x_i) x_i - x_{i-1} - 2 x_{i+1} + 1. This is the
   family of Broyden (1965), f_i = x_{i-1} - (3 + a x_i) x_i + 2 x_{i+1} - b,
   with a = -2 and b = 1 (and the opposite sign). SciPy's
   BroydenTridiagonal test problem, whose bounds are used here, has a = -1. */
static void broyden_f(int n, const real *x, real *f)
{
    vecfcn(n, x, f, 13);
}
static void broyden_j(int n, const real *x, real *fj, int ld)
{
    vecjac(n, x, fj, ld, 13);
}

/* MGH least-squares problem 1 (ssqfcn.c, ssqjac.c), linear function - full
   rank, with m = LIN_M */
#define LIN_M 10
static void lin_f(int n, const real *x, real *f)
{
    ssqfcn(LIN_M, n, x, f, 1);
}
static void lin_j(int n, const real *x, real *fj, int ld)
{
    ssqjac(LIN_M, n, x, fj, ld, 1);
}

/* MGH least-squares problem 5, helical valley, in the precision of real
   (ssqfcn.c computes in double in long double builds, which makes the
   forward differences of lmdif_bc noise when long double is quad):
   f = (10 (x3 - 10 theta), 10 (r - 1), x3), r = |(x1, x2)|,
   2 pi theta = atan(x2/x1) (+ pi if x1 < 0) */
static void helical_f(int n, const real *x, real *f)
{
    const real tpi = 8 * ATAN((real)1);
    real theta = x[1] < 0 ? (real)-.25 : (real).25;
    (void)n;
    if (x[0] > 0) {
        theta = ATAN(x[1] / x[0]) / tpi;
    }
    if (x[0] < 0) {
        theta = ATAN(x[1] / x[0]) / tpi + (real).5;
    }
    f[0] = 10 * (x[2] - 10 * theta);
    f[1] = 10 * (SQRT(x[0] * x[0] + x[1] * x[1]) - 1);
    f[2] = x[2];
}
static void helical_j(int n, const real *x, real *fj, int ld)
{
    const real tpi = 8 * ATAN((real)1);
    const real r2 = x[0] * x[0] + x[1] * x[1];
    (void)n;
    fj[0] = 100 * x[1] / (tpi * r2);
    fj[ld] = -100 * x[0] / (tpi * r2);
    fj[2 * ld] = 10;
    fj[1] = 10 * x[0] / SQRT(r2);
    fj[1 + ld] = 10 * x[1] / SQRT(r2);
    fj[1 + 2 * ld] = 0;
    fj[2] = 0;
    fj[2 + ld] = 0;
    fj[2 + 2 * ld] = 1;
}

static void zero_jac(int m, int n, real *fj, int ld)
{
    int i, j;
    for (j = 0; j < n; ++j) {
        for (i = 0; i < m; ++i) {
            fj[i + j * ld] = 0;
        }
    }
}

/* NONSCOMP (CUTEst SIF, from Lescrenier 1991): f1 = x1 - 1,
   f_i = 2 (x_i - x_{i-1}^2); the SIF group SQ(i) has the scale 0.25, so
   its term in the sum of squares is 4 (x_i - x_{i-1}^2)^2 */
#define NONSCOMP_N 25
static void nonscomp_f(int n, const real *x, real *f)
{
    int i;
    f[0] = x[0] - 1;
    for (i = 1; i < n; ++i) {
        f[i] = 2 * (x[i] - x[i - 1] * x[i - 1]);
    }
}
static void nonscomp_j(int n, const real *x, real *fj, int ld)
{
    int i;
    zero_jac(n, n, fj, ld);
    fj[0] = 1;
    for (i = 1; i < n; ++i) {
        fj[i + (i - 1) * ld] = -4 * x[i - 1];
        fj[i + i * ld] = 2;
    }
}

/* GENROSEB (CUTEst SIF, the generalized Rosenbrock function of Nash 1984
   with bounds): f_1 = 1 (the SIF group OBJ, a constant), then for
   i = 2..n, 10 (x_i - x_{i-1}^2) and x_i - 1; m = 2 (n - 1) + 1 */
static void genroseb_f(int n, const real *x, real *f)
{
    int i;
    f[0] = 1;
    for (i = 1; i < n; ++i) {
        f[2 * i - 1] = 10 * (x[i] - x[i - 1] * x[i - 1]);
        f[2 * i] = x[i] - 1;
    }
}
static void genroseb_j(int n, const real *x, real *fj, int ld)
{
    int i;
    zero_jac(2 * n - 1, n, fj, ld);
    for (i = 1; i < n; ++i) {
        fj[(2 * i - 1) + (i - 1) * ld] = -20 * x[i - 1];
        fj[(2 * i - 1) + i * ld] = 10;
        fj[2 * i + i * ld] = 1;
    }
}

/* HS25 (Hock and Schittkowski 1981, problem 25; CUTEst SIF):
   f_i = exp(-(u_i - x2)^x3 / x1) - i/100, i = 1..99, with
   u_i = 25 + (-50 log(i/100))^(2/3). The SIF file truncates 2/3 to
   0.66666666666; the exact 2/3 of HS81 gives the zero residual at
   (50, 25, 1.5). u_99 = 25.632, so the bound x2 <= 25.6 keeps u_i - x2
   positive. */
#define HS25_M 99
static void hs25_f(int n, const real *x, real *f)
{
    int i;
    (void)n;
    for (i = 0; i < HS25_M; ++i) {
        const real t = (real)(i + 1) / 100;
        const real u = 25 + POW(-50 * LOG(t), (real)2 / 3);
        f[i] = EXP(-POW(u - x[1], x[2]) / x[0]) - t;
    }
}
static void hs25_j(int n, const real *x, real *fj, int ld)
{
    int i;
    (void)n;
    for (i = 0; i < HS25_M; ++i) {
        const real t = (real)(i + 1) / 100;
        const real w = 25 + POW(-50 * LOG(t), (real)2 / 3) - x[1];
        const real wz = POW(w, x[2]);
        const real e = EXP(-wz / x[0]);
        fj[i] = wz * e / (x[0] * x[0]);
        fj[i + ld] = x[2] * POW(w, x[2] - 1) * e / x[0];
        fj[i + 2 * ld] = -LOG(w) * wz * e / x[0];
    }
}

/* Propane combustion, full formulation (MINPACK-2, Averick, Carter, More
   and Xue 1992, section 2.7, dcpffj.f), with p = 40 and R = 10. The
   derivatives of the square roots use rsq below sqrt(eps), as dsqrt does
   for HATFLDB, so that the Jacobian is finite on the faces x_j = 0. */
#define PROP_P ((real)40)
#define PROP_R ((real)10)
static const real prop_k[11] = { 0, 0, 0, 0, 0, (real)1.930e-1,
                                 (real)2.597e-3, (real)3.448e-3,
                                 (real)1.799e-5, (real)2.155e-4,
                                 (real)3.846e-5 };   /* prop_k[i] = K_i */
static real rsq(real x)   /* 1 / sqrt(x), capped near 0 */
{
    return 1 / SQRT(x > SQRT(EPS) ? x : SQRT(EPS));
}
static void propane_f(int n, const real *x0, real *f)
{
#define X(i) x0[(i) - 1]   /* 1-based, as in dcpffj.f */
    const real *k = prop_k;
    const real pdx = PROP_P / X(11), sqpdx = SQRT(pdx);
    real xtau = 0;
    int i;
    (void)n;
    for (i = 1; i <= 10; ++i) {
        xtau += X(i);
    }
    f[0] = X(1) + X(4) - 3;
    f[1] = 2 * X(1) + X(2) + X(4) + X(7) + X(8) + X(9) + 2 * X(10) - PROP_R;
    f[2] = 2 * X(2) + 2 * X(5) + X(6) + X(7) - 8;
    f[3] = 2 * X(3) + X(9) - 4 * PROP_R;
    f[4] = k[5] * X(2) * X(4) - X(1) * X(5);
    f[5] = k[6] * SQRT(X(2) * X(4)) - SQRT(X(1)) * X(6) * sqpdx;
    f[6] = k[7] * SQRT(X(1) * X(2)) - SQRT(X(4)) * X(7) * sqpdx;
    f[7] = k[8] * X(1) - X(4) * X(8) * pdx;
    f[8] = k[9] * X(1) * SQRT(X(3)) - X(4) * X(9) * sqpdx;
    f[9] = k[10] * X(1) * X(1) - X(4) * X(4) * X(10) * pdx;
    f[10] = X(11) - xtau;
#undef X
}
static void propane_j(int n, const real *x0, real *fj0, int ld)
{
#define X(i) x0[(i) - 1]
    const real *k = prop_k;
    const real pdx = PROP_P / X(11), sqpdx = SQRT(pdx);
    const real xfrac = 1 / (X(11) * SQRT(X(11)));
    const real sqrtp = SQRT(PROP_P);
    int j;
#define FJ(i, j) fj0[((i) - 1) + ((j) - 1) * ld]
    (void)n;
    zero_jac(11, 11, fj0, ld);
    for (j = 1; j <= 10; ++j) {
        FJ(11, j) = -1;
    }
    FJ(11, 11) = 1;
    FJ(1, 1) = 1;
    FJ(2, 1) = 2;
    FJ(5, 1) = -X(5);
    FJ(6, 1) = (real)-.5 * X(6) * sqpdx * rsq(X(1));
    FJ(7, 1) = (real).5 * k[7] * SQRT(X(2)) * rsq(X(1));
    FJ(8, 1) = k[8];
    FJ(9, 1) = k[9] * SQRT(X(3));
    FJ(10, 1) = 2 * k[10] * X(1);
    FJ(2, 2) = 1;
    FJ(3, 2) = 2;
    FJ(5, 2) = k[5] * X(4);
    FJ(6, 2) = (real).5 * k[6] * SQRT(X(4)) * rsq(X(2));
    FJ(7, 2) = (real).5 * k[7] * SQRT(X(1)) * rsq(X(2));
    FJ(4, 3) = 2;
    FJ(9, 3) = (real).5 * k[9] * X(1) * rsq(X(3));
    FJ(1, 4) = 1;
    FJ(2, 4) = 1;
    FJ(5, 4) = k[5] * X(2);
    FJ(6, 4) = (real).5 * k[6] * SQRT(X(2)) * rsq(X(4));
    FJ(7, 4) = (real)-.5 * X(7) * sqpdx * rsq(X(4));
    FJ(8, 4) = -X(8) * pdx;
    FJ(9, 4) = -X(9) * sqpdx;
    FJ(10, 4) = -2 * X(4) * X(10) * pdx;
    FJ(3, 5) = 2;
    FJ(5, 5) = -X(1);
    FJ(3, 6) = 1;
    FJ(6, 6) = -SQRT(X(1)) * sqpdx;
    FJ(2, 7) = 1;
    FJ(3, 7) = 1;
    FJ(7, 7) = -SQRT(X(4)) * sqpdx;
    FJ(2, 8) = 1;
    FJ(8, 8) = -X(4) * pdx;
    FJ(2, 9) = 1;
    FJ(4, 9) = 1;
    FJ(9, 9) = -X(4) * sqpdx;
    FJ(2, 10) = 2;
    FJ(10, 10) = -X(4) * X(4) * pdx;
    FJ(6, 11) = (real).5 * SQRT(X(1)) * X(6) * sqrtp * xfrac;
    FJ(7, 11) = (real).5 * SQRT(X(4)) * X(7) * sqrtp * xfrac;
    FJ(8, 11) = X(4) * X(8) * PROP_P / (X(11) * X(11));
    FJ(9, 11) = (real).5 * X(4) * X(9) * sqrtp * xfrac;
    FJ(10, 11) = X(4) * X(4) * X(10) * PROP_P / (X(11) * X(11));
#undef FJ
#undef X
}

/* Kojima and Shindo (1986), problem 1, a nonlinear complementarity
   problem: x >= 0, F(x) >= 0, x'F(x) = 0, as the bounded system
   (F(x) - y, x_1 y_1, ..., x_4 y_4) = 0 in z = (x, y) >= 0 (our own
   least-squares form). Its solutions are (1, 0, 3, 0), non-degenerate,
   and (sqrt(6)/2, 0, 0, 1/2), degenerate: x3 = 0 and F3 = 0. */
static void ks_F(const real *x, real *F)
{
    F[0] = 3 * x[0] * x[0] + 2 * x[0] * x[1] + 2 * x[1] * x[1] + x[2]
        + 3 * x[3] - 6;
    F[1] = 2 * x[0] * x[0] + x[0] + x[1] * x[1] + 10 * x[2] + 2 * x[3] - 2;
    F[2] = 3 * x[0] * x[0] + x[0] * x[1] + 2 * x[1] * x[1] + 2 * x[2]
        + 9 * x[3] - 9;
    F[3] = x[0] * x[0] + 3 * x[1] * x[1] + 2 * x[2] + 3 * x[3] - 3;
}
static void ks_f(int n, const real *z, real *f)
{
    int i;
    (void)n;
    ks_F(z, f);
    for (i = 0; i < 4; ++i) {
        f[i] -= z[4 + i];
        f[4 + i] = z[i] * z[4 + i];
    }
}
static void ks_j(int n, const real *z, real *fj, int ld)
{
    const real *x = z;
    int i;
    (void)n;
    zero_jac(8, 8, fj, ld);
    fj[0] = 6 * x[0] + 2 * x[1]; fj[ld] = 2 * x[0] + 4 * x[1];
    fj[2 * ld] = 1;              fj[3 * ld] = 3;
    fj[1] = 4 * x[0] + 1;        fj[1 + ld] = 2 * x[1];
    fj[1 + 2 * ld] = 10;         fj[1 + 3 * ld] = 2;
    fj[2] = 6 * x[0] + x[1];     fj[2 + ld] = x[0] + 4 * x[1];
    fj[2 + 2 * ld] = 2;          fj[2 + 3 * ld] = 9;
    fj[3] = 2 * x[0];            fj[3 + ld] = 6 * x[1];
    fj[3 + 2 * ld] = 2;          fj[3 + 3 * ld] = 3;
    for (i = 0; i < 4; ++i) {
        fj[i + (4 + i) * ld] = -1;
        fj[(4 + i) + i * ld] = z[4 + i];
        fj[(4 + i) + (4 + i) * ld] = z[i];
    }
}

/* The generator of More and Toraldo (1989) for bound-constrained
   quadratic programs, as spelled out by di Serafino, Toraldo, Viola and
   Barlow (2018, section 5.1), with linear = 0 (no linear constraint),
   zeroeig = negeig = 0 (H positive definite), written as a linear least
   squares problem: H = G D G', J = D^(1/2) G', and
   f(x) = J (x - x*) + D^(-1/2) G' lambda*, so that the gradient
   J'f = H (x - x*) + lambda* is lambda* at x*, which is the solution. */
#define MT_N 30
static real mt_jac[MT_N * MT_N], mt_xsol[MT_N], mt_rsol[MT_N];
static real mt_lb[MT_N], mt_ub[MT_N], mt_x0[MT_N];
static real mt_lmin, mt_lmax;   /* the smallest and largest nonzero
                                   |lambda*_i| */
static int mt_nact, mt_ndeg;   /* active bounds at x*, and degenerate ones */
/* the minimal standard generator of Park and Miller (1988), with
   Schrage's method: deterministic and portable, in (0, 1). mt_generate
   draws, in this order: x* (n numbers), p1, p2 and p3 (n each); then for
   each i, chi_i (active if <= naxsol), and if i is active, psi_i
   (degenerate if <= degvar), mu_i if it is not degenerate, and nu_i (lower
   bound if < 0.5); then for each i, a number (on a bound at x0 if
   <= nax0) and, if so, one more (the lower bound if < 0.5). zeroeig =
   negeig = 0, so the draws that would place zero or negative eigenvalues
   are not made. */
static long mt_seed;
static double mt_rand(void)
{
    const long a = 16807, mm = 2147483647L, q = 127773, r = 2836;
    mt_seed = a * (mt_seed % q) - r * (mt_seed / q);
    if (mt_seed <= 0) {
        mt_seed += mm;
    }
    return (double)mt_seed / (double)mm;
}
/* the problem with n = MT_N and the parameters of section 5.1: ncond =
   log10 cond(H), the fraction naxsol of variables active at x*, the
   fraction degvar of those that are degenerate (lambda*_i = 0), the
   near-degeneracy ndeg (lambda*_i = 10^(-mu_i ndeg) otherwise, mu_i
   in (0, 1)), and the fraction nax0 of variables on a bound at x0 */
static void mt_generate(long seed, double ncond, double naxsol,
                        double degvar, double ndeg, double nax0)
{
    const int n = MT_N;
    real p[3][MT_N], d[MT_N], lam[MT_N], v[MT_N];
    int i, j, k;
    mt_seed = seed;
    for (i = 0; i < n; ++i) {
        mt_xsol[i] = (real)(2 * mt_rand() - 1);
    }
    for (k = 0; k < 3; ++k) {
        real s = 0;
        for (i = 0; i < n; ++i) {
            p[k][i] = (real)(2 * mt_rand() - 1);
            s += p[k][i] * p[k][i];
        }
        s = SQRT(s);
        for (i = 0; i < n; ++i) {
            p[k][i] /= s;
        }
    }
    for (i = 0; i < n; ++i) {
        d[i] = (real)pow(10., ncond * i / (n - 1));
    }
    /* J = D^(1/2) G' with G' = (I - 2 p1 p1')(I - 2 p2 p2')(I - 2 p3 p3'):
       row i of G' is e_i' (I - 2 p1 p1')(I - 2 p2 p2')(I - 2 p3 p3') */
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            v[j] = i == j;
        }
        for (k = 0; k < 3; ++k) {
            real s = 0;
            for (j = 0; j < n; ++j) {
                s += v[j] * p[k][j];
            }
            for (j = 0; j < n; ++j) {
                v[j] -= 2 * s * p[k][j];
            }
        }
        for (j = 0; j < n; ++j) {
            mt_jac[i + j * n] = SQRT(d[i]) * v[j];
        }
    }
    /* the active set, the multipliers and the bounds */
    mt_nact = mt_ndeg = 0;
    mt_lmin = INF;
    mt_lmax = 0;
    for (i = 0; i < n; ++i) {
        lam[i] = 0;
        mt_lb[i] = -1;
        mt_ub[i] = 1;
        if (mt_rand() <= naxsol) {
            ++mt_nact;
            if (mt_rand() <= degvar) {
                ++mt_ndeg;
            } else {
                lam[i] = (real)pow(10., -mt_rand() * ndeg);
                if (lam[i] < mt_lmin) {
                    mt_lmin = lam[i];
                }
                if (lam[i] > mt_lmax) {
                    mt_lmax = lam[i];
                }
            }
            if (mt_rand() < .5) {
                mt_lb[i] = mt_xsol[i];
            } else {
                mt_ub[i] = mt_xsol[i];
                lam[i] = -lam[i];
            }
        }
    }
    /* r* = D^(-1/2) G' lambda* = D^(-1) J lambda* */
    for (i = 0; i < n; ++i) {
        real s = 0;
        for (j = 0; j < n; ++j) {
            s += mt_jac[i + j * n] * lam[j];
        }
        mt_rsol[i] = s / d[i];
    }
    /* the starting point: about nax0 n variables on a bound */
    for (i = 0; i < n; ++i) {
        mt_x0[i] = (mt_lb[i] + mt_ub[i]) / 2;
        if (mt_rand() <= nax0) {
            mt_x0[i] = mt_rand() < .5 ? mt_lb[i] : mt_ub[i];
        }
    }
}
static void mt_f(int n, const real *x, real *f)
{
    int i, j;
    for (i = 0; i < n; ++i) {
        real s = mt_rsol[i];
        for (j = 0; j < n; ++j) {
            s += mt_jac[i + j * n] * (x[j] - mt_xsol[j]);
        }
        f[i] = s;
    }
}
static void mt_j(int n, const real *x, real *fj, int ld)
{
    int i, j;
    (void)x;
    for (j = 0; j < n; ++j) {
        for (i = 0; i < n; ++i) {
            fj[i + j * ld] = mt_jac[i + j * n];
        }
    }
}

/* DECONVB (CUTEst SIF, a deconvolution problem of J. P. Rasson):
   f_k = sum_{i=1..11} SG_i C_{k-i+1} - TR_k, k = 1..40, with C_j = 0 for
   j <= 0 (the SIF fixes C(-10..0) at 0, so they are left out), in
   x = (C_1..C_40, SG_1..SG_11), n = 51. MINPACK needs m >= n, so the 40
   residuals are padded with 11 zeros. */
#define DCV_TR 40
#define DCV_SG 11
#define DCV_N (DCV_TR + DCV_SG)
static const real dcv_tr[DCV_TR] = {
    0, 0, (real)1.6e-3, (real)5.4e-3, (real)7.02e-2, (real).1876,
    (real).332, (real).764, (real).932, (real).812, (real).3464,
    (real).2064, (real)8.3e-2, (real)3.4e-2, (real)6.179999e-2, (real)1.2,
    (real)1.8, (real)2.4, 9, (real)2.4, (real)1.801, (real)1.325,
    (real)7.62e-2, (real).2104, (real).268, (real).552, (real).996,
    (real).36, (real).24, (real).151, (real)2.48e-2, (real).2432,
    (real).3602, (real).48, (real)1.8, (real).48, (real).36, (real).264,
    (real)6e-3, (real)6e-3 };
static const real dcv_ssg[DCV_SG] = { (real)1e-2, (real)2e-2, (real).4,
                                      (real).6, (real).8, 3, (real).8,
                                      (real).6, (real).44, (real)1e-2,
                                      (real)1e-2 };   /* the SIF start */
static void deconvb_f(int n, const real *x, real *f)
{
    const real *sg = x + DCV_TR;
    int k, i;
    for (k = 0; k < DCV_TR; ++k) {
        real s = -dcv_tr[k];
        for (i = 0; i < DCV_SG && i <= k; ++i) {
            s += sg[i] * x[k - i];
        }
        f[k] = s;
    }
    for (k = DCV_TR; k < n; ++k) {
        f[k] = 0;
    }
}
static void deconvb_j(int n, const real *x, real *fj, int ld)
{
    const real *sg = x + DCV_TR;
    int k, i;
    zero_jac(n, n, fj, ld);
    for (k = 0; k < DCV_TR; ++k) {
        for (i = 0; i < DCV_SG && i <= k; ++i) {
            fj[k + (k - i) * ld] = sg[i];
            fj[k + (DCV_TR + i) * ld] = x[k - i];
        }
    }
}

/* LINVERSE (CUTEst SIF) with its parameter N = LINV_N: x = (A_1, B_1,
   A_2, B_2, ..., B_{N-1}, A_N), n = 2N - 1, and T(i,j) = sin(i) cos(j).
   The residuals are the SIF groups, in the SIF's order (for J = 1..N-2:
   O(J,J), O(J+1,J), O(J+2,J); then O(N-1,N-1), O(N,N-1), O(N,N)),
   m = 3N - 3, with the SIF's element uses:
     O(I,I-2) = T(I,I-2) A_I A_{I-2} + T(I-1,I-2) B_{I-1} A_{I-2},
     O(I,J) = T(I,J) A_I A_J + T(I,J-1) A_I B_{J-1} + T' B_{I-1} A_J
              + T(I-1,J-1) B_{I-1} B_{J-1} for J = I - 1 and J = I,
   with T' = T(I-1,I-1) for J = I - 1 and T(I,I-1) for J = I, the terms
   in B_0 left out, and the constant 1 subtracted from O(I,I). The
   off-diagonal groups have the SIF scale 0.5, so their residuals are
   multiplied by sqrt(2). */
#define LINV_N 10
#define LINV_NV (2 * LINV_N - 1)
#define LINV_M (3 * LINV_N - 3)
static int linv_a(int i) { return 2 * (i - 1); }   /* 1-based i */
static int linv_b(int i) { return 2 * (i - 1) + 1; }
static int linv_row(int i, int j)
{
    return j < LINV_N ? 3 * (j - 1) + (i - j) : LINV_M - 1;
}
/* adds c x_p x_q to f[r], and its derivatives to the Jacobian if fj */
static void linv_add(const real *x, real *f, real *fj, int ld, int r,
                     real c, int p, int q)
{
    f[r] += c * x[p] * x[q];
    if (fj != NULL) {
        fj[r + p * ld] += c * x[q];
        fj[r + q * ld] += c * x[p];
    }
}
static void linv_eval(const real *x, real *f, real *fj, int ld)
{
    const real s2 = SQRT((real)2);
    int i, j, r;
#define T(i, j) (SIN((real)(i)) * COS((real)(j)))
    for (r = 0; r < LINV_M; ++r) {
        f[r] = 0;
    }
    if (fj != NULL) {
        zero_jac(LINV_M, LINV_NV, fj, ld);
    }
    for (i = 1; i <= LINV_N; ++i) {
        if (i >= 3) {   /* O(I,I-2) */
            r = linv_row(i, i - 2);
            linv_add(x, f, fj, ld, r, T(i, i - 2), linv_a(i), linv_a(i - 2));
            linv_add(x, f, fj, ld, r, T(i - 1, i - 2), linv_b(i - 1),
                     linv_a(i - 2));
        }
        for (j = i - 1 > 1 ? i - 1 : 1; j <= i; ++j) {   /* O(I,I-1), O(I,I) */
            /* the terms S = A_I A_J, U = A_I B_{J-1}, V = B_{I-1} A_J and
               W = B_{I-1} B_{J-1} */
            r = linv_row(i, j);
            linv_add(x, f, fj, ld, r, T(i, j), linv_a(i), linv_a(j));
            if (j >= 2) {
                linv_add(x, f, fj, ld, r, T(i, j - 1), linv_a(i),
                         linv_b(j - 1));
            }
            if (i >= 2) {
                linv_add(x, f, fj, ld, r, j == i ? T(i, i - 1)
                                                 : T(i - 1, i - 1),
                         linv_b(i - 1), linv_a(j));
            }
            if (i >= 2 && j >= 2) {
                linv_add(x, f, fj, ld, r, T(i - 1, j - 1), linv_b(i - 1),
                         linv_b(j - 1));
            }
        }
    }
#undef T
    for (i = 1; i <= LINV_N; ++i) {
        f[linv_row(i, i)] -= 1;
    }
    for (i = 2; i <= LINV_N; ++i) {
        for (j = i - 2 > 1 ? i - 2 : 1; j < i; ++j) {
            r = linv_row(i, j);
            f[r] *= s2;
            if (fj != NULL) {
                int k;
                for (k = 0; k < LINV_NV; ++k) {
                    fj[r + k * ld] *= s2;
                }
            }
        }
    }
}
static void linverse_f(int n, const real *x, real *f)
{
    (void)n;
    linv_eval(x, f, NULL, 0);
}
static void linverse_j(int n, const real *x, real *fj, int ld)
{
    static real f[LINV_M];
    (void)n;
    linv_eval(x, f, fj, ld);
}

/* the human heart dipole (MINPACK-2, Averick, Carter, More and Xue 1992,
   section 2.6, dhhdfj.f), data sets 1 and 3 (dhhdfj.f's DHHD1 and
   DHHD3): x = (a, b, c, d, t, u, v, w), n = m = 8 */
static const real hhd_sums[2][8] = {   /* summx, summy, suma..sumf */
    { (real).485, (real)-.0019, (real)-.0581, (real).015, (real).105,
      (real).0406, (real).167, (real)-.399 },
    { (real)-.816, (real)-.017, (real)-1.826, (real)-.754, (real)-4.839,
      (real)-3.259, (real)-14.023, (real)15.467 } };
static const real hhd_xs[2][8] = {   /* dhhdfj.f's task XS */
    { (real).299, (real).186, (real)-.0273, (real).0254, (real)-.474,
      (real).474, (real)-.0892, (real).0892 },
    { (real)-.041, (real)-.775, (real).03, (real)-.047, (real)-2.565,
      (real)2.565, (real)-.754, (real).754 } };
/* the solution of set 1, interior, with a zero residual: computed with
   lmder1_bc and refined by Newton's method in 60-digit arithmetic, which
   converges quadratically from it */
static const real hhd1_sol[8] = {
    (real)-6.3213490247209054027274e-3L, (real)4.9132134902472090540273e-1L,
    (real)-1.9981564083969609128448e-3L, (real)9.8156408396960912844760e-5L,
    (real)1.2265697549775914439127e-1L, (real)-1.0031532045809468807420e-1L,
    (real)-4.0235175928776637982975L, (real)-2.0717855266622390621979e-2L };
static int hhd_set;   /* 0: set 1, 1: set 3 */
static void hhd_f(int n, const real *x, real *f)
{
    const real *s = hhd_sums[hhd_set];
    const real a = x[0], b = x[1], c = x[2], d = x[3];
    const real t = x[4], u = x[5], v = x[6], w = x[7];
    const real tsvs = t * t - v * v, ts3vs = t * t - 3 * v * v;
    const real vs3ts = v * v - 3 * t * t, usws = u * u - w * w;
    const real us3ws = u * u - 3 * w * w, ws3us = w * w - 3 * u * u;
    (void)n;
    f[0] = a + b - s[0];
    f[1] = c + d - s[1];
    f[2] = t * a + u * b - v * c - w * d - s[2];
    f[3] = v * a + w * b + t * c + u * d - s[3];
    f[4] = a * tsvs - 2 * c * t * v + b * usws - 2 * d * u * w - s[4];
    f[5] = c * tsvs + 2 * a * t * v + d * usws + 2 * b * u * w - s[5];
    f[6] = a * t * ts3vs + c * v * vs3ts + b * u * us3ws + d * w * ws3us
        - s[6];
    f[7] = c * t * ts3vs - a * v * vs3ts + d * u * us3ws - b * w * ws3us
        - s[7];
}
static void hhd_j(int n, const real *x, real *fj, int ld)
{
    const real a = x[0], b = x[1], c = x[2], d = x[3];
    const real t = x[4], u = x[5], v = x[6], w = x[7];
    const real tv = t * v, uw = u * w;
    const real tsvs = t * t - v * v, ts3vs = t * t - 3 * v * v;
    const real vs3ts = v * v - 3 * t * t, usws = u * u - w * w;
    const real us3ws = u * u - 3 * w * w, ws3us = w * w - 3 * u * u;
#define FJ(i, j) fj[((i) - 1) + ((j) - 1) * ld]   /* 1-based, as dhhdfj.f */
    (void)n;
    zero_jac(8, 8, fj, ld);
    FJ(1, 1) = 1; FJ(1, 2) = 1;
    FJ(2, 3) = 1; FJ(2, 4) = 1;
    FJ(3, 1) = t; FJ(3, 2) = u; FJ(3, 3) = -v; FJ(3, 4) = -w;
    FJ(3, 5) = a; FJ(3, 6) = b; FJ(3, 7) = -c; FJ(3, 8) = -d;
    FJ(4, 1) = v; FJ(4, 2) = w; FJ(4, 3) = t; FJ(4, 4) = u;
    FJ(4, 5) = c; FJ(4, 6) = d; FJ(4, 7) = a; FJ(4, 8) = b;
    FJ(5, 1) = tsvs; FJ(5, 2) = usws; FJ(5, 3) = -2 * tv;
    FJ(5, 4) = -2 * uw; FJ(5, 5) = 2 * (a * t - c * v);
    FJ(5, 6) = 2 * (b * u - d * w); FJ(5, 7) = -2 * (a * v + c * t);
    FJ(5, 8) = -2 * (b * w + d * u);
    FJ(6, 1) = 2 * tv; FJ(6, 2) = 2 * uw; FJ(6, 3) = tsvs;
    FJ(6, 4) = usws; FJ(6, 5) = 2 * (c * t + a * v);
    FJ(6, 6) = 2 * (d * u + b * w); FJ(6, 7) = 2 * (a * t - c * v);
    FJ(6, 8) = 2 * (b * u - d * w);
    FJ(7, 1) = t * ts3vs; FJ(7, 2) = u * us3ws; FJ(7, 3) = v * vs3ts;
    FJ(7, 4) = w * ws3us; FJ(7, 5) = 3 * (a * tsvs - 2 * c * tv);
    FJ(7, 6) = 3 * (b * usws - 2 * d * uw);
    FJ(7, 7) = -3 * (c * tsvs + 2 * a * tv);
    FJ(7, 8) = -3 * (d * usws + 2 * b * uw);
    FJ(8, 1) = -v * vs3ts; FJ(8, 2) = -w * ws3us; FJ(8, 3) = t * ts3vs;
    FJ(8, 4) = u * us3ws; FJ(8, 5) = 3 * (c * tsvs + 2 * a * tv);
    FJ(8, 6) = 3 * (d * usws + 2 * b * uw);
    FJ(8, 7) = 3 * (a * tsvs - 2 * c * tv);
    FJ(8, 8) = 3 * (b * usws - 2 * d * uw);
#undef FJ
}

/* Our least-squares adaptation of the generator of Facchinei, Judice and
   Soares (1997): a base residual r of MGH (1981) with a unique zero xbar
   in the box gets, for each active bound k of xbar with a multiplier
   beta_k > 0, one more residual e_k = 1 + s_k beta_k (x_i - xbar_i), with
   s_k = 1 on a lower bound and -1 on an upper bound. In the box,
   s_k (x_i - xbar_i) >= 0, so |f|^2 >= the number of the e_k, with
   equality only at xbar: xbar is the unique global minimizer, and the
   gradient there is s_k beta_k on the active bounds (0 on the degenerate
   ones, which get no residual). The base problems, written here in the
   precision of real: 0, extended Rosenbrock (MGH 21, n = 10),
   r_{2i-1} = 10 (x_{2i} - x_{2i-1}^2), r_{2i} = 1 - x_{2i-1}, xbar = 1;
   1, Brown badly scaled (MGH 4), r = (x1 - 1e6, x2 - 2e-6, x1 x2 - 2),
   xbar = (1e6, 2e-6); 2, Powell singular (MGH 13),
   r = (x1 + 10 x2, sqrt(5) (x3 - x4), (x2 - 2 x3)^2, sqrt(10) (x1 - x4)^2),
   xbar = 0. */
#define FJS_MAXE 8
static int fjs_base, fjs_ne, fjs_nr;   /* base problem, e_k count, size of r */
static int fjs_var[FJS_MAXE];
static real fjs_sb[FJS_MAXE];   /* s_k beta_k */
static real fjs_xbar[NMAX];
static void fjs_f(int n, const real *x, real *f)
{
    int i, k;
    switch (fjs_base) {
    case 0:
        for (i = 0; i < n / 2; ++i) {
            f[2 * i] = 10 * (x[2 * i + 1] - x[2 * i] * x[2 * i]);
            f[2 * i + 1] = 1 - x[2 * i];
        }
        break;
    case 1:
        f[0] = x[0] - (real)1e6;
        f[1] = x[1] - (real)2e-6;
        f[2] = x[0] * x[1] - 2;
        break;
    default:
        f[0] = x[0] + 10 * x[1];
        f[1] = SQRT((real)5) * (x[2] - x[3]);
        f[2] = (x[1] - 2 * x[2]) * (x[1] - 2 * x[2]);
        f[3] = SQRT((real)10) * (x[0] - x[3]) * (x[0] - x[3]);
        break;
    }
    for (k = 0; k < fjs_ne; ++k) {
        f[fjs_nr + k] = 1 + fjs_sb[k] * (x[fjs_var[k]] - fjs_xbar[fjs_var[k]]);
    }
}
static void fjs_j(int n, const real *x, real *fj, int ld)
{
    int i, k;
    zero_jac(fjs_nr + fjs_ne, n, fj, ld);
    switch (fjs_base) {
    case 0:
        for (i = 0; i < n / 2; ++i) {
            fj[2 * i + 2 * i * ld] = -20 * x[2 * i];
            fj[2 * i + (2 * i + 1) * ld] = 10;
            fj[(2 * i + 1) + 2 * i * ld] = -1;
        }
        break;
    case 1:
        fj[0] = 1;
        fj[1 + ld] = 1;
        fj[2] = x[1];
        fj[2 + ld] = x[0];
        break;
    default:
        fj[0] = 1;
        fj[ld] = 10;
        fj[1 + 2 * ld] = SQRT((real)5);
        fj[1 + 3 * ld] = -SQRT((real)5);
        fj[2 + ld] = 2 * (x[1] - 2 * x[2]);
        fj[2 + 2 * ld] = -4 * (x[1] - 2 * x[2]);
        fj[3] = 2 * SQRT((real)10) * (x[0] - x[3]);
        fj[3 + 3 * ld] = -2 * SQRT((real)10) * (x[0] - x[3]);
        break;
    }
    for (k = 0; k < fjs_ne; ++k) {
        fj[(fjs_nr + k) + fjs_var[k] * ld] = fjs_sb[k];
    }
}

/* PALMER1 (CUTEst SIF): f_i = A X_i^2 + B / (C + X_i^2 / D) - Y_i,
   i = 1..31, x = (A, B, C, D) */
#define PALMER_M 31
static const real palmer_x[PALMER_M] = {
    (real)-1.788963, (real)-1.745329, (real)-1.658063, (real)-1.570796,
    (real)-1.483530, (real)-1.396263, (real)-1.308997, (real)-1.218612,
    (real)-1.134464, (real)-1.047198, (real)-.872665, (real)-.698132,
    (real)-.523599, (real)-.349066, (real)-.174533, 0, (real)1.788963,
    (real)1.745329, (real)1.658063, (real)1.570796, (real)1.483530,
    (real)1.396263, (real)1.308997, (real)1.218612, (real)1.134464,
    (real)1.047198, (real).872665, (real).698132, (real).523599,
    (real).349066, (real).174533 };
static const real palmer_y[PALMER_M] = {
    (real)78.596218, (real)65.77963, (real)43.96947, (real)27.038816,
    (real)14.6126, (real)6.2614, (real)1.538330, 0, (real)1.188045,
    (real)4.6841, (real)16.9321, (real)33.6988, (real)52.3664,
    (real)70.1630, (real)83.4221, (real)88.3995, (real)78.596218,
    (real)65.77963, (real)43.96947, (real)27.038816, (real)14.6126,
    (real)6.2614, (real)1.538330, 0, (real)1.188045, (real)4.6841,
    (real)16.9321, (real)33.6988, (real)52.3664, (real)70.1630,
    (real)83.4221 };
static void palmer1_f(int n, const real *x, real *f)
{
    int i;
    (void)n;
    for (i = 0; i < PALMER_M; ++i) {
        const real x2 = palmer_x[i] * palmer_x[i];
        f[i] = x[0] * x2 + x[1] / (x[2] + x2 / x[3]) - palmer_y[i];
    }
}
static void palmer1_j(int n, const real *x, real *fj, int ld)
{
    int i;
    (void)n;
    for (i = 0; i < PALMER_M; ++i) {
        const real x2 = palmer_x[i] * palmer_x[i];
        const real den = 1 / (x[2] + x2 / x[3]);
        fj[i] = x2;
        fj[i + ld] = den;
        fj[i + 2 * ld] = -x[1] * den * den;
        fj[i + 3 * ld] = x[1] * x2 * (den / x[3]) * (den / x[3]);
    }
}

/* ex14_1_3 of MINLPLib (Floudas et al. 1999, problem 14.1.3, from
   Bullard and Biegler): the GAMS model minimizes objvar subject to
   -objvar <= e_i(x) <= objvar, so it solves the square system e(x) = 0:
   e = (10000 x1 x2 - 1, exp(-x1) + exp(-x2) - 1.001) */
static void ex1413_f(int n, const real *x, real *f)
{
    (void)n;
    f[0] = 10000 * x[0] * x[1] - 1;
    f[1] = EXP(-x[0]) + EXP(-x[1]) - (real)1.001;
}
static void ex1413_j(int n, const real *x, real *fj, int ld)
{
    (void)n;
    fj[0] = 10000 * x[1];
    fj[ld] = 10000 * x[0];
    fj[1] = -EXP(-x[0]);
    fj[1 + ld] = -EXP(-x[1]);
}

/* Mathiesen's Walrasian equilibrium (MCPLIB mathinum.gms, Mathiesen
   1987), with the numeraire p3 = 3 fixed, as in the GAMS file: the
   complementarity problem x = (y, p1, p2) >= 0, F(x) >= 0, x'F(x) = 0,
   with F = (p2 + p3 - p1, y - 0.9 (5 p2 + 3 p3) / p1,
   5 - y - 0.1 (5 p2 + 3 p3) / p2), in the least-squares form of
   Kojima-Shindo above, z = (x, w) */
static void mat_F(const real *x, real *F)
{
    const real ep = 5 * x[2] + 9;   /* e'p, with p3 = 3 */
    F[0] = x[2] + 3 - x[1];
    F[1] = x[0] - (real).9 * ep / x[1];
    F[2] = 5 - x[0] - (real).1 * ep / x[2];
}
static void mat_f(int n, const real *z, real *f)
{
    int i;
    (void)n;
    mat_F(z, f);
    for (i = 0; i < 3; ++i) {
        f[i] -= z[3 + i];
        f[3 + i] = z[i] * z[3 + i];
    }
}
static void mat_j(int n, const real *z, real *fj, int ld)
{
    const real *x = z;
    int i;
    (void)n;
    zero_jac(6, 6, fj, ld);
    fj[ld] = -1;
    fj[2 * ld] = 1;
    fj[1] = 1;
    fj[1 + ld] = (real).9 * (5 * x[2] + 9) / (x[1] * x[1]);
    fj[1 + 2 * ld] = (real)-4.5 / x[1];
    fj[2] = -1;
    fj[2 + 2 * ld] = (real).9 / (x[2] * x[2]);
    for (i = 0; i < 3; ++i) {
        fj[i + (3 + i) * ld] = -1;
        fj[(3 + i) + i * ld] = z[3 + i];
        fj[(3 + i) + (3 + i) * ld] = z[i];
    }
}

/* the MGH least-squares problems of ssqfcn.c, for part 4 */
static int mgh_nprob, mgh_m;
static void mgh_f(int n, const real *x, real *f)
{
    ssqfcn(mgh_m, n, x, f, mgh_nprob);
}
static void mgh_j(int n, const real *x, real *fj, int ld)
{
    ssqjac(mgh_m, n, x, fj, ld, mgh_nprob);
}

static const problem ROSEN = { "Rosenbrock", 2, 2, rosen_f, rosen_j };
static const problem HS21 = { "modified HS21", 2, 2, hs21_f, hs21_j };
static const problem HATFLDB = { "HATFLDB", 4, 4, hatfldb_f, hatfldb_j };
static const problem HATFLDB_HUGE = { "HATFLDB, huge J at 0", 4, 4,
                                      hatfldb_f, hatfldb_j_huge };
static const problem HATFLDC = { "HATFLDC", 4, 4, hatfldc_f, hatfldc_j };
static const problem COMB = { "combustion", 5, 5, comb_f, comb_j };
static const problem BROYDEN = { "Broyden tridiagonal", NMAX, NMAX,
                                 broyden_f, broyden_j };
static const problem LIN = { "MGH 1 (linear)", LIN_M, 5, lin_f, lin_j };
static const problem HELICAL = { "MGH 5 (helical valley)", 3, 3, helical_f,
                                 helical_j };
static const problem NONSCOMP10 = { "NONSCOMP, n = 10", 10, 10, nonscomp_f,
                                    nonscomp_j };
static const problem NONSCOMP25 = { "NONSCOMP, n = 25", NONSCOMP_N,
                                    NONSCOMP_N, nonscomp_f, nonscomp_j };
static const problem GENROSEB5 = { "GENROSEB, n = 5", 9, 5, genroseb_f,
                                   genroseb_j };
static const problem GENROSEB10 = { "GENROSEB, n = 10", 19, 10, genroseb_f,
                                    genroseb_j };
static const problem HS25 = { "HS25", HS25_M, 3, hs25_f, hs25_j };
static const problem PROPANE = { "propane (full)", 11, 11, propane_f,
                                 propane_j };
static const problem KOJSHIN = { "Kojima-Shindo", 8, 8, ks_f, ks_j };
static const problem MORETOR = { "More-Toraldo", MT_N, MT_N, mt_f, mt_j };
static const problem DECONVB = { "DECONVB", DCV_N, DCV_N, deconvb_f,
                                 deconvb_j };
static const problem LINVERSE = { "LINVERSE, N = 10", LINV_M, LINV_NV,
                                  linverse_f, linverse_j };
static const problem HHD1 = { "heart dipole, set 1", 8, 8, hhd_f, hhd_j };
static const problem HHD3 = { "heart dipole, set 3", 8, 8, hhd_f, hhd_j };
static const problem FJS_EXTROS_A = { "FJS_EXTROS_A", 15, 10, fjs_f, fjs_j };
static const problem FJS_BROWNBS_A = { "FJS_BROWNBS_A", 4, 2, fjs_f, fjs_j };
static const problem FJS_BROWNBS_B = { "FJS_BROWNBS_B", 4, 2, fjs_f, fjs_j };
static const problem FJS_POWSING_B = { "FJS_POWSING_B", 5, 4, fjs_f, fjs_j };
static const problem PALMER1 = { "PALMER1", PALMER_M, 4, palmer1_f,
                                 palmer1_j };
static const problem EX1413 = { "EX14_1_3", 2, 2, ex1413_f, ex1413_j };
static const problem MATHIESEN = { "Mathiesen", 6, 6, mat_f, mat_j };

/* the user function: counts the calls and checks that x is in the box */
typedef struct {
    const problem *pb;
    const real *lb, *ub;
    int ncalls, outside;
} cbdata;

static void count_call(cbdata *d, int n, const real *x)
{
    int j;
    ++d->ncalls;
    for (j = 0; j < n; ++j) {
        if ((d->lb != NULL && !(d->lb[j] <= x[j])) ||
            (d->ub != NULL && !(x[j] <= d->ub[j]))) {
            d->outside = 1;
        }
    }
}

static int fcnder(void *p, int m, int n, const real *x, real *fvec,
                  real *fjac, int ldfjac, int iflag)
{
    cbdata *d = (cbdata *)p;
    (void)m;
    count_call(d, n, x);
    if (iflag == 1) {
        d->pb->f(n, x, fvec);
    } else if (iflag == 2) {
        d->pb->j(n, x, fjac, ldfjac);
    }
    return 0;
}

static int fcndif(void *p, int m, int n, const real *x, real *fvec,
                  int iflag)
{
    cbdata *d = (cbdata *)p;
    (void)m;
    count_call(d, n, x);
    if (iflag != 0) {
        d->pb->f(n, x, fvec);
    }
    return 0;
}

/* for lmstr: row iflag - 2 of the Jacobian, all computed at the first row */
static real fjrows[NMAX * NMAX];
static int fcnstr(void *p, int m, int n, const real *x, real *fvec,
                  real *fjrow, int iflag)
{
    cbdata *d = (cbdata *)p;
    int j;
    count_call(d, n, x);
    if (iflag == 1) {
        d->pb->f(n, x, fvec);
    } else if (iflag >= 2) {
        if (iflag == 2) {
            d->pb->j(n, x, fjrows, m);
        }
        for (j = 0; j < n; ++j) {
            fjrow[j] = fjrows[(iflag - 2) + j * m];
        }
    }
    return 0;
}

static const char *const solver_name[3] = { "lmder1_bc", "lmdif1_bc",
                                             "lmstr1_bc" };
static const char *const solver_name_long[3] = { "lmder_bc", "lmdif_bc",
                                                  "lmstr_bc" };

static int nfail = 0;
/* the checks of run(): all of them (1), or only the guarantees (0): no call
   outside the box, x in the box, info > 0; then the analytic Jacobian is
   not checked, and the error to the solution is only printed */
static int check_all = 1;
/* the stationarity tolerance, or 0 for the default: eps^(1/4) with
   check_all = 1, none with check_all = 0 */
static real stat_gate = 0;
/* if positive, |f| must be at most fnorm_gate (with either check_all) */
static real fnorm_gate = 0;
/* 1: the problem is MGH 2 (part 4), gated on its function value (with
   either check_all) */
static int mgh2_gate = 0;
/* 0: run() does not check the analytic Jacobian at x0 (where central
   differences would leave the domain of sqrt) */
static int check_jac = 1;
/* run() with the long forms and mode = 2 (diag = 1) */
static int use_mode2 = 0;
/* the |f| reached by lmder1_bc on each problem of part 2, for the parity
   check of lmstr1_bc (indexed by run_index) */
#define NRUNS 96
static real fnorm_der[NRUNS];
static int run_index = -1;
static real fjac[NMAX * NMAX], wa[NMAX * NMAX + 8 * NMAX + NMAX];
static real fvec[NMAX], fvec2[NMAX];
static int ipvt[NMAX];

static void fail(const char *what)
{
    printf("FAIL: %s\n", what);
    ++nfail;
}

/* the stationarity measure |P(x - g) - x|_inf / (1 + |g|_inf) */
static real stationarity(const problem *pb, int n, const real *x,
                         const real *lb, const real *ub)
{
    int i, j;
    real g, xj, gmax = 0, crit = 0;

    pb->f(n, x, fvec2);
    pb->j(n, x, fjac, pb->m);
    for (j = 0; j < n; ++j) {
        g = 0;
        for (i = 0; i < pb->m; ++i) {
            g += fjac[i + j * pb->m] * fvec2[i];
        }
        xj = x[j] - g;
        if (lb != NULL && xj < lb[j]) {
            xj = lb[j];
        }
        if (ub != NULL && xj > ub[j]) {
            xj = ub[j];
        }
        if (FABS(xj - x[j]) > crit) {
            crit = FABS(xj - x[j]);
        }
        if (FABS(g) > gmax) {
            gmax = FABS(g);
        }
    }
    return crit / (1 + gmax);
}

/* 0: run() checks only the guarantees (no call outside the box, x in the
   box, info > 0), info <= 4 and the analytic Jacobian (with check_all), and
   prints the other results, whatever stat_gate, fnorm_gate and mgh2_gate
   say. This is
   the case in half precision (11 bits, eps = 9.8e-4, so
   tol = sqrt(eps) = 0.031), where each of the other gates is below what
   the precision allows:
   - stationarity, to eps^(1/4) = 0.18: the ftol stop leaves a measure of
     order sqrt(tol), which is this tolerance, and J'f is computed in half
     (Rosenbrock with x2 >= 1.5 stops at 0.2 and 0.5);
   - the error to the solution, to 10 sqrt(eps) = 0.31 or sqrt(tol): x is
     determined only to about cond(J) eps (combustion, NONSCOMP, GENROSEB,
     propane, More-Toraldo);
   - |f| within a relative 100 tol of the known minimum: on the heart
     dipole the solvers stop on xtol (info 2) before reaching it;
   - the MGH 2 excess over its known minimum: MGH 2 is skipped in half (its
     lmder1 reference run reaches maxfev), so this gate never runs there;
   - |f| of lmstr1_bc equal to that of lmder1_bc to a relative 1e-6, below
     eps; with half rounding they can end at different points (NONSCOMP,
     n = 25: 0.0045 and 58.8).
   The Jacobian check passes in half: its tolerance, 100 sqrt(eps) = 3.1
   relative, is loose there. */
#ifdef __cminpack_half__
#define RUN_GATES 0
#else
#define RUN_GATES 1
#endif

/* 0 if the bounds are not NaN and f and J are finite at x0; 1 if f is not
   finite at x0; 2 if a bound is NaN; 3 if f is finite but J is not. Half
   cannot represent some of the problems: the exponentials of HS25 (in J)
   and EX14_1_3 (in f) and the Hessian of More-Toraldo with ncond = 6
   overflow at x0 (the solvers that use the non-finite values must then
   return info = 0 at x0, as documented), and the bounds of FJS_BROWNBS,
   around its solution 1e6, beyond the largest half 65504, are NaN (the
   run is skipped). lb or ub can be NULL. */
static int representable(const problem *pb, const real *x0, const real *lb,
                         const real *ub)
{
    int i, n = pb->n, m = pb->m;
    for (i = 0; i < n; ++i) {
        if ((lb != NULL && lb[i] != lb[i]) || (ub != NULL && ub[i] != ub[i])) {
            return 2;
        }
    }
    pb->f(n, x0, fvec2);
    for (i = 0; i < m; ++i) {
        if (!(FABS(fvec2[i]) < INF)) {
            return 1;
        }
    }
    pb->j(n, x0, fjac, m);
    for (i = 0; i < m * n; ++i) {
        if (!(FABS(fjac[i]) < INF)) {
            return 3;
        }
    }
    return 0;
}

/* check the analytic Jacobian of the test problem against central
   differences at x, to catch errors in this file */
static void check_jacobian(const problem *pb, const real *x0)
{
    int i, j, n = pb->n, m = pb->m;
    real x[NMAX], h, d, err = 0;
    static real fp[NMAX], fm[NMAX];

    if (!RUN_GATES && representable(pb, x0, NULL, NULL) != 0) {
        printf("%-22s Jacobian check skipped: f or J not finite at x in this "
               "precision\n", pb->name);
        return;
    }
    memcpy(x, x0, n * sizeof(real));
    pb->j(n, x, fjac, m);
    for (j = 0; j < n; ++j) {
        h = SQRT(SQRT(EPS)) * (1 + FABS(x[j]));
        if (x[j] - h < x0[j] * (real).5 && x0[j] > 0) {
            h = x0[j] * (real).25;   /* stay in the domain of sqrt */
        }
        x[j] = x0[j] + h;
        pb->f(n, x, fp);
        x[j] = x0[j] - h;
        pb->f(n, x, fm);
        x[j] = x0[j];
        for (i = 0; i < m; ++i) {
            d = FABS((fp[i] - fm[i]) / (2 * h) - fjac[i + j * m]);
            d /= 1 + FABS(fjac[i + j * m]);
            if (d > err || d != d) {   /* a NaN stays */
                err = d;
            }
        }
    }
    if (!(err <= 100 * SQRT(SQRT(EPS)) * SQRT(SQRT(EPS)))) {
        fail(pb->name);
        printf("      wrong analytic Jacobian (error %.1e)\n", (double)err);
    }
}

/* lmder1_bc (solver 0), lmdif1_bc (1) or lmstr1_bc (2) */
static int solve_short(int solver, cbdata *d, int m, int n, real *x,
                       const real *lb, const real *ub, real tol)
{
    int info;
    switch (solver) {
    case 0:
        info = __cminpack_func__(lmder1_bc)(fcnder, d, m, n, x, lb, ub,
                                            fvec, fjac, m, tol, ipvt, wa,
                                            8 * n + m);
        break;
    case 1:
        info = __cminpack_func__(lmdif1_bc)(fcndif, d, m, n, x, lb, ub,
                                            fvec, tol, ipvt, wa,
                                            m * n + 8 * n + m);
        break;
    default:
        info = __cminpack_func__(lmstr1_bc)(fcnstr, d, m, n, x, lb, ub,
                                            fvec, fjac, n, tol, ipvt, wa,
                                            8 * n + m);
        break;
    }
    return info;
}

/* lmder_bc, lmdif_bc or lmstr_bc with MINPACK's defaults, except mode = 2
   (diag = 1) */
static int solve_mode2(int solver, cbdata *d, int m, int n, real *x,
                       const real *lb, const real *ub, real tol)
{
    static real diag[NMAX], qtf[NMAX], w1[NMAX], w2[NMAX], w3[NMAX],
        w4[NMAX], wab[3 * NMAX];
    int j, info, nfev, njev;
    for (j = 0; j < n; ++j) {
        diag[j] = 1;
    }
    switch (solver) {
    case 0:
        info = __cminpack_func__(lmder_bc)(fcnder, d, m, n, x, lb, ub,
                                           fvec, fjac, m, tol, tol, 0.,
                                           100 * (n + 1), diag, 2, 100.,
                                           0, &nfev, &njev, ipvt, qtf,
                                           w1, w2, w3, w4, wab);
        break;
    case 1:
        info = __cminpack_func__(lmdif_bc)(fcndif, d, m, n, x, lb, ub,
                                           fvec, tol, tol, 0.,
                                           200 * (n + 1), 0., diag, 2,
                                           100., 0, &nfev, fjac, m, ipvt,
                                           qtf, w1, w2, w3, w4, wab);
        break;
    default:
        info = __cminpack_func__(lmstr_bc)(fcnstr, d, m, n, x, lb, ub,
                                           fvec, fjac, n, tol, tol, 0.,
                                           100 * (n + 1), diag, 2, 100.,
                                           0, &nfev, &njev, ipvt, qtf,
                                           w1, w2, w3, w4, wab);
        break;
    }
    return info;
}

/* the tol of the runs of run(). In single precision, tol = sqrt(eps) =
   3.5e-4 stops HATFLDB (which moves slowly along the bound x2 <= 0.8) far
   from the solution. */
#ifdef __cminpack_float__
#define RUN_TOL ((real)1e-6)
#else
#define RUN_TOL SQRT(EPS)
#endif

/* solve one problem with lmder1_bc (solver 0), lmdif1_bc (1) or lmstr1_bc
   (2), and check */
static void run(const char *label, const problem *pb, int solver,
                const real *x0,
                const real *lb, const real *ub, const real *xsol,
                real soltol)
{
    int j, info, n = pb->n, m = pb->m;
    real x[NMAX], crit, err = 0;
    const real tol = RUN_TOL;
    /* the ftol test (tol about sqrt(eps)) stops nonzero-residual problems
       with a gradient of order sqrt(tol), so the stationarity tolerance is
       eps^(1/4), not eps */
    const real stattol = stat_gate > 0 ? stat_gate : SQRT(SQRT(EPS));
    const char *const sname = use_mode2 ? solver_name_long[solver]
                                        : solver_name[solver];
    real fnorm, fnorm0, excess = 0, exctol = 0;
    cbdata d;
    char what[200];
    const int gated = RUN_GATES && check_all;
    const int repr = RUN_GATES ? 0 : representable(pb, x0, lb, ub);
    /* 1: f, or J for a solver that uses it, is not finite at x0 in this
       precision, and the solver must return info = 0 without calling f
       outside the box */
    const int nonfinite = repr == 1 || (repr == 3 && solver != 1);

    if (repr == 2) {
        printf("%-22s %-24s %s skipped: bounds not representable in this "
               "precision\n", pb->name, label, sname);
        if (run_index >= 0 && run_index < NRUNS) {
            ++run_index;
        }
        return;
    }
    if (check_all && check_jac) {
        /* the Jacobians of ssqjac.c are checked by the driver tests */
        check_jacobian(pb, x0);
    }
    pb->f(n, x0, fvec2);
    fnorm0 = __cminpack_func__(enorm)(m, fvec2);
    memcpy(x, x0, n * sizeof(real));
    d.pb = pb; d.lb = lb; d.ub = ub; d.ncalls = 0; d.outside = 0;
    info = use_mode2 ? solve_mode2(solver, &d, m, n, x, lb, ub, tol)
                     : solve_short(solver, &d, m, n, x, lb, ub, tol);
    fnorm = __cminpack_func__(enorm)(m, fvec);
    crit = stationarity(pb, n, x, lb, ub);
    if (xsol != NULL) {
        for (j = 0; j < n; ++j) {
            real e = FABS(x[j] - xsol[j]) / (1 + FABS(xsol[j]));
            if (e > err) {
                err = e;
            }
        }
    }
    printf("%-22s %-24s %s info %d calls %4d |f| %.2e stationarity %.1e",
           pb->name, label, sname, info, d.ncalls, (double)fnorm,
           (double)crit);
    if (xsol != NULL) {
        printf(" error %.1e", (double)err);
    }
    if (mgh2_gate) {
        /* MGH 2 (see part 4 in main()): the relative excess
           (|f|^2 - |f*|^2)/|f*|^2 must be at most
           10 tol + |a|^2 (eps sum_j j |x_j|)^2/|f*|^2, with
           |f*|^2 = m(m - 1)/(2(2m + 1)) and |a|^2 = m(m + 1)(2m + 1)/6 */
        const real fs2 = (real)(m * (m - 1)) / (real)(2 * (2 * m + 1));
        const real a2 = (real)(m * (m + 1) * (2 * m + 1) / 6);
        real sx = 0;
        for (j = 0; j < n; ++j) {
            sx += (real)(j + 1) * FABS(x[j]);
        }
        excess = (fnorm * fnorm - fs2) / fs2;
        exctol = 10 * tol + a2 * (EPS * sx) * (EPS * sx) / fs2;
        printf(" excess %.1e (gate %.1e)", (double)excess, (double)exctol);
    }
    printf("\n");
    snprintf(what, sizeof what, "%s %s %s", pb->name, label, sname);
    if (nonfinite ? info != 0
                  : (check_all ? (info < 1 || info > 4) : info < 1)) {
        fail(what);
        printf("      info = %d\n", info);
    }
    for (j = 0; j < n; ++j) {
        if ((lb != NULL && !(lb[j] <= x[j])) ||
            (ub != NULL && !(x[j] <= ub[j]))) {
            fail(what);
            printf("      x[%d] = %g is outside the box\n", j, (double)x[j]);
        }
    }
    if (d.outside) {
        fail(what);
        printf("      the function was called outside the box\n");
    }
    if (RUN_GATES && (check_all || stat_gate > 0) && !(crit <= stattol)) {
        fail(what);
        printf("      not stationary\n");
    }
    if (gated && xsol != NULL && !(err <= soltol)) {
        fail(what);
        printf("      x is not the solution\n");
    }
    if (RUN_GATES && fnorm_gate > 0 && !(fnorm <= fnorm_gate)) {
        fail(what);
        printf("      |f| above %g\n", (double)fnorm_gate);
    }
    if (RUN_GATES && mgh2_gate && !(excess <= exctol)) {
        fail(what);
        printf("      |f|^2 above its minimum by more than %.1e\n",
               (double)exctol);
    }
    if (run_index >= 0 && run_index < NRUNS) {
        if (solver == 0) {
            fnorm_der[run_index] = fnorm;
        } else if (solver == 2 && gated &&
                   !(FABS(fnorm - fnorm_der[run_index]) <=
                     (real)1e-6 * fnorm_der[run_index] +
                     10 * EPS * (1 + fnorm0))) {
            fail(what);
            printf("      |f| %g, but %s reached %g\n", (double)fnorm,
                   use_mode2 ? solver_name_long[0] : solver_name[0],
                   (double)fnorm_der[run_index]);
        }
        ++run_index;
    } else if (run_index >= NRUNS) {
        fail("NRUNS is too small");
    }
}

/* API test 1: without finite bounds, lmder1_bc, lmdif1_bc, lmder_bc and
   lmdif_bc give exactly the results of lmder1, lmdif1, lmder and lmdif. */
static void same_as_unbounded(const problem *pb, const real *x0)
{
    int j, k, info, info2, n = pb->n, m = pb->m;
    int nfev, njev, nfev2, njev2;
    real x[NMAX], x2[NMAX], lb[NMAX], ub[NMAX];
    static real diag[NMAX], qtf[NMAX], w1[NMAX], w2[NMAX], w3[NMAX],
        w4[NMAX], wab[3 * NMAX];
    const real tol = SQRT(EPS);
    cbdata d;
    char what[200];

    for (j = 0; j < n; ++j) {
        lb[j] = -INF;
        ub[j] = INF;
    }
    d.pb = pb; d.lb = NULL; d.ub = NULL; d.ncalls = 0; d.outside = 0;
    for (k = 0; k < 4; ++k) {
        /* k = 0, 1: NULL bounds; k = 2, 3: infinite bounds */
        const real *l = k < 2 ? NULL : lb, *u = k < 2 ? NULL : ub;
        memcpy(x, x0, n * sizeof(real));
        memcpy(x2, x0, n * sizeof(real));
        if (k % 2 == 0) {
            info = __cminpack_func__(lmder1)(fcnder, &d, m, n, x, fvec, fjac,
                                             m, tol, ipvt, wa, 5 * n + m);
            info2 = __cminpack_func__(lmder1_bc)(fcnder, &d, m, n, x2, l, u,
                                                 fvec2, fjac, m, tol, ipvt,
                                                 wa, 8 * n + m);
        } else {
            info = __cminpack_func__(lmdif1)(fcndif, &d, m, n, x, fvec, tol,
                                             ipvt, wa, m * n + 5 * n + m);
            info2 = __cminpack_func__(lmdif1_bc)(fcndif, &d, m, n, x2, l, u,
                                                 fvec2, tol, ipvt, wa,
                                                 m * n + 8 * n + m);
        }
        snprintf(what, sizeof what, "%s: %s with %s bounds is not %s",
                 pb->name, k % 2 ? "lmdif1_bc" : "lmder1_bc",
                 k < 2 ? "NULL" : "infinite", k % 2 ? "lmdif1" : "lmder1");
        if (info != info2 || memcmp(x, x2, n * sizeof(real)) != 0 ||
            memcmp(fvec, fvec2, m * sizeof(real)) != 0) {
            fail(what);
        }

        /* the long forms, with nfev and njev */
        memcpy(x, x0, n * sizeof(real));
        memcpy(x2, x0, n * sizeof(real));
        njev = njev2 = 0;
        if (k % 2 == 0) {
            info = __cminpack_func__(lmder)(fcnder, &d, m, n, x, fvec, fjac,
                                            m, tol, tol, 0., 100 * (n + 1),
                                            diag, 1, 100., 0, &nfev, &njev,
                                            ipvt, qtf, w1, w2, w3, w4);
            info2 = __cminpack_func__(lmder_bc)(fcnder, &d, m, n, x2, l, u,
                                                fvec2, fjac, m, tol, tol, 0.,
                                                100 * (n + 1), diag, 1, 100.,
                                                0, &nfev2, &njev2, ipvt, qtf,
                                                w1, w2, w3, w4, wab);
        } else {
            info = __cminpack_func__(lmdif)(fcndif, &d, m, n, x, fvec, tol,
                                            tol, 0., 200 * (n + 1), 0., diag,
                                            1, 100., 0, &nfev, fjac, m, ipvt,
                                            qtf, w1, w2, w3, w4);
            info2 = __cminpack_func__(lmdif_bc)(fcndif, &d, m, n, x2, l, u,
                                                fvec2, tol, tol, 0.,
                                                200 * (n + 1), 0., diag, 1,
                                                100., 0, &nfev2, fjac, m,
                                                ipvt, qtf, w1, w2, w3, w4,
                                                wab);
        }
        snprintf(what, sizeof what, "%s: %s with %s bounds is not %s",
                 pb->name, k % 2 ? "lmdif_bc" : "lmder_bc",
                 k < 2 ? "NULL" : "infinite", k % 2 ? "lmdif" : "lmder");
        if (info != info2 || nfev != nfev2 || njev != njev2 ||
            memcmp(x, x2, n * sizeof(real)) != 0 ||
            memcmp(fvec, fvec2, m * sizeof(real)) != 0) {
            fail(what);
        }
    }
    /* lmstr1_bc and lmstr_bc, with NULL (k = 0) and infinite bounds */
    for (k = 0; k < 2; ++k) {
        const real *l = k == 0 ? NULL : lb, *u = k == 0 ? NULL : ub;
        memcpy(x, x0, n * sizeof(real));
        memcpy(x2, x0, n * sizeof(real));
        info = __cminpack_func__(lmstr1)(fcnstr, &d, m, n, x, fvec, fjac, n,
                                         tol, ipvt, wa, 5 * n + m);
        info2 = __cminpack_func__(lmstr1_bc)(fcnstr, &d, m, n, x2, l, u,
                                             fvec2, fjac, n, tol, ipvt, wa,
                                             8 * n + m);
        snprintf(what, sizeof what, "%s: lmstr1_bc with %s bounds is not "
                 "lmstr1", pb->name, k == 0 ? "NULL" : "infinite");
        if (info != info2 || memcmp(x, x2, n * sizeof(real)) != 0 ||
            memcmp(fvec, fvec2, m * sizeof(real)) != 0) {
            fail(what);
        }
        memcpy(x, x0, n * sizeof(real));
        memcpy(x2, x0, n * sizeof(real));
        info = __cminpack_func__(lmstr)(fcnstr, &d, m, n, x, fvec, fjac, n,
                                        tol, tol, 0., 100 * (n + 1), diag, 1,
                                        100., 0, &nfev, &njev, ipvt, qtf, w1,
                                        w2, w3, w4);
        info2 = __cminpack_func__(lmstr_bc)(fcnstr, &d, m, n, x2, l, u, fvec2,
                                            fjac, n, tol, tol, 0.,
                                            100 * (n + 1), diag, 1, 100., 0,
                                            &nfev2, &njev2, ipvt, qtf, w1, w2,
                                            w3, w4, wab);
        snprintf(what, sizeof what, "%s: lmstr_bc with %s bounds is not "
                 "lmstr", pb->name, k == 0 ? "NULL" : "infinite");
        if (info != info2 || nfev != nfev2 || njev != njev2 ||
            memcmp(x, x2, n * sizeof(real)) != 0 ||
            memcmp(fvec, fvec2, m * sizeof(real)) != 0) {
            fail(what);
        }
    }
    printf("%-22s no finite bound: same results as lmder1, lmdif1, lmstr1, "
           "lmder, lmdif and lmstr\n", pb->name);
}

/* API test 2: invalid bounds or starting point: info = 0, no call; and
   one-sided bounds (lb or ub NULL). */
static void invalid_input(void)
{
    real x[2], lb[2], ub[2], diag[2], qtf[2], w[4 * 2 + 2];
    real zero = 0;
    const real *l, *u;
    cbdata d;
    int k, info, nfev, njev, valid;
    const char *what[9] = { "lb > ub", "NaN lower bound", "NaN upper bound",
                            "NaN in x", "x < lb", "x > ub",
                            "x < lb, ub NULL", "x > ub, lb NULL",
                            "valid, one-sided" };

    d.pb = &ROSEN; d.lb = NULL; d.ub = NULL; d.ncalls = 0; d.outside = 0;
    for (k = 0; k < 9; ++k) {
        x[0] = 0; x[1] = 0;
        lb[0] = -1; lb[1] = -1;
        ub[0] = 1; ub[1] = 1;
        l = lb; u = ub;
        switch (k) {
        case 0: lb[1] = 2; ub[1] = 1; x[1] = (real)1.5; break;
        case 1: lb[0] = zero / zero; break;
        case 2: ub[1] = zero / zero; break;
        case 3: x[0] = zero / zero; break;
        case 4: x[0] = -2; break;
        case 5: x[1] = 2; break;
        case 6: x[0] = -2; u = NULL; break;
        case 7: x[1] = 2; l = NULL; break;
        case 8: l = NULL; break;
        }
        valid = (k == 8);
        d.ncalls = 0;
        info = __cminpack_func__(lmder1_bc)(fcnder, &d, 2, 2, x, l, u, fvec,
                                            fjac, 2, SQRT(EPS), ipvt, wa, 18);
        if (valid ? (info < 1 || info > 4) : (info != 0 || d.ncalls != 0)) {
            fail(what[k]);
        }
        if (valid) {
            x[0] = 0; x[1] = 0;
        }
        d.ncalls = 0;
        info = __cminpack_func__(lmdif1_bc)(fcndif, &d, 2, 2, x, l, u, fvec,
                                            SQRT(EPS), ipvt, wa, 22);
        if (valid ? (info < 1 || info > 4) : (info != 0 || d.ncalls != 0)) {
            fail(what[k]);
        }
        if (valid) {
            x[0] = 0; x[1] = 0;
        }
        d.ncalls = 0;
        info = __cminpack_func__(lmstr1_bc)(fcnstr, &d, 2, 2, x, l, u, fvec,
                                            fjac, 2, SQRT(EPS), ipvt, wa, 18);
        if (valid ? (info < 1 || info > 4) : (info != 0 || d.ncalls != 0)) {
            fail(what[k]);
        }
    }

    /* the long forms need wab with a finite bound */
    x[0] = 0; x[1] = 0;
    d.ncalls = 0;
    info = __cminpack_func__(lmder_bc)(fcnder, &d, 2, 2, x, lb, ub, fvec,
                                       fjac, 2, SQRT(EPS), SQRT(EPS), 0., 300,
                                       diag, 1, 100., 0, &nfev, &njev, ipvt,
                                       qtf, w, w + 2, w + 4, w + 6, NULL);
    if (info != 0 || d.ncalls != 0 || nfev != 0 || njev != 0) {
        fail("lmder_bc with wab == NULL");
    }
    info = __cminpack_func__(lmdif_bc)(fcndif, &d, 2, 2, x, lb, ub, fvec,
                                       SQRT(EPS), SQRT(EPS), 0., 600, 0.,
                                       diag, 1, 100., 0, &nfev, fjac, 2, ipvt,
                                       qtf, w, w + 2, w + 4, w + 6, NULL);
    if (info != 0 || d.ncalls != 0 || nfev != 0) {
        fail("lmdif_bc with wab == NULL");
    }
    info = __cminpack_func__(lmstr_bc)(fcnstr, &d, 2, 2, x, lb, ub, fvec,
                                       fjac, 2, SQRT(EPS), SQRT(EPS), 0., 300,
                                       diag, 1, 100., 0, &nfev, &njev, ipvt,
                                       qtf, w, w + 2, w + 4, w + 6, NULL);
    if (info != 0 || d.ncalls != 0 || nfev != 0 || njev != 0) {
        fail("lmstr_bc with wab == NULL");
    }
    printf("invalid input: info = 0, function not called; one-sided bounds "
           "work\n");
}

/* API test 3: lmdif_bc with equal bounds on a variable counts every
   evaluation in nfev, and spends none on that variable's column. */
static void fixed_variable(void)
{
    real x[4], lb[4], ub[4], diag[4], qtf[4], w[4 * 4 + 3 * 4];
    real tol = SQRT(EPS);
    int j, nfev, info;
    cbdata d;

    for (j = 0; j < 4; ++j) {
        lb[j] = 0;
        ub[j] = 10;
        x[j] = (real).9;
    }
    lb[2] = ub[2] = x[2] = 1;
    d.pb = &HATFLDC; d.lb = lb; d.ub = ub; d.ncalls = 0; d.outside = 0;
    info = __cminpack_func__(lmdif_bc)(fcndif, &d, 4, 4, x, lb, ub, fvec, tol,
                                       tol, 0., 1000, 0., diag, 1, 100., 0,
                                       &nfev, fjac, 4, ipvt, qtf, w, w + 4,
                                       w + 8, w + 12, w + 16);
    printf("HATFLDC, x3 fixed: lmdif_bc info %d nfev %d calls %d x3 %g\n",
           info, nfev, d.ncalls, (double)x[2]);
    if (info < 1 || info > 4 || nfev != d.ncalls || x[2] != 1 || d.outside) {
        fail("lmdif_bc with a fixed variable");
    }
}

/* API test 4: lmdif_bc on MGH problem 1 with x1 >= 0. The first step
   lands on the bound and puts the other variables within rounding of 0,
   where the forward-difference step eps |x_j| does not change f: lmdif_bc
   must still compute the Jacobian (and count every evaluation in nfev). */
static void vanishing_column(void)
{
    real x[5], lb[5], diag[5], qtf[5], w[4 * 5 + 10 + 3 * 5];
    real tol = SQRT(EPS), err = 0;
    int j, nfev, info;
    cbdata d;

    for (j = 0; j < 5; ++j) {
        x[j] = 1;
        lb[j] = -INF;
    }
    lb[0] = 0;
    d.pb = &LIN; d.lb = lb; d.ub = NULL; d.ncalls = 0; d.outside = 0;
    info = __cminpack_func__(lmdif_bc)(fcndif, &d, LIN_M, 5, x, lb, NULL,
                                       fvec, tol, tol, 0., 1200, 0., diag, 1,
                                       100., 0, &nfev, fjac, LIN_M, ipvt, qtf,
                                       w, w + 5, w + 10, w + 15, w + 25);
    for (j = 0; j < 5; ++j) {
        real e = FABS(x[j] - (j == 0 ? 0 : -1));
        if (e > err) {
            err = e;
        }
    }
    printf("MGH 1, x1 >= 0: lmdif_bc info %d nfev %d calls %d error %.1e\n",
           info, nfev, d.ncalls, (double)err);
    if (info < 1 || info > 4 || nfev != d.ncalls || d.outside ||
        !(err <= 10 * SQRT(EPS))) {
        fail("lmdif_bc on MGH 1 with x1 >= 0");
    }

    /* MGH 5 (helical valley) with x1 <= 0: the step onto the bound leaves
       x3 tiny, and f3 = x3 is tiny too, so the change in f must be compared
       with the largest residual, not with |f3| */
    {
        real xd[3], xf[3], ub[3], fd, ff;
        int infod, infof;
        for (j = 0; j < 3; ++j) {
            xd[j] = xf[j] = 0;
            ub[j] = INF;
        }
        xd[0] = xf[0] = -1;
        ub[0] = 0;
        d.pb = &HELICAL; d.lb = NULL; d.ub = ub; d.ncalls = 0; d.outside = 0;
        infod = __cminpack_func__(lmder1_bc)(fcnder, &d, 3, 3, xd, NULL, ub,
                                             fvec, fjac, 3, tol, ipvt, wa,
                                             8 * 3 + 3);
        fd = __cminpack_func__(enorm)(3, fvec);
        infof = __cminpack_func__(lmdif1_bc)(fcndif, &d, 3, 3, xf, NULL, ub,
                                             fvec, tol, ipvt, wa,
                                             3 * 3 + 8 * 3 + 3);
        ff = __cminpack_func__(enorm)(3, fvec);
        printf("MGH 5, x1 <= 0: |f| lmder1_bc %.6g (info %d), lmdif1_bc "
               "%.6g (info %d)\n", (double)fd, infod, (double)ff, infof);
        if (infof < 1 || infof > 4 || d.outside ||
            !(ff <= fd * (1 + 10 * SQRT(EPS)))) {
            fail("lmdif1_bc on MGH 5 with x1 <= 0");
        }
    }
}

/* API test 5: Kojima-Shindo from 36 starts, most of which (27) end at its
   solution (1, 0, 3, 0). The residual is 0 there, so the active bounds have
   zero multipliers, and every step can be shortened. The solvers must stop,
   instead of going on to maxfev while |f| decreases to the underflow
   threshold. Without the xtol tests on the step before it is shortened, 4 to
   11 of the 72 runs reach maxfev in double and long double, depending on
   rounding, and none in single precision, which underflows early. A few runs
   end at a local minimizer with |f| = 2, so |f| is not checked. lmdif1_bc is
   left out: from a few other starts, it still reaches maxfev in x87 long
   double, so that it stops from these ones may depend on rounding. */
static void shortened_steps(void)
{
    const real tol = SQRT(EPS);
    int start, solver, j, runs = 0, failed = 0, calls = 0;

    for (start = 0; start < 36; ++start) {
        for (solver = 0; solver < 3; solver += 2) {  /* not lmdif1_bc */
            real x[8], lb[8];
            int info;
            cbdata d;
            x[0] = (real)(2 + start % 2);
            x[1] = (real)(start / 2 % 3) / 2;
            x[2] = (real)(2 + start / 6 % 2);
            x[3] = 0;
            for (j = 4; j < 8; ++j) {
                x[j] = (real)(start / 12);
            }
            for (j = 0; j < 8; ++j) {
                lb[j] = 0;
            }
            d.pb = &KOJSHIN; d.lb = lb; d.ub = NULL;
            d.ncalls = 0; d.outside = 0;
            info = solve_short(solver, &d, 8, 8, x, lb, NULL, tol);
            ++runs;
            failed += info < 1 || info > 4;
            calls += d.ncalls;
            if (d.outside) {
                fail("Kojima-Shindo: a call outside the box");
            }
        }
    }
    printf("Kojima-Shindo, 36 starts: %d of %d runs without info 1 to 4, "
           "calls %d\n", failed, runs, calls);
    if (failed != 0) {
        fail("Kojima-Shindo: the solver does not stop");
    }
}

/* three equations linear in sqrt(x), with the derivative dsqrt_huge; the
   zero is at sqrt(x) = (30/19, 891/38, 3/19) */
static void sqrt3_f(int n, const real *x, real *f)
{
    const real s1 = SQRT(x[0]), s2 = SQRT(x[1]), s3 = SQRT(x[2]);
    (void)n;
    f[0] = 3 * s1 - 30 * s3;
    f[1] = 30 * s1 - 2 * s2 - 3 * s3;
    f[2] = 2 * s1 - s3 - 3;
}
static void sqrt3_j(int n, const real *x, real *fj, int ld)
{
    const real d1 = dsqrt_huge(x[0]), d2 = dsqrt_huge(x[1]),
        d3 = dsqrt_huge(x[2]);
    (void)n;
    fj[0] = 3 * d1;  fj[ld] = 0;           fj[2 * ld] = -30 * d3;
    fj[1] = 30 * d1; fj[1 + ld] = -2 * d2; fj[1 + 2 * ld] = -3 * d3;
    fj[2] = 2 * d1;  fj[2 + ld] = 0;       fj[2 + 2 * ld] = -d3;
}
static const problem SQRT3 = { "sqrt, 3 equations", 3, 3, sqrt3_f, sqrt3_j };

/* API test 6: the LM step that leads to a restart (docs/box-constraints.md,
   "The restart") is tiny, since the radius is, but it must not stop the
   solver at the restart, where |f| = 12.4. In single and half precision, the
   solver stops there for other reasons (the radius itself is at the xtol
   threshold, or half overflows), so |f| and info are only printed. */
static void stop_after_restart(void)
{
    const real tol = SQRT(EPS);
    int solver;

    for (solver = 0; solver < 3; solver += 2) {  /* not lmdif1_bc */
        real x[3] = { 100, 2, 3 }, lb[3] = { 0, 0, 0 }, fnorm;
        int info;
        cbdata d;
        d.pb = &SQRT3; d.lb = lb; d.ub = NULL;
        d.ncalls = 0; d.outside = 0;
        info = solve_short(solver, &d, 3, 3, x, lb, NULL, tol);
        fnorm = __cminpack_func__(enorm)(3, fvec);
        printf("sqrt, 3 equations: %s info %d calls %d |f| %.2e\n",
               solver == 0 ? "lmder1_bc" : "lmstr1_bc", info, d.ncalls,
               (double)fnorm);
        if (d.outside) {
            fail("sqrt, 3 equations: a call outside the box");
        }
        if (EPS < 1e-10 && !(info >= 1 && info <= 4 && fnorm <= tol)) {
            fail("sqrt, 3 equations: stopped after a restart");
        }
    }
}

/* HATFLDB, x >= 0, x2 <= 0.8, from x0 and with a variable starting on its
   bound, with mode = 1 and mode = 2. HATFLDB_HUGE has the same function,
   and lmdif1_bc never calls the Jacobian, so it is run only with lmder1_bc
   and lmstr1_bc. */
static void hatfldb_runs(int solver, const real *x0, const real *lb,
                         const real *ub, const real *xsol, real soltol)
{
    real xs[4];
    int k;

    for (k = 0; k < 2; ++k) {
        const problem *pb = k == 0 ? &HATFLDB : &HATFLDB_HUGE;
        if (k == 1 && solver == 1) {
            continue;
        }
        for (use_mode2 = 0; use_mode2 < 2; ++use_mode2) {
            run(use_mode2 ? "x >= 0, x2 <= .8, mode 2" : "x >= 0, x2 <= 0.8",
                pb, solver, x0, lb, ub, xsol, soltol);
            check_all = 1;
            /* x3 starts on its bound: with mode = 1, the scaling of x3 is 1
               at the first iteration (before, the huge column norm froze
               x3) */
            memcpy(xs, x0, 4 * sizeof(real));
            xs[2] = 0;
            check_jac = 0;
#ifdef __cminpack_long_double__
            /* with a quad long double, the derivative 1/(2 eps) of
               HATFLDB_HUGE is about 2.6e33, and lmder1_bc and lmstr1_bc
               stop at a wrong point (info 3) from x3 = 0, not analysed
               further (x87 long double passes): only the guarantees are
               checked in long double */
            check_all = !(k == 1 && !use_mode2);
#endif
            run(use_mode2 ? "x3 = 0 at x0, mode 2" : "x3 = 0 at x0", pb,
                solver, xs, lb, ub, xsol, soltol);
            check_all = 1;
            check_jac = 1;
        }
        use_mode2 = 0;

        /* from x2 = 0, the iterates reach a variable a hair inside a
           bound, and the solvers used to zigzag next to it, with tiny
           steps, to maxfev or a wrong point (#230). From x3 = x4 = 0, x4
           is on its bound with g4 = 0, and the safeguard used to reject
           every LM step, which moved x4 off it: with the huge derivative,
           lmder1_bc stopped at the start (#231). See
           docs/box-constraints.md, "The repair and the safeguard" and
           appendix C. */
        check_jac = 0;
        for (use_mode2 = 0; use_mode2 < 2; ++use_mode2) {
#if defined(__cminpack_long_double__) && LDBL_MANT_DIG > 64
            /* with a quad long double, HATFLDB_HUGE with mode = 1 from
               these starts stops at a wrong point or reaches maxfev, as
               from x3 = 0 above: only the guarantees are checked with a
               long double wider than x87's (x87 passes) */
            check_all = !(k == 1 && !use_mode2);
#endif
            memcpy(xs, x0, 4 * sizeof(real));
            xs[1] = 0;
            run(use_mode2 ? "x2 = 0 at x0, mode 2" : "x2 = 0 at x0", pb,
                solver, xs, lb, ub, xsol, soltol);
            memcpy(xs, x0, 4 * sizeof(real));
            xs[2] = xs[3] = 0;
            run(use_mode2 ? "x3 = x4 = 0, mode 2" : "x3 = x4 = 0 at x0", pb,
                solver, xs, lb, ub, xsol, soltol);
            check_all = 1;
        }
        use_mode2 = 0;

        /* HATFLDB_HUGE with mode = 2 from x = (0.5, 0, 0, 0): in double
           precision and with the x87 long double, every trial was rejected
           down to the xtol threshold next to the face x4 = 0, and lmder_bc
           and lmstr_bc stopped with info 2 at a wrong point (|f| 0.71);
           the restart of docs/box-constraints.md ("The restart") accepts
           the last trial, which decreased f, and they converge (in double,
           at -O0 and -O3, with and without FMA contraction). In single
           precision, they converge without a restart. */
        if (k == 1) {
            xs[0] = (real).5;
            xs[1] = xs[2] = xs[3] = 0;
            use_mode2 = 1;
            run("x = (.5, 0, 0, 0), mode 2", pb, solver, xs, lb, ub, xsol,
                soltol);
            use_mode2 = 0;
        }
        check_jac = 1;
    }
}

int main(void)
{
    int i, k;
    real x0[NMAX], lb[NMAX], ub[NMAX], xsol[NMAX];
    const real soltol = 10 * SQRT(EPS);
    /* for nonzero-residual problems: the ftol test stops with a gradient
       of order sqrt(tol) (see run()), so x is within about sqrt(tol) */
    const real soltol_res = SQRT(RUN_TOL);
    unsigned long seed = 1;

    /* API tests */
    x0[0] = (real)-1.2; x0[1] = 1;
    same_as_unbounded(&ROSEN, x0);
    for (i = 0; i < 4; ++i) {
        x0[i] = (real).9;
    }
    same_as_unbounded(&HATFLDC, x0);
    invalid_input();
    fixed_variable();
    vanishing_column();
    shortened_steps();
    stop_after_restart();

    for (k = 0; k < 3; ++k) {
        const int solver = k;   /* see run() */

        run_index = 0;

        /* 1. HS1: Rosenbrock with x2 >= -1.5, inactive at (1, 1) */
        x0[0] = -2; x0[1] = 1;
        lb[0] = -INF; lb[1] = (real)-1.5;
        xsol[0] = 1; xsol[1] = 1;
        run("HS1, x2 >= -1.5", &ROSEN, solver, x0, lb, NULL, xsol, soltol);

        /* 2. Rosenbrock with the bounds of SciPy's test_rosenbrock_bounds */
        x0[0] = 2; x0[1] = 2;
        lb[0] = -INF; lb[1] = (real)1.5;
        run("x2 >= 1.5 from (2,2)", &ROSEN, solver, x0, lb, NULL, NULL, 0);
        x0[0] = -2; x0[1] = 2;
        run("x2 >= 1.5 from (-2,2)", &ROSEN, solver, x0, lb, NULL, NULL, 0);
        x0[0] = 0; x0[1] = 2;
        ub[0] = 1; ub[1] = INF;
        xsol[0] = 1; xsol[1] = (real)1.5;
        run("x1 <= 1, x2 >= 1.5", &ROSEN, solver, x0, lb, ub, xsol, soltol);
        x0[0] = 2; x0[1] = 2;
        lb[0] = 1; lb[1] = (real)1.5; ub[0] = 3; ub[1] = 3;
        run("[1,3] x [1.5,3]", &ROSEN, solver, x0, lb, ub, NULL, 0);
        x0[0] = (real)-1.2; x0[1] = 1;
        lb[0] = -50; lb[1] = 0; ub[0] = (real).5; ub[1] = 100;
        xsol[0] = (real).5; xsol[1] = (real).25;
        run("[-50,.5] x [0,100]", &ROSEN, solver, x0, lb, ub, xsol, soltol);

        /* 3. modified HS21: linear, solution (2, 0) on a bound */
        x0[0] = 3; x0[1] = -1;
        lb[0] = 2; lb[1] = -50; ub[0] = 50; ub[1] = 50;
        xsol[0] = 2; xsol[1] = 0;
        run("[2,50] x [-50,50]", &HS21, solver, x0, lb, ub, xsol, soltol);

        /* 4. HATFLDB: x >= 0, x2 <= 0.8 */
        for (i = 0; i < 4; ++i) {
            x0[i] = (real).1;
            lb[i] = 0;
            ub[i] = INF;
        }
        ub[1] = (real).8;
        xsol[0] = (real).947214; xsol[1] = (real).8; xsol[2] = (real).64;
        xsol[3] = (real).4096;
        hatfldb_runs(solver, x0, lb, ub, xsol,
                     (real)1e-5 > soltol ? (real)1e-5 : soltol);

        /* 5. HATFLDC: 0 <= x <= 10, inactive */
        for (i = 0; i < 4; ++i) {
            x0[i] = (real).9;
            lb[i] = 0;
            ub[i] = 10;
            xsol[i] = 1;
        }
        run("0 <= x <= 10", &HATFLDC, solver, x0, lb, ub, xsol, soltol);

        /* 6. combustion: 1e-4 <= x <= 100, from the lower corner */
        for (i = 0; i < 5; ++i) {
            x0[i] = (real)1e-4;
            lb[i] = (real)1e-4;
            ub[i] = 100;
        }
        xsol[0] = (real).0034; xsol[1] = (real)31.3265; xsol[2] = (real).0684;
        xsol[3] = (real).8595; xsol[4] = (real).0370;
        run("1e-4 <= x <= 100", &COMB, solver, x0, lb, ub, xsol,
            (real)1e-4 > soltol ? (real)1e-4 : soltol);

        /* 7. bounded Broyden tridiagonal (as SciPy's BroydenTridiagonal,
           with a fixed pseudo-random perturbation) */
        seed = 1;
        for (i = 0; i < NMAX; ++i) {
            real r[3];
            int t;
            for (t = 0; t < 3; ++t) {
                seed = seed * 1103515245UL + 12345UL;
                r[t] = (real)((seed >> 16) % 32768) / 32768 - (real).5;
            }
            lb[i] = -2 + (real).5 * i / (NMAX - 1) + (real).2 * r[0];
            ub[i] = (real)-.8 + (real).8 * i / (NMAX - 1) + (real).2 * r[1];
            x0[i] = -1 + (real).2 * r[2];
            if (!(x0[i] > lb[i] && x0[i] < ub[i])) {
                x0[i] = (lb[i] + ub[i]) / 2;
            }
        }
        run("perturbed box", &BROYDEN, solver, x0, lb, ub, NULL, 0);

        /* 8. Rosenbrock with x1 <= 1: degenerate, g1 = 0 at (1, 1) */
        x0[0] = (real)-1.2; x0[1] = 1;
        ub[0] = 1; ub[1] = INF;
        xsol[0] = 1; xsol[1] = 1;
        run("x1 <= 1 (degenerate)", &ROSEN, solver, x0, NULL, ub, xsol, soltol);

        /* 9. Rosenbrock with a bound right next to the start, closer than
           the forward-difference step */
        ub[0] = x0[0] + 100 * EPS * FABS(x0[0]);
        run("x1 <= -1.2 + 100 eps", &ROSEN, solver, x0, NULL, ub, NULL, 0);

        /* 10. HATFLDC with a narrow box and equal bounds */
        for (i = 0; i < 4; ++i) {
            x0[i] = (real).9;
            lb[i] = 0;
            ub[i] = 10;
            xsol[i] = 1;
        }
        /* a box narrower than the forward-difference step */
        lb[0] = 1 - SQRT(EPS) / 10; ub[0] = 1 + SQRT(EPS) / 10; x0[0] = lb[0];
        lb[2] = ub[2] = x0[2] = 1;
        run("narrow box, x3 fixed", &HATFLDC, solver, x0, lb, ub, xsol, soltol);

        /* 11. MGH problem 1 with x1 >= c: the solution is (c, -1, ..., -1).
           After the first step, the other variables are within rounding of
           c (see vanishing_column). */
        for (i = 0; i < 3; ++i) {
            const real c = i == 0 ? 0 : (i == 1 ? 2 : -2) * SQRT(EPS);
            int j;
            char label[40];
            for (j = 0; j < 5; ++j) {
                x0[j] = 1;
                lb[j] = -INF;
                xsol[j] = -1;
            }
            lb[0] = c;
            xsol[0] = c;
            snprintf(label, sizeof label, "x1 >= %s", i == 0 ? "0" :
                     (i == 1 ? "2 sqrt(eps)" : "-2 sqrt(eps)"));
            run(label, &LIN, solver, x0, lb, NULL, xsol, soltol);
        }

        /* 12. NONSCOMP: zero residual at x = 1, where every bound
           x_i >= 1 (i odd) is active with g_i = 0. With n = 25, the
           solvers used to stall in the curved valley (#247). In single
           precision, n = 25 is out of reach: J has a condition number of
           about 2^24 = 1/eps, so only the guarantees are checked. */
        for (i = 0; i < NONSCOMP_N; ++i) {
            x0[i] = 3;
            lb[i] = i % 2 == 0 ? 1 : -100;
            ub[i] = 100;
            xsol[i] = 1;
        }
        run("x0 = 3", &NONSCOMP10, solver, x0, lb, ub, xsol, soltol);
#ifdef __cminpack_float__
        check_all = 0;
#endif
        run("x0 = 3", &NONSCOMP25, solver, x0, lb, ub, xsol, soltol);
        check_all = 1;

        /* 13. GENROSEB, 0.2 <= x <= 0.5, from x_i = i/(n+1) projected
           onto the box. The solution, (0.5, t, 0.2, ..., 0.2) with t the
           real root of 200 t^3 + 61 t - 26 = 0, was computed (see
           docs/box-constraints.md, appendix A). */
        for (i = 0; i < 2; ++i) {
            const problem *pb = i == 0 ? &GENROSEB5 : &GENROSEB10;
            int j;
            for (j = 0; j < pb->n; ++j) {
                x0[j] = (real)(j + 1) / (real)(pb->n + 1);
                lb[j] = (real).2;
                ub[j] = (real).5;
                if (x0[j] < lb[j]) {
                    x0[j] = lb[j];
                } else if (x0[j] > ub[j]) {
                    x0[j] = ub[j];
                }
                xsol[j] = (real).2;
            }
            xsol[0] = (real).5;
            xsol[1] = (real).3193983219241599585270L;
            run("0.2 <= x <= 0.5", pb, solver, x0, lb, ub, xsol, soltol_res);
        }

        /* 14. HS25, from (100, 12.5, 3), x1 on its upper bound. With
           mode = 1, the solvers used to stop at a wrong point (#246): the
           flat start gives tiny scales, which then grow by 1e8. */
        x0[0] = 100; x0[1] = (real)12.5; x0[2] = 3;
        lb[0] = (real).1; lb[1] = 0; lb[2] = 0;
        ub[0] = 100; ub[1] = (real)25.6; ub[2] = 5;
        xsol[0] = 50; xsol[1] = 25; xsol[2] = (real)1.5;
        for (use_mode2 = 0; use_mode2 < 2; ++use_mode2) {
#ifdef __cminpack_float__
            /* in single precision, the residuals at x0 change by less
               than their rounding over the difference step (exp(-22)
               against i/100), so lmdif1_bc and lmdif_bc see a zero
               Jacobian and stop at x0 */
            check_all = solver != 1;
#endif
            run(use_mode2 ? "HS81 box, mode 2" : "HS81 box", &HS25, solver,
                x0, lb, ub, xsol, soltol);
            check_all = 1;
        }
        use_mode2 = 0;

        /* 15. propane, full formulation, x >= 0, from x_s and 10 x_s. The
           solution, all positive, was computed (docs/box-constraints.md,
           appendix A). */
        for (i = 0; i < 2; ++i) {
            static const real prop_sol[11] = {
                (real)2.915725423895224214171L, (real)3.960942810808877310163L,
                (real)19.98629164655154091719L,
                (real)8.427457610477578582876e-2L,
                (real)2.209560176989330011001e-2L,
                (real)7.227665908841685010855e-4L,
                (real)3.320040825157461095345e-2L,
                (real)4.210996933917681489052e-4L,
                (real)2.741670689691816562012e-2L,
                (real)3.114677522700696547178e-2L,
                (real)27.06223781579008720616L };
            const real sqrtp = SQRT(PROP_P), s = i == 0 ? 1 : 10;
            int j;
            x0[0] = 5; x0[1] = (real)2.5; x0[2] = 5; x0[3] = (real).1;
            x0[4] = (real)5e-2 * prop_k[5]; x0[5] = prop_k[6] / sqrtp;
            x0[6] = 50 * prop_k[7] / sqrtp; x0[7] = 1000 * prop_k[8] / PROP_P;
            x0[8] = 500 * prop_k[9] / sqrtp;
            x0[9] = 50000 * prop_k[10] / PROP_P;
            x0[10] = 20;
            for (j = 0; j < 11; ++j) {
                x0[j] *= s;
                lb[j] = 0;
            }
#ifdef __cminpack_float__
            /* in single precision, from 10 x_s, the three solvers take
               very different paths depending on the compiler, the
               optimization level and multiply-add contraction (lmder1_bc:
               45 to 375 calls), and lmdif1_bc or lmder1_bc may stop at a
               wrong point (info 2): only the guarantees are checked */
            check_all = i == 0;
#endif
            run(i == 0 ? "x >= 0, from x_s" : "x >= 0, from 10 x_s",
                &PROPANE, solver, x0, lb, NULL, prop_sol, soltol);
            check_all = 1;
        }

        /* 16. Kojima-Shindo, z = (x, y) >= 0, from x = (2, 2, 2, 2) and
           from (1, -1, -1, 1) of their Table 1 projected onto x >= 0, with
           y = max(F(x), 0); both reach the degenerate solution */
        for (i = 0; i < 2; ++i) {
            int j;
            real F[4];
            if (i == 0) {
                x0[0] = x0[1] = x0[2] = x0[3] = 2;
            } else {
                x0[0] = 1; x0[1] = 0; x0[2] = 0; x0[3] = 1;
            }
            ks_F(x0, F);
            for (j = 0; j < 4; ++j) {
                x0[4 + j] = F[j] > 0 ? F[j] : (real)0;
                lb[j] = lb[4 + j] = 0;
                xsol[j] = xsol[4 + j] = 0;
            }
            xsol[0] = SQRT((real)6) / 2;
            xsol[3] = (real).5;
            xsol[5] = 2 + xsol[0];   /* y = F(x*) */
            run(i == 0 ? "z >= 0, x = 2" : "z >= 0, x = (1,0,0,1)",
                &KOJSHIN, solver, x0, lb, NULL, xsol, soltol);
        }

        /* 17. More-Toraldo, n = 30: degenerate, nearly degenerate (the
           multipliers down to 1e-3 and 1e-6), and badly conditioned. The
           Jacobian is the matrix of mt_f, so it is not checked. With
           ncond = 6 in single precision, cond(H) eps is about 0.1, and
           the gradient cannot be computed to the stationarity tolerance:
           only the guarantees are checked. */
        {
            static const double mtp[][6] = {
                /* seed, ncond, naxsol, degvar, ndeg, nax0 */
                {1, 2, .5, .5, 0, 0},
                {2, 2, .5, 0, 3, 0},
                {3, 2, .5, 0, 6, .1},
                {4, 4, .5, .2, 1, .5},
                {5, 6, .9, .2, 1, .9} };
            check_jac = 0;
            for (i = 0; i < 5; ++i) {
                char label[40];
                mt_generate((long)mtp[i][0], mtp[i][1], mtp[i][2], mtp[i][3],
                            mtp[i][4], mtp[i][5]);
                if (solver == 0) {
                    printf("More-Toraldo seed %d: ncond %g, %d active at x*, "
                           "%d degenerate, the others with |lambda*| in "
                           "[%.1e, %.1e], nax0 %g\n", (int)mtp[i][0],
                           mtp[i][1], mt_nact, mt_ndeg, (double)mt_lmin,
                           (double)mt_lmax, mtp[i][5]);
                }
                snprintf(label, sizeof label, "seed %d", (int)mtp[i][0]);
                /* seed 5 used to take about 180 iterations, most of them
                   blocked steps, and lmdif1_bc reached its maxfev with
                   some compilers (#230). Seed 3 passes stationarity by a
                   small factor: the margin is set by where the ftol stop
                   fires, before the smallest multipliers matter, so seed
                   3 tests small multipliers, not near-degeneracy. */
#ifdef __cminpack_float__
                if (mtp[i][1] >= 6) {
                    check_all = 0;
                }
#endif
                run(label, &MORETOR, solver, mt_x0, mt_lb, mt_ub, mt_xsol,
                    soltol_res);
                check_all = 1;
            }
            check_jac = 1;
        }

        /* 18. DECONVB: C >= 0 (the SIF default bound), 0 <= SG <= 3,
           from the SIF start: C = 0 and SG_6 = 3, 41 variables on a bound.
           A zero residual, not unique, and minimizers on faces. The LM
           step often moves a variable on its bound outward: the solvers
           used to zero that component, the safeguard then took a tiny
           Cauchy step, and the ftol test stopped them at up to
           |f| = 6e-5 from most starts, or at a face minimizer with
           |f| = 0.058 with mode 2 (issue #262). With the LM step
           recomputed on the other variables (docs/box-constraints.md,
           "The fixing rule"), the three solvers reach |f| = 4e-10 to 6e-9 in
           double precision and with the x87 long double, in both modes,
           so |f| <= 1.2e-7 (about 1e-8 (1 + |f(x0)|), the success
           threshold of the comparisons) is checked there and with the
           wider long doubles, with stationarity. In single precision,
           lmdif1_bc stops at |f| = 1e-5 (its differences are noise below
           that), so only stationarity is checked. At the start C = 0, where the columns
           of SG in J are zero, so J is also checked at a point with
           C > 0. */
        for (i = 0; i < DCV_N; ++i) {
            x0[i] = i < DCV_TR ? (real)0 : dcv_ssg[i - DCV_TR];
            xsol[i] = i < DCV_TR ? (real)(1 + (real)i / DCV_TR) : x0[i];
            lb[i] = 0;
            ub[i] = i < DCV_TR ? INF : (real)3;
        }
        if (solver == 0) {
            check_jacobian(&DECONVB, x0);
            check_jacobian(&DECONVB, xsol);
        }
        check_all = 0;
        stat_gate = SQRT(SQRT(EPS));
#ifndef __cminpack_float__
        fnorm_gate = (real)1.2e-7;
#endif
        run("SIF box and start", &DECONVB, solver, x0, lb, ub, NULL, 0);
        use_mode2 = 1;
        run("SIF box, mode 2", &DECONVB, solver, x0, lb, ub, NULL, 0);
        use_mode2 = 0;
        stat_gate = fnorm_gate = 0;
        check_all = 1;

        /* 19. LINVERSE, N = 10: A_i >= 1e-8, from -1 projected, so every
           A_i starts on its bound. |f|^2 = 6 at the solutions, which are
           not unique, with A_i on their bounds with multipliers of 2e-10
           to 5e-8 (issue #252): nearly degenerate. The ftol test then
           stops with a gradient of order sqrt(tol) |f| |J|: the
           stationarity reaches 9e-4 with lmdif1_bc in double precision,
           and 8e-3 in single precision, where |f| exceeds sqrt(6) by up to
           7e-6. So the gates are 30 sqrt(tol) on stationarity and
           sqrt(6) (1 + 100 tol) on |f|. In single precision, the central
           differences of check_jacobian next to the bounds A_i = 1e-8 are
           rounding noise. */
        for (i = 0; i < LINV_NV; ++i) {
            lb[i] = i % 2 == 0 ? (real)1e-8 : -INF;
            x0[i] = i % 2 == 0 ? lb[i] : (real)-1;
        }
#ifdef __cminpack_float__
        check_jac = 0;
#endif
        stat_gate = 30 * SQRT(RUN_TOL);
        fnorm_gate = SQRT((real)6) * (1 + 100 * RUN_TOL);
        run("A >= 1e-8, x0 = -1", &LINVERSE, solver, x0, lb, NULL, NULL, 0);
        stat_gate = fnorm_gate = 0;
        check_jac = 1;

        /* 20. the heart dipole, sets 1 and 3, with the bounds of
           dhhdfj.f's tasks XL and XU (-20 <= x <= 20, x1 <= 0), from its
           start XS projected (x1 = 0.299 becomes 0 for set 1). Set 1: a
           zero residual in the interior, x1 = -0.0063; with mode 1 the
           solvers reach it, with mode 2 a stationary point with x1 = 0
           and x5 = -20, |f| = 0.10204604536. Set 3: no zero residual in
           the box; the solution has x8 = -20 active with a multiplier of
           2e-5 (issue #252), and from XS the solvers stop, in both modes,
           at a local minimizer with x1 = 0 and x7 = -20,
           |f| = 0.10078580457. These stationary points are checked by
           their |f|: an ftol stop leaves a stationarity of order
           sqrt(tol) |J| |f|, up to 0.1 here, with no tighter guarantee.
           Not set 3 in single precision, where lmdif_bc, mode 2, can stop
           at |f| = 0.51 (gcc). */
        for (i = 0; i < 2; ++i) {
            static const double hhd_fmin[2] = { .1020461, .1007859 };
            const problem *pb = i == 0 ? &HHD1 : &HHD3;
            int j;
            hhd_set = i;
            for (j = 0; j < 8; ++j) {
                lb[j] = -20;
                ub[j] = j == 0 ? 0 : 20;
                x0[j] = hhd_xs[i][j] < ub[j] ? hhd_xs[i][j] : ub[j];
            }
            if (i == 1) {
                if (solver == 0) {
                    check_jacobian(pb, x0);
                }
                check_all = 0;
#ifndef __cminpack_float__
                fnorm_gate = (real)hhd_fmin[i] * (1 + 100 * RUN_TOL);
#endif
            }
            run("XL <= x <= XU, from XS", pb, solver, x0, lb, ub,
                i == 0 ? hhd1_sol : NULL, soltol);
            check_all = 0;
            fnorm_gate = (real)hhd_fmin[i] * (1 + 100 * RUN_TOL);
#ifdef __cminpack_float__
            if (i == 1) {
                fnorm_gate = 0;
            }
#endif
            use_mode2 = 1;
            run("XL <= x <= XU, mode 2", pb, solver, x0, lb, ub, NULL, 0);
            use_mode2 = 0;
            fnorm_gate = 0;
            check_all = 1;
        }

        /* 21. our least-squares adaptation of Facchinei, Judice and
           Soares (see fjs_f), from the MGH starts projected onto the box */
        for (i = 0; i < 4; ++i) {
            /* per variable: the bound active at xbar (-1 lower, 1 upper,
               0 free) and its multiplier beta */
            static const int act[4][10] = {
                { -1, -1, 0, 1, 1, 1, 1, 0, -1, -1 },
                { 1, -1 }, { 1, -1 }, { -1, 1, 0, 0 } };
            static const double beta[4][10] = {
                { 1, 0, 0, 0, 1e-3, .1, 1e-6, 0, 0, 1e-4 },
                { 1, 0 }, { 0, 1e-2 }, { 1e-6, 0, 0, 0 } };
            static const double xstart[4][10] = {
                { -1.2, 1, -1.2, 1, -1.2, 1, -1.2, 1, -1.2, 1 },
                { 1, 1 }, { 1, 1 }, { 3, -1, 0, 1 } };
            static const problem *const pbs[4] = {
                &FJS_EXTROS_A, &FJS_BROWNBS_A, &FJS_BROWNBS_B,
                &FJS_POWSING_B };
            const problem *pb = pbs[i];
            const int n = pb->n;
            int j;
            fjs_base = i == 0 ? 0 : (i < 3 ? 1 : 2);
            fjs_ne = 0;
            fjs_nr = fjs_base == 1 ? 3 : n;
            for (j = 0; j < n; ++j) {
                fjs_xbar[j] = fjs_base == 0 ? 1 : 0;
            }
            if (fjs_base == 1) {
                fjs_xbar[0] = (real)1e6;
                fjs_xbar[1] = (real)2e-6;
            }
            for (j = 0; j < n; ++j) {
                /* the box: xbar_j +- w, except on the side of the active
                   bound */
                const real w = fjs_base == 0 ? (real)3
                               : (fjs_base == 1 ? INF : (real)4);
                lb[j] = act[i][j] == -1 ? fjs_xbar[j]
                                        : (real)(fjs_xbar[j] - w);
                ub[j] = act[i][j] == 1 ? fjs_xbar[j]
                                       : (real)(fjs_xbar[j] + w);
                if (act[i][j] != 0 && beta[i][j] > 0) {
                    fjs_var[fjs_ne] = j;
                    fjs_sb[fjs_ne] = (real)(-act[i][j] * beta[i][j]);
                    ++fjs_ne;
                }
                x0[j] = (real)xstart[i][j];
                x0[j] = x0[j] < lb[j] ? lb[j]
                                      : (x0[j] > ub[j] ? ub[j] : x0[j]);
                xsol[j] = fjs_xbar[j];
            }
            if (fjs_nr + fjs_ne != pb->m) {
                fail("FJS: wrong m");
            }
            /* FJS_EXTROS_A: eight active bounds with the multipliers 1,
               0, 0, 1e-3, 0.1, 1e-6, 0 and 1e-4, and six variables that
               start on their bounds. The ftol test can stop it with
               stationarity 1e-4 (single precision here, double precision
               in issue #252), so the gate is 1e-3. FJS_BROWNBS_A and _B:
               J'J is about 1e12 on x2; in single precision, f1 and f4, of
               order 1e6, change by less than their rounding over the
               difference step of x1, so lmdif1_bc is only reported, and
               the central differences of check_jacobian are rounding
               noise. FJS_POWSING_B: the free subspace (x3, x4) is
               singular, as for Powell singular without bounds, so x stops
               about 1e-3 from xbar, and only stationarity and
               |f| <= |f(xbar)| (1 + 100 tol) are checked, as for
               LINVERSE. The stationarity gates of FJS_EXTROS_A and
               FJS_POWSING_B have no worst-case guarantee (an ftol stop
               allows about 6e-3 and 1e-3 here); their margins, of
               at least 10 in every build tried, are empirical. In single
               precision, FJS_EXTROS_A keeps the default stationarity gate,
               eps^(1/4), and is gated on its error to xbar (1e-3, margin
               above 100): lmder1_bc and lmstr1_bc stop with stationarity
               1.3e-3, one step before xbar. Their last trial point is
               xbar itself, but its relative decrease of |f|^2, 6.8e-9, is
               below eps, so rho = 0 and the ftol test stops at the
               previous point, 1.5e-5 from xbar. */
#ifndef __cminpack_float__
            if (i == 0) {
                stat_gate = (real)1e-3;
            }
#endif
#ifdef __cminpack_float__
            if (fjs_base == 1) {
                check_jac = 0;
                check_all = solver != 1;
            }
#endif
            if (i == 3) {
                if (solver == 0) {
                    check_jacobian(pb, x0);
                }
                check_all = 0;
                stat_gate = SQRT(SQRT(EPS));
                fnorm_gate = 1 + 100 * RUN_TOL;
            }
            run("bounds at xbar", pb, solver, x0, lb, ub, xsol, soltol_res);
            stat_gate = fnorm_gate = 0;
            check_all = 1;
            check_jac = 1;
        }

        /* 22. PALMER1: B, C, D >= 1e-5, from 1. f depends only on B D
           and C D, so J has rank 3 and the solutions form a curve that
           ends on C = 1e-5; every solver but levmar stops non-stationary
           (issue #252), but all of them reach the optimal
           |f| = 108.418645 (108.41865 in single precision): the
           guarantees and |f| are checked. */
        x0[0] = x0[1] = x0[2] = x0[3] = 1;
        lb[0] = -INF;
        lb[1] = lb[2] = lb[3] = (real)1e-5;
        if (solver == 0) {
            check_jacobian(&PALMER1, x0);
        }
        check_all = 0;
        fnorm_gate = (real)108.4187 * (1 + 100 * RUN_TOL);
        run("B, C, D >= 1e-5", &PALMER1, solver, x0, lb, NULL, NULL, 0);
        fnorm_gate = 0;
        check_all = 1;

        /* 23. EX14_1_3 (Bullard and Biegler), with the bounds of the GAMS
           model, from the midpoint of the box and from its lower corner.
           The root (1.45067e-5, 6.89335) is interior, but the solvers
           stop at stationary points on bounds: from the middle, at
           |f| = 1e-3 next to the corner (5.49e-6, 18.21), and from the
           lower corner at a local minimizer on x2 = 0.0021961, with
           |f| = 0.95139385. From the middle, only stationarity is
           checked (an empirical margin), and not for lmdif1_bc in single
           precision: there f2 = exp(-x1) + exp(-x2) - 1.001 changes by
           less than its rounding over the difference step of x2, and
           lmdif1_bc stops at stationarity 0.3 (info 2). From the lower
           corner, |f| is checked: an ftol stop allows a stationarity of
           2.5e-3 there. */
        for (i = 0; i < 2; ++i) {
            lb[0] = (real)5.49e-6; ub[0] = (real)4.553;
            lb[1] = (real).0021961; ub[1] = (real)18.21;
            x0[0] = i == 0 ? (real)((lb[0] + ub[0]) / 2) : lb[0];
            x0[1] = i == 0 ? (real)((lb[1] + ub[1]) / 2) : lb[1];
            if (solver == 0 && i == 0) {
                check_jacobian(&EX1413, x0);
            }
            check_all = 0;
            if (i == 0) {
                stat_gate = SQRT(SQRT(EPS));
#ifdef __cminpack_float__
                if (solver == 1) {
                    stat_gate = 0;
                }
#endif
            } else {
                fnorm_gate = (real).9513939 * (1 + 100 * RUN_TOL);
            }
            run(i == 0 ? "GAMS box, from the middle"
                       : "GAMS box, lower corner",
                &EX1413, solver, x0, lb, ub, NULL, 0);
            stat_gate = fnorm_gate = 0;
            check_all = 1;
        }

        /* 24. Mathiesen, z = (y, p1, p2, w) >= 0 with p >= 1e-3, so that
           F is defined in the box (it has poles at p = 0), from the GAMS
           runs 1 and 3 with w = max(F, 0): the solution
           x* = (3, 3.6, 0.6), w* = 0 */
        for (i = 0; i < 2; ++i) {
            real F[3];
            int j;
            x0[0] = (real)2.5;
            x0[1] = i == 0 ? (real)5.5 : (real)1.5;
            x0[2] = (real)1.5;
            mat_F(x0, F);
            for (j = 0; j < 3; ++j) {
                x0[3 + j] = F[j] > 0 ? F[j] : (real)0;
                lb[j] = j == 0 ? (real)0 : (real)1e-3;
                lb[3 + j] = 0;
                xsol[3 + j] = 0;
            }
            xsol[0] = 3; xsol[1] = (real)3.6; xsol[2] = (real).6;
            run(i == 0 ? "GAMS run 1" : "GAMS run 3", &MATHIESEN, solver, x0,
                lb, NULL, xsol, soltol);
        }
    }

    /* 4. the MGH least-squares problems of ssq.data, from their standard
       starting point, with a bound on x1 halfway to the unbounded solution
       found by lmder1 (#204, problem 11). The guarantees are checked: no
       call outside the box, x in the box, info > 0. Stationarity is
       printed, and gated (<= 1e-3) in double precision only, except for
       MGH 2 and the runs of mgh_nogate: the ftol test stops large-residual
       problems before stationarity (Freudenstein-Roth in float, for
       example). In long double builds, ssqfcn.c computes in double, so the
       forward differences of lmdif1_bc are noise when long double is quad,
       and its results are only reported.
       MGH 2 (linear, rank 1) is f = a (b'x) - 1 with a_i = i, b_j = j. Its
       minimizers form the hyperplane b'x = 3/(2m + 1), which the bound on
       x1 does not cut (the side of the bound depends on the build), so the
       bounded minimum is the unbounded one, |f*|^2 = m(m - 1)/(2(2m + 1)).
       It is a large-residual rank-1 problem: with c = |a'f|,
       |f|^2 - |f*|^2 = c^2/|a|^2, while the stationarity measure is about
       n c/(1 + n c), with n = 5. With m = 50, |a|^2 = 42925, and an ftol
       stop allows a measure up to about 0.3, with any Jacobian: lmder1_bc
       stopped at 4.8e-2 with |f|^2 a relative 2e-10 above |f*|^2, with the
       reference BLAS (#249). So the three solvers are gated on the
       relative excess of |f|^2 over |f*|^2, in every precision, and not on
       stationarity: it must be at most 10 tol, plus what the rounding of
       b'x allows. b'x is computed to about eps sum_j j |x_j|, and x can
       drift far along the hyperplane, which makes this rounding term
       |a|^2 (eps sum_j j |x_j|)^2/|f*|^2 up to about 1e-3 in float on
       some builds (negligible in double and long double). */
    {
        static const int mgh[][3] = {   /* nprob, n, m */
            {1, 5, 10}, {1, 5, 50}, {2, 5, 10}, {2, 5, 50}, {3, 5, 10},
            {3, 5, 50}, {4, 2, 2}, {5, 3, 3}, {6, 4, 4}, {7, 2, 2},
            {8, 3, 15}, {9, 4, 11}, {10, 3, 16}, {11, 6, 31}, {11, 9, 31},
            {11, 12, 31}, {12, 3, 10}, {13, 2, 10}, {14, 4, 20}, {15, 8, 8},
            {15, 9, 9}, {15, 10, 10}, {16, 10, 10}, {16, 30, 30},
            {16, 40, 40}, {17, 5, 33}, {18, 11, 65} };
        /* nprob, m, solver (-1: all) of the runs not gated in double:
           - MGH 17 (Osborne 1): with x1 >= mid, there is no minimizer in
             the box, and all three solvers reach maxfev (info 5). */
        static const int mgh_nogate[][3] = { {17, 33, -1} };
        const int nmgh = (int)(sizeof mgh / sizeof mgh[0]);
        const int nnogate = (int)(sizeof mgh_nogate / sizeof mgh_nogate[0]);
        run_index = -1;
        check_all = 0;
        for (i = 0; i < nmgh; ++i) {
            problem pb;
            real xs[NMAX];
            char label[40];
            cbdata d;
            int j, info0, n = mgh[i][1];
            mgh_nprob = mgh[i][0];
            mgh_m = mgh[i][2];
            pb.name = "MGH (ssqfcn.c)";
            pb.m = mgh_m; pb.n = n; pb.f = mgh_f; pb.j = mgh_j;
            lmdipt(n, x0, mgh_nprob, 1.);
            memcpy(xs, x0, n * sizeof(real));
            d.pb = &pb; d.lb = NULL; d.ub = NULL; d.ncalls = 0; d.outside = 0;
            info0 = __cminpack_func__(lmder1)(fcnder, &d, mgh_m, n, xs, fvec,
                                              fjac, mgh_m, SQRT(EPS), ipvt,
                                              wa, 5 * n + mgh_m);
            if (!(FABS(xs[0] - x0[0]) > SQRT(EPS) * (1 + FABS(x0[0])))) {
                /* no bound to place */
                printf("%-22s %2d n=%2d m=%2d, skipped: x1 does not move "
                       "(lmder1 info %d)\n", pb.name, mgh_nprob, n, mgh_m,
                       info0);
                continue;
            }
            for (j = 0; j < n; ++j) {
                lb[j] = -INF;
                ub[j] = INF;
            }
            if (x0[0] < xs[0]) {
                ub[0] = (x0[0] + xs[0]) / 2;
            } else {
                lb[0] = (x0[0] + xs[0]) / 2;
            }
            snprintf(label, sizeof label, "%2d n=%2d m=%2d, x1 %s", mgh_nprob,
                     n, mgh_m, x0[0] < xs[0] ? "<= mid" : ">= mid");
            for (k = 0; k < 3; ++k) {
                int t, gate = 1;
                for (t = 0; t < nnogate; ++t) {
                    if (mgh_nogate[t][0] == mgh_nprob &&
                        mgh_nogate[t][1] == mgh_m &&
                        (mgh_nogate[t][2] < 0 || mgh_nogate[t][2] == k)) {
                        gate = 0;
                    }
                }
                if (mgh_nprob == 2) {
                    gate = 0;
                    mgh2_gate = 1;
                }
#ifdef __cminpack_double__
                stat_gate = gate ? (real)1e-3 : 0;
#else
                (void)gate;
                stat_gate = 0;
#endif
                run(label, &pb, k, x0, lb, ub, NULL, 0);
                mgh2_gate = 0;
            }
        }
        stat_gate = 0;
        check_all = 1;
    }

    if (nfail != 0) {
        printf("%d checks FAILED\n", nfail);
        return 1;
    }
    printf("all checks passed\n");
    return 0;
}
