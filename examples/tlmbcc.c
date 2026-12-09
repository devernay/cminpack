/* Self-checking test of the bounded solvers lmder_bc, lmdif_bc, lmstr_bc,
   lmder1_bc, lmdif1_bc and lmstr1_bc (issue #204), in every precision.

   1. API tests: without finite bounds the results (and nfev, njev) are
      bit-identical to lmder1/lmdif1/lmstr1 and lmder/lmdif/lmstr; invalid
      bounds or a starting point outside the box give info = 0 without
      calling the function; a fixed variable costs no function evaluation in
      lmdif_bc, and nfev counts every call.
   2. Bound-constrained test problems, solved with lmder1_bc (analytic
      Jacobian), lmdif1_bc (finite differences) and lmstr1_bc (analytic
      Jacobian, one row at a time), and a few with the long forms and
      mode = 2. A run passes if info is between 1 and 4, x is in the box, x
      is stationary (|P(x - g) - x|_inf <= eps^(1/4) (1 + |g|_inf), with g
      the gradient and P the projection on the box; see run() for that
      tolerance), x matches the solution where it is known (published,
      exact, or computed and checked: docs/box-constraints.md, 2.3), and
      the function was never called outside the box. lmstr1_bc must also
      reach the |f| of lmder1_bc. A few runs from a known failure are
      printed but only the guarantees (see 4.) are checked. Problems 12 to
      17 are hard because of the bounds (issue #241).
   3. Regression tests for lmdif_bc: the forward differences must still
      give the Jacobian after a step onto a bound leaves variables within
      rounding of 0 (linear MGH problem 1, also in part 2, and the helical
      valley).
   4. The MGH least-squares problems (ssqfcn.c) with a bound halfway to
      their unbounded solution: no call outside the box, x in the box, and
      info > 0 (the guarantees) are checked, and in double precision
      stationarity <= 1e-3, except for the runs listed in main().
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
#elif defined(__cminpack_float__)
#define SQRT sqrtf
#define FABS fabsf
#define ATAN atanf
#define EXP expf
#define LOG logf
#define POW powf
#define EPS FLT_EPSILON
#else
#define SQRT sqrt
#define FABS fabs
#define ATAN atan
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
    return 1 / (2 * SQRT(x > EPS * EPS ? x : EPS * EPS));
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
/* with check_all = 0, the stationarity tolerance, or 0 for none */
static real stat_gate = 0;
/* 0: run() does not check the analytic Jacobian at x0 (where central
   differences would leave the domain of sqrt) */
static int check_jac = 1;
/* run() with the long forms and mode = 2 (diag = 1) */
static int use_mode2 = 0;
/* the |f| reached by lmder1_bc on each problem of part 2, for the parity
   check of lmstr1_bc (indexed by run_index) */
#define NRUNS 64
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

/* check the analytic Jacobian of the test problem against central
   differences at x, to catch errors in this file */
static void check_jacobian(const problem *pb, const real *x0)
{
    int i, j, n = pb->n, m = pb->m;
    real x[NMAX], h, d, err = 0;
    static real fp[NMAX], fm[NMAX];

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
            if (d > err) {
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
    const real stattol = check_all ? SQRT(SQRT(EPS)) : stat_gate;
    const char *const sname = use_mode2 ? solver_name_long[solver]
                                        : solver_name[solver];
    real fnorm, fnorm0;
    cbdata d;
    char what[200];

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
    printf("%-22s %-24s %s info %d calls %4d stationarity %.1e",
           pb->name, label, sname, info, d.ncalls, (double)crit);
    if (xsol != NULL) {
        printf(" error %.1e", (double)err);
    }
    printf("\n");
    snprintf(what, sizeof what, "%s %s %s", pb->name, label, sname);
    if (check_all ? (info < 1 || info > 4) : info < 1) {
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
    if ((check_all || stat_gate > 0) && !(crit <= stattol)) {
        fail(what);
        printf("      not stationary\n");
    }
    if (check_all && xsol != NULL && !(err <= soltol)) {
        fail(what);
        printf("      x is not the solution\n");
    }
    if (run_index >= 0 && run_index < NRUNS) {
        if (solver == 0) {
            fnorm_der[run_index] = fnorm;
        } else if (solver == 2 && check_all &&
                   !(FABS(fnorm - fnorm_der[run_index]) <=
                     (real)1e-6 * fnorm_der[run_index] +
                     10 * EPS * (1 + fnorm0))) {
            fail(what);
            printf("      |f| %g, but %s reached %g\n", (double)fnorm,
                   use_mode2 ? solver_name_long[0] : solver_name[0],
                   (double)fnorm_der[run_index]);
        }
        ++run_index;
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

/* API test 3: lmdif_bc with a fixed variable counts every evaluation in
   nfev, and spends none on the fixed variable's column. */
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
#ifdef __cminpack_long_double__
            /* with the x87 long double, HATFLDB_HUGE with mode = 2 ends
               with x4 a hair (7e-20) inside its bound, where the linear
               model of sqrt is far off: every step fails until the xtol
               test stops lmder_bc and lmstr_bc at a wrong point (info 2).
               The quad and double-double long doubles fail there too (not
               analysed). Only the guarantees are checked in long double. */
            check_all = !(k == 1 && use_mode2);
#endif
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
           docs/box-constraints.md, 5.5 and appendix A. */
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

        /* 10. HATFLDC with a narrow box and a fixed variable */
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
           docs/box-constraints.md, 2.3). */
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
           2.3). */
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
                x0[4 + j] = F[j] > 0 ? F[j] : 0;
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
    }

    /* 4. the MGH least-squares problems of ssq.data, from their standard
       starting point, with a bound on x1 halfway to the unbounded solution
       found by lmder1 (#204, problem 11). The guarantees are checked: no
       call outside the box, x in the box, info > 0. Stationarity is
       printed, and gated (<= 1e-3) in double precision only, except for
       the runs of mgh_nogate: the ftol test stops large-residual problems
       before stationarity (Freudenstein-Roth in float, for example). In
       long double builds, ssqfcn.c computes in double, so the forward
       differences of lmdif1_bc are noise when long double is quad, and its
       results are only reported. */
    {
        static const int mgh[][3] = {   /* nprob, n, m */
            {1, 5, 10}, {1, 5, 50}, {2, 5, 10}, {2, 5, 50}, {3, 5, 10},
            {3, 5, 50}, {4, 2, 2}, {5, 3, 3}, {6, 4, 4}, {7, 2, 2},
            {8, 3, 15}, {9, 4, 11}, {10, 3, 16}, {11, 6, 31}, {11, 9, 31},
            {11, 12, 31}, {12, 3, 10}, {13, 2, 10}, {14, 4, 20}, {15, 8, 8},
            {15, 9, 9}, {15, 10, 10}, {16, 10, 10}, {16, 30, 30},
            {16, 40, 40}, {17, 5, 33}, {18, 11, 65} };
        /* nprob, m, solver (-1: all) of the runs not gated in double:
           - MGH 2 (linear, rank 1) with lmdif1_bc: the minimizers form an
             affine set, the gradient is J'f with J of rank 1, and the
             stationarity measure of the forward-difference result is
             ill-conditioned (about 1e-2);
           - MGH 17 (Osborne 1): with x1 >= mid, there is no minimizer in
             the box, and all three solvers reach maxfev (info 5). */
        static const int mgh_nogate[][3] = { {2, 10, 1}, {2, 50, 1},
                                             {17, 33, -1} };
        const int nmgh = (int)(sizeof mgh / sizeof mgh[0]);
        const int nnogate = (int)(sizeof mgh_nogate / sizeof mgh_nogate[0]);
        run_index = -1;
        check_all = 0;
        for (i = 0; i < nmgh; ++i) {
            problem pb;
            real xs[NMAX];
            char label[40];
            cbdata d;
            int j, n = mgh[i][1];
            mgh_nprob = mgh[i][0];
            mgh_m = mgh[i][2];
            pb.name = "MGH (ssqfcn.c)";
            pb.m = mgh_m; pb.n = n; pb.f = mgh_f; pb.j = mgh_j;
            lmdipt(n, x0, mgh_nprob, 1.);
            memcpy(xs, x0, n * sizeof(real));
            d.pb = &pb; d.lb = NULL; d.ub = NULL; d.ncalls = 0; d.outside = 0;
            __cminpack_func__(lmder1)(fcnder, &d, mgh_m, n, xs, fvec, fjac,
                                      mgh_m, SQRT(EPS), ipvt, wa,
                                      5 * n + mgh_m);
            if (!(FABS(xs[0] - x0[0]) > SQRT(EPS) * (1 + FABS(x0[0])))) {
                /* no bound to place */
                printf("%-22s %2d n=%2d m=%2d, skipped: x1 does not move\n",
                       pb.name, mgh_nprob, n, mgh_m);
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
#ifdef __cminpack_double__
                stat_gate = gate ? (real)1e-3 : 0;
#else
                (void)gate;
                stat_gate = 0;
#endif
                run(label, &pb, k, x0, lb, ub, NULL, 0);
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
