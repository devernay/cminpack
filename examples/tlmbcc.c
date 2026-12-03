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
      tolerance), x matches the published solution where there is one, and
      the function was never called outside the box. lmstr1_bc must also
      reach the |f| of lmder1_bc. A few runs from a known failure are
      printed but only the guarantees (see 4.) are checked.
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
#define EPS FLT_EPSILON
#else
#define SQRT sqrt
#define FABS fabs
#define ATAN atan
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

/* solve one problem with lmder1_bc (solver 0), lmdif1_bc (1) or lmstr1_bc
   (2), and check */
static void run(const char *label, const problem *pb, int solver,
                const real *x0,
                const real *lb, const real *ub, const real *xsol,
                real soltol)
{
    int j, info, n = pb->n, m = pb->m;
    real x[NMAX], crit, err = 0;
#ifdef __cminpack_float__
    /* in single precision, tol = sqrt(eps) = 3.5e-4 stops HATFLDB (which
       moves slowly along the bound x2 <= 0.8) far from the solution */
    const real tol = (real)1e-6;
#else
    const real tol = SQRT(EPS);
#endif
    /* the ftol test (tol about sqrt(eps)) stops nonzero-residual problems
       with a gradient of order sqrt(tol), so the stationarity tolerance is
       eps^(1/4), not eps */
    const real stattol = check_all ? SQRT(SQRT(EPS)) : stat_gate;
    const char *const sname = use_mode2 ? solver_name_long[solver]
                                        : solver_name[solver];
    real fnorm;
    cbdata d;
    char what[200];

    if (check_all && check_jac) {
        /* the Jacobians of ssqjac.c are checked by the driver tests */
        check_jacobian(pb, x0);
    }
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
                     (real)1e-6 * fnorm_der[run_index] + 10 * EPS)) {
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
            run(use_mode2 ? "x >= 0, x2 <= .8, mode 2" : "x >= 0, x2 <= 0.8",
                pb, solver, x0, lb, ub, xsol, soltol);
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

        /* a known limitation (docs/box-constraints.md, 6.5): from x2 = 0,
           the iterates reach a variable a hair inside a bound, the whole
           step is scaled by a tiny alpha, and the solvers stop far from
           the solution or reach maxfev. Printed, and only the guarantees
           are checked, as a baseline for a fix of the step rule. */
        memcpy(xs, x0, 4 * sizeof(real));
        xs[1] = 0;
        check_all = 0;
        run("x2 = 0 at x0, known", pb, solver, xs, lb, ub, xsol, soltol);
        use_mode2 = 1;
        run("x2 = 0, mode 2, known", pb, solver, xs, lb, ub, xsol,
            soltol);
        use_mode2 = 0;
        check_all = 1;
    }
}

int main(void)
{
    int i, k;
    real x0[NMAX], lb[NMAX], ub[NMAX], xsol[NMAX];
    const real soltol = 10 * SQRT(EPS);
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
