/* Self-checking test of the non-finite checks of the C solvers (#215), in
   every precision. For lmder1, lmdif1, lmstr1, hybrd1 and hybrj1:
   A. a NaN function value at the starting point gives info = 0, after one
      call to the function;
   B. a Jacobian with an infinite entry at the starting point gives
      info = 0 (for lmdif1 and hybrd1, the function is finite at the
      starting point and infinite at the forward-difference points);
   C. f(x) = atan(x - 1), NaN for |x - 1| > 1.6, is solved from x0 = 2.5:
      the first step goes to about x = -0.69 (Newton on atan overshoots),
      where f is NaN; the solver must back off and still find the root
      x = 1 (not 0, where lmdif1 in x87 long double converges only
      linearly and stops at maxfev).
   For lmder1, lmstr1 and hybrj1:
   F. f(x) = cbrt(x) from its root x0 = 0, where f' is infinite: the
      solvers return the code of a zero residual, info = 4 for lmder1 and
      lmstr1, 1 for hybrj1.
   For lmder1_bc and lmstr1_bc, on a lower bound l1 = 0 where the
   derivative of sqrt(x1) is infinite:
   D. f = (sqrt(x1) + 1, x2 - 3) from x0 = (0, 0) gives info = 0 (the
      variable must not be frozen on its bound with an infinite gradient);
   E. lmder1_bc on f = (sqrt(x), x + 1) from x0 = 0 gives info = 0.
   The program exits with a nonzero status if a check fails. */

#include <math.h>
#include <stdio.h>
#include <cminpack.h>
#define real __cminpack_real__

#if defined(__cminpack_long_double__)
#define ATAN atanl
#define CBRT cbrtl
#define FABS fabsl
#define SQRT sqrtl
#elif defined(__cminpack_float__)
#define ATAN atanf
#define CBRT cbrtf
#define FABS fabsf
#define SQRT sqrtf
#else
#define ATAN atan
#define CBRT cbrt
#define FABS fabs
#define SQRT sqrt
#endif

/* case: 'A' NaN at the start, 'B' infinite Jacobian, 'C' NaN outside,
   'F' cbrt */
static int kase;
static int ncalls, nnan;

static real value(real x)
{
    if (kase == 'A') {
        return (real)NAN;
    }
    if (kase == 'B' && x != (real)1.5) {
        return (real)HUGE_VAL;  /* infinite at the difference points */
    }
    if (kase == 'C' && FABS(x - 1) > (real)1.6) {
        ++nnan;
        return (real)NAN;
    }
    if (kase == 'F') {
        return CBRT(x);
    }
    return ATAN(x - 1);
}

static real deriv(real x)
{
    real c;

    if (kase == 'B') {
        return (real)HUGE_VAL;
    }
    if (kase == 'F') {
        c = CBRT(x);
        return 1 / (3 * c * c);     /* infinite at x = 0 */
    }
    return 1 / (1 + (x - 1) * (x - 1));
}

static int fmn(void *p, int m, int n, const real *x, real *f, int iflag)
{
    (void)p; (void)m; (void)n; (void)iflag;
    ++ncalls;
    f[0] = value(x[0]);
    return 0;
}

static int fdermn(void *p, int m, int n, const real *x, real *f, real *fj,
                  int ld, int iflag)
{
    (void)p; (void)m; (void)n; (void)ld;
    ++ncalls;
    if (iflag == 1) {
        f[0] = value(x[0]);
    } else if (iflag == 2) {
        fj[0] = deriv(x[0]);
    }
    return 0;
}

static int fstr(void *p, int m, int n, const real *x, real *f, real *fjrow,
                int iflag)
{
    (void)p; (void)m; (void)n;
    ++ncalls;
    if (iflag == 1) {
        f[0] = value(x[0]);
    } else if (iflag >= 2) {
        fjrow[0] = deriv(x[0]);
    }
    return 0;
}

static int fnn(void *p, int n, const real *x, real *f, int iflag)
{
    (void)p; (void)n; (void)iflag;
    ++ncalls;
    f[0] = value(x[0]);
    return 0;
}

static int fdernn(void *p, int n, const real *x, real *f, real *fj, int ld,
                  int iflag)
{
    (void)p; (void)n; (void)ld;
    ++ncalls;
    if (iflag == 1) {
        f[0] = value(x[0]);
    } else if (iflag == 2) {
        fj[0] = deriv(x[0]);
    }
    return 0;
}

/* D and E: f = (sqrt(x1) + 1, x2 - 3) if n = 2, (sqrt(x1), x1 + 1) if
   n = 1, with m = 2. */
static void fbc(int n, const real *x, real *f)
{
    f[0] = SQRT(x[0]) + (n == 2 ? 1 : 0);
    f[1] = n == 2 ? x[1] - 3 : x[0] + 1;
}

/* row i of the Jacobian of fbc; d sqrt(x1)/dx1 is infinite at x1 = 0 */
static void fbcrow(int n, int i, const real *x, real *row)
{
    if (i == 0) {
        row[0] = (real)0.5 / SQRT(x[0]);
        if (n == 2) {
            row[1] = 0;
        }
    } else {
        row[0] = n == 2 ? 0 : 1;
        if (n == 2) {
            row[1] = 1;
        }
    }
}

static int fbcder(void *p, int m, int n, const real *x, real *f, real *fj,
                  int ld, int iflag)
{
    int i, j;
    real row[2];

    (void)p;
    if (iflag == 1) {
        fbc(n, x, f);
    } else if (iflag == 2) {
        for (i = 0; i < m; ++i) {
            fbcrow(n, i, x, row);
            for (j = 0; j < n; ++j) {
                fj[i + j * ld] = row[j];
            }
        }
    }
    return 0;
}

static int fbcstr(void *p, int m, int n, const real *x, real *f, real *fjrow,
                  int iflag)
{
    (void)p; (void)m;
    if (iflag == 1) {
        fbc(n, x, f);
    } else if (iflag >= 2) {
        fbcrow(n, iflag - 2, x, fjrow);
    }
    return 0;
}

static const char *const name[5] = { "lmder1", "lmdif1", "lmstr1", "hybrd1",
                                     "hybrj1" };

static int solve(int solver, real *x)
{
    real f[1], fj[1], wa[64];
    int iwa[1];
    const real tol = (real)1e-6;

    switch (solver) {
    case 0:
        return __cminpack_func__(lmder1)(fdermn, NULL, 1, 1, x, f, fj, 1, tol,
                                         iwa, wa, 64);
    case 1:
        return __cminpack_func__(lmdif1)(fmn, NULL, 1, 1, x, f, tol, iwa, wa,
                                         64);
    case 2:
        return __cminpack_func__(lmstr1)(fstr, NULL, 1, 1, x, f, fj, 1, tol,
                                         iwa, wa, 64);
    case 3:
        return __cminpack_func__(hybrd1)(fnn, NULL, 1, x, f, tol, wa, 64);
    default:
        return __cminpack_func__(hybrj1)(fdernn, NULL, 1, x, f, fj, 1, tol,
                                         wa, 64);
    }
}

int main(void)
{
    int solver, info, nfail = 0;
    real x[1];

    real xbc[2], fbcv[2], fjbc[4], wabc[64];
    int ipvtbc[2];
    const real lb[2] = { 0, -10 }, ub[2] = { 10, 10 };

    for (solver = 0; solver < 5; ++solver) {
        /* A: NaN at the starting point */
        kase = 'A';
        x[0] = (real)1.5;
        ncalls = 0;
        info = solve(solver, x);
        printf("%-6s NaN at the start:        info %d, %d call(s)\n",
               name[solver], info, ncalls);
        if (info != 0 || ncalls != 1) {
            printf("FAIL: expected info 0 after 1 call\n");
            ++nfail;
        }

        /* B: infinite Jacobian at the starting point */
        kase = 'B';
        x[0] = (real)1.5;
        ncalls = 0;
        info = solve(solver, x);
        printf("%-6s infinite Jacobian:       info %d, %d call(s)\n",
               name[solver], info, ncalls);
        if (info != 0) {
            printf("FAIL: expected info 0\n");
            ++nfail;
        }

        /* C: NaN outside |x - 1| <= 1.6, reached by the first step */
        kase = 'C';
        x[0] = (real)2.5;
        ncalls = 0;
        nnan = 0;
        info = solve(solver, x);
        printf("%-6s NaN on the first step:   info %d, x = %.3g, %d NaN "
               "value(s)\n", name[solver], info, (double)x[0], nnan);
        if (info < 1 || info > 4 || !(FABS(x[0] - 1) <= (real)1e-4) ||
            nnan == 0) {
            printf("FAIL: expected convergence to 1 after a NaN step\n");
            ++nfail;
        }

        /* F: infinite derivative at the root x0 = 0 (the user-supplied
           Jacobian solvers only) */
        if (solver == 0 || solver == 2 || solver == 4) {
            kase = 'F';
            x[0] = 0;
            info = solve(solver, x);
            printf("%-6s infinite f' at the root: info %d\n", name[solver],
                   info);
            if (info != (solver == 4 ? 1 : 4)) {
                printf("FAIL: expected info %d\n", solver == 4 ? 1 : 4);
                ++nfail;
            }
        }
    }

    /* D: infinite gradient on the bound x1 = 0, nonzero residual */
    for (solver = 0; solver < 2; ++solver) {
        xbc[0] = 0;
        xbc[1] = 0;
        info = solver == 0 ?
            __cminpack_func__(lmder1_bc)(fbcder, NULL, 2, 2, xbc, lb, ub,
                                         fbcv, fjbc, 2, (real)1e-6, ipvtbc,
                                         wabc, 64) :
            __cminpack_func__(lmstr1_bc)(fbcstr, NULL, 2, 2, xbc, lb, ub,
                                         fbcv, fjbc, 2, (real)1e-6, ipvtbc,
                                         wabc, 64);
        printf("%s_bc infinite gradient on a bound: info %d\n",
               name[solver == 0 ? 0 : 2], info);
        if (info != 0) {
            printf("FAIL: expected info 0\n");
            ++nfail;
        }
    }

    /* E: f = (sqrt(x), x + 1) on the bound x = 0: J'f is NaN */
    xbc[0] = 0;
    info = __cminpack_func__(lmder1_bc)(fbcder, NULL, 2, 1, xbc, lb, ub, fbcv,
                                        fjbc, 2, (real)1e-6, ipvtbc, wabc, 64);
    printf("lmder1_bc NaN gradient on a bound:      info %d\n", info);
    if (info != 0) {
        printf("FAIL: expected info 0\n");
        ++nfail;
    }

    if (nfail != 0) {
        printf("%d checks FAILED\n", nfail);
        return 1;
    }
    printf("all checks passed\n");
    return 0;
}
