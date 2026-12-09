#include "cminpack.h"
#include <math.h>
#include "cminpackP.h"

/* lmbc: the bounded steps of lmder_bc, lmdif_bc (in lmcore, lmder.c) and
   lmstr_bc (in lmstr.c). Internal: lmbc_check, lmbc_frozen and lmbc_step are
   declared in cminpackP.h. lb (ub) NULL means no lower (upper) bound, and an
   element may be -HUGE_VAL (HUGE_VAL) for no bound on one variable. g is the
   gradient J'f of the half sum of squares, d the scaling diag. The method
   is described in docs/box-constraints.md. */

/* lmbc_check: check the bounds and the starting point of lmder_bc,
   lmdif_bc and lmstr_bc. Returns -1 if some x[j] is
   not in [lb[j], ub[j]] (which rejects lb[j] > ub[j] and NaNs), 1 if some
   bound is finite, and 0 otherwise. */
__cminpack_attr__
int __cminpack_func__(lmbc_check)(int n, const real *x, const real *lb,
	const real *ub)
{
    int j, finite = 0;

    for (j = 0; j < n; ++j) {
        if ((lb != NULL && !(lb[j] <= x[j])) ||
            (ub != NULL && !(x[j] <= ub[j]))) {
            return -1;
        }
        if ((lb != NULL && -HUGE_VAL < lb[j]) ||
            (ub != NULL && ub[j] < HUGE_VAL)) {
            finite = 1;
        }
    }
    return finite;
}

/* variable j is frozen if it is fixed (lb == ub), or on a bound with the
   steepest-descent direction -g pointing out of the box. */
__cminpack_attr__
int __cminpack_func__(lmbc_frozen)(int j, const real *x, const real *lb, const real *ub,
	const real *g)
{
    if (lb != NULL && ub != NULL && lb[j] == ub[j]) {
        return 1;
    }
    if (lb != NULL && x[j] == lb[j] && g[j] > 0.) {
        return 1;
    }
    if (ub != NULL && x[j] == ub[j] && g[j] < 0.) {
        return 1;
    }
    return 0;
}

/* model decrease m(0) - m(v) = -g'v - |Jv|^2/2 for a step v with v[j] = 0
   on the frozen variables, scaled by 1/fnorm^2. |Jv| = |R P'v| with the QR
   factorization J P = Q R of the frozen Jacobian (R is in the upper triangle
   of fjac, P is given by ipvt). Also returns gv = g'v/fnorm^2. wa: work array
   of length n. */
__cminpack_attr__
static real lmbc_decrease(int n, const real *fjac, int ldfjac,
	const int *ipvt, const real *g, real fnorm, const real *v, real *gv,
	real *wa)
{
    int i, j;
    real temp, sum = 0.;

    for (j = 0; j < n; ++j) {
        wa[j] = 0.;
        sum += (g[j] / fnorm) * (v[j] / fnorm);
    }
    for (j = 0; j < n; ++j) {
        temp = v[ipvt[j]-1];
        for (i = 0; i <= j; ++i) {
            wa[i] += fjac[i + j * ldfjac] * temp;
        }
    }
    temp = __cminpack_func__(enorm)(n, wa) / fnorm;
    *gv = sum;
    return -sum - (real).5 * temp * temp;
}

/* the largest number of halvings of t in lmbc_cauchy (t0 divided by about
   1e18) */
#define LMBC_MAXHALF 60

/* the last try of lmbc_cauchy is t = min(t0, LMBC_LASTT/beta): the decrease
   condition holds for t <= 2 (1 - 0.1) / beta */
#define LMBC_LASTT 1.8

/* the backtracking Cauchy point xc = P(x - t D^-2 g), the projection on the
   box of the scaled steepest-descent path, for the first t = t0, t0/2, ...
   with m(xc - x) - m(0) <= 0.1 g'(xc - x), where t0 = delta/|D^-1 g| keeps
   |D (xc - x)| <= delta. If the LMBC_MAXHALF values fail (by rounding, or
   under a huge column with a small scale), t = min(t0, LMBC_LASTT/beta) is
   tried last, with beta = |R P' D^-1|_F^2 = |J D^-1|_F^2 >= |J D^-1|^2, for
   which the condition holds in exact arithmetic (docs/box-constraints.md,
   5.5). Stores xc and sc = xc - x, and returns the scaled model decrease of sc,
   with gc = g'sc/fnorm^2. The condition holds for every small enough t if
   the projected path moves, so the search fails only if it does not (g = 0
   on the variables that are not frozen) or by rounding: then there is no
   Cauchy point, xc = x, sc = 0, gc = 0, and the return value is 0. wa: work
   array of length n. */
__cminpack_attr__
static real lmbc_cauchy(int n, const real *x, const real *lb, const real *ub,
	const real *diag, const real *g, real delta, const real *fjac,
	int ldfjac, const int *ipvt, real fnorm, real *xc, real *sc, real *gc,
	real *wa)
{
    int j, k;
    real t, t0, xj, dec, beta, temp;

    for (j = 0; j < n; ++j) {
        wa[j] = g[j] / diag[j];
    }
    t = __cminpack_func__(enorm)(n, wa);
    if (t > 0.) {
        t0 = delta / t;
        for (k = 0, t = t0; k <= LMBC_MAXHALF; ++k, t *= (real).5) {
            if (k == LMBC_MAXHALF) {
                /* the last try: t = min(t0, LMBC_LASTT/beta). column j of */
                /* R is column ipvt[j] of J P. */
                beta = 0.;
                for (j = 0; j < n; ++j) {
                    temp = __cminpack_func__(enorm)(j + 1, &fjac[j * ldfjac])
                        / diag[ipvt[j]-1];
                    beta += temp * temp;
                }
                t = t0;
                if (beta > 0. && (real)LMBC_LASTT / beta < t0) {
                    t = (real)LMBC_LASTT / beta;
                }
            }
            for (j = 0; j < n; ++j) {
                xj = x[j] - t * ((g[j] / diag[j]) / diag[j]);
                if (lb != NULL && xj < lb[j]) {
                    xj = lb[j];
                }
                if (ub != NULL && xj > ub[j]) {
                    xj = ub[j];
                }
                xc[j] = xj;
                sc[j] = xj - x[j];
            }
            dec = lmbc_decrease(n, fjac, ldfjac, ipvt, g, fnorm, sc, gc, wa);
            if (*gc < 0. && dec >= -(real).1 * *gc) {
                return dec;
            }
        }
    }
    /* no Cauchy point */
    for (j = 0; j < n; ++j) {
        xc[j] = x[j];
        sc[j] = 0.;
    }
    *gc = 0.;
    return 0.;
}

/* the bounded step. On input, s is the Levenberg-Marquardt step p and x + p
   is in xs. The step is shortened to stay in the box: components that would
   move a variable on a bound outward are zeroed, the rest is scaled by the
   largest alpha <= 1 that keeps x + alpha p in the box, and points within
   machine precision of a bound are snapped onto it. If that step leaves a
   bound active at the Cauchy point, it is repaired: those components are
   put on their bound, as at the Cauchy point, and the rest is kept. The
   step is then kept if its model decrease is positive and at least 0.1
   times that of the Cauchy step; otherwise the Cauchy step is taken
   (without a Cauchy point, there is no repair, and the step is kept if it
   decreases the model). On output, s is the step, xs = x + s, the scaled
   predicted reduction and directional derivative are in prered and dirder,
   and *shortened is 1 if the step is not p (alpha < 1, zeroed components,
   a repair, or the Cauchy step), 0 otherwise. Returns |D s|. wab: g on
   input, then the Cauchy point and step (length 3*n); wa: work array of
   length n. */
__cminpack_attr__
real __cminpack_func__(lmbc_step)(int n, const real *x, const real *lb, const real *ub,
	const real *diag, real delta, const real *fjac, int ldfjac,
	const int *ipvt, real fnorm, real epsmch, real *s, real *xs,
	real *prered, real *dirder, int *shortened, real *wab, real *wa)
{
    int j, jmin = -1;
    real alpha = 1., a, xj, tol, dec, decc, gv, gc;
    const real *g = wab;
    real *xc = wab + n, *sc = wab + 2 * n;
    int keep, repaired;

    *shortened = 0;
    for (j = 0; j < n; ++j) {
        if (s[j] != 0. && (__cminpack_func__(lmbc_frozen)(j, x, lb, ub, g) ||
            (lb != NULL && x[j] == lb[j] && s[j] < 0.) ||
            (ub != NULL && x[j] == ub[j] && s[j] > 0.))) {
            s[j] = 0.;
            *shortened = 1;
        }
        if (lb != NULL && s[j] < 0.) {
            a = (lb[j] - x[j]) / s[j];
            if (a < alpha) {
                alpha = a;
                jmin = j;
            }
        }
        if (ub != NULL && s[j] > 0.) {
            a = (ub[j] - x[j]) / s[j];
            if (a < alpha) {
                alpha = a;
                jmin = j;
            }
        }
    }
    if (alpha < 1.) {
        *shortened = 1;
    }
    for (j = 0; j < n; ++j) {
        xj = x[j] + alpha * s[j];
        if (j == jmin) {
            xj = s[j] < 0. ? lb[j] : ub[j];
        }
        if (lb != NULL) {
            tol = epsmch * max(fabs(lb[j]), fabs(x[j]));
            if (xj < lb[j] || xj - lb[j] < tol) {
                xj = lb[j];
            }
        }
        if (ub != NULL) {
            tol = epsmch * max(fabs(ub[j]), fabs(x[j]));
            if (xj > ub[j] || ub[j] - xj < tol) {
                xj = ub[j];
            }
        }
        xs[j] = xj;
        s[j] = xj - x[j];
    }
    dec = lmbc_decrease(n, fjac, ldfjac, ipvt, g, fnorm, s, &gv, wa);

/*     the safeguard: compare with the backtracking Cauchy step. */

    decc = lmbc_cauchy(n, x, lb, ub, diag, g, delta, fjac, ldfjac, ipvt,
                       fnorm, xc, sc, &gc, wa);

/*     the repair: every bound active at the Cauchy point must stay active */
/*     (H6 of docs/box-constraints.md, section 6.2). the components that */
/*     leave one are set to the Cauchy point's, which is on that bound, */
/*     and the model decrease is computed again. */

    repaired = 0;
    for (j = 0; decc > 0. && j < n; ++j) {
        if (((lb != NULL && xc[j] == lb[j]) || (ub != NULL && xc[j] == ub[j]))
            && xs[j] != xc[j]) {
            xs[j] = xc[j];
            s[j] = sc[j];
            repaired = 1;
        }
    }
    if (repaired) {
        dec = lmbc_decrease(n, fjac, ldfjac, ipvt, g, fnorm, s, &gv, wa);
        *shortened = 1;
    }

/*     the decrease test (the safeguard). */

    keep = dec > 0. && dec >= (real).1 * decc;
    if (!keep) {
        for (j = 0; j < n; ++j) {
            xs[j] = xc[j];
            s[j] = sc[j];
        }
        dec = decc;
        gv = gc;
        *shortened = 1;
    }
    *prered = 2 * dec;
    *dirder = gv;
    for (j = 0; j < n; ++j) {
        wa[j] = diag[j] * s[j];
    }
    return __cminpack_func__(enorm)(n, wa);
}
