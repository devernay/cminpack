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

/* variable j is frozen if it has equal bounds (lb == ub), or on a bound
   with the steepest-descent direction -g pointing out of the box. */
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

/* 1 if x[j] is on a bound */
__cminpack_attr__
static int lmbc_onbound(int j, const real *x, const real *lb, const real *ub)
{
    return (lb != NULL && x[j] == lb[j]) || (ub != NULL && x[j] == ub[j]);
}

/* 1 if s[j] moves x[j], on a bound, out of the box */
__cminpack_attr__
static int lmbc_outward(int j, const real *x, const real *lb, const real *ub,
	const real *s)
{
    return (lb != NULL && x[j] == lb[j] && s[j] < 0.) ||
        (ub != NULL && x[j] == ub[j] && s[j] > 0.);
}

/* model decrease q(0) - q(v) = -g'v - |Jv|^2/2 for a step v with v[j] = 0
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
   "The Cauchy step"). Stores xc and sc = xc - x, and returns the scaled
   model decrease of sc, with gc = g'sc/fnorm^2. The condition holds for
   every small enough t if the projected path moves, so the search fails
   only if it does not (g = 0 on the variables that are not frozen) or by
   rounding: then there is no Cauchy point, xc = x, sc = 0, gc = 0, and the
   return value is 0. wa: work array of length n. */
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

/* a Givens rotation (c, s) with c a + s b = r and -s a + c b = 0, as in
   qrsolv */
__cminpack_attr__
static void lmbc_givens(real a, real b, real *c, real *s)
{
    real t;

    if (b == 0.) {
        *c = 1.;
        *s = 0.;
    } else if (fabs(b) > fabs(a)) {
        t = a / b;
        *s = (real).5 / sqrt((real).25 + (real).25 * (t * t));
        *c = *s * t;
    } else {
        t = b / a;
        *c = (real).5 / sqrt((real).25 + (real).25 * (t * t));
        *s = *c * t;
    }
}

/* rotate rows i and i + 1 of the columns k..n-1 of r, and of qtf */
__cminpack_attr__
static void lmbc_rotrows(int n, real *r, int ldr, real *qtf, int i, int k,
	real c, real s)
{
    int l;
    real t;

    for (l = k; l < n; ++l) {
        t = c * r[i + l * ldr] + s * r[i + 1 + l * ldr];
        r[i + 1 + l * ldr] = -s * r[i + l * ldr] + c * r[i + 1 + l * ldr];
        r[i + l * ldr] = t;
    }
    t = c * qtf[i] + s * qtf[i + 1];
    qtf[i + 1] = -s * qtf[i] + c * qtf[i + 1];
    qtf[i] = t;
}

/* move column a of the factorization J P = Q R to position b, with Givens
   rotations that keep R upper triangular and qtf = Q'f: R, qtf and ipvt
   become those of another factorization of the same J, with the order of
   the other columns kept. Uses the strict lower triangle of r, which is
   free at this point (qrsolv uses it as work space). wa: work array of
   length n. */
__cminpack_attr__
static void lmbc_move(int n, real *r, int ldr, int *ipvt, real *qtf,
	int a, int b, real *wa)
{
    int i, k, ia = ipvt[a];
    real c, s;

    for (i = 0; i < n; ++i) {
        wa[i] = r[i + a * ldr];
    }
    if (a < b) {
        /* shift the columns a+1..b left: each gets one element below the
           diagonal, removed by a rotation of rows k and k + 1 */
        for (k = a; k < b; ++k) {
            for (i = 0; i <= k + 1; ++i) {
                r[i + k * ldr] = r[i + (k + 1) * ldr];
            }
            ipvt[k] = ipvt[k + 1];
        }
        for (i = 0; i < n; ++i) {
            r[i + b * ldr] = i <= a ? wa[i] : (real)0.;
        }
        ipvt[b] = ia;
        for (k = a; k < b; ++k) {
            lmbc_givens(r[k + k * ldr], r[k + 1 + k * ldr], &c, &s);
            r[k + k * ldr] = c * r[k + k * ldr] + s * r[k + 1 + k * ldr];
            r[k + 1 + k * ldr] = 0.;
            lmbc_rotrows(n, r, ldr, qtf, k, k + 1, c, s);
        }
    } else if (a > b) {
        /* shift the columns b..a-1 right: column b then has elements
           below the diagonal down to row a, removed from the bottom */
        for (k = a; k > b; --k) {
            for (i = 0; i < k; ++i) {
                r[i + k * ldr] = r[i + (k - 1) * ldr];
            }
            r[k + k * ldr] = 0.;
            ipvt[k] = ipvt[k - 1];
        }
        for (i = 0; i < n; ++i) {
            r[i + b * ldr] = i <= a ? wa[i] : (real)0.;
        }
        ipvt[b] = ia;
        for (k = a; k > b; --k) {
            lmbc_givens(r[k - 1 + b * ldr], r[k + b * ldr], &c, &s);
            r[k - 1 + b * ldr] = c * r[k - 1 + b * ldr] + s * r[k + b * ldr];
            r[k + b * ldr] = 0.;
            /* the columns b+1..k-1 are zero in rows k-1 and k */
            lmbc_rotrows(n, r, ldr, qtf, k - 1, k, c, s);
        }
    }
}

/* the fraction of the model decrease of the step p that p clamped to the box
   must keep to be preferred to alpha p in lmbc_step */
#define LMBC_CLAMP .97

/* the bounded step. On input, s is the Levenberg-Marquardt step p for the
   radius deltap = min(delta, deltal), computed by lmpar from the
   factorization in fjac, ipvt and qtf with the parameter par, and x + p
   is in xs. First, while p moves a variable on a bound (and not frozen)
   outward, those variables are fixed on their bound and p is replaced by
   the LM step of the other variables, computed by lmpar for the same
   radius (and scaled back to LMBC_PMAX deltap, as in lmcore): the
   factorization is reordered to put the fixed columns last, and restored
   afterwards. The step is then shortened to stay in the box: components
   that would still move a variable on a bound outward are zeroed. The
   rest is clamped to the box if that keeps at least LMBC_CLAMP times its
   model decrease, and is otherwise scaled by the largest alpha <= 1 that
   keeps x + alpha p in the box. Points within machine precision of a
   bound are snapped onto it. If that step leaves a bound active at the
   Cauchy point, it is repaired: those components are put on their bound,
   as at the Cauchy point, and the rest is kept. The step is then kept if
   its model decrease is positive and at least 0.1 times that of the Cauchy
   step; otherwise the Cauchy step is taken (without a Cauchy point, there is no
   repair, and the step is kept if it decreases the model). On output, s
   is the step, xs = x + s, the scaled predicted reduction and directional
   derivative are in prered and dirder, and *shortened is 1 if the step is
   not p (variables fixed, clamped or scaled, zeroed components, a repair,
   or the Cauchy step), 0 otherwise. Returns |D s|. On output, fjac, ipvt and
   qtf hold a QR factorization of the same matrix, in the same column
   order: R, and the first rank(J) components of qtf, are restored up to
   rounding and the signs of their rows (lmbc_givens gives each new
   diagonal element the sign of the larger of its two inputs), so R'R is
   unchanged; the other components of qtf face zero rows of R. wab: g on
   input, then work space, the Cauchy point and step (length 3*n); wa and
   wa4: work arrays of length n. */
__cminpack_attr__
real __cminpack_func__(lmbc_step)(int n, const real *x, const real *lb, const real *ub,
	const real *diag, real delta, real deltap, real par, real *fjac,
	int ldfjac, int *ipvt, real *qtf, real fnorm, real epsmch, real *s,
	real *xs, real *prered, real *dirder, int *shortened, real *wab,
	real *wa, real *wa4)
{
    int i, j, k, jmin = -1, round, nout, nr;
    real alpha = 1., a, xj, tol, dec, decc, gv, gc, parf, dn;
    const real *g = wab;
    real *xc = wab + n, *sc = wab + 2 * n;
    real *ord = wab + n, *dc = wab + 2 * n;
    int keep, repaired;

    *shortened = 0;

/*     fix the variables on a bound that the step moves outward, and */
/*     recompute the LM step of the others, until no step moves a */
/*     variable outward. a variable fixed in a previous round has */
/*     s[j] = 0, so the fixed set only grows (at most n rounds). the */
/*     original order of the factorization is kept in wab + n, as */
/*     reals, which hold the integers 1..n exactly if n <= 2/epsmch */
/*     (2^p, p = significand bits including the implicit one; 2048 */
/*     in half precision). for a larger n, the step is not */
/*     recomputed, and the outward components are zeroed below. */

    for (round = 0; round < n && (double)n <= 2. / (double)epsmch; ++round) {
        nout = 0;
        for (j = 0; j < n; ++j) {
            if (lmbc_outward(j, x, lb, ub, s) &&
                !__cminpack_func__(lmbc_frozen)(j, x, lb, ub, g)) {
                ++nout;
            }
        }
        if (nout == 0) {
            break;
        }
        *shortened = 1;
        for (k = 0; k < n; ++k) {
            ord[k] = (real)ipvt[k];
        }
        nr = n;
        for (k = n - 1; k >= 0; --k) {
            j = ipvt[k] - 1;
            if (lmbc_onbound(j, x, lb, ub) &&
                !__cminpack_func__(lmbc_frozen)(j, x, lb, ub, g) &&
                (s[j] == 0. || lmbc_outward(j, x, lb, ub, s))) {
                lmbc_move(n, fjac, ldfjac, ipvt, qtf, k, nr - 1, wa);
                --nr;
            }
        }
        /* the LM step of the first nr columns, with lmpar called in the */
        /* order of the factorization: ipvt is the identity there, and */
        /* the scaling is in wab + 2n. xs, wa, wa4 and s are its work */
        /* space, and xs receives the step. */
        for (k = 0; k < nr; ++k) {
            dc[k] = diag[ipvt[k] - 1];
            ipvt[k] = k + 1;
        }
        parf = par;
        if (nr > 0) {
            __cminpack_func__(lmpar)(nr, fjac, ldfjac, ipvt, dc, qtf, deltap,
                                     &parf, xs, wa, wa4, s);
        }
        for (k = 0, i = 0; i < n; ++i) {
            int v = (int)ord[i], l, isfixed = 0;
            for (l = nr; l < n; ++l) {
                if (ipvt[l] == v) {
                    isfixed = 1;
                }
            }
            if (!isfixed) {
                ipvt[k++] = v;
            }
        }
        for (k = 0; k < n; ++k) {
            s[ipvt[k] - 1] = k < nr ? -xs[k] : (real)0.;
        }
        /* restore the order of the factorization */
        for (i = 0; i < n; ++i) {
            if (ipvt[i] != (int)ord[i]) {
                for (k = i + 1; ipvt[k] != (int)ord[i]; ++k) {
                }
                lmbc_move(n, fjac, ldfjac, ipvt, qtf, k, i, wa);
            }
        }
        /* the scale-back, as for p in lmcore */
        for (j = 0; j < n; ++j) {
            wa[j] = diag[j] * s[j];
        }
        dn = __cminpack_func__(enorm)(n, wa);
        if (dn > (real)LMBC_PMAX * deltap) {
            dn = (real)LMBC_PMAX * deltap / dn;
            for (j = 0; j < n; ++j) {
                s[j] *= dn;
            }
        }
    }

    for (j = 0; j < n; ++j) {
        if (s[j] != 0. && (__cminpack_func__(lmbc_frozen)(j, x, lb, ub, g) ||
            lmbc_outward(j, x, lb, ub, s))) {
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
        /* clamp p to the box instead of scaling it, if that keeps most */
        /* of its model decrease: a bound close to x then stops only its */
        /* own variable, not the whole step */
        for (j = 0; j < n; ++j) {
            xj = x[j] + s[j];
            if (lb != NULL && xj < lb[j]) {
                xj = lb[j];
            }
            if (ub != NULL && xj > ub[j]) {
                xj = ub[j];
            }
            sc[j] = xj - x[j];
        }
        dec = lmbc_decrease(n, fjac, ldfjac, ipvt, g, fnorm, s, &gv, wa);
        if (lmbc_decrease(n, fjac, ldfjac, ipvt, g, fnorm, sc, &gv, wa) >=
            (real)LMBC_CLAMP * dec) {
            alpha = 1.;     /* the loop below clamps */
            jmin = -1;
        }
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
/*     (H6 of docs/box-constraints.md, "Convergence"). the components that */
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
