#include "cminpack.h"
#include <math.h>
#include "cminpackP.h"

/* lmcore is the iteration of lmder and lmdif (internal, declared in
   cminpackP.h). It is lmder's code, with the calls to the user function
   replaced by two callbacks, so that lmdif can share it:
   - fcn(data, m, n, x, fvec, iflag) evaluates the functions (iflag = 1) or
     lets the user print the iterates (iflag = 0);
   - jac(data, m, n, x, fvec, fjac, ldfjac, wa) computes the Jacobian at x,
     where fvec (input) holds the function values at x, used by finite
     differences, and wa (length m) is a work array.
   njev counts the calls to jac. jac_nfev is the number of function
   evaluations per call to jac, added to nfev (n for lmdif, 0 for lmder, and
   0 for lmdif_bc, whose jac adds its evaluations to nfev itself).
   lb, ub and wab are NULL, except for lmder_bc and lmdif_bc, where lb and ub
   are the bounds (one may be NULL), x is in the box, and wab is a work array
   of length 3*n; the bounded steps are in the lmbc_* functions below.
   The documentation below is that of lmder (at the end of this file). */

/* Helpers for the bounded iteration of lmder_bc and lmdif_bc (lmcore with
   lb or ub not NULL). lb (ub) NULL means no lower (upper) bound, and an
   element may be -HUGE_VAL (HUGE_VAL) for no bound on one variable. g is the
   gradient J'f of the half sum of squares, d the scaling diag. The method
   is described in https://github.com/devernay/cminpack/issues/204. */

/* lmbc_check: check the bounds and the starting point of lmder_bc and
   lmdif_bc (internal, declared in cminpackP.h). Returns -1 if some x[j] is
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
static int lmbc_frozen(int j, const real *x, const real *lb, const real *ub,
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

/* the generalized Cauchy point xc = P(x - t D^-2 g), the projection on the
   box of the scaled steepest-descent path, for the first t = t0, t0/2, ...
   with m(xc - x) - m(0) <= 0.1 g'(xc - x), where t0 = delta/|D^-1 g| keeps
   |D (xc - x)| <= delta. Stores xc and sc = xc - x, and returns the scaled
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
    real t, xj, dec;

    for (j = 0; j < n; ++j) {
        wa[j] = g[j] / diag[j];
    }
    t = __cminpack_func__(enorm)(n, wa);
    if (t > 0.) {
        t = delta / t;
        for (k = 0; k < LMBC_MAXHALF; ++k, t *= (real).5) {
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
   machine precision of a bound are snapped onto it. That step is kept if its
   model decrease is at least 0.1 times that of the Cauchy step, and if it
   keeps the bounds active at the Cauchy point; otherwise the Cauchy step is
   taken (without a Cauchy point, the step is kept if it decreases the
   model). On output, s is the step, xs = x + s, the scaled predicted
   reduction and directional derivative are in prered and dirder, and
   *shortened is 1 if the step is not p (alpha < 1, zeroed components, or
   the Cauchy step), 0 otherwise. Returns |D s|. wab: g on input, then the
   Cauchy point and step (length 3*n); wa: work array of length n. */
__cminpack_attr__
static real lmbc_step(int n, const real *x, const real *lb, const real *ub,
	const real *diag, real delta, const real *fjac, int ldfjac,
	const int *ipvt, real fnorm, real epsmch, real *s, real *xs,
	real *prered, real *dirder, int *shortened, real *wab, real *wa)
{
    int j, jmin = -1;
    real alpha = 1., a, xj, tol, dec, decc, gv, gc;
    const real *g = wab;
    real *xc = wab + n, *sc = wab + 2 * n;
    int keep;

    *shortened = 0;
    for (j = 0; j < n; ++j) {
        if (s[j] != 0. && (lmbc_frozen(j, x, lb, ub, g) ||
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

/*     the safeguard: compare with the generalized Cauchy step. */

    decc = lmbc_cauchy(n, x, lb, ub, diag, g, delta, fjac, ldfjac, ipvt,
                       fnorm, xc, sc, &gc, wa);
    keep = dec > 0. && dec >= (real).1 * decc;
    for (j = 0; keep && decc > 0. && j < n; ++j) {
        if (((lb != NULL && xc[j] == lb[j]) || (ub != NULL && xc[j] == ub[j]))
            && xs[j] != xc[j]) {
            keep = 0;
        }
    }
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

__cminpack_attr__
int __cminpack_func__(lmcore)(cminpack_lmcore_fcn fcn, cminpack_lmcore_jac jac,
	void *data, int jac_nfev, int m, int n, real *x,
	real *fvec, real *fjac, int ldfjac, real ftol,
	real xtol, real gtol, int maxfev, real *
	diag, int mode, real factor, int nprint,
	int *nfev, int *njev, int *ipvt, real *qtf, 
	real *wa1, real *wa2, real *wa3, real *wa4, const real *lb,
	const real *ub, real *wab)
{
    /* Initialized data */

#define p1 ((real).1)
#define p5 ((real).5)
#define p25 ((real).25)
#define p75 .75
#define p0001 1e-4

    /* System generated locals */
    real d1, d2;

    /* Local variables */
    int i, j, l;
    real par, sum;
    int iter;
    real temp, temp1, temp2;
    int iflag;
    real delta = 0.;
    real ratio;
    real fnorm, gnorm, pnorm, xnorm = 0., fnorm1, actred, dirder, 
	    epsmch, prered;
    int info;
    const int bounded = (lb != NULL || ub != NULL);
    real prered_bc = 0., dirder_bc = 0.;
    int shortened = 0;

/*     ********** */

/*     subroutine lmder */

/*     the purpose of lmder is to minimize the sum of the squares of */
/*     m nonlinear functions in n variables by a modification of */
/*     the levenberg-marquardt algorithm. the user must provide a */
/*     subroutine which calculates the functions and the jacobian. */

/*     the subroutine statement is */

/*       subroutine lmder(fcn,m,n,x,fvec,fjac,ldfjac,ftol,xtol,gtol, */
/*                        maxfev,diag,mode,factor,nprint,info,nfev, */
/*                        njev,ipvt,qtf,wa1,wa2,wa3,wa4) */

/*     where */

/*       fcn is the name of the user-supplied subroutine which */
/*         calculates the functions and the jacobian. fcn must */
/*         be declared in an external statement in the user */
/*         calling program, and should be written as follows. */

/*         subroutine fcn(m,n,x,fvec,fjac,ldfjac,iflag) */
/*         integer m,n,ldfjac,iflag */
/*         double precision x(n),fvec(m),fjac(ldfjac,n) */
/*         ---------- */
/*         if iflag = 1 calculate the functions at x and */
/*         return this vector in fvec. do not alter fjac. */
/*         if iflag = 2 calculate the jacobian at x and */
/*         return this matrix in fjac. do not alter fvec. */
/*         ---------- */
/*         return */
/*         end */

/*         the value of iflag should not be changed by fcn unless */
/*         the user wants to terminate execution of lmder. */
/*         in this case set iflag to a negative integer. */

/*       m is a positive integer input variable set to the number */
/*         of functions. */

/*       n is a positive integer input variable set to the number */
/*         of variables. n must not exceed m. */

/*       x is an array of length n. on input x must contain */
/*         an initial estimate of the solution vector. on output x */
/*         contains the final estimate of the solution vector. */

/*       fvec is an output array of length m which contains */
/*         the functions evaluated at the output x. */

/*       fjac is an output m by n array. the upper n by n submatrix */
/*         of fjac contains an upper triangular matrix r with */
/*         diagonal elements of nonincreasing magnitude such that */

/*                t     t           t */
/*               p *(jac *jac)*p = r *r, */

/*         where p is a permutation matrix and jac is the final */
/*         calculated jacobian. column j of p is column ipvt(j) */
/*         (see below) of the identity matrix. the lower trapezoidal */
/*         part of fjac contains information generated during */
/*         the computation of r. */

/*       ldfjac is a positive integer input variable not less than m */
/*         which specifies the leading dimension of the array fjac. */

/*       ftol is a nonnegative input variable. termination */
/*         occurs when both the actual and predicted relative */
/*         reductions in the sum of squares are at most ftol. */
/*         therefore, ftol measures the relative error desired */
/*         in the sum of squares. */

/*       xtol is a nonnegative input variable. termination */
/*         occurs when the relative error between two consecutive */
/*         iterates is at most xtol. therefore, xtol measures the */
/*         relative error desired in the approximate solution. */

/*       gtol is a nonnegative input variable. termination */
/*         occurs when the cosine of the angle between fvec and */
/*         any column of the jacobian is at most gtol in absolute */
/*         value. therefore, gtol measures the orthogonality */
/*         desired between the function vector and the columns */
/*         of the jacobian. */

/*       maxfev is a positive integer input variable. termination */
/*         occurs when the number of calls to fcn with iflag = 1 */
/*         has reached maxfev. */

/*       diag is an array of length n. if mode = 1 (see */
/*         below), diag is internally set. if mode = 2, diag */
/*         must contain positive entries that serve as */
/*         multiplicative scale factors for the variables. */

/*       mode is an integer input variable. if mode = 1, the */
/*         variables will be scaled internally. if mode = 2, */
/*         the scaling is specified by the input diag. other */
/*         values of mode are equivalent to mode = 1. */

/*       factor is a positive input variable used in determining the */
/*         initial step bound. this bound is set to the product of */
/*         factor and the euclidean norm of diag*x if nonzero, or else */
/*         to factor itself. in most cases factor should lie in the */
/*         interval (.1,100.).100. is a generally recommended value. */

/*       nprint is an integer input variable that enables controlled */
/*         printing of iterates if it is positive. in this case, */
/*         fcn is called with iflag = 0 at the beginning of the first */
/*         iteration and every nprint iterations thereafter and */
/*         immediately prior to return, with x, fvec, and fjac */
/*         available for printing. fvec and fjac should not be */
/*         altered. if nprint is not positive, no special calls */
/*         of fcn with iflag = 0 are made. */

/*       info is an integer output variable. if the user has */
/*         terminated execution, info is set to the (negative) */
/*         value of iflag. see description of fcn. otherwise, */
/*         info is set as follows. */

/*         info = 0  improper input parameters. */

/*         info = 1  both actual and predicted relative reductions */
/*                   in the sum of squares are at most ftol. */

/*         info = 2  relative error between two consecutive iterates */
/*                   is at most xtol. */

/*         info = 3  conditions for info = 1 and info = 2 both hold. */

/*         info = 4  the cosine of the angle between fvec and any */
/*                   column of the jacobian is at most gtol in */
/*                   absolute value. */

/*         info = 5  number of calls to fcn with iflag = 1 has */
/*                   reached maxfev. */

/*         info = 6  ftol is too small. no further reduction in */
/*                   the sum of squares is possible. */

/*         info = 7  xtol is too small. no further improvement in */
/*                   the approximate solution x is possible. */

/*         info = 8  gtol is too small. fvec is orthogonal to the */
/*                   columns of the jacobian to machine precision. */

/*       nfev is an integer output variable set to the number of */
/*         calls to fcn with iflag = 1. */

/*       njev is an integer output variable set to the number of */
/*         calls to fcn with iflag = 2. */

/*       ipvt is an integer output array of length n. ipvt */
/*         defines a permutation matrix p such that jac*p = q*r, */
/*         where jac is the final calculated jacobian, q is */
/*         orthogonal (not stored), and r is upper triangular */
/*         with diagonal elements of nonincreasing magnitude. */
/*         column j of p is column ipvt(j) of the identity matrix. */

/*       qtf is an output array of length n which contains */
/*         the first n elements of the vector (q transpose)*fvec. */

/*       wa1, wa2, and wa3 are work arrays of length n. */

/*       wa4 is a work array of length m. */

/*     subprograms called */

/*       user-supplied ...... fcn */

/*       minpack-supplied ... dpmpar,enorm,lmpar,qrfac */

/*       fortran-supplied ... dabs,dmax1,dmin1,dsqrt,mod */

/*     argonne national laboratory. minpack project. march 1980. */
/*     burton s. garbow, kenneth e. hillstrom, jorge j. more */

/*     ********** */

/*     epsmch is the machine precision. */

    epsmch = __cminpack_func__(dpmpar)(1);

    info = 0;
    iflag = 0;
    *nfev = 0;
    *njev = 0;

/*     check the input parameters for errors. */

    if (n <= 0 || m < n || ldfjac < m || ftol < 0. || xtol < 0. || 
	    gtol < 0. || maxfev <= 0 || factor <= 0.) {
	goto TERMINATE;
    }
    if (mode == 2) {
        for (j = 0; j < n; ++j) {
            if (diag[j] <= 0.) {
                goto TERMINATE;
            }
        }
    }

/*     evaluate the function at the starting point */
/*     and calculate its norm. */

    iflag = fcn(data, m, n, x, fvec, 1);
    *nfev = 1;
    if (iflag < 0) {
	goto TERMINATE;
    }
    fnorm = __cminpack_func__(enorm)(m, fvec);

/*     initialize levenberg-marquardt parameter and iteration counter. */

    par = 0.;
    iter = 1;

/*     beginning of the outer loop. */

    for (;;) {

/*        calculate the jacobian matrix. */

        iflag = jac(data, m, n, x, fvec, fjac, ldfjac, wa4);
        ++(*njev);
        *nfev += jac_nfev;
        if (iflag < 0) {
            goto TERMINATE;
        }

/*        if requested, call fcn to enable printing of iterates. */

        if (nprint > 0) {
            iflag = 0;
            if ((iter - 1) % nprint == 0) {
                iflag = fcn(data, m, n, x, fvec, 0);
            }
            if (iflag < 0) {
                goto TERMINATE;
            }
        }

/*        with bounds, compute the gradient and freeze the variables */
/*        that it pushes against their bound (lmbc_frozen). */

        if (bounded) {
            for (j = 0; j < n; ++j) {
                sum = 0.;
                for (i = 0; i < m; ++i) {
                    sum += fjac[i + j * ldfjac] * fvec[i];
                }
                wab[j] = sum;
            }
            for (j = 0; j < n; ++j) {
                if (lmbc_frozen(j, x, lb, ub, wab)) {
                    for (i = 0; i < m; ++i) {
                        fjac[i + j * ldfjac] = 0.;
                    }
                }
            }
        }

/*        compute the qr factorization of the jacobian. */

        __cminpack_func__(qrfac)(m, n, fjac, ldfjac, TRUE_, ipvt, n,
              wa1, wa2, wa3);

/*        on the first iteration and if mode is 1, scale according */
/*        to the norms of the columns of the initial jacobian. */

        if (iter == 1) {
            if (mode != 2) {
                for (j = 0; j < n; ++j) {
                    diag[j] = wa2[j];
                    if (wa2[j] == 0.) {
                        diag[j] = 1.;
                    }
                }
            }

/*        on the first iteration, calculate the norm of the scaled x */
/*        and initialize the step bound delta. */

            for (j = 0; j < n; ++j) {
                wa3[j] = diag[j] * x[j];
            }
            xnorm = __cminpack_func__(enorm)(n, wa3);
            delta = factor * xnorm;
            if (delta == 0.) {
                delta = factor;
            }
        }

/*        form (q transpose)*fvec and store the first n components in */
/*        qtf. */

        for (i = 0; i < m; ++i) {
            wa4[i] = fvec[i];
        }
        for (j = 0; j < n; ++j) {
            if (fjac[j + j * ldfjac] != 0.) {
                sum = 0.;
                for (i = j; i < m; ++i) {
                    sum += fjac[i + j * ldfjac] * wa4[i];
                }
                temp = -sum / fjac[j + j * ldfjac];
                for (i = j; i < m; ++i) {
                    wa4[i] += fjac[i + j * ldfjac] * temp;
                }
            }
            fjac[j + j * ldfjac] = wa1[j];
            qtf[j] = wa4[j];
        }

/*        compute the norm of the scaled gradient. */

        gnorm = 0.;
        if (fnorm != 0.) {
            for (j = 0; j < n; ++j) {
                l = ipvt[j]-1;
                if (wa2[l] != 0.) {
                    sum = 0.;
                    for (i = 0; i <= j; ++i) {
                        sum += fjac[i + j * ldfjac] * (qtf[i] / fnorm);
                    }
                    /* Computing MAX */
                    d1 = fabs(sum / wa2[l]);
                    gnorm = max(gnorm,d1);
                }
            }
        }

/*        test for convergence of the gradient norm. */

        if (gnorm <= gtol) {
            info = 4;
        }
        if (info != 0) {
            goto TERMINATE;
        }

/*        rescale if necessary. */

        if (mode != 2) {
            for (j = 0; j < n; ++j) {
                /* Computing MAX */
                d1 = diag[j], d2 = wa2[j];
                diag[j] = max(d1,d2);
            }
        }

/*        beginning of the inner loop. */

        do {

/*           determine the levenberg-marquardt parameter. */

            __cminpack_func__(lmpar)(n, fjac, ldfjac, ipvt, diag, qtf, delta,
                  &par, wa1, wa2, wa3, wa4);

/*           store the direction p and x + p. calculate the norm of p. */

            for (j = 0; j < n; ++j) {
                wa1[j] = -wa1[j];
                wa2[j] = x[j] + wa1[j];
                wa3[j] = diag[j] * wa1[j];
            }
            pnorm = __cminpack_func__(enorm)(n, wa3);

/*           on the first iteration, adjust the initial step bound. */

            if (iter == 1) {
                delta = min(delta,pnorm);
            }

/*           with bounds, take a step that stays in the box (lmbc_step). */

            if (bounded) {
                pnorm = lmbc_step(n, x, lb, ub, diag, delta, fjac, ldfjac,
                                  ipvt, fnorm, epsmch, wa1, wa2, &prered_bc,
                                  &dirder_bc, &shortened, wab, wa3);
            }

/*           evaluate the function at x + p and calculate its norm. */

            iflag = fcn(data, m, n, wa2, wa4, 1);
            ++(*nfev);
            if (iflag < 0) {
                goto TERMINATE;
            }
            fnorm1 = __cminpack_func__(enorm)(m, wa4);

/*           compute the scaled actual reduction. */

            actred = -1.;
            if (p1 * fnorm1 < fnorm) {
                /* Computing 2nd power */
                d1 = fnorm1 / fnorm;
                actred = 1 - d1 * d1;
            }

/*           compute the scaled predicted reduction and */
/*           the scaled directional derivative. */

            for (j = 0; j < n; ++j) {
                wa3[j] = 0.;
                l = ipvt[j]-1;
                temp = wa1[l];
                for (i = 0; i <= j; ++i) {
                    wa3[i] += fjac[i + j * ldfjac] * temp;
                }
            }
            temp1 = __cminpack_func__(enorm)(n, wa3) / fnorm;
            temp2 = (sqrt(par) * pnorm) / fnorm;
            prered = temp1 * temp1 + temp2 * temp2 / p5;
            dirder = -(temp1 * temp1 + temp2 * temp2);

/*           with bounds, use those of the step taken (lmbc_step). */

            if (bounded) {
                prered = prered_bc;
                dirder = dirder_bc;
            }

/*           compute the ratio of the actual to the predicted */
/*           reduction. */

            ratio = 0.;
            if (prered != 0.) {
                ratio = actred / prered;
            }

/*           update the step bound. */

            if (ratio <= p25) {
                if (actred >= 0.) {
                    temp = p5;
                } else {
                    temp = p5 * dirder / (dirder + p5 * actred);
                }
                if (p1 * fnorm1 >= fnorm || temp < p1) {
                    temp = p1;
                }
                /* Computing MIN */
                d1 = pnorm / p1;
                delta = temp * min(delta,d1);
                par /= temp;
            } else {
                if (par == 0. || ratio >= p75) {
                    /* with bounds, a step shortened by lmbc_step must */
                    /* not shrink delta */
                    if (!(bounded && shortened) || pnorm / p5 > delta) {
                        delta = pnorm / p5;
                    }
                    par = p5 * par;
                }
            }

/*           test for successful iteration. */

            if (ratio >= p0001) {

/*           successful iteration. update x, fvec, and their norms. */

                for (j = 0; j < n; ++j) {
                    x[j] = wa2[j];
                    wa2[j] = diag[j] * x[j];
                }
                for (i = 0; i < m; ++i) {
                    fvec[i] = wa4[i];
                }
                xnorm = __cminpack_func__(enorm)(n, wa2);
                fnorm = fnorm1;
                ++iter;
            }

/*           tests for convergence. */

            if (fabs(actred) <= ftol && prered <= ftol && p5 * ratio <= 1.) {
                info = 1;
            }
            if (delta <= xtol * xnorm) {
                info = 2;
            }
            if (fabs(actred) <= ftol && prered <= ftol && p5 * ratio <= 1. && info == 2) {
                info = 3;
            }
            if (info != 0) {
                goto TERMINATE;
            }

/*           tests for termination and stringent tolerances. */

            if (*nfev >= maxfev) {
                info = 5;
            }
            if (fabs(actred) <= epsmch && prered <= epsmch && p5 * ratio <= 1.) {
                info = 6;
            }
            if (delta <= epsmch * xnorm) {
                info = 7;
            }
            if (gnorm <= epsmch) {
                info = 8;
            }
            if (info != 0) {
                goto TERMINATE;
            }

/*           end of the inner loop. repeat if iteration unsuccessful. */

        } while (ratio < p0001);

/*        end of the outer loop. */

    }
TERMINATE:

/*     termination, either normal or user imposed. */

    if (iflag < 0) {
	info = iflag;
    }
    if (nprint > 0) {
	fcn(data, m, n, x, fvec, 0);
    }
    return info;

/*     last card of subroutine lmder. */

} /* lmcore_ */

/* lmder: lmcore with the user function, which also computes the Jacobian. In
   the CUDA port, the user function is the device function fcnder_mn, not an
   argument. */

typedef struct {
#ifndef __CUDACC__
    cminpack_funcder_mn fcnder_mn;
#endif
    void *p;
    real *fjac;   /* fcnder_mn also receives fjac when iflag is 0 or 1 */
    int ldfjac;
} lmder_data;

__cminpack_attr__
static int lmder_fcn(void *data, int m, int n, const real *x, real *fvec,
	int iflag)
{
    lmder_data *d = (lmder_data *)data;
#ifndef __CUDACC__
    cminpack_funcder_mn fcnder_mn = d->fcnder_mn;
#endif

    return fcnder_mn(d->p, m, n, x, fvec, d->fjac, d->ldfjac, iflag);
}

__cminpack_attr__
static int lmder_jac(void *data, int m, int n, real *x, real *fvec,
	real *fjac, int ldfjac, real *wa)
{
    lmder_data *d = (lmder_data *)data;
#ifndef __CUDACC__
    cminpack_funcder_mn fcnder_mn = d->fcnder_mn;
#endif

    (void)wa;
    return fcnder_mn(d->p, m, n, x, fvec, fjac, ldfjac, 2);
}

__cminpack_attr__
int __cminpack_func__(lmder)(__cminpack_decl_fcnder_mn__ void *p, int m, int n, real *x,
	real *fvec, real *fjac, int ldfjac, real ftol,
	real xtol, real gtol, int maxfev, real *
	diag, int mode, real factor, int nprint,
	int *nfev, int *njev, int *ipvt, real *qtf,
	real *wa1, real *wa2, real *wa3, real *wa4)
{
    lmder_data data;

#ifndef __CUDACC__
    data.fcnder_mn = fcnder_mn;
#endif
    data.p = p;
    data.fjac = fjac;
    data.ldfjac = ldfjac;
    return __cminpack_func__(lmcore)(lmder_fcn, lmder_jac, &data, 0, m, n,
	x, fvec, fjac, ldfjac, ftol, xtol, gtol, maxfev, diag, mode, factor,
	nprint, nfev, njev, ipvt, qtf, wa1, wa2, wa3, wa4, NULL, NULL, NULL);
} /* lmder_ */

/* lmder_bc: lmder with bounds lb <= x <= ub (see cminpack.h). */

__cminpack_attr__
int __cminpack_func__(lmder_bc)(__cminpack_decl_fcnder_mn__ void *p, int m,
	int n, real *x, const real *lb, const real *ub, real *fvec,
	real *fjac, int ldfjac, real ftol, real xtol, real gtol, int maxfev,
	real *diag, int mode, real factor, int nprint, int *nfev, int *njev,
	int *ipvt, real *qtf, real *wa1, real *wa2, real *wa3, real *wa4,
	real *wab)
{
    lmder_data data;
    int finite;

    *nfev = 0;
    *njev = 0;
    finite = __cminpack_func__(lmbc_check)(n, x, lb, ub);
    if (finite < 0 || (finite && wab == NULL)) {
        return 0;
    }
#ifndef __CUDACC__
    data.fcnder_mn = fcnder_mn;
#endif
    data.p = p;
    data.fjac = fjac;
    data.ldfjac = ldfjac;
    return __cminpack_func__(lmcore)(lmder_fcn, lmder_jac, &data, 0, m, n,
	x, fvec, fjac, ldfjac, ftol, xtol, gtol, maxfev, diag, mode, factor,
	nprint, nfev, njev, ipvt, qtf, wa1, wa2, wa3, wa4,
	finite ? lb : NULL, finite ? ub : NULL, finite ? wab : NULL);
} /* lmder_bc */
