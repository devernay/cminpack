#include "cminpack.h"
#include <math.h>
#include "cminpackP.h"

/* lmdif: lmcore (in lmder.c) with a Jacobian approximated by forward
   differences (fdjac2). In the CUDA port, the user function is the device
   function fcn_mn, not an argument. */

typedef struct {
#ifndef __CUDACC__
    cminpack_func_mn fcn_mn;
#endif
    void *p;
    real epsfcn;
} lmdif_data;

__cminpack_attr__
static int lmdif_fcn(void *data, int m, int n, const real *x, real *fvec,
	int iflag)
{
    lmdif_data *d = (lmdif_data *)data;
#ifndef __CUDACC__
    cminpack_func_mn fcn_mn = d->fcn_mn;
#endif

    return fcn_mn(d->p, m, n, x, fvec, iflag);
}

__cminpack_attr__
static int lmdif_jac(void *data, int m, int n, real *x, real *fvec,
	real *fjac, int ldfjac, real *wa)
{
    lmdif_data *d = (lmdif_data *)data;
#ifndef __CUDACC__
    cminpack_func_mn fcn_mn = d->fcn_mn;
#endif

    return __cminpack_func__(fdjac2)(__cminpack_param_fcn_mn__ d->p, m, n, x,
	fvec, fjac, ldfjac, d->epsfcn, wa);
}

__cminpack_attr__
int __cminpack_func__(lmdif)(__cminpack_decl_fcn_mn__ void *p, int m, int n, real *x, 
	real *fvec, real ftol, real xtol, real
	gtol, int maxfev, real epsfcn, real *diag, int
	mode, real factor, int nprint, int *
	nfev, real *fjac, int ldfjac, int *ipvt, real *
	qtf, real *wa1, real *wa2, real *wa3, real *
	wa4)
{
    lmdif_data data;
    int njev;   /* counted by lmcore, not returned by lmdif */

/*     ********** */

/*     subroutine lmdif */

/*     the purpose of lmdif is to minimize the sum of the squares of */
/*     m nonlinear functions in n variables by a modification of */
/*     the levenberg-marquardt algorithm. the user must provide a */
/*     subroutine which calculates the functions. the jacobian is */
/*     then calculated by a forward-difference approximation. */

/*     the subroutine statement is */

/*       subroutine lmdif(fcn,m,n,x,fvec,ftol,xtol,gtol,maxfev,epsfcn, */
/*                        diag,mode,factor,nprint,info,nfev,fjac, */
/*                        ldfjac,ipvt,qtf,wa1,wa2,wa3,wa4) */

/*     where */

/*       fcn is the name of the user-supplied subroutine which */
/*         calculates the functions. fcn must be declared */
/*         in an external statement in the user calling */
/*         program, and should be written as follows. */

/*         subroutine fcn(m,n,x,fvec,iflag) */
/*         integer m,n,iflag */
/*         double precision x(n),fvec(m) */
/*         ---------- */
/*         calculate the functions at x and */
/*         return this vector in fvec. */
/*         ---------- */
/*         return */
/*         end */

/*         the value of iflag should not be changed by fcn unless */
/*         the user wants to terminate execution of lmdif. */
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
/*         occurs when the number of calls to fcn is at least */
/*         maxfev by the end of an iteration. */

/*       epsfcn is an input variable used in determining a suitable */
/*         step length for the forward-difference approximation. this */
/*         approximation assumes that the relative errors in the */
/*         functions are of the order of epsfcn. if epsfcn is less */
/*         than the machine precision, it is assumed that the relative */
/*         errors in the functions are of the order of the machine */
/*         precision. */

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
/*         interval (.1,100.). 100. is a generally recommended value. */

/*       nprint is an integer input variable that enables controlled */
/*         printing of iterates if it is positive. in this case, */
/*         fcn is called with iflag = 0 at the beginning of the first */
/*         iteration and every nprint iterations thereafter and */
/*         immediately prior to return, with x and fvec available */
/*         for printing. if nprint is not positive, no special calls */
/*         of fcn with iflag = 0 are made. */

/*       info is an integer output variable. if the user has */
/*         terminated execution, info is set to the (negative) */
/*         value of iflag. see description of fcn. otherwise, */
/*         info is set as follows. */

/*         info = 0  improper input parameters, or (cminpack) a */
/*                   non-finite function value at the starting */
/*                   point, or at a forward-difference point */
/*                   (a non-finite jacobian) with a nonzero */
/*                   residual; see cminpack.h. */

/*         info = 1  both actual and predicted relative reductions */
/*                   in the sum of squares are at most ftol. */

/*         info = 2  relative error between two consecutive iterates */
/*                   is at most xtol. */

/*         info = 3  conditions for info = 1 and info = 2 both hold. */

/*         info = 4  the cosine of the angle between fvec and any */
/*                   column of the jacobian is at most gtol in */
/*                   absolute value. */

/*         info = 5  number of calls to fcn has reached or */
/*                   exceeded maxfev. */

/*         info = 6  ftol is too small. no further reduction in */
/*                   the sum of squares is possible. */

/*         info = 7  xtol is too small. no further improvement in */
/*                   the approximate solution x is possible. */

/*         info = 8  gtol is too small. fvec is orthogonal to the */
/*                   columns of the jacobian to machine precision. */

/*       nfev is an integer output variable set to the number of */
/*         calls to fcn. */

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

/*       minpack-supplied ... dpmpar,enorm,fdjac2,lmpar,qrfac */

/*       fortran-supplied ... dabs,dmax1,dmin1,dsqrt,mod */

/*     argonne national laboratory. minpack project. march 1980. */
/*     burton s. garbow, kenneth e. hillstrom, jorge j. more */

/*     ********** */

#ifndef __CUDACC__
    data.fcn_mn = fcn_mn;
#endif
    data.p = p;
    data.epsfcn = epsfcn;
    return __cminpack_func__(lmcore)(lmdif_fcn, lmdif_jac, &data, n, m, n,
	x, fvec, fjac, ldfjac, ftol, xtol, gtol, maxfev, diag, mode, factor,
	nprint, nfev, &njev, ipvt, qtf, wa1, wa2, wa3, wa4, NULL, NULL, NULL);

/*     last card of subroutine lmdif. */

} /* lmdif_ */

/* lmdif_bc: lmdif with bounds lb <= x <= ub (see cminpack.h). The function
   is never evaluated outside the box: lmcore keeps its trial points in the
   box, and lmdif_bc_jac takes each difference step towards the inside. */

typedef struct {
    lmdif_data d;   /* first, so that lmdif_fcn can be used */
    const real *lb, *ub;
    int *nfev;      /* lmdif_bc_jac adds its evaluations to *nfev */
} lmdif_bc_data;

/* the point x[j] + h of the difference step for variable j, taken towards
   the inside of the box: if x[j] + h is above ub[j], the step is -h, and if
   the box is narrower than h on both sides, the step goes to the farther
   bound. */
__cminpack_attr__
static real lmdif_bc_point(real xj, real h, real lb, real ub)
{
    if (xj + h > ub) {
        if (xj - h >= lb) {
            h = -h;
        } else if (ub - xj >= xj - lb) {
            h = ub - xj;
        } else {
            h = lb - xj;
        }
    }
    xj += h;
    if (xj < lb) {
        xj = lb;
    }
    if (xj > ub) {
        xj = ub;
    }
    return xj;
}

/* fdjac2 with bounds. A variable with equal bounds (lb[j] == ub[j]) gets a
   zero column without evaluating fcn_mn. Column j divides by the actual step
   xj - x[j], which may differ from h (rounding, or a step clamped to the
   box). If |x[j]| < 1 and the step h = eps |x[j]| changed no f_i by more
   than 10 rounding errors of the largest residual (10 epsmch max |f_i|),
   the column is mostly rounding
   noise, or zero: this happens when a step onto a bound leaves x[j] tiny,
   and would stop lmcore at a wrong point. The column is then computed again
   once, with h = eps. Every evaluation is added to *d->nfev. */
__cminpack_attr__
static int lmdif_bc_jac(void *data, int m, int n, real *x, real *fvec,
	real *fjac, int ldfjac, real *wa)
{
    lmdif_bc_data *d = (lmdif_bc_data *)data;
    const real lbinf = -HUGE_VAL, ubinf = HUGE_VAL;
    const real *lb = d->lb, *ub = d->ub;
#ifndef __CUDACC__
    cminpack_func_mn fcn_mn = d->d.fcn_mn;
#endif
    real h, eps, temp, xj, xprev, lbj, ubj, epsmch, fvmax = 0.;
    int i, j, iflag, retry, lost;

    epsmch = __cminpack_func__(dpmpar)(1);
    eps = sqrt((max(d->d.epsfcn,epsmch)));
    for (i = 0; i < m; ++i) {
        temp = fabs(fvec[i]);
        fvmax = max(fvmax, temp);
    }
    for (j = 0; j < n; ++j) {
        temp = x[j];
        lbj = lb != NULL ? lb[j] : lbinf;
        ubj = ub != NULL ? ub[j] : ubinf;
        if (lbj == ubj) {
            for (i = 0; i < m; ++i) {
                fjac[i + j * ldfjac] = 0.;
            }
            continue;
        }
        h = eps * fabs(temp);
        if (h == 0.) {
            h = eps;
        }
        xj = lmdif_bc_point(temp, h, lbj, ubj);
        for (retry = 0; ; retry = 1) {
            x[j] = xj;
            iflag = fcn_mn(d->d.p, m, n, x, wa, 2);
            ++*d->nfev;
            x[j] = temp;
            if (iflag < 0) {
                return iflag;
            }
            h = xj - temp;
            for (i = 0; i < m; ++i) {
                fjac[i + j * ldfjac] = (wa[i] - fvec[i]) / h;
            }
            lost = !retry && fabs(temp) < 1.;
            for (i = 0; lost && i < m; ++i) {
                /* relative to the largest residual: a residual that is
                   itself tiny (f_i = x_j) must not count as a change */
                lost = fabs(wa[i] - fvec[i]) <= 10 * epsmch * fvmax;
            }
            xprev = xj;
            if (lost) {
                xj = lmdif_bc_point(temp, eps, lbj, ubj);
            }
            if (!lost || xj == xprev) {
                break;
            }
        }
    }
    return 0;
}

__cminpack_attr__
int __cminpack_func__(lmdif_bc)(__cminpack_decl_fcn_mn__ void *p, int m,
	int n, real *x, const real *lb, const real *ub, real *fvec, real ftol,
	real xtol, real gtol, int maxfev, real epsfcn, real *diag, int mode,
	real factor, int nprint, int *nfev, real *fjac, int ldfjac, int *ipvt,
	real *qtf, real *wa1, real *wa2, real *wa3, real *wa4, real *wab)
{
    lmdif_bc_data data;
    int finite;
    int njev;   /* counted by lmcore, not returned by lmdif_bc */

    *nfev = 0;
    finite = __cminpack_func__(lmbc_check)(n, x, lb, ub);
    if (finite < 0 || (finite && wab == NULL)) {
        return 0;
    }
#ifndef __CUDACC__
    data.d.fcn_mn = fcn_mn;
#endif
    data.d.p = p;
    data.d.epsfcn = epsfcn;
    if (!finite) {
        return __cminpack_func__(lmcore)(lmdif_fcn, lmdif_jac, &data.d, n,
            m, n, x, fvec, fjac, ldfjac, ftol, xtol, gtol, maxfev, diag, mode,
            factor, nprint, nfev, &njev, ipvt, qtf, wa1, wa2, wa3, wa4,
            NULL, NULL, NULL);
    }
    data.lb = lb;
    data.ub = ub;
    data.nfev = nfev;
    return __cminpack_func__(lmcore)(lmdif_fcn, lmdif_bc_jac, &data,
        0, m, n, x, fvec, fjac, ldfjac, ftol, xtol, gtol, maxfev,
        diag, mode, factor, nprint, nfev, &njev, ipvt, qtf, wa1, wa2, wa3,
        wa4, lb, ub, wab);
} /* lmdif_bc */
