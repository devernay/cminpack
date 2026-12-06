/*
 * Self-checking test for the branch order of enorm (issue #210).
 *
 * enorm puts each component in one of three buckets: middle band
 * (rdwarf < |x| < rgiant/n), small (<= rdwarf) or large (the rest, including
 * Inf and NaN). It tests the middle band first, as MINPACK and the f2c enorm_
 * do, because Apple clang turns the order "large first" into conditional
 * selects that compute the four divisions for every component. The order must
 * not change the result: this test compares enorm and enorm_ with ref_enorm,
 * a copy of the previous loop, which tested the large components first, on
 * many vectors: random vectors in the middle band, a few large n, vectors at
 * rdwarf and rgiant/n +-3 ulps, the whole exponent range including
 * subnormals, zeros, +-Inf and NaN, also combined with large and small
 * components, and vectors of only small or only large components, which
 * rescale their sum many times.
 *
 * The three functions do the same operations in the same order, but a
 * compiler may fuse a multiply-add in one and not in another (FMA
 * contraction, #235), so the norms are compared within tol(n) (below), a
 * relative difference of (2n + 5) eps, from the error bound of the
 * three-bucket algorithm. They are compared exactly (value and sign of
 * zero; NaN by class) where no rounding can differ: zero and non-finite
 * norms, n = 1 (the norm is |x[0]|), and the "exact" family, built so that
 * no multiply-add rounds. The exact family checks the boundary tests and
 * the summation order (bucket boundaries, reassociation, partial sums); the
 * other families check that the error stays within its bound. The program
 * prints, per family, the largest
 * difference seen in units of eps*|norm| (one such unit is 1 to 2 ulps), and
 * exits with a non-zero status on any failure.
 *
 * With USE_BLAS, enorm is the BLAS nrm2, so only enorm_ is compared.
 *
 * With excess precision (FLT_EVAL_METHOD says that expressions of type real
 * are evaluated in a wider type, as with x87 floating point), a sum kept in a
 * wider register skips roundings, and values may be compared before they
 * are rounded to real, so the exact comparisons do not hold: the failures
 * are printed and the exit status is 0. Half precision is not tested (the
 * program exits with 0).
 *
 * Usage: tenormfast [scale]   (scale multiplies the number of vectors,
 * default 2)
 */
#ifdef __cminpack_half__
#include <stdio.h>
int main(void)
{
    printf("tenormfast: half precision is not tested, skipped\n");
    return 0;
}
#else /* !__cminpack_half__ */
#include <stdio.h>
#include <stdlib.h>
#include <float.h>
#include <math.h>
#include <cminpack.h>
#include <minpack.h>
#define real __cminpack_real__

/* the rdwarf and rgiant constants of src/enorm.c and src/f2c/enorm_.c */
#if defined(__cminpack_long_double__)
#if LDBL_MAX_EXP == 16384
#define RDWARF (2.245696932951581572e-2465l)
#define RGIANT (1.090748135619415929e+2465l)
#else
#define RDWARF (sqrtl(LDBL_MIN*1.5l)*10.l)
#define RGIANT (sqrtl(LDBL_MAX)*0.1l)
#endif
#define FABS(x) fabsl(x)
#define SQRT(x) sqrtl(x)
#define NEXTAFTER(x, y) nextafterl(x, y)
#define LDEXP(x, e) ldexpl(x, e)
#define MANT_DIG LDBL_MANT_DIG
#define MIN_EXP LDBL_MIN_EXP
#define MAX_EXP LDBL_MAX_EXP
#define HUGEVAL HUGE_VALL
#elif defined(__cminpack_float__)
#define RDWARF (1.327871072777421e-18f)
#define RGIANT (1.844674297419792e+18f)
#define FABS(x) fabsf(x)
#define SQRT(x) sqrtf(x)
#define NEXTAFTER(x, y) nextafterf(x, y)
#define LDEXP(x, e) ldexpf(x, e)
#define MANT_DIG FLT_MANT_DIG
#define MIN_EXP FLT_MIN_EXP
#define MAX_EXP FLT_MAX_EXP
#define HUGEVAL HUGE_VALF
#else
#define RDWARF (1.82691291192569e-153)
#define RGIANT (1.34078079299426e+153)
#define FABS(x) fabs(x)
#define SQRT(x) sqrt(x)
#define NEXTAFTER(x, y) nextafter(x, y)
#define LDEXP(x, e) ldexp(x, e)
#define MANT_DIG DBL_MANT_DIG
#define MIN_EXP DBL_MIN_EXP
#define MAX_EXP DBL_MAX_EXP
#define HUGEVAL HUGE_VAL
#endif

/* 1 if the norm of a 1-vector is |x[0]| exactly: sqrt(x*x) rounds to |x| in
   IEEE formats, but not always in IBM double-double (long double on
   ppc64le), where the three functions still agree exactly */
#if defined(__cminpack_long_double__) && LDBL_MANT_DIG == 106
#define N1_IS_ABS 0
#else
#define N1_IS_ABS 1
#endif

/* 1 if expressions of type real are evaluated in a wider type */
#if !defined(FLT_EVAL_METHOD) || defined(__cminpack_long_double__)
#define EXCESS_PRECISION 0
#elif defined(__cminpack_float__)
#define EXCESS_PRECISION (FLT_EVAL_METHOD != 0)
#else
#define EXCESS_PRECISION (FLT_EVAL_METHOD != 0 && FLT_EVAL_METHOD != 1)
#endif

/* MINPACK's three-bucket enorm, as src/enorm.c computed it before #210: the
   large components were tested first, then the small ones */
static real ref_enorm(int n, const real *x)
{
    real ret_val, d1;
    int i;
    real s1, s2, s3, xabs, x1max, x3max, agiant;

    s1 = 0.;
    s2 = 0.;
    s3 = 0.;
    x1max = 0.;
    x3max = 0.;
    agiant = RGIANT / (real)n;
    for (i = 0; i < n; ++i) {
        xabs = FABS(x[i]);
        if (xabs >= agiant) {
            if (xabs > x1max) {
                d1 = x1max / xabs;
                s1 = 1 + s1 * (d1 * d1);
                x1max = xabs;
            } else {
                d1 = xabs / x1max;
                s1 += d1 * d1;
            }
        } else if (xabs <= RDWARF) {
            if (xabs > x3max) {
                d1 = x3max / xabs;
                s3 = 1 + s3 * (d1 * d1);
                x3max = xabs;
            } else if (xabs != 0.) {
                d1 = xabs / x3max;
                s3 += d1 * d1;
            }
        } else {
            s2 += xabs * xabs;
        }
    }
    if (s1 != 0.) {
        ret_val = x1max * SQRT(s1 + (s2 / x1max) / x1max);
    } else if (s2 != 0.) {
        if (s2 >= x3max) {
            ret_val = SQRT(s2 * (1 + (x3max / s2) * (x3max * s3)));
        } else {
            ret_val = SQRT(x3max * ((s2 / x3max) + (x3max * s3)));
        }
    } else {
        ret_val = x3max * SQRT(s3);
    }
    return ret_val;
}

/* xorshift64: deterministic on every platform */
static unsigned long long rng_state = 0x9E3779B97F4A7C15ULL;
static unsigned long long rnd(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}
/* uniform integer in [lo, hi] */
static int irand(int lo, int hi)
{
    return lo + (int)(rnd() % (unsigned long long)(hi - lo + 1));
}
/* v with a random sign */
static real sgn(real v)
{
    return (rnd() & 1) ? -v : v;
}
/* random mantissa in [1, 2] with full precision, random sign */
static real mant(void)
{
    real m = (real)1 + LDEXP((real)(rnd() >> 11), -53);
    if (MANT_DIG > 53) {
        m += LDEXP((real)(rnd() >> 11), -106);
    }
    return sgn(m);
}
static int log2i(real v)
{
    int e;
#if defined(__cminpack_long_double__)
    (void)frexpl(v, &e);
#elif defined(__cminpack_float__)
    (void)frexpf(v, &e);
#else
    (void)frexp(v, &e);
#endif
    return e - 1;
}
/* v stepped k ulps (k may be negative) */
static real step(real v, int k)
{
    for (; k > 0; --k) {
        v = NEXTAFTER(v, HUGEVAL);
    }
    for (; k < 0; ++k) {
        v = NEXTAFTER(v, (real)0);
    }
    return v;
}

/* random mantissa in [1, 2) with MANT_DIG/2 bits, random sign: the product
   of two such numbers is exact */
static real halfmant(void)
{
    const int bits = MANT_DIG / 2 - 1; /* after the leading 1 */
    return sgn((real)1 + LDEXP((real)(rnd() >> (64 - bits)), -bits));
}

/* families of vectors, with their counts of vectors and failures, and the
   largest difference seen */
enum { MIDDLE, EXPONENTS, MIXED, SPECIAL, BOUNDARY, EDGE, EXACT, RESCALE,
       LARGE, NFAMILY };
static const char *const family_name[NFAMILY] = {
    "middle", "exponents", "mixed", "special", "boundary", "edge", "exact",
    "rescale", "large"
};
static long nvec[NFAMILY], nfail[NFAMILY];
static double maxdiff[NFAMILY];

/* Tolerance on the relative difference of two norms of n-vectors, in units
   of eps (the difference between 1 and the next real; u = eps/2 is the unit
   roundoff).

   ref_enorm, enorm and enorm_ do the same operations in the same order, but
   a compiler may fuse a*b + c into a multiply-add in one of them and not in
   another, which skips the rounding of a*b. That changes the roundings that
   follow, and when the components are nearly equal (the edge family), the
   sums of the two functions can round the other way at every addition in a
   binade: the difference then grows with n (with gcc 16 on arm64, 3.15 eps
   for n = 65 in long double), so no constant tolerance is safe.

   The three functions take the same branches and compute the same
   d1 = x1max/xabs or xabs/x1max (x3max for the small components): a
   quotient of two components, correctly rounded and never fused, also in
   ref_enorm, which is built with the flags of the test. Compare each
   function with exact arithmetic on those same d1, to first order, with
   |fl(a op b) - a op b| <= u |a op b|:
   - the middle sum rounds a term at most n times (x*x, then at most n-1
     additions);
   - the scaled sums of the small and large components round a term at most
     3 times per later component (d1*d1, s1*(d1*d1) and 1 + ... when the
     later component is a new maximum, else the addition of d1*d1), and a new
     term twice (d1*d1 and s1 + ...): at most 3n roundings;
   - combining the sums adds at most 5 roundings, so the argument of the
     square root has a relative error of at most (3n + 5)u;
   - the square root halves it, then rounds, and the scaling by x1max or
     x3max rounds: (1.5n + 4.5)u per function.
   (Underflows only add absolute errors far below these, and reldiff
   measures subnormal norms in units of the smallest subnormal.) Two
   functions thus differ by at most (1.5n + 4.5) eps; tol(n) = 2n + 5 leaves
   a margin for the second-order terms.

   Two cases are outside this bound: -ffast-math or -freciprocal-math, which
   may divide by an approximate reciprocal, so that d1 differs between the
   functions (no build in this repository uses them); and excess precision
   (x87), where d1 can stay in a wider register, which is informational
   (see the header comment).

   gcc 16 on arm64, which contracts enorm and enorm_ but not ref_enorm when
   the test is built without optimization, gives at most 1.3 eps (double),
   1.8 eps (float) and 3.15 eps (long double) here (#235). Moving rdwarf or
   rgiant/n to the wrong bucket (the mutations of #221) changes the norm by
   at most 8.5 eps, below tol(n), except rdwarf in the large bucket, which
   can overflow: the exact family catches all three. */
static double tol(int n)
{
    return 2.0 * n + 5;
}

/* the relative difference of a and r in units of eps; for a subnormal r, the
   unit is the smallest subnormal */
static double reldiff(real a, real r)
{
    real scale = FABS(r);
    const real tiny = LDEXP((real)1, MIN_EXP - 1); /* smallest normal */
    if (scale < tiny) {
        scale = tiny;
    }
    return (double)(FABS(a - r) / (scale * LDEXP((real)1, 1 - MANT_DIG)));
}

static int same(real a, real b)
{
    if (isnan(a) || isnan(b)) {
        return isnan(a) && isnan(b);
    }
    return a == b && !signbit(a) == !signbit(b);
}

/* 1 if the norm a of an n-vector agrees with the reference r: exactly if
   exact, or if r is zero or not finite, else within tol(n) */
static int agree(int family, int n, int exact, real a, real r)
{
    double d;
    if (r == 0 || !isfinite(r) || !isfinite(a)) {
        return same(a, r);
    }
    d = reldiff(a, r);
    if (d > maxdiff[family]) {
        maxdiff[family] = d;
    }
    return exact ? same(a, r) : d <= tol(n);
}

static void check(int family, int n, const real *x)
{
    real r = ref_enorm(n, x);
#ifndef USE_BLAS
    real c = __cminpack_func__(enorm)(n, x);
#else
    real c = r; /* enorm is the BLAS nrm2 */
#endif
    real f = __minpack_func__(enorm)(&n, x);
    /* for n = 1 no rounding can differ, and the norm is |x[0]| (see
       N1_IS_ABS) */
    const int exact = (n == 1 || family == EXACT);
    ++nvec[family];
    if (!agree(family, n, exact, c, r) || !agree(family, n, exact, f, r) ||
        (N1_IS_ABS && n == 1 && !same(r, FABS(x[0])))) {
        if (++nfail[family] <= 3) {
            printf("FAIL %s n=%d: three-bucket %.21Lg, "
                   "enorm %.21Lg (%.2f eps), enorm_ %.21Lg (%.2f eps)\n",
                   family_name[family], n,
                   (long double)r, (long double)c, reldiff(c, r),
                   (long double)f, reldiff(f, r));
        }
    }
}

#define NMAX 70000
static real x[NMAX];

/* component of magnitude 2^e*[1,2] with e in [elo, ehi] */
static real mid(int elo, int ehi)
{
    return LDEXP(mant(), irand(elo, ehi));
}

int main(int argc, char **argv)
{
    static const int bsizes[] = {1, 2, 3, 5, 10, 40, 65, 100, 1000};
    static const int lsizes[] = {1000, 4096, 65537};
    int scale = argc > 1 ? atoi(argv[1]) : 2;
    int n, i, j, k, rep, b, f;
    long ntot = 0, nftot = 0;
    double dmax = 0;
#ifdef USE_BLAS
    const char *const blas_note = ", enorm_ only: enorm is the BLAS nrm2";
#else
    const char *const blas_note = "";
#endif
    /* exponents of the middle band (rdwarf < |x| < rgiant/n for n <= 100) */
    const int edwarf = log2i(RDWARF) + 1;
    const int egiant = log2i(RGIANT / (real)NMAX) - 1;
    /* whole exponent range, subnormals included */
    const int emin = MIN_EXP - MANT_DIG;
    const int emax = MAX_EXP - 1;

    if (scale < 1) {
        scale = 1;
    }
    for (n = 1; n <= 100; ++n) {
        /* a large component (>= rgiant/n), and a small non-zero one */
        const real big = step(RGIANT / (real)n, irand(0, 3)) * (real)irand(1, 4);
        const real small = step(RDWARF, -irand(0, 3)) / (real)irand(1, 4);
        /* random vectors in the middle band: moderate and full range */
        for (rep = 0; rep < 150 * scale; ++rep) {
            int full = rep & 1;
            for (i = 0; i < n; ++i) {
                x[i] = full ? mid(edwarf, egiant) : mid(-20, 20);
            }
            check(MIDDLE, n, x);
        }
        /* the whole exponent range, subnormals included */
        for (rep = 0; rep < 50 * scale; ++rep) {
            for (i = 0; i < n; ++i) {
                x[i] = LDEXP(mant(), irand(emin, emax));
            }
            check(EXPONENTS, n, x);
        }
        /* middle vectors with a few components anywhere in the range */
        for (rep = 0; rep < 100 * scale; ++rep) {
            for (i = 0; i < n; ++i) {
                x[i] = mid(-20, 20);
            }
            for (k = irand(1, 3); k > 0; --k) {
                x[irand(0, n - 1)] = LDEXP(mant(), irand(emin, emax));
            }
            check(MIXED, n, x);
        }
        /* zeros, +-Inf, NaN, and NaN with a large, small or infinite
           component, in either order (the result must be NaN) */
        for (rep = 0; rep < 90 * scale; ++rep) {
            int kind = rep % 9;
            for (i = 0; i < n; ++i) {
                x[i] = (kind == 0) ? (real)0 : mid(-20, 20);
            }
            for (k = irand(1, 2); k > 0 && kind != 0 && kind < 6; --k) {
                j = irand(0, n - 1);
                switch (kind) {
                case 1: x[j] = sgn((real)0); break;
                case 2: x[j] = HUGEVAL; break;
                case 3: x[j] = -HUGEVAL; break;
                case 4: x[j] = (real)NAN; break;
                default: x[j] = (rnd() & 1) ? (real)NAN : LDEXP(mant(), emin + irand(0, MANT_DIG)); break;
                }
            }
            if (kind >= 6 && n >= 2) {
                j = irand(0, n - 1);
                k = (j + irand(1, n - 1)) % n;
                x[j] = (real)NAN;
                x[k] = sgn(kind == 6 ? big : kind == 7 ? small : HUGEVAL);
            }
            check(SPECIAL, n, x);
        }
    }
    /* NaN with a large, infinite, small or zero component, in both orders */
    {
        const real v[] = {
            RGIANT / 2, -RGIANT / 2, HUGEVAL, -HUGEVAL, RDWARF / 2, (real)0
        };
        for (b = 0; b < (int)(sizeof v / sizeof v[0]); ++b) {
            x[0] = v[b];
            x[1] = (real)NAN;
            check(SPECIAL, 2, x);
            x[0] = (real)NAN;
            x[1] = v[b];
            check(SPECIAL, 2, x);
        }
    }
    for (b = 0; b < (int)(sizeof bsizes / sizeof bsizes[0]); ++b) {
        const real agiant = RGIANT / (real)bsizes[b];
        n = bsizes[b];
        for (k = -3; k <= 3; ++k) {
            /* components at rdwarf and rgiant/n, +-3 ulps, among moderate
               middle-band components */
            for (rep = 0; rep < 40 * scale; ++rep) {
                int which = rep % 4;
                for (i = 0; i < n; ++i) {
                    x[i] = mid(-20, 20);
                }
                if (which == 0 || which == 2) {
                    x[irand(0, n - 1)] = sgn(step(RDWARF, k));
                }
                if (which == 1 || which == 2) {
                    x[irand(0, n - 1)] = sgn(step(agiant, k));
                }
                if (which == 3) {
                    /* only boundary values */
                    for (i = 0; i < n; ++i) {
                        x[i] = sgn(step((rnd() & 1) ? RDWARF : agiant, irand(-3, 3)));
                    }
                }
                check(BOUNDARY, n, x);
            }
            /* components just inside the middle band (1 to 3 ulps), and one
               at rdwarf or rgiant/n +-3 ulps: nearly equal components,
               where the roundings of two functions can differ at every
               addition. A wrong boundary test changes these norms by less
               than tol(n): only the exact family catches it */
            for (rep = 0; rep < 20 * scale; ++rep) {
                const int at_dwarf = rep & 1;
                for (i = 0; i < n; ++i) {
                    x[i] = sgn(at_dwarf ? step(RDWARF, irand(1, 3))
                                        : step(agiant, -irand(1, 3)));
                }
                x[irand(0, n - 1)] = sgn(step(at_dwarf ? RDWARF : agiant, k));
                check(EDGE, n, x);
            }
        }
    }
    /* exact family: a component at rdwarf or rgiant/n +-1 ulp, first, and
       n-1 middle-band components with MANT_DIG/2-bit mantissas next to that
       boundary. Their squares are exact, so fusing s2 += xabs*xabs changes
       nothing; the boundary component is either in the middle band, where
       s2 is still 0, or alone in its bucket, where s1 or s3 is 1 exactly;
       the norm is then computed by x1max*sqrt(s1 + s2/x1max/x1max),
       sqrt(s2*(1 + 0)) or sqrt(x3max*(s2/x3max + x3max*1)), where no product
       rounds. So no rounding can differ, and the norms are compared exactly:
       this is what shows rdwarf moved to the middle band. */
    for (b = 1; b < (int)(sizeof bsizes / sizeof bsizes[0]); ++b) {
        const real agiant = RGIANT / (real)bsizes[b];
        n = bsizes[b];
        for (k = -1; k <= 1; ++k) {
            for (rep = 0; rep < 40 * scale; ++rep) {
                const int at_dwarf = rep & 1;
                x[0] = sgn(step(at_dwarf ? RDWARF : agiant, k));
                for (i = 1; i < n; ++i) {
                    x[i] = LDEXP(halfmant(), at_dwarf
                                 ? log2i(RDWARF) + irand(1, 3)
                                 : log2i(agiant) - irand(1, 3));
                }
                check(EXACT, n, x);
            }
        }
    }
    /* rescale family: n components all <= rdwarf, or all >= rgiant/n, over
       four binades in random order, so that each new maximum rescales the
       sum s3 or s1 */
    for (b = 1; b < (int)(sizeof bsizes / sizeof bsizes[0]); ++b) {
        const real agiant = RGIANT / (real)bsizes[b];
        n = bsizes[b];
        for (rep = 0; rep < 40 * scale; ++rep) {
            const int at_dwarf = rep & 1;
            for (i = 0; i < n; ++i) {
                x[i] = LDEXP(mant(), at_dwarf ? log2i(RDWARF) - irand(1, 4)
                                              : log2i(agiant) + irand(1, 4));
            }
            check(RESCALE, n, x);
        }
    }
    /* a few large n */
    for (b = 0; b < (int)(sizeof lsizes / sizeof lsizes[0]); ++b) {
        n = lsizes[b];
        for (rep = 0; rep < 4 * scale; ++rep) {
            for (i = 0; i < n; ++i) {
                x[i] = (rep & 1) ? mid(edwarf, egiant) : mid(-20, 20);
            }
            check(LARGE, n, x);
            /* the same vector with one small and one large component */
            x[irand(0, n - 1)] = step(RDWARF, irand(-3, 3));
            check(LARGE, n, x);
            x[irand(0, n - 1)] = sgn(step(RGIANT / (real)n, irand(-3, 3)));
            check(LARGE, n, x);
        }
    }
    for (f = 0; f < NFAMILY; ++f) {
        printf("%-10s %7ld vectors, %5ld failures, max difference %.2f eps\n",
               family_name[f], nvec[f], nfail[f], maxdiff[f]);
        ntot += nvec[f];
        nftot += nfail[f];
        if (maxdiff[f] > dmax) {
            dmax = maxdiff[f];
        }
    }
    printf("%ld vectors, %ld failures, max difference %.2f eps (tolerance "
           "(2n + 5) eps, exact where no rounding can differ)%s\n", ntot,
           nftot, dmax, blas_note);
#if EXCESS_PRECISION
    printf("expressions are evaluated with excess precision (FLT_EVAL_METHOD "
           "%d): the failures are not errors\n", (int)FLT_EVAL_METHOD);
    return 0;
#else
    return nftot != 0;
#endif
}
#endif /* !__cminpack_half__ */
