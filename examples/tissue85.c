/* Issue #85: with pivot=0, qrfac documents that wa may coincide with rdiag;
   the result must be the same as with separate arrays.
   Issue #219: with pivot=0, ipvt is not referenced and may be NULL, in the
   C and the f2c versions; the result must be the same as with an ipvt array
   (the ASan+UBSan CI job checks that NULL is not decremented). */
#include <stdio.h>
#include <string.h>
#include <cminpack.h>
#include <minpack.h>
#define real __cminpack_real__

#define M 4
#define N 3

static const real a0[M * N] = {2., 1., -1., 3., 1., 4., 2., -2., 0., -3., 5., 1.};

/* number of entries that differ (not memcmp: long double has padding) */
static int differ(const real *x, const real *y, int k)
{
    int i, d = 0;
    for (i = 0; i < k; ++i) d += x[i] != y[i];
    return d;
}

int main(void)
{
    real a1[M * N], rdiag1[N], acnorm1[N], wa1[N];
    real a2[M * N], rdiag2[N], acnorm2[N];
    int ipvt[N], i, d, failures = 0, m = M, n = N, pivot = 0, one = 1;

    memcpy(a1, a0, sizeof a0);
    __cminpack_func__(qrfac)(M, N, a1, M, 0, ipvt, N, rdiag1, acnorm1, wa1);
    memcpy(a2, a0, sizeof a0);
    __cminpack_func__(qrfac)(M, N, a2, M, 0, ipvt, N, rdiag2, acnorm2, rdiag2);

    for (i = 0; i < M * N; ++i) {
        printf("a[%2d]: separate %13.6g aliased %13.6g\n", i,
               (double)a1[i], (double)a2[i]);
        failures += a1[i] != a2[i];
    }
    for (i = 0; i < N; ++i) {
        printf("rdiag[%d]: separate %13.6g aliased %13.6g\n", i,
               (double)rdiag1[i], (double)rdiag2[i]);
        failures += rdiag1[i] != rdiag2[i] || acnorm1[i] != acnorm2[i];
    }

    /* ipvt NULL, C version: same as a1 */
    memcpy(a2, a0, sizeof a0);
    __cminpack_func__(qrfac)(M, N, a2, M, 0, NULL, 1, rdiag2, acnorm2, wa1);
    d = differ(a1, a2, M * N) + differ(rdiag1, rdiag2, N)
        + differ(acnorm1, acnorm2, N);
    printf("ipvt NULL, %s: %s\n", "C", d ? "FAIL" : "OK");
    failures += d;
    /* ipvt NULL, f2c version: same as with ipvt */
    memcpy(a1, a0, sizeof a0);
    __minpack_func__(qrfac)(&m, &n, a1, &m, &pivot, ipvt, &n, rdiag1, acnorm1,
                            wa1);
    memcpy(a2, a0, sizeof a0);
    __minpack_func__(qrfac)(&m, &n, a2, &m, &pivot, NULL, &one, rdiag2,
                            acnorm2, wa1);
    d = differ(a1, a2, M * N) + differ(rdiag1, rdiag2, N)
        + differ(acnorm1, acnorm2, N);
    printf("ipvt NULL, %s: %s\n", "f2c", d ? "FAIL" : "OK");
    failures += d;
    printf("%s\n", failures ? "FAIL" : "OK");
    return failures != 0;
}
