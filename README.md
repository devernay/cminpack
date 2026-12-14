C/C++ Minpack [![Ubuntu CI](https://github.com/devernay/cminpack/actions/workflows/ubuntu-cminpack-install.yaml/badge.svg)](https://github.com/devernay/cminpack/actions/workflows/ubuntu-cminpack-install.yaml) [![Windows MSVC CI](https://github.com/devernay/cminpack/actions/workflows/windows-visual-studio-cminpack-install.yaml/badge.svg)](https://github.com/devernay/cminpack/actions/workflows/windows-visual-studio-cminpack-install.yaml) [![Windows MSYS2 CI](https://github.com/devernay/cminpack/actions/workflows/msys2-cminpack-install.yaml/badge.svg)](https://github.com/devernay/cminpack/actions/workflows/msys2-cminpack-install.yaml)
==========

This is a C version of the minpack minimization package.
It has been derived from the fortran code using f2c and
some limited manual editing. Note that you need to link
against libf2c to use this version of minpack. Extern "C"
linkage permits the package routines to be called from C++.
Check http://www.netlib.org/f2c for the latest
f2c version. For general minpack info and test programs, see
the accompanying [readme.txt](readme.txt) and http://www.netlib.org/minpack/.

CMake is the standard build system:

    cmake -B build && cmake --build build

and `ctest --test-dir build` runs the tests. `CMINPACK_PRECISION` selects the
libraries built, as a list of variants: `s` (float, `cminpacks`), `d` (double,
`cminpack`), `ld` (long double, `cminpackld`), `h` (half, `cminpackh`, compiled
as C++ with the `half` type of Imath or OpenEXR 2; programs using it must be
compiled as C++ against the same Imath), `l` (double with BLAS
and LAPACK, `cminpackl`), or `all` (the default: `s`, `d`, and `ld` where long
double is wider than double), e.g. `cmake -B build "-DCMINPACK_PRECISION=s;d;ld;l"`.
`USE_BLAS` and `USE_LAPACK` make the plain libraries use BLAS and LAPACK. On
macOS, a non-CMake build of single precision with `USE_BLAS` against a BLAS
other than Accelerate (e.g. OpenBLAS) needs `-DCMINPACK_BLAS_F2C=0`. See
the project home page for the other build options (shared libraries...). A plain
[`Makefile`](Makefile) is also provided for backward compatibility: type `make` to compile
and `make install` to install in /usr/local, or modify the Makefile to suit
your needs.

After `cmake --install build`, a CMake project uses the libraries with
`find_package(CMinpack 1.3 CONFIG REQUIRED COMPONENTS d)`. Any installed 1.x
release at least as recent as the one requested is accepted
(`SameMajorVersion`). The components are the installed variants, with the
targets `cminpack::cminpacks` (`s`), `cminpack::cminpack` (`d`),
`cminpack::cminpackld` (`ld`), `cminpack::cminpackl` (`l`) and
`cminpack::cminpackh` (`h`); without `COMPONENTS`, all are loaded. Only `h`
needs Imath.

On Intel CPUs derived from Skylake (Core 6th to 10th generation, Xeon
Scalable 1st and 2nd generation), the speed of tight loops such as the one in
[`enorm`](src/enorm.c) depends on where the compiler happens to place them: a jump that
crosses a 32-byte boundary is penalized (the "JCC erratum"), and the same code
can run up to 1.8 times slower after an unrelated change elsewhere in the
library. To avoid this when building for such a CPU, add
`-Wa,-mbranches-within-32B-boundaries` (gcc with binutils 2.34 or later),
`-mbranches-within-32B-boundaries` (clang) or `/QIntel-jcc-erratum` (MSVC) to
the compiler flags, e.g. `cmake -B build -DCMAKE_C_FLAGS=-Wa,-mbranches-within-32B-boundaries`.

Manolis Lourakis -- lourakis at ics forth gr, July 2002
	Institute of Computer Science,
	Foundation for Research and Technology - Hellas
	Heraklion, Crete, Greece

Repackaging by Frederic Devernay -- frederic dot devernay at m4x dot org

The project home page is at http://devernay.github.io/cminpack

C++ bindings
------------

[`include/cminpackcpp.hpp`](include/cminpackcpp.hpp) is a header-only C++
wrapper (issue [#74](https://github.com/devernay/cminpack/issues/74)). The C API takes the user callback as a plain function
pointer plus an opaque `void *p` for user data, which a capturing lambda, a
functor, or a `std::function` cannot satisfy. The wrapper adds overloads in
namespace `cminpack` that accept **any callable** whose signature matches the C
callback minus the leading `void *p` (a lambda, a functor, a `std::function`, or
a plain function passed by name or by address); the callable is forwarded
through the `void *p` slot by a small template trampoline, so no global state
is needed. It
adds no allocation and no virtual dispatch, and the callable only has to outlive
the solver call. A `const` callable is invoked as `const`.

If the callable throws, the solver is stopped as if it returned -1, the callable
is not called again, and the exception is rethrown after the solver returns.

The wrapped entry points are `hybrd1`/[`hybrd`](src/hybrd.c) and [`hybrj1`](src/hybrj1.c) (nonlinear
equations), and `lmdif1`/[`lmdif`](src/lmdif.c), `lmder1`/[`lmder`](src/lmder.c), `lmstr1`/[`lmstr`](src/lmstr.c), and the
bounded `lmdif1_bc`/[`lmdif_bc`](src/lmdif.c), `lmder1_bc`/[`lmder_bc`](src/lmder.c) and `lmstr1_bc`/[`lmstr_bc`](src/lmstr.c)
(least squares).
Every argument after the callable is identical to the C function — you just
drop the `(fcn, p)` pair and pass your callable first:

```cpp
#include <cminpackcpp.hpp>
#include <vector>

std::vector<double> y = /* measured data */;

// signature = the C callback minus the leading void *p
auto residual = [&](int m, int n, const double *x, double *fvec, int iflag) {
    for (int i = 0; i < m; ++i)
        fvec[i] = model(x, i) - y[i];   // captures y, no global needed
    return 0;
};

int info = cminpack::lmdif1(residual, m, n, x, fvec, tol, iwa, wa, lwa);
```

A **class member function** works too, as long as it is wrapped in a callable
that supplies the instance — a lambda capturing `this` (or the object) is the
simplest, and `std::bind`/`std::function` also work. A bare pointer-to-member
(`&Class::residual`) is not itself callable, so it must be wrapped:

```cpp
struct LineModel {
    std::vector<double> y;
    int residual(int m, int n, const double *x, double *fvec, int iflag) const {
        for (int i = 0; i < m; ++i) fvec[i] = model(x, i) - y[i];
        return 0;
    }
};

LineModel obj = /* ... */;
auto cb = [&obj](int m, int n, const double *x, double *fvec, int iflag) {
    return obj.residual(m, n, x, fvec, iflag);      // supplies the instance
};
int info = cminpack::lmdif1(cb, m, n, x, fvec, tol, iwa, wa, lwa);
// std::bind is equivalent:
//   auto cb = std::bind(&LineModel::residual, &obj, _1, _2, _3, _4, _5);
```

The header is precision-agnostic: like [`cminpack.h`](include/cminpack.h) it selects the real type via
`__cminpack_real__`, so defining `__cminpack_float__` (or the long-double macro)
before including it targets that variant — link against the matching cminpack
library. A worked example exercising a capturing lambda, a stateful functor and
a `std::function` is in [`examples/tcppwrap.cpp`](examples/tcppwrap.cpp).

Parallel finite-difference Jacobian
-----------------------------------

[`lmdif`](src/lmdif.c) computes the Jacobian by forward differences, calling your function n
times one after the other. If the function is expensive and thread-safe, these
calls can run in parallel: in [`examples/tlmderfd.c`](examples/tlmderfd.c),
`fcn_fdjac` turns an `lmdif` function into an [`lmder`](src/lmder.c) function that computes
the same forward differences, one column per thread (with OpenMP), and `lmder`
finds the same solution as `lmdif`. [`examples/thybrjfd.c`](examples/thybrjfd.c)
does the same for nonlinear equations, with [`hybrd`](src/hybrd.c) and [`hybrj`](src/hybrj.c). The library
is unchanged; the application decides at runtime whether to use threads and
how many.

Testing
-------

Two test routes are available:

- **CMake / CTest** (recommended): after building, run `ctest --test-dir build`.
  This runs the standard example tests (compared against [`examples/ref/*.ref`](examples/ref)
  with the dependency-free C tool `cmpfiles`), the self-checking regression
  tests, the intensive driver programs as smoke tests (run to completion, no
  NaN), and — when Python 3 is available — the FORTRAN-reference cross-check
  (see below). Set `-DCMINPACK_CROSSCHECK=OFF` to disable that cross-check.
  The tests run for each precision built, with the names of the Makefile
  ([`tlmdifc`](examples/tlmdifc.c), `stlmdifc`, `ldtlmdifc`); the cross-check is double precision
  only.
- **Makefile**: `make check` runs the standard tests for the double, long
  double and float builds, then `make crosscheck`. The double standard tests
  are strict (a failure fails the build); the long double and float tests are
  informational. Each precision also runs the self-checking regression tests
  that CMake runs.

The cross-check ([`examples/crosscheck.py`](examples/crosscheck.py), and the CMake `crosscheck_*` tests)
is a **regression gate against the original FORTRAN MINPACK**: on the intensive
driver problems, cminpack must converge on every problem FORTRAN converges on.
It compares against committed FORTRAN reference outputs
([`examples/ref/*.fortran.ref`](examples/ref)), so **no Fortran compiler is needed**. These
are the outputs of the pure-FORTRAN drivers, regenerated with
`make -C fortran FFLAGS="-O0 -g"`, then in [`examples/`](examples)
`make lmddrv lmfdrv lmsdrv hyjdrv hybdrv chkdrv LIBSUFFIX= MINPACK=../fortran/libminpack.a FFLAGS="-O0 -g"`,
and running each driver on its [`testdata/*.data`](examples/testdata) input ([`ssq.data`](examples/testdata/ssq.data) for
`lm*drv`, [`neq.data`](examples/testdata/neq.data) for `hy*drv`, [`chkder.data`](examples/testdata/chkder.data) for `chkdrv`). Where
FORTRAN itself does not converge (the problems pushed from `10*x0`/`100*x0`
starting points), a different result is accepted — pure-C and f2c, like
different compilers, take different (equally valid) iteration paths there, for
the reasons in the next section. Iteration-count and last-digit differences
never fail the build.

**Python 3 is optional.** It is not needed to build cminpack, nor for the
standard or smoke tests (which use `cmpfiles`); only the cross-check uses it
(via [`examples/crosscheck.py`](examples/crosscheck.py) and [`examples/driver_check.py`](examples/driver_check.py)). When Python 3 is
missing, both build systems skip only that cross-check — printing a disclaimer
that coverage is incomplete — and run everything else.

Numerical differences from FORTRAN MINPACK
------------------------------------------

On the difficult test problems (the Moré/Garbow/Hillstrom functions exercised
by the intensive driver programs [`examples/*drv*`](examples)), cminpack and the original
FORTRAN MINPACK can report different iteration, function- and
Jacobian-evaluation counts, and last-digit differences in the results. **This
is expected and harmless: the problems still converge to equally valid
solutions.** Test messages reporting such differences are normal, not a sign of
a broken build.

The difficult test problems themselves are from Moré, Garbow & Hillstrom,
*Testing Unconstrained Optimization Software*, ACM TOMS 7(1):17-41 (1981)
([doi:10.1145/355934.355936](https://doi.org/10.1145/355934.355936); free
open-access technical report ANL-AMD-TM-324:
<https://www.osti.gov/servlets/purl/6650344>), and the companion Algorithm 566,
ACM TOMS 7(1):136-140 (1981)
([doi:10.1145/355934.355943](https://doi.org/10.1145/355934.355943)). They are
defined in [`examples/ssqfcn.c`](examples/ssqfcn.c) (least squares) and [`examples/vecfcn.c`](examples/vecfcn.c) (systems
of equations); the driver programs run each one from progressively harder
starting points (`x0`, `10*x0`, `100*x0`), so the hardest problems (e.g.
problem 10, the Meyer function) are deliberately pushed to non-convergence.

The differences do *not* come from the algorithm:

- [`dpmpar`](src/dpmpar.c) returns identical machine constants on both sides, so the convergence
  tolerance is the same.
- cminpack's own pure C ([`src/`](src)) is a cleaned-up rewrite of the f2c output
  ([`src/f2c/`](src/f2c)); the two agree on well-conditioned problems, but the cleanup
  regrouped some expressions, so the compiler can contract FMAs differently in
  each — meaning even these two can reach different (equally valid) results on
  the hardest driver problems.
- The dominant cause is floating-point contraction: `gcc` and `gfortran` fuse
  `a*b + c` into a fused multiply-add (FMA) at different places, so intermediate
  values differ by one unit in the last place (ULP). On ill-conditioned problems
  a single ULP early in the iteration can flip a trust-region accept/reject
  decision, and the two runs then follow different paths to (equally valid)
  results. Compiling both sides with `-ffp-contract=off` removes most of the
  divergence.

(The `enorm` scaling constants `rdwarf`/`rgiant`, which cminpack tunes to the
IEEE range rather than MINPACK's 1980 values, are a separate and minor effect:
they only change the norm of out-of-range vectors in the last bit. See
[`src/enorm.c`](src/enorm.c) for the full explanation.)

Because of this, [`examples/crosscheck.py`](examples/crosscheck.py) and the CMake `crosscheck_*` tests are
a **regression gate against the original FORTRAN MINPACK**: on the intensive
driver problems, cminpack must converge on every problem FORTRAN converges on
(compared against the committed [`examples/ref/*.fortran.ref`](examples/ref), so no Fortran
compiler is needed). Following the original MINPACK drivers, a problem is gated
only where FORTRAN converged (exit parameter `info < 5`); where FORTRAN itself
does not converge (`info >= 5`) a different result is accepted. On a gated
problem the build fails if either its own solver reports non-convergence
(`info >= 5`) or FORTRAN drove the residual to ~0 but this build did not (which
catches a genuine divergence the exit code alone would miss). Iteration-count
and last-digit differences are reported for information only and never fail the
build. A handful of deliberately-extreme
problems have compiler-dependent, coin-flip convergence (FORTRAN itself
converges on them only at some optimization levels); those are listed, with the
rationale, in [`examples/crosscheck_exclude.txt`](examples/crosscheck_exclude.txt)
and skipped by the gate. `USE_BLAS`/`USE_LAPACK` builds (double or single
precision only) take a genuinely different numeric path — a BLAS `dnrm2` in
`enorm`, BLAS `dot`/`trsv`/`swap`/`rot` in [`lmpar`](src/lmpar.c)/[`qrsolv`](src/qrsolv.c), and above all a
LAPACK `geqp3`/`geqrf` QR factorization with different column pivoting (a
different algorithm, not merely a last-bit FMA effect). They can flip a
different, implementation-dependent set of problems, so they get an additional
list,
[`examples/crosscheck_exclude_blas.txt`](examples/crosscheck_exclude_blas.txt),
applied only when those options are on.

History
------

* version 1.4.0 (unreleased):
  - Add `lmder_bc`, `lmdif_bc`, `lmstr_bc` and their short forms `lmder1_bc`,
    `lmdif1_bc` and `lmstr1_bc`, which minimize the sum of squares with bounds
    `lb <= x <= ub` on the variables; without a finite bound, the results are
    those of the unbounded functions
    [#204](https://github.com/devernay/cminpack/issues/204)
    [#211](https://github.com/devernay/cminpack/pull/211)
    [#216](https://github.com/devernay/cminpack/pull/216)
  - C++ wrapper: add the six bounded functions
  - Document them in the `lmder_bc(3)` man page, and the method, its
    convergence, the tests and a comparison with other solvers in
    `docs/box-constraints.md`, and a proof of global convergence of
    `lmder_bc` and `lmstr_bc`, under stated assumptions, in
    `docs/box-constraints-proof.md`
  - The C solvers stop with `info = 0` when the function value at the
    starting point, or a Jacobian at any iterate, is not finite (NaN or
    infinite), instead of iterating on NaN; at a zero residual, they return
    its usual code. A non-finite value at a later trial point is a failed
    step, also in `hybrd` and `hybrj`, which no longer let it corrupt their
    Jacobian update. The bounded solvers no longer freeze a variable whose
    gradient is not finite on its bound. The checks cost nothing measurable
    (per-solve time changes of −0.9% to +1.4%, within the timing noise), and
    on problems whose function values and Jacobians are finite, results are
    bit-identical
    [#215](https://github.com/devernay/cminpack/issues/215)
  - Fix undefined behaviour in the f2c `chkder_` when the arrays its mode
    does not use are NULL
    [#212](https://github.com/devernay/cminpack/issues/212); add an
    ASan+UBSan CI job
  - Fix undefined behaviour in the f2c `qrfac_` when `ipvt` is NULL without
    pivoting, and in both versions of `fdjac1` when `wa2` is NULL with a dense
    Jacobian [#219](https://github.com/devernay/cminpack/issues/219)
  - Fix bugs in the test drivers: they stop at a bad or missing input line
    [#208](https://github.com/devernay/cminpack/issues/208), reject
    problems larger than their arrays
    [#213](https://github.com/devernay/cminpack/issues/213), and `chkdrv`'s
    summary lists only the problems run
    [#220](https://github.com/devernay/cminpack/issues/220)
  - Speed up `enorm` with Apple clang: test the middle band first, as
    MINPACK and the f2c `enorm_` do, so that Apple clang no longer computes
    the four rescaling divisions for every component; solves are 9-32%
    faster with Apple clang on arm64, unchanged on x86_64, and the norms
    are those of the previous order, up to FMA contraction; the new test
    `tenormfast` checks that
    [#210](https://github.com/devernay/cminpack/issues/210)
  - Fix `make checklapack` on macOS: link the tests with the Accelerate
    framework, as the top-level Makefile already does, and add the missing
    LAPACK reference output of `tenorm`
    [#224](https://github.com/devernay/cminpack/issues/224)
  - `make check` also runs the self-checking tests that only CMake ran:
    `tissue81`, 82, 84, 85, 87, 88, 89, 95, 96 and 198, `tlowlevel`,
    `tlmderfd`, `thybrjfd`, `tcppwrap_except` and the `tcppwrap_const`
    compile checks
    [#228](https://github.com/devernay/cminpack/issues/228)
  - CMake can build, install and test every library variant of the Makefile:
    `CMINPACK_PRECISION` is a list among `s`, `d`, `ld`, `h` (half, with
    Imath) and `l` (double with BLAS and LAPACK); `cminpack.h` also finds
    Imath's `half.h`, and stops with an error if `__cminpack_half__` is
    compiled as C; the half build of `lmdif_bc` is fixed
    [#234](https://github.com/devernay/cminpack/issues/234)
  - Fix the `blasint_types` test with the CMake Xcode generator: it is
    built as a target, so CMake passes the SDK
    [#240](https://github.com/devernay/cminpack/issues/240)
  - `make check` runs every self-checking test even when a standard test
    fails, then lists the failed tests: the informational float and long
    double runs no longer skip their self-checks; `make checkhalf` leaves out
    the self-checks that CMake skips for half, so the others build and run; CI
    runs `make check` and `make checklapack` on Ubuntu and macOS
    [#229](https://github.com/devernay/cminpack/issues/229)
  - `tenormfast` compares the norms within their error bound, (2n + 5) eps
    for n components, instead of bit for bit, and exactly only where no
    rounding can differ, so that it passes when the compiler fuses
    multiply-adds differently in the two versions of `enorm` and in the test
    (gcc 16 on arm64)
    [#235](https://github.com/devernay/cminpack/issues/235)
  - CMake finds Imath for the half library `cminpackh` with
    `find_package(Imath CONFIG)` and links `Imath::Imath`; the installed
    `CMinpackConfig.cmake` loads Imath with `find_dependency`, and
    `cminpackh.pc` requires `Imath`, instead of recording absolute paths.
    OpenEXR 2 is still found by its header and library
    [#237](https://github.com/devernay/cminpack/issues/237)
  - `tlmbcc` runs six problems that are hard because of the bounds
    [#241](https://github.com/devernay/cminpack/issues/241): NONSCOMP and
    GENROSEB (CUTEst), HS25, the full propane combustion of MINPACK-2,
    Kojima and Shindo's complementarity problem as a bounded system, and
    the Moré-Toraldo generator as linear least squares, with degenerate and
    nearly degenerate solutions; the solutions that the sources do not give
    were computed and checked independently. The study describes them, and
    corrects its descriptions of HATFLDB, HATFLDC and the combustion
    problem. The two weaknesses it found, NONSCOMP with n = 25 stalling
    [#247](https://github.com/devernay/cminpack/issues/247) and HS25 with
    `mode` 1 stopping at a wrong point
    [#246](https://github.com/devernay/cminpack/issues/246), are fixed and
    gated by the change below
  - Bounded solvers: a step that leaves a bound active at the Cauchy point
    is repaired, with those components put back on their bound, instead of
    being replaced by the Cauchy step; the Levenberg-Marquardt step gets a
    radius of its own, which follows the steps that fit in the box; and with
    `mode` 1, the radii grow with the scaling, and the `xtol` test (and
    `info` 7) leaves out the variables whose scale is still the provisional
    1. This fixes the slow progress next to a bound
    [#230](https://github.com/devernay/cminpack/issues/230), the false stop
    at the start with a huge Jacobian on a face
    [#231](https://github.com/devernay/cminpack/issues/231) and the false
    stop on HS25 with `mode` 1
    [#246](https://github.com/devernay/cminpack/issues/246), and NONSCOMP
    with n = 25 converges
    [#247](https://github.com/devernay/cminpack/issues/247). On the 14 hard
    runs of the study, `lmder_bc`, `lmdif_bc` and `lmstr_bc` solve all 14
    instead of 12, and `lmder_bc` at 72% of cmpfit's cost; `tlmbcc` gates
    these runs. Without a finite bound, the results are unchanged
    [#252](https://github.com/devernay/cminpack/issues/252)
  - Fix single precision with `USE_BLAS` and a BLAS other than Accelerate on
    macOS (OpenBLAS): `sdot` and `snrm2` were declared as returning double,
    Accelerate's f2c convention, on every Apple platform. CMake now defines
    `CMINPACK_BLAS_F2C` to 1 only for Accelerate, and CI tests OpenBLAS on
    macOS
    [#245](https://github.com/devernay/cminpack/issues/245)
  - `tlmbcc` runs seven more problems that are hard because of the bounds
    [#256](https://github.com/devernay/cminpack/issues/256): DECONVB,
    LINVERSE and PALMER1 (CUTEst), the human heart dipole of MINPACK-2,
    four instances of a least-squares adaptation of the
    Facchinei-Júdice-Soares generator, EX14_1_3 (MINLPLib) and Mathiesen's
    equilibrium (MCPLIB), each checked against an independent
    transcription. The study describes them, and compares
    [#255](https://github.com/devernay/cminpack/pull/255) with the code
    before it and with other solvers on 32 such runs. On DECONVB,
    whether `lmder_bc` and `lmstr_bc` reach the zero residual depends on
    the build [#262](https://github.com/devernay/cminpack/issues/262), so
    `tlmbcc` checks only stationarity there
  - CI runs `make checklapack` with the reference BLAS and LAPACK (the
    CMake jobs keep OpenBLAS)
    [#249](https://github.com/devernay/cminpack/issues/249)
  - `make check`: in the `ctest` step, a test that fails to build no longer
    stops the informational float, long double and half runs before any test
    runs; the other tests still run, and the summary lists it as `name(build)`
    [#250](https://github.com/devernay/cminpack/issues/250)
  - The installed CMake package has a version file, so that
    `find_package(CMinpack 1.3 CONFIG)` works; any 1.x release at least as
    recent is accepted, as they share the ABI. Its components are the
    installed variants `s`, `d`, `ld`, `l` and `h`: `find_package(CMinpack
    CONFIG REQUIRED COMPONENTS d)` fails if `cminpack` is not installed, and
    Imath is loaded only when `h` is requested (or no component is, as before)
    [#268](https://github.com/devernay/cminpack/issues/268)
  - MSVC builds without warnings C4005 (`min` and `max` redefined) and C4996
    (`scanf`, `fopen` in the tests), and the double MSVC CI jobs build with
    `/WX` [#283](https://github.com/devernay/cminpack/issues/283)
  - Fix the single precision tests `stlmderc`, `stlmder1c` and `stlmdifc`
    with OpenBLAS's LAPACK: their references accept the exit parameter 2
    and the covariance this build computes
    [#263](https://github.com/devernay/cminpack/issues/263)
  - The half precision functions (`h` prefix, `cminpackh`) have C++ linkage
    instead of `extern "C"`, which they have no use for: C cannot use their
    return type, the C++ class `half` (`hdpmpar`, `henorm`; about 460 C4190
    warnings with MSVC). Their symbols are now C++-mangled: code built against
    `libcminpackh.a` from an earlier `make half` must be recompiled, or it
    fails to link with undefined references to `henorm`, `hdpmpar`, …. With
    Imath 3 the mangled names carry its version namespace
    `Imath_<major>_<minor>` (e.g. `Imath_3_2`), so the library and its users
    must use the same Imath minor version; Imath's CMake config and
    pkg-config accept any 3.x, so a mismatch is a link error, not a silent
    one. With OpenEXR 2's `half` there is no namespace. MSVC
    no longer warns (C4305, C4244) at each double constant or int converted to
    `half` in the half library and its tests
    [#265](https://github.com/devernay/cminpack/issues/265)
  - CMake no longer adds `<prefix>/include` for each `CMAKE_PREFIX_PATH` entry
    to every target; with several prefixes it was wrong, and it could put an
    installed cminpack's headers ahead of the tree's
    [#292](https://github.com/devernay/cminpack/issues/292)
  - Fix the single precision tests `stlmdifc`, `stlmstrc` and `stlmstr1c`
    with a library built with FMA contraction (e.g. `-march=x86-64-v3`) and
    the tests at -O0, as `make check` does: their references accept the exit
    parameter 2 and the covariance this build computes
    [#270](https://github.com/devernay/cminpack/issues/270)
  - Bounded solvers: when the `xtol` test would stop the solver after
    rejected trials, although the last trial decreased the sum of squares,
    they accept that trial point and restart from it with the radii of the
    first trial at the previous point. With the x87 long double, `lmder_bc`
    and `lmstr_bc` with `mode` 2 no longer stop at a wrong point on HATFLDB
    with a huge Jacobian, nor do they with the quad and double-double long
    doubles, and `tlmbcc` checks these runs in every precision. On 500 random
    starts of that problem with `mode` 2, the runs that end at a wrong point
    fall from 26 and 17 to 3 and 3 in double precision, and from 120 to 9
    and 10 with the x87 long double. The existing checks of `tlmbcc` pass
    unchanged in single and double precision, with a few call counts
    changed on x86_64, and a new one checks a start of HATFLDB that the
    restart rescues in double precision; without a finite bound, the
    results are unchanged [#269](https://github.com/devernay/cminpack/issues/269)
  - The bounded solvers' behaviour improves on degenerate faces: a variable
    on a bound that the Levenberg-Marquardt step moves outward is fixed there
    and the step of the others recomputed, instead of zeroing that component
    [#262](https://github.com/devernay/cminpack/issues/262)

* version 1.3.16 (27/11/2026):
  - Fix the long double solvers on Linux ppc64le (IBM double-double):
    `dpmpar(1)` returned 4.9e-324
    [#198](https://github.com/devernay/cminpack/issues/198)
  - Fix the long double tests on Linux aarch64 and s390x
    [#193](https://github.com/devernay/cminpack/issues/193), and `tlmderfd` on
    aarch64 [#195](https://github.com/devernay/cminpack/issues/195)
  - C++ wrapper: add `hybrj`

* version 1.3.15 (10/11/2026):
  - Speed up `qrfac` and `qform` about 2×: each Householder transformation is
    applied to `CMINPACK_BLOCK` columns at a time (default 4), contributed by
    @xizhexin [#80](https://github.com/devernay/cminpack/pull/80)
  - Add the `tlmderfd` and `thybrjfd` examples, which compute a
    finite-difference Jacobian in parallel with OpenMP
  - Fix user aborts: `lmstr` returns the user's `iflag`
    [#81](https://github.com/devernay/cminpack/issues/81), `fdjac1` and
    `fdjac2` restore `x` [#89](https://github.com/devernay/cminpack/issues/89);
    fix integer overflows with huge `ml`/`mu` in `hybrd`
    [#88](https://github.com/devernay/cminpack/issues/88) and in the work-array
    size checks [#87](https://github.com/devernay/cminpack/issues/87)
  - Fix the `USE_BLAS` and `USE_LAPACK` paths
    [#84](https://github.com/devernay/cminpack/issues/84)
    [#85](https://github.com/devernay/cminpack/issues/85)
    [#86](https://github.com/devernay/cminpack/issues/86) and long-double
    `enorm` [#82](https://github.com/devernay/cminpack/issues/82), and export
    the low-level routines from the Windows DLL
    [#91](https://github.com/devernay/cminpack/issues/91)
  - C++ wrapper: accept plain functions and const callables, and rethrow the
    callable's exceptions after the solver returns
    [#92](https://github.com/devernay/cminpack/issues/92)
    [#93](https://github.com/devernay/cminpack/issues/93)
    [#94](https://github.com/devernay/cminpack/issues/94)
  - CMake: require C99, run the tests for every precision built, and fix the
    pkg-config file [#162](https://github.com/devernay/cminpack/issues/162)
    [#168](https://github.com/devernay/cminpack/issues/168)
    [#106](https://github.com/devernay/cminpack/issues/106)
    [#107](https://github.com/devernay/cminpack/issues/107)
    [#155](https://github.com/devernay/cminpack/issues/155)
  - Make the cross-check against FORTRAN MINPACK stricter and fix bugs in the
    test drivers [#95](https://github.com/devernay/cminpack/issues/95)
    [#99](https://github.com/devernay/cminpack/issues/99)
    [#103](https://github.com/devernay/cminpack/issues/103); CI runs on GitHub
    Actions only, and builds the CUDA port
    [#190](https://github.com/devernay/cminpack/issues/190)

* version 1.3.14 (25/07/2026):
  - Fix spurious `make check` failures on the intensive driver tests ([#78](https://github.com/devernay/cminpack/issues/78)): the
    non-portable driver-vs-reference text comparison was dropped. Driver
    validation is now a regression gate against the original FORTRAN MINPACK —
    cminpack (pure C and f2c) must converge on every driver problem the committed
    reference (`examples/ref/*.fortran.ref`) converges on, so no Fortran compiler
    is needed. Iteration-count and last-digit differences (compiler FMA) never
    fail the build.
  - Add user-maintained exclusion lists for the few deliberately-extreme
    coin-flip problems (FORTRAN itself converges on them only at some
    optimization levels): `examples/crosscheck_exclude.txt`, plus
    `examples/crosscheck_exclude_blas.txt` for `USE_BLAS`/`USE_LAPACK` builds.
    Each gate failure prints the problem as `nprob/dim`, the token to add.
  - Replace `crosscheck.sh` with `crosscheck.py`; add `driver_check.py`
    (`--reference-gate`) and `crosscheck_matrix.sh` (an optimization-level
    diagnostic). Wire the cross-check into CMake/CTest (`CMINPACK_CROSSCHECK`);
    Python 3 is optional (only the cross-check needs it).
  - Fix a compile error in `examples/tenorm_.c` (pass `dpmpar_` its index by
    pointer, the FORTRAN/f2c calling convention).
  - Document the numerical differences from FORTRAN MINPACK and correct the
    `enorm.c` comments (the divergence is FMA, not the rdwarf/rgiant constants).

* version 1.3.13 (16/07/2026):
  - Fix a division by zero in `covar1` when the Jacobian rank equals the number
    of residuals (m == rank, e.g. square full-rank problems), which produced
    Inf/NaN throughout the covariance matrix
  - Make the banded finite-difference branch of `fdjac1` call the user function
    with iflag=2, like the dense branch, `fdjac2` and the FORTRAN version
  - Fix the `USE_BLAS` Newton correction in `lmpar` to use all n components (it
    was truncated to the original Jacobian rank, giving a wrong step for
    rank-deficient problems)
  - Fix the jpvt memset size in the `USE_LAPACK` `qrfac`, and make the
    work-array size checks in `hybrd`, `hybrj`, `hybrd1`, `hybrj1` and `lmdif1`
    overflow-safe (also in the f2c versions)
  - Guard a harmless transient infinity in `dogleg` for rank-deficient
    Jacobians (also in the f2c version)
  - Add a `USE_LAPACK` CMake option to build the LAPACK-based QR factorization
    (`qrfac`), which was previously only reachable through the `Makefile`
  - Exercise the BLAS and LAPACK builds in CI and run the full test suite
    (including `tlmdifc`) for them; add the intensive driver programs
    (`lmddrvc`, `lmfdrvc`, `lmsdrvc`, `hyjdrvc`, `hybdrvc`, `chkdrvc`) as smoke
    tests and run the FORTRAN example tests in CI

* version 1.3.12 (16/07/2026):
  - Fix non-convergence/NaN in `lmder`, `lmdif` and `lmstr` on problems whose
    solution is the zero vector, by guarding a 0/0 division in `lmpar` [#76](https://github.com/devernay/cminpack/issues/76)
  - Compare test output using a numeric tolerance instead of an exact text
    match, so the tests pass across compilers and math libraries [#37](https://github.com/devernay/cminpack/issues/37) [#77](https://github.com/devernay/cminpack/issues/77)
  - Fix Windows linking: correct the DLL export/import macros and document
    that static-library users define `CMINPACK_NO_DLL` [#18](https://github.com/devernay/cminpack/issues/18)
  - Detect and link the CBLAS interface when `USE_BLAS` is enabled [#12](https://github.com/devernay/cminpack/issues/12)
  - Add `cminpackcpp.hpp`, a header-only C++ wrapper so the solvers accept
    lambdas, functors and `std::function` [#74](https://github.com/devernay/cminpack/issues/74)
  - Make CMake the standard build system (the `Makefile` is kept for backward
    compatibility) and remove the unmaintained Xcode, Visual Studio and Eclipse
    project files (`cminpack.xcodeproj`, `cminpack*.vcproj`/`.vcxproj`,
    `cminpack.sln`, `.cproject`, `.project`)
  - Move CI to GitHub Actions (keeping the CMake-based AppVeyor build) and
    remove the obsolete Travis CI, Coveralls and Coverity configuration and
    badges

* version 1.3.11 (13/09/2024):
  - Bump installed version number to 1.3.11 [#75](https://github.com/devernay/cminpack/issues/75)

* version 1.3.10 (11/09/2024):
  - Disable BLAS by default [#66](https://github.com/devernay/cminpack/issues/66) [#70](https://github.com/devernay/cminpack/issues/70)
  - Fix BLAS usage (broken by [#58](https://github.com/devernay/cminpack/issues/58)) [#68](https://github.com/devernay/cminpack/issues/68)
  - Fix testing on Windows [#63](https://github.com/devernay/cminpack/issues/63)
  - Fix pkg-config files [#71](https://github.com/devernay/cminpack/issues/71)
  - Bump minimum CMake version [#69](https://github.com/devernay/cminpack/issues/69)

* version 1.3.9 (28/05/2024):
  - CMake portability fixes [#50](https://github.com/devernay/cminpack/issues/50) [#53](https://github.com/devernay/cminpack/issues/53) [#56](https://github.com/devernay/cminpack/issues/56) [#57](https://github.com/devernay/cminpack/issues/57) [#58](https://github.com/devernay/cminpack/issues/58) [#62](https://github.com/devernay/cminpack/issues/62)
  - MKL-related fixes [#51](https://github.com/devernay/cminpack/issues/51) [#52](https://github.com/devernay/cminpack/issues/52)
  - Support more CI build configurations [#59](https://github.com/devernay/cminpack/issues/59) [#61](https://github.com/devernay/cminpack/issues/61)

* version 1.3.8 (09/02/2021):
  - CMake now builds by default the single-, double-, and extended-precision versions [#45](https://github.com/devernay/cminpack/issues/45) [#48](https://github.com/devernay/cminpack/issues/48)
  - Avoid promoting to doubles in all operations for the single-precision version [#47](https://github.com/devernay/cminpack/issues/47)

* version 1.3.7 (09/12/2020):
  - Makefile cleanups [#11](https://github.com/devernay/cminpack/issues/11)
  - Cmake-related fixes [#20](https://github.com/devernay/cminpack/issues/20) [#21](https://github.com/devernay/cminpack/issues/21) [#23](https://github.com/devernay/cminpack/issues/23) [#27](https://github.com/devernay/cminpack/issues/27) [#28](https://github.com/devernay/cminpack/issues/28)
  - Add Appveyor CI [#24](https://github.com/devernay/cminpack/issues/24)
  - Add support for single-precision CBLAS and LAPACK [#40](https://github.com/devernay/cminpack/issues/40)

* version 1.3.6 (24/02/2017):
  - Fix FreeBSD build [#6](https://github.com/devernay/cminpack/issues/6)
  - CMake: install CMinpackConfig.cmake rather than FindCMinpack.cmake [#8](https://github.com/devernay/cminpack/issues/8)
  - CMake: add option USE_BLAS to compile with blas [#9](https://github.com/devernay/cminpack/issues/9)

* version 1.3.5 (28/05/2016):
  - Add support for compiling a long double version (Makefile only).
  - CMake: static libraries now have the suffix `_s`.

* version 1.3.4 (28/05/2014):
  - Add FindCMinpack.cmake cmake module. If you use the cmake install,
    finding CMinpack from your `CMakeLists.txt` is as easy as
    `find_package(CMinpack)`.

* version 1.3.3 (04/02/2014):
  - Add documentation and examples abouts how to add box constraints to the variables.
  - continuous integration https://travis-ci.org/devernay/cminpack

* version 1.3.2 (27/10/2013):
  - Minor change in the CMake build: also set `SOVERSION`.

* version 1.3.1 (02/10/2013):
  - Fix CUDA examples compilation, and remove non-free files.

* version 1.3.0 (09/06/2012):
  - Optionally use LAPACK and CBLAS in lmpar, qrfac, and qrsolv. Added
    `make lapack` to build the LAPACK-based cminpack and "make
    checklapack" to test it (results of the test may depend on the
    underlying LAPACK and BLAS implementations).
    On 64-bits architectures, the preprocessor symbol `__LP64__` must be
    defined (see [`src/cminpackP.h`](src/cminpackP.h)) if the LAPACK library uses the LP64
    interface (i.e. 32-bits integer, vhereas the ILP interface uses 64
    bits integers).

* version 1.2.2 (16/05/2012):
  - Update Makefiles and documentation (see "Using CMinpack" above) for
    easier building and testing.

* version 1.2.1 (15/05/2012):
  - The library can now be built as double, float or half
    versions. Standard tests in the "examples" directory can now be
    lauched using `make check` (to run common tests, including against
    the float version), `make checkhalf` (to test the half version) and
    `make checkfail` (to run all the tests, even those that fail).

* version 1.2.0 (14/05/2012):
  - Added original FORTRAN sources for better testing (type
    `make -C fortran`, then `make -C examples` and follow the
    instructions). Added driver tests `lmsdrv`, `chkdrv`, `hyjdrv`,
    `hybdrv`. `make -C examples alltest` will run all
    possible test combinations (make sure you have gfortran installed).

* version 1.1.5 (04/05/2012):
  - cminpack now works in CUDA, thanks to Jordi Bataller Mascarell, type
    `make -C cuda` (be careful, though: this is a
    straightforward port from C, and each problem is solved using a
    single thread). cminpack can now also be compiled with
    single-precision floating point computation (define
    `__cminpack_real__` to float when compiling and using the
   library). Fix cmake support for `CMINPACK_LIB_INSTALL_DIR`. Update the
   reference files for tests.

* version 1.1.4 (30/10/2011):
  - Translated all the Levenberg-Marquardt code (`lmder`, `lmdif`, `lmstr`,
    `lmder1`, `lmdif1`, `lmstr1`, `lmpar`, `qrfac`, `qrsolv`, `fdjac2`, `chkder`) to use
    C-style indices.

* version 1.1.3 (16/03/2011):
  - Minor fix: Change non-standard `strnstr()` to `strstr()` in
    [`genf77tests.c`](examples/genf77tests.c).

* version 1.1.2 (07/01/2011):
   - Fix Windows DLL building (David Graeff) and document covar in
     cminpack.h.

* version 1.1.1 (04/12/2010):
  - Complete rewrite of the C functions (without trailing underscore in
    the function name). Using the original FORTRAN code, the original
    algorithms structure was recovered, and many goto's were converted
    to if...then...else. The code should now be both more readable and
    easier to optimize, both for humans and for compilers. Added lmddrv
    and lmfdrv test drivers, which test a lot of difficult functions
    (these functions are explained in Testing Unconstrained Optimization
    Software by Moré et al.). Also added the pkg-config files to the
    cmake build, as well as an "uninstall" target, contributed by
    Geoffrey Biggs.

* version 1.0.4 (18/10/2010):
  - Support for shared library building using CMake, thanks to Goeffrey
    Biggs and Radu Bogdan Rusu from Willow Garage. Shared libraries can be
    enabled using cmake options, as in:
    `cmake -DUSE_FPIC=ON -DBUILD_SHARED_LIBS=ON -DBUILD_EXAMPLES=OFF path_to_sources`

* version 1.0.3 (18/03/2010):
  - Added CMake support.
  - XCode build is now Universal.
  - Added `tfdjac2_` and `tfdjac2c` examples, which test the accuracy of a
    finite-differences approximation of the Jacobian.
  - Bug fix in `tlmstr1` (signaled by Thomas Capricelli).

* version 1.0.2 (27/02/2009):
  - Added Xcode and Visual Studio project files

* version 1.0.1 (17/12/2007):
  - bug fix in `covar()` and `covar_()`, the computation of tolr caused a
    segfault (signaled by Timo Hartmann).

* version 1.0.0 (24/04/2007):
  - Added FORTRAN and C examples
  - Added documentation from Debian man pages
  - Wrote pure C version
  - Added `covar()` and `covar_()`, and use it in `tlmdef`/`tlmdif`
