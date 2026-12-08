# Bound-constrained least squares in cminpack

*This document describes the bounded least-squares solvers `lmder_bc`, `lmdif_bc` and `lmstr_bc` and their short forms: the method, its convergence theory, the C and C++ APIs, the tests, a comparison with other solvers, and the decisions taken along the way. Citations such as [[KYF04]](#ref-kyf04) link to the [references](#15-references) at the end. Links to external code point to exact lines at a fixed commit. The design was first proposed in issue #204, and implemented in #211 and #216.*

## Contents

1. [Summary](#1-summary)
2. [Background and notation](#2-background-and-notation)
3. [How other libraries handle bounds](#3-how-other-libraries-handle-bounds)
4. [Options considered](#4-options-considered)
5. [The method](#5-the-method)
6. [Convergence](#6-convergence)
7. [C API](#7-c-api)
8. [C++ API](#8-c-api)
9. [Where the code is](#9-where-the-code-is)
10. [Tests](#10-tests)
11. [A one-time comparison with other solvers](#11-a-one-time-comparison-with-other-solvers)
12. [Decisions](#12-decisions)
13. [Tried and dropped](#13-tried-and-dropped)
14. [Open questions and future work](#14-open-questions-and-future-work)
15. [References](#15-references)

## 1. Summary

MINPACK's least-squares solvers `lmdif`, `lmder` and `lmstr` have no bounds on the variables. Users who need $`0 \le x_1 \le 2`$ must change variables by hand, which works poorly when the solution lies on a bound, exactly when bounds matter.

cminpack has bounded versions of the three solvers, `lmdif_bc`, `lmder_bc` and `lmstr_bc` ("bound-constrained"), with short forms `lmdif1_bc`, `lmder1_bc` and `lmstr1_bc`, in every precision and in the C++ header. They keep MINPACK's algorithm and change it only when some bound is finite:

1. **Steps stay in the box.** Variables stuck on a bound are frozen, steps are shortened to stay inside the box and snapped onto the bounds, and finite differences are taken towards the inside. This is the method of cmpfit [[Mar09]](#ref-mar09), a C port of MINPACK with bounds.
2. **The predicted reduction is computed exactly** for the step actually taken. cmpfit gets it wrong for shortened steps ([section 3.1](#31-cmpfits-method)).
3. **A safeguard gives the method a convergence theory.** The step must keep the bounds that a projected-gradient step found by backtracking (the Cauchy step) makes active, and is *repaired* to do so; it must then reduce the model at least a fixed fraction as much as the Cauchy step, otherwise the Cauchy step is taken. This is the standard device of bound-constrained trust-region methods [[CGT88a]](#ref-cgt88a) [[BMT90]](#ref-bmt90).
4. **The trust-region radius rules are adjusted**, so that a successful shortened step does not shrink the radius, while the LM step gets a **radius of its own**, which follows the steps that fit in the box. The **scaling** does not grow while a variable is on a bound (and is 1 at the first iteration for a variable that starts on one); with `mode` 1, the radii grow with it, and the `xtol` test leaves out the variables that still have the provisional scale 1.

The method is built to meet the hypotheses of published convergence theorems, and [section 6](#6-convergence) checks them one by one and lists the departures. Up to those departures, every limit point is stationary, and the whole sequence converges to an isolated limit point. The identification of the active bounds at a non-degenerate solution is expected too, but the theorems that give it have not been checked for this method's Cauchy step and radius rule. The known limitations are in [section 6.5](#65-known-limitations): MINPACK's own stall in a curved valley, a stop at a wrong point when an iterate is left a hair inside a bound where the Jacobian is huge, and a few problems that the changes of #252 made worse.

When no bound is finite, the `_bc` functions run the code of `lmdif`, `lmder` and `lmstr`, with identical results.

## 2. Background and notation

### 2.1 The problem

Given $`m`$ residuals $`f(x) = (f_1(x), \dots, f_m(x))`$ of $`n`$ parameters $`x`$, with Jacobian $`J(x)`$, the solvers address

```math
\min_{x} \; \phi(x) = \tfrac12 \|f(x)\|^2
\quad \text{subject to} \quad \ell \le x \le u ,
```

where the bounds $`\ell_j`$ and $`u_j`$ may be infinite. The gradient of $`\phi`$ is $`g = J^\top f`$. $`P`$ is the projection onto the box, which clips each component: $`P(x)_j = \min(\max(x_j, \ell_j), u_j)`$.

A point $`x^*`$ is **stationary** (it satisfies the first-order optimality conditions) if, for each $`j`$:
- $`g_j = 0`$ when $`\ell_j < x^*_j < u_j`$;
- $`g_j \ge 0`$ when $`x^*_j = \ell_j`$;
- $`g_j \le 0`$ when $`x^*_j = u_j`$.

Equivalently, $`P(x^* - g) = x^*`$. A bound is **active** when $`x_j`$ is on it. A solution is **non-degenerate** (strict complementarity) if $`g_j \ne 0`$ for every active bound. $`\varepsilon`$ is the machine precision (`epsmch` in the code).

### 2.2 MINPACK's Levenberg-Marquardt iteration

`lmder` (and `lmdif`, which approximates $`J`$ by forward differences) is a trust-region method [[Mor78]](#ref-mor78). At the current point $`x`$, it uses the linear model of the residuals, which gives the quadratic model of $`\phi`$ (written $`q`$, as in [[CGT88a]](#ref-cgt88a), since $`m`$ is the number of residuals)

```math
q(s) = \tfrac12 \|f + J s\|^2 .
```

It looks for a step $`s`$ inside the trust region $`\|D s\| \le \Delta`$, where:
- $`D = \mathrm{diag}(d_1, \dots, d_n)`$ is the scaling (MINPACK's `diag`). With `mode` 1, $`d_j`$ is the largest norm of column $`j`$ of $`J`$ seen so far ([`src/lmdif.c` L286-294](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L286-L294), [L365](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L365));
- $`\Delta`$ is the radius (`delta`).

The links in this section point to `lmdif.c` at a commit before its iteration moved into the shared function `lmcore` ([section 9](#9-where-the-code-is)); the code is the same.

The step is the Levenberg-Marquardt step: for a parameter $`\lambda \ge 0`$ (`par`), computed by `lmpar` so that $`\|Dp\| \approx \Delta`$, it solves

```math
(J^\top J + \lambda D^\top D)\, p = -J^\top f .
```

On its normal exit, `lmpar` returns $`\lambda = 0`$ if the Gauss-Newton step satisfies $`\|Dp\| \le 1.1\Delta`$, and otherwise a $`\lambda > 0`$ with $`0.9\Delta \le \|Dp\| \le 1.1\Delta`$; its other exits do not guarantee these bounds ([section 6.3](#63-checking-the-hypotheses)). The step is accepted if the ratio of the actual to the predicted reduction,

```math
\rho = \frac{\phi(x) - \phi(x+s)}{q(0) - q(s)} ,
```

is at least $`10^{-4}`$. MINPACK then updates $`\Delta`$ (a step is called *poor* in the first case below, and *good* in the second):
- shrink: $`\Delta^+ = \tau \min(\Delta, 10\|Ds\|)`$ with $`\tau \in [0.1, 0.5]`$ if $`\rho \le 1/4`$ ([L447-448](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L447-L448));
- expand: $`\Delta^+ = 2\|Ds\|`$ if $`\rho \ge 3/4`$, or if $`\lambda = 0`$ and $`\rho > 1/4`$ ([L452](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L452));
- otherwise, keep $`\Delta`$.

On the first iteration, $`\Delta`$ is reduced to the first step's length ([L390](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L390)). In the code, `pnorm` is $`\|Ds\|`$, and `prered` is the scaled predicted reduction $`2(q(0) - q(s))/\|f\|^2`$ ([L414-425](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L414-L425)).

The solvers return `info`, which says why they stopped:
- 0: improper input (the function is not called);
- 1: the actual and predicted relative reductions of $`\phi`$ are at most `ftol`;
- 2: the relative change of $`x`$ is at most `xtol` (the test is $`\Delta \le \text{xtol}\cdot\|Dx\|`$; for the bounded solvers with `mode` 1, see [5.7](#57-the-scaling));
- 3: both 1 and 2;
- 4: the cosine of the angle between $`f`$ and every column of $`J`$ is at most `gtol` (the `gtol` test);
- 5: the number of function evaluations reached `maxfev`;
- 6, 7, 8: `ftol`, `xtol` or `gtol` is too small for further progress (the short forms report 8 as 4).

Values 1 to 4 report convergence, but do not prove that the final point is stationary ([section 6.5](#65-known-limitations)).

### 2.3 The change of variables

Before the bounded solvers, [`examples/tlmderc.c`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/examples/tlmderc.c#L85-L92) compiled with `BOX_CONSTRAINTS` (the test `tlmderc_box`) and `docs/index.html` described a **change of variables**. The hint came from the lmfit library's documentation, which has disappeared; an archived copy survives [[lmfit]](#ref-lmfit). The solver works on an unbounded variable $`v`$, and the model is evaluated at

```math
x = c + w \tanh\!\left(\frac{v - c}{w}\right), \qquad c = \frac{\ell + u}{2}, \quad w = \frac{u - \ell}{2},
```

or $`x = e^{v}`$ for $`x > 0`$. The Jacobian and covariance are then corrected by $`dx/dv = 1 - \tanh^2`$ ([L207-213](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/examples/tlmderc.c#L207-L213)). This needs no library change, but:

- **A solution on a bound is never reached.** $`\tanh`$ reaches $`\pm 1`$ only at infinity, so $`v`$ drifts outward while $`dx/dv \to 0`$. The Jacobian column vanishes, convergence slows, and the solver stops near the bound (on `xtol` or `maxfev`) rather than on it.
- **The stopping tests apply to $`v`$, not $`x`$:** `xtol` measures the relative change of $`v`$, which has nothing to do with the user's tolerance on $`x`$.
- **The problem becomes more nonlinear**, even when no bound is active, so the iterations differ from the unbounded ones.
- **The starting point cannot be on a bound**, since $`\tanh^{-1}(\pm 1)`$ is infinite.
- **Every user must write the transform and the covariance correction.**

The change of variables is still documented in `docs/index.html` ("Simulating box constraints").

## 3. How other libraries handle bounds

| Library | Bounded method | Convergence theory |
|---|---|---|
| **SciPy** `least_squares` [[SciPy]](#ref-scipy) | `trf`: trust-region reflective [[BCL99]](#ref-bcl99), with iterates kept strictly inside the box. `dogbox`: dogleg with a rectangular trust region intersected with the box [[VL04]](#ref-vl04). Its MINPACK method `lm` "doesn't handle bounds". | `trf`: yes |
| **cmpfit / MPFIT** [[Mar09]](#ref-mar09) (C and IDL, MINPACK-style license) | Inside MINPACK's `lmdif`: freezing, shortening and snapping ([section 3.1](#31-cmpfits-method)). | None published, and its predicted reduction is wrong for shortened steps |
| **levmar** [[levmar]](#ref-levmar) (C, GPL) | `levmar_bc_der` cites [[KYF04]](#ref-kyf04) ([section 3.2](#32-kanzow-yamashita-and-fukushima-used-by-levmar)) in `lmbc_core.c` line 353 (levmar is distributed as a tarball, so its code is cited by file and line). It tries a projected LM step first, then a line search along the projected direction (line 819), then a projected-gradient step (line 874). Its damping starts at "Kanzow's starting mu" (line 673). Diagonal scaling is optional and user-supplied. An infeasible starting point is projected onto the box with a warning (line 516). | For equations: every limit point stationary, also with a nonzero residual; the fast local rate needs a zero residual |
| **Ceres Solver** [[Ceres]](#ref-ceres) (C++) | Bounds per parameter. It computes the LM or dogleg step ignoring the bounds and [runs a projected line search along it](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L103-L107), then applies its trust-region test. Its stopping test uses the [projected gradient](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L282-L302). | None. [Its source says](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) that the implementation "does not do anything illegal but is incorrect and not terribly effective". Issue [ceres-solver/ceres-solver#187](https://github.com/ceres-solver/ceres-solver/issues/187) is still open. |
| **lmfit** (C) | None. Its author recommends the change of variables, e.g. $`p' = 10\tanh(p)`$ for $`-10 < p' < 10`$ [[lmfit]](#ref-lmfit). | n/a |
| **lmfit-py** (Python) | On top of MINPACK, a change of variables with MINUIT's $`\sin`$/$`\arcsin`$ transform [[lmfit-py]](#ref-lmfit-py). | n/a |
| **LANCELOT B** [[GALAHAD]](#ref-galahad) (Fortran) | A trust region with a generalized Cauchy point, the family of methods used here, for general objective functions. In a 2007 benchmark of bound-constrained solvers [[TGT07]](#ref-tgt07), it needed the fewest function and gradient evaluations. | Yes [[CGT88a]](#ref-cgt88a) [[CGT00]](#ref-cgt00) |

### 3.1 cmpfit's method

cmpfit's `mpfit.c` [[cmpfit]](#ref-cmpfit) adds three things to `lmdif`:

- **Freezing ("pegging")** ([L496-524](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L496-L524)). After computing $`J`$, if $`x_j = \ell_j`$ and $`g_j > 0`$, or $`x_j = u_j`$ and $`g_j < 0`$, the descent direction $`-g_j`$ points out of the box. Column $`j`$ of $`J`$ is then set to zero, which gives $`x_j`$ a zero step.
- **Shortening and snapping** ([L665-716](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L665-L716)). After `lmpar`:
  - step components that would move a variable on a bound outward are set to 0;
  - the step is scaled by $`\alpha = \min\bigl(1, \min_j (\text{bound}_j - x_j)/p_j\bigr)`$ over the bounds it would cross;
  - points within machine precision of a bound are snapped onto it.
- **One-sided differences** ([L1148-1153](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L1148-L1153)). The finite-difference step is reversed when $`x_j + h`$ would exceed $`u_j`$. Only the upper bound is handled.

cmpfit keeps MINPACK's radius rules, which use the length of the *shortened* step, including on the first iteration ([L723-729](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L723-L729)).

**Its predicted reduction is wrong for shortened steps.** For any step $`s`$,

```math
\text{prered} = \frac{2\bigl(q(0) - q(s)\bigr)}{\|f\|^2} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} .
```

For the LM step $`p`$, $`f^\top J p = -(\|Jp\|^2 + \lambda\|Dp\|^2)`$, which gives MINPACK's formula $`(\|Jp\|^2 + 2\lambda\|Dp\|^2)/\|f\|^2`$. For a shortened step $`\alpha p`$, the general formula gives

```math
\frac{\alpha(2-\alpha)\|Jp\|^2 + 2\alpha\lambda\|Dp\|^2}{\|f\|^2} .
```

cmpfit has already scaled the step by $`\alpha`$ ([L698](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L698)), so its `pnorm` is $`\alpha\|Dp\|`$ ([L723](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L723)), and its product with $`R`$ has norm $`\alpha\|Jp\|`$ ([L760-771](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L760-L771)). It then multiplies by $`\alpha`$ again ([L775-777](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L775-L777)), which computes

```math
\frac{\alpha^4\|Jp\|^2 + 2\alpha^3\lambda\|Dp\|^2}{\|f\|^2} .
```

That is too small by a factor between about $`\alpha^2`$ (when the $`\lambda`$ term dominates) and $`\alpha^3/(2-\alpha)`$ (when $`\lambda = 0`$), which lies between $`\alpha^3/2`$ and $`\alpha^3`$. When the actual reduction is positive, the ratio $`\rho`$ is then too large, so poor steps are accepted and the radius grows when it should shrink. Moreover:
- the identity for $`f^\top J p`$ no longer holds once components have been zeroed;
- after snapping, the step taken is not exactly $`\alpha p`$.

This was reported with a proposed fix in [acinostroza/cmpfit#1](https://github.com/acinostroza/cmpfit/issues/1).

### 3.2 Kanzow, Yamashita and Fukushima (used by levmar)

[[KYF04]](#ref-kyf04) solves nonlinear *equations* $`F(x) = 0`$ with $`x`$ in a convex set.
- **Algorithm (their Algorithm 3.12, p. 392):** with $`\mu_k = \mu\|F(x_k)\|^2`$, a projected LM step is accepted if $`\|F(P(x+d))\| \le 0.99995\,\|F(x)\|`$; otherwise a projected-gradient step is taken. The tested MATLAB code adds a line search along $`P(x+d) - x`$ in between, like levmar.
- **Theory:**
  - every limit point is stationary, also for a nonzero residual. This is proved for their first algorithm (Theorem 2.13), and only stated for Algorithm 3.12;
  - the fast local rate needs a solution with zero residual.

  Near the minimum of a fit with a nonzero residual, the acceptance test must eventually fail, and the method falls back to slower steps.
- **Tests:** zero-residual bounded equations only (pp. 392-396), with no fitting problems and no comparison with MINPACK or cmpfit.
- **Their assessment** (p. 396): the trust-region methods they compare with "use more sophisticated globalization strategies … and therefore seem to have a slightly better numerical behaviour, at least if their local assumptions are satisfied".

For fitting, which is cminpack's main use, a trust-region method is the better basis, and MINPACK already is one.

## 4. Options considered

| Option | Library change | Solution on a bound | Unbounded results unchanged | Convergence theory |
|---|---|---|---|---|
| A. Change of variables, packaged as a helper | none | approached, never reached | yes | MINPACK's, but in $`v`$ |
| B. cmpfit's method as is | in `lmdif`/`lmder` | exact | yes | none, and a wrong predicted reduction |
| **B′. cmpfit's method, fixed and safeguarded (chosen)** | the same places, plus the safeguard | exact | yes | yes ([section 6](#6-convergence)) |
| C. [[KYF04]](#ref-kyf04), reimplemented | new line-search code | exact | yes | for equations; the fast local rate only with a zero residual |
| D. Trust-region reflective, as SciPy's `trf` [[BCL99]](#ref-bcl99) | a new solver | exact | n/a | yes |

**B′** was chosen. It keeps MINPACK's iteration, its stopping tests and its results when no bound is active, reaches solutions on a bound exactly, and gets a convergence theory for a modest amount of code. A was not enough (section 2.3), B has no theory and a known error, C targets equations rather than fits, and D would be a new solver with a different behaviour on unbounded problems.

## 5. The method

### 5.1 One iteration

When at least one bound is finite, `lmder_bc`, `lmdif_bc` and `lmstr_bc` change MINPACK's iteration as follows. At each new point, after evaluating the Jacobian:

1. compute the gradient $`g`$, and **freeze** the variables on a bound that $`-g`$ pushes outward, and the fixed variables ($`\ell_j = u_j`$), by zeroing their columns of $`J`$ before the QR factorization ([5.2](#52-freezing));
2. after the QR factorization and the `gtol` test, update the **scaling**, and with `mode` 1 **rescale the radii** if it grew ([5.7](#57-the-scaling)).

Then, until a step is accepted:

3. compute the LM step $`p`$ with `lmpar`, as MINPACK does, for the radius $`\min(\Delta, \Delta_L)`$ ([5.6](#56-the-trust-region-radius));
4. **shorten** it to stay in the box, and **snap** it onto the bounds ([5.3](#53-shortening-and-snapping)); call $`s`$ the result;
5. compute the **Cauchy step** $`s_C`$ for the radius $`\Delta`$, **repair** $`s`$ so that it keeps the bounds active at the Cauchy point, and keep $`s`$ only if it passes the **safeguard**; otherwise take $`s = s_C`$ ([5.5](#55-the-safeguard-the-cauchy-step));
6. evaluate $`f(x + s)`$, and compute $`\rho`$ with the **exact predicted reduction** of $`s`$ ([5.4](#54-the-exact-predicted-reduction));
7. update the **radii** $`\Delta`$ and $`\Delta_L`$ ([5.6](#56-the-trust-region-radius)), and accept the step if $`\rho \ge 10^{-4}`$.

The stopping tests are MINPACK's, except that with `mode` 1 the `xtol` test leaves out the variables with the provisional scale 1 ([5.7](#57-the-scaling)). `lmdif_bc` computes its Jacobian by forward differences that stay in the box ([5.8](#58-finite-differences-lmdif_bc)), and `lmstr_bc` freezes the columns of the triangular factor $`R`$ instead of those of $`J`$ ([5.9](#59-lmstr_bc)).

### 5.2 Freezing

The gradient $`g = J^\top f`$ is computed from the Jacobian, before the factorization. Variable $`j`$ is frozen if
- it is fixed: $`\ell_j = u_j`$;
- or $`x_j = \ell_j`$ and $`g_j > 0`$;
- or $`x_j = u_j`$ and $`g_j < 0`$.

Column $`j`$ of $`J`$ is then set to zero, as cmpfit does. MINPACK's QR factorization with column pivoting moves the zero columns to the end, `lmpar` handles the rank deficiency, and the LM step has $`p_j = 0`$ for the frozen variables.

Since the frozen columns are zero, MINPACK's gradient test (`gtol`) skips them: it measures the scaled gradient on the variables that are not frozen, which is the part of the gradient that matters for stationarity.

### 5.3 Shortening and snapping

After `lmpar`, the step is made feasible:

1. **Zero** the components that would move a variable on a bound outward: $`p_j < 0`$ with $`x_j = \ell_j`$, or $`p_j > 0`$ with $`x_j = u_j`$ (and $`p_j`$ for a frozen variable, which is already 0 up to rounding).
2. **Scale** by the largest $`\alpha \le 1`$ that keeps $`x + \alpha p`$ in the box:

```math
\alpha = \min\Bigl(1,\ \min_{p_j < 0} \frac{\ell_j - x_j}{p_j},\ \min_{p_j > 0} \frac{u_j - x_j}{p_j}\Bigr) .
```

3. **Snap.** The component that limits $`\alpha`$ is set exactly to its bound. Any component below $`\ell_j`$, or above it by less than $`\varepsilon\max(|\ell_j|, |x_j|)`$, is set to $`\ell_j`$, and the same for $`u_j`$. The tolerance uses $`|x_j|`$ as well as the bound, so that a bound at 0 also snaps.

The step $`s`$ is the difference between the snapped point and $`x`$. It is **shortened** if $`\alpha < 1`$ or a component was zeroed (snapping alone does not count, since it moves a point by a rounding error). Snapping puts a variable that reaches a bound exactly on it, so the tests of [5.2](#52-freezing) use exact equality; a variable left a little inside a bound, by more than the snapping tolerance, is not snapped ([6.5](#65-known-limitations)).

### 5.4 The exact predicted reduction

The predicted reduction is computed for the step actually taken, with the general formula of [section 3.1](#31-cmpfits-method):

```math
\text{prered} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} ,
\qquad
\|J s\| = \|R\,\Pi^\top s\| ,
```

where $`J\Pi = QR`$ is the QR factorization of the frozen Jacobian. This is exact because the frozen components of $`s`$ are zero, so the frozen Jacobian and the full one give the same $`Js`$. It costs $`O(n^2)`$ and no function evaluation.

The directional derivative used by MINPACK's shrink factor $`\tau`$ (`dirder`) is likewise replaced by $`g^\top s/\|f\|^2`$. MINPACK's own computation of `prered` and `dirder` is left in place; its results are overwritten when there are bounds.

### 5.5 The safeguard: the Cauchy step

Let $`s(t) = P(x - t D^{-2} g) - x`$ be the scaled projected-gradient path: the steepest-descent direction, bent along the faces of the box [[CGT88a]](#ref-cgt88a). The **Cauchy step** $`s_C = s(t)`$ is taken at the first value of

```math
t = t_0\, 2^{-k}, \quad k = 0, 1, \dots, 59, \qquad t_0 = \frac{\Delta}{\|D^{-1} g\|} ,
```

such that $`g^\top s(t) < 0`$ and

```math
q(s(t)) - q(0) \le \mu_0\, g^\top s(t), \qquad \mu_0 = 0.1 .
```

This is a backtracking (Armijo) point, as in [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90):
- the inequality above is the decrease part of Moré's condition (3.3) ([[Mor88]](#ref-mor88), p. 6). Its other part, $`\|Ds(t)\| \le \mu_2\Delta`$, holds with $`\mu_2 = 1`$ at every trial: the unprojected step $`t D^{-2} g`$ has $`\|D\,t D^{-2} g\| = t\|D^{-1}g\| \le \Delta`$, and the projection only shortens each component;
- Moré's condition (3.4), that the step is not too short, holds with $`\gamma_2 = 1/2`$ whenever at least one halving occurred, since $`2t`$ failed the decrease condition. When $`t_0`$ is accepted at once ($`k = 0`$), it holds if $`\|Ds(t_0)\| > \mu_1\Delta`$ for a fixed $`\mu_1 < 1`$; it is open when the projection makes $`\|Ds(t_0)\| \le \mu_1\Delta`$ ([6.3](#63-checking-the-hypotheses)).

It is not the generalized Cauchy point of [[CGT88a]](#ref-cgt88a) ((9)-(11)), which is the first local minimizer of the model along the path, inside the trust region; [[BMT90]](#ref-bmt90) (p. 316) note that this choice "is not covered by our theory". [[CGT00]](#ref-cgt00) (chapter 12) uses a third form, a Goldstein-type condition ((12.2.1)-(12.2.2), p. 453).

Each trial costs $`O(n^2)`$ (the model decrease of [5.4](#54-the-exact-predicted-reduction)) and no function evaluation. $`t_0`$ uses the whole gradient, including its frozen components (excluding them made no measurable difference, [section 13](#13-tried-and-dropped)). The frozen components of $`s(t)`$ are zero, since the projection puts a frozen variable back on its bound.

**The number of halvings.** With `mode` 1, if $`d_j \ge \|Je_j\|`$ for every variable that moves, then $`\|JD^{-1}\|^2 \le n`$ (H5 in [6.3](#63-checking-the-hypotheses)), and $`-g^\top s(t) \ge \|Ds(t)\|^2/t`$ (the inequality (4.1) of [[Mor88]](#ref-mor88), in the scaled variables). Then

```math
q(s(t)) - q(0) = g^\top s(t) + \tfrac12\|J s(t)\|^2 \le \Bigl(1 - \frac{n t}{2}\Bigr)\, g^\top s(t) ,
```

so the decrease condition holds for every $`t \le 2(1-\mu_0)/n = 1.8/n`$. The 60 values of $`t`$ are then enough unless $`\|D^{-1}g\|`$ is below about $`10^{-18}\, n\Delta`$. When a variable on a bound keeps the provisional $`d_j = 1`$ under a huge column ([5.7](#57-the-scaling)), or with `mode` 2, $`\|JD^{-1}\|`$ is not bounded this way, and many more halvings can be needed: 52 to 55 on HATFLDB in [6.5](#65-known-limitations). The rescaling of the radii ([5.7](#57-the-scaling)) can add about $`\log_2 R`$ halvings, where $`R`$ is the product of the rescaling factors so far. Measured on the 84 runs of the hard problems ([11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17), both modes) and on the 774 runs of the MGH probe of [6.5](#65-known-limitations), the search ran out of its 60 values in 6 and 43 runs, each time at the last step of the run (a decrease at rounding level at the stop), except on Bard (MGH 8) with $`n = 3`$ and a bound on $`x_1`$, which has no minimizer in the box (4 runs, 15 to 17 times each, as before the rescaling). The last try below then succeeded 4 times out of 109, and changed none of these results.

**The last try.** When the 60 values fail, the search tries $`\hat t = \min(t_0, 1.8/\hat\beta)`$, with $`\hat\beta = \|R\,\Pi^\top D^{-1}\|_F^2 = \|JD^{-1}\|_F^2 \ge \|JD^{-1}\|^2`$, computed from the QR factors in $`O(n^2)`$. By the bound above with $`\hat\beta`$ in place of $`n`$, the decrease condition holds at $`\hat t`$ in exact arithmetic whenever the projected path moves, so a point that is not stationary always has a Cauchy point, up to rounding. In `tlmbcc`, it changes 2 runs in double precision, both on HATFLDB with a huge Jacobian, where the 60 values are known to be short, and 7 with the x87 long double: HATFLDB with a huge Jacobian, and Kojima-Shindo from $`x = 2`$ with `lmder1_bc` (25 to 81 calls, `info` 3 to 1); all still pass. At a converged point, the last try can find a decrease at rounding level and so delay the final stop.

**The repair.** If the candidate step $`s`$ of [5.3](#53-shortening-and-snapping) leaves a bound that is active at $`x + s_C`$, its components on those bounds are set to those of $`s_C`$, which puts $`x_j + s_j`$ back on the bound; the other components of $`s`$ are kept, and the model decrease of the repaired step is computed again, exactly ([5.4](#54-the-exact-predicted-reduction)). A repaired step counts as shortened. It stays in the box, and every bound active at $`x + s_C`$ is active at $`x + s`$ (H6 in [6.3](#63-checking-the-hypotheses)).

**The test.** The candidate step, repaired or not, is kept only if

```math
q(0) - q(s) \;>\; 0
\qquad\text{and}\qquad
q(0) - q(s) \;\ge\; \kappa\,\bigl(q(0) - q(s_C)\bigr), \quad \kappa = 0.1 .
```

Otherwise, $`s_C`$ is taken, and the step counts as shortened. With the decrease condition of $`s_C`$, the test gives $`q(s) - q(0) \le \kappa\mu_0\, g^\top s_C = 0.01\, g^\top s_C`$.

**Why the repair.** Before #252, a step that left a bound active at the Cauchy point was rejected outright, and the Cauchy step taken. Freezing ([5.2](#52-freezing)) already zeroes the steps that the gradient pushes out of the box, so that rule rejected the LM step only through (a) a variable on a bound with $`g_j = 0`$, which is not frozen but which the Cauchy path leaves on its bound (#231), or (b) a variable off its bound that the Cauchy path reaches and the LM step does not. On the Moré-Toraldo seed 5 (problem 17 of [10.1](#101-tlmbcc)), 111 of the 139 Cauchy replacements of `lmder_bc` came from that rule alone, all of kind (b), although the LM step often had 10 to 20 times the Cauchy decrease; with the repair (and the radius of [5.6](#56-the-trust-region-radius)), 21 of its 91 steps are Cauchy steps, 4 of them after a repair that failed the decrease test (measured during #252).

The test has the form of conditions (12) and (155) of [[CGT88a]](#ref-cgt88a), and AA.1b and AA.5 of [[CGT00]](#ref-cgt00), with the backtracking Cauchy point in place of theirs. Whether their identification theorems hold with it has not been checked ([6.4](#64-what-this-gives-and-the-gaps)). Near a non-degenerate solution, freezing selects the same variables as the Cauchy step, so the candidate step normally needs no repair and passes, and the iteration is unchanged.

**No Cauchy point.** The decrease condition holds for every small enough $`t`$ if the projected path moves, so the search fails only if the path does not move (the gradient is zero on the variables that are not frozen), if 60 values are not enough (above), or by rounding. If the 60 values of $`t`$ (from $`t_0`$ down to about $`10^{-18}\,t_0`$) and the last try (above) all fail, there is no Cauchy point: the candidate step is then not repaired, and is kept if it decreases the model. If it does not decrease the model either, the step is zero, its predicted and actual reductions are 0, the radius drops to 0, and MINPACK's tests stop the solver (`ftol` and `xtol` together give `info` 3).

### 5.6 The trust-region radius

The ratio test is unchanged ($`\rho \ge 10^{-4}`$), and uses the exact predicted reduction. There are two radii:
- $`\Delta`$, the radius of the theory: it bounds the Cauchy step, and it is the radius of the `xtol` test;
- $`\Delta_L \le \Delta`$, the radius of the LM step only: `lmpar` computes $`p`$ for the radius $`\min(\Delta, \Delta_L)`$. $`\Delta_L`$ is **binding** when $`\Delta_L < \Delta`$ and `lmpar` returned $`\lambda > 0`$.

The update of $`\Delta`$ is:

- **Poor step** ($`\rho \le 1/4`$): MINPACK's rule $`\Delta^+ = \tau\min(\Delta, 10\|Ds\|)`$ is kept, with $`\|Ds\|`$ the length of the step taken. Since $`\tau \in [0.1, 0.5]`$, $`\Delta^+ \in [\sigma_1 \min(\|Ds\|, \Delta), \sigma_2\Delta]`$ with $`\sigma_1 = 0.1`$ and $`\sigma_2 = 0.5`$: this is the rule of [[Mor88]](#ref-mor88) (p. 5), and a variant allowed by [[BMT90]](#ref-bmt90) (p. 314). After a short step, it can make $`\Delta^+`$ much smaller than $`0.1\Delta`$, which [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00) do not allow (H4 in [6.3](#63-checking-the-hypotheses)).
- **Good step** ($`\rho \ge 3/4`$, or $`\lambda = 0`$ and $`\rho > 1/4`$):

```math
\Delta^+ =
\begin{cases}
\max(\Delta,\ 2\|Ds\|) & \text{if the step was shortened (scaled, with zeroed components, repaired, or the Cauchy step)},\\
\Delta & \text{if it was not, and } \Delta_L \text{ was binding},\\
2\|Ds\| & \text{otherwise (MINPACK's rule)}.
\end{cases}
```

- **Otherwise** ($`1/4 < \rho < 3/4`$ and $`\lambda > 0`$), $`\Delta`$ is kept, as in MINPACK.

The theory requires $`\Delta^+ \ge \Delta`$ after a very successful step, $`\rho \ge 3/4`$ here ([[Mor88]](#ref-mor88), p. 5; [[CGT88a]](#ref-cgt88a), (21); [[BMT90]](#ref-bmt90), p. 314). On `lmpar`'s normal exit, $`\|Dp\| \ge 0.9\min(\Delta, \Delta_L)`$ whenever $`\lambda > 0`$, so $`2\|Dp\|`$ is an expansion when $`\Delta_L`$ does not bind. A shortened step can be much shorter than $`\Delta`$, and then MINPACK's rule would *shrink* the radius after a good step; the maximum prevents that. When $`\Delta_L`$ binds, $`2\|Dp\|`$ can be smaller than $`\Delta`$ too, so $`\Delta`$ is kept, which [[BMT90]](#ref-bmt90) (p. 314) allows after a successful step. The maximum is applied only to shortened steps: applied to every step, it stops the radius from ever shrinking after Gauss-Newton steps ($`\lambda = 0`$) near a solution, so the `xtol` test cannot end the iteration ([section 13](#13-tried-and-dropped)). Unshortened steps keep MINPACK's rule, so that inactive bounds do not change the iteration. With $`\lambda = 0`$, and with $`\lambda > 0`$ on `lmpar`'s other exits, MINPACK's rule can shrink the radius after a good step; this and the other departures of the radius rule from the theory are in [section 6.3](#63-checking-the-hypotheses) (H4).

The update of $`\Delta_L`$, followed by $`\Delta_L^+ \leftarrow \min(\Delta_L^+, \Delta^+)`$:

- **Poor step:** MINPACK's rule applied to $`\Delta_L`$, $`\Delta_L^+ = \tau\min(\Delta_L, 10\|Ds\|)`$, with the same $`\tau`$;
- **Good step that was shortened:** $`\Delta_L^+ = \max(2\|Ds\|, \Delta_L/2)`$;
- **Good step that was not shortened:** $`\Delta_L^+ = 2\|Ds\|`$ if $`\Delta_L`$ was binding, and $`\Delta^+`$ otherwise;
- **Otherwise**, $`\Delta_L`$ is kept.

*Why.* After a shortened step, cmpfit sets its single radius to $`2\|Ds\|`$; the smaller radius raises $`\lambda`$, so that the next LM steps fit in the box. cminpack keeps $`\Delta`$ at least as large after a good shortened step, for H4, so that with a single radius its next LM steps, with $`\lambda \approx 0`$, pointed out of the box again, were cut to a tiny $`\alpha`$ and replaced by Cauchy steps. This is what led NONSCOMP with $`n = 25`$ into its valley (#247) and made the Moré-Toraldo seed 5 slow (#230), as traced in #253. $`\Delta_L`$ gives the LM step cmpfit's small radius, while $`\Delta`$, which the theory constrains, keeps its rules. The floor $`\Delta_L/2`$ matters: with $`\Delta_L^+ = 2\|Ds\|`$ alone, `tlmbcc` fails on HATFLDB with a huge Jacobian from $`x_3 = 0`$. In the middle band, keeping $`\Delta_L`$ is better than letting it grow ($`\Delta_L^+ = \min(\Delta, 2\Delta_L)`$): on NONSCOMP with $`n = 25`$ and `mode` 2, growing it gave a step with $`\rho = -82`$, after which MINPACK's poor-step rule collapsed both radii and the iterates stalled at $`\Delta = \Delta_L = 3.7 \cdot 10^{-5}`$ until `maxfev`. A side effect: when $`\Delta_L`$ binds, `lmpar`'s non-normal exits ([6.3](#63-checking-the-hypotheses)) no longer shrink $`\Delta`$.

- **First iteration:** MINPACK reduces the initial radius to the first step's length. The bounded version uses the length of the LM step *before* shortening, for $`\Delta`$ and for $`\Delta_L`$, which starts equal to $`\Delta`$. Otherwise, a start near a bound would make the radius tiny, and the `xtol` test ($`\Delta \le \text{xtol}\cdot\|Dx\|`$, [L480](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L480)) would stop the solver far from the solution.

So $`0 < \Delta_L \le \Delta`$ at every iteration, unless a zero step makes both radii 0 (and MINPACK's tests then stop the solver). Both radii are scaled by the same factor when the scaling grows ([5.7](#57-the-scaling)).

### 5.7 The scaling

With `mode` 1, MINPACK's $`d_j`$ is the largest column norm seen so far, and never decreases. Bounded iterates can be exactly on a bound, where the Jacobian can be huge (e.g. $`d\sqrt{x}/dx`$ at $`x = 0`$), and one such norm would make $`x_j`$'s scale huge for the rest of the run, freezing it in practice. So:
- **$`d_j`$ is not updated while $`x_j`$ is on a bound;**
- **at the first iteration, $`d_j = 1`$ for a variable that starts on a bound**, as MINPACK does for a zero column (a variable frozen at the start already has a zero column). This value is provisional: once $`x_j`$ leaves the bound, MINPACK's update makes $`d_j`$ the column norm if that is larger. Replacing it by the column norm even when that is smaller is left for later ([section 14](#14-open-questions-and-future-work)).

With `mode` 2, $`D`$ is the user's and is not changed.

**Rescaling the radii** (`mode` 1). When the update at a new Jacobian makes $`D`$ grow, $`\Delta`$ and $`\Delta_L`$ ([5.6](#56-the-trust-region-radius)) are multiplied by the same factor

```math
r = \frac{\|D_{\text{new}}\, s\|}{\|D_{\text{old}}\, s\|} \;\ge\; 1 ,
```

where $`s`$ is the last accepted step, and $`\lambda`$ (only the starting value of `lmpar`) is divided by $`r^2`$. This is skipped at the first iteration. $`\|D_{\text{old}}\, s\|`$ is the accepted step's `pnorm`, and $`s`$ is kept in `wab + n` between iterations, which is free there (no API or ABI change). *Why:* when $`D`$ jumps, the trust region shrinks by the same factor in the units of $`x`$, and the `ftol` or `xtol` test then stops the solver. On HS25 (problem 14 of [10.1](#101-tlmbcc)), the flat start gives $`d_2`$ and $`d_3`$ of about $`10^{-9}`$, and $`d_3`$ grows by $`2.9 \cdot 10^8`$ at the second Jacobian (#246). With the rescaling, the region keeps its size along $`s`$ in the units of $`x`$. *Theory:* every rule of the method is homogeneous of degree 1 in $`(D, \Delta)`$: `lmpar` (with $`\lambda`$ scaled by $`R^2`$), the Cauchy path and its $`t_0`$, the ratio test, the radius rules and the `xtol` test. So with $`R_k = \prod_{i<k} r_i`$, the rescaled method is exactly the method without rescaling, run with the scaling $`\tilde D_k = D_k/R_k`$ and the radii $`\tilde\Delta_k = \Delta_k/R_k`$ (H4 and H5 in [6.3](#63-checking-the-hypotheses)). The only exception is the choice of the variables that the `xtol` test below leaves out, a stopping test.

**The `xtol` test** (`mode` 1). The norm $`\|Dx\|`$ of the `xtol` test, $`\Delta \le \text{xtol}\cdot\|Dx\|`$ (`info` 2 or 3), and of the `info` 7 test, $`\Delta \le \varepsilon\|Dx\|`$, leaves out the variables whose $`d_j`$ is exactly 1: the provisional scale of a variable that started on a bound (or of a zero column, as in MINPACK), as long as its column norm has not exceeded 1. The initial $`\Delta = \text{factor}\cdot\|Dx\|`$ uses the whole norm. *Why:* on HS25 from its standard start, $`x_1 = 100`$ sits on its bound with $`d_1 = 1`$, so $`\|Dx\| \approx 100`$ came from $`x_1`$ alone, and the test stopped the solver after one Gauss-Newton step, far from the solution (#246). `info` 7 uses the same norm, so that "`xtol` is too small" cannot be reported before the `xtol` test itself could fire. *Effects:* leaving terms out can only delay an `xtol` stop. A variable whose column norm stays at most 1 is left out for the whole run, as is one whose column norm is exactly 1. If every $`d_j`$ is 1, $`\|Dx\| = 0`$, and neither test fires unless the radius drops to 0 (after a zero step, where $`\Delta \le \text{xtol}\cdot\|Dx\|`$ reads $`0 \le 0`$): the run ends on `ftol`, `gtol`, a zero residual or `maxfev`. With `mode` 2, and without bounds, the tests are MINPACK's. (cmpfit leaves out of its $`\|Dx\|`$ only the parameters the user fixed.) This is a stopping test: no hypothesis of [section 6](#6-convergence) covers it, and no convergence result changes.

#### Measurements

The measurements use HATFLDB, a test problem of `tlmbcc` (the test program of [section 10.1](#101-tlmbcc), problem 4): $`f_1 = x_1 - 1`$ and $`f_i = x_{i-1} - \sqrt{x_i}`$ for $`i = 2, 3, 4`$, with $`x \ge 0`$ and $`x_2 \le 0.8`$, whose Jacobian is infinite on the faces $`x_i = 0`$. Its derivative of $`\sqrt{x}`$ is capped at $`x = c`$, which gives a column norm of about $`1/(2\sqrt{c})`$ on a face, and its standard start is $`x_i = 0.1`$. The tables count **calls**, in double precision: calls to the user function, counted in the callback; lower is better. For `lmder1_bc`, a function or a Jacobian evaluation is one call. The callback of `lmstr1_bc` returns one row of the Jacobian per call, so a Jacobian costs $`m`$ calls ($`m = 4`$ here).

The first rule, on HATFLDB from the standard start with `lmder1_bc` (calls before and after the rule):

| $`c`$ | calls before | calls after |
|---|---|---|
| $`\sqrt{\varepsilon}`$ | 48 | 36 |
| $`\varepsilon`$ | 83 | 55 |
| $`10^{-30}`$ | 137 | 87 |
| $`\varepsilon^2`$ | wrong point (`info` 1) | 87 |

On the MGH problems (the test problems of Moré, Garbow and Hillstrom [[MGH81]](#ref-mgh81) in cminpack's `examples/testdata/ssq.data`, [section 10.1](#101-tlmbcc)) with inactive or halfway bounds, no run changes between pass and fail; the evaluation totals change by $`-0.1\%`$ to $`+7\%`$, almost all on MGH 14 from $`100\,x_0`$, which is not stationary either way.

Without the second rule, a huge derivative on the face at the starting point still set a huge scale. The second rule, on HATFLDB started from $`x_3 = 0`$ (calls before and after the rule):

| $`c`$ | `lmder1_bc` calls before | `lmder1_bc` calls after | `lmstr1_bc` calls before | `lmstr1_bc` calls after |
|---|---|---|---|---|
| $`\sqrt{\varepsilon}`$ | 968 | 38 | 2411 | 92 |
| $`\varepsilon`$ | wrong point (`info` 1) | 58 | wrong point (`info` 1) | 142 |
| $`10^{-30}`$ | wrong point (`info` 2) | 102 | wrong point (`info` 2) | 252 |
| $`\varepsilon^2`$ | wrong point (`info` 2) | 106 | wrong point (`info` 2) | 262 |

`lmdif1_bc`, whose differences do not see the cap, goes from 151 to 92 calls. In `tlmbcc`, the only other run that changes is combustion (problem 6 of [section 10.1](#101-tlmbcc), a chemical equilibrium in 5 variables), where every variable starts on its lower bound: 184 to 162 calls with `lmder1_bc`, 523 to 477 with `lmdif1_bc` and 520 to 462 with `lmstr1_bc`, with the same solution. From $`x_2 = 0`$, `lmstr1_bc` with $`c = \sqrt{\varepsilon}`$ or $`\varepsilon`$ reached the solution before (117 and 212 calls), and no longer does: it reaches `maxfev` after 2496 calls in the slow progress of [6.5](#65-known-limitations), and returns `info` 1 at a wrong point after 167 calls. `lmder1_bc` and `lmdif1_bc` failed from there before and after ([6.5](#65-known-limitations)).

With `mode` 2 and $`D = I`$, on HATFLDB:
- `lmder_bc` converged from the standard start and from $`x_3 = 0`$ with every cap tried (22 to 46 calls), and from $`x_2 = 0`$ except with the cap $`\varepsilon`$, where it stops at a wrong point (`info` 3 after 9 calls);
- from $`x_3 = x_4 = 0`$ with the caps $`10^{-30}`$ and $`\varepsilon^2`$, it stops at once at the start, as with `mode` 1 ([6.5](#65-known-limitations));
- `lmstr_bc` from $`x_2 = 0`$ with the derivative capped at $`10^{-30}`$ or $`\varepsilon^2`$ stops at a wrong point. A likely explanation, not measured, is that `rwupdt` applies unpivoted Givens rotations to columns of norm about $`10^{15}`$; `lmstr_bc` is the less robust choice for such problems.

So `mode` 2 helps on Jacobians that are huge on a face, but not in every case.

### 5.8 Finite differences (`lmdif_bc`)

The function is never evaluated outside the box. For column $`j`$, with $`\eta = \sqrt{\max(\text{epsfcn}, \varepsilon)}`$ and $`h = \eta|x_j|`$ (or $`\eta`$ if $`x_j = 0`$):
- the difference point is $`x_j + h`$, or $`x_j - h`$ if $`x_j + h > u_j`$;
- if the box is narrower than $`h`$ on both sides, the point is the farther bound;
- the column divides by the actual step, which may differ from $`h`$ (rounding, or a point clamped to the box);
- a fixed variable ($`\ell_j = u_j`$) gets a zero column without any function evaluation.

**The retry rule.** After a step onto a bound at or near 0, other variables can be left within rounding of 0 (for example $`10^{-16}`$ or $`3 \cdot 10^{-8}`$). The step $`\eta|x_j|`$ then changes $`f`$ only by rounding, so the column is zero or noise, the scaled gradient vanishes, and the solver reports convergence at a wrong point. So, if $`|x_j| < 1`$ and

```math
|f_i(x + h e_j) - f_i(x)| \le 10\,\varepsilon \max_k |f_k(x)| \quad \text{for every } i ,
```

the column is computed again, once, with the step $`\eta`$ (still towards the inside). The retry is skipped when its point is the first one (for $`x_j = 0`$, whose step is already $`\eta`$, or when both points are clamped to the same bound). A column that is genuinely constant, with $`|x_j| < 1`$, costs one extra evaluation per Jacobian.

The change is compared with the *largest* residual, not with $`|f_i|`$: a residual that is itself tiny, such as $`f_3 = x_3`$ in the helical valley (MGH 5), must not count as a change. Comparing with $`|f_i|`$, the first version of this rule stopped `lmdif1_bc` on the helical valley with $`x_1 \le 0`$ at $`\|f\| = 25`$ instead of 2.488. a60e60d fixed it.

`nfev` counts every evaluation, including the retries.

### 5.9 `lmstr_bc`

`lmstr` does not store $`J`$: it builds the triangular factor $`R`$ one Jacobian row at a time with `rwupdt`. If $`J = QR`$, zeroing column $`j`$ of $`J`$ only zeroes column $`j`$ of $`R`$, which stays triangular. So `lmstr_bc` builds $`R`$ exactly as `lmstr` does, computes the gradient as $`g = R^\top(Q^\top f)`$, zeroes the frozen columns of $`R`$, and lets `lmstr`'s existing rank-deficient path (`qrfac` with pivoting) handle the zero diagonal. The rest is the iteration of `lmder_bc`.

## 6. Convergence

There is no proof written for this exact method. It is built instead to meet the hypotheses of published theorems for trust-region methods with bounds, and this section goes through them one by one, including the points where it departs from them.

### 6.1 What is known for MINPACK

[[Mor78]](#ref-mor78) (Theorem, p. 113) states, for $`f`$ continuously differentiable, that the iterates of its Algorithm (7.1) satisfy

```math
\liminf_{k\to\infty} \|(J_k D_k^{-1})^\top f_k\| = 0 .
```

This becomes $`\liminf \|J_k^\top f_k\| = 0`$ if $`J`$ is bounded, and a full limit if $`J`$ is uniformly continuous. The proof is "presented elsewhere". Algorithm (7.1) is an idealization of MINPACK's iteration:
- $`\lambda = 0`$ if the Gauss-Newton step has $`\|Dp\| \le (1+\sigma)\Delta`$, and otherwise $`\lambda > 0`$ with $`\bigl|\|Dp\| - \Delta\bigr| \le \sigma\Delta`$, which `lmpar` reaches only on its normal exit ([6.3](#63-checking-the-hypotheses));
- after a poor step, $`\Delta^+ \in [\Delta/10, \Delta/2]`$, where MINPACK uses $`\tau\min(\Delta, 10\|Dp\|)`$;
- after a good step, $`\Delta^+ = 2\|Dp\|`$, as in MINPACK, including when $`\lambda = 0`$ and $`2\|Dp\| < \Delta`$;
- $`D`$ is updated as with `mode` 1.

With $`\lambda > 0`$, $`2\|Dp\| \ge 2(1-\sigma)\Delta`$ is an expansion. The proof probably uses this (an inference, since the proof is not available), and shortened steps break it.

### 6.2 The theory for bounds

The class of methods analysed by [[CGT88a]](#ref-cgt88a) (bounds and diagonal scaling, the setting closest to this one), by [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90) (convex sets), by [[CGST93]](#ref-cgst93) (who also allow scaled norms and inexact gradients) and in [[CGT00]](#ref-cgt00) (chapter 12) requires, at every iteration:
- **(H1)** a step in the box, with $`\|Ds\| \le (1+\sigma)\Delta`$;
- **(H2)** a model decrease at least a fixed fraction of that of a Cauchy step, which each reference defines in its own way ([5.5](#55-the-safeguard-the-cauchy-step));
- **(H3)** the ratio test with the model decrease of the step actually taken;
- **(H4)** a radius update within fixed bounds: $`\Delta^+ \ge \Delta`$ after very successful steps, and, after the others, $`\Delta^+`$ in an interval such as $`[\sigma_1 \min(\|Ds\|, \Delta), \sigma_2\Delta]`$ ([[Mor88]](#ref-mor88), after a poor step) or $`[\gamma_0\Delta, \gamma_1\Delta]`$ ([[CGT88a]](#ref-cgt88a), after an unsuccessful step);
- **(H5)** model Hessians that stay bounded, and a scaling bounded below and above.

Under these:
- **Global convergence.** Every limit point of the iterates is stationary ([[BMT90]](#ref-bmt90), Theorem 5.4; [[CGT00]](#ref-cgt00), p. 459). [[BMT90]](#ref-bmt90), Theorem 5.4 needs only $`\phi`$ continuously differentiable on the box and bounded model Hessians: for least squares, $`f`$ continuously differentiable and $`J`$ bounded on a bounded level set, with the scaling of H5, are enough. Under the stronger assumptions of [[CGT88a]](#ref-cgt88a), Theorem 11 (AS.1 to AS.6 below), the stationarity measure $`\|P(x_k - D_k^{-2} g_k) - x_k\|`$ tends to 0.
- **Identification of the active bounds.** If, in addition, the step keeps the bounds active at the Cauchy point **(H6)**, the bounds active at a non-degenerate limit point are identified after finitely many iterations ([[CGT88a]](#ref-cgt88a), Theorem 14; [[CGT00]](#ref-cgt00), Theorem 12.3.8 and Corollary 12.3.9). Theorem 14 of [[CGT88a]](#ref-cgt88a) assumes AS.1 to AS.7: a compact level set with a nonempty interior (AS.1), $`\phi`$ twice continuously differentiable (AS.2), bounded scaling matrices (AS.3, AS.5), conditions on the model Hessians (AS.4, AS.6), and strict complementarity at every limit point (AS.7). It also assumes that algorithm's generalized Cauchy point and radius rule, which are not this method's ([5.5](#55-the-safeguard-the-cauchy-step), [6.3](#63-checking-the-hypotheses)). A gap in its proof was reported in [[BMT90]](#ref-bmt90), p. 309, which says that the authors had filled it in a paper submitted for publication. [[BM88]](#ref-bm88) (Corollary 3.6) show why some rule such as H6 is needed: on a box, identification is equivalent to the projected gradient tending to zero, which global convergence alone does not give. [[BMT90]](#ref-bmt90), Theorem 7.2 proves identification for its own Cauchy point, which is the kind used here, but it assumes that $`\{x_k\}`$ converges and a model accuracy condition, (5.3), that the Gauss-Newton model meets when $`\sum_i f_i \nabla^2 f_i`$ vanishes at the limit (zero residuals, or linear residuals).
- **Local behaviour** (an observation, not a theorem). After identification, every step stays on the face of the solution, and the iteration is MINPACK's LM iteration on the free variables: quadratic for zero residuals, linear otherwise, and fast when the residual is small.

### 6.3 Checking the hypotheses

**`lmpar`'s exits.** `lmpar` ([`src/lmpar.c` L277-288](https://github.com/devernay/cminpack/blob/8e47b67daa7c46493c5f7521a101c33fecb1f2bb/src/lmpar.c#L277-L288)) iterates on $`\lambda`$ and stops on the first of:
- $`\bigl|\|Dp\| - \Delta\bigr| \le 0.1\Delta`$, the normal exit, which gives $`0.9\Delta \le \|Dp\| \le 1.1\Delta`$;
- its lower bound on $`\lambda`$ is zero and $`\|Dp\| - \Delta`$ is negative and has not increased: then $`\|Dp\| < \Delta`$, smaller by an arbitrary factor. The lower bound starts at zero when $`R`$ is rank-deficient, which is every iteration with a frozen variable, and stays zero until a trial gives $`\|Dp\| > \Delta`$, so this exit is common with bounds;
- 10 iterations: then $`\|Dp\|`$ is not constrained;
- $`\|Dp\| = 0`$.

The two-sided bound $`0.9\Delta \le \|Dp\| \le 1.1\Delta`$ holds only for the normal exit; the upper bound $`\|Dp\| \le 1.1\Delta`$ holds on every exit except the 10th iteration, and for $`\lambda = 0`$ before the iteration starts.

**H1, steps in the box.** H1 needs only the upper bound: `lmpar` returns $`p`$ with $`\|Dp\| \le 1.1\min(\Delta, \Delta_L) \le 1.1\Delta`$ ($`\sigma = 0.1`$) on every exit except the 10th iteration, where $`\|Dp\|`$ is not bounded. With bounds, a step with $`\|Dp\| > 1.1\min(\Delta, \Delta_L)`$ is scaled back to that length and counts as shortened, so H1 holds on every exit (this never happened in the measurements of #252: no run of the hard problems or of the MGH probe reached it). Shortening and zeroing only reduce $`\|Ds\|`$, snapping moves a component by a rounding error, and $`\|Ds_C\| \le \Delta`$ at every trial ([5.5](#55-the-safeguard-the-cauchy-step)). A repaired step takes each component either from the shortened step or from $`s_C`$, so $`\|Ds\|^2 \le (1.1\Delta)^2 + \Delta^2`$ and $`\|Ds\| \le 1.49\,\Delta`$: H1 holds with $`\sigma \approx 0.49`$ for repaired steps (the largest $`\|Ds\|/\Delta`$ of a repaired step measured during #252 was 1.093). All trial points are in the box by construction, and the tests check that the function is never called outside it.

**H2, sufficient decrease.** The safeguard enforces it with $`\kappa = 0.1`$, for the step taken (repaired or not), against a Cauchy step computed for the full radius $`\Delta`$, not $`\min(\Delta, \Delta_L)`$, that satisfies condition (3.3) of [[Mor88]](#ref-mor88) (decrease with $`\mu_0 = 0.1`$, and length with $`\mu_2 = 1`$) and, after at least one halving, condition (3.4) with $`\gamma_2 = 1/2`$ ([5.5](#55-the-safeguard-the-cauchy-step)). The model decrease is exact ([5.4](#54-the-exact-predicted-reduction)). Two departures:
- the backtracking starts at the trust-region boundary, $`t_0 = \Delta/\|D^{-1}g\|`$, instead of a fixed $`\gamma_1`$. When $`t_0`$ is accepted at once and the projection makes $`\|Ds(t_0)\| \le \mu_1\Delta`$, condition (3.4) is not established: $`t_0`$ may be smaller than any fixed $`\gamma_1`$, and no larger $`t`$ was tried;
- in floating point, the search stops after 60 values of $`t`$ and the last try of [5.5](#55-the-safeguard-the-cauchy-step), which passes in exact arithmetic. If it fails by rounding, there is no Cauchy point, and the candidate step is kept, without a repair, if it decreases the model. In exact arithmetic the search always ends ([[Mor88]](#ref-mor88), Theorem 4.2). In floating point, 60 values can be too few near convergence, when the decrease is at rounding level, or under a huge column with $`d_j = 1`$, where 52 to 55 halvings were needed in [6.5](#65-known-limitations); [5.5](#55-the-safeguard-the-cauchy-step) bounds the number of halvings with `mode` 1 when $`d_j \ge \|Je_j\|`$.

**H3, ratio test.** The predicted reduction is computed for the step actually taken, $`(-2g^\top s - \|Js\|^2)/\|f\|^2`$. This corrects cmpfit's formula ([section 3.1](#31-cmpfits-method)).

**H4, radius.** Against the rule of [[BMT90]](#ref-bmt90) (p. 314), the one used by its global convergence theorem, with $`\eta_1 = 10^{-4}`$ and $`\eta_2 = 3/4`$:
- after a poor step, $`\min(0.1\Delta, \|Ds\|) \le \Delta^+ \le 0.5\,\Delta`$, within its variant with the lower bound $`\sigma_1\|Ds\|`$, and within the rule of [[Mor88]](#ref-mor88) (p. 5);
- for $`1/4 < \rho < 3/4`$, $`\Delta`$ is kept, or set to $`2\|Ds\|`$ or $`\max(\Delta, 2\|Ds\|)`$ if $`\lambda = 0`$, all allowed by [[BMT90]](#ref-bmt90);
- for $`\rho \ge 3/4`$, when the step was shortened (including a repaired step), $`\Delta^+ = \max(\Delta, 2\|Ds\|) \ge \Delta`$, as required. When it was not and $`\Delta_L`$ was binding, $`\Delta^+ = \Delta`$. Otherwise, MINPACK's $`\Delta^+ = 2\|Dp\|`$ is kept. If $`\lambda > 0`$ and `lmpar` took its normal exit, $`\|Dp\| \ge 0.9\Delta`$ (since $`\Delta_L`$ did not bind), so $`\Delta^+ \ge 1.8\Delta`$. **If $`\lambda = 0`$** (the Gauss-Newton step is inside the region), **or if `lmpar` took another exit** (above), $`2\|Dp\|`$ can be smaller than $`\Delta`$, and the radius shrinks after a very successful step: a departure from H4.

$`\Delta_L`$ is not constrained by the theory: it only changes the trial step, which the safeguard then tests against the Cauchy step at $`\Delta`$ (H2), and $`\Delta_L \le \Delta`$ keeps H1. Without the exception "keep $`\Delta`$ when $`\Delta_L`$ binds", $`\Delta^+ = 2\|Ds\| < \Delta`$ could follow a very successful step, a new departure from H4. With `mode` 1, the rescaling of [5.7](#57-the-scaling) multiplies $`\Delta`$ by $`r \ge 1`$; in the equivalent form ($`\tilde\Delta = \Delta/R`$), $`\tilde\Delta`$ follows the rules above unchanged, so H4 holds there with the same constants.

The radius shrinking with $`\lambda = 0`$ is MINPACK's own behaviour, and Algorithm (7.1) of [[Mor78]](#ref-mor78) has it too ([6.1](#61-what-is-known-for-minpack)), but its other exits and its poor-step rule differ from (7.1)'s. Applying the maximum to these steps too would stop the radius from ever shrinking near a solution, so that the `xtol` test could not end the iteration ([section 13](#13-tried-and-dropped)), which is why the exception is kept.

The rules of [[Mor88]](#ref-mor88) (p. 5) and [[CGT88a]](#ref-cgt88a) ((21)-(24)), on which the identification theorem of [[CGT88a]](#ref-cgt88a) rests, are stricter, and so is Algorithm 12.2.1 of [[CGT00]](#ref-cgt00) (step 4): $`\Delta^+ \le \Delta`$ for $`\eta_1 \le \rho < \eta_2`$, with a lower bound $`\sigma_2\Delta`$ or $`\gamma_1\Delta`$, and, in [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00), $`\Delta^+ \ge \gamma_0\Delta`$ for a fixed $`\gamma_0 > 0`$ after every step. MINPACK's rules depart from these: after a short poor step, $`\Delta^+`$ can be much smaller than $`0.1\Delta`$ (against [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00)); and with $`\lambda = 0`$, $`\Delta^+ = 2\|Dp\|`$ can be anywhere in $`(0, 2.2\Delta]`$ for $`\rho > 1/4`$ (against all three). These departures are not covered by the identification theorems ([6.4](#64-what-this-gives-and-the-gaps)).

**H5, bounded model and scaling.** The model Hessian is $`D^{-1}J^\top JD^{-1}`$ in the scaled variables.
- With `mode` 1, $`d_j \ge \|Je_j\|`$ for the free variables, so its norm is at most $`\|JD^{-1}\|_F^2 \le n`$, without assuming that $`J`$ is bounded ([[CGT88a]](#ref-cgt88a), AS.4).
- The scaling is bounded below, since $`d_j`$ starts positive and never decreases ([[CGT88a]](#ref-cgt88a), AS.3); not updating $`d_j`$ while $`x_j`$ is on a bound keeps that property.
- It is bounded above if $`J`$ is bounded on the level set ([[CGT88a]](#ref-cgt88a), AS.5; [[BMT90]](#ref-bmt90), pp. 316-317), for example if the level set is compact.
- With `mode` 2, $`D`$ is constant, and H5 holds if $`J`$ is bounded on the level set.
- With `mode` 1, the rescaling of the radii ([5.7](#57-the-scaling)) makes the method that of the scaling $`\tilde D_k = D_k/R_k`$. Since $`D`$ only grows, each $`r_k \ge 1`$ and $`r_k \le \max_j d_{j,k+1}/d_{j,k}`$, so $`1 \le R_k \le C = \prod_j d_j^{\max}/d_j^0`$, which is finite if and only if $`D`$ is bounded. So H5 holds for $`\tilde D`$, bounded above by $`D^{\max}`$ and below by $`D^0/C`$, with constants worse by the factor $`C`$, which can be huge ($`2.9 \cdot 10^8`$ on HS25, and more from flat starts where $`d_j^0 \approx 10^{-9}`$), and $`\tilde D`$ is no longer monotone. [[CGT88a]](#ref-cgt88a) allows any nonsingular diagonal $`D_k`$ with AS.3 ($`\|D_k^{-1}\| \le \sigma_1`$, pp. 437-438) and AS.5 ($`\|D_k\| \le \sigma_2`$, p. 449), and its Cauchy path uses the same scaled direction (its (7)), so it covers this directly; [[BMT90]](#ref-bmt90) (pp. 316-317) allows uniformly bounded $`D_k`$ and $`D_k^{-1}`$ for the norms, but its Cauchy path is unscaled, so it needs a short extra argument.

One caveat: for a variable on a bound that is not frozen, the column norm is not taken into account while it stays on the bound (including at the first iteration, where $`d_j = 1`$), so $`d_j \ge \|Je_j\|`$ can fail for that column during those iterations. The model Hessian is still bounded if $`J`$ is bounded on the level set.

**H6, keeping the Cauchy point's active bounds.** The repair ([5.5](#55-the-safeguard-the-cauchy-step)) enforces it exactly for every step taken, except when there is no Cauchy point (see H2). It also counts the bounds on which the gradient is zero, which the Cauchy path does not leave; before the repair, this rejected good steps ([6.5](#65-known-limitations), item 2), while now it only puts such a variable back on its bound.

**Finite differences.** The theorems assume exact gradients, or gradient errors of order $`\Delta`$ ([[CGST93]](#ref-cgst93), (2.13)). The forward differences of `lmdif_bc` have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so the results apply to `lmdif_bc` only approximately, as for the unbounded `lmdif`.

### 6.4 What this gives, and the gaps

For `lmder_bc` and `lmstr_bc`, up to the departures listed below:
- **every limit point is stationary** for the bounded problem, if $`f`$ is continuously differentiable and $`J`$ is bounded on a bounded level set ([[BMT90]](#ref-bmt90), Theorem 5.4, and H5). Theorem 5.4 uses only its conditions (3.5)-(3.8) on the step, which H1 (with $`\mu_2 \approx 1.49`$ for repaired steps) and H2 give, with the short extra argument of H5 for its unscaled Cauchy path;
- **the whole sequence converges to an isolated limit point** ([[BMT90]](#ref-bmt90), Theorem 6.5, p. 329): it assumes its condition (6.4) at the limit points and $`\langle g_k, s_k\rangle \le 0`$ for every step (its (6.5)), which holds for every step taken, since a positive model decrease with the positive semidefinite model Hessian $`J^\top J`$ gives $`g^\top s < 0`$. Its Theorem 6.6 and Corollary 6.7 also assume its (6.7), which is H6, kept exactly by the repair;
- **at a non-degenerate limit point, the active bounds are expected to be identified** after finitely many iterations, after which the iteration is MINPACK's Levenberg-Marquardt iteration on the free variables. The theorems that give this ([[CGT88a]](#ref-cgt88a), Theorem 14; [[CGT00]](#ref-cgt00), Theorem 12.3.8) need more: $`f`$ twice continuously differentiable, a compact level set with a nonempty interior, strict complementarity at every limit point (AS.1 to AS.7 in [6.2](#62-the-theory-for-bounds)), and their own Cauchy point and radius rule. [[BMT90]](#ref-bmt90), Theorem 7.2 (p. 332) fits the Cauchy point used here, and its hypothesis (6.7) is H6; it also needs the iterates to converge ($`x_k \to x^*`$, which Theorem 6.5 gives at an isolated limit point) and its model accuracy condition (5.3), which the Gauss-Newton model meets when $`\sum_i f_i \nabla^2 f_i`$ vanishes at the limit (zero or linear residuals). That these conditions together give identification for this method has not been written out.

A written proof of global convergence is in draft PR #254 (`docs/box-constraints-proof.md`), to be merged after this change (#252).

The departures:
- the start of the Cauchy search at $`t_0`$, and the open case of condition (3.4) of [[Mor88]](#ref-mor88) (H2);
- the limit of 60 values of $`t`$ and the last try, only by rounding (H2);
- the radius shrinking after a very successful unshortened step, with $`\lambda = 0`$ or on `lmpar`'s other exits, when $`\Delta_L`$ does not bind (H4);
- for identification, the poor-step radius below $`\gamma_0\Delta`$ and the $`\lambda = 0`$ rule (H4), and the Cauchy point of [5.5](#55-the-safeguard-the-cauchy-step) in place of that of [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00): whether Theorem 14 of [[CGT88a]](#ref-cgt88a) and Theorem 12.3.8 of [[CGT00]](#ref-cgt00) hold with them has not been checked.

What this does not give:
- **Whole-sequence convergence** without an isolated limit point.
- **Degenerate limit points** (a zero gradient component on an active bound) may not be identified [[BM88]](#ref-bm88); only stationarity is then guaranteed.
- **`lmdif_bc`** is covered only approximately (finite differences, above).
- **Where the solver stops.** Stationarity of the limit points says nothing about the point where MINPACK's `ftol` or `xtol` test (`info` 1 to 3) stops the iteration. With blocked steps, with huge Jacobians on a face ([6.5](#65-known-limitations)), or with large residuals (Freudenstein-Roth), it can stop far from stationarity.
- **A written proof for this exact variant**, including the departures, is not yet in this document (above). [[CKPRS13]](#ref-ckprs13) give a short, self-contained proof of this kind, which can serve as a template.

### 6.5 Known limitations

Items 1, 2, 4 and 5 were fixed by the changes of #252 (the repair of [5.5](#55-the-safeguard-the-cauchy-step), the radius $`\Delta_L`$ of [5.6](#56-the-trust-region-radius), and the rescaling and the `xtol` test of [5.7](#57-the-scaling)); their descriptions are kept, as the record of what those changes address. Items 6 and 7 are what remains, or what those changes made worse. Unless stated otherwise, the measurements of items 1 to 5 were made at 18d30ce on HATFLDB ([5.7](#57-the-scaling)), in double precision, with calls counted as in [5.7](#57-the-scaling). The step lengths, $`\alpha`$, $`\Delta`$ and the number of halvings come from a build of that commit with print statements added, which is not part of the repository. The figures "now" are those of `tlmbcc` after #252, with Apple clang on arm64, in double precision.

**1. Slow progress next to a bound** (#230, fixed).

*Mechanism.* When a variable is close to a bound but neither on it (so not snapped) nor frozen, the LM step can point outward in that variable, and the rule of [5.3](#53-shortening-and-snapping) scales the *whole* step by a small $`\alpha`$. The variable is then on its bound; at the next iteration, zeroing the outward component of the LM step can leave a step that increases the model, so the safeguard takes the Cauchy step, which moves the variable off the bound again. The iteration zigzags with tiny steps, while the radius does not bind.

*Observations.* From $`x_2 = 0`$ (the other $`x_i = 0.1`$), with the derivative capped at $`\sqrt{\varepsilon}`$, `lmder1_bc` reaches `maxfev` after 999 calls (500 function and 499 Jacobian evaluations), far from the solution: the sum of squares is then $`7.85 \cdot 10^{-3}`$, against $`5.57 \cdot 10^{-3}`$ at the solution. At iterations 301 to 305:
- $`x_2`$ alternates between $`0.8`$ (on its bound) and $`0.8 - 2.3 \cdot 10^{-6}`$, and $`x_1`$ moves by about $`\pm 1.9 \cdot 10^{-4}`$;
- from $`x_2 < 0.8`$, the LM step is scaled by $`\alpha \approx 3 \cdot 10^{-5}`$ and kept; from $`x_2 = 0.8`$, the LM step without its $`x_2`$ component increases the model, and the Cauchy step is taken after 21 halvings;
- the radius is about 640 and never binds;
- the sum of squares drops by about $`2.1 \cdot 10^{-7}`$ and $`2.4 \cdot 10^{-8}`$ on alternate iterations.

From the same start, `lmdif1_bc` reaches `maxfev` after 1001 calls and `lmstr1_bc` after 2496 (500 function evaluations and 499 Jacobians of 4 rows). From $`x_3 = x_4 = 0`$ with the cap $`\varepsilon`$, `lmder1_bc` returns `info` 1 at a wrong point after 139 calls, with $`x_2 = 0.8 - 2.4 \cdot 10^{-6}`$, which looks like the same zigzag (`lmstr1_bc` and `mode` 2 converge, in 173 and 72 calls). The first-iteration scaling of [5.7](#57-the-scaling) removed most of the slow progress from $`x_3 = 0`$ and from $`x_3 = x_4 = 0`$ with the cap $`\sqrt{\varepsilon}`$: from $`x_3 = x_4 = 0`$, `lmder1_bc` took 542 calls and `lmstr1_bc` 1676 at a70206a (the commit before that rule), and 67 and 103 now.

The Moré-Toraldo problem with seed 5 (problem 17 of [10.1](#101-tlmbcc): a quadratic with 30 variables, 28 bounds active at the solution, $`\mathrm{cond}(H) = 10^6`$, 90% of the variables on a bound at the start) shows the same pattern without any singularity: `lmder1_bc` converges, but takes 359 calls, about 180 iterations. Traced in double precision, 176 of its 178 steps are shortened, with $`\alpha`$ between $`2 \cdot 10^{-4}`$ and 0.5 and most often limited by the same variable, and 139 of them are replaced by the Cauchy step, so the iteration is mostly projected steepest descent. `lmdif1_bc` needs 5891 of its 6200 calls in double precision with Apple clang and with gcc 16, and reaches `maxfev` with BLAS and LAPACK, with the x87 long double, and in single precision without multiply-add contraction: whether it fits depends on the compiler and its contraction, not on the architecture.

*Cause.* The rule of scaling the whole step by $`\alpha`$, inherited from cmpfit, together with a radius that stays large after a shortened step, so that the next LM steps are cut again, and the safeguard's rejection of every step that left a bound active at the Cauchy point. The Cauchy safeguard keeps the convergence theory of [section 6.2](#62-the-theory-for-bounds), but it does not bound the rate: progress can be arbitrarily slow.

*Now.* The whole-step rule is unchanged, but the repair keeps most of the LM steps that the safeguard used to reject, and $`\Delta_L`$ makes the next LM steps short enough to fit in the box. From $`x_2 = 0`$, with every cap and both modes, the three solvers converge: with the cap $`\sqrt\varepsilon`$, `lmder1_bc` takes 39 calls (999 before), `lmdif1_bc` 111 (1001) and `lmstr1_bc` 116 (2496). On seed 5, `lmder1_bc` takes 183 calls (359 before, about 91 iterations instead of 180), and `lmdif1_bc` 2822 of its 6200 (5891 before), with every compiler, BLAS build and precision tried (2822 to 2853 calls).

*What the tests do.* `tlmbcc` gates the runs from $`x_2 = 0`$ and the `lmdif1_bc` run of seed 5, which it used to print only, as a baseline (issue #230).

**2. A false stop at the start, with a huge Jacobian on a face** (#231, fixed).

*Observations.* From $`x_3 = x_4 = 0`$ ($`x_1 = x_2 = 0.1`$), with the derivative of $`\sqrt{x}`$ capped at $`c = 10^{-30}`$ or $`\varepsilon^2`$ (a column norm of about $`5 \cdot 10^{14}`$ or $`2.3 \cdot 10^{15}`$ on the face), `lmder1_bc` returns `info` 2 after 3 calls, at the starting point, with `mode` 1 and with `mode` 2 ($`D = I`$). `lmstr1_bc` does the same with $`\varepsilon^2`$ (6 calls), and converges with $`10^{-30}`$ (233 calls).

*Mechanism* (traced with `lmder1_bc` and $`c = 10^{-30}`$). $`x_4`$ is on its bound with $`g_4 = 0`$, so it is not frozen, and the Cauchy point leaves it on the bound. The LM step moves $`x_4`$ by about $`10^{-30}`$, so it drops a bound active at the Cauchy point, and the safeguard rejects it, although its model decrease is about 160 times that of the Cauchy step. The Cauchy step needs 52 halvings, since $`d_3 = 1`$ under a column of norm $`5 \cdot 10^{14}`$ ([5.5](#55-the-safeguard-the-cauchy-step)), and it moves $`x_3`$ by $`3 \cdot 10^{-16}`$ only. The step is rejected, the poor-step rule $`\Delta^+ = \tau\min(\Delta, 10\|Ds\|)`$ makes $`\Delta`$ of order $`10^{-15}`$, and the `xtol` test stops the solver. This is not the zigzag of item 1, and `mode` 2 does not help. Two factors are likely: the active-bound test counts a degenerate bound ($`g_4 = 0`$), and the provisional $`d_3 = 1`$ ([5.7](#57-the-scaling)), with which a short Cauchy step makes $`\|Ds\|`$ tiny; neither has been changed and measured.

*Similar early stops, not traced.* From $`x_2 = 0`$, `lmder1_bc` with the cap $`\varepsilon`$ reaches $`x_4 = 0`$ and stops at a wrong point with `info` 3 after 8 calls (9 with `mode` 2); with the caps $`10^{-30}`$ and $`\varepsilon^2`$, it returns `info` 1 at a wrong point with $`x_4 = 0`$ after 20 calls (`mode` 2 converges, in 40 calls).

*Now.* The repair puts $`x_4`$ back on its bound and keeps the rest of the LM step. From $`x_3 = x_4 = 0`$ with the cap $`\varepsilon^2`$, `lmder1_bc` converges in 103 calls and `lmstr1_bc` in 253, and with `mode` 2 in 45 and 102. During #252, all 96 HATFLDB runs (4 caps, 4 starts, 3 solvers, 2 modes) were solved, against 74 before.

*What the tests do.* `tlmbcc` runs HATFLDB with the caps $`\sqrt\varepsilon`$ and $`\varepsilon^2`$ from the standard start, from $`x_3 = 0`$, from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$, with `mode` 1 and 2, and gates every run, except the runs with the cap $`\varepsilon^2`$ from the standard start with `mode` 2 in long double (item 6), from $`x_3 = 0`$ with `mode` 1 in long double, and from $`x_2 = 0`$ and $`x_3 = x_4 = 0`$ with `mode` 1 with a long double wider than x87's ([10.1](#101-tlmbcc), problem 4).

**3. The scaling at the start**, and **`lmstr_bc` with Jacobians that are huge on a face**: see [5.7](#57-the-scaling).

**4. A stall in a curved valley** (issue #247; the bounded runs are fixed, MINPACK's stall remains). NONSCOMP with $`n = 25`$ (problem 12 of [10.1](#101-tlmbcc)), from $`x = 3`$: the three solvers reach `maxfev` (`lmder1_bc` after 5188 calls) with all residuals tiny ($`\|f\| = 5.3 \cdot 10^{-9}`$) but far from the solution along the valley $`x_i = x_{i-1}^2`$: $`x_i - 1`$ doubles with $`i`$, from $`5 \cdot 10^{-9}`$ for $`x_1`$ to 0.097 for $`x_{25}`$, and no variable is on a bound. The unbounded `lmder1` converges from $`x = 3`$ in 35 calls, and the three solvers converge with $`n = 10`$.

*Mechanism* (traced at bfade7f, in double precision on arm64, with print statements in `lmcore` and `lmbc_step`, in a build that is not part of the repository). In the stall, every step is a full LM step, kept by the safeguard, with $`\lambda = 5.4 \cdot 10^{-13}`$, $`\|Dp\| = 0.93\,\Delta`$ and $`\rho = 0.595`$ at every iteration. With $`1/4 < \rho < 3/4`$ and $`\lambda > 0`$, MINPACK keeps $`\Delta`$ ([2.2](#22-minpacks-levenberg-marquardt-iteration)), so $`\Delta`$ stays at $`9.5 \cdot 10^{-5}`$, and each iteration reduces the sum of squares by about $`2 \cdot 10^{-4}`$, relatively. **The unbounded `lmder1`, started from the stalled point, stalls the same way**, so the stall is MINPACK's radius rule in a curved valley along a nearly null direction of $`J`$ (whose condition number is about $`2^{24}`$). The bounds only lead the iterates there: the first steps are cut by the bound $`x_{25} \ge 1`$ ($`\alpha = 3 \cdot 10^{-4}`$, then $`2 \cdot 10^{-3}`$) and replaced by Cauchy steps, and the iterates enter the valley elsewhere than the unbounded run.

*Now.* With $`\Delta_L`$, the steps after the first shortened ones fit in the box, and the iterates no longer enter the valley: with $`n = 25`$, `lmder1_bc` converges in 30 calls, `lmdif1_bc` and `lmstr1_bc` in 366, and with $`n = 10`$ in 29, 155 and 155 (254, 1362 and 1362 before). MINPACK's constant-radius stall itself is unchanged: the unbounded `lmder1` from the stalled point still stalls, and the stall shows on Watson with $`n = 12`$ (item 7).

*What the tests do.* `tlmbcc` gates $`n = 10`$ and $`n = 25`$ with the three solvers, in every precision except single, where $`n = 25`$ is out of reach (only the guarantees are checked). cmpfit and SciPy `dogbox` reach $`x^*`$ on $`n = 25`$ ([11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17)).

**5. A false stop from a flat start** (issue #246, fixed). HS25 (problem 14 of [10.1](#101-tlmbcc)) from its standard start $`(100, 12.5, 3)`$, with `mode` 1: in double precision, `lmder1_bc`, `lmdif1_bc` and `lmstr1_bc` stop with `info` 2 at $`(100, 25.6, 2.828)`$, where $`\|f\| = 3.52`$ and the stationarity measure is 0.43 (after 7, 13 and 301 calls). The unbounded `lmder1` stops at a wrong point too, $`(147.95, 14.59, 2.81)`$ with `info` 1. With `mode` 2 ($`D = I`$), the three bounded solvers converge (43, 83 and 2003 calls), and with the x87 long double they converge with `mode` 1 too. From $`x_1 = 99.9`$, 99 or 50 (off its bound), `lmder_bc` with `mode` 1 stops at another wrong point, $`(0.38, 25.6, 5)`$ with `info` 3, and `mode` 2 converges.

*Mechanism* (traced as in item 4, from the standard start). The residuals at the start are flat, so the scales of $`x_2`$ and $`x_3`$ are their column norms, about $`8 \cdot 10^{-10}`$ and $`9 \cdot 10^{-9}`$, while $`x_1`$, which starts on its bound, has the provisional scale 1 of [5.7](#57-the-scaling). In these units $`\Delta = 283`$ spans the box many times. The first LM step is cut to $`\alpha = 5 \cdot 10^{-11}`$ and replaced by the Cauchy step, which goes to $`x_2 = 25.6`$, $`x_3 = 0`$ ($`\rho = 1.2 \cdot 10^7`$); the next steps go to $`x_3 = 5`$ ($`\alpha = 0.2`$) and to $`x_3 = 2.828`$ (a full Gauss-Newton step, $`\rho = 5`$). After that unshortened step, MINPACK's rule sets $`\Delta = 2\|Ds\| = 3.7 \cdot 10^{-8}`$, while $`\|Dx\| = 100`$ comes from the provisional scale of $`x_1`$, which stays on its bound, and the `xtol` test $`\Delta \le \text{xtol}\,\|Dx\|`$ stops the solver. Two factors combine: the scales of a flat start, orders of magnitude below those near the solution, and a radius compared with an $`\|Dx\|`$ dominated by the provisional scale of a variable on a bound. Neither change below has been tried.

*Now.* Both factors are addressed ([5.7](#57-the-scaling)): the radii grow with the scaling, and the `xtol` test leaves out $`x_1`$, whose scale is still the provisional 1. With `mode` 1, the three solvers converge to $`(50, 25, 1.5)`$, at a cost of 80 evaluations each (`tlmbcc`: 42, 80 and 1904 calls). Each change alone is not enough: without the rescaling, or without the `xtol` change, the three solvers still stop at a wrong point (measured during #252).

*What the tests do.* `tlmbcc` gates the `mode` 1 and `mode` 2 runs, except `lmdif1_bc` and `lmdif_bc` in single precision (see [10.1](#101-tlmbcc), problem 14). cmpfit's tolerances of $`10^{-10}`$, or `mode` 2, also avoid this stop ([11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17)).

**6. A stop at a wrong point, with an iterate a hair inside a bound where the Jacobian is huge.** With the x87 long double (x86_64), HATFLDB with the cap $`\varepsilon^2`$ (a derivative of $`1/(2\varepsilon) \approx 4.6 \cdot 10^{18}`$ on the face), from the standard start and with `mode` 2, `lmder_bc` and `lmstr_bc` return `info` 2 at a wrong point (36 and 45 calls, stationarity 1). They passed before #252 (51 and 117 calls). *Mechanism* (traced with print statements in `lmcore`, in a build not in the repository): from the first step, which is repaired (it puts $`x_4`$ back on 0), the path differs from the old one; at the third iteration $`x_4 = 7 \cdot 10^{-20}`$, a hair inside its bound and not snapped (the snapping tolerance is relative to $`|x_4|`$, [5.3](#53-shortening-and-snapping)). There the linear model of $`\sqrt{x_4}`$ is far off: every LM step moves $`x_4`$ to about $`1.7 \cdot 10^{-10}`$, where $`\sqrt{x_4}`$ changes by $`10^{-5}`$ instead of the predicted 0.3, so $`\rho \approx 10^{-4}`$ for every radius, and the poor-step rule shrinks $`\Delta`$ until the `xtol` test stops the solver. The old path did not reach such a point. In double precision (arm64 and x86_64, clang and gcc), the run converges. *What the tests do:* in long double, `tlmbcc` checks only the guarantees for this run, which the quad and double-double long doubles fail too, not analysed (as for the run from $`x_3 = 0`$ with `mode` 1, item 4 of [10.1](#101-tlmbcc)).

**7. Problems made worse by the changes of #252.** Measured on the hard problems ([11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17), 84 runs) and on an MGH probe: the 27 problems of `tlmbcc` part 4 ([10.1](#101-tlmbcc)), from $`x_0`$ and $`10\,x_0`$, with bounds halfway to the unbounded `lmder1` solution on the first one, the first three, or all of the variables that move (129 configurations), with the three long forms in both modes: 774 runs, double precision, Apple clang on arm64. A probe run is solved if `info` is 1 to 4 and the stationarity measure of `tlmbcc` is at most $`10^{-3}`$. Before and after #252, the probe solves 653 and 665 of the 774 runs (higher is better), at a total cost of 429421 and 408038 evaluations (lower is better); 10 runs are lost and 22 gained (most of these on the rank-deficient linear functions, MGH 2 and 3, and on Watson). Of the 10 lost:
- three are genuinely worse, all with `lmdif_bc`: Watson with $`n = 12`$ from $`x_0`$, with one or three bounds, in `mode` 1, reaches `maxfev` (2607 evaluations, against 789) at $`\|f\| = 0.629`$ instead of 0.5105: one rescaling ($`r \le 1.08`$) changes the path, which enters MINPACK's interior constant-radius stall (item 4: $`\rho \approx 0.33`$, $`\Delta = 0.183`$ constant, no shortened step). Watson with $`n = 9`$ from $`10\,x_0`$, one bound, `mode` 2, reaches `maxfev` (2004, against 620) at $`\|f\| = 75.818`$ instead of 75.813; any change to the safeguard tried during #252 loses this run;
- five lose only on the stationarity measure, at the same $`\|f\|`$ or a lower one: Meyer (MGH 10) from $`x_0`$ with three bounds, `lmder_bc` and `lmstr_bc` in `mode` 1 ($`\|f\| = 178.2405935`$ in both, stationarity $`2.8 \cdot 10^{-3}`$ against $`10^{-7}`$, a badly scaled problem); Osborne 1 (MGH 17) from $`10\,x_0`$ with one bound, `lmder_bc` and `lmstr_bc` in `mode` 1, which has no minimizer in the box: $`\|f\|`$ 0.242193 against 0.242219, stationarity $`3 \cdot 10^{-3}`$, caused by the rescaling alone; MGH 3 with `lmdif_bc`, whose stationarity measure is ill-conditioned ([10.1](#101-tlmbcc), part 4);
- two reach `maxfev` at the same $`\|f\|`$ to 5 digits: Watson with $`n = 6`$ from $`10\,x_0`$, three bounds, `lmder_bc` in `mode` 1 (4390 evaluations, against 4145), and Watson with $`n = 12`$ from $`10\,x_0`$, one bound, `lmdif_bc` in `mode` 2 (2603, against 2539).

On the hard problems, no run is lost, and three cost more: seed 5 in `mode` 2 with `lmder_bc` and `lmstr_bc` (3504 to 4093 evaluations), seed 1 in `mode` 2 (280 to 404, `lmder_bc`), and propane from $`10\,x_s`$ with `lmdif_bc` in `mode` 1 (109 to 205). The margin of the Moré-Toraldo seed 3 to the stationarity tolerance of `tlmbcc` went from about 2 to 8 in double precision, but from 3.8 to 1.5 with the x87 long double.

## 7. C API

The functions are declared in `include/cminpack.h`, in every precision: `__cminpack_func__` names them (`lmder_bc`, `slmder_bc`, `ldlmder_bc`), and the callback types are those of `lmder`, `lmdif` and `lmstr`.

```c
int lmder_bc(cminpack_funcder_mn fcn, void *p, int m, int n, real *x,
             const real *lb, const real *ub,
             real *fvec, real *fjac, int ldfjac,
             real ftol, real xtol, real gtol, int maxfev,
             real *diag, int mode, real factor, int nprint,
             int *nfev, int *njev, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

int lmdif_bc(cminpack_func_mn fcn, void *p, int m, int n, real *x,
             const real *lb, const real *ub,
             real *fvec, real ftol, real xtol, real gtol, int maxfev,
             real epsfcn, real *diag, int mode, real factor, int nprint,
             int *nfev, real *fjac, int ldfjac, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

int lmstr_bc(cminpack_funcderstr_mn fcn, void *p, int m, int n, real *x,
             const real *lb, const real *ub,
             real *fvec, real *fjac, int ldfjac,
             real ftol, real xtol, real gtol, int maxfev,
             real *diag, int mode, real factor, int nprint,
             int *nfev, int *njev, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

/* short forms, with the settings of lmder1, lmdif1 and lmstr1 */
int lmder1_bc(cminpack_funcder_mn fcn, void *p, int m, int n, real *x,
              const real *lb, const real *ub,
              real *fvec, real *fjac, int ldfjac, real tol,
              int *ipvt, real *wa, int lwa);

int lmdif1_bc(cminpack_func_mn fcn, void *p, int m, int n, real *x,
              const real *lb, const real *ub,
              real *fvec, real tol, int *iwa, real *wa, int lwa);

int lmstr1_bc(cminpack_funcderstr_mn fcn, void *p, int m, int n, real *x,
              const real *lb, const real *ub,
              real *fvec, real *fjac, int ldfjac, real tol,
              int *ipvt, real *wa, int lwa);
```

Here `real` stands for the precision's type, and the actual declarations use the header's macros (`__cminpack_decl_fcnder_mn__`, `__cminpack_real__`). The man page is `docs/lmder_bc.3`, also rendered as `docs/lmder_bc.html`.

**Arguments.**
- **Order:** the bounds come right after `x`, which they constrain. The rest is exactly `lmder`, `lmdif` or `lmstr`, plus the work array `wab` at the end of the long forms, so existing calls convert mechanically and the existing work arrays keep their meanings.
- **`lb`, `ub`:** arrays of $`n`$ bounds, or `NULL` for no bound on that side. An element may be `-HUGE_VAL` or `HUGE_VAL` (or `-INFINITY`, `INFINITY`) for no bound on one variable, and $`\ell_j = u_j`$ keeps $`x_j`$ fixed.
- **`x`:** on input, a starting point in the box; on output, the final estimate, in the box. A variable is on a bound exactly when $`x_j = \ell_j`$ or $`x_j = u_j`$.
- **`wab`:** a work array of length $`3n`$: the gradient (which must survive `lmpar`), the Cauchy point and the Cauchy step, and between iterations the last step ([5.7](#57-the-scaling)). It may be `NULL` if no bound is finite.
- **`lwa`:** at least $`8n + m`$ for `lmder1_bc` and `lmstr1_bc`, and $`mn + 8n + m`$ for `lmdif1_bc` (the unbounded short forms need $`5n + m`$ and $`mn + 5n + m`$).

**Return value.** The value `info` of the unbounded function, with the same meanings (the short forms map 8 to 4, as `lmder1` does). It is also 0, without any call to the function and with `nfev` (and `njev`) set to 0, if:
- some $`x_j`$ is not in $`[\ell_j, u_j]`$, which also rejects $`\ell_j > u_j`$ and NaN bounds (and a NaN in $`x`$, when a bound array is given);
- `wab` is `NULL` and some bound is finite.

The other cases where `info` is 0 are those of the unbounded functions: $`n \le 0`$, $`m < n`$, a negative tolerance, and so on, and, for the short forms, `lwa` too small.

**The Jacobian on the faces of the box.** The function is never evaluated outside the box, but the iterates can be exactly on a bound, so the Jacobian must be finite there, and moderate. For $`\sqrt{x_j}`$ with $`\ell_j = 0`$, return a large finite derivative at 0. With `mode` 1, the scaling of $`x_j`$ does not grow while $`x_j`$ is on a bound, and is 1 at the first iteration if $`x_j`$ starts on a bound ([5.7](#57-the-scaling)), but a Jacobian that is very large near a face can still slow the solver, or stop it at a wrong point ([6.5](#65-known-limitations)). `mode` 2 can help (it does on HATFLDB from most starts, not all, [5.7](#57-the-scaling)); otherwise, move the bound off the singularity. A NaN or infinite function value at the start, or a non-finite Jacobian (also a column on a bound, which is checked before `lmbc_frozen` zeroes it), stops the C solvers with `info` = 0, unless the residual is zero; a non-finite value at a trial point is a failed step (issue #215).

**Covariance.** `covar` and `covar1` work on the returned `fjac` and `ipvt`.
- A frozen (or fixed) variable has a zero column, which `covar` treats as singular ([`src/covar.c` L79-85](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar.c#L79-L85)), so its variance is reported as 0. A zero variance is not an uncertainty estimate.
- `covar1` then divides the residual sum of squares by $`m`$ minus the estimated rank of the Jacobian, which is the number of free variables when the free columns have full rank ([`src/covar1.c` L151-160](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar1.c#L151-L160)).

**Unchanged results without bounds.** When no bound is finite (both arrays `NULL`, or only infinite elements), the `_bc` functions call the iteration of `lmdif`, `lmder` or `lmstr` without bounds, and their results, including `nfev` and `njev`, are bit-identical (the tests check this). `lmdif`, `lmder` and `lmstr` themselves run the same operations as before the bounded code was added, and share their iteration with it. As measured during #211, with clang, and with gcc and `-ffp-contract=off`, the outputs of all 110 existing tests are byte-identical to those of the code before the change; #216 checked again, after moving `lmstr`'s iteration into `lmstrcore`, that the 37 outputs of the `lm*drv` drivers and `t*lm*` tests (single and double precision, pure C and f2c) are byte-identical. With gcc's default multiply-add contraction (measured on arm64 during #211), 6 of 110 differ (`lmddrvc`, `lmfdrvc`, `slmddrvc`, `slmfdrvc` and the two cross-check outputs), in the last digits and a few iteration counts of the hardest driver problems: the added code changes how gcc contracts the shared multiply-adds in `lmcore`. Other compiler differences already cause such changes, and the cross-check tolerates them.

**Example.**

```c
real lb[3] = { 0., 0.1, 0.5 }, ub[3] = { 2., 1.5, 2.3 };
real x[3] = { 1., 1., 1. }, fvec[15], fjac[15*3], wa[8*3 + 15];
int ipvt[3];
int info = __cminpack_func__(lmder1_bc)(fcn, &data, 15, 3, x, lb, ub,
                                        fvec, fjac, 15, tol, ipvt,
                                        wa, 8*3 + 15);
```

## 8. C++ API

`include/cminpackcpp.hpp` has the same six functions in namespace `cminpack`, taking any callable (a lambda, a functor, a `std::function` or a plain function) in place of `fcn` and `p`. They use the header's existing mechanism, so exceptions thrown by the callable, const callables and plain functions behave as in the other wrappers. Every argument after the callable is that of the C function.

```cpp
namespace cminpack {

template <typename F>
int lmder_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
             real *fvec, real *fjac, int ldfjac, real ftol, real xtol,
             real gtol, int maxfev, real *diag, int mode, real factor,
             int nprint, int *nfev, int *njev, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

template <typename F>
int lmdif_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
             real *fvec, real ftol, real xtol, real gtol, int maxfev,
             real epsfcn, real *diag, int mode, real factor, int nprint,
             int *nfev, real *fjac, int ldfjac, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

template <typename F>
int lmstr_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
             real *fvec, real *fjac, int ldfjac, real ftol, real xtol,
             real gtol, int maxfev, real *diag, int mode, real factor,
             int nprint, int *nfev, int *njev, int *ipvt, real *qtf,
             real *wa1, real *wa2, real *wa3, real *wa4, real *wab);

template <typename F>
int lmder1_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
              real *fvec, real *fjac, int ldfjac, real tol, int *ipvt,
              real *wa, int lwa);

template <typename F>
int lmdif1_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
              real *fvec, real tol, int *iwa, real *wa, int lwa);

template <typename F>
int lmstr1_bc(F &&fcn, int m, int n, real *x, const real *lb, const real *ub,
              real *fvec, real *fjac, int ldfjac, real tol, int *ipvt,
              real *wa, int lwa);

} // namespace cminpack
```

Example, in any precision:

```cpp
using cminpack::real;
// x, fvec and tol are declared as in the C example, and model(x, i) is
// the user's model of measurement i
constexpr int m = 15, n = 3, lwa = m * n + 8 * n + m;  // lwa for lmdif1_bc
const std::vector<real> y = ...;   // the m measurements
auto residual = [&](int m_, int /*n*/, const real *xv, real *fv,
                    int /*iflag*/) {
    for (int i = 0; i < m_; ++i) fv[i] = model(xv, i) - y[i];
    return 0;
};
const real lb[3] = { 0., 0.1, 0.5 }, ub[3] = { 2., 1.5, 2.3 };
std::array<int, n> iwa;
std::array<real, lwa> wa;
int info = cminpack::lmdif1_bc(residual, m, n, x, lb, ub, fvec, tol,
                               iwa.data(), wa.data(), lwa);
```

The C++ API mirrors the C one, with raw pointers. The C++ Core Guidelines would prefer spans (I.13, F.24), but the header is meant to mirror the C API in every precision, header-only and in C++11, and a container-based layer would be a new API.

## 9. Where the code is

- **`lmcore`** ([`src/lmder.c`](../src/lmder.c)) is the iteration shared by `lmder`, `lmdif`, `lmder_bc` and `lmdif_bc`. It calls the user's function and Jacobian through two callbacks, and takes the bounds and `wab` as its last arguments, all `NULL` for the unbounded functions. The bounded code is in blocks behind `if (bounded)`: the gradient and the freezing before `qrfac`, the scaling rule and the rescaling of the radii, the radius $`\Delta_L`$ passed to `lmpar`, the call to `lmbc_step` after `lmpar`, the replacement of `prered` and `dirder`, the radius rules, the copy of the accepted step, and the norm of the `xtol` test. `lmder_bc` is at the end of the file.
- **`lmstrcore`** ([`src/lmstr.c`](../src/lmstr.c)) is the iteration of `lmstr` and `lmstr_bc`, with the same blocks ([5.9](#59-lmstr_bc)).
- **[`src/lmbc.c`](../src/lmbc.c)** holds the bounded steps shared by `lmcore` and `lmstrcore`, declared in `src/cminpackP.h`: `lmbc_check` (the input check), `lmbc_frozen` (the freezing test), and `lmbc_step` (shortening, snapping, the exact model decrease, the Cauchy step, the repair and the safeguard). The CUDA port includes it through `cuda/lmbc.cu`.
- **`lmdif_bc`** ([`src/lmdif.c`](../src/lmdif.c)) passes `lmcore` a Jacobian callback, `lmdif_bc_jac`, which is `fdjac2` with the rules of [5.8](#58-finite-differences-lmdif_bc). The public `fdjac2` is unchanged.
- **The wrappers:** each `_bc` function checks its input with `lmbc_check`, and calls the iteration with the bounds, or with `NULL` bounds if none is finite. The short forms are in `src/lmder1.c`, `src/lmdif1.c` and `src/lmstr1.c`, the C++ wrappers in `include/cminpackcpp.hpp`.
- **BLAS and LAPACK builds** need no change: the bounded code is in the main loop, outside `qrfac`, `lmpar` and `enorm`.

**No f2c versions.** cminpack keeps two implementations of each routine in sync, the pure C one and the f2c conversion of the FORTRAN code. FORTRAN MINPACK has no bounded routines, so there is nothing to convert, and the `_bc` functions exist only in the pure C API. This is a deliberate exception to the rule.

## 10. Tests

### 10.1 `tlmbcc`

`examples/tlmbcc.c` is a self-checking test, run in every precision (`stlmbcc`, `tlmbcc`, `ldtlmbcc`) by CTest and by the Makefile's `ctest` target. It prints one line per run and fails if any check fails. The printed **calls** are calls to the user function, counted in the callback: for `lmder1_bc` and `lmdif1_bc`, one per function or Jacobian evaluation; for `lmstr1_bc`, whose callback returns one Jacobian row per call, a Jacobian costs $`m`$ calls. It has four parts.

**Part 1: API tests.**
- **No finite bound:** on Rosenbrock and HATFLDC, with `NULL` bounds and with infinite bounds, `lmder1_bc`, `lmdif1_bc`, `lmstr1_bc`, `lmder_bc`, `lmdif_bc` and `lmstr_bc` give bit-identical `x`, `fvec` and `info` (and `nfev`, `njev` for the long forms) to the unbounded functions.
- **Invalid input:** $`\ell_j > u_j`$, NaN in `lb`, `ub` or `x`, $`x`$ outside the box (also with one bound array `NULL`), and, for the long forms, a `NULL` `wab` with a finite bound: `info` is 0 and the function is not called. One-sided bounds (one array `NULL`) work.
- **Fixed variable:** `lmdif_bc` on HATFLDC with $`x_3`$ fixed keeps $`x_3 = 1`$, converges, and `nfev` equals the number of calls.

**Part 2: bound-constrained problems.** Each problem runs with `lmder1_bc` (analytic Jacobian), `lmdif1_bc` (finite differences) and `lmstr1_bc` (analytic Jacobian, one row at a time); HATFLDB and HS25 also run with the long forms and `mode` 2 ($`D = I`$). A run passes if:
- `info` is between 1 and 4;
- $`x`$ is in the box, exactly;
- $`x`$ is stationary: $`\|P(x - g) - x\|_\infty \le \varepsilon^{1/4}\,(1 + \|g\|_\infty)`$. The `ftol` test, with a tolerance of about $`\sqrt{\varepsilon}`$, stops nonzero-residual problems with a gradient of order $`\varepsilon^{1/4}`$, hence that tolerance;
- $`x`$ matches the solution, where it is known (published, exact, or computed and checked, below): $`|x_j - x^*_j| \le 10\sqrt{\varepsilon}\,(1 + |x^*_j|)`$, or $`10^{-5}`$ for HATFLDB and $`10^{-4}`$ for combustion, whose solutions are published to 6 and 4 digits. For GENROSEB and the Moré-Toraldo problems, which have a nonzero residual and a solution known to more digits than the solvers reach, the tolerance is $`\sqrt{\mathrm{tol}}\,(1 + |x^*_j|)`$, where `tol` is the tolerance of the runs ($`\sqrt{\varepsilon}`$, or $`10^{-6}`$ in single precision, below), so $`\varepsilon^{1/4}`$ in double and long double precision and $`10^{-3}`$ in single precision: the `ftol` test stops them with a gradient of order $`\sqrt{\mathrm{tol}}`$ (above), so $`x`$ is that far from $`x^*`$ (for example $`1.2 \cdot 10^{-6}`$ on GENROSEB in double precision, and $`3.5 \cdot 10^{-5}`$ on the nearly degenerate seed 3 of problem 17, and up to $`3.8 \cdot 10^{-4}`$ on seed 3 in single precision);
- the function is never called with an $`x`$ outside the box (the callback records it);
- for `lmstr1_bc`, $`\|f\|`$ is within a relative $`10^{-6}`$ plus $`10\varepsilon\,(1 + \|f(x_0)\|)`$ of the $`\|f\|`$ reached by `lmder1_bc` on the same problem; the last term is the rounding level of a zero residual whose terms are of the order of $`\|f(x_0)\|`$ (40 for the propane problem).

The analytic Jacobians are also checked against central differences, to catch errors in the test itself (except that of problem 17, which is the matrix the residuals are computed with). Problems 1 to 11 come mostly from levmar's demo program [[levmar]](#ref-levmar) (`lmdemo.c`, cited by file and line as in [section 3](#3-how-other-libraries-handle-bounds)) or from SciPy's tests [[SciPy-tests]](#ref-scipy-tests), so the same cases can be run with those solvers. Problems 12 to 17 were chosen because they are hard *because of the bounds* (issue #241): degenerate and nearly degenerate solutions, nonzero residuals with many active bounds, bad scaling, and functions undefined outside the box. They were transcribed from their primary sources: the CUTEst SIF files [[SIF]](#ref-sif) (NONSCOMP, GENROSEB, HS25; SIF variables have a lower bound of 0 unless declared free), the MINPACK-2 report and its Fortran code [[ACMX92]](#ref-acmx92), the paper of Kojima and Shindo [[KS86]](#ref-ks86), and the generator of Moré and Toraldo [[MT89]](#ref-mt89) as spelled out by [[dSTVB18]](#ref-dstvb18).

| # | Problem and source | $`n`$, $`m`$ | Bounds | Start | Solution |
|---|---|---|---|---|---|
| 1 | **HS1**: Rosenbrock with one bound ([[HS81]](#ref-hs81) problem 1; `lmdemo.c` lines 377 and 1029) | 2, 2 | $`x_2 \ge -1.5`$ | $`(-2, 1)`$ | $`(1, 1)`$, bound inactive |
| 2 | **Rosenbrock** with the bounds of SciPy's [`test_rosenbrock_bounds`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L506-L528), five runs | 2, 2 | $`x_2 \ge 1.5`$; $`x_1 \le 1`$ and $`x_2 \ge 1.5`$; $`[1, 3] \times [1.5, 3]`$; $`[-50, 0.5] \times [0, 100]`$ | $`(2, 2)`$ and $`(-2, 2)`$; $`(0, 2)`$; $`(2, 2)`$; $`(-1.2, 1)`$ | $`(1, 1.5)`$ and $`(0.5, 0.25)`$ checked |
| 3 | **Modified HS21** ([[HS81]](#ref-hs81) problem 21, without its linear constraint, which is inactive; `lmdemo.c` lines 400 and 1045) | 2, 2 | $`2 \le x_1 \le 50`$, $`-50 \le x_2 \le 50`$ | $`(3, -1)`$ | $`(2, 0)`$, on a bound |
| 4 | **HATFLDB** (levmar's version, `lmdemo.c` lines 424 and 1061; also in CUTEst [[GOT15]](#ref-got15)): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$; also with a derivative of $`1/(2\varepsilon)`$ at 0 | 4, 4 | $`x \ge 0`$, $`x_2 \le 0.8`$, as in `lmdemo.c` (CUTEst's `HATFLDB.SIF` has $`x \ge 10^{-7}`$) | $`x_i = 0.1`$; also with $`x_3 = 0`$, with $`x_2 = 0`$, and with $`x_3 = x_4 = 0`$ | $`(0.947214, 0.8, 0.64, 0.4096)`$ |
| 5 | **HATFLDC**, levmar's version (`lmdemo.c` lines 463 and 1079): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$ for $`1 < i < n`$, $`f_n = x_n - 1`$. CUTEst's `HATFLDC.SIF` [[GOT15]](#ref-got15) is another function, with $`n = 25`$, $`f_i = x_{i+1} - x_i^2`$ and $`x_n`$ free | 4, 4 | $`0 \le x \le 10`$ | $`x_i = 0.9`$ | $`(1, 1, 1, 1)`$, interior |
| 6 | **Equilibrium combustion** ([[FP99]](#ref-fp99) problem 14.1.2; `lmdemo.c` lines 672 and 1096; [[KYF04]](#ref-kyf04), Table 1): the reduced formulation of the combustion of propane of MINPACK-2 ([[ACMX92]](#ref-acmx92) section 2.8, `dcprfj.f`, after Meintjes and Morgan), except for one coefficient: `lmdemo.c` has $`3R_{10}x_2^2`$ in $`f_2`$ where MINPACK-2's report and `dcprfj.f` have $`2R_{10}x_2^2`$, and this test keeps $`3R_{10}`$ to stay comparable with levmar. MINPACK-2's $`2R_{10}`$ system is the one consistent with the full formulation (problem 15): its positive root is the image of the solution of problem 15 in the element variables, to 12 digits, so $`3R_{10}`$ is a typo in `lmdemo.c`. MINPACK-2's system has four real solutions, only one with all components positive | 5, 5 | $`10^{-4} \le x \le 100`$ | every $`x_i`$ on its lower bound | $`(0.0034, 31.3265, 0.0684, 0.8595, 0.0370)`$, zero residual |
| 7 | **Bounded Broyden tridiagonal** ([[MGH81]](#ref-mgh81) problem 30, as in `vecfcn.c`; bounds as in SciPy's [`BroydenTridiagonal`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L93-L107)) | 100, 100 | $`\ell`$ from $`-2`$ to $`-1.5`$, $`u`$ from $`-0.8`$ to $`0`$, perturbed with a fixed seed | $`x_i = -1`$, perturbed, strictly feasible | many active bounds |
| 8 | **Degenerate bound**: Rosenbrock | 2, 2 | $`x_1 \le 1`$ | $`(-1.2, 1)`$ | $`(1, 1)`$, on the bound with $`g_1 = 0`$ |
| 9 | **A bound right next to the start**: Rosenbrock | 2, 2 | $`x_1 \le -1.2 + 100\,\varepsilon \cdot 1.2`$ | $`(-1.2, 1)`$ | on the bound |
| 10 | **A narrow box and a fixed variable** (HATFLDC) | 4, 4 | problem 5, with $`x_1 \in [1 - \sqrt{\varepsilon}/10,\ 1 + \sqrt{\varepsilon}/10]`$ and $`x_3 = 1`$ fixed | $`x_i = 0.9`$, except $`x_1 = \ell_1`$ and $`x_3 = 1`$ | $`(1, 1, 1, 1)`$ |
| 11 | **Linear function, full rank** (MGH 1 in `ssqfcn.c`, from [[MGH81]](#ref-mgh81)), three runs | 5, 10 | $`x_1 \ge c`$, $`c \in \{0, 2\sqrt{\varepsilon}, -2\sqrt{\varepsilon}\}`$ | $`x_i = 1`$ | $`(c, -1, \dots, -1)`$ |
| 12 | **NONSCOMP** (`NONSCOMP.SIF`; [[Les91]](#ref-les91)): $`f_1 = x_1 - 1`$, $`f_i = 2(x_i - x_{i-1}^2)`$ (the SIF group scale 0.25 gives the factor 2) | 10, 10; and 25, 25 | $`-100 \le x \le 100`$, and $`x_i \ge 1`$ for odd $`i`$ | $`x_i = 3`$ | $`x = 1`$, zero residual, every bound $`x_i \ge 1`$ active with $`g_i = 0`$ |
| 13 | **GENROSEB** (`GENROSEB.SIF`, the generalized Rosenbrock function of [[Nas84]](#ref-nas84), problem 5, with bounds): $`f_1 = 1`$ (the SIF constant group), then $`10(x_i - x_{i-1}^2)`$ and $`x_i - 1`$ for $`i = 2, \dots, n`$ | 5, 9 and 10, 19 | $`0.2 \le x \le 0.5`$ | $`x_i = i/(n+1)`$, projected onto the box (the SIF start is outside it) | computed: $`(0.5, t, 0.2, \dots, 0.2)`$, $`t = 0.3193983219241599585\ldots`$ |
| 14 | **HS25** ([[HS81]](#ref-hs81) problem 25; `HS25.SIF`): $`f_i = \exp\bigl(-(u_i - x_2)^{x_3}/x_1\bigr) - i/100`$, $`u_i = 25 + (-50\ln(i/100))^{2/3}`$, $`i = 1, \dots, 99`$ | 3, 99 | $`0.1 \le x_1 \le 100`$, $`0 \le x_2 \le 25.6`$, $`0 \le x_3 \le 5`$ | $`(100, 12.5, 3)`$, $`x_1`$ on its upper bound; with `mode` 1 and with `mode` 2 | $`(50, 25, 1.5)`$, zero residual, interior |
| 15 | **Combustion of propane, full formulation** ([[ACMX92]](#ref-acmx92) section 2.7, `dcpffj.f`, with $`p = 40`$, $`R = 10`$): 11 equations in the moles of 10 products and their total, with square roots of products of variables and $`p/x_{11}`$ | 11, 11 | $`x \ge 0`$ | MINPACK-2's $`x_s`$, and $`10\,x_s`$ | computed, all positive, zero residual: $`x_1 = 2.915725423895224`$, $`x_6 = 7.227665908841685 \cdot 10^{-4}`$, $`x_8 = 4.210996933917681 \cdot 10^{-4}`$, $`x_{11} = 27.06223781579009`$ (all 11 to 22 digits in `tlmbcc.c`) |
| 16 | **Kojima-Shindo** ([[KS86]](#ref-ks86), problem 1), a nonlinear complementarity problem $`x \ge 0`$, $`F(x) \ge 0`$, $`x^\top F(x) = 0`$, as the bounded system $`(F(x) - y,\ x_1 y_1, \dots, x_4 y_4) = 0`$ in $`z = (x, y)`$ (this least-squares form is ours) | 8, 8 | $`z \ge 0`$ | $`x = (2, 2, 2, 2)`$ and $`(1, 0, 0, 1)`$ (their $`(1, -1, -1, 1)`$ projected), $`y = \max(F(x), 0)`$ | $`x^* = (\sqrt6/2, 0, 0, 1/2)`$, $`y^* = F(x^*) = (0, 2 + \sqrt6/2, 0, 0)`$, degenerate: $`x_3 = 0`$ and $`F_3 = 0`$ |
| 17 | **Moré-Toraldo generator** ([[MT89]](#ref-mt89), as in [[dSTVB18]](#ref-dstvb18) section 5.1), five seeds, as linear least squares (below) | 30, 30 | $`[-1, 1]`$, with $`\ell_j`$ or $`u_j`$ at $`x^*_j`$ for the active variables | about a fraction `nax0` of the variables on a bound, the others at the midpoint | $`x^*`$ by construction |

What each problem stresses:

1. The curved valley: steps may hit the bound and be shortened, but the solver must leave it, since it is inactive at the solution.
2. Solutions on a bound with a nonzero residual, approached from either side of the valley.
3. Linear residuals, so the model is exact and few iterations should be needed.
4. The $`\sqrt{x_i}`$ terms are undefined (NaN) below 0 and have an infinite derivative at 0. So no trial point or difference step may leave the box, and $`J`$ is unbounded near the lower bounds. The solution is on the bound $`x_2 \le 0.8`$. The analytic Jacobian uses the derivative at $`\sqrt{\varepsilon}`$ below $`\sqrt{\varepsilon}`$ (the forward difference at 0 is of the same order), and the second variant, with a derivative of $`1/(2\varepsilon)`$ on the face, tests the scaling rules of [5.7](#57-the-scaling) (the start $`x_3 = 0`$ tests the first iteration). In the long double builds, the second variant from $`x_3 = 0`$ with `mode` 1 is only reported: with a quad-precision long double (aarch64 Linux), its derivative on the face is about $`2.6 \cdot 10^{33}`$, and `lmder1_bc` and `lmstr1_bc` stop at a wrong point (`info` 3); this was not analysed further. In the long double builds, the second variant from the standard start with `mode` 2 is only reported too: with the x87 long double, `lmder_bc` and `lmstr_bc` stop at a wrong point ([6.5](#65-known-limitations), item 6), and they fail there with the quad and double-double long doubles too (not analysed). `lmdif1_bc` does not call the Jacobian, so it runs only the first variant. The runs from $`x_2 = 0`$ (#230) and from $`x_3 = x_4 = 0`$ (#231), with `mode` 1 and 2, test the repair of the safeguard and the radius $`\Delta_L`$ ([6.5](#65-known-limitations), items 1 and 2), and are gated, except the second variant with `mode` 1 with a long double wider than x87's (quad or double-double): with a quad-precision long double, `lmder1_bc` from $`x_3 = x_4 = 0`$ stops at a wrong point (`info` 3), and `lmstr1_bc` does too, and reaches `maxfev` from $`x_2 = 0`$, as from $`x_3 = 0`$ (not analysed further). The lower bound 0, levmar's, puts the singularity of $`d\sqrt{x}/dx`$ on the face; CUTEst's $`10^{-7}`$ keeps the derivative finite in the box.
5. Inactive bounds, again with $`\sqrt{x_i}`$: the result must match the unbounded solution.
6. Starting in a corner, with every variable on a bound at the first iteration, and variables over four orders of magnitude, which tests the scaling. [[KYF04]](#ref-kyf04) report 10 iterations and 11 evaluations.
7. Many bounds becoming active together. cmpfit's shortening adds at most one active bound per step; the Cauchy step can add many. (SciPy's `BroydenTridiagonal` uses a different coefficient in the same family; this test uses the MGH function of `vecfcn.c`.)
8. Strict complementarity fails, so identification is not guaranteed; stationarity and the solution are checked.
9. The first step is cut to about $`100\,\varepsilon`$, in a variable not yet frozen, and the bound is closer than the difference step. This tests the radius rule of the first iteration (no early `info` 2 stop) and the safeguard.
10. A box narrower than the finite-difference step, and a fixed variable.
11. The first step lands on the bound and leaves the other variables within rounding of $`c`$: a regression test for the difference retry of [5.8](#58-finite-differences-lmdif_bc).
12. Degenerate by design [[Les91]](#ref-les91): half of the bounds are active at the solution with a zero gradient, so strict complementarity fails, and the iterates approach those bounds from inside, where the Newton step overshoots them ($`x_i = 1 - (x_{i-1} - 1)^2`$ after a Newton step that puts $`x_{i-1}`$ at 1). The Jacobian is lower bidiagonal with a condition number of about $`2^{n-1}`$. The three solvers converge with $`n = 10`$ (in double, 29 to 155 calls) and with $`n = 25`$ (30 to 366 calls), and are gated; before #252, `lmdif1_bc` needed 62% to 70% of its `maxfev` with $`n = 10`$, and with $`n = 25`$ the solvers stalled in the curved valley and reached `maxfev` ([6.5](#65-known-limitations), item 4). In single precision, $`n = 25`$ is out of reach, since $`2^{24} \approx 1/\varepsilon`$: only its guarantees are checked.
13. A nonzero residual with many active bounds: the box excludes the unconstrained minimizer, and at the solution $`x_1`$ is on its upper bound, $`x_3, \dots, x_n`$ on their lower bounds (all non-degenerate), and only $`x_2`$ is free. The SIF file gives the unconstrained minimum value, not this solution, which was computed: the solvers give the active set above in every precision, and the first-order conditions on $`x_2`$ reduce to $`200t^3 + 61t - 26 = 0`$, whose derivative is positive, so $`t`$ is its only real root, computed with 50-digit Newton iterations; the gradient components on the active bounds then have the right signs (in units of $`\phi = \tfrac12\|f\|^2`$, $`g_1 = -6.94`$, $`g_3 = 2.60`$, $`g_i = 8.8`$ or 15.2 for the others). `lmder1_bc`, `lmdif1_bc` and `lmstr1_bc` all reach that point (error $`1.2 \cdot 10^{-6}`$ in double precision, the `ftol` stop).
14. Bad scaling at the start: the residuals there are flat ($`\exp(-(u_i - 12.5)^3/100) \le e^{-22}`$), so the Jacobian columns of $`x_2`$ and $`x_3`$ have norms of about $`10^{-9}`$, and $`x_1`$ starts on a bound. The bound $`x_2 \le 25.6`$ is 0.032 from $`u_{99} = 25.632`$, where $`(u_i - x_2)^{x_3}`$ stops being defined. The SIF file truncates the exponent $`2/3`$ to 0.66666666666; the test uses $`2/3`$, which gives the zero residual at $`(50, 25, 1.5)`$. With `mode` 1 the three solvers used to stop at a wrong point in single and double precision, as `lmder1` without bounds does elsewhere ([6.5](#65-known-limitations), item 5); with the rescaling of the radii and the `xtol` test of [5.7](#57-the-scaling) they converge, as with `mode` 2 ($`D = I`$). Both modes are gated, except `lmdif1_bc` and `lmdif_bc` in single precision, where the residuals at $`x_0`$ change by less than their rounding over the difference step, so they see a zero Jacobian and stop at $`x_0`$.
15. Square roots of products of variables and of $`p/x_{11}`$, so the function is undefined outside the box; MINPACK-2 notes that from $`10\,x_s`$ an unconstrained solver is likely to generate an iterate with a negative component. The derivatives of the square roots use the cap of problem 4 below $`\sqrt{\varepsilon}`$. MINPACK-2 gives no solution; the one in the table was computed with the three solvers from both starts (the same point, $`\|f\| \approx 10^{-14}`$) and checked independently by Newton's method in 50-digit decimal arithmetic, which converges quadratically from it (residual $`10^{-49}`$ after three iterations) and moves it by $`3 \cdot 10^{-15}`$; all its components are positive, so no bound is active. In single precision, the runs from $`10\,x_s`$ are only reported: the three solvers take very different paths depending on the compiler, the optimization level and multiply-add contraction (`lmder1_bc`: 45 to 375 calls), and `lmdif1_bc` or `lmder1_bc` may stop at a wrong point with `info` 2 (`lmder1_bc` with Apple clang `-O0`: $`\|f\| = 2.7`$). In double precision, the largest count is that of `lmdif1_bc` from $`10\,x_s`$ with the x87 long double, 856 of its 2400 calls.
16. A degenerate complementarity solution: at $`x^*`$, $`x_3 = y_3 = 0`$, both on their bounds, so the residual $`x_3 y_3`$ has a zero gradient there and $`J`$ is singular. Kojima and Shindo's problem has a second, non-degenerate solution, $`x = (1, 0, 3, 0)`$; from both starts, the three solvers reach the degenerate one. A semismooth least-squares formulation, as in [[KP07]](#ref-kp07), would be another test.
17. Known solutions with a chosen structure, as linear least squares. The generator ([[dSTVB18]](#ref-dstvb18) section 5.1, for bound-constrained quadratic programs, `linear` = 0) draws $`x^* \in (-1, 1)^n`$, $`H = G D G^\top`$ with $`G`$ a product of three Householder reflections and $`D = \mathrm{diag}(10^{\text{ncond}\,(i-1)/(n-1)})`$, a set of active variables (fraction `naxsol`), of which a fraction `degvar` are degenerate ($`\lambda^*_i = 0`$) and the others have multipliers $`|\lambda^*_i| = 10^{-\mu_i\,\text{ndeg}}`$, $`\mu_i \in (0, 1)`$, and the bounds that make $`x^*`$ stationary. Here $`H`$ is positive definite (`zeroeig` = `negeig` = 0), so $`x^*`$ is the solution, and the problem is written as $`f(x) = J(x - x^*) + D^{-1/2}G^\top\lambda^*`$ with $`J = D^{1/2}G^\top`$, so that $`J^\top J = H`$ and the gradient at $`x^*`$ is $`\lambda^*`$: a nonzero residual. The random numbers come from the minimal standard generator of Park and Miller [[PM88]](#ref-pm88), drawn in a fixed order (described in `tlmbcc.c`), so the problems are the same on every platform and in every precision. The five seeds: (1) degenerate, `degvar` = 0.5 (13 of the 16 active bounds degenerate); (2) and (3) nearly degenerate, `ndeg` = 3 and 6 (multipliers down to $`1.3 \cdot 10^{-3}`$ and $`1.9 \cdot 10^{-6}`$), with 10% of the variables on a bound at the start for seed 3; (4) `ncond` = 4, half the variables on a bound at the start; (5) `ncond` = 6, 28 of the 30 bounds active, 90% of the variables on a bound at the start. Seed 3 is solved only to the $`\sqrt{\mathrm{tol}}`$ tolerance: with multipliers of $`10^{-6}`$, the `ftol` test stops before the last variables reach their bounds. It passes the stationarity test by a factor of about 8 in double precision with every compiler tried, and 1.5 with the x87 long double: the margin is set by where the `ftol` stop fires, before the smallest multipliers matter, so seed 3 tests small multipliers rather than near-degeneracy. Seed 5 used to take about 180 iterations, most of them blocked steps, and its `lmdif1_bc` run, which needed about 5900 of the 6200 calls of its `maxfev`, was only reported ([6.5](#65-known-limitations), item 1); it now takes about 91 iterations, and `lmdif1_bc` 2822 to 2853 calls in every build tried, so it is gated. In single precision, seed 5 has $`\mathrm{cond}(H)\,\varepsilon \approx 0.1`$, so the gradient cannot be computed to the stationarity tolerance: only the guarantees are checked.

**Part 3: the difference retry.** `lmdif_bc` on the linear function with $`x_1 \ge 0`$ must reach the solution to $`10\sqrt{\varepsilon}`$, with `nfev` equal to the number of calls. `lmdif1_bc` on the helical valley (MGH 5, written in the test's precision, since `ssqfcn.c` computes in double in the long double builds) with $`x_1 \le 0`$, from $`(-1, 0, 0)`$, must reach the $`\|f\|`$ of `lmder1_bc` within a relative $`10\sqrt{\varepsilon}`$: the case of a60e60d ([5.8](#58-finite-differences-lmdif_bc)).

**Part 4: the MGH problems with a bound.** Every problem of cminpack's `examples/testdata/ssq.data` ([[MGH81]](#ref-mgh81), in the spirit of [[CGT88b]](#ref-cgt88b)) with $`n \ge 2`$ (Chebyquad with $`n = 1`$ is left out), from its standard starting point, gets a bound on $`x_1`$ halfway between the start and the unbounded solution found by `lmder1`, and runs with the three solvers. The problems where $`x_1`$ does not move are skipped, with a line saying so: in double precision, MGH 3 with $`m = 10`$ and $`m = 50`$ and MGH 11 with $`n = 12`$, which leaves 24 problems and 72 runs; in single precision, also MGH 11 with $`n = 9`$, which leaves 69 runs. These are hard problems with an active bound: bad scaling (Powell and Brown badly scaled, Meyer), flat valleys (Box 3D, Biggs), and large residuals (Freudenstein-Roth). The guarantees are checked in every precision: no call outside the box, $`x`$ in the box, and a positive `info`. Stationarity, the measure $`\|P(x - g) - x\|_\infty/(1 + \|g\|_\infty)`$ of part 2, is printed: 67 of the 72 runs are stationary to $`10^{-3}`$ in double precision, and 53 of 69 in single precision, where the `ftol` test stops large-residual problems such as Freudenstein-Roth earlier. In double precision, stationarity $`\le 10^{-3}`$ is also checked, except for the 5 other runs, listed in the test with their reasons: MGH 2 (linear function, rank 1, with $`m = 10`$ and $`m = 50`$) with `lmdif1_bc`, where the stationarity measure of the forward-difference result is ill-conditioned, and MGH 17 (Osborne 1, 3 runs), which has no minimizer in the box and reaches `maxfev`. MGH 8 (Bard) with $`x_1 \ge`$ the midpoint has no minimizer in the box either, but passes: its infimum is approached along an asymptote ($`x_2 \to +\infty`$ and $`x_3 \to -\infty`$, with $`x_2 + x_3`$ near 4.2), where the gradient tends to zero, and the solvers stop far out on it with a small stationarity measure (`lmder1_bc`: $`x_2 \approx -x_3 \approx 6 \cdot 10^7`$ and $`1.5 \cdot 10^{-9}`$).

**Long double.** The new problems 12 to 17 compute in the precision of the build, and their solutions are written with 22 digits, enough for a quad-precision long double. NONSCOMP with $`n = 25`$ used to be left out with a software long double (quad, or IBM double-double), where its 2600 iterations to `maxfev` took seconds; it now converges in about 30 iterations and runs in every precision. With the x87 long double (x86_64), HS25 with `mode` 1 converged with the three solvers even before #252. `examples/ssqfcn.c` computes in double even in the long double builds (it does not include `minpackP.h`). With a quad-precision long double (aarch64 Linux), the difference step of `lmdif1_bc` is below double rounding and its Jacobian is noise, so the part 4 results of `lmdif1_bc` are not meaningful there: they are only reported (stationarity is not checked in long double). Making `ssqfcn.c` precision-correct changes the outputs of the long double drivers, and is left for later.

**Single precision.** The tolerances are relative to $`\varepsilon`$ or to `tol` (solution to $`10\sqrt{\varepsilon}`$ or $`\sqrt{\mathrm{tol}}`$, stationarity to $`\varepsilon^{1/4}`$, the bounds of problems 9 to 11), so they mean the same in every precision. Some runs of problems 12, 14, 15 and 17 are only reported in single precision, for the reasons given in items 12, 14, 15 and 17 above. The runs of part 2 use a `tol` of $`10^{-6}`$ instead of $`\sqrt{\varepsilon} \approx 3.5 \cdot 10^{-4}`$, which stops HATFLDB, moving slowly along its bound $`x_2 \le 0.8`$, far from the solution. Parts 1 to 3 make the same runs in every precision; part 4 skips one more problem in single precision (above).

### 10.2 `tcppwrap`

`examples/tcppwrap.cpp` calls the six C++ wrappers with capturing lambdas on a quadratic fit, with bounds that are inactive at the solution ($`-3 \le c_1 \le 0`$, with $`c_1 = -1`$ at the solution) and one fixed coefficient ($`c_2 = 2`$), and checks `info` and the solution.

### 10.3 The cost of inactive bounds

A probe run during the review of #211 (at e7820a6, not part of the tests) measured what bounds that are not active at the solution cost. On the MGH problems of `ssq.data` from three starting points each ($`x_0`$, $`10\,x_0`$ and $`100\,x_0`$; 84 runs, double precision, long forms), with bounds $`10(1 + |x_j|)`$ outside both the start and the unbounded solution, the totals of `nfev` (function evaluations, Jacobian evaluations not included; lower is better) were 5772 for `lmder_bc` (`lmder`: 5410) and 21772 for `lmdif_bc` (`lmdif`: 24850). Such bounds can still be hit on the way (Rosenbrock from $`100\,x_0`$ hits one on its first step); 80 of the 168 runs of the two solvers matched the unbounded run exactly.

## 11. A one-time comparison with other solvers

This comparison was run once, during the review of #216; it is not part of the tests.

**Setup.** Ubuntu 24.04 x86_64, gcc 13.3 with `-O3`, double precision.
- cminpack at b188b7b, the long forms with MINPACK's defaults, the settings of `lmder1`: `ftol` = `xtol` = $`\sqrt{\varepsilon} \approx 1.49 \cdot 10^{-8}`$, `gtol` = 0, `mode` 1 and `factor` 100.
- cmpfit 1.5 at [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c), default configuration, with its `fixed` flag for $`\ell_j = u_j`$.
- levmar 2.6, `dlevmar_bc_der` and `dlevmar_bc_dif`, with at most 1000 iterations.
- SciPy 1.16.1 `least_squares`, `trf` and `dogbox`, with the analytic Jacobian and with `2-point` differences.

**Problems.** The 15 problems of `tlmbcc` part 2 at b188b7b ([section 10.1](#101-tlmbcc)), and the 24 MGH problems of part 4. Two have no minimizer in the box, Bard (MGH 8) and Osborne 1 (MGH 17), both with $`x_1`$ bounded below at the midpoint: they are left out, since there is no solution to compare with (for Bard, the infimum is approached along an asymptote, [section 10.1](#101-tlmbcc)), which leaves 37.

**Success** means: $`x`$ in the box, $`\|f\|`$ within a relative $`10^{-6}`$ of the best $`\|f\|`$ any solver reached, and **stationarity**, the measure $`\|P(x - g) - x\|_\infty/(1 + \|g\|_\infty)`$ of [section 10.1](#101-tlmbcc), at most $`10^{-3}`$. **Cost** is a number of function evaluations, lower is better: $`n_f + n\,n_J`$ for analytic Jacobians ($`n_f`$ function and $`n_J`$ Jacobian evaluations, a Jacobian counting as $`n`$ evaluations), and $`n_f`$, all function calls, for finite differences. For SciPy, whose `nfev` does not count the evaluations of its difference Jacobians, a `2-point` Jacobian is counted as $`n`$ evaluations, as an analytic one is; this is consistent with the equal totals of its two variants in the table (2534 and 2032). This cost differs from the calls of [5.7](#57-the-scaling) and of `tlmbcc`, where a Jacobian evaluation of `lmder1_bc` counts once.

In the table, "solved" and "stationarity" are numbers of problems (of 37; higher is better), stationary problems being counted whether solved or not, "runs calling outside the box" is a number of runs (with the number of such calls in parentheses; lower is better), and the last column is the cost summed over the 17 problems that every solver solves (lower is better).

| Solver | Solved (problems of 37, higher is better) | Stationarity $`\le 10^{-6}`$ (problems, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 17 problems all solve (evaluations, lower is better) |
|---|---|---|---|---|
| `lmder_bc` | **36** | 29 | 0 | 2237 |
| `lmstr_bc` | **36** | 29 | 0 | 2239 |
| cmpfit (analytic) | 35 | **31** | 0 | 2655 |
| levmar `bc_der` | 26 | 25 | 0 | 223908 |
| SciPy `trf` (analytic) | 35 | 26 | 0 | 2534 |
| SciPy `dogbox` (analytic) | 35 | 26 | 0 | **2032** |
| `lmdif_bc` | 32 (35 after a60e60d) | 24 | 0 | 2257 |
| cmpfit (differences) | 29 | 24 | 1 (5 calls) | 2381 |
| levmar `bc_dif` | 26 | 19 | **15 (11456 calls)** | 140850 |
| SciPy `trf` (`2-point`) | 35 | 26 | 0 | 2534 |
| SciPy `dogbox` (`2-point`) | 35 | 27 | 0 | **2032** |

SciPy rejects $`\ell_j = u_j`$, so it fails the problem with a fixed variable. levmar hits its iteration limit on 10 problems.

**Performance profiles.** $`\pi(r)`$ is the fraction of the 37 problems that a solver solves at a cost at most $`r`$ times the cost of the cheapest solver on that problem [[DM02]](#ref-dm02), as in [[TGT07]](#ref-tgt07); it is dimensionless, and higher is better. $`\pi(1)`$ is the fraction of problems on which the solver is the cheapest (ties count for each), $`\pi(r)`$ for larger $`r`$ the fraction it solves within a factor $`r`$ of the cheapest, and the value at the largest $`r`$ approaches the fraction of problems it solves at all.

The profiles for the solvers with an analytic Jacobian ($`\pi(r)`$, fraction of the 37 problems, higher is better):

| Analytic Jacobian | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | 0.30 | **0.86** | **0.92** | **0.97** | **0.97** |
| `lmstr_bc` | 0.35 | **0.86** | **0.92** | **0.97** | **0.97** |
| cmpfit | 0.03 | 0.76 | **0.92** | 0.95 | 0.95 |
| levmar | 0.08 | 0.14 | 0.27 | 0.27 | 0.27 |
| SciPy `trf` | 0.16 | 0.57 | 0.84 | 0.86 | 0.95 |
| SciPy `dogbox` | **0.43** | 0.81 | 0.89 | 0.92 | 0.92 |

The same profiles for the finite-difference solvers ($`\pi(r)`$, fraction of the 37 problems, higher is better):

| Finite differences | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` (before a60e60d) | 0.38 | 0.76 | 0.84 | 0.86 | 0.86 |
| cmpfit | 0.14 | 0.68 | 0.78 | 0.78 | 0.78 |
| levmar | 0.03 | 0.11 | 0.16 | 0.19 | 0.19 |
| SciPy `trf` | 0.19 | 0.68 | 0.86 | 0.86 | **0.95** |
| SciPy `dogbox` | **0.41** | **0.84** | **0.89** | **0.92** | 0.92 |

**The `lmdif_bc` numbers predate a60e60d**, which fixed its difference retry on the helical valley ([5.8](#58-finite-differences-lmdif_bc)). With the fix, the helical valley and the bounded Watson problems with $`n = 6`$ and $`n = 9`$ reach the best $`\|f\|`$, which gives 35 solved problems. No other run changes, except combustion: 523 calls instead of 534, with the same solution. The other `lmdif_bc` figures were not measured again. The comparison also predates the first-iteration scaling of [5.7](#57-the-scaling); among its problems, that changes only combustion, where every variable starts on a bound (fewer calls, the same solution), which was not measured again here.

**Notable cases.**
- **Where cminpack is worse:**
  - SciPy `dogbox` is the cheapest solver more often, and cheapest in total; for example, combustion costs it 170 evaluations, against 520 for `lmder_bc` and `lmstr_bc`, and Meyer 24 against 133 for `lmder_bc`.
  - cmpfit is cheaper on HATFLDB (a cost of 45, against 87 for `lmder_bc` and `lmstr_bc`).
  - On Brown almost-linear with $`n = 40`$ and a bound, `lmder_bc`, `lmstr_bc` and cmpfit (analytic) stop near $`\|f\| = 1`$, in a different basin, while `lmdif_bc` and SciPy reach 0.2529.
  - cmpfit meets stationarity $`\le 10^{-6}`$ more often, because its default `ftol` is tighter ($`10^{-10}`$, instead of $`1.5 \cdot 10^{-8}`$).
- **A bound $`100\,\varepsilon`$ from the start** (problem 9): cmpfit and SciPy `dogbox` stay at the start; cminpack and `trf` converge.
- **The linear function with $`x_1 \ge 0`$** (problem 11): cmpfit with differences stops at the wrong point that `tlmbcc` part 3 tests.
- **Calls outside the box:** cminpack, SciPy, levmar's `bc_der` and cmpfit with an analytic Jacobian never call the function outside the box; cmpfit with differences does in 1 run (5 calls), and levmar's `bc_dif` in 15 runs (11456 calls).

### 11.1 The hard bound-constrained problems (problems 12 to 17)

This comparison was run once, during the review of #248, on the problems that #248 added to `tlmbcc`; it is not part of the tests.

**After #252.** The cminpack rows below are those of 85a8eac, before the changes of #252 ([5.5](#55-the-safeguard-the-cauchy-step) to [5.7](#57-the-scaling)), which change them; the other solvers were not run again. With those changes, on the same platform and with the same settings, `lmder_bc`, `lmdif_bc` and `lmstr_bc` solve all 14 runs with `mode` 1 (12 before; higher is better), at a total cost of 5668, 5726 and 5593 evaluations (lower is better); `lmder_bc`'s total is 72% of cmpfit's 7827 on the same 14 runs. On the 6 common runs of the summary below, their costs are 870, 966 and 839 evaluations (1477, 1465 and 1570 before; cmpfit 1263 and 1264), and 11 of the 14 runs have a stationarity $`\le 10^{-6}`$ (10 before). With `mode` 2, they also solve all 14 runs (12, 14 and 13 before), at 7099, 6444 and 7078 evaluations. The per-run costs are those of the experiment results in #252.

**Setup.** macOS 27.2.1 on arm64, Apple clang 21.0.0 with `-O3` and its default `-ffp-contract=on`, double precision. This is not the platform of the comparison above, so the costs of the two are not comparable.
- cminpack at 85a8eac (the head of #248, merged as ae4117e; the library of bfade7f; the comparison was run at b709c87, an earlier head of #248 with the same library and `tlmbcc.c`: `git diff b709c87 85a8eac -- src include examples/tlmbcc.c` is empty), the long forms with the settings above, `maxfev` = $`100(n+1)`$ for `lmder_bc` and `lmstr_bc` and $`200(n+1)`$ for `lmdif_bc`; also with `mode` 2, as context.
- cmpfit 1.5 at `96b39e1`, default configuration (`side` = 3 with an analytic Jacobian, the default `side` = 0 with differences).
- levmar 2.6, `dlevmar_bc_der` and `dlevmar_bc_dif`, default `opts`, at most 1000 iterations, built with `HAVE_LAPACK` against Accelerate.
- SciPy 1.18.1 `least_squares`, `trf` and `dogbox`, analytic and `2-point`, default tolerances ($`10^{-8}`$) and `max_nfev` (NumPy 2.5.5, Python 3.14.10).
- lmfit-py 1.3.4, `minimize(method="leastsq")` with `min`/`max` on every parameter: MINUIT's transformation over MINPACK's `lmdif`, with differences only (lmfit-py does not transform a user Jacobian), `maxfev` = $`2000(n+1)`$.
- Ceres Solver 2.2.0: Levenberg-Marquardt with `DENSE_QR`, one thread, `SetParameterLowerBound`/`SetParameterUpperBound`, `max_num_iterations` = 1000, analytic (`CostFunction`) and forward differences (`DynamicNumericDiffCostFunction`). With `function_tolerance` = `parameter_tolerance` = $`\sqrt{\varepsilon}`$, every outcome is the same.
- The C library lmfit has no bounds (its `stepbound` is the initial step) and is left out.

Every solver evaluates the same compiled C functions, those of `tlmbcc.c` at 85a8eac (C and C++ solvers link them, Python calls them through `ctypes`), with the same starts, bounds and Jacobians; the stationarity measure is `tlmbcc`'s, and calls are counted in the callbacks. The drivers and scripts of this comparison and of the one above are not in the repository, so neither comparison can be rerun from it.

**Problems.** 14 runs of the 6 problems: NONSCOMP with $`n = 10`$ and 25, GENROSEB with $`n = 5`$ and 10, HS25, propane from $`x_s`$ and $`10\,x_s`$, Kojima-Shindo from $`x = 2`$ and from $`(1,0,0,1)`$, and Moré-Toraldo seeds 1 to 5 (M-T in the tables). Every one has a known solution $`x^*`$.

**Success and cost** are those of the comparison above, with two additions this set needs:
- an absolute floor on the $`\|f\|`$ test, since seven runs have a zero residual: $`\|f\| \le (1 + 10^{-6})\,\|f\|_{\text{best}} + 10^{-8}\,(1 + \|f(x_0)\|)`$;
- the solution check $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$: on NONSCOMP with $`n = 25`$, $`\|f\|`$ cannot tell the valley stall of [6.5](#65-known-limitations) item 4 ($`\|f\| = 5 \cdot 10^{-9}`$, 5% from $`x^*`$) from the solution. This check changes only that run.

Cost is in evaluations, lower is better ($`n_f + n\,n_J`$ with an analytic Jacobian, function calls with differences, counted in the callbacks).

**Per run.** Each cell: solved (**yes**/no), cost (evaluations, lower is better), stationarity (dimensionless, lower is better), and "**k out**" for k calls outside the box (lower is better).

Analytic Jacobians:

| Run | `lmder_bc` | `lmstr_bc` | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres | `lmder_bc` mode 2 | `lmstr_bc` mode 2 |
|---|---|---|---|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1352, 0e+00 | **yes** 1362, 0e+00 | **yes** 1055, 0e+00 | **yes** 1079, 1e-10 | no 7030, 5e-08 | **yes** 110, 4e-11 | **yes** 6011, 1e-12 | **yes** 100, 0e+00 | **yes** 100, 0e+00 |
| NONSCOMP n=25 | no 67300, 3e-10 | no 67300, 3e-10 | **yes** 446, 0e+00 | no 26994, 4e-15 | no 632, 1e-06 | **yes** 1482, 1e-08 | no 331, 4e-11 | no 67300, 1e-09 | no 67300, 1e-09 |
| GENROSEB n=5 | **yes** 55, 1e-05 | **yes** 55, 1e-05 | **yes** 86, 4e-07 | **yes** 13850, 2e-08 | **yes** 72, 6e-06 | **yes** 66, 5e-06 | no 584, 1e-02 | **yes** 55, 9e-06 | **yes** 55, 9e-06 |
| GENROSEB n=10 | **yes** 122, 1e-05 | **yes** 122, 1e-05 | **yes** 244, 7e-07 | **yes** 17235, 4e-08 | **yes** 121, 5e-07 | **yes** 165, 1e-05 | no 1021, 1e-02 | **yes** 89, 4e-05 | **yes** 89, 4e-05 |
| HS25 | no 13, 4e-01 | no 13, 4e-01 | **yes** 169, 4e-15 | no 5001, 1e-08 | **yes** 86, 2e-11 | no 4, 1e-08 | **yes** 110, 5e-11 | **yes** 83, 2e-15 | **yes** 83, 6e-15 |
| propane x_s | **yes** 61, 4e-15 | **yes** 61, 4e-15 | **yes** 62, 4e-15 | **yes** 253, 2e-11 | **yes** 228, 4e-10 | **yes** 60, 2e-13 | **yes** 356, 6e-11 | **yes** 61, 4e-15 | **yes** 61, 4e-15 |
| propane 10x_s | **yes** 121, 7e-15 | **yes** 121, 4e-15 | **yes** 62, 2e-19 | no 391148, 7e-01 | **yes** 180, 3e-12 | **yes** 60, 2e-13 | **yes** 559, 9e-13 | no 49, 3e-01 | **yes** 593, 4e-15 |
| Kojima-Shindo x=2 | **yes** 136, 6e-15 | **yes** 127, 6e-15 | **yes** 83, 9e-15 | no 26764, 5e-03 | no 189, 4e-05 | **yes** 90, 9e-12 | no 1245, 2e-02 | **yes** 220, 6e-15 | **yes** 148, 6e-15 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 100, 4e-15 | **yes** 145, 6e-16 | **yes** 65, 6e-15 | no 25588, 5e-04 | no 144, 3e-05 | no 28, 1e-01 | no 1228, 7e-07 | **yes** 82, 6e-15 | **yes** 109, 1e-14 |
| M-T seed 1 | **yes** 187, 4e-14 | **yes** 280, 2e-15 | **yes** 249, 9e-15 | **yes** 18600, 2e-08 | **yes** 558, 2e-05 | **yes** 248, 3e-15 | no 3005, 2e-01 | **yes** 280, 2e-15 | **yes** 311, 3e-15 |
| M-T seed 2 | **yes** 1117, 6e-17 | **yes** 1117, 1e-15 | **yes** 1520, 6e-17 | **yes** 14629, 9e-09 | **yes** 496, 1e-07 | no 93000, 4e-02 | no 3071, 1e-01 | **yes** 652, 2e-15 | **yes** 652, 7e-16 |
| M-T seed 3 | **yes** 931, 6e-05 | **yes** 931, 6e-05 | **yes** 560, 4e-06 | **yes** 15566, 3e-09 | **yes** 558, 5e-06 | **yes** 1023, 2e-04 | no 2832, 9e-02 | **yes** 466, 3e-05 | **yes** 466, 3e-05 |
| M-T seed 4 | **yes** 869, 1e-14 | **yes** 869, 2e-14 | **yes** 1024, 5e-15 | no 35054, 1e-02 | **yes** 930, 1e-05 | no 248, 7e-04 | no 3956, 5e-02 | **yes** 652, 1e-14 | **yes** 652, 2e-14 |
| M-T seed 5 | **yes** 5550, 3e-13 | **yes** 5519, 4e-13 | **yes** 2202, 2e-13 | no 32399, 9e-02 | **yes** 1736, 2e-07 | no 279, 6e-05 | no 4627, 3e-01 | **yes** 3504, 2e-13 | **yes** 3504, 1e-16 |

Finite differences:

| Run | `lmdif_bc` | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres | `lmdif_bc` mode 2 |
|---|---|---|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1362, 0e+00 | **yes** 1055, 0e+00 | **yes** 1189, 2e-09 | no 7030, 5e-08 | **yes** 110, 7e-11 | **yes** 22003, 3e-07 | **yes** 6501, 3e-12 | **yes** 100, 0e+00 |
| NONSCOMP n=25 | no 5212, 3e-10 | **yes** 314, 0e+00 | no 27994, 3e-12 | no 632, 1e-06 | **yes** 1482, 2e-08 | no 886, 7e-10 | no 344, 5e-11 | **yes** 340, 0e+00 |
| GENROSEB n=5 | **yes** 55, 1e-05 | **yes** 86, 4e-07 | **yes** 3076, 2e-05, **47 out** | **yes** 72, 6e-06 | **yes** 66, 5e-06 | no 51, 2e-02 | no 693, 1e-02, **257 out** | **yes** 55, 9e-06 |
| GENROSEB n=10 | **yes** 122, 1e-05 | **yes** 244, 7e-07 | **yes** 2591, 1e-05, **34 out** | **yes** 121, 5e-07 | **yes** 165, 1e-05 | no 65, 1e-02 | no 1120, 1e-02, **217 out** | **yes** 89, 4e-05 |
| HS25 | no 13, 4e-01 | **yes** 219, 4e-15 | no 6001, 1e-08, **1000 out** | **yes** 70, 4e-09 | no 4, 1e-08 | no 22, 5e-01 | **yes** 139, 1e-13, **18 out** | **yes** 83, 4e-15 |
| propane x_s | **yes** 61, 7e-15 | **yes** 62, 1e-14 | **yes** 274, 1e-12 | **yes** 228, 4e-10 | **yes** 60, 1e-13 | **yes** 64, 3e-12 | **yes** 387, 4e-13 | **yes** 61, 7e-15 |
| propane 10x_s | **yes** 109, 1e-14 | **yes** 62, 2e-14 | no 1592, 7e-01 | **yes** 180, 3e-12 | **yes** 60, 2e-13 | **yes** 100, 2e-13 | **yes** 595, 6e-11 | **yes** 618, 3e-13 |
| Kojima-Shindo x=2 | **yes** 164, 2e-16 | **yes** 83, 3e-15 | no 27770, 5e-03 | no 189, 4e-05 | **yes** 90, 9e-12 | **yes** 2735, 1e-11 | no 1403, 2e-02 | **yes** 151, 8e-15 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 102, 4e-15 | **yes** 65, 2e-14 | no 26588, 5e-04 | no 144, 3e-05 | **yes** 72, 1e-10 | **yes** 193, 3e-12 | no 1374, 7e-07 | **yes** 85, 6e-15 |
| M-T seed 1 | **yes** 187, 7e-07 | **yes** 250, 3e-08 | **yes** 20027, 2e-09, **2531 out** | **yes** 558, 2e-05 | **yes** 279, 5e-09 | no 36597, 2e-04 | no 3104, 2e-01, **361 out** | **yes** 280, 2e-08 |
| M-T seed 2 | **yes** 1117, 6e-09 | **yes** 1552, 9e-09 | **yes** 12898, 7e-09, **1746 out** | **yes** 496, 1e-07 | no 93000, 4e-02 | no 35, 2e-02 | no 3172, 1e-01, **518 out** | **yes** 652, 5e-09 |
| M-T seed 3 | **yes** 931, 3e-05 | **yes** 560, 5e-06 | **yes** 17212, 2e-10, **1623 out** | **yes** 558, 5e-06 | **yes** 1023, 2e-04 | no 13325, 1e-04 | no 2925, 9e-02, **138 out** | **yes** 466, 3e-05 |
| M-T seed 4 | **yes** 869, 8e-10 | **yes** 1339, 1e-09 | no 35854, 1e-02, **8246 out** | **yes** 930, 1e-05 | no 248, 7e-04 | no 2132, 1e-02 | no 4086, 5e-02, **1005 out** | **yes** 652, 5e-10 |
| M-T seed 5 | **yes** 5891, 1e-08 | **yes** 2110, 2e-08 | no 33399, 9e-02, **6613 out** | **yes** 1364, 2e-07 | no 279, 6e-05 | **yes** 5617, 5e-06 | no 4779, 3e-01, **1153 out** | **yes** 4868, 4e-08 |

**Summary** over the 14 runs, with the settings above (`mode` 1). "Solved" and "Stationarity $`\le 10^{-6}`$" are numbers of runs, of 14, higher is better; stationary runs are counted whether solved or not (so levmar `bc_der` has 9 stationary runs and 7 solved), and the counts use the unrounded values, while the tables above round them to one digit (SciPy `trf`'s "1e-06" on NONSCOMP $`n = 25`$ is above $`10^{-6}`$ and not counted); "Runs calling outside the box" is a number of runs, with the number of such calls in parentheses, lower is better; the last column is the cost summed over the 6 runs that cminpack, cmpfit and both SciPy methods all solve (GENROSEB $`n = 5`$ and 10, propane from both starts, M-T seeds 1 and 3), in evaluations, lower is better, and "—" for a solver that fails one of them. Only propane from $`x_s`$ is solved by every solver.

| Solver | Solved (of 14, higher is better) | Stationarity $`\le 10^{-6}`$ (higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 6 common runs (evaluations, lower is better) |
|---|---|---|---|---|
| `lmder_bc` | 12 | 10 | 0 | 1477 |
| `lmstr_bc` | 12 | 10 | 0 | 1570 |
| cmpfit (analytic) | **14** | **13** | 0 | **1263** |
| levmar `bc_der` | 7 | 9 | 0 | — |
| SciPy `trf` (analytic) | 10 | 7 | 0 | 1717 |
| SciPy `dogbox` (analytic) | 9 | 7 | 0 | 1622 |
| Ceres (analytic) | 4 | 6 | 0 | — |
| `lmdif_bc` | 12 | 10 | 0 | 1465 |
| cmpfit (differences) | **14** | **13** | 0 | **1264** |
| levmar `bc_dif` | 7 | 7 | **8 (21840 calls)** | — |
| SciPy `trf` (`2-point`) | 10 | 7 | 0 | 1717 |
| SciPy `dogbox` (`2-point`) | 10 | 8 | 0 | 1653 |
| lmfit-py (`leastsq`) | 6 | 6 | 0 | — |
| Ceres (forward differences) | 4 | 6 | **8 (3667 calls)** | — |

**Performance profiles** [[DM02]](#ref-dm02): $`\pi(r)`$ is the fraction of the 14 runs that a solver solves within a factor $`r`$ of the cheapest successful solver in its group; dimensionless, higher is better.

| Analytic Jacobian | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | 0.21 | 0.57 | 0.79 | 0.79 | 0.86 |
| `lmstr_bc` | 0.14 | 0.50 | 0.79 | 0.79 | 0.86 |
| cmpfit | 0.21 | **0.79** | **0.93** | **0.93** | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | **0.36** | 0.50 | 0.71 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.57 | 0.64 | 0.64 | 0.64 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

| Finite differences | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` | 0.21 | 0.64 | 0.71 | 0.79 | 0.86 |
| cmpfit | 0.21 | **0.71** | **0.93** | **0.93** | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | **0.36** | 0.50 | 0.71 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.64 | 0.64 | 0.71 | 0.71 |
| lmfit-py | 0.00 | 0.14 | 0.21 | 0.29 | 0.29 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

**Notable cases.**
- **cmpfit does better than cminpack here:** it solves all 14 runs and is cheaper on the 6 common ones (1263 against 1477 for `lmder_bc`). cminpack solves more than SciPy (9 or 10), levmar (7), lmfit-py (6) and Ceres (4), and never calls outside the box (levmar `bc_dif` and Ceres's differences do).
- **HS25 ([6.5](#65-known-limitations) item 5, #246):** cminpack's three solvers stop at $`(100, 25.6, 2.83)`$; cmpfit, SciPy `trf` and Ceres solve it. With `ftol` = `xtol` = `gtol` = $`10^{-10}`$, cmpfit's defaults, cminpack solves it too (`lmder_bc` 183, `lmdif_bc` 185), and `mode` 2 solves it with the default tolerances (83). With cminpack's $`\sqrt{\varepsilon}`$, cmpfit makes the same `xtol` stop (`info` 2 after a cost of 5, $`\|f\| = 5.71`$; from the traced analysis below).
- **NONSCOMP with $`n = 25`$ (item 4, #247):** only cmpfit, SciPy `dogbox` and `lmdif_bc` with `mode` 2 reach $`x^*`$; SciPy `trf`, levmar, Ceres and lmfit-py also stop far from it. As in [6.5](#65-known-limitations) item 4, the bounds lead cminpack's iterates into the valley, and the stall itself is MINPACK's constant-radius rule. cmpfit's radius $`\Delta = 2\|Ds\|`$ after the first, shortened, step raises $`\lambda`$, so its later steps fit in the box; cminpack's radius rule after a shortened step ([5.6](#56-the-trust-region-radius)) keeps $`\Delta`$ large, so its LM steps (with $`\lambda`$ close to 0) are cut to a tiny $`\alpha`$ and replaced by Cauchy steps, which lead into the valley. cmpfit's rule is the one [5.6](#56-the-trust-region-radius) departs from for the theory's sake ($`\Delta^+ \ge \Delta`$ after a very successful step), so it is not by itself a fix.
- **Moré-Toraldo seed 5 (item 1, #230):** cminpack converges at 2.5 to 4.3 times the cost of cmpfit and SciPy `trf`. The whole-step $`\alpha`$ scaling cuts the steps (the cause of [6.5](#65-known-limitations) item 1), and since the radius stays large after shortened steps, $`\lambda`$ stays near 0, so the next LM steps again point out of the box and are cut again or replaced by the Cauchy step; 110 of its 139 Cauchy replacements come from the active-bound condition of the safeguard ([5.5](#55-the-safeguard-the-cauchy-step)), not from insufficient decrease.
- **Others:** SciPy `dogbox` fails M-T seeds 2, 4 and 5; Ceres stops on its parameter tolerance at non-stationary points on GENROSEB, Kojima-Shindo and the M-T runs; levmar reaches its iteration limit on most runs; lmfit-py fails M-T seeds 1 to 4 and solves seed 5 at a cost of 5617.

The mechanisms of NONSCOMP $`n = 25`$, seed 5 and cmpfit's HS25 stop come from a later analysis, not from this comparison: traced with print statements in `lmcore`/`lmbc_step` and in cmpfit's `mpfit.c` (96b39e1), in a build not in the repository, on the same platform, at 85a8eac.

**Not verified:** costs count an analytic Jacobian as $`n`$ evaluations even where a solver gets $`f`$ in the same call (cmpfit with `side` = 3, Ceres); Ceres's extra Jacobian evaluations were not traced; SciPy's `2-point` costs are counted in the callbacks here, which gives the same numbers as the convention of the comparison above ($`n`$ evaluations per difference Jacobian); the results are from one platform and compiler, and several runs change with the compiler and multiply-add contraction ([10.1](#101-tlmbcc)).

## 12. Decisions

1. **Names:** `lmder_bc`, `lmdif_bc`, `lmstr_bc` ("bound-constrained").
2. **Short forms** `lmder1_bc`, `lmdif1_bc` and `lmstr1_bc`, with the settings of `lmder1`, `lmdif1` and `lmstr1`, from the first version.
3. **`lmstr_bc`** is included, since freezing carries over to $`R`$ ([5.9](#59-lmstr_bc)).
4. **Argument order:** the bounds right after `x`, and `wab` at the end ([section 7](#7-c-api)).
5. **A starting point outside the box is an error:** `info` is 0, without calling the function, as SciPy does. Clamping it silently would hide bugs in the caller. For comparison:
   - SciPy's `least_squares` raises `ValueError("Initial guess is outside of provided bounds")` ([`least_squares.py` L901-902](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L901-L902)). It also rejects $`\ell_j \ge u_j`$, so it has no fixed variables.
   - For `trf` only, SciPy moves points that lie within a relative $`10^{-10}`$ of a bound slightly inside, because `trf` needs strictly interior iterates ([`make_strictly_feasible`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L440-L464)).
   - levmar instead projects an outside start onto the box, with a warning on stderr (`lmbc_core.c` line 516).
6. **Fixed variables** ($`\ell_j = u_j`$) are allowed, unlike in SciPy, and cost no evaluation in `lmdif_bc`.
7. **No bounds for the equation solvers `hybrd` and `hybrj`.** A root may not exist inside the box, and `lmder_bc` can be used on the equations instead.
8. **No f2c versions** ([section 9](#9-where-the-code-is)).
9. **cmpfit's predicted-reduction error** was reported upstream, with a proposed fix ([section 3.1](#31-cmpfits-method)).

## 13. Tried and dropped

- **Starting the Cauchy search at the model minimizer along $`-D^{-2}g`$**, i.e. at $`\min(t_0, t^*)`$ instead of $`t_0`$, where $`t^*`$ minimizes the model along the unprojected direction. It made the runs where a bound is hit on the way slower. During #211, with inactive bounds, `lmder_bc` went from 5772 to 7004 evaluations, with 3 more failures: Watson with $`n = 12`$ from 356 to 1300 evaluations (`maxfev`), Osborne 1 from 344 to 600 (`maxfev`), and Rosenbrock from $`100\,x_0`$ from 9 to 84 (these counts are `nfev`, from the probe of [section 10.3](#103-the-cost-of-inactive-bounds)). It helped only modestly with active bounds (bounds on $`x_1`$ to $`x_3`$: 7323 to 6782 for `lmder_bc`, but 35717 to 37702 for `lmdif_bc`). Measured again during #216, with a probe whose settings were not recorded, so that its totals cannot be compared with those of #211, it cost 40% more evaluations with inactive bounds for `lmder_bc`. In these runs most LM steps are shortened a lot and lose to a better Cauchy point, so the iteration becomes projected steepest descent; this points to the scaling, not to the Cauchy rule.
- **Excluding the frozen components from $`\|D^{-1}g\|`$ in $`t_0`$**: no measurable effect.
- **The rule $`\Delta^+ = \max(\Delta, 2\|Ds\|)`$ after every good step**, not only shortened ones: the radius then never shrinks after Gauss-Newton steps near a solution, so the `xtol` test cannot end the iteration. On the helical valley with inactive bounds, `lmdif_bc` took 187, 212 and 190 evaluations from the three starting points, more than 5 times the 35, 56 and 39 with the rule restricted to shortened steps (`lmdif`: 35, 65 and 67).
- **Retrying a difference column only when it is exactly zero**: this cured the linear function with $`x_1 \ge 0`$, but not with $`x_1 \ge \pm 2.98 \cdot 10^{-8}`$, where the column is 1 or 2 ulps of noise and the solver stopped at $`\|f\| = 3.162`$ instead of 2.449. Comparing each change with its own residual's size then failed on the helical valley, hence the rule of [5.8](#58-finite-differences-lmdif_bc).

The following were tried during #252, against the variant adopted (the repair, $`\Delta_L`$, the rescaling and the `xtol` test of [5.5](#55-the-safeguard-the-cauchy-step) to [5.7](#57-the-scaling)), on the hard problems of [11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17) and the MGH probe of [6.5](#65-known-limitations), item 7 (the experiment results are in #252):
- **Dropping the active-bound condition of the safeguard** (variant C's C1), instead of the repair. It solves the same 84 hard runs at a similar cost (5621, 6570 and 6182 evaluations in `mode` 1), and `tlmbcc` passes. It was dropped because it gives up H6, and with it the hypotheses of the identification theorems ([[CGT88a]](#ref-cgt88a), Lemma 13 and Theorems 14 and 15; [[CGT00]](#ref-cgt00), Lemma 12.3.7, Theorem 12.3.8 and Corollary 12.3.9; [[BMT90]](#ref-bmt90), Theorem 7.2) and of [[BMT90]](#ref-bmt90), Theorem 6.6 and Corollary 6.7. The cost shows: on Kojima-Shindo from $`x = 2`$ with `lmstr_bc` in `mode` 1, it takes 75 iterations (667 evaluations), and the active set changes until iteration 73; the repair takes 13 iterations (109 evaluations).
- **The active-bound condition only for the bounds with $`g_j \ne 0`$.** No effect on seed 5, where all 111 rejections by the old condition were bounds that the Cauchy path reaches (case (b) of [5.5](#55-the-safeguard-the-cauchy-step)), and `tlmbcc` failed 4 checks on seed 5.
- **The `xtol` test over the free variables** (variant C's C4): $`\|Dx\|`$ without every variable on a bound at the new point. Its results were identical to those of the test adopted ([5.7](#57-the-scaling)), which leaves out only the variables with the provisional scale 1: on the hard problems and the MGH probe, the same runs and costs, and 2 calls fewer in `tlmbcc`. The narrower test was kept, since it changes the meaning of `xtol` only for those variables, and not for every bounded run with an active bound.
- **The scale $`d_j = \min(1, \|Je_j\|)`$ for a variable that starts on a bound**, instead of the `xtol` change: it loses HS25 with `lmdif_bc` in `mode` 1, where the difference column of $`x_1`$ at the flat start is exactly 0, so $`d_1`$ falls back to 1.
- **Letting $`\Delta_L`$ grow in the middle band**, and $`\Delta_L^+ = 2\|Ds\|`$ without the floor $`\Delta_L/2`$ after a good shortened step: see [5.6](#56-the-trust-region-radius).
- **Making the repair only when the unrepaired step passes the decrease test** (a step that fails it is replaced by $`s_C`$ at once): this keeps H6 too, but on the Moré-Toraldo seeds it changes the costs both ways (seed 5 in `mode` 1: 1706 evaluations against 2822; seed 3: 404 against 311); the rule of the experiments of #252, which repairs first and tests once, was kept; it is also the simpler code.

## 14. Open questions and future work

- **NaN and infinite values** (issue #215), resolved: the C solvers stop with `info` = 0 on a non-finite function value at the start or a non-finite Jacobian (with a zero residual, they return its usual code), and treat a non-finite value at a trial point as a failed step. The f2c versions, like FORTRAN MINPACK, do not check. On a bound, a non-finite Jacobian column with a nonzero residual stops the bounded solvers with `info` = 0; freezing the variable instead is an open question (issue #223).
- **Blocked steps** ([6.5](#65-known-limitations), item 1, #230): the repair and $`\Delta_L`$ (#252) make the blocked steps rare, but the rule of scaling the whole step by $`\alpha`$ is unchanged. Putting the limiting variable on its bound and recomputing $`\alpha`$, or projecting $`x + p`$ onto the box, are still open.
- **The stall in a curved valley** ([6.5](#65-known-limitations), item 4, issue #247): the bounded runs of NONSCOMP converge since #252, but MINPACK's radius rule keeps $`\Delta`$ when $`1/4 < \rho < 3/4`$, also without bounds, and the stall shows on Watson with $`n = 12`$ (item 7). A rule that lets $`\Delta`$ grow when $`\rho`$ stays in that range for many iterations is a possible change, which would also change the unbounded solvers.
- **An iterate a hair inside a bound where the Jacobian is huge** ([6.5](#65-known-limitations), item 6): snapping is relative to $`|x_j|`$, so a variable at $`10^{-19}`$ from a bound at 0 is not snapped. A snapping rule relative to the scale of the step, or to the box, is a possible change.
- **The false stop from a flat start** (item 5, #246) and **the false stop at the start** (item 2, #231) were resolved by #252.
- **The exact first minimizer of the model along the projected path** for the Cauchy point (the generalized Cauchy point of [[CGT88a]](#ref-cgt88a)), instead of backtracking. It is cheap for bounds ([[CGT00]](#ref-cgt00), section 17.3), and is what LANCELOT does. Tried during #252 with the repair against it (variant GR): it solves the most runs of the MGH probe (705 of 774 in that experiment's probe, against 665 for the variant adopted), and would let identification rest on Theorem 14 of [[CGT88a]](#ref-cgt88a); but it costs a breakpoint search (about 80 lines), is 8% to 38% dearer on the hard problems with `mode` 1, and has a regression on Meyer with `mode` 2 to be understood first.
- **Scaling refinements:** a stateful scaling, which replaces the provisional $`d_j = 1`$ of [5.7](#57-the-scaling) by the column norm when $`x_j`$ leaves its bound (also for the variables frozen at the first iteration), and more generally ignoring the columns of variables on a bound when computing the scaling. The dropped Cauchy-start experiment ([section 13](#13-tried-and-dropped)) points in that direction.
- **A written convergence proof** for this exact variant, covering the departures of [section 6.4](#64-what-this-gives-and-the-gaps): the open case of condition (3.4) of [[Mor88]](#ref-mor88) for the boundary start of the Cauchy search, the extra argument for the unscaled Cauchy path of [[BMT90]](#ref-bmt90) under the rescaling, and the identification of the active bounds through [[BMT90]](#ref-bmt90), Theorem 7.2. A written proof of global convergence is in draft PR #254 (`docs/box-constraints-proof.md`), to be merged after this change (#252).
- **Where cminpack is slower** than SciPy's `dogbox` ([section 11](#11-a-one-time-comparison-with-other-solvers)), for example on combustion and Meyer. On the hard problems, cminpack now solves all 14 runs, as cmpfit does, at a lower cost ([11.1](#111-the-hard-bound-constrained-problems-problems-12-to-17)).

## 15. References

### Methods and software

- <a id="ref-bcl99"></a>**[BCL99]** M. A. Branch, T. F. Coleman, Y. Li, "A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems", SIAM J. Sci. Comput. 21(1), 1-23, 1999 (SciPy's `trf`). https://doi.org/10.1137/S1064827595289108
- <a id="ref-ceres"></a>**[Ceres]** Ceres Solver, http://ceres-solver.org/. Bounds handling in [`internal/ceres/trust_region_minimizer.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) (commit `5858496`), and issue https://github.com/ceres-solver/ceres-solver/issues/187.
- <a id="ref-cmpfit"></a>**[cmpfit]** C. B. Markwardt, cmpfit (MPFIT in C), https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html. The code was read in `mpfit.c` of the mirror https://github.com/acinostroza/cmpfit at commit [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c).
- <a id="ref-galahad"></a>**[GALAHAD]** GALAHAD, including LANCELOT B: https://www.galahad.rl.ac.uk/
- <a id="ref-kyf04"></a>**[KYF04]** C. Kanzow, N. Yamashita, M. Fukushima, "Levenberg-Marquardt methods with strong local convergence properties for solving nonlinear equations with convex constraints", J. Comput. Appl. Math. 172, 375-397, 2004. https://doi.org/10.1016/j.cam.2004.02.013. It was published again by mistake in volume 173; the erratum (vol. 177, p. 241, 2005, https://doi.org/10.1016/j.cam.2004.12.022) says to cite volume 172.
- <a id="ref-levmar"></a>**[levmar]** M. I. A. Lourakis, levmar 2.6, https://users.ics.forth.gr/~lourakis/levmar/ (tarball [`levmar-2.6.tgz`](https://users.ics.forth.gr/~lourakis/levmar/levmar-2.6.tgz)). The bounded solver is in `lmbc_core.c`, and the test problems are in `lmdemo.c`.
- <a id="ref-lmfit"></a>**[lmfit]** lmfit's constraint hint, archived: https://web.archive.org/web/20190204223728/http://apps.jcns.fz-juelich.de/doku/sc/lmfit:constraints
- <a id="ref-lmfit-py"></a>**[lmfit-py]** lmfit-py, "Bounds implementation": https://lmfit.github.io/lmfit-py/bounds.html
- <a id="ref-mar09"></a>**[Mar09]** C. B. Markwardt, "Non-linear least squares fitting in IDL with MPFIT", ASP Conference Series 411, 251, 2009. https://arxiv.org/abs/0902.2850
- <a id="ref-scipy"></a>**[SciPy]** SciPy `least_squares`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html
- <a id="ref-tgt07"></a>**[TGT07]** A. Tröltzsch, S. Gratton, Ph. L. Toint, "Benchmarking of bound-constrained optimization software", CERFACS working note WN/PA/07/143, 2007. https://www.cerfacs.fr/algor/reports/2007/WN_PA_07_143.pdf
- <a id="ref-vl04"></a>**[VL04]** C. Voglis, I. E. Lagaris, "A rectangular trust region dogleg approach for unconstrained and bound constrained nonlinear optimization", WSEAS International Conference on Applied Mathematics, 2004 (SciPy's `dogbox`; no DOI).

### Convergence theory

- <a id="ref-bm88"></a>**[BM88]** J. V. Burke, J. J. Moré, "On the identification of active constraints", SIAM J. Numer. Anal. 25(5), 1197-1211, 1988. https://doi.org/10.1137/0725068
- <a id="ref-bmt90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867
- <a id="ref-cgst93"></a>**[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009
- <a id="ref-cgt88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029
- <a id="ref-cgt00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. Chapter 12: first-order convergence p. 459, keeping the Cauchy step's active constraints p. 461, identification Theorem 12.3.8 and Corollary 12.3.9. https://doi.org/10.1137/1.9780898719857
- <a id="ref-ckprs13"></a>**[CKPRS13]** P. D. Conejo, E. W. Karas, L. G. Pedroso, A. A. Ribeiro, M. Sachine, "Global convergence of trust-region algorithms for convex constrained minimization without derivatives", Appl. Math. Comput. 220, 324-330, 2013. https://doi.org/10.1016/j.amc.2013.06.041
- <a id="ref-mor78"></a>**[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in Numerical Analysis, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700
- <a id="ref-mor88"></a>**[Mor88]** J. J. Moré, "Trust regions and projected gradients", in System Modelling and Optimization, Lecture Notes in Control and Information Sciences 113, 1-13, Springer, 1988. https://doi.org/10.1007/BFb0042769

### Test problems and benchmarking

- <a id="ref-acmx92"></a>**[ACMX92]** B. M. Averick, R. G. Carter, J. J. Moré, G.-L. Xue, "The MINPACK-2 test problem collection", Argonne National Laboratory, ANL/MCS-TM-150 (Revised), 1992 (preprint MCS-P153-0692); sections 2.7 and 2.8, the combustion of propane. https://doi.org/10.2172/79972. The Fortran code is at https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/ (`dcpffj.f` and `dcprfj.f`).
- <a id="ref-cgt88b"></a>**[CGT88b]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Testing a class of methods for solving minimization problems with simple bounds on the variables", Math. Comp. 50(182), 399-430, 1988. https://doi.org/10.1090/S0025-5718-1988-0929544-3
- <a id="ref-dm02"></a>**[DM02]** E. D. Dolan, J. J. Moré, "Benchmarking optimization software with performance profiles", Math. Programming 91, 201-213, 2002. https://doi.org/10.1007/s101070100263
- <a id="ref-dstvb18"></a>**[dSTVB18]** D. di Serafino, G. Toraldo, M. Viola, J. Barlow, "A two-phase gradient method for quadratic programming problems with a single linear constraint and bounds on the variables", SIAM J. Optim. 28(4), 2809-2838, 2018; section 5.1 spells out the generator of [[MT89]](#ref-mt89). https://doi.org/10.1137/17M1128538, https://arxiv.org/abs/1705.01797
- <a id="ref-fp99"></a>**[FP99]** C. A. Floudas, P. M. Pardalos et al., *Handbook of Test Problems in Local and Global Optimization*, Kluwer, 1999. https://doi.org/10.1007/978-1-4757-3040-1
- <a id="ref-got15"></a>**[GOT15]** N. I. M. Gould, D. Orban, Ph. L. Toint, "CUTEst: a constrained and unconstrained testing environment with safe threads for mathematical optimization", Comput. Optim. Appl. 60, 545-557, 2015 (HATFLDB, HATFLDC). https://doi.org/10.1007/s10589-014-9687-3
- <a id="ref-hs81"></a>**[HS81]** W. Hock, K. Schittkowski, *Test Examples for Nonlinear Programming Codes*, Lecture Notes in Economics and Mathematical Systems 187, Springer, 1981. https://doi.org/10.1007/978-3-642-48320-2
- <a id="ref-kp07"></a>**[KP07]** C. Kanzow, S. Petra, "Projected filter trust region methods for a semismooth least squares formulation of mixed complementarity problems", Optim. Methods Softw. 22(5), 713-735, 2007. https://doi.org/10.1080/10556780701296455
- <a id="ref-ks86"></a>**[KS86]** M. Kojima, S. Shindo, "Extension of Newton and quasi-Newton methods to systems of PC¹ equations", J. Oper. Res. Soc. Japan 29(4), 352-375, 1986; problem 1, p. 369. https://doi.org/10.15807/jorsj.29.352
- <a id="ref-les91"></a>**[Les91]** M. Lescrenier, "Convergence of trust region algorithms for optimization with bounds when strict complementarity does not hold", SIAM J. Numer. Anal. 28(2), 476-495, 1991 (NONSCOMP). https://doi.org/10.1137/0728026
- <a id="ref-mgh81"></a>**[MGH81]** J. J. Moré, B. S. Garbow, K. E. Hillstrom, "Testing unconstrained optimization software", ACM Trans. Math. Software 7(1), 17-41, 1981 (the problems in cminpack's `examples/ssqfcn.c` and `examples/vecfcn.c`). https://doi.org/10.1145/355934.355936
- <a id="ref-mt89"></a>**[MT89]** J. J. Moré, G. Toraldo, "Algorithms for bound constrained quadratic programming problems", Numer. Math. 55, 377-400, 1989. https://doi.org/10.1007/BF01396045
- <a id="ref-nas84"></a>**[Nas84]** S. G. Nash, "Newton-type minimization via the Lanczos method", SIAM J. Numer. Anal. 21(4), 770-788, 1984 (GENROSEB). https://doi.org/10.1137/0721052
- <a id="ref-pm88"></a>**[PM88]** S. K. Park, K. W. Miller, "Random number generators: good ones are hard to find", Commun. ACM 31(10), 1192-1201, 1988. https://doi.org/10.1145/63039.63042
- <a id="ref-scipy-tests"></a>**[SciPy-tests]** SciPy's tests, [`scipy/optimize/tests/test_least_squares.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py) (commit `e40beba`).
- <a id="ref-sif"></a>**[SIF]** The CUTEst SIF test problems, https://bitbucket.org/optrove/sif (`HATFLDB.SIF`, `HATFLDC.SIF`, `NONSCOMP.SIF`, `GENROSEB.SIF`, `HS25.SIF`).
