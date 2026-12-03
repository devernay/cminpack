# Bound-constrained least squares in cminpack

*This document describes the bounded least-squares solvers `lmder_bc`, `lmdif_bc` and `lmstr_bc` and their short forms: the method, its convergence theory, the C and C++ APIs, the tests, a comparison with other solvers, and the decisions taken along the way. Citations such as [[KYF04]](#ref-KYF04) link to the [references](#15-references) at the end. Links to external code point to exact lines at a fixed commit. The design was first proposed in issue #204, and implemented in #211 and #216.*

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

1. **Steps stay in the box.** Variables stuck on a bound are frozen, steps are shortened to stay inside the box and snapped onto the bounds, and finite differences are taken towards the inside. This is the method of cmpfit [[Mar09]](#ref-Mar09), a C port of MINPACK with bounds.
2. **The predicted reduction is computed exactly** for the step actually taken. cmpfit gets it wrong for shortened steps ([section 3.1](#31-cmpfits-method)).
3. **A safeguard gives the method a convergence theory.** The step must reduce the model at least a fixed fraction as much as a projected-gradient step (the generalized Cauchy step), and must keep the bounds that step makes active; otherwise the Cauchy step is taken. This is the standard device of bound-constrained trust-region methods [[CGT88a]](#ref-CGT88a) [[BMT90]](#ref-BMT90).
4. **The trust-region radius rules are adjusted**, so that shortened steps do not make the radius collapse, and the **scaling** does not grow while a variable is on a bound (and is 1 at the first iteration for a variable that starts on one).

With these rules, the method meets the hypotheses of published convergence theorems one by one, with stated departures ([section 6](#6-convergence)): every limit point is stationary, and the active bounds are identified after finitely many iterations at a non-degenerate solution. The known limitations, including a case where progress is very slow, are in [section 6.5](#65-known-limitations).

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

`lmder` (and `lmdif`, which approximates $`J`$ by forward differences) is a trust-region method [[Mor78]](#ref-Mor78). At the current point $`x`$, it uses the linear model of the residuals, which gives the quadratic model of $`\phi`$

```math
m(s) = \tfrac12 \|f + J s\|^2 .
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
\rho = \frac{\phi(x) - \phi(x+s)}{m(0) - m(s)} ,
```

is at least $`10^{-4}`$. MINPACK then updates $`\Delta`$:
- shrink: $`\Delta^+ = \tau \min(\Delta, 10\|Ds\|)`$ with $`\tau \in [0.1, 0.5]`$ if $`\rho \le 1/4`$ ([L447-448](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L447-L448));
- expand: $`\Delta^+ = 2\|Ds\|`$ if $`\rho \ge 3/4`$, or if $`\lambda = 0`$ and $`\rho > 1/4`$ ([L452](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L452));
- otherwise, keep $`\Delta`$.

On the first iteration, $`\Delta`$ is reduced to the first step's length ([L390](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L390)). In the code, `pnorm` is $`\|Ds\|`$, and `prered` is the scaled predicted reduction $`2(m(0) - m(s))/\|f\|^2`$ ([L414-425](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L414-L425)).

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
| **SciPy** `least_squares` [[SciPy]](#ref-SciPy) | `trf`: trust-region reflective [[BCL99]](#ref-BCL99), with iterates kept strictly inside the box. `dogbox`: dogleg with a rectangular trust region intersected with the box [[VL04]](#ref-VL04). Its MINPACK method `lm` "doesn't handle bounds". | `trf`: yes |
| **cmpfit / MPFIT** [[Mar09]](#ref-Mar09) (C and IDL, MINPACK-style license) | Inside MINPACK's `lmdif`: freezing, shortening and snapping ([section 3.1](#31-cmpfits-method)). | None published, and its predicted reduction is wrong for shortened steps |
| **levmar** [[levmar]](#ref-levmar) (C, GPL) | `levmar_bc_der` cites [[KYF04]](#ref-KYF04) ([section 3.2](#32-kanzow-yamashita-and-fukushima-used-by-levmar)) in `lmbc_core.c` line 353. It tries a projected LM step first, then a line search along the projected direction (line 819), then a projected-gradient step (line 874). Its damping starts at "Kanzow's starting mu" (line 673). Diagonal scaling is optional and user-supplied. An infeasible starting point is projected onto the box with a warning (line 516). | For equations with a solution in the box |
| **Ceres Solver** [[Ceres]](#ref-Ceres) (C++) | Bounds per parameter. It computes the LM or dogleg step ignoring the bounds and [runs a projected line search along it](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L103-L107), then applies its trust-region test. Its stopping test uses the [projected gradient](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L282-L302). | None. [Its source says](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) that the implementation "does not do anything illegal but is incorrect and not terribly effective". Issue [ceres-solver/ceres-solver#187](https://github.com/ceres-solver/ceres-solver/issues/187) is still open. |
| **lmfit** (C) | None. Its author recommends the change of variables, e.g. $`p' = 10\tanh(p)`$ for $`-10 < p' < 10`$ [[lmfit]](#ref-lmfit). | n/a |
| **lmfit-py** (Python) | On top of MINPACK, a change of variables with MINUIT's $`\sin`$/$`\arcsin`$ transform [[lmfit-py]](#ref-lmfit-py). | n/a |
| **LANCELOT B** [[GALAHAD]](#ref-GALAHAD) (Fortran) | A trust region with a generalized Cauchy point, the family of methods used here, for general objective functions [[CGT88a]](#ref-CGT88a) [[CGT00]](#ref-CGT00). | Yes. In a 2007 benchmark of bound-constrained solvers [[TGT07]](#ref-TGT07), it needed the fewest function and gradient evaluations. |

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
\text{prered} = \frac{2\bigl(m(0) - m(s)\bigr)}{\|f\|^2} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} .
```

For the LM step $`p`$, $`f^\top J p = -(\|Jp\|^2 + \lambda\|Dp\|^2)`$, which gives MINPACK's formula $`(\|Jp\|^2 + 2\lambda\|Dp\|^2)/\|f\|^2`$. For a shortened step $`\alpha p`$, the general formula gives

```math
\frac{\alpha(2-\alpha)\|Jp\|^2 + 2\alpha\lambda\|Dp\|^2}{\|f\|^2} .
```

cmpfit has already scaled the step by $`\alpha`$ ([L698](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L698)), so its `pnorm` is $`\alpha\|Dp\|`$ ([L723](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L723)), and its product with $`R`$ has norm $`\alpha\|Jp\|`$ ([L760-771](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L760-L771)). It then multiplies by $`\alpha`$ again ([L775-777](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L775-L777)), which computes

```math
\frac{\alpha^4\|Jp\|^2 + 2\alpha^3\lambda\|Dp\|^2}{\|f\|^2} .
```

That is too small by a factor between about $`\alpha^2`$ (when the $`\lambda`$ term dominates) and about $`\alpha^3/2`$ (when $`\lambda = 0`$). The ratio $`\rho`$ is then too large, so poor steps are accepted and the radius grows when it should shrink. Moreover:
- the identity for $`f^\top J p`$ no longer holds once components have been zeroed;
- after snapping, the step taken is not exactly $`\alpha p`$.

This was reported with a proposed fix in [acinostroza/cmpfit#1](https://github.com/acinostroza/cmpfit/issues/1).

### 3.2 Kanzow, Yamashita and Fukushima (used by levmar)

[[KYF04]](#ref-KYF04) solves nonlinear *equations* $`F(x) = 0`$ with $`x`$ in a convex set.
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
| C. [[KYF04]](#ref-KYF04), reimplemented | new line-search code | exact | yes | for zero-residual equations |
| D. Trust-region reflective, as SciPy's `trf` [[BCL99]](#ref-BCL99) | a new solver | exact | n/a | yes |

**B′** was chosen. It keeps MINPACK's iteration, its stopping tests and its results when no bound is active, reaches solutions on a bound exactly, and gets a convergence theory for a modest amount of code. A was not enough (section 2.3), B has no theory and a known error, C targets equations rather than fits, and D would be a new solver with a different behaviour on unbounded problems.

## 5. The method

### 5.1 One iteration

Each iteration of `lmder_bc`, `lmdif_bc` and `lmstr_bc` does the following, only when at least one bound is finite:

1. compute the gradient $`g`$, and **freeze** the variables on a bound that $`-g`$ pushes outward, and the fixed variables ($`\ell_j = u_j`$), by zeroing their columns of $`J`$ before the QR factorization ([5.2](#52-freezing));
2. compute the LM step $`p`$ with `lmpar`, as MINPACK does;
3. **shorten** it to stay in the box, and **snap** it onto the bounds ([5.3](#53-shortening-and-snapping)); call $`s`$ the result;
4. compute the **generalized Cauchy step** $`s_C`$, and keep $`s`$ only if it passes the **safeguard**; otherwise take $`s = s_C`$ ([5.5](#55-the-safeguard-the-generalized-cauchy-step));
5. evaluate $`f(x + s)`$, and compute $`\rho`$ with the **exact predicted reduction** of $`s`$ ([5.4](#54-the-exact-predicted-reduction));
6. accept the step if $`\rho \ge 10^{-4}`$, and update the **radius** ([5.6](#56-the-trust-region-radius)) and the **scaling** ([5.7](#57-the-scaling)).

The stopping tests are MINPACK's. `lmdif_bc` computes its Jacobian by forward differences that stay in the box ([5.8](#58-finite-differences-lmdif_bc)), and `lmstr_bc` freezes the columns of the triangular factor $`R`$ instead of those of $`J`$ ([5.9](#59-lmstr_bc)).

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

The step $`s`$ is the difference between the snapped point and $`x`$. It is **shortened** if $`\alpha < 1`$ or a component was zeroed (snapping alone does not count, since it moves a point by a rounding error). Because steps snap, a variable is on a bound exactly when $`x_j = \ell_j`$ or $`x_j = u_j`$, and the tests of [5.2](#52-freezing) use exact equality.

### 5.4 The exact predicted reduction

The predicted reduction is computed for the step actually taken, with the general formula of [section 3.1](#31-cmpfits-method):

```math
\text{prered} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} ,
\qquad
\|J s\| = \|R\,\Pi^\top s\| ,
```

where $`J\Pi = QR`$ is the QR factorization of the frozen Jacobian. This is exact because the frozen components of $`s`$ are zero, so the frozen Jacobian and the full one give the same $`Js`$. It costs $`O(n^2)`$ and no function evaluation.

The directional derivative used by MINPACK's shrink factor $`\tau`$ (`dirder`) is likewise replaced by $`g^\top s/\|f\|^2`$. MINPACK's own computation of `prered` and `dirder` is left in place; its results are overwritten when there are bounds.

### 5.5 The safeguard: the generalized Cauchy step

Let $`s(t) = P(x - t D^{-2} g) - x`$ be the scaled projected-gradient path: the steepest-descent direction, bent along the faces of the box [[CGT88a]](#ref-CGT88a). The **Cauchy step** $`s_C = s(t)`$ is taken at the first value of

```math
t = t_0\, 2^{-k}, \quad k = 0, 1, \dots, 59, \qquad t_0 = \frac{\Delta}{\|D^{-1} g\|} ,
```

such that $`g^\top s(t) < 0`$ and

```math
m(s(t)) - m(0) \le \mu_0\, g^\top s(t), \qquad \mu_0 = 0.1 .
```

This is the decrease condition (3.3) of [[Mor88]](#ref-Mor88). Starting at $`t_0`$ satisfies his length condition (3.4) at every trial: the unprojected step $`t D^{-2} g`$ has $`\|D\,t D^{-2} g\| = t\|D^{-1}g\| \le \Delta`$, and the projection only shortens each component. Each trial costs $`O(n^2)`$ (the model decrease of [5.4](#54-the-exact-predicted-reduction)) and no function evaluation. The frozen components of $`s(t)`$ are zero, since the projection puts a frozen variable back on its bound.

**The test.** The candidate step $`s`$ of [5.3](#53-shortening-and-snapping) is kept only if

```math
m(0) - m(s) \;>\; 0
\qquad\text{and}\qquad
m(0) - m(s) \;\ge\; \kappa\,\bigl(m(0) - m(s_C)\bigr), \quad \kappa = 0.1 ,
```

and every bound active at $`x + s_C`$ is also active at $`x + s`$. Otherwise, $`s_C`$ is taken, and the step counts as shortened. These are conditions (12) and (155) of [[CGT88a]](#ref-CGT88a), and AA.1b and AA.5 of [[CGT00]](#ref-CGT00). Near a non-degenerate solution, freezing selects the same variables as the Cauchy step, so the candidate step normally passes and the iteration is unchanged.

**No Cauchy point.** The decrease condition holds for every small enough $`t`$ if the projected path moves, so the search fails only if it does not (the gradient is zero on the variables that are not frozen) or by rounding, near convergence. After 60 values of $`t`$ (from $`t_0`$ down to about $`10^{-18}\,t_0`$), there is no Cauchy point: the candidate step is then kept if it decreases the model, and the active-bound test is skipped. If it does not decrease the model either, the step is zero, its predicted and actual reductions are 0, the radius drops to 0, and MINPACK's tests stop the solver (`ftol` and `xtol` together give `info` 3).

### 5.6 The trust-region radius

The ratio test is unchanged ($`\rho \ge 10^{-4}`$), and uses the exact predicted reduction. The radius update is:

- **Poor step** ($`\rho \le 1/4`$): MINPACK's rule $`\Delta^+ = \tau\min(\Delta, 10\|Ds\|)`$ is kept, with $`\|Ds\|`$ the length of the step taken. Since $`\tau \in [0.1, 0.5]`$, it is within the variant $`\Delta^+ \in [\sigma_1 \min(\|Ds\|, \Delta), \sigma_2\Delta]`$ allowed by [[Mor88]](#ref-Mor88) (p. 5) and [[BMT90]](#ref-BMT90) (p. 314).
- **Good step** ($`\rho \ge 3/4`$, or $`\lambda = 0`$ and $`\rho > 1/4`$):

```math
\Delta^+ =
\begin{cases}
\max(\Delta,\ 2\|Ds\|) & \text{if the step was shortened (scaled, with zeroed components, or the Cauchy step)},\\
2\|Ds\| & \text{otherwise (MINPACK's rule)}.
\end{cases}
```

The theory requires $`\Delta^+ \ge \Delta`$ after a good step ([[Mor88]](#ref-Mor88), p. 5; [[CGT88a]](#ref-CGT88a), (21)). On `lmpar`'s normal exit, $`\|Dp\| \ge 0.9\Delta`$ whenever $`\lambda > 0`$, so $`2\|Dp\|`$ is an expansion. A shortened step can be much shorter than $`\Delta`$, and then MINPACK's rule would *shrink* the radius after a good step; the maximum prevents that. The maximum is applied only to shortened steps: applied to every step, it stops the radius from ever shrinking after Gauss-Newton steps ($`\lambda = 0`$) near a solution, so the `xtol` test cannot end the iteration ([section 13](#13-tried-and-dropped)). Unshortened steps keep MINPACK's rule, so that inactive bounds do not change the iteration. With $`\lambda = 0`$, and with $`\lambda > 0`$ on `lmpar`'s other exits, MINPACK's rule can shrink the radius after a good step; this is a departure from the theory, discussed in [section 6.3](#63-checking-the-hypotheses).

- **First iteration:** MINPACK reduces the initial radius to the first step's length. The bounded version uses the length of the LM step *before* shortening. Otherwise, a start near a bound would make the radius tiny, and the `xtol` test ($`\Delta \le \text{xtol}\cdot\|Dx\|`$, [L480](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L480)) would stop the solver far from the solution.

### 5.7 The scaling

With `mode` 1, MINPACK's $`d_j`$ is the largest column norm seen so far, and never decreases. Bounded iterates can be exactly on a bound, where the Jacobian can be huge (e.g. $`d\sqrt{x}/dx`$ at $`x = 0`$), and one such norm would make $`x_j`$'s scale huge for the rest of the run, freezing it in practice. So:
- **$`d_j`$ is not updated while $`x_j`$ is on a bound;**
- **at the first iteration, $`d_j = 1`$ for a variable that starts on a bound**, as MINPACK does for a zero column (a variable frozen at the start already has a zero column). This value is provisional: once $`x_j`$ leaves the bound, MINPACK's update makes $`d_j`$ the column norm if that is larger. Replacing it by the column norm even when that is smaller is left for later ([section 14](#14-open-questions-and-future-work)).

On HATFLDB from the standard start, with the derivative of $`\sqrt{x}`$ capped at $`x = c`$ (`lmder1_bc`, double precision), the number of calls before and after the first rule. Calls are calls to the user function, counted in the callback: function and Jacobian evaluations, each counted once.

| $`c`$ | calls before | calls after |
|---|---|---|
| $`\sqrt{\varepsilon}`$ | 48 | 36 |
| $`\varepsilon`$ | 83 | 55 |
| $`10^{-30}`$ | 137 | 87 |
| $`\varepsilon^2`$ | wrong point (`info` 1) | 87 |

On the MGH problems with inactive or halfway bounds, no run changes between pass and fail; the evaluation totals change by $`-0.1\%`$ to $`+7\%`$, almost all on MGH 14 from $`100\,x_0`$, which is not stationary either way.

Without the second rule, a huge derivative on the face at the starting point still set a huge scale. On HATFLDB started from $`x_3 = 0`$, the calls before and after the second rule (double precision; same counting):

| $`c`$ | `lmder1_bc` calls before | `lmder1_bc` calls after | `lmstr1_bc` calls before | `lmstr1_bc` calls after |
|---|---|---|---|---|
| $`\sqrt{\varepsilon}`$ | 968 | 38 | 2411 | 92 |
| $`\varepsilon`$ | wrong point (`info` 1) | 58 | wrong point (`info` 1) | 142 |
| $`10^{-30}`$ | wrong point (`info` 2) | 102 | wrong point (`info` 2) | 252 |
| $`\varepsilon^2`$ | wrong point (`info` 2) | 106 | wrong point (`info` 2) | 262 |

`lmdif1_bc`, whose differences do not see the cap, goes from 151 to 92 calls. In `tlmbcc`, the only other run that changes is combustion, where every variable starts on its lower bound: 184 to 162 calls with `lmder1_bc`, 523 to 477 with `lmdif1_bc` and 520 to 462 with `lmstr1_bc`, with the same solution. From $`x_2 = 0`$, `lmstr1_bc` with $`c = \sqrt{\varepsilon}`$ or $`\varepsilon`$ reached the solution before (117 and 212 calls), and no longer does (`maxfev`, and `info` 1 at a wrong point after 167 calls); `lmder1_bc` and `lmdif1_bc` failed from there before and after. These runs end in the slow progress of [6.5](#65-known-limitations).

With `mode` 2, $`D`$ is the user's and is not changed. This is the remedy for Jacobians that are huge on a face: on HATFLDB with $`D = I`$, `lmder_bc` converged from the standard start and from $`x_3 = 0`$ with every cap tried (22 to 46 calls), and from $`x_2 = 0`$ except with the cap $`\varepsilon`$, where it stops at a wrong point. `lmstr_bc` from $`x_2 = 0`$ with the derivative capped at $`10^{-30}`$ or $`\varepsilon^2`$ still stops at a wrong point, because `rwupdt` applies unpivoted Givens rotations to columns of norm about $`10^{15}`$; `lmstr_bc` is the less robust choice for such problems.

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

the column is computed again, once, with the step $`\eta`$ (still towards the inside). The change is compared with the *largest* residual, not with $`|f_i|`$: a residual that is itself tiny, such as $`f_3 = x_3`$ in the helical valley, must not count as a change. Comparing with $`|f_i|`$, the first version stopped the helical valley with $`x_1 \le 0`$ at $`\|f\| = 25`$ instead of 2.488 (fixed in a60e60d).

`nfev` counts every evaluation, including the retries.

### 5.9 `lmstr_bc`

`lmstr` does not store $`J`$: it builds the triangular factor $`R`$ one Jacobian row at a time with `rwupdt`. If $`J = QR`$, zeroing column $`j`$ of $`J`$ only zeroes column $`j`$ of $`R`$, which stays triangular. So `lmstr_bc` builds $`R`$ exactly as `lmstr` does, computes the gradient as $`g = R^\top(Q^\top f)`$, zeroes the frozen columns of $`R`$, and lets `lmstr`'s existing rank-deficient path (`qrfac` with pivoting) handle the zero diagonal. The rest is the iteration of `lmder_bc`.

## 6. Convergence

There is no proof written for this exact method. It is built instead to meet the hypotheses of published theorems for trust-region methods with bounds, and this section goes through them one by one, including the points where it departs from them.

### 6.1 What is known for MINPACK

[[Mor78]](#ref-Mor78) (Theorem, p. 113) proves, for $`f`$ continuously differentiable and any scaling $`D`$:

```math
\liminf_{k\to\infty} \|(J_k D_k^{-1})^\top f_k\| = 0 .
```

This becomes $`\liminf \|J_k^\top f_k\| = 0`$ if $`J`$ is bounded, and a full limit if $`J`$ is uniformly continuous. The proof, announced as "presented elsewhere", relies on the radius rules of [section 2.2](#22-minpacks-levenberg-marquardt-iteration). In particular, it relies on $`2\|Dp\|`$ being an expansion, which shortened steps break.

### 6.2 The theory for bounds

The class of methods analysed by [[CGT88a]](#ref-CGT88a) (bounds, diagonal scaling: exactly this setting), by [[Mor88]](#ref-Mor88) and [[BMT90]](#ref-BMT90) (convex sets), by [[CGST93]](#ref-CGST93) (who also allow scaled norms and inexact gradients) and in [[CGT00]](#ref-CGT00) (chapter 12) requires, at every iteration:
- **(H1)** a step in the box, with $`\|Ds\| \le (1+\sigma)\Delta`$;
- **(H2)** a model decrease at least a fixed fraction of that of a generalized Cauchy step;
- **(H3)** the ratio test with the model decrease of the step actually taken;
- **(H4)** a radius that is not decreased after very successful steps, and is decreased by a bounded factor after unsuccessful ones;
- **(H5)** model Hessians that stay bounded, and a scaling bounded below and above.

Under these:
- **Global convergence.** Every limit point of the iterates is stationary ([[BMT90]](#ref-BMT90), Theorem 5.4; [[CGT00]](#ref-CGT00), p. 459). Under the assumptions of [[CGT88a]](#ref-CGT88a), Theorem 11, the stationarity measure $`\|P(x_k - D_k^{-2} g_k) - x_k\|`$ tends to 0.
- **Identification of the active bounds.** If, in addition, the step keeps the bounds active at the Cauchy point **(H6)**, the bounds active at a non-degenerate limit point are identified after finitely many iterations ([[CGT88a]](#ref-CGT88a), Theorem 14; [[CGT00]](#ref-CGT00), Theorem 12.3.8 and Corollary 12.3.9). A gap in the proof of [[CGT88a]](#ref-CGT88a) was reported in [[BMT90]](#ref-BMT90), p. 309, and since filled. [[BM88]](#ref-BM88) (Corollary 3.6) show why some rule such as H6 is needed: on a box, identification is equivalent to the projected gradient tending to zero, which global convergence alone does not give. [[BMT90]](#ref-BMT90), Theorem 7.2 proves identification under a model-accuracy assumption that the Gauss-Newton model meets only for zero residuals, so the other references are the right ones here.
- **Local behaviour.** After identification, every step stays on the face of the solution, and the iteration is MINPACK's LM iteration on the free variables: fast for zero or small residuals, linear for large ones.

### 6.3 Checking the hypotheses

**`lmpar`'s exits.** `lmpar` ([`src/lmpar.c`](../src/lmpar.c), lines 277-288) iterates on $`\lambda`$ and stops on the first of:
- $`\bigl|\|Dp\| - \Delta\bigr| \le 0.1\Delta`$, the normal exit, which gives $`0.9\Delta \le \|Dp\| \le 1.1\Delta`$;
- its lower bound on $`\lambda`$ is zero and $`\|Dp\| - \Delta`$ is negative and has not increased: then $`\|Dp\| < \Delta`$, smaller by an arbitrary factor. The lower bound is zero whenever $`R`$ is rank-deficient, which is every iteration with a frozen variable, so this exit is common with bounds;
- 10 iterations: then $`\|Dp\|`$ is not constrained;
- $`\|Dp\| = 0`$.

The bounds on $`\|Dp\|`$ used below hold only for the normal exit (and for $`\lambda = 0`$ before the iteration starts).

**H1, steps in the box.** On its normal exit, and with $`\lambda = 0`$, `lmpar` returns $`p`$ with $`\|Dp\| \le 1.1\Delta`$ ($`\sigma = 0.1`$). After 10 iterations, $`\|Dp\|`$ is not bounded, a departure from H1. Shortening and zeroing only reduce $`\|Ds\|`$, snapping moves a component by a rounding error, and $`\|Ds_C\| \le \Delta`$ at every trial ([5.5](#55-the-safeguard-the-generalized-cauchy-step)). All trial points are in the box by construction, and the tests check that the function is never called outside it.

**H2, sufficient decrease.** The safeguard enforces it with $`\kappa = 0.1`$, against a Cauchy step satisfying the decrease condition (3.3) of [[Mor88]](#ref-Mor88) with $`\mu_0 = 0.1`$ and the length condition (3.4). The model decrease is exact ([5.4](#54-the-exact-predicted-reduction)). Two departures:
- the backtracking starts at the trust-region boundary, $`t_0 = \Delta/\|D^{-1}g\|`$, instead of a fixed $`\gamma`$. Starting at the boundary is the usual form of the Cauchy step, but the constants in the proof of [[Mor88]](#ref-Mor88) (Theorem 4.2 and the bound used for global convergence) have not been checked for this choice;
- in floating point, the search stops after 60 values of $`t`$. Then there is no Cauchy point, and the candidate step is kept if it decreases the model. In exact arithmetic the search always ends ([[Mor88]](#ref-Mor88), Theorem 4.2), and in practice this only happens near convergence, when the decrease is at rounding level.

**H3, ratio test.** The predicted reduction is computed for the step actually taken, $`(-2g^\top s - \|Js\|^2)/\|f\|^2`$. This corrects cmpfit's formula ([section 3.1](#31-cmpfits-method)).

**H4, radius.** After a poor step, $`0.1\min(\Delta, \|Ds\|) \le \Delta^+ \le 0.5\,\Delta`$, within the rule allowed by [[Mor88]](#ref-Mor88) (p. 5) and [[BMT90]](#ref-BMT90) (p. 314). After a good step:
- when the step was shortened, $`\Delta^+ = \max(\Delta, 2\|Ds\|) \ge \Delta`$, as required;
- when it was not, MINPACK's $`\Delta^+ = 2\|Dp\|`$ is kept. If $`\lambda > 0`$ and `lmpar` took its normal exit, $`\|Dp\| \ge 0.9\Delta`$, so $`\Delta^+ \ge 1.8\Delta`$. **If $`\lambda = 0`$** (the Gauss-Newton step is inside the region), **or if `lmpar` took another exit** (above), $`2\|Dp\|`$ can be smaller than $`\Delta`$, and the radius shrinks after a good step. This is MINPACK's own behaviour, covered for the unbounded problem by [[Mor78]](#ref-Mor78), but it departs from H4. Applying the maximum to these steps too would stop the radius from ever shrinking near a solution, so that the `xtol` test could not end the iteration; on the Moré, Garbow and Hillstrom problems with inactive bounds this cost up to 5 times more evaluations, which is why the exception is kept.

**H5, bounded model and scaling.** The model Hessian is $`D^{-1}J^\top JD^{-1}`$ in the scaled variables.
- With `mode` 1, $`d_j \ge \|Je_j\|`$ for the free variables, so its norm is at most $`\|JD^{-1}\|_F^2 \le n`$, without assuming that $`J`$ is bounded ([[CGT88a]](#ref-CGT88a), AS.4).
- The scaling is bounded below, since $`d_j`$ starts positive and never decreases ([[CGT88a]](#ref-CGT88a), AS.3); not updating $`d_j`$ while $`x_j`$ is on a bound keeps that property.
- It is bounded above if $`J`$ is bounded on the level set ([[CGT88a]](#ref-CGT88a), AS.5; [[BMT90]](#ref-BMT90), pp. 316-317), for example if the level set is compact.
- With `mode` 2, $`D`$ is constant, and H5 holds if $`J`$ is bounded on the level set.

One caveat: for a variable on a bound that is not frozen, the column norm is not taken into account while it stays on the bound (including at the first iteration, where $`d_j = 1`$), so $`d_j \ge \|Je_j\|`$ can fail for that column during those iterations. The model Hessian is still bounded if $`J`$ is bounded on the level set.

**H6, keeping the Cauchy point's active bounds.** The safeguard enforces it, except when there is no Cauchy point (see H2).

**Finite differences.** The theorems assume exact gradients, or gradient errors of order $`\Delta`$ ([[CGST93]](#ref-CGST93), (2.13)). The forward differences of `lmdif_bc` have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so the results apply to `lmdif_bc` only approximately, as for the unbounded `lmdif`.

### 6.4 What this gives, and the gaps

For `lmder_bc` and `lmstr_bc`, under the usual assumptions ($`f`$ continuously differentiable, and $`J`$ bounded on the level set, which is bounded), and up to the departures (the start of the Cauchy search, the limit of 60 values of $`t`$, the unbounded step after 10 `lmpar` iterations, and the radius shrinking after a good unshortened step, with $`\lambda = 0`$ or on `lmpar`'s other exits):
- every limit point is stationary for the bounded problem;
- at a non-degenerate limit point, the active bounds are identified after finitely many iterations, and the iteration is then MINPACK's Levenberg-Marquardt iteration on the free variables, with its usual local behaviour.

What this does not give:
- **Whole-sequence convergence** needs more, for example isolated limit points ([[BMT90]](#ref-BMT90), Theorem 6.6).
- **Degenerate limit points** (a zero gradient component on an active bound) may not be identified [[BM88]](#ref-BM88); only stationarity is then guaranteed.
- **`lmdif_bc`** is covered only approximately (finite differences, above).
- **Where the solver stops.** Stationarity of the limit points says nothing about the point where MINPACK's `ftol` test (`info` 1) stops the iteration. With blocked steps ([6.5](#65-known-limitations)) or large residuals (Freudenstein-Roth), it can stop far from stationarity.
- **A written proof for this exact variant**, including the departures, does not exist. [[CKPRS13]](#ref-CKPRS13) give a short, self-contained proof of this kind, which can serve as a template.

### 6.5 Known limitations

**A variable a hair inside a bound.** When a variable is very close to a bound but neither on it (so not snapped) nor frozen, the LM step can point outward in that variable, and the rule of [5.3](#53-shortening-and-snapping) scales the *whole* step by a tiny $`\alpha`$. The safeguard then takes the Cauchy step every time. On HATFLDB, with $`x_2 = 0.8 - 3.6 \cdot 10^{-10}`$, $`\alpha \approx 10^{-8}`$, and the iteration zigzags (for example $`x_1`$ by $`\pm 8.8 \cdot 10^{-5}`$) with $`\rho = 1`$ and a radius that never binds ($`\Delta \approx 1160`$), the sum of squares dropping by about $`3.5 \cdot 10^{-9}`$ per iteration, until `maxfev`, or a false `info` 1 at a point that is not stationary. This was seen on HATFLDB from starting points other than the standard one. From $`x_2 = 0`$, with the derivative capped at $`\sqrt{\varepsilon}`$, the three solvers reach `maxfev` far from the solution (`lmder1_bc` 999 calls, `lmdif1_bc` 1001, `lmstr1_bc` 2496); `tlmbcc` prints these runs, without gating them, as a baseline for a fix. From $`x_3 = 0`$ and from $`x_3 = x_4 = 0`$, the first-iteration scaling of [5.7](#57-the-scaling) removed most of it (from $`x_3 = x_4 = 0`$, `lmder1_bc` 542 calls before and 67 after, `lmstr1_bc` 1676 and 103), but from $`x_3 = x_4 = 0`$ with larger caps, `lmder1_bc` (and `lmstr1_bc` with the cap $`\varepsilon^2`$) still stops at a wrong point.

The cause is the rule of scaling the whole step by $`\alpha`$, inherited from cmpfit. The Cauchy safeguard keeps the convergence theory of [section 6.2](#62-the-theory-for-bounds), but it does not bound the rate: progress can be arbitrarily slow. Possible fixes are in [section 14](#14-open-questions-and-future-work).

**The scaling at the start**, and **`lmstr_bc` with Jacobians that are huge on a face**: see [5.7](#57-the-scaling).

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

Here `real` stands for the precision's type, and the actual declarations use the header's macros (`__cminpack_decl_fcnder_mn__`, `__cminpack_real__`). The man page is `docs/lmder_bc.3` ([HTML](lmder_bc.html)).

**Arguments.**
- **Order:** the bounds come right after `x`, which they constrain. The rest is exactly `lmder`, `lmdif` or `lmstr`, plus the work array `wab` at the end of the long forms, so existing calls convert mechanically and the existing work arrays keep their meanings.
- **`lb`, `ub`:** arrays of $`n`$ bounds, or `NULL` for no bound on that side. An element may be `-HUGE_VAL` or `HUGE_VAL` (or `-INFINITY`, `INFINITY`) for no bound on one variable, and $`\ell_j = u_j`$ keeps $`x_j`$ fixed.
- **`x`:** on input, a starting point in the box; on output, the final estimate, in the box. A variable is on a bound exactly when $`x_j = \ell_j`$ or $`x_j = u_j`$.
- **`wab`:** a work array of length $`3n`$: the gradient (which must survive `lmpar`), the Cauchy point and the Cauchy step. It may be `NULL` if no bound is finite.
- **`lwa`:** at least $`8n + m`$ for `lmder1_bc` and `lmstr1_bc`, and $`mn + 8n + m`$ for `lmdif1_bc` (the unbounded short forms need $`5n + m`$ and $`mn + 5n + m`$).

**Return value.** The value `info` of the unbounded function, with the same meanings (the short forms map 8 to 4, as `lmder1` does). It is also 0, without any call to the function and with `nfev` (and `njev`) set to 0, if:
- some $`x_j`$ is not in $`[\ell_j, u_j]`$, which also rejects $`\ell_j > u_j`$ and NaN bounds (and a NaN in $`x`$, when a bound array is given);
- `wab` is `NULL` and some bound is finite.

The other cases where `info` is 0 are those of the unbounded functions: $`n \le 0`$, $`m < n`$, a negative tolerance, and so on, and, for the short forms, `lwa` too small.

**The Jacobian on the faces of the box.** The function is never evaluated outside the box, but the iterates can be exactly on a bound, so the Jacobian must be finite there, and moderate. For $`\sqrt{x_j}`$ with $`\ell_j = 0`$, return a large finite derivative at 0. With `mode` 1, the scaling of $`x_j`$ does not grow while $`x_j`$ is on a bound, and is 1 at the first iteration if $`x_j`$ starts on a bound ([5.7](#57-the-scaling)), but a Jacobian that is very large near a face can still slow the solver; then use `mode` 2 (which worked on HATFLDB, [5.7](#57-the-scaling)), or move the bound off the singularity. NaN or infinite values are not detected (issue #215, [section 14](#14-open-questions-and-future-work)).

**Covariance.** `covar` and `covar1` work on the returned `fjac` and `ipvt`.
- A frozen (or fixed) variable has a zero column, which `covar` treats as singular ([`src/covar.c` L79-85](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar.c#L79-L85)), so its variance is reported as 0. A zero variance is not an uncertainty estimate.
- `covar1` then divides the residual sum of squares by $`m`$ minus the number of free variables ([`src/covar1.c` L151-160](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar1.c#L151-L160)).

**Unchanged results without bounds.** When no bound is finite (both arrays `NULL`, or only infinite elements), the `_bc` functions call the iteration of `lmdif`, `lmder` or `lmstr` without bounds, and their results, including `nfev` and `njev`, are bit-identical (the tests check this). `lmdif`, `lmder` and `lmstr` themselves run the same operations as before the bounded code was added, and share their iteration with it. With clang, and with gcc and `-ffp-contract=off`, the outputs of all 110 existing tests are byte-identical to those of the code before the change. With gcc's default multiply-add contraction (measured on arm64), 6 of 110 differ (`lmddrvc`, `lmfdrvc`, `slmddrvc`, `slmfdrvc` and the two cross-check outputs), in the last digits and a few iteration counts of the hardest driver problems: the added code changes how gcc contracts the shared multiply-adds in `lmcore`. Other compiler differences already cause such changes, and the cross-check tolerates them.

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
std::vector<real> y = ...;   // measurements
auto residual = [&](int m, int n, const real *x, real *fvec, int) {
    for (int i = 0; i < m; ++i) fvec[i] = model(x, i) - y[i];
    return 0;
};
real lb[3] = { 0., 0.1, 0.5 }, ub[3] = { 2., 1.5, 2.3 };
int info = cminpack::lmdif1_bc(residual, m, 3, x, lb, ub, fvec, tol,
                               iwa, wa, lwa);
```

The C++ API mirrors the C one, with raw pointers. The C++ Core Guidelines would prefer spans (I.13, F.24), but the header is meant to mirror the C API in every precision, header-only and in C++11, and a container-based layer would be a new API.

## 9. Where the code is

- **`lmcore`** ([`src/lmder.c`](../src/lmder.c)) is the iteration shared by `lmder`, `lmdif`, `lmder_bc` and `lmdif_bc`. It calls the user's function and Jacobian through two callbacks, and takes the bounds and `wab` as its last arguments, all `NULL` for the unbounded functions. The bounded code is in blocks behind `if (bounded)`: the gradient and the freezing before `qrfac`, the scaling rule, the call to `lmbc_step` after `lmpar`, the replacement of `prered` and `dirder`, and the radius rule. `lmder_bc` is at the end of the file.
- **`lmstrcore`** ([`src/lmstr.c`](../src/lmstr.c)) is the iteration of `lmstr` and `lmstr_bc`, with the same blocks ([5.9](#59-lmstr_bc)).
- **[`src/lmbc.c`](../src/lmbc.c)** holds the bounded steps shared by `lmcore` and `lmstrcore`, declared in `src/cminpackP.h`: `lmbc_check` (the input check), `lmbc_frozen` (the freezing test), and `lmbc_step` (shortening, snapping, the exact model decrease, the Cauchy step and the safeguard). The CUDA port includes it through `cuda/lmbc.cu`.
- **`lmdif_bc`** ([`src/lmdif.c`](../src/lmdif.c)) passes `lmcore` a Jacobian callback, `lmdif_bc_jac`, which is `fdjac2` with the rules of [5.8](#58-finite-differences-lmdif_bc). The public `fdjac2` is unchanged.
- **The wrappers:** each `_bc` function checks its input with `lmbc_check`, and calls the iteration with the bounds, or with `NULL` bounds if none is finite. The short forms are in `src/lmder1.c`, `src/lmdif1.c` and `src/lmstr1.c`, the C++ wrappers in `include/cminpackcpp.hpp`.
- **BLAS and LAPACK builds** need no change: the bounded code is in the main loop, outside `qrfac`, `lmpar` and `enorm`.

**No f2c versions.** cminpack keeps two implementations of each routine in sync, the pure C one and the f2c conversion of the FORTRAN code. FORTRAN MINPACK has no bounded routines, so there is nothing to convert, and the `_bc` functions exist only in the pure C API. This is a deliberate exception to the rule.

## 10. Tests

### 10.1 `tlmbcc`

`examples/tlmbcc.c` is a self-checking test, run in every precision (`stlmbcc`, `tlmbcc`, `ldtlmbcc`) by CTest and by the Makefile's `ctest` target. It prints one line per run and fails if any check fails. It has four parts.

**Part 1: API tests.**
- **No finite bound:** on Rosenbrock and HATFLDC, with `NULL` bounds and with infinite bounds, `lmder1_bc`, `lmdif1_bc`, `lmstr1_bc`, `lmder_bc`, `lmdif_bc` and `lmstr_bc` give bit-identical `x`, `fvec` and `info` (and `nfev`, `njev` for the long forms) to the unbounded functions.
- **Invalid input:** $`\ell_j > u_j`$, NaN in `lb`, `ub` or `x`, $`x`$ outside the box (also with one bound array `NULL`), and, for the long forms, a `NULL` `wab` with a finite bound: `info` is 0 and the function is not called. One-sided bounds (one array `NULL`) work.
- **Fixed variable:** `lmdif_bc` on HATFLDC with $`x_3`$ fixed keeps $`x_3 = 1`$, converges, and `nfev` equals the number of calls.

**Part 2: bound-constrained problems.** Each problem runs with `lmder1_bc` (analytic Jacobian), `lmdif1_bc` (finite differences) and `lmstr1_bc` (analytic Jacobian, one row at a time); HATFLDB also runs with the long forms and `mode` 2 ($`D = I`$). A run passes if:
- `info` is between 1 and 4;
- $`x`$ is in the box, exactly;
- $`x`$ is stationary: $`\|P(x - g) - x\|_\infty \le \varepsilon^{1/4}\,(1 + \|g\|_\infty)`$. The `ftol` test, with a tolerance of about $`\sqrt{\varepsilon}`$, stops nonzero-residual problems with a gradient of order $`\varepsilon^{1/4}`$, hence that tolerance;
- $`x`$ matches the published solution, where there is one: $`|x_j - x^*_j| \le 10\sqrt{\varepsilon}\,(1 + |x^*_j|)`$, or $`10^{-5}`$ for HATFLDB and $`10^{-4}`$ for combustion, whose solutions are published to 6 and 4 digits;
- the function is never called with an $`x`$ outside the box (the callback records it);
- for `lmstr1_bc`, $`\|f\|`$ is within a relative $`10^{-6}`$ of the $`\|f\|`$ reached by `lmder1_bc` on the same problem.

The analytic Jacobians are also checked against central differences, to catch errors in the test itself. Most problems come from levmar's demo program [[levmar]](#ref-levmar) (`lmdemo.c`, given as file and line, since levmar is distributed as a tarball) or from SciPy's tests [[SciPy-tests]](#ref-SciPy-tests), so the same cases can be run with those solvers.

| # | Problem and source | $`n`$, $`m`$ | Bounds | Start | Solution |
|---|---|---|---|---|---|
| 1 | **HS1**: Rosenbrock with one bound ([[HS81]](#ref-HS81) problem 1; `lmdemo.c` lines 377 and 1029) | 2, 2 | $`x_2 \ge -1.5`$ | $`(-2, 1)`$ | $`(1, 1)`$, bound inactive |
| 2 | **Rosenbrock** with the bounds of SciPy's [`test_rosenbrock_bounds`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L506-L528), five runs | 2, 2 | $`x_2 \ge 1.5`$; $`x_1 \le 1`$ and $`x_2 \ge 1.5`$; $`[1, 3] \times [1.5, 3]`$; $`[-50, 0.5] \times [0, 100]`$ | $`(2, 2)`$ and $`(-2, 2)`$; $`(0, 2)`$; $`(2, 2)`$; $`(-1.2, 1)`$ | $`(1, 1.5)`$ and $`(0.5, 0.25)`$ checked |
| 3 | **Modified HS21** ([[HS81]](#ref-HS81) problem 21, without its linear constraint, which is inactive; `lmdemo.c` lines 400 and 1045) | 2, 2 | $`2 \le x_1 \le 50`$, $`-50 \le x_2 \le 50`$ | $`(3, -1)`$ | $`(2, 0)`$, on a bound |
| 4 | **HATFLDB** ([[GOT15]](#ref-GOT15); `lmdemo.c` lines 424 and 1061): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$; also with a derivative of $`1/(2\varepsilon)`$ at 0 | 4, 4 | $`x \ge 0`$, $`x_2 \le 0.8`$ | $`x_i = 0.1`$; also with $`x_3 = 0`$, and with $`x_2 = 0`$ (printed only) | $`(0.947214, 0.8, 0.64, 0.4096)`$ |
| 5 | **HATFLDC** ([[GOT15]](#ref-GOT15); `lmdemo.c` lines 463 and 1079) | 4, 4 | $`0 \le x \le 10`$ | $`x_i = 0.9`$ | $`(1, 1, 1, 1)`$, interior |
| 6 | **Equilibrium combustion** ([[FP99]](#ref-FP99) problem 14.1.2; `lmdemo.c` lines 672 and 1096; [[KYF04]](#ref-KYF04), Table 1) | 5, 5 | $`10^{-4} \le x \le 100`$ | every $`x_i`$ on its lower bound | $`(0.0034, 31.3265, 0.0684, 0.8595, 0.0370)`$, zero residual |
| 7 | **Bounded Broyden tridiagonal** ([[MGH81]](#ref-MGH81) problem 30, as in `vecfcn.c`; bounds as in SciPy's [`BroydenTridiagonal`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L93-L107)) | 100, 100 | $`\ell`$ from $`-2`$ to $`-1.5`$, $`u`$ from $`-0.8`$ to $`0`$, perturbed with a fixed seed | $`x_i = -1`$, perturbed, strictly feasible | many active bounds |
| 8 | **Degenerate bound**: Rosenbrock | 2, 2 | $`x_1 \le 1`$ | $`(-1.2, 1)`$ | $`(1, 1)`$, on the bound with $`g_1 = 0`$ |
| 9 | **A bound right next to the start**: Rosenbrock | 2, 2 | $`x_1 \le -1.2 + 100\,\varepsilon \cdot 1.2`$ | $`(-1.2, 1)`$ | on the bound |
| 10 | **A narrow box and a fixed variable** (HATFLDC) | 4, 4 | problem 5, with $`x_1 \in [1 - \sqrt{\varepsilon}/10,\ 1 + \sqrt{\varepsilon}/10]`$ and $`x_3 = 1`$ fixed | $`x_i = 0.9`$, except $`x_1 = \ell_1`$ and $`x_3 = 1`$ | $`(1, 1, 1, 1)`$ |
| 11 | **Linear function, full rank** (MGH 1 in `ssqfcn.c`, from [[MGH81]](#ref-MGH81)), three runs | 5, 10 | $`x_1 \ge c`$, $`c \in \{0, 2\sqrt{\varepsilon}, -2\sqrt{\varepsilon}\}`$ | $`x_i = 1`$ | $`(c, -1, \dots, -1)`$ |

What each problem stresses:

1. The curved valley: steps may hit the bound and be shortened, but the solver must leave it, since it is inactive at the solution.
2. Solutions on a bound with a nonzero residual, approached from either side of the valley.
3. Linear residuals, so the model is exact and few iterations should be needed.
4. The $`\sqrt{x_i}`$ terms are undefined (NaN) below 0 and have an infinite derivative at 0. So no trial point or difference step may leave the box, and $`J`$ is unbounded near the lower bounds. The solution is on the bound $`x_2 \le 0.8`$. The analytic Jacobian uses the derivative at $`\sqrt{\varepsilon}`$ below $`\sqrt{\varepsilon}`$ (the forward difference at 0 is of the same order), and the second variant, with a derivative of $`1/(2\varepsilon)`$ on the face, tests the scaling rules of [5.7](#57-the-scaling) (the start $`x_3 = 0`$ tests the first iteration). In the long double builds, the second variant from $`x_3 = 0`$ with `mode` 1 is only reported: with a quad-precision long double (aarch64 Linux), its derivative on the face is about $`2.6 \cdot 10^{33}`$, and `lmder1_bc` and `lmstr1_bc` stop at a wrong point (`info` 3); this was not analysed further. `lmdif1_bc` does not call the Jacobian, so it runs only the first variant. The runs from $`x_2 = 0`$ hit the known limitation of [6.5](#65-known-limitations): they are printed, and only the guarantees of part 4 are checked.
5. Inactive bounds, again with $`\sqrt{x_i}`$: the result must match the unbounded solution.
6. Starting in a corner, with every variable on a bound at the first iteration, and variables over four orders of magnitude, which tests the scaling. [[KYF04]](#ref-KYF04) report 10 iterations and 11 evaluations.
7. Many bounds becoming active together. cmpfit's shortening adds at most one active bound per step; the Cauchy step can add many. (SciPy's `BroydenTridiagonal` uses a different coefficient in the same family; this test uses the MGH function of `vecfcn.c`.)
8. Strict complementarity fails, so identification is not guaranteed; stationarity and the solution are checked.
9. The first step is cut to about $`100\,\varepsilon`$, in a variable not yet frozen, and the bound is closer than the difference step. This tests the radius rule of the first iteration (no early `info` 2 stop) and the safeguard.
10. A box narrower than the finite-difference step, and a fixed variable.
11. The first step lands on the bound and leaves the other variables within rounding of $`c`$: a regression test for the difference retry of [5.8](#58-finite-differences-lmdif_bc).

**Part 3: the difference retry.** `lmdif_bc` on the linear function with $`x_1 \ge 0`$ must reach the solution to $`10\sqrt{\varepsilon}`$, with `nfev` equal to the number of calls. `lmdif1_bc` on the helical valley (MGH 5, written in the test's precision, since `ssqfcn.c` computes in double in the long double builds) with $`x_1 \le 0`$, from $`(-1, 0, 0)`$, must reach the $`\|f\|`$ of `lmder1_bc` within a relative $`10\sqrt{\varepsilon}`$: this is the case where $`f_3 = x_3`$ is itself tiny ([5.8](#58-finite-differences-lmdif_bc)).

**Part 4: the MGH problems with a bound.** Every problem of cminpack's `examples/testdata/ssq.data` ([[MGH81]](#ref-MGH81), in the spirit of [[CGT88b]](#ref-CGT88b)), from its standard starting point, gets a bound on $`x_1`$ halfway between the start and the unbounded solution found by `lmder1` (the 3 problems where $`x_1`$ does not move, MGH 3 with $`m = 10`$ and $`m = 50`$ and MGH 11 with $`n = 12`$, are skipped, with a line saying so), and runs with the three solvers: 24 problems, 72 runs. These are hard problems with an active bound: bad scaling (Powell and Brown badly scaled, Meyer), flat valleys (Box 3D, Biggs), and large residuals (Freudenstein-Roth). The guarantees are checked in every precision: no call outside the box, $`x`$ in the box, and a positive `info`. Stationarity is printed: 67 of the 72 runs are stationary to $`10^{-3}`$ in double precision, and 53 of 69 in single precision, where the `ftol` test stops large-residual problems such as Freudenstein-Roth earlier. In double precision, stationarity $`\le 10^{-3}`$ is also checked, except for the 5 other runs, listed in the test with their reasons: MGH 2 (linear function, rank 1, with $`m = 10`$ and $`m = 50`$) with `lmdif1_bc`, where the stationarity measure of the forward-difference result is ill-conditioned, and MGH 17 (Osborne 1, 3 runs), which has no minimizer in the box. The helical valley is stationary since a60e60d.

**Long double.** `examples/ssqfcn.c` computes in double even in the long double builds (it does not include `minpackP.h`). With a quad-precision long double (aarch64 Linux), the difference step of `lmdif1_bc` is below double rounding and its Jacobian is noise, so the part 4 results of `lmdif1_bc` are not meaningful there: they are only reported (stationarity is not checked in long double). Making `ssqfcn.c` precision-correct changes the outputs of the long double drivers, and is left for later.

**Single precision.** The tolerances are relative to $`\varepsilon`$ (solution to $`10\sqrt{\varepsilon}`$, stationarity to $`\varepsilon^{1/4}`$, the bounds of problems 9 to 11), so they mean the same in every precision. The runs of part 2 use a `tol` of $`10^{-6}`$ instead of $`\sqrt{\varepsilon} \approx 3.5 \cdot 10^{-4}`$, which stops HATFLDB, moving slowly along its bound $`x_2 \le 0.8`$, far from the solution. The same runs are made in every precision.

### 10.2 `tcppwrap`

`examples/tcppwrap.cpp` calls the six C++ wrappers with capturing lambdas on a quadratic fit, with bounds that hold at the solution ($`-3 \le c_1 \le 0`$) and one fixed coefficient ($`c_2 = 2`$), and checks `info` and the solution.

## 11. A one-time comparison with other solvers

This comparison was run once, during the review of #216; it is not part of the tests.

**Setup.** Ubuntu 24.04 x86_64, gcc 13.3 with `-O3`, double precision.
- cminpack at b188b7b, with MINPACK's defaults.
- cmpfit 1.5 at [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c), default configuration, with its `fixed` flag for $`\ell_j = u_j`$.
- levmar 2.6, `dlevmar_bc_der` and `dlevmar_bc_dif`, with at most 1000 iterations.
- SciPy 1.16.1 `least_squares`, `trf` and `dogbox`, with the analytic Jacobian and with `2-point` differences.

**Problems.** The 15 problems of `tlmbcc` part 2, and the 24 MGH problems of part 4. Two have no minimizer in the box (Bard with $`x_1`$ bounded at the midpoint from below, and Osborne 1), which leaves 37.

**Success** means: $`x`$ in the box, $`\|f\|`$ within a relative $`10^{-6}`$ of the best $`\|f\|`$ any solver reached, and stationarity at most $`10^{-3}`$. **Cost** is a number of function evaluations: $`n_f + n\,n_J`$ for analytic Jacobians ($`n_f`$ function and $`n_J`$ Jacobian evaluations, a Jacobian counting as $`n`$ evaluations), and $`n_f`$, all function calls, for finite differences. This differs from the call counts of [5.7](#57-the-scaling) and of `tlmbcc`, where a Jacobian evaluation counts once.

In the table, "solved" and "stationarity" are numbers of problems (of 37), "runs calling outside the box" is a number of runs (with the number of such calls in parentheses), and the last column is the cost summed over the 17 problems that every solver solves.

| Solver | Solved (problems, of 37) | Stationarity $`\le 10^{-6}`$ (problems) | Runs calling outside the box (calls) | Cost on the 17 problems all solve (evaluations) |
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

**Performance profiles.** $`\rho(\tau)`$ is the fraction of the 37 problems that a solver solves at a cost at most $`\tau`$ times the cost of the cheapest solver on that problem [[DM02]](#ref-DM02), as in [[TGT07]](#ref-TGT07); it is dimensionless, and higher is better. $`\rho(1)`$ is the fraction of problems on which the solver is the cheapest (ties count for each), $`\rho(\tau)`$ for larger $`\tau`$ the fraction it solves within a factor $`\tau`$ of the cheapest, and the value at the largest $`\tau`$ approaches the fraction of problems it solves at all.

The profiles for the solvers with an analytic Jacobian ($`\rho(\tau)`$, fraction of the 37 problems, higher is better):

| Analytic Jacobian | $`\tau = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | 0.30 | **0.86** | **0.92** | **0.97** | **0.97** |
| `lmstr_bc` | 0.35 | **0.86** | **0.92** | **0.97** | **0.97** |
| cmpfit | 0.03 | 0.76 | **0.92** | 0.95 | 0.95 |
| levmar | 0.08 | 0.14 | 0.27 | 0.27 | 0.27 |
| SciPy `trf` | 0.16 | 0.57 | 0.84 | 0.86 | 0.95 |
| SciPy `dogbox` | **0.43** | 0.81 | 0.89 | 0.92 | 0.92 |

The same profiles for the finite-difference solvers ($`\rho(\tau)`$, fraction of the 37 problems, higher is better):

| Finite differences | $`\tau = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` (before a60e60d) | 0.38 | 0.76 | 0.84 | 0.86 | 0.86 |
| cmpfit | 0.14 | 0.68 | 0.78 | 0.78 | 0.78 |
| levmar | 0.03 | 0.11 | 0.16 | 0.19 | 0.19 |
| SciPy `trf` | 0.19 | 0.68 | 0.86 | 0.86 | **0.95** |
| SciPy `dogbox` | **0.41** | **0.84** | **0.89** | **0.92** | 0.92 |

**The `lmdif_bc` numbers predate a60e60d**, which fixed its difference retry ([5.8](#58-finite-differences-lmdif_bc)). Before, on the helical valley with $`x_1 \le 0`$, it stopped at $`\|f\| = 25`$ instead of 2.488, because the retry compared each change with that residual's own size, and $`f_3 = x_3`$ was itself tiny. With the fix, the helical valley and the bounded Watson problems with $`n = 6`$ and $`n = 9`$ reach the best $`\|f\|`$, which gives 35 solved problems. No other run changes, except combustion: 523 calls instead of 534, with the same solution. The other `lmdif_bc` figures were not measured again. The comparison also predates the first-iteration scaling of [5.7](#57-the-scaling); among its problems, that changes only combustion, where every variable starts on a bound (fewer calls, the same solution), which was not measured again here.

**Notable cases.**
- **Where cminpack is worse:**
  - SciPy `dogbox` is the cheapest solver more often, and cheapest in total; for example, combustion takes it 170 calls instead of 520, and Meyer 24 instead of 133.
  - cmpfit is cheaper on HATFLDB (45 calls instead of 87).
  - On Brown almost-linear with $`n = 40`$ and a bound, `lmder_bc`, `lmstr_bc` and cmpfit (analytic) stop near $`\|f\| = 1`$, in a different basin, while `lmdif_bc` and SciPy reach 0.2529.
  - cmpfit meets stationarity $`\le 10^{-6}`$ more often, because its default `ftol` is tighter ($`10^{-10}`$, instead of $`1.5 \cdot 10^{-8}`$).
- **A bound $`100\,\varepsilon`$ from the start** (problem 9): cmpfit and SciPy `dogbox` stay at the start; cminpack and `trf` converge.
- **The linear function with $`x_1 \ge 0`$** (problem 11): cmpfit with differences stops at the wrong point that `tlmbcc` part 3 tests.
- **Calls outside the box:** cminpack, SciPy, levmar's `bc_der` and cmpfit with an analytic Jacobian never call the function outside the box; cmpfit with differences does in 1 run (5 calls), and levmar's `bc_dif` in 15 runs (11456 calls).

**Cost of inactive bounds.** On the MGH problems of `ssq.data` from three starting points each (84 runs, double precision), with bounds $`10(1 + |x_j|)`$ outside both the start and the unbounded solution, `lmder_bc` used 5772 evaluations (`lmder`: 5410) and `lmdif_bc` 21772 (`lmdif`: 24850), measured during #211. Such bounds can still be hit on the way (Rosenbrock from $`100\,x_0`$ hits one on its first step); 80 of the 168 runs of the two solvers matched the unbounded run exactly.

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
9. **cmpfit's predicted-reduction error** was reported with a proposed fix in [acinostroza/cmpfit#1](https://github.com/acinostroza/cmpfit/issues/1).

## 13. Tried and dropped

- **Starting the Cauchy search at the model minimizer along $`-D^{-2}g`$**, i.e. at $`\min(t_0, t^*)`$ instead of $`t_0`$, where $`t^*`$ minimizes the model along the unprojected direction. It made the runs where a bound is hit on the way slower. During #211, with inactive bounds, `lmder_bc` went from 5772 to 7004 evaluations, with 3 more failures: Watson with $`n = 12`$ from 356 to 1300 evaluations (`maxfev`), Osborne 1 from 344 to 600 (`maxfev`), and Rosenbrock from $`100\,x_0`$ from 9 to 84. It helped only modestly with active bounds (bounds on $`x_1`$ to $`x_3`$: 7323 to 6782 for `lmder_bc`, but 35717 to 37702 for `lmdif_bc`). Measured again during #216, it cost 40% more evaluations with inactive bounds (4928 to 6884 for `lmder_bc`). In these runs most LM steps are shortened a lot and lose to a better Cauchy point, so the iteration becomes projected steepest descent; this points to the scaling, not to the Cauchy rule.
- **Excluding the frozen components from $`\|D^{-1}g\|`$ in $`t_0`$**: no measurable effect.
- **The rule $`\Delta^+ = \max(\Delta, 2\|Ds\|)`$ after every good step**, not only shortened ones: the radius then never shrinks after Gauss-Newton steps near a solution, so the `xtol` test cannot end the iteration. On the MGH problems with inactive bounds this cost up to 5 times more evaluations; on the helical valley with inactive bounds, `lmdif_bc` took 187, 212 and 190 evaluations from the three starting points, against 35, 56 and 39 with the rule restricted to shortened steps (`lmdif`: 35, 65 and 67).
- **Retrying a difference column only when it is exactly zero**: this cured the linear function with $`x_1 \ge 0`$, but not with $`x_1 \ge \pm 2.98 \cdot 10^{-8}`$, where the column is 1 or 2 ulps of noise and the solver stopped at $`\|f\| = 3.162`$ instead of 2.449. Comparing each change with its own residual's size then failed on the helical valley ([section 11](#11-a-one-time-comparison-with-other-solvers)), hence the rule of [5.8](#58-finite-differences-lmdif_bc).

## 14. Open questions and future work

- **NaN and infinite values** (issue #215). The solvers do not detect a NaN or infinite function or Jacobian value: they keep iterating on NaN, and return after `maxfev` evaluations or with an `info` that looks like convergence. With bounds, this is more likely, since an iterate can be exactly on a bound where a derivative such as $`d\sqrt{x}/dx`$ is infinite. Detecting it needs a new `info` value, an API decision that concerns the unbounded solvers too.
- **Blocked steps** ([6.5](#65-known-limitations)): when $`\alpha`$ is limited by a variable close to its bound, put that variable on the bound, drop its component and recompute $`\alpha`$; or project $`x + p`$ onto the box instead of scaling the step.
- **The exact first minimizer of the model along the projected path** for the Cauchy point, instead of backtracking. It is cheap for bounds ([[CGT00]](#ref-CGT00), section 17.3), and is what LANCELOT does.
- **Scaling refinements:** a stateful scaling, which replaces the provisional $`d_j = 1`$ of [5.7](#57-the-scaling) by the column norm when $`x_j`$ leaves its bound (also for the variables frozen at the first iteration), and more generally ignoring the columns of variables on a bound when computing the scaling. The dropped Cauchy-start experiment ([section 13](#13-tried-and-dropped)) points in that direction.
- **A written convergence proof** for this exact variant, covering the departures of [section 6.4](#64-what-this-gives-and-the-gaps), including the constants of [[Mor88]](#ref-Mor88) for the boundary start of the Cauchy search.
- **Where cminpack is slower** than SciPy's `dogbox` ([section 11](#11-a-one-time-comparison-with-other-solvers)), for example on combustion and Meyer.

## 15. References

### Methods and software

- <a id="ref-BCL99"></a>**[BCL99]** M. A. Branch, T. F. Coleman, Y. Li, "A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems", SIAM J. Sci. Comput. 21(1), 1-23, 1999 (SciPy's `trf`). https://doi.org/10.1137/S1064827595289108
- <a id="ref-Ceres"></a>**[Ceres]** Ceres Solver, http://ceres-solver.org/. Bounds handling in [`internal/ceres/trust_region_minimizer.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) (commit `5858496`), and issue https://github.com/ceres-solver/ceres-solver/issues/187.
- <a id="ref-cmpfit"></a>**[cmpfit]** C. B. Markwardt, cmpfit (MPFIT in C), https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html. The code was read in `mpfit.c` of the mirror https://github.com/acinostroza/cmpfit at commit [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c).
- <a id="ref-GALAHAD"></a>**[GALAHAD]** GALAHAD, including LANCELOT B: https://www.galahad.rl.ac.uk/
- <a id="ref-KYF04"></a>**[KYF04]** C. Kanzow, N. Yamashita, M. Fukushima, "Levenberg-Marquardt methods with strong local convergence properties for solving nonlinear equations with convex constraints", J. Comput. Appl. Math. 172, 375-397, 2004. https://doi.org/10.1016/j.cam.2004.02.013. It was published again by mistake in volume 173; the erratum (vol. 177, p. 241, 2005, https://doi.org/10.1016/j.cam.2004.12.022) says to cite volume 172.
- <a id="ref-levmar"></a>**[levmar]** M. I. A. Lourakis, levmar 2.6, https://users.ics.forth.gr/~lourakis/levmar/ (tarball [`levmar-2.6.tgz`](https://users.ics.forth.gr/~lourakis/levmar/levmar-2.6.tgz)). The bounded solver is in `lmbc_core.c`, and the test problems are in `lmdemo.c`.
- <a id="ref-lmfit"></a>**[lmfit]** lmfit's constraint hint, archived: https://web.archive.org/web/20190204223728/http://apps.jcns.fz-juelich.de/doku/sc/lmfit:constraints
- <a id="ref-lmfit-py"></a>**[lmfit-py]** lmfit-py, "Bounds implementation": https://lmfit.github.io/lmfit-py/bounds.html
- <a id="ref-Mar09"></a>**[Mar09]** C. B. Markwardt, "Non-linear least squares fitting in IDL with MPFIT", ASP Conference Series 411, 251, 2009. https://arxiv.org/abs/0902.2850
- <a id="ref-SciPy"></a>**[SciPy]** SciPy `least_squares`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html
- <a id="ref-TGT07"></a>**[TGT07]** A. Tröltzsch, S. Gratton, Ph. L. Toint, "Benchmarking of bound-constrained optimization software", CERFACS working note WN/PA/07/143, 2007. https://www.cerfacs.fr/algor/reports/2007/WN_PA_07_143.pdf
- <a id="ref-VL04"></a>**[VL04]** C. Voglis, I. E. Lagaris, "A rectangular trust region dogleg approach for unconstrained and bound constrained nonlinear optimization", WSEAS International Conference on Applied Mathematics, 2004 (SciPy's `dogbox`; no DOI).

### Convergence theory

- <a id="ref-BM88"></a>**[BM88]** J. V. Burke, J. J. Moré, "On the identification of active constraints", SIAM J. Numer. Anal. 25(5), 1197-1211, 1988. https://doi.org/10.1137/0725068
- <a id="ref-BMT90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867
- <a id="ref-CGST93"></a>**[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009
- <a id="ref-CGT88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029
- <a id="ref-CGT00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. Chapter 12: first-order convergence p. 459, keeping the Cauchy step's active constraints p. 461, identification Theorem 12.3.8 and Corollary 12.3.9. https://doi.org/10.1137/1.9780898719857
- <a id="ref-CKPRS13"></a>**[CKPRS13]** P. D. Conejo, E. W. Karas, L. G. Pedroso, A. A. Ribeiro, M. Sachine, "Global convergence of trust-region algorithms for convex constrained minimization without derivatives", Appl. Math. Comput. 220, 324-330, 2013. https://doi.org/10.1016/j.amc.2013.06.041
- <a id="ref-Mor78"></a>**[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in Numerical Analysis, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700
- <a id="ref-Mor88"></a>**[Mor88]** J. J. Moré, "Trust regions and projected gradients", in System Modelling and Optimization, Lecture Notes in Control and Information Sciences 113, 1-13, Springer, 1988. https://doi.org/10.1007/BFb0042769

### Test problems and benchmarking

- <a id="ref-CGT88b"></a>**[CGT88b]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Testing a class of methods for solving minimization problems with simple bounds on the variables", Math. Comp. 50(182), 399-430, 1988. https://doi.org/10.1090/S0025-5718-1988-0929544-3
- <a id="ref-DM02"></a>**[DM02]** E. D. Dolan, J. J. Moré, "Benchmarking optimization software with performance profiles", Math. Programming 91, 201-213, 2002. https://doi.org/10.1007/s101070100263
- <a id="ref-FP99"></a>**[FP99]** C. A. Floudas, P. M. Pardalos et al., *Handbook of Test Problems in Local and Global Optimization*, Kluwer, 1999. https://doi.org/10.1007/978-1-4757-3040-1
- <a id="ref-GOT15"></a>**[GOT15]** N. I. M. Gould, D. Orban, Ph. L. Toint, "CUTEst: a constrained and unconstrained testing environment with safe threads for mathematical optimization", Comput. Optim. Appl. 60, 545-557, 2015 (HATFLDB, HATFLDC). https://doi.org/10.1007/s10589-014-9687-3
- <a id="ref-HS81"></a>**[HS81]** W. Hock, K. Schittkowski, *Test Examples for Nonlinear Programming Codes*, Lecture Notes in Economics and Mathematical Systems 187, Springer, 1981. https://doi.org/10.1007/978-3-642-48320-2
- <a id="ref-MGH81"></a>**[MGH81]** J. J. Moré, B. S. Garbow, K. E. Hillstrom, "Testing unconstrained optimization software", ACM Trans. Math. Software 7(1), 17-41, 1981 (the problems in cminpack's `examples/ssqfcn.c` and `examples/vecfcn.c`). https://doi.org/10.1145/355934.355936
- <a id="ref-SciPy-tests"></a>**[SciPy-tests]** SciPy's tests, [`scipy/optimize/tests/test_least_squares.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py) (commit `e40beba`).
