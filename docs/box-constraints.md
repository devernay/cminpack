# Bound-constrained least squares in cminpack

**TL;DR.** cminpack's [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c) add bounds $`\ell \le x \le u`$ to MINPACK's Levenberg-Marquardt solvers. Every step stays in the box and must reduce the model by a tenth of a projected-gradient (Cauchy) step, which gives global convergence in exact arithmetic; without finite bounds, the results are bit-identical to MINPACK's.

## Summary

MINPACK's least-squares solvers have no bounds on the variables, and the usual workaround, a change of variables such as $`x = c + w\tanh((v - c)/w)`$, never reaches a solution on a bound, which is when bounds matter. cminpack adds `lmder_bc`, `lmdif_bc`, `lmstr_bc` and their short forms, in every precision and in the C++ header. They keep MINPACK's Levenberg-Marquardt trust-region iteration and change it only when some bound is finite.

At each point, a variable on a bound that the gradient pushes outward is frozen. When the Levenberg-Marquardt step still moves a variable on a bound outward, that variable is fixed on its bound and the step of the others is recomputed (the fixing rule). The step is then shortened to stay in the box and snapped onto the bounds, as in cmpfit, a C port of MINPACK with bounds, but its predicted reduction is computed exactly. The safeguard compares the step with a projected-gradient (Cauchy) step found by backtracking, repairs it so that it keeps the bounds active at the Cauchy point, and replaces it by the Cauchy step unless it reduces the model by at least a tenth as much. A second, smaller radius follows the Levenberg-Marquardt steps that fit in the box; with `mode` 1, the scaling of a variable does not grow while it is on a bound, and the radii follow the scaling. When the `xtol` test would stop the solver after rejected steps, although the last one decreased the sum of squares, that step is accepted and the radii restart. `lmdif_bc` takes its differences inside the box.

These rules meet the hypotheses of the convergence theory of trust-region methods with bounds. A companion document proves that, in exact arithmetic, for continuously differentiable residuals with a bounded level set, `lmder_bc` and `lmstr_bc` either stop at a stationary point or drive the stationarity measure to 0, and that the whole sequence converges to an isolated limit point where the Jacobian has no null direction tangent to the box. The identification of the active bounds, and `lmdif_bc`, are not covered.

The test program [`tlmbcc`](../examples/tlmbcc.c) runs 24 bound-constrained problems and the Moré-Garbow-Hillstrom problems with a bound, in every precision, and checks that no call leaves the box and that the result is stationary and, where known, the solution. The comparison with other solvers was run once, on macOS arm64 with Apple clang in double precision, with drivers that are not in the repository. On 14 runs of six problems that are hard because of the bounds, the three solvers solve all 14, as cmpfit does, at 43% of cmpfit's total cost in function evaluations; SciPy, levmar, Ceres and lmfit-py solve 4 to 10. On a second set of 32 such runs, `lmder_bc` and `lmstr_bc` solve 21 and cmpfit 20 (`lmdif_bc` 21 and cmpfit 19 with differences); on 6 of them, every solver stops at a local minimizer or another stationary point. The remaining limitations are MINPACK's own stall at a constant radius, `ftol` stops just short of a solution, slow or wrong stops under a Jacobian that is huge on a face, and rank deficiency next to a bound.

## 1. Introduction

A least-squares fit adjusts $`n`$ parameters $`x`$ so that $`m`$ residuals $`f(x)`$ are small. The parameters often have physical limits: a concentration is nonnegative, a fraction lies in $`[0, 1]`$, a model is undefined outside some range. The problem is then to minimize $`\tfrac12\|f(x)\|^2`$ subject to $`\ell \le x \le u`$, a box. MINPACK's solvers [`lmdif`](../src/lmdif.c), [`lmder`](../src/lmder.c) and [`lmstr`](../src/lmstr.c) [[Mor78]](#ref-mor78) have no bounds, and the workarounds either never reach a solution on a bound or give up MINPACK's convergence guarantees.

cminpack now has bounded versions of the three solvers, [`lmdif_bc`](../src/lmdif.c), [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) ("bound-constrained"), with short forms [`lmdif1_bc`](../src/lmdif1.c), [`lmder1_bc`](../src/lmder1.c) and [`lmstr1_bc`](../src/lmstr1.c), in every precision and in the C++ header [`cminpackcpp.hpp`](../include/cminpackcpp.hpp). They take the arguments of the unbounded functions plus the bounds, keep MINPACK's iteration, and change it only when some bound is finite. This document explains how they work, why each rule is there, what is proved and what is measured, so that a reader can use them, judge them, and change them.

The document goes from the problem to the method, then to its properties and its evidence:
- [section 2](#2-previous-work) reviews how other methods and libraries handle bounds, by family, and ends with the gap that this method fills;
- [section 3](#3-problem-notation-and-minpacks-iteration) states the problem, the notation, MINPACK's iteration, and the units used throughout;
- [section 4](#4-overview-of-the-method) gives the whole iteration as a diagram, and [section 5](#5-the-stages-of-an-iteration) describes each stage in the order in which the code runs it, with a link to its lines;
- [section 6](#6-parameters) lists the constants, [section 7](#7-edge-cases) the edge cases, and [section 8](#8-cost) the cost of an iteration;
- [section 9](#9-convergence) summarizes what the companion proof gives and compares it with the published theorems;
- [section 10](#10-evaluation) describes the tests and compares the solvers with other libraries;
- [section 11](#11-limitations) lists the known limitations and open questions;
- [section 12](#12-alternatives-considered) gives, for each decision, the alternatives that were tried and the measurements behind the choice;
- [section 13](#13-api-summary) summarizes the API, which the [man page](lmder_bc.3) documents in full.

The appendices hold the catalogue of the test problems, the per-run results of the comparison with other solvers, and the detailed evidence for the adopted rules. Users mainly need sections [7](#7-edge-cases), [11](#11-limitations) and [13](#13-api-summary); sections 4 to 9 are for readers who want to understand or change the method, and sections 10 and 12 and the appendices for those who want to check it.

Citations such as [[KYF04]](#ref-kyf04) link to the [references](#references), which link back to the sections that cite them. Links to cminpack's own files point to their current version; the links of [section 3.2](#32-minpacks-levenberg-marquardt-iteration) to MINPACK's unbounded iteration, and those to `covar` and `covar1` in [section 13](#13-api-summary), point to release 1.3.16 ([`07eea43`](https://github.com/devernay/cminpack/tree/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07)), whose code is MINPACK's, before the iteration was shared with the bounded solvers. Links to other projects' code point to exact lines at a fixed commit. The companion document [Global convergence of the bounded solvers](box-constraints-proof.md) holds the proof.

## 2. Previous work

The problem of [section 1](#1-introduction) has been solved in four ways: by changing the variables so that the box disappears, by clipping MINPACK's steps at the bounds, by projecting Levenberg-Marquardt steps with a line search, and by trust-region methods that measure every step against a projected-gradient step. Interior and reflective methods form a fifth family, which keeps the iterates strictly inside the box. This section reviews each family in turn, with the libraries that implement it, and ends with what none of them gives a MINPACK user.

### 2.1 Changes of variables

The oldest workaround leaves the solver unchanged. The solver works on an unbounded $`v`$, and the model is evaluated at

```math
x = c + w \tanh\!\left(\frac{v - c}{w}\right), \qquad c = \frac{\ell + u}{2}, \quad w = \frac{u - \ell}{2},
```

or at $`x = e^{v}`$ for $`x \gt 0`$, with the Jacobian and the covariance corrected by $`dx/dv`$. MINUIT [[JR75]](#ref-jr75) uses $`x = \ell + (\sin v + 1)(u - \ell)/2`$, and lmfit-py [[lmfit-py]](#ref-lmfit-py) applies MINUIT's transform on top of MINPACK. The author of the C library lmfit recommends a $`\tanh`$ transform, such as $`p' = 10\tanh(p)`$ for $`-10 \lt p' \lt 10`$ [[lmfit]](#ref-lmfit), and cminpack documented that hint before it had bounded solvers ([`docs/index.html`](https://devernay.github.io/cminpack), "Simulating box constraints", and [`examples/tlmderc.c`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/examples/tlmderc.c#L85-L92) compiled with `BOX_CONSTRAINTS`).

The change of variables needs no library change, but it has four limits. A $`\tanh`$ or an exponential reaches the bound only at infinity, so a solution on a bound is never reached: $`v`$ drifts outward while the Jacobian column vanishes, and the solver stops near the bound (on `xtol` or `maxfev`) rather than on it. The $`\sin`$ transform reaches the bound, but its derivative vanishes there, with the same effect on the Jacobian. The stopping tests measure $`v`$, not $`x`$; the problem becomes more nonlinear even when no bound is active; and a start on a bound is impossible for $`\tanh`$. The bounded solvers keep $`x`$ itself as the variable, so that solutions and starting points on a bound are handled exactly.

### 2.2 MINPACK with clipped steps: cmpfit

cmpfit [[Mar09]](#ref-mar09) [[cmpfit]](#ref-cmpfit), a C port of MINPACK's `lmdif` with bounds and fixed parameters, keeps MINPACK's iteration and its radius rules, and adds three things to it in [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c):

- **Freezing ("pegging")** ([L496-524](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L496-L524)). After computing the Jacobian $`J`$, if $`x_j = \ell_j`$ and $`g_j \gt 0`$, or $`x_j = u_j`$ and $`g_j \lt 0`$, where $`g = J^\top f`$ is the gradient, the descent direction $`-g_j`$ points out of the box. Column $`j`$ of $`J`$ is then set to zero, which gives $`x_j`$ a zero step.
- **Shortening and snapping** ([L665-716](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L665-L716)). After the Levenberg-Marquardt step $`p`$ is computed, its components that would move a variable on a bound outward are set to 0; the step is scaled by $`\alpha = \min\bigl(1, \min_j (\text{bound}_j - x_j)/p_j\bigr)`$ over the bounds it would cross; and points within machine precision of a bound are snapped onto it.
- **One-sided differences** ([L1148-1153](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L1148-L1153)). The finite-difference step is reversed when $`x_j + h`$ would exceed $`u_j`$. Only the upper bound is handled.

cmpfit keeps MINPACK's radius rules, which use the length of the *shortened* step, including on the first iteration ([L723-729](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L723-L729)), and it has no published convergence theory. Its predicted reduction is also wrong for shortened steps. With the quadratic model $`q(s) = \tfrac12\|f + Js\|^2`$ of $`\tfrac12\|f\|^2`$, the scaled predicted reduction of any step $`s`$ is

```math
\text{prered} = \frac{2\bigl(q(0) - q(s)\bigr)}{\|f\|^2} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} .
```

For the Levenberg-Marquardt step $`p`$ with parameter $`\lambda`$ and scaling $`D`$, $`f^\top J p = -(\|Jp\|^2 + \lambda\|Dp\|^2)`$, which gives MINPACK's formula $`(\|Jp\|^2 + 2\lambda\|Dp\|^2)/\|f\|^2`$. For a shortened step $`\alpha p`$, the general formula gives

```math
\frac{\alpha(2-\alpha)\|Jp\|^2 + 2\alpha\lambda\|Dp\|^2}{\|f\|^2} .
```

cmpfit has already scaled the step by $`\alpha`$ ([L698](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L698)), so its `pnorm` is $`\alpha\|Dp\|`$ ([L723](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L723)), and its product with the triangular factor has norm $`\alpha\|Jp\|`$ ([L760-771](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L760-L771)). It then multiplies by $`\alpha`$ again ([L775-777](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L775-L777)), which computes

```math
\frac{\alpha^4\|Jp\|^2 + 2\alpha^3\lambda\|Dp\|^2}{\|f\|^2} .
```

That is too small by a factor between about $`\alpha^2`$ (when the $`\lambda`$ term dominates) and $`\alpha^3/(2-\alpha)`$ (when $`\lambda = 0`$), which lies between $`\alpha^3/2`$ and $`\alpha^3`$. When the actual reduction is positive, the ratio of the actual to the predicted reduction is then too large, so poor steps are accepted and the radius grows when it should shrink. Moreover, the identity for $`f^\top J p`$ no longer holds once components have been zeroed, and after snapping the step taken is not exactly $`\alpha p`$. This was reported, with a proposed fix, to the cmpfit mirror [[cmpfit1]](#ref-cmpfit1).

The bounded solvers borrow cmpfit's freezing, shortening and snapping, which keep MINPACK's iteration where no bound is active, and replace its predicted reduction by the exact one. They also change the radius rules and add a safeguard against a projected-gradient step, which cmpfit lacks and which the theory of [section 2.4](#24-trust-regions-with-a-cauchy-point) needs.

### 2.3 Projected Levenberg-Marquardt steps and line searches

Kanzow, Yamashita and Fukushima [[KYF04]](#ref-kyf04) solve nonlinear *equations* $`F(x) = 0`$ with $`x`$ in a convex set. Their Algorithm 3.12 (p. 392) takes, with the damping $`\mu_k = \mu\|F(x_k)\|^2`$, a projected Levenberg-Marquardt step if $`\|F(P(x+d))\| \le 0.99995\,\|F(x)\|`$, where $`P`$ is the projection onto the set, and a projected-gradient step otherwise; their tested MATLAB code adds a line search along $`P(x+d) - x`$ in between. Every limit point is stationary, also for a nonzero residual (proved for their first algorithm, Theorem 2.13, and only stated for Algorithm 3.12), but the fast local rate needs a solution with zero residual. Near the minimum of a fit with a nonzero residual, the acceptance test must eventually fail, and the method falls back to slower steps. Their tests are zero-residual bounded equations only (pp. 392-396), and they note (p. 396) that the trust-region methods they compare with "use more sophisticated globalization strategies … and therefore seem to have a slightly better numerical behaviour, at least if their local assumptions are satisfied".

levmar [[levmar]](#ref-levmar) implements this method in `levmar_bc_der` and `levmar_bc_dif`, citing [[KYF04]](#ref-kyf04) in `lmbc_core.c` (line 353; levmar is distributed as a tarball, so its code is cited by file and line). It tries a projected step first, then a line search along the projected direction (line 819), then a projected-gradient step (line 874), with the damping started at "Kanzow's starting mu" (line 673) and an optional user-supplied diagonal scaling; an infeasible starting point is projected onto the box with a warning (line 516). Ceres Solver [[Ceres]](#ref-ceres) computes its Levenberg-Marquardt or dogleg step ignoring the bounds, [runs a projected line search along it](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L103-L107), then applies its trust-region test, and stops on the [projected gradient](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L282-L302). It has no convergence theory: [its source says](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) that the implementation "does not do anything illegal but is incorrect and not terribly effective", and its issue on bounds is still open [[Ceres187]](#ref-ceres187).

For fitting, cminpack's main use, a method whose fast local rate needs a zero residual is a weak basis, and MINPACK already is a trust-region method. The bounded solvers therefore keep MINPACK's trust region rather than add a line search.

### 2.4 Trust regions with a Cauchy point

The trust-region methods for bounds measure every step against a *Cauchy step*, a step along the projected-gradient path $`P(x - tg) - x`$ that reduces the model enough; any step that reduces the model by a fixed fraction of the Cauchy step's reduction then inherits its global convergence. Conn, Gould and Toint [[CGT88a]](#ref-cgt88a) proved global convergence for simple bounds with diagonal scaling, using the *generalized Cauchy point*, the first local minimizer of the model along the path within the trust region, and showed that the bounds active at a non-degenerate limit point are identified after finitely many iterations if the step keeps the bounds active at the Cauchy point. Moré [[Mor88]](#ref-mor88) gave a projected-gradient Cauchy step found by backtracking, with an Armijo-type decrease condition, and Burke, Moré and Toraldo [[BMT90]](#ref-bmt90) extended the theory to convex sets: every limit point is stationary (Theorem 5.4), the whole sequence converges to an isolated limit point under a rank condition (Theorem 6.5), and the active constraints are identified under further conditions (Theorem 7.2). Burke and Moré [[BM88]](#ref-bm88) showed that identification is equivalent to the projected gradient tending to zero (Corollary 3.6), which global convergence alone does not give, and Lescrenier [[Les91]](#ref-les91) studied convergence when strict complementarity fails. Conn, Gould, Sartenaer and Toint [[CGST93]](#ref-cgst93) allowed inexact projections, scaled norms and gradient errors of the order of the radius, and the book of Conn, Gould and Toint [[CGT00]](#ref-cgt00) (chapter 12) gathers the theory with a third form of Cauchy point, a Goldstein-type condition.

These ideas are implemented in large-scale solvers. LANCELOT [[CGT92]](#ref-cgt92), now LANCELOT B in GALAHAD [[GALAHAD]](#ref-galahad), uses the generalized Cauchy point for general objective functions; in a benchmark of bound-constrained solvers [[TGT07]](#ref-tgt07), it needed the fewest function and gradient evaluations. TRON [[LM99]](#ref-lm99) is a trust-region Newton method whose minor iterates use projected searches and preconditioned conjugate gradients, with a radius update by quadratic interpolation ((2.3) of [[LM99]](#ref-lm99)). None of them is a least-squares solver with MINPACK's interface and behaviour.

The bounded solvers take their safeguard from this family: the Cauchy step is the backtracking one of [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90), the decrease test has the form of [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00), and the repair keeps the bounds active at the Cauchy point, as the identification theorems require. The step that is tested is MINPACK's Levenberg-Marquardt step, clipped as in cmpfit, rather than a Newton or conjugate-gradient step on the face.

### 2.5 Interior and reflective methods

The fifth family keeps the iterates strictly inside the box. The trust-region reflective method of Branch, Coleman and Li [[BCL99]](#ref-bcl99), SciPy's `least_squares` method `trf` [[SciPy]](#ref-scipy), scales the trust region by the distance to the bounds (the Coleman-Li scaling) and reflects steps that would leave the box; it has a convergence theory, and SciPy moves a starting point within $`10^{-10}`$ of a bound inside ([`make_strictly_feasible`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L440-L464)). The rectangular trust-region dogleg of Voglis and Lagaris [[VL04]](#ref-vl04), SciPy's `dogbox`, intersects a box-shaped trust region with the bounds. Both are new solvers with their own behaviour on unbounded problems, and SciPy rejects equal bounds ([L897-899](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L897-L899)); its MINPACK method `lm` does not support bounds.

### 2.6 The gap

None of these methods gives a MINPACK user what the bounded solvers aim for: MINPACK's iteration, stopping tests and results unchanged when no bound is active; exact solutions and starting points on a bound; no function evaluation outside the box, also for finite differences; and a convergence theory for nonzero residuals. The changes of variables of [section 2.1](#21-changes-of-variables) never reach a solution on a bound; cmpfit ([section 2.2](#22-minpack-with-clipped-steps-cmpfit)) has the right structure but no theory and a wrong predicted reduction; the projected Levenberg-Marquardt methods of [section 2.3](#23-projected-levenberg-marquardt-steps-and-line-searches) target equations; the trust-region methods of [section 2.4](#24-trust-regions-with-a-cauchy-point) have the theory but not MINPACK's step; and the interior methods of [section 2.5](#25-interior-and-reflective-methods) would be a different solver. The bounded solvers therefore combine cmpfit's structure, corrected, with the safeguard of [section 2.4](#24-trust-regions-with-a-cauchy-point). To describe them, the next section first states the problem and MINPACK's iteration.

## 3. Problem, notation and MINPACK's iteration

The method of this document modifies MINPACK's iteration, so this section first states the bound-constrained problem and its optimality conditions, then MINPACK's Levenberg-Marquardt iteration, whose rules the later sections change, and the measures and units used in the rest of the document.

### 3.1 The problem

Given $`m`$ residuals $`f(x) = (f_1(x), \dots, f_m(x))`$ of $`n`$ parameters $`x`$, with Jacobian $`J(x)`$, the solvers address

```math
\min_{x} \; \phi(x) = \tfrac12 \|f(x)\|^2
\quad \text{subject to} \quad \ell \le x \le u ,
```

where the bounds $`\ell_j`$ and $`u_j`$ may be infinite, and $`\ell_j = u_j`$ is allowed (a variable with **equal bounds**). The gradient of $`\phi`$ is $`g = J^\top f`$. $`P`$ is the projection onto the box, which clips each component: $`P(x)_j = \min(\max(x_j, \ell_j), u_j)`$.

A point $`x^*`$ is **stationary** (it satisfies the first-order optimality conditions) if, for each $`j`$:
- $`g_j = 0`$ when $`\ell_j \lt x^*_j \lt u_j`$;
- $`g_j \ge 0`$ when $`x^*_j = \ell_j`$;
- $`g_j \le 0`$ when $`x^*_j = u_j`$.

Equivalently, $`P(x^* - g) = x^*`$. A bound is **active** when $`x_j`$ is on it. A solution is **non-degenerate** (strict complementarity) if $`g_j \ne 0`$ for every active bound, and **degenerate** otherwise. $`\varepsilon`$ is the machine precision (`epsmch` in the code).

### 3.2 MINPACK's Levenberg-Marquardt iteration

[`lmder`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmder.c) (and [`lmdif`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c), which approximates $`J`$ by forward differences) is a trust-region method [[Mor78]](#ref-mor78). At the current point $`x`$, the linear model of the residuals gives the quadratic model of $`\phi`$ (written $`q`$, as in [[CGT88a]](#ref-cgt88a), since $`m`$ is the number of residuals)

```math
q(s) = \tfrac12 \|f + J s\|^2 .
```

It looks for a step $`s`$ in the trust region $`\|D s\| \le \Delta`$, where $`\Delta`$ is the radius (`delta`) and $`D = \mathrm{diag}(d_1, \dots, d_n)`$ the scaling (`diag`): with `mode` 1, $`d_j`$ is the largest norm of column $`j`$ of $`J`$ seen so far, and with `mode` 2 it is the user's ([`src/lmdif.c` L286-294](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L286-L294), [L365](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L365)).

The step is the Levenberg-Marquardt (LM) step: for a parameter $`\lambda \ge 0`$ (`par`), computed by [`lmpar`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmpar.c) so that $`\|Dp\| \approx \Delta`$, it solves

```math
(J^\top J + \lambda D^\top D)\, p = -J^\top f .
```

`lmpar` ([`src/lmpar.c` L277-288](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmpar.c#L277-L288)) returns on the first of these **exits**:
1. the Gauss-Newton exit: $`\lambda = 0`$, before any iteration, if the Gauss-Newton step has $`\|Dp\| \le 1.1\Delta`$;
2. the normal exit: $`\bigl|\|Dp\| - \Delta\bigr| \le 0.1\Delta`$;
3. its lower bound on $`\lambda`$ is zero and $`\|Dp\| - \Delta`$ is negative and has not increased: then $`\|Dp\| \lt \Delta`$, smaller by an arbitrary factor. The lower bound starts at zero when the triangular factor $`R`$ of $`J`$ is rank-deficient, and stays zero until a trial gives $`\|Dp\| \gt \Delta`$;
4. 10 iterations: $`\|Dp\|`$ is then not constrained;
5. $`\|Dp\| = 0`$ (cminpack only).

So $`\|Dp\| \le 1.1\Delta`$ on every exit except the 10th iteration, and $`\|Dp\| \ge 0.9\Delta`$ only on the normal exit. Exits 3 and 5 are the **short exits**.

The step is accepted if the ratio of the actual to the predicted reduction,

```math
\rho = \frac{\phi(x) - \phi(x+s)}{q(0) - q(s)} ,
```

is at least $`10^{-4}`$. A step is **poor** if $`\rho \le 1/4`$, and **good** if $`\rho \ge 3/4`$, or $`\lambda = 0`$ and $`\rho \gt 1/4`$; the other steps, with $`1/4 \lt \rho \lt 3/4`$ and $`\lambda \gt 0`$, are in the **middle band**. MINPACK then updates the radius ([L447-452](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L447-L452)):

```math
\Delta^+ =
\begin{cases}
\tau \min(\Delta, 10\|Ds\|), \quad \tau \in [0.1, 0.5] & \text{poor step},\\
2\|Ds\| & \text{good step},\\
\Delta & \text{middle band}.
\end{cases}
```

On the first iteration, $`\Delta`$ is reduced to the first step's length ([L390](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L390)). In the code, `pnorm` is $`\|Ds\|`$, and `prered` is the scaled predicted reduction $`2(q(0) - q(s))/\|f\|^2`$ ([L414-425](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L414-L425)).

The solvers return `info`, which says why they stopped:
- 0: improper input (the function is not called);
- 1: the actual and predicted relative reductions of $`\phi`$ are at most `ftol` (the `ftol` test);
- 2: the relative change of $`x`$ is at most `xtol` (the `xtol` test, $`\Delta \le \text{xtol}\cdot\|Dx\|`$);
- 3: both 1 and 2;
- 4: the cosine of the angle between $`f`$ and every column of $`J`$ is at most `gtol` (the `gtol` test);
- 5: the number of function evaluations reached `maxfev`;
- 6, 7, 8: `ftol`, `xtol` or `gtol` is too small for further progress (the short forms report 8 as 4).

Values 1 to 4 report convergence, but do not prove that the final point is stationary.

### 3.3 Measures and units

Two measures are used throughout. **Stationarity** is measured, in the tests and in the comparisons, by

```math
\frac{\|P(x - g) - x\|_\infty}{1 + \|g\|_\infty} ,
```

which is 0 exactly at the stationary points; it is dimensionless, and lower is better. **Cost** is counted in **evaluations**, lower is better: one evaluation of the residual vector $`f`$ counts 1, an analytic Jacobian counts $`n`$ (as $`n`$ evaluations of $`f`$ would), whether it is computed at once or one row at a time as for `lmstr_bc`, and finite differences count each evaluation of $`f`$ they make. For `lmder_bc` and `lmstr_bc`, the cost is thus $`n_f + n\,n_J`$, with $`n_f`$ function and $`n_J`$ Jacobian evaluations; for `lmdif_bc` it is MINPACK's counter `nfev`. One exception is kept, for measurements of the whole test program [`tlmbcc`](../examples/tlmbcc.c) used as a workload: its total of **calls** of the user's callback, where a function evaluation and an analytic Jacobian each count 1, and a Jacobian of `lmstr1_bc` counts $`m`$ (one call per row); such totals are labelled "`tlmbcc` calls", and are never compared with evaluations.

The test problems are numbered 1 to 24, as in [`tlmbcc`](../examples/tlmbcc.c), and listed in [appendix A](#appendix-a-the-test-problems). The **MGH problems** are the test problems of Moré, Garbow and Hillstrom [[MGH81]](#ref-mgh81) in cminpack's [`examples/testdata/ssq.data`](../examples/testdata/ssq.data) (computed by [`examples/ssqfcn.c`](../examples/ssqfcn.c)), numbered as there (MGH 1 to 18).

### 3.4 The test problems

The rest of the document uses the 24 problems of the test program [`tlmbcc`](../examples/tlmbcc.c) as examples. The table names them and what each one stresses (no numerical results; $`n`$ is the number of variables and $`m`$ of residuals); [appendix A](#appendix-a-the-test-problems) gives their sources, bounds, starting points and solutions. Problems 1 to 11 come mostly from levmar's demo program [[levmar]](#ref-levmar) and SciPy's tests [[SciPy-tests]](#ref-scipy-tests), so that the same cases can be run with those solvers; problems 12 to 24 were chosen because the bounds make them hard.

| # | Problem | $`n`$, $`m`$ | What it stresses |
|---|---|---|---|
| 1 | HS1, Rosenbrock with one bound | 2, 2 | a bound hit on the way, inactive at the solution |
| 2 | Rosenbrock with SciPy's bounds, five runs | 2, 2 | solutions on a bound with a nonzero residual |
| 3 | modified HS21 | 2, 2 | linear residuals: few iterations |
| 4 | HATFLDB, also with a huge Jacobian on a face | 4, 4 | $`\sqrt{x_i}`$, undefined below its bound 0, with an infinite derivative there |
| 5 | HATFLDC | 4, 4 | inactive bounds |
| 6 | equilibrium combustion | 5, 5 | every variable starting on a bound, variables over four orders of magnitude |
| 7 | bounded Broyden tridiagonal | 100, 100 | many bounds becoming active together |
| 8 | Rosenbrock with $`x_1 \le 1`$ | 2, 2 | a degenerate solution |
| 9 | Rosenbrock with a bound $`100\,\varepsilon`$ from the start | 2, 2 | a first step cut to a rounding error |
| 10 | HATFLDC with a narrow box and equal bounds | 4, 4 | a box narrower than the difference step |
| 11 | linear function with $`x_1 \ge c`$, three runs | 5, 10 | a first step onto the bound |
| 12 | NONSCOMP | 10, 10 and 25, 25 | degenerate by design, a curved valley, $`\mathrm{cond}(J) \approx 2^{n-1}`$ |
| 13 | GENROSEB | 5, 9 and 10, 19 | a nonzero residual with many active bounds |
| 14 | HS25 | 3, 99 | bad scaling at a flat start on a bound |
| 15 | combustion of propane, full formulation | 11, 11 | a function undefined outside the box |
| 16 | Kojima-Shindo complementarity problem | 8, 8 | a degenerate solution with a singular $`J`$ |
| 17 | Moré-Toraldo generator, five seeds | 30, 30 | known degenerate and nearly degenerate solutions, ill-conditioning |
| 18 | DECONVB | 51, 51 | a zero residual, 41 variables starting on a bound |
| 19 | LINVERSE | 19, 27 | nearly degenerate bounds |
| 20 | human heart dipole, data sets 1 and 3 | 8, 8 | a start on a bound; a local minimizer on a bound |
| 21 | FJS problems, four instances | 2 to 10, 4 to 15 | known multipliers from degenerate to 1 |
| 22 | PALMER1 | 4, 31 | rank deficiency next to a bound |
| 23 | EX14_1_3 | 2, 2 | bad scaling, a local minimizer on a bound |
| 24 | Mathiesen's equilibrium | 6, 6 | poles of the function next to the bounds |

Problem 10 and the API tests of `tlmbcc` use equal bounds. The MGH problems, each with a bound on its first variable halfway to its unbounded solution, are a further set.

## 4. Overview of the method

The bounded solvers change MINPACK's iteration of [section 3.2](#32-minpacks-levenberg-marquardt-iteration) only when at least one bound is finite. The flowchart shows one iteration of [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) or [`lmstr_bc`](../src/lmstr.c), from a new point to the next one: the boxes that are not MINPACK's are the freezing, the update of the scaling and of the radii, the second radius $`\Delta_L`$, and everything between [`lmpar`](../src/lmpar.c) and the evaluation of $`f(x + s)`$.

```mermaid
flowchart TD
    A["new point x: Jacobian J (lmdif_bc: differences inside the box) and gradient g"] --> B["freeze: zero the columns of the frozen variables"]
    B --> C["QR factorization and gtol test"]
    C --> D["update the scaling D; with mode 1, rescale both radii if D grew"]
    D --> E["lmpar: LM step p for the radius min(Δ, Δ_L)"]
    E --> F["scale-back: p at most 1.1 min(Δ, Δ_L) long"]
    F --> FX{"does p move a variable on a bound, not frozen, outward?"}
    FX -- "yes: fix the variables on a bound it moves outward or leaves in place" --> FR["lmpar on the other variables, same radius, scale-back"]
    FR --> FX
    FX -- no --> G["shorten and snap p: candidate step"]
    G --> H["Cauchy step for the radius Δ"]
    H --> I["repair the candidate: keep the bounds active at the Cauchy point"]
    I --> K{"model decrease > 0 and at least 0.1 times the Cauchy decrease?"}
    K -- yes --> L["step s = candidate"]
    K -- no --> M["step s = Cauchy step"]
    L --> N["evaluate f(x + s); ratio ρ with the exact predicted reduction"]
    M --> N
    N --> O["update Δ and Δ_L; restart test; stopping tests"]
    O --> P{"ρ ≥ 1e-4, or a restart?"}
    P -- "yes: accept x + s" --> A
    P -- no --> E
```

At each new point, after the Jacobian, the method computes $`g = J^\top f`$ and **freezes** the variables on a bound that $`-g`$ pushes outward, and those with equal bounds, by zeroing their columns of $`J`$ before the QR factorization. After the factorization and the `gtol` test, it updates the **scaling**, and with `mode` 1 **rescales the radii** if the scaling grew. Then, until a step is accepted, it:
1. computes the LM step $`p`$ with `lmpar`, as MINPACK does, for the radius $`\min(\Delta, \Delta_L)`$, and **scales it back** if it is too long;
2. while $`p`$ moves a variable on a bound outward, **fixes** that variable on its bound and **recomputes** the LM step of the others (the **fixing rule**);
3. **shortens** the step to stay in the box, and **snaps** it onto the bounds, which gives the candidate step;
4. computes the **Cauchy step** $`s_C`$ for the radius $`\Delta`$, **repairs** the candidate so that it keeps the bounds active at the Cauchy point, and keeps it only if it passes the **safeguard**, a test of its model decrease against that of $`s_C`$; otherwise it takes $`s = s_C`$;
5. evaluates $`f(x + s)`$, and computes $`\rho`$ with the **exact predicted reduction** of $`s`$;
6. updates the **radii** $`\Delta`$ and $`\Delta_L`$, and accepts the step if $`\rho \ge 10^{-4}`$, or by a **restart**, when the `xtol` test would otherwise stop the solver after a rejected step that decreased $`\|f\|`$.

The stopping tests are MINPACK's, except that with `mode` 1 the `xtol` test leaves out the variables with the provisional scale 1, and that the restart replaces some `xtol` stops. Two parts of the method, the scale-back of step 1 and the last try of the Cauchy search of step 4, are not needed in practice but make the hypotheses of the convergence theory hold at every iteration; they are called the **two guards** below, to keep them apart from the safeguard.

## 5. The stages of an iteration

This section describes the stages of [section 4](#4-overview-of-the-method) in the order in which the code runs them, each with what it does, how, and why. The iteration is `lmcore` in [`src/lmder.c`](../src/lmder.c), shared by `lmder`, `lmdif`, `lmder_bc` and `lmdif_bc`, and `lmstrcore` in [`src/lmstr.c`](../src/lmstr.c) for `lmstr` and `lmstr_bc`; both take the bounds and the work array `wab` as their last arguments, `NULL` for the unbounded functions, and run their bounded code in blocks behind `if (bounded)`. The steps between `lmpar` and the evaluation of $`f(x+s)`$ are in [`src/lmbc.c`](../src/lmbc.c): [`lmbc_step`](../src/lmbc.c#L272-L487) calls the fixing rule, the shortening and snapping, the exact model decrease [`lmbc_decrease`](../src/lmbc.c#L69-L95), the Cauchy search [`lmbc_cauchy`](../src/lmbc.c#L105-L172), the repair and the safeguard. Line numbers below are those of `lmcore` unless another file is named.

### 5.1 The Jacobian of `lmdif_bc`

The iteration starts at a new point with its Jacobian. [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) call the user's, and [`lmdif_bc`](../src/lmdif.c) approximates it by forward differences in [`lmdif_bc_jac`](../src/lmdif.c#L288-L359), a copy of [`fdjac2`](../src/fdjac2.c) whose difference points stay in the box ([`lmdif_bc_point`](../src/lmdif.c#L262-L286)); the public `fdjac2` is unchanged. For column $`j`$, with $`\eta = \sqrt{\max(\text{epsfcn}, \varepsilon)}`$ and $`h = \eta|x_j|`$ (or $`\eta`$ if $`x_j = 0`$), the difference point is

```math
x_j' = \begin{cases}
x_j + h & \text{if } x_j + h \le u_j,\\
x_j - h & \text{if } x_j + h \gt u_j \text{ and } x_j - h \ge \ell_j,\\
\text{the farther bound} & \text{otherwise (the box is narrower than } h \text{ on both sides)},
\end{cases}
```

and the column divides by the actual step $`x_j' - x_j`$, which may differ from $`h`$ (rounding, or a point clamped to the box). A variable with equal bounds gets a zero column without any function evaluation. So the function is never evaluated outside the box, since the trial points of the later stages stay in it too.

**The retry rule.** After a step onto a bound at or near 0, other variables can be left within rounding of 0 (for example $`10^{-16}`$ or $`3 \cdot 10^{-8}`$). The step $`\eta|x_j|`$ then changes $`f`$ only by rounding, so the column is zero or noise, the scaled gradient vanishes, and the solver would report convergence at a wrong point. So, if $`|x_j| \lt 1`$ and

```math
|f_i(x + h e_j) - f_i(x)| \le 10\,\varepsilon \max_k |f_k(x)| \quad \text{for every } i ,
```

the column is computed again, once, with the step $`\eta`$, still towards the inside. The retry is skipped when its point is the first one (for $`x_j = 0`$, whose step is already $`\eta`$, or when both points are clamped to the same bound). The change is compared with the *largest* residual, not with $`|f_i|`$: a residual that is itself tiny, such as $`f_3 = x_3`$ in the helical valley (MGH 5), must not count as a change. A column that is genuinely constant, with $`|x_j| \lt 1`$, costs one extra evaluation per Jacobian, and `nfev` counts every evaluation, including the retries.

### 5.2 Freezing

With the Jacobian, `lmcore` computes the gradient $`g = J^\top f`$, before the factorization ([L315-L345](../src/lmder.c#L315-L345)), and stops with `info` 0 if it is not finite. The **frozen set** ([`lmbc_frozen`](../src/lmbc.c#L35-L51)) is

```math
F = \{\, j : \ell_j = u_j \,\} \;\cup\; \{\, j : x_j = \ell_j,\ g_j \gt 0 \,\} \;\cup\; \{\, j : x_j = u_j,\ g_j \lt 0 \,\} ,
```

and the columns $`j \in F`$ of $`J`$ are set to zero, as cmpfit does. MINPACK's QR factorization with column pivoting, [`qrfac`](../src/qrfac.c), moves the zero columns to the end, [`lmpar`](../src/lmpar.c) handles the rank deficiency, and the LM step has $`p_j = 0`$ for $`j \in F`$. Since the frozen columns are zero, the `gtol` test measures the scaled gradient on the variables that are not frozen, which is the part of the gradient that matters for stationarity. The factorization is then checked: a non-finite column norm stops the solver with `info` 0, or 4 at a zero residual ([L352-L364](../src/lmder.c#L352-L364)).

### 5.3 The scaling

With `mode` 1, MINPACK's $`d_j`$ is the largest column norm seen so far, and never decreases. Bounded iterates can be exactly on a bound, where the Jacobian can be huge (for example $`d\sqrt{x}/dx`$ at $`x = 0`$, problem 4), and one such norm would make $`x_j`$'s scale huge for the rest of the run, freezing it in practice. So, with `mode` 1:
- **at the first iteration, $`d_j = 1`$ for a variable that starts on a bound** ([L366-L382](../src/lmder.c#L366-L382)), as MINPACK does for a zero column (a variable frozen at the start already has a zero column). This value is provisional: once $`x_j`$ leaves the bound, MINPACK's update makes $`d_j`$ the column norm if that is larger;
- **$`d_j`$ is not updated while $`x_j`$ is on a bound** ([L462-L476](../src/lmder.c#L462-L476)).

With `mode` 2, $`D`$ is the user's and is not changed. The initial radius is MINPACK's, $`\Delta = \text{factor}\cdot\|Dx\|`$, and the second radius $`\Delta_L`$ of [section 5.10](#510-the-trust-region-radii) starts equal to it ([L384-L411](../src/lmder.c#L384-L411)).

**Rescaling the radii** (`mode` 1, [L478-L494](../src/lmder.c#L478-L494)). When the update at a new Jacobian makes $`D`$ grow, $`\Delta`$ and $`\Delta_L`$ are multiplied by the same factor

```math
r = \frac{\|D_{\text{new}}\, s\|}{\|D_{\text{old}}\, s\|} \;\ge\; 1 ,
```

where $`s`$ is the last accepted step, and $`\lambda`$ (only the starting value of `lmpar`) is divided by $`r^2`$. This is skipped at the first iteration. $`\|D_{\text{old}}\, s\|`$ is the accepted step's `pnorm`, and $`s`$ is kept in `wab + n` between iterations, which is free there, so there is no API or ABI change. *Why:* when $`D`$ jumps, the trust region shrinks by the same factor in the units of $`x`$, and the `ftol` or `xtol` test then stops the solver. On HS25 (problem 14), the flat start gives $`d_2`$ and $`d_3`$ of about $`10^{-9}`$, and $`d_3`$ grows by $`2.9 \cdot 10^8`$ at the second Jacobian. With the rescaling, the region keeps its size along $`s`$ in the units of $`x`$. Every rule of the method is homogeneous of degree 1 in $`(D, \Delta, \Delta_L)`$ (with $`\lambda`$ scaled by $`\varrho^2`$), so, with $`\varrho_k = \prod_{i\lt k} r_i`$, the rescaled method is the method without rescaling, run with the scaling $`D_k/\varrho_k`$ and the radii $`\Delta_k/\varrho_k`$. The only exception is the choice of the variables that the `xtol` test of [section 5.12](#512-the-stopping-tests) leaves out, a stopping test.

### 5.4 The Levenberg-Marquardt step and the scale-back

`lmpar` computes the LM step $`p`$, as in MINPACK, for the radius $`\min(\Delta, \Delta_L)`$ ([L501-L507](../src/lmder.c#L501-L507)). $`\Delta_L`$ is **binding** when $`\Delta_L \lt \Delta`$ and `lmpar` returned $`\lambda \gt 0`$.

**The scale-back** ([L518-L534](../src/lmder.c#L518-L534)). If $`\|Dp\| \gt 1.1\min(\Delta, \Delta_L)`$, which only `lmpar`'s 10th exit can return ([section 3.2](#32-minpacks-levenberg-marquardt-iteration)), $`p`$ is scaled to $`\|Dp\| = 1.1\min(\Delta, \Delta_L)`$, and the step counts as shortened. *Why:* every step then stays within a fixed multiple of its radius, which the convergence theory needs; it is the first of the two guards.

`lmpar`'s other exits can also return a step much shorter than the radius, which MINPACK's radius rule then turns into a smaller radius after a good step: with $`J = \begin{pmatrix}1 & 1\\ 0 & 0\end{pmatrix}`$, $`f = (-1, 0)`$, $`D = \mathrm{diag}(10, 0.1)`$ and $`\Delta = 1`$, `lmpar` returns $`\lambda \approx 10^{-18}`$ and $`\|Dp\| \approx 0.1\,\Delta`$. The proof shows that this happens only when $`\Delta`$ is large compared with the gradient, so not once the radius is small.

On the first iteration, MINPACK reduces the initial radius to the first step's length; the bounded solvers use the length of the LM step *before* the later stages shorten it (after the scale-back), for $`\Delta`$ and for $`\Delta_L`$ ([L536-L548](../src/lmder.c#L536-L548)). With the length of the shortened step, as in cmpfit, a start near a bound would make the radius tiny, and the `xtol` test would stop the solver far from the solution. The radii of this first trial at each point are kept for the restart of [section 5.11](#511-the-restart).

### 5.5 The fixing rule

`lmcore` then hands the step to [`lmbc_step`](../src/lmbc.c#L272-L487), whose first stage is the fixing rule ([L316-L397 of `lmbc.c`](../src/lmbc.c#L316-L397)). If $`p`$ moves a variable that is on a bound, and not frozen, outward ($`p_j \lt 0`$ with $`x_j = \ell_j`$, or $`p_j \gt 0`$ with $`x_j = u_j`$), the variables on a bound that $`p`$ moves outward or leaves in place are **fixed** on their bound, and $`p`$ is replaced by the LM step of the others: `lmpar` is called again, on their columns only, for the same radius $`\min(\Delta, \Delta_L)`$, starting from the same $`\lambda`$, and its step is scaled back as in [section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back). This is repeated while the new step moves another variable on a bound outward. A fixed variable has $`p_j = 0`$ in the next round, so the set of fixed variables grows strictly, and there are at most $`n`$ rounds; the step counts as shortened.

*Why:* a variable on a bound that is not frozen has a gradient that points into the box, or is zero, but the LM step can still move it outward, through its coupling with the other variables. Zeroing that component alone, as cmpfit does, leaves a step that is no longer an LM step and often reduces the model by less than a tenth of the Cauchy step; the safeguard of [section 5.9](#59-the-repair-and-the-safeguard) then takes the Cauchy step, which can be tiny and leave a neighbouring variable a rounding error from its bound, where the next steps are blocked in turn. The recomputed step is the LM step on the face of the box where the fixed variables stay, as in the inner loop of active-set methods, with the variables chosen by the sign of the step rather than that of the gradient.

*How:* recomputing needs no function evaluation and no new factorization. The columns of the fixed variables are moved to the end of the QR factorization $`J\Pi = QR`$ of the frozen Jacobian by Givens rotations ([`lmbc_move`](../src/lmbc.c#L213-L270)), which keep $`R`$ upper triangular and update $`Q^\top f`$ accordingly; `lmpar` runs on the leading block of $`R`$, whose columns are those of the other variables; then the columns are moved back, so that the later stages use the factorization of the whole frozen Jacobian. A round costs one `lmpar` call plus $`O(n^2)`$ operations per moved column. The order of the columns is kept in `wab`, as reals, and `lmpar` uses the work arrays of the step, so there is no API or ABI change. Reals hold the column numbers exactly only up to $`2/\varepsilon = 2^p`$, where $`p`$ is the number of significand bits, the implicit one included: when $`n \gt 2/\varepsilon`$, in practice only in half precision ($`n \gt 2048`$), the step is not recomputed, and the next stage zeroes the components instead.

### 5.6 Shortening and snapping

The step is then made feasible ([L399-L442 of `lmbc.c`](../src/lmbc.c#L399-L442)):
1. **Zero** the components that still move a variable on a bound outward (by rounding, or when $`n \gt 2/\varepsilon`$), and $`p_j`$ for $`j \in F`$, which is already 0 up to rounding.
2. **Scale** by the largest $`\alpha \le 1`$ that keeps $`x + \alpha p`$ in the box:

```math
\alpha = \min\Bigl(1,\ \min_{p_j \lt 0} \frac{\ell_j - x_j}{p_j},\ \min_{p_j \gt 0} \frac{u_j - x_j}{p_j}\Bigr) .
```

3. **Snap.** The component that limits $`\alpha`$ is set exactly to its bound, and every component $`y_j = x_j + \alpha p_j`$ with

```math
y_j \lt \ell_j + \varepsilon\max(|\ell_j|, |x_j|) \;\Rightarrow\; y_j = \ell_j ,
\qquad
y_j \gt u_j - \varepsilon\max(|u_j|, |x_j|) \;\Rightarrow\; y_j = u_j .
```

The tolerance uses $`|x_j|`$ as well as the bound, so that a bound at 0 also snaps. It is 0 for a variable that leaves a bound at 0, which is therefore not snapped back however small its move: snapping it back would keep a variable on a face where no LM step can move it by more than a rounding error.

The **candidate step** is the difference between the snapped point and $`x`$. A step is **shortened** if it is not $`p`$: scaled back, recomputed with variables fixed, $`\alpha \lt 1`$, a component zeroed, or, in the next stages, repaired or replaced by the Cauchy step; snapping alone does not count, since it moves a point by a rounding error. Snapping puts a variable that reaches a bound exactly on it, so the freezing test uses exact equality; a variable left a little inside a bound, by more than the snapping tolerance, is not snapped.

### 5.7 The exact predicted reduction

The model decrease is computed for the step actually taken ([`lmbc_decrease`](../src/lmbc.c#L69-L95)), with the general formula of [section 2.2](#22-minpack-with-clipped-steps-cmpfit):

```math
\text{prered} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} ,
\qquad
\|J s\| = \|R\,\Pi^\top s\| ,
```

where $`J\Pi = QR`$ is the QR factorization of the frozen Jacobian. This is exact because $`s_j = 0`$ for $`j \in F`$, so the frozen Jacobian and the full one give the same $`Js`$. It costs $`O(n^2)`$ and no function evaluation. The directional derivative used by MINPACK's shrink factor $`\tau`$ (`dirder`) is likewise replaced by $`g^\top s/\|f\|^2`$. MINPACK's own computation of `prered` and `dirder` is left in place; its results are overwritten when there are bounds ([L597-L602](../src/lmder.c#L597-L602)).

### 5.8 The Cauchy step

The safeguard measures the candidate against a projected-gradient step. Let $`s(t) = P(x - t D^{-2} g) - x`$ be the scaled projected-gradient path: the steepest-descent direction, bent along the faces of the box [[CGT88a]](#ref-cgt88a). The **Cauchy step** $`s_C = s(t)`$ ([`lmbc_cauchy`](../src/lmbc.c#L105-L172)) is taken at the first value of

```math
t = t_0\, 2^{-k}, \quad k = 0, 1, \dots, 59, \qquad t_0 = \frac{\Delta}{\|D^{-1} g\|} ,
```

such that $`g^\top s(t) \lt 0`$ and

```math
q(s(t)) - q(0) \le \mu_0\, g^\top s(t), \qquad \mu_0 = 0.1 .
```

This is a backtracking (Armijo) point, as in [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90); every trial has $`\|Ds(t)\| \le t\|D^{-1}g\| \le \Delta`$, since the projection only shortens each component. It is not the generalized Cauchy point of [[CGT88a]](#ref-cgt88a) ((9)-(11)), the first local minimizer of the model along the path inside the trust region; [[BMT90]](#ref-bmt90) (p. 316) note that this choice "is not covered by our theory", and [[CGT00]](#ref-cgt00) (chapter 12) uses a third form, a Goldstein-type condition ((12.2.1)-(12.2.2), p. 453). Each trial costs $`O(n^2)`$ (the model decrease of [section 5.7](#57-the-exact-predicted-reduction)) and no function evaluation. $`t_0`$ uses the whole gradient, including its frozen components, which the projection puts back on their bound. The search uses the radius $`\Delta`$, not $`\min(\Delta, \Delta_L)`$: $`\Delta_L`$ changes only the candidate.

**The number of halvings.** With `mode` 1, if $`d_j \ge \|Je_j\|`$ for every variable that moves, then $`\|JD^{-1}\|^2 \le n`$, and $`-g^\top s(t) \ge \|Ds(t)\|^2/t`$ (the inequality (4.1) of [[Mor88]](#ref-mor88), in the scaled variables). Then

```math
q(s(t)) - q(0) = g^\top s(t) + \tfrac12\|J s(t)\|^2 \le \Bigl(1 - \frac{n t}{2}\Bigr)\, g^\top s(t) ,
```

so the decrease condition holds for every $`t \le 2(1-\mu_0)/n = 1.8/n`$, and the 60 values of $`t`$ are enough unless $`\|D^{-1}g\|`$ is below about $`10^{-18}\, n\Delta`$. When a variable on a bound keeps the provisional $`d_j = 1`$ under a huge column ([section 5.3](#53-the-scaling)), or with `mode` 2, $`\|JD^{-1}\|`$ is not bounded this way, and many more halvings can be needed; the rescaling of the radii can add about $`\log_2 \varrho`$ halvings, where $`\varrho`$ is the product of the rescaling factors so far.

**The last try.** When the 60 values fail, the search tries

```math
\hat t = \min\bigl(t_0,\ 1.8/\hat\beta\bigr), \qquad \hat\beta = \|R\,\Pi^\top D^{-1}\|_F^2 = \|JD^{-1}\|_F^2 \ge \|JD^{-1}\|^2 ,
```

computed from the QR factors in $`O(n^2)`$. By the bound above with $`\hat\beta`$ in place of $`n`$, the decrease condition holds at $`\hat t`$ in exact arithmetic whenever the path moves, so a point that is not stationary always has a Cauchy point, up to rounding. The last try is the second of the two guards.

**No Cauchy point.** The decrease condition holds for every small enough $`t`$ if the path moves, so the search fails only if the path does not move (the gradient is zero on the variables that are not frozen, a stationary point) or by rounding. Then $`s_C = 0`$, and the next stage keeps the candidate without a repair if it decreases the model.

**Without the two guards.** Without the scale-back, `lmpar`'s 10th exit ([`src/lmpar.c` L277-L279](../src/lmpar.c#L277-L279)) can return a long step, and the bound $`\|Ds\| \le c\,\Delta`$ of H1 ([section 9.2](#92-the-hypotheses-of-the-theory)) would become an assumption. Without the last try, the search can fail at a non-stationary point, and the theory would need two assumptions: that a failed search still leaves a step with a positive model decrease, and that it fails only finitely often away from stationarity. Success at every iteration cannot be assumed: near a zero-residual limit reached by Gauss-Newton steps, $`\Delta_k`$ is of the order of $`\|x_{k-1} - x^*\|`$ while $`\|D_k^{-1}g_k\|`$ is of the order of $`\|x_{k-1} - x^*\|^2`$, so the halvings needed grow without bound (for $`f(x) = x + x^2`$ from $`x_0 = 1/2`$, 60 halvings are too few after seven iterations). In practice, the 60 halvings ran out only in the last two steps of a run, except on Bard (MGH 8) with a bound on $`x_1`$, which has no minimizer in the box ([appendix C.1](#c1-the-cauchy-search)).

### 5.9 The repair and the safeguard

**The repair** ([L450-L467 of `lmbc.c`](../src/lmbc.c#L450-L467)). Let $`x_C = x + s_C`$ and $`A_C = \{j : x_{C,j} \in \{\ell_j, u_j\}\}`$, the variables on a bound at the Cauchy point. The candidate step $`\tilde s`$ of [section 5.6](#56-shortening-and-snapping) is replaced by

```math
s^R_j = \begin{cases} s_{C,j} & j \in A_C,\\ \tilde s_j & j \notin A_C , \end{cases}
```

which puts $`x_j + s^R_j`$ on the bound for $`j \in A_C`$, and its model decrease is computed again, exactly. If $`\tilde s`$ already keeps those bounds, $`s^R = \tilde s`$; otherwise the step counts as shortened. The repaired step stays in the box, and every bound active at $`x_C`$ is active at $`x + s^R`$. *Why:* keeping the bounds of the Cauchy point is the hypothesis of the identification theorems [[CGT88a]](#ref-cgt88a) [[BMT90]](#ref-bmt90); rejecting outright a step that leaves one would replace by Cauchy steps many LM steps that reduce the model far more, while the repair keeps them.

**The safeguard** ([L469-L487 of `lmbc.c`](../src/lmbc.c#L469-L487)). The step, repaired or not, is kept only if

```math
q(0) - q(s^R) \;\gt\; 0
\qquad\text{and}\qquad
q(0) - q(s^R) \;\ge\; \kappa\,\bigl(q(0) - q(s_C)\bigr), \quad \kappa = 0.1 ;
```

otherwise $`s_C`$ is taken, and the step counts as shortened. With the decrease condition of $`s_C`$, a kept step has $`q(s) - q(0) \le \kappa\mu_0\, g^\top s_C = 0.01\, g^\top s_C`$. The test has the form of conditions (12) and (155) of [[CGT88a]](#ref-cgt88a), and AA.1b and AA.5 of [[CGT00]](#ref-cgt00), with the backtracking Cauchy point in place of theirs. Near a non-degenerate solution, freezing selects the same variables as the Cauchy step, so the candidate normally needs no repair and passes, and the iteration is MINPACK's.

Without a Cauchy point, the candidate is not repaired, and is kept if it decreases the model. If it does not decrease the model either, the step is zero, its predicted and actual reductions are 0, both radii drop to 0, and MINPACK's tests stop the solver (`ftol` and `xtol` together give `info` 3). `lmbc_step` returns $`\|Ds\|`$ and the scaled predicted reduction and directional derivative of the step, which replace MINPACK's.

### 5.10 The trust-region radii

After the evaluation of $`f(x+s)`$, the ratio test is unchanged ($`\rho \ge 10^{-4}`$), with the exact predicted reduction, and the radii are updated ([L612-L658](../src/lmder.c#L612-L658)). There are two:
- $`\Delta`$, the radius of the theory: it bounds the Cauchy step, and it is the radius of the `xtol` test;
- $`\Delta_L \le \Delta`$, the radius of the LM step only.

With "poor", "good" and the "middle band" as in [section 3.2](#32-minpacks-levenberg-marquardt-iteration), $`s`$ the step taken and $`\tau \in [0.1, 0.5]`$ MINPACK's factor, the radii are updated by

```math
\Delta^+ =
\begin{cases}
\tau\min(\Delta, 10\|Ds\|) & \text{poor step (MINPACK)},\\
\max(\Delta,\ 2\|Ds\|) & \text{good step, shortened},\\
\Delta & \text{good step, not shortened, } \Delta_L \text{ binding},\\
2\|Ds\| & \text{good step, not shortened, not binding (MINPACK)},\\
\Delta & \text{middle band (MINPACK)},
\end{cases}
```

```math
\Delta_L^+ = \min\left(\Delta^+,\
\begin{cases}
\tau\min(\Delta_L, 10\|Ds\|) & \text{poor step},\\
\max(2\|Ds\|,\ \Delta_L/2) & \text{good step, shortened},\\
2\|Ds\| & \text{good step, not shortened, } \Delta_L \text{ binding},\\
\Delta^+ & \text{good step, not shortened, not binding},\\
\Delta_L & \text{middle band}
\end{cases}
\right).
```

The two rules decide their cases in this order (the boxes marked MINPACK keep its rule for $`\Delta`$):

```mermaid
flowchart TD
    S["step s, ratio ρ, parameter λ"] --> P{"ρ ≤ 1/4?"}
    P -- "yes: poor" --> PP["Δ⁺ = τ min(Δ, 10‖Ds‖) (MINPACK)<br/>Δ_L⁺ = min(Δ⁺, τ min(Δ_L, 10‖Ds‖))"]
    P -- no --> G{"λ = 0 or ρ ≥ 3/4?"}
    G -- "no: middle band" --> MB["Δ⁺ = Δ (MINPACK)<br/>Δ_L⁺ = min(Δ⁺, Δ_L)"]
    G -- "yes: good" --> SH{"shortened?"}
    SH -- yes --> GS["Δ⁺ = max(Δ, 2‖Ds‖)<br/>Δ_L⁺ = min(Δ⁺, max(2‖Ds‖, Δ_L/2))"]
    SH -- no --> B{"Δ_L binding?"}
    B -- yes --> GB["Δ⁺ = Δ<br/>Δ_L⁺ = min(Δ⁺, 2‖Ds‖)"]
    B -- no --> GN["Δ⁺ = 2‖Ds‖ (MINPACK)<br/>Δ_L⁺ = Δ⁺<br/>(the only good case that can shrink Δ)"]
```

So $`0 \lt \Delta_L \le \Delta`$ at every iteration, unless a zero step makes both radii 0 (and MINPACK's tests then stop the solver). Both radii are scaled by the same factor when the scaling grows ([section 5.3](#53-the-scaling)). Each departure from MINPACK has a reason:
- **$`\max(\Delta, 2\|Ds\|)`$ after a good shortened step.** The theory requires $`\Delta^+ \ge \Delta`$ after a very successful step ([[Mor88]](#ref-mor88), p. 5; [[CGT88a]](#ref-cgt88a), (21); [[BMT90]](#ref-bmt90), p. 314). After an unshortened step with $`\lambda \gt 0`$ on `lmpar`'s normal exit, $`2\|Dp\| \ge 1.8\Delta`$ is an expansion; a shortened step can be much shorter, and MINPACK's rule would then *shrink* the radius after a good step. Unshortened steps keep MINPACK's rule, so that the radius still shrinks after Gauss-Newton steps near a solution and the `xtol` test can end the iteration, and so that inactive bounds do not change the iteration.
- **$`\Delta`$ kept when $`\Delta_L`$ binds.** Then $`2\|Dp\| \approx 2\Delta_L`$ can be far below $`\Delta`$; keeping $`\Delta`$ is allowed after a successful step ([[BMT90]](#ref-bmt90), p. 314).
- **$`\Delta_L`$.** After a shortened step, cmpfit sets its single radius to $`2\|Ds\|`$, and the smaller radius raises $`\lambda`$, so that the next LM steps fit in the box. With a single radius kept large for the theory, the next LM steps, with $`\lambda \approx 0`$, would point out of the box again, be cut to a tiny $`\alpha`$ and be replaced by Cauchy steps. $`\Delta_L`$ gives the LM step cmpfit's small radius, while $`\Delta`$ keeps the rules of the theory. The floor $`\Delta_L/2`$ lets $`\Delta_L`$ shrink at most by half after each shortened step, so that a series of short steps shrinks it only gradually, and not growing $`\Delta_L`$ in the middle band keeps it from reaching steps that the model cannot predict. A side effect: when $`\Delta_L`$ binds, `lmpar`'s short exits no longer shrink $`\Delta`$.

The rule shrinks $`\Delta`$ after a good unshortened step in two cases: with $`\lambda = 0`$ (MINPACK's own rule), and with $`\lambda \gt 0`$ on one of `lmpar`'s short exits. The companion proof covers both.

### 5.11 The restart

After the radius update ([L660-L673](../src/lmder.c#L660-L673)), if the trial step is rejected ($`\rho \lt 10^{-4}`$) although it decreased the sum of squares (actual and predicted reductions both positive), $`\Delta`$ is at the `xtol` threshold ($`\Delta \le \text{xtol}\cdot\|Dx\|`$), and the `ftol` test does not stop the solver, the trial point is accepted, and $`\Delta`$ and $`\Delta_L`$ are reset to the radii of the first trial at the point just left (at the starting point, after MINPACK's first-iteration cut of the radius to the step length); $`\lambda`$ is not reset, since `lmpar` clamps its starting value to its own bounds. All the stopping tests then apply at the new point: with `maxfev` reached, for example, the solver stops with `info` 5 instead of the `xtol` stop.

*Why:* when the radius reaches the `xtol` threshold through rejected trials, the stop says that the model is inaccurate at every radius above it, not that the iterates converge, and the solver holds a point with a lower sum of squares. Under a Jacobian column that grows without bound at a face, such as that of $`\sqrt{x_j}`$ at $`\ell_j = 0`$, the linear model of a variable a hair inside the bound can overestimate the decrease by a factor $`10^4`$ at every radius above that threshold, while the step still decreases $`\|f\|`$; the point it reaches, farther from the face, has a moderate column.

The number of restarts is bounded only by `maxfev`: each one costs an evaluation and strictly lowers the sum of squares, but with `ftol` = 0, steps that lower it by a rounding error near a minimizer could restart until `maxfev`, where MINPACK would stop with `info` 2. The restart needs `xtol` > 0, so it changes only runs that the `xtol` test would end: the method without stopping tests, which the convergence theory is about, never restarts.

### 5.12 The stopping tests

When a step is accepted ([L675-L703](../src/lmder.c#L675-L703)), it is kept in `wab + n` for the rescaling of [section 5.3](#53-the-scaling), and the norm $`\|Dx\|`$ of the `xtol` test is computed. With `mode` 1, the `xtol` test (`info` 2 or 3) and the `info` 7 test become

```math
\Delta \le \text{xtol}\cdot\|Dx\|_{\ne 1}, \qquad \Delta \le \varepsilon\,\|Dx\|_{\ne 1}, \qquad
\|Dx\|_{\ne 1} = \Bigl(\sum_{j:\ d_j \ne 1} d_j^2 x_j^2\Bigr)^{1/2} ,
```

which leave out the variables whose $`d_j`$ is exactly 1: the provisional scale of a variable that started on a bound (or of a zero column, as in MINPACK), as long as its column norm has not exceeded 1. The initial $`\Delta = \text{factor}\cdot\|Dx\|`$ uses the whole norm. *Why:* on HS25 from its standard start, $`x_1 = 100`$ sits on its bound with $`d_1 = 1`$, so $`\|Dx\| \approx 100`$ came from $`x_1`$ alone, and the test would stop the solver after one Gauss-Newton step, far from the solution; `info` 7 uses the same norm, so that "`xtol` is too small" cannot be reported before the `xtol` test itself could fire. Leaving terms out can only delay an `xtol` stop. A variable whose column norm stays at most 1 is left out for the whole run; if every $`d_j`$ is 1, $`\|Dx\|_{\ne 1} = 0`$, and neither test fires unless the radius drops to 0, so the run ends on `ftol`, `gtol`, a zero residual or `maxfev`. With `mode` 2, and without bounds, the tests are MINPACK's ([L705-L718](../src/lmder.c#L705-L718)). cmpfit leaves out of its $`\|Dx\|`$ only the parameters the user fixed.

### 5.13 `lmstr_bc`

[`lmstr`](../src/lmstr.c) does not store $`J`$: it builds the triangular factor $`R`$ one Jacobian row at a time with [`rwupdt`](../src/rwupdt.c). If $`J = QR`$, zeroing column $`j`$ of $`J`$ only zeroes column $`j`$ of $`R`$, which stays triangular. So [`lmstr_bc`](../src/lmstr.c) builds $`R`$ exactly as `lmstr` does, computes the gradient as $`g = R^\top(Q^\top f)`$, zeroes the frozen columns of $`R`$ ([`src/lmstr.c` L317-L350](../src/lmstr.c#L317-L349)), and lets `lmstr`'s existing rank-deficient path ([`qrfac`](../src/qrfac.c) with pivoting) handle the zero diagonal. The rest is the iteration of [`lmder_bc`](../src/lmder.c), with the same blocks in `lmstrcore`.

## 6. Parameters

The stages of [section 5](#5-the-stages-of-an-iteration) use a few constants of their own, besides MINPACK's, which are unchanged (the acceptance threshold $`10^{-4}`$, the bounds $`1/4`$ and $`3/4`$ on $`\rho`$, the shrink factor $`\tau \in [0.1, 0.5]`$ and the factor 2 of the radius growth). None is a user argument. The table lists them with their role and the reason for their value (no numerical results).

| Constant | Value | Code | Role | Why this value |
|---|---|---|---|---|
| $`\kappa`$ | 0.1 | [`lmbc.c` L469-L487](../src/lmbc.c#L469-L487) | fraction of the Cauchy decrease that a kept step must reach ([section 5.9](#59-the-repair-and-the-safeguard)) | any fixed fraction in $`(0, 1)`$ gives the theory; 0.1 keeps most repaired LM steps |
| $`\mu_0`$ | 0.1 | [`lmbc.c` L105-L172](../src/lmbc.c#L105-L172) | the Armijo constant of the Cauchy search ([section 5.8](#58-the-cauchy-step)) | a standard value; it sets the last-try constant |
| `LMBC_PMAX` | 1.1 | [`cminpackP.h` L129](../src/cminpackP.h#L129) | the scale-back of a long LM step ([section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back)) | `lmpar`'s own bound on every exit but the 10th |
| `LMBC_MAXHALF` | 60 | [`lmbc.c` L97-L99](../src/lmbc.c#L97-L99) | the halvings of the Cauchy search | $`2^{-60} \approx 10^{-18}`$: enough whenever $`\lVert JD^{-1}\rVert ^2 \le n`$ and $`\lVert D^{-1}g\rVert `$ is not tiny |
| `LMBC_LASTT` | 1.8 | [`lmbc.c` L101-L103](../src/lmbc.c#L101-L103) | the last try $`\hat t = \min(t_0, 1.8/\hat\beta)`$ | $`2(1 - \mu_0)`$, the largest $`t\hat\beta`$ for which the decrease condition is proved |
| snapping tolerance | $`\varepsilon\max(\lvert\text{bound}\rvert, \lvert x_j\rvert)`$ | [`lmbc.c` L420-L442](../src/lmbc.c#L420-L442) | snap a point within rounding of a bound onto it ([section 5.6](#56-shortening-and-snapping)) | relative to the bound and to $`x_j`$, so that a bound at 0 snaps, but 0 for a variable leaving a bound at 0 |
| $`\Delta_L`$ floor | $`\Delta_L/2`$ | [L612-L658](../src/lmder.c#L612-L658) | the smallest $`\Delta_L^+`$ after a good shortened step ([section 5.10](#510-the-trust-region-radii)) | lets $`\Delta_L`$ follow short steps, at most halving it per step |
| provisional scale | 1 | [L366-L382](../src/lmder.c#L366-L382) | $`d_j`$ of a variable that starts on a bound ([section 5.3](#53-the-scaling)) | MINPACK's value for a zero column |
| retry threshold | $`10\,\varepsilon\max_k\lvert f_k\rvert`$, for $`\lvert x_j\rvert \lt 1`$ | [`lmdif.c` L288-L359](../src/lmdif.c#L288-L359) | a difference column that is rounding noise is computed again ([section 5.1](#51-the-jacobian-of-lmdif_bc)) | ten rounding errors of the largest residual |
| fixing-rule limit | $`n \le 2/\varepsilon`$ | [`lmbc.c` L316-L397](../src/lmbc.c#L316-L397) | the largest $`n`$ for which the fixing rule runs ([section 5.5](#55-the-fixing-rule)) | the largest integer that a real holds exactly, with its neighbours |

The restart of [section 5.11](#511-the-restart) has no constant of its own: it uses the `xtol` threshold and the `ftol` test of the user.

## 7. Edge cases

The stages of [section 5](#5-the-stages-of-an-iteration) assume a box with some finite bound, a starting point inside it and a finite Jacobian. This section lists what the solvers do at the edges of those assumptions.

**No finite bound.** When both bound arrays are `NULL`, or contain only infinite elements, the `_bc` functions call the iteration of `lmdif`, `lmder` or `lmstr` without bounds, and their results, including `nfev` and `njev`, are bit-identical (the tests check this). `lmdif`, `lmder` and `lmstr` themselves run the same operations as before the bounded code was added, and share their iteration with it: with clang, and with gcc and `-ffp-contract=off`, the outputs of the existing tests are byte-identical to those of the code before the change. With gcc's default multiply-add contraction, a few driver outputs differ in the last digits and a few iteration counts of the hardest driver problems, because the added code changes how gcc contracts the shared multiply-adds in `lmcore`; other compiler differences already cause such changes, and the cross-check of the drivers tolerates them.

**One-sided and partial bounds.** Either array may be `NULL` for no bound on that side, and an element may be `-HUGE_VAL` or `HUGE_VAL` (or `-INFINITY`, `INFINITY`) for no bound on one variable.

**Equal bounds.** $`\ell_j = u_j`$ keeps $`x_j`$ constant: it is frozen at every iteration ([section 5.2](#52-freezing)), and `lmdif_bc` spends no evaluation on its column ([section 5.1](#51-the-jacobian-of-lmdif_bc)). Its variance reported by `covar` is 0.

**Invalid input.** The solvers return `info` 0, without any call to the function and with `nfev` (and `njev`) set to 0, if some $`x_j`$ is not in $`[\ell_j, u_j]`$, which also rejects $`\ell_j \gt u_j`$ and NaN bounds (and a NaN in $`x`$, when a bound array is given), or if `wab` is `NULL` and some bound is finite ([`lmbc_check`](../src/lmbc.c#L12-L33)). A starting point outside the box is an error rather than clamped, so that a bug in the caller is not hidden.

**A start on a bound.** A variable that starts on a bound gets the provisional scale 1 with `mode` 1 ([section 5.3](#53-the-scaling)), is frozen if the gradient pushes it outward, and leaves the bound if the LM step or the Cauchy step moves it inward. Combustion (problem 6) starts with every variable on its lower bound.

**Non-finite values.** A NaN or infinite function value at the start, or a non-finite gradient or Jacobian at any iterate (also a column on a bound, which is checked before freezing zeroes it), stops the C solvers with `info` 0, unless the residual is zero, where they return the usual code of convergence. A non-finite value at a trial point is a failed step: its actual reduction is negative, and the poor-step rule shrinks both radii as for a large value. The solver does not use a non-finite derivative: a NaN has no sign, and an infinite slope into the box leaves no finite step. The f2c versions, like FORTRAN MINPACK, do not check.

**The Jacobian on the faces of the box.** The function is never evaluated outside the box, but the iterates can be exactly on a bound, so the Jacobian must be finite there. For $`\sqrt{x_j}`$ with $`\ell_j = 0`$, a derivative with a moderate cap, such as $`1/(2\sqrt{\max(x_j, \sqrt\varepsilon)})`$, as [`tlmbcc`](../examples/tlmbcc.c) uses, is the derivative at $`\sqrt\varepsilon`$, $`1/(2\varepsilon^{1/4})`$, below $`x_j = \sqrt\varepsilon`$. `lmdif_bc` needs no cap: its forward differences stay in the box, and for $`\sqrt{x_j}`$ at 0 they are finite, $`1/\sqrt h`$.

**A box narrower than the difference step.** `lmdif_bc` then takes the difference to the farther bound ([section 5.1](#51-the-jacobian-of-lmdif_bc)); problem 10 tests it, with a box of width $`\sqrt\varepsilon/5`$.

**A bound within rounding of the start.** The first step can be cut to a rounding error (problem 9, with a bound $`100\,\varepsilon`$ from the start); the first-iteration radius uses the length of the LM step before shortening, so that the `xtol` test does not stop the solver there ([section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back)).

**No Cauchy point, and a zero step.** At a stationary point, or by rounding, the Cauchy search finds no point; the candidate is then kept if it decreases the model, and otherwise the step is zero, both radii drop to 0, and MINPACK's tests stop the solver with `info` 3 ([section 5.9](#59-the-repair-and-the-safeguard)).

**Every scale provisional.** With `mode` 1, if every $`d_j`$ stays 1, the `xtol` and `info` 7 tests never fire unless the radius drops to 0 ([section 5.12](#512-the-stopping-tests)).

**Large $`n`$ in half precision.** For $`n \gt 2/\varepsilon`$ (2048 in half precision), the fixing rule is replaced by zeroing the outward components ([section 5.5](#55-the-fixing-rule)).

## 8. Cost

The bounded stages add work to each iteration, but no function evaluation, except for the retried difference columns of `lmdif_bc`. With $`n`$ variables and $`m`$ residuals, MINPACK's iteration costs $`O(mn^2)`$ operations per new point (the QR factorization) and one `lmpar` call plus one function evaluation per trial step. The bounded solvers add, per new point, the gradient $`J^\top f`$ ($`O(mn)`$; $`O(n^2)`$ in `lmstr_bc`, from $`R`$), the freezing and the scaling rules ($`O(n)`$), and, per trial step:
- the exact model decrease of each step considered, $`O(n^2)`$, done for the candidate, for the repaired step and for every trial of the Cauchy search;
- the Cauchy search: at most 61 trials (60 halvings and the last try), each $`O(n^2)`$, plus $`O(n^2)`$ for $`\hat\beta`$ when the last try runs;
- the fixing rule: at most $`n`$ rounds, each with one `lmpar` call and $`O(n^2)`$ operations per column moved out of place and back; the round $`r`$ moves at most $`r`$ columns, so the worst case is $`n`$ `lmpar` calls and $`O(n^4)`$ operations;
- the shortening, the snapping and the repair, $`O(n)`$.

So the worst case per trial step is $`n + 1`$ `lmpar` calls and $`O(n^4)`$ operations, against MINPACK's one `lmpar` call; the number of fixing rounds was not measured, and the per-iteration cost of the Cauchy search was not timed. The function evaluations per trial are MINPACK's: one, plus, for `lmdif_bc`, the $`n`$ evaluations of a difference Jacobian at each new point and at most one retry per column, so at most $`2n`$. The memory is the work array `wab` of $`3n`$ reals, and the short forms need $`8n + m`$ reals of work space instead of $`5n + m`$ ($`mn + 8n + m`$ instead of $`mn + 5n + m`$ for `lmdif1_bc`).

Bounds that are not active at the solution still change the path, since they can be hit on the way and since the safeguard can replace an LM step even when no bound is active. A probe measured that cost on the 28 MGH problems of [`ssq.data`](../examples/testdata/ssq.data), from $`x_0`$, $`10\,x_0`$ and $`100\,x_0`$ (84 runs), with the long forms, `ftol` = `xtol` = $`\sqrt\varepsilon`$, `gtol` = 0, `factor` 100, `mode` 1 and `maxfev` = $`100(n+1)`$ ($`200(n+1)`$ with differences), and bounds $`10(1 + |v|)`$ outside both the start and the unbounded solution $`v`$, on each side; it was run once, in double precision with Apple clang `-O3` on arm64, with a driver that is not in the repository:

| Total cost over the 84 runs (evaluations, lower is better) | Without bounds | With inactive bounds | Runs bit-identical to the unbounded run (of 84, no direction) |
|---|---|---|---|
| [`lmder`](../src/lmder.c) / [`lmder_bc`](../src/lmder.c) | 35732 | 34770 | 18 |
| [`lmdif`](../src/lmdif.c) / [`lmdif_bc`](../src/lmdif.c) | 24850 | 23166 | 11 |

The bounded runs cost 2.7% and 6.8% less in total, and end at a higher $`\|f\|`$ than the unbounded run (by more than a relative $`10^{-6}`$) in 9 runs and at a lower one in 3 with `lmder_bc`, and in 9 and 8 runs with `lmdif_bc`; the changed runs are mostly on Brown almost-linear, Chebyquad, Brown and Dennis and Watson (MGH 16, 15, 14 and 11), ending in another basin or a few digits apart.

## 9. Convergence

The rules of [section 5](#5-the-stages-of-an-iteration) were chosen so that the convergence theory of trust-region methods with bounds applies to them. This section recalls what is known for MINPACK, states the hypotheses of that theory and how the method meets them, summarizes what the companion proof gives, compares it with the published theorems, and lists what is not covered.

### 9.1 What is known for MINPACK

[[Mor78]](#ref-mor78) (Theorem, p. 113) states, for $`f`$ continuously differentiable, that the iterates of its Algorithm (7.1), an idealization of MINPACK's iteration, satisfy

```math
\liminf_{k\to\infty} \|(J_k D_k^{-1})^\top f_k\| = 0 ,
```

which becomes $`\liminf \|J_k^\top f_k\| = 0`$ if $`J`$ is bounded, and a full limit if $`J`$ is uniformly continuous. The proof is "presented elsewhere". Algorithm (7.1) assumes the two-sided bound of [`lmpar`](../src/lmpar.c)'s normal exit whenever $`\lambda \gt 0`$, a poor-step radius in $`[\Delta/10, \Delta/2]`$, and $`\Delta^+ = 2\|Dp\|`$ after a good step, as in MINPACK; with $`\lambda \gt 0`$, $`2\|Dp\| \ge 1.8\Delta`$ is then an expansion. Shortened steps break that, which is why the bounded method needs a theory of its own.

### 9.2 The hypotheses of the theory

The trust-region methods with bounds of [section 2.4](#24-trust-regions-with-a-cauchy-point), analysed by [[CGT88a]](#ref-cgt88a) (bounds and diagonal scaling), [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90) (convex sets), [[CGST93]](#ref-cgst93) (also scaled norms and inexact gradients) and [[CGT00]](#ref-cgt00) (chapter 12), require, at every iteration:
- **(H1)** a step in the box, with $`\|Ds\| \le c\,\Delta`$ for a fixed $`c`$;
- **(H2)** a model decrease at least a fixed fraction of that of a Cauchy step, which each reference defines in its own way;
- **(H3)** the ratio test with the model decrease of the step actually taken;
- **(H4)** a radius update within fixed bounds, with $`\Delta^+ \ge \Delta`$ after very successful steps;
- **(H5)** model Hessians that stay bounded, and a scaling bounded below and above;
- **(H6)**, for the identification of the active bounds only: the step keeps the bounds active at the Cauchy point.

Under H1 to H5, every limit point is stationary ([[BMT90]](#ref-bmt90), Theorem 5.4; [[CGT00]](#ref-cgt00), p. 459), and the whole sequence converges to an isolated limit point under a rank condition there ([[BMT90]](#ref-bmt90), Theorem 6.5). With H6 and more, the bounds active at a non-degenerate limit point are identified after finitely many iterations ([[CGT88a]](#ref-cgt88a), Theorem 14; [[CGT00]](#ref-cgt00), Theorem 12.3.8; [[BMT90]](#ref-bmt90), Theorem 7.2); [[BM88]](#ref-bm88) (Corollary 3.6) show why some rule such as H6 is needed, since identification is equivalent to the projected gradient tending to zero, which global convergence alone does not give.

The method meets these hypotheses as follows:
- **H1:** the scale-back gives $`\|Dp\| \le 1.1\min(\Delta, \Delta_L)`$ on every exit of `lmpar`, and for every step recomputed by the fixing rule; shortening only reduces $`\|Ds\|`$; $`\|Ds_C\| \le \Delta`$; and a repaired step takes each component from one of the two, so $`\|Ds\| \le \sqrt{1.1^2 + 1}\,\Delta \approx 1.49\,\Delta`$.
- **H2:** the safeguard, with $`\kappa = 0.1`$ against the backtracking Cauchy step at the full radius $`\Delta`$, made to exist at every non-stationary point by the last try.
- **H3:** the exact predicted reduction, which corrects cmpfit.
- **H4:** the radius rules of [section 5.10](#510-the-trust-region-radii), apart from the two cases where $`\Delta`$ shrinks after a good unshortened step; $`\Delta_L`$ changes only the trial step, which the safeguard then tests against the Cauchy step at $`\Delta`$.
- **H5:** with `mode` 1, $`d_j \ge \|Je_j\|`$ for the variables that move, so $`\|JD^{-1}\|^2 \le n`$, and $`D`$ is bounded below since it never decreases; it is bounded above if $`J`$ is bounded on the level set. The rescaling makes the method that of the scaling $`D_k/\varrho_k`$, with $`1 \le \varrho_k \le \prod_j d_j^{\max}/d_{j,0}`$: bounded, but with constants that can be huge and a scaling no longer monotone.
- **H6:** the repair keeps it exactly, whenever there is a Cauchy point.

### 9.3 What the proof gives

The companion document [Global convergence of the bounded solvers](box-constraints-proof.md) proves directly, rather than by reduction to a published theorem, the following for [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c), in `mode` 1 or 2, run without the stopping tests:
- **Theorem.** If $`f`$ is continuously differentiable on an open set containing the box and the level set $`\{x : \phi(x) \le \phi(x_0)\}`$ in the box is bounded, then in exact arithmetic the solver either stops at a stationary point, or the stationarity measure $`\|P(x_k - g_k) - x_k\|`$ tends to 0. So every limit point is stationary.
- **Corollary.** If, in addition, $`x^*`$ is an isolated limit point where $`J(x^*)w \ne 0`$ for every nonzero $`w`$ tangent to the box with $`g(x^*)^\top w = 0`$ (for example, $`J(x^*)`$ of full rank), the whole sequence converges to $`x^*`$ (the condition (6.4) of [[BMT90]](#ref-bmt90), Theorem 6.5).

The proof covers what the published theorems leave open for this method: the start of the Cauchy search at the trust-region boundary, the rescaling, the radius shrinking after a good step with $`\lambda = 0`$ or on `lmpar`'s short exits (every $`\lambda \gt 0`$ that `lmpar` returns is bounded, so its steps are not short once the radius is small), the two guards, and the steps recomputed by the fixing rule, which are Levenberg-Marquardt steps of a reduced problem.

### 9.4 Comparison with the published theorems

**Why the proof is direct.** Theorem 5.4 of [[BMT90]](#ref-bmt90) (pp. 325-326) gives the conclusion sought, but needs its conditions (3.5)-(3.8) (pp. 315-316) at every iteration for the projected path $`P(x_k - \alpha\nabla\phi(x_k))`$ of one fixed inner product; its remark on scaling (pp. 316-317) changes the norms in these conditions, not the path. The Cauchy path of the method, $`P(x_k - tD_k^{-2}g_k)`$, is that path in the variables $`y = D_kx`$, which change with $`k`$. Moreover, a backtracking search that starts at the trust-region boundary does not establish the conditions (3.6)-(3.7) at every iteration, and MINPACK's radius rule departs from that of [[BMT90]](#ref-bmt90) after a Gauss-Newton step. [[CGT88a]](#ref-cgt88a) allow the scaled path ((7), p. 435), but for their generalized Cauchy point ((9)-(13), pp. 435-436), and [[BMT90]](#ref-bmt90) (p. 316) note that this choice is not covered by their theory. The conclusion of the theorem is that of Theorem 5.4 of [[BMT90]](#ref-bmt90), every limit point stationary; with a bounded level set, it is equivalent to $`\lim\chi(x_k) = 0`$, where $`\chi`$ is the stationarity measure, the form of Theorem 11 of [[CGT88a]](#ref-cgt88a) (p. 450).

**The hypotheses against the published ones.** The proof needs no assumption for three departures from the published theorems: the start of the Cauchy search at the boundary $`t_0`$, the radius shrinking after a very successful Gauss-Newton step, and the radius shrinking after a very successful step on the other exits of [`lmpar`](../src/lmpar.c). Hypothesis by hypothesis:
- **H1.** Every step except a repaired one has $`\|Ds\| \le 1.1\,\Delta`$; a repaired step, whose LM part may be recomputed by the fixing rule, has $`\|Ds\| \le \mu_2\Delta`$ with $`\mu_2 = \sqrt{1 + 1.1^2} \approx 1.49`$, the constant of (3.8) of [[BMT90]](#ref-bmt90) (p. 316). The largest $`\|Ds\|/\Delta`$ of a repaired step measured was 1.093 ([appendix C.1](#c1-the-cauchy-search)).
- **H2.** The safeguard enforces it with $`\kappa = 0.1`$ against the backtracking point. In the variables $`y = Dx`$, the search satisfies conditions of the form of (3.5) of [[BMT90]](#ref-bmt90) (p. 315), with the constant $`\mu_0 = 0.1`$ of its decrease condition and the length bound $`\|Ds_C\| \le \Delta`$: the decrease and length parts of condition (3.3) of [[Mor88]](#ref-mor88) (p. 6). If at least one halving occurred, the failed value $`2t_C`$ has $`q(s(2t_C)) - q(0) \gt \mu_0\, g^\top s(2t_C) \gt (1-\mu_0)\, g^\top s(2t_C)`$, so (3.6)-(3.7) of [[BMT90]](#ref-bmt90), and (3.4) of [[Mor88]](#ref-mor88), hold with their constant $`\gamma_2 = 1/2`$ and their trial value $`\tilde\alpha = 2t_C`$. If $`t_C = t_0`$, (3.7) holds with $`\tilde\alpha = t_0`$ exactly when $`\|Ds(t_0)\| \ge \mu_1\Delta`$, where $`\mu_1`$ is the constant of their (3.7); when the projection cuts $`Ds(t_0)`$ below that, or when the last try is accepted, the case is open. The proof uses a weaker property, which holds in every case.
- **H3** holds: the predicted reduction is exact for the step taken ([section 5.7](#57-the-exact-predicted-reduction)).
- **H4.** Against the rule of [[BMT90]](#ref-bmt90) (p. 314) in the scaled norm, with $`\eta_1 = 10^{-4}`$, $`\eta_2 = 3/4`$, $`\sigma_1 = 0.1/\mu_2`$, $`\sigma_2 = 1/2`$ and $`\sigma_3 = 2\mu_2`$, and using $`\Delta_{k+1} \ge \min(0.1\Delta_k, \|D_ks_k\|)`$: after a poor step ($`\rho_k \le 1/4`$), $`\Delta_{k+1} \in [\sigma_1\|D_ks_k\|, \sigma_2\Delta_k]`$, the variation that [[BMT90]](#ref-bmt90) allow for $`\rho_k \le \eta_2`$ (printed with $`\sigma_1\Delta_k`$ as its upper end, p. 314, and used with $`\sigma_1\|s_k\| \le \Delta_{k+1}`$ in the proof of their Theorem 5.3, p. 323). For $`1/4 \lt \rho_k \lt 3/4`$, every value of [section 5.10](#510-the-trust-region-radii) is in $`[\sigma_1\|D_ks_k\|, \sigma_3\Delta_k]`$. For $`\rho_k \ge 3/4`$, $`\Delta_{k+1} \in [\Delta_k, \sigma_3\Delta_k]`$, as [[BMT90]](#ref-bmt90) require, except after a Gauss-Newton step; keeping $`\Delta`$ when $`\Delta_L`$ binds is what keeps the binding case in this interval. The rules of [[Mor88]](#ref-mor88) (p. 5), of [[CGT88a]](#ref-cgt88a) ((21)-(24), p. 437), on which its identification theorem rests, and of Algorithm 12.2.1 of [[CGT00]](#ref-cgt00) (step 4, p. 452) are stricter: $`\Delta^+ \le \Delta`$ in the middle band, and, in [[CGT88a]](#ref-cgt88a) and [[CGT00]](#ref-cgt00), a lower bound that is a fixed fraction of $`\Delta`$ after every step. MINPACK's rules depart from these: after a short poor step, $`\Delta^+`$ can be much smaller than $`0.1\Delta`$, and with $`\lambda = 0`$, $`\Delta^+ = 2\|Dp\|`$ can be anywhere in $`(0, 2.2\Delta]`$. With `mode` 1, the rescaling multiplies $`\Delta`$ by a factor of at least 1, which the proof reduces to a change of scaling under which the radius follows the rules above.
- **H5.** The model Hessian in the scaled variables is $`D^{-1}J^\top JD^{-1}`$. With `mode` 1, its norm is at most $`\|JD^{-1}\|_F^2 \le n`$ without assuming $`J`$ bounded (AS.4 of [[CGT88a]](#ref-cgt88a), p. 438), except for a variable on a bound, whose $`d_j`$ is not updated, while it stays there; that case needs $`J`$ bounded on the level set. Under the rescaling, the scaling of the equivalent run is bounded above and below, with constants worse by the factor $`\prod_j d_j^{\max}/d_{j,0}`$, which can be huge (on HS25, at least $`2.9 \cdot 10^8`$), and not monotone. [[CGT88a]](#ref-cgt88a) allow any nonsingular diagonal $`D_k`$ with $`\|D_k^{-1}\|`$ (AS.3, p. 437) and $`\|D_k\|`$ (AS.5, p. 449) bounded, with the same scaled path, but for their own Cauchy point; [[BMT90]](#ref-bmt90) (pp. 316-317) allow bounded $`D_k`$ and $`D_k^{-1}`$ in the norms, but keep the unscaled path.
- **H6.** The repair enforces it exactly: in exact arithmetic, at a non-stationary point, every bound active at the Cauchy point is active at $`x + s`$, since a kept step either is the Cauchy step or takes its components on $`A_C`$. It is (6.7) of [[BMT90]](#ref-bmt90) (p. 330), (155) of [[CGT88a]](#ref-cgt88a) (p. 451) and AA.5 of [[CGT00]](#ref-cgt00) (p. 461), with the backtracking point in place of theirs, and a hypothesis of their identification results. Theorem 6.6 and Corollary 6.7 of [[BMT90]](#ref-bmt90) (pp. 330-331) replace (6.5) by (6.7) and assume a non-degenerate $`x^*`$; with (6.5) available, Theorem 6.5 is enough, and does not need non-degeneracy, as [[BMT90]](#ref-bmt90) note after Corollary 6.7 (p. 331).

### 9.5 What is not covered

- **Identification of the active bounds.** The method keeps H6, but no identification theorem has been checked for it: [[CGT88a]](#ref-cgt88a), Theorem 14 (p. 453) and [[CGT00]](#ref-cgt00), Theorem 12.3.8 assume their own Cauchy point and radius rule, $`f`$ twice continuously differentiable, a compact level set with a nonempty interior and strict complementarity at every limit point ([[BMT90]](#ref-bmt90), p. 309, also report a gap in the proof of Theorem 14, filled in a later note that was not checked). [[BMT90]](#ref-bmt90), Theorem 7.2 (p. 332) fits the backtracking Cauchy point, but assumes that the iterates converge to a non-degenerate point and a model accuracy condition, (5.3) (p. 322), that the Gauss-Newton model meets when $`\sum_i f_i \nabla^2 f_i`$ vanishes on the limiting step directions (zero or linear residuals); its proof also goes through Theorem 5.5 and its unscaled Cauchy point (pp. 321, 326), which has not been redone for the scaled backtracking point with $`D_k`$ changing. $`\lim\chi(x_k) = 0`$ does not give identification: by Corollary 3.6 of [[BM88]](#ref-bm88) (p. 1207), at a non-degenerate limit, identification is equivalent to the projected gradient tending to 0, and its norm is only lower semicontinuous ([[BMT90]](#ref-bmt90), Lemma 2.1 (c), p. 310), while $`\chi`$ is continuous. **Degenerate limit points** (a zero gradient component on an active bound) may not be identified [[BM88]](#ref-bm88). Once the active bounds are identified, every step stays on the face of the solution, and the iteration is MINPACK's on the free variables: quadratic for zero residuals, linear otherwise (an observation, not a theorem).
- **[`lmdif_bc`](../src/lmdif.c).** The theorems assume exact gradients, or gradient errors of order $`\Delta`$ ([[CGST93]](#ref-cgst93), (2.13)); the derivative-free theory for convex constraints [[CKPRS13]](#ref-ckprs13) likewise needs models whose gradient error is of order $`\Delta`$ (neither paper was at hand: not verified). The forward differences of `lmdif_bc` have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so the results apply to it only approximately, as for the unbounded [`lmdif`](../src/lmdif.c).
- **Floating point.** The snapping tolerance, and a Cauchy search that fails by rounding (then the candidate is kept without a repair if it decreases the model), are outside the proof.
- **Where the solver stops.** The theorem is about the infinite sequence. MINPACK's `ftol` and `xtol` tests (`info` 1 to 3) can stop the iteration far from stationarity: with blocked steps, with huge Jacobians on a face, or with large residuals (Freudenstein-Roth, MGH 7). The restart of [section 5.11](#511-the-restart), which replaces some `xtol` stops, accepts a step with $`\rho \lt 10^{-4}`$ and resets the radii, outside H3 and H4, but only when `xtol` > 0, where the theorem does not apply anyway. Each restart strictly lowers the sum of squares and costs a function evaluation, so the iterates stay in the level set, the restarts cannot cycle, and `maxfev` bounds their number.
- **Rates**, and whole-sequence convergence without an isolated limit point.

## 10. Evaluation

The theory of [section 9](#9-convergence) says nothing about where the solver stops in floating point, or at what cost. This section describes the tests that check the guarantees in every precision, the sets of hard problems and the success criterion used for measurements, and the comparison with other solvers.

### 10.1 The test program `tlmbcc`

[`examples/tlmbcc.c`](../examples/tlmbcc.c) is a self-checking test, run in every precision (`stlmbcc`, `tlmbcc`, `ldtlmbcc`, and the C++ `half` build) by CTest and by the Makefile's `check` target. It prints one line per run, with its calls of the user's callback, $`\|f\|`$ and the stationarity measure, and fails if any check fails. It has four parts.

**Part 1: API tests.** On Rosenbrock and HATFLDC, with `NULL` bounds and with infinite bounds, the six bounded functions give bit-identical `x`, `fvec` and `info` (and `nfev`, `njev` for the long forms) to the unbounded functions. Invalid input ($`\ell_j \gt u_j`$, NaN in `lb`, `ub` or `x`, $`x`$ outside the box, also with one bound array `NULL`, and for the long forms a `NULL` `wab` with a finite bound) gives `info` 0 without any call of the function, and one-sided bounds work. [`lmdif_bc`](../src/lmdif.c) on HATFLDC with equal bounds on $`x_3`$ keeps $`x_3 = 1`$, converges, and its `nfev` equals the number of calls.

**Part 2: the bound-constrained problems** of [section 3.4](#34-the-test-problems). Each problem runs with [`lmder1_bc`](../src/lmder1.c) (analytic Jacobian), [`lmdif1_bc`](../src/lmdif1.c) (finite differences) and [`lmstr1_bc`](../src/lmstr1.c) (analytic Jacobian, one row at a time); HATFLDB, HS25, DECONVB and the heart dipole also run with the long forms and `mode` 2 ($`D = I`$). A run passes if:
- `info` is between 1 and 4;
- $`x`$ is in the box, exactly, and the function is never called with an $`x`$ outside the box (the callback records it);
- $`x`$ is stationary: $`\|P(x - g) - x\|_\infty \le \varepsilon^{1/4}\,(1 + \|g\|_\infty)`$. The `ftol` test, with a tolerance of about $`\sqrt{\varepsilon}`$, stops nonzero-residual problems with a gradient of order $`\varepsilon^{1/4}`$, hence that tolerance;
- $`x`$ matches the solution, where it is known: $`|x_j - x^*_j| \le 10\sqrt{\varepsilon}\,(1 + |x^*_j|)`$, or $`10^{-5}`$ for HATFLDB and $`10^{-4}`$ for combustion, whose solutions are published to 6 and 4 digits. For GENROSEB and the Moré-Toraldo problems, which have a nonzero residual and a solution known to more digits than the solvers reach, the tolerance is $`\sqrt{\mathrm{tol}}\,(1 + |x^*_j|)`$, where `tol` is the tolerance of the runs: the `ftol` test stops them with a gradient of order $`\sqrt{\mathrm{tol}}`$, so $`x`$ is that far from $`x^*`$;
- for `lmstr1_bc`, $`\|f\|`$ is within a relative $`10^{-6}`$ plus $`10\varepsilon\,(1 + \|f(x_0)\|)`$ of the $`\|f\|`$ reached by `lmder1_bc` on the same problem; the last term is the rounding level of a zero residual whose terms are of the order of $`\|f(x_0)\|`$ (40 for the propane problem).

The analytic Jacobians are also checked against central differences, to catch errors in the test itself (except that of problem 17, which is the matrix the residuals are computed with). Problems 18 to 24 were also checked, at their start and at a second point, against independent transcriptions in Python, made from the same sources: $`f`$ agrees to $`2 \cdot 10^{-16}`$ relative, and the analytic Jacobians agree with central differences to $`3 \cdot 10^{-9}`$ ($`4 \cdot 10^{-6}`$ on Brown badly scaled, rounding error with residuals of $`10^6`$). Several of them have no unique solution or end at a local minimizer, so their runs check less than the list above (no numerical columns; "all" is the list above; `tol` is the tolerance of the runs):

| Problem | Checks | Why |
|---|---|---|
| 18, DECONVB, `mode` 1 and 2 | the guarantees, stationarity, and, in double precision and with the long doubles, $`\lVert f\rVert  \le 1.2 \cdot 10^{-7}`$ instead of $`x^*`$ | the solution is not unique; single precision cannot reach that $`\lVert f\rVert `$; the stationarity gate has no worst-case bound, and its margin is empirical |
| 19, LINVERSE | all, with stationarity $`\le 30\sqrt{\mathrm{tol}}`$, and $`\lVert f\rVert  \le \sqrt 6\,(1 + 100\,\mathrm{tol})`$ instead of $`x^*`$ | nearly degenerate: the `ftol` test stops with a gradient of order $`\sqrt{\mathrm{tol}}\,\lVert f\rVert \,\lVert J\rVert `$, a stationarity of up to $`9 \cdot 10^{-4}`$ with `lmdif1_bc` in double precision and $`8 \cdot 10^{-3}`$ in single precision, where $`\lVert f\rVert `$ exceeds $`\sqrt 6`$ by up to $`7 \cdot 10^{-6}`$ |
| 20, heart dipole, set 1, `mode` 1 | all, with $`x^*`$ | |
| 20, heart dipole, set 1, `mode` 2, and set 3 | the guarantees, and $`\lVert f\rVert `$ at most that of the point reached, 0.1020461 (set 1) or 0.1007859 (set 3), times $`1 + 100\,\mathrm{tol}`$ | a stationary point on bounds, or a local minimizer ($`x_1 = 0`$ and $`x_5`$ or $`x_7`$ at $`-20`$), which every solver of [section 10.4](#104-the-second-hard-set) reaches in both modes; an `ftol` stop there allows a stationarity of order $`\sqrt{\mathrm{tol}}\,\lVert J\rVert \,\lVert f\rVert `$, up to 0.1, so $`\lVert f\rVert `$ is checked instead |
| 21, FJS_EXTROS_A | all, with stationarity $`\le 10^{-3}`$ (the default $`\varepsilon^{1/4}`$ in single precision), and $`\bar x`$ to $`\sqrt{\mathrm{tol}}\,(1 + \lVert \bar x_j\rVert )`$ | an `ftol` stop allows a stationarity of about $`6 \cdot 10^{-3}`$, so the margin is empirical; in single precision, `lmder1_bc` and `lmstr1_bc` stop at a stationarity of $`1.3 \cdot 10^{-3}`$, and the error to $`\bar x`$, $`7.6 \cdot 10^{-6}`$, is the check |
| 21, FJS_BROWNBS_A and _B | all, with $`\bar x`$ to $`\sqrt{\mathrm{tol}}\,(1 + \lVert \bar x_j\rVert )`$ | a nonzero residual |
| 21, FJS_POWSING_B | the guarantees, stationarity, and $`\lVert f\rVert  \le \lVert f(\bar x)\rVert \,(1 + 100\,\mathrm{tol})`$ | the singular free subspace: $`x`$ stops about $`10^{-3}`$ from $`\bar x`$; the stationarity margin is empirical, as for FJS_EXTROS_A |
| 22, PALMER1 | the guarantees, and $`\lVert f\rVert  \le 108.4187\,(1 + 100\,\mathrm{tol})`$ | rank deficiency next to a bound: not stationary, but every solver reaches the optimal $`\lVert f\rVert  = 108.418645`$ (108.41865 in single precision) |
| 23, EX14_1_3, from the midpoint | the guarantees and stationarity (an empirical margin) | a stationary point on bounds, not the root |
| 23, EX14_1_3, from the lower corner | the guarantees, and $`\lVert f\rVert  \le 0.9513939\,(1 + 100\,\mathrm{tol})`$ | the local minimizer on $`x_2 = 0.0021961`$, where an `ftol` stop allows a stationarity of $`2.5 \cdot 10^{-3}`$ |
| 24, Mathiesen, both starts | all, with $`x^*`$ | |

Part 2 also gates the runs that rest on particular rules of the method: HATFLDB from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$ (the repair and $`\Delta_L`$), NONSCOMP with $`n = 25`$ and the Moré-Toraldo seed 5 with `lmdif1_bc` ($`\Delta_L`$), HS25 with `mode` 1 (the rescaling and the `xtol` test of [section 5.12](#512-the-stopping-tests)), DECONVB (the fixing rule) and HATFLDB with the huge Jacobian and `mode` 2 from $`x = (0.5, 0, 0, 0)`$ (the restart). Seed 3 is solved only to the $`\sqrt{\mathrm{tol}}`$ tolerance: with gradient components of $`10^{-6}`$ on its active bounds, the `ftol` test stops before the last variables reach their bounds, so it tests small multipliers rather than near-degeneracy.

**Part 3: the difference retry.** `lmdif_bc` on the linear function with $`x_1 \ge 0`$ must reach the solution to $`10\sqrt{\varepsilon}`$, with `nfev` equal to the number of calls. `lmdif1_bc` on the helical valley (MGH 5, written in the test's precision, since [`ssqfcn.c`](../examples/ssqfcn.c) computes in double in the long double builds) with $`x_1 \le 0`$, from $`(-1, 0, 0)`$, must reach the $`\|f\|`$ of `lmder1_bc` within a relative $`10\sqrt{\varepsilon}`$: comparing each change with its own residual instead of the largest one ([section 5.1](#51-the-jacobian-of-lmdif_bc)) stops it at a wrong point.

**Part 4: the MGH problems with a bound.** Every MGH problem with $`n \ge 2`$ (Chebyquad with $`n = 1`$ is left out), from its standard starting point, gets a bound on $`x_1`$ halfway between the start and the unbounded solution found by [`lmder1`](../src/lmder1.c), in the spirit of [[CGT88b]](#ref-cgt88b), and runs with the three solvers. The problems where $`x_1`$ does not move are skipped, with a line saying so: in double precision, MGH 3 with $`m = 10`$ and $`m = 50`$ and MGH 11 with $`n = 12`$, which leaves 24 problems and 72 runs; in single precision, also MGH 11 with $`n = 9`$, which leaves 69 runs. These are hard problems with an active bound: bad scaling (Powell and Brown badly scaled, Meyer), flat valleys (Box 3D, Biggs), and large residuals (Freudenstein-Roth). The guarantees are checked in every precision: no call outside the box, $`x`$ in the box, and a positive `info`. Stationarity is printed, and checked to $`10^{-3}`$ in double precision, except for MGH 17 (Osborne 1, 3 runs), which has no minimizer in the box and reaches `maxfev`, and MGH 2, which is checked on the function value instead. MGH 8 (Bard) with $`x_1 \ge`$ the midpoint has no minimizer in the box either, but passes: its infimum is approached along an asymptote ($`x_2 \to +\infty`$ and $`x_3 \to -\infty`$, with $`x_2 + x_3`$ near 4.2), where the gradient tends to zero, and the solvers stop far out on it with a small stationarity measure.

MGH 2 (linear function, rank 1, with $`m = 10`$ and $`m = 50`$) is $`f = a\,(b^\top x) - 1`$ with $`a_i = i`$ and $`b_j = j`$; its minimizers form the hyperplane $`b^\top x = 3/(2m+1)`$, which the bound does not cut (the side of the bound depends on the build), so the bounded minimum is the unbounded one, $`\|f^*\|^2 = m(m-1)/(2(2m+1))`$. With $`c = |a^\top f|`$, $`\|f\|^2 - \|f^*\|^2 = c^2/\|a\|^2`$, while the stationarity measure is about $`nc/(1+nc)`$ with $`n = 5`$: with $`m = 50`$, $`\|a\|^2 = 42925`$, and an `ftol` stop allows a measure up to about 0.3 whatever the Jacobian. So the six MGH 2 runs are checked on the function value, $`(\|f\|^2 - \|f^*\|^2)/\|f^*\|^2 \le 10\,\mathrm{tol}`$ plus the rounding error of $`b^\top x`$, in every precision; that rounding term matters only in single precision, where $`x`$ drifts to components of a few hundred along the hyperplane.

**Precisions.** The tolerances are relative to $`\varepsilon`$ or to `tol` (solution to $`10\sqrt{\varepsilon}`$ or $`\sqrt{\mathrm{tol}}`$, stationarity to $`\varepsilon^{1/4}`$, the bounds of problems 9 to 11), so they mean the same in every precision. The runs of part 2 use a `tol` of $`10^{-6}`$ in single precision instead of $`\sqrt{\varepsilon} \approx 3.5 \cdot 10^{-4}`$, which stops HATFLDB, moving slowly along its bound $`x_2 \le 0.8`$, far from the solution. Problems 12 to 24 compute in the precision of the build, and their solutions are written with 22 digits, enough for a quad-precision long double. [`examples/ssqfcn.c`](../examples/ssqfcn.c) computes in double even in the long double builds (it does not include [`minpackP.h`](../src/minpackP.h)), so with a quad-precision long double the difference step of `lmdif1_bc` is below double rounding and the part 4 results of `lmdif1_bc` are only reported; making `ssqfcn.c` precision-correct changes the outputs of the long double drivers, and is left for later. In half precision (the C++ `half` build: 11 bits, $`\varepsilon \approx 10^{-3}`$), the test checks the guarantees and the exactness of the API: parts 1 and 3 are checked as in the other precisions, and the runs of parts 2 and 4 check the guarantees, `info` $`\le 4`$ and the analytic Jacobian where the other precisions do, but not stationarity, the error to the solution or $`\|f\|`$, whose tolerances are below what 11 bits can reach. The runs whose function, or Jacobian if the solver uses it, is not finite at the start in half (HS25, EX14_1_3 from the middle, Moré-Toraldo with seed 5) must return `info` = 0 with no call outside the box; FJS_BROWNBS, whose bounds around its solution $`10^6`$ are beyond the largest half, is skipped. In part 4, half skips 11 problems instead of 3, among them MGH 2, MGH 10 and MGH 14, where the unbounded `lmder1` run that places the bound fails (`info` 0 or 5). The other runs where only the guarantees are checked are these (no numerical columns):

| Runs | Builds | Why only the guarantees are checked |
|---|---|---|
| HATFLDB with the huge Jacobian, from $`x_3 = 0`$, `mode` 1 | long double | with a quad long double, the derivative on the face is about $`2.6 \cdot 10^{33}`$, and `lmder1_bc` and `lmstr1_bc` stop at a wrong point (`info` 3); not analysed (x87 passes) |
| HATFLDB with the huge Jacobian, from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$, `mode` 1 | long double wider than x87's (quad, double-double) | a wrong point (`info` 3) or `maxfev`, as from $`x_3 = 0`$; not analysed |
| NONSCOMP, $`n = 25`$ | single | the condition number of $`J`$, about $`2^{24} \approx 1/\varepsilon`$ |
| HS25, `lmdif1_bc` and `lmdif_bc` | single | the residuals at $`x_0`$ change by less than their rounding over the difference step, so the difference Jacobian is zero and the solver stops at $`x_0`$ |
| propane from $`10\,x_s`$ | single | the path depends on the compiler, the optimization level and multiply-add contraction, and `lmdif1_bc` or `lmder1_bc` may stop at a wrong point (`info` 2) |
| Moré-Toraldo seed 5 | single | $`\mathrm{cond}(H)\,\varepsilon \approx 0.1`$, so the gradient cannot be computed to the stationarity tolerance |
| heart dipole, set 3 | single | the stationarity measure ends at $`5 \cdot 10^{-4}`$ to $`10^{-2}`$, too close to $`\varepsilon^{1/4} = 1.9 \cdot 10^{-2}`$, and with gcc `lmdif_bc` in `mode` 2 can stop at another point ($`\lVert f\rVert  = 0.51`$) |
| FJS_BROWNBS_A and _B, `lmdif1_bc` | single | $`f_1 = x_1 - 10^6`$ and $`e_1`$, of order $`10^6`$, change by less than their rounding over the difference step of $`x_1`$, as for HS25 |
| EX14_1_3 from the midpoint, `lmdif1_bc` | single | $`f_2 = e^{-x_1} + e^{-x_2} - 1.001`$ changes by less than its rounding over the difference step of $`x_2`$, and `lmdif1_bc` stops at a stationarity measure of 0.3 (`info` 2) |

In single precision, the central differences that check the analytic Jacobians of LINVERSE and Brown badly scaled are rounding noise (next to $`A_i = 10^{-8}`$, and with residuals of $`10^6`$), so that check is left out there.

**`tcppwrap`.** [`examples/tcppwrap.cpp`](../examples/tcppwrap.cpp) calls the six C++ wrappers with capturing lambdas on a quadratic fit, with bounds that are inactive at the solution ($`-3 \le c_1 \le 0`$, with $`c_1 = -1`$ at the solution) and equal bounds on one coefficient ($`c_2 = 2`$), and checks `info` and the solution.

### 10.2 Test sets and success criterion

`tlmbcc` checks guarantees; measuring how often and at what cost the solvers succeed needs larger sets, and a success criterion that applies to every solver. Three sets were used, with drivers that are not in the repository:
- the **hard set**: the 14 runs of problems 12 to 17 (NONSCOMP with $`n = 10`$ and 25, GENROSEB with $`n = 5`$ and 10, HS25, propane from $`x_s`$ and $`10\,x_s`$, Kojima-Shindo from both starts, and Moré-Toraldo seeds 1 to 5); with the three long forms in `mode` 1 and in `mode` 2 ($`D = I`$), 84 runs;
- the **second hard set**: 32 runs, from which problems 18 to 24 were taken: DECONVB, LINVERSE, PALMER1 and the PALMER problems 1A, 1B, 5B and 7A, the heart dipole with its five data sets (HHD_1 to HHD_5), the MINLPLib problems EX14_1_3, EX14_1_4, _6, _7, _8 and _9 from the midpoint and from the lower corner of their boxes (suffixes `_MID` and `_LO`; less two starts where a gradient component is exactly 0 and stays 0), eight FJS instances (those of problem 21, and two on Rosenbrock, one on the helical valley and one on a vertex of Powell singular), and Mathiesen from both starts; with the three long forms in both modes, 192 runs ([appendix A](#appendix-a-the-test-problems) describes the problems that `tlmbcc` does not include);
- the **MGH probe**: the 27 MGH problems of `tlmbcc` part 4, from $`x_0`$ and $`10\,x_0`$, with bounds halfway to the unbounded [`lmder1`](../src/lmder1.c) solution on the first one, the first three, or all of the variables that move (129 distinct configurations); with the three long forms in both modes, 774 runs.

Unless stated otherwise, the measurements are in double precision, on macOS arm64 with Apple clang 21 `-O3` and its default `-ffp-contract=on`, with `ftol` = `xtol` = $`\sqrt{\varepsilon}`$, `gtol` = 0, `factor` 100 and `maxfev` = $`100(n+1)`$ ($`200(n+1)`$ for `lmdif_bc`), and were run once. A run is **solved** if
- $`x`$ is in the box;
- $`\|f\| \le (1 + 10^{-6})\|f\|_{\text{best}} + 10^{-8}(1 + \|f(x_0)\|)`$, where $`\|f\|_{\text{best}}`$ is the best $`\|f\|`$ reached on that problem by any solver or rule of the measurement at hand (the absolute term is needed for zero residuals);
- the stationarity measure is at most $`10^{-3}`$;
- and, where the solution $`x^*`$ is unique, $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$ (on NONSCOMP with $`n = 25`$, $`\|f\|`$ cannot tell a stall in its curved valley from the solution).

The criterion is the same everywhere; only $`\|f\|_{\text{best}}`$ depends on the solvers or rules compared, so counts are comparable within a table, and may differ by a few runs between tables.

### 10.3 The hard set

The comparison with other solvers used the 14 runs of the hard set in `mode` 1, with the settings and the criterion of [section 10.2](#102-test-sets-and-success-criterion). Every solver evaluates the same compiled C functions, those of problems 12 to 17 in [`tlmbcc.c`](../examples/tlmbcc.c) (C and C++ solvers link them, Python calls them through `ctypes`), with the same starts, bounds and Jacobians; the stationarity measure is `tlmbcc`'s, and calls are counted in the callbacks, which also record any call outside the box. The other solvers are:
- cmpfit 1.5 at [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) [[cmpfit]](#ref-cmpfit), default configuration (`side` = 3 with an analytic Jacobian, the default `side` = 0 with differences);
- levmar 2.6 [[levmar]](#ref-levmar), `dlevmar_bc_der` and `dlevmar_bc_dif`, default `opts`, at most 1000 iterations, built with `HAVE_LAPACK` against Accelerate;
- SciPy 1.18.1 `least_squares` [[SciPy]](#ref-scipy), `trf` and `dogbox`, analytic and `2-point`, default tolerances ($`10^{-8}`$) and `max_nfev` (NumPy 2.5.5, Python 3.14.10);
- lmfit-py 1.3.4 [[lmfit-py]](#ref-lmfit-py), `minimize(method="leastsq")` with `min`/`max` on every parameter: MINUIT's transformation over MINPACK's [`lmdif`](../src/lmdif.c), with differences only (lmfit-py does not transform a user Jacobian), `maxfev` = $`2000(n+1)`$;
- Ceres Solver 2.2.0 [[Ceres]](#ref-ceres): Levenberg-Marquardt with `DENSE_QR`, one thread, `SetParameterLowerBound`/`SetParameterUpperBound`, `max_num_iterations` = 1000, analytic (`CostFunction`) and forward differences (`DynamicNumericDiffCostFunction`); with `function_tolerance` = `parameter_tolerance` = $`\sqrt{\varepsilon}`$, every outcome is the same.

The C library lmfit has no bounds (its `stepbound` is the initial step) and is left out. Costs count an analytic Jacobian as $`n`$ evaluations even where a solver gets $`f`$ in the same call (cmpfit with `side` = 3, Ceres), and Ceres's extra Jacobian evaluations were not traced. In the table, "solved" and "stationary" count runs, of 14, higher is better (stationary runs are counted whether solved or not); "runs calling outside the box" counts runs, with the calls in parentheses, lower is better; the last two columns are costs in evaluations, lower is better: over the 6 runs that cminpack, cmpfit and both SciPy methods solve (GENROSEB $`n = 5`$ and 10, propane from both starts, Moré-Toraldo seeds 1 and 3), and over all 14 runs for the solvers that solve them all ("—" otherwise).

| Solver | Solved (of 14, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 6 common runs (evaluations, lower is better) | Cost on the 14 runs (evaluations, lower is better) |
|---|---|---|---|---|---|
| [`lmder_bc`](../src/lmder.c) | **14** | 11 | 0 | **798** | **3396** |
| [`lmstr_bc`](../src/lmstr.c) | **14** | 11 | 0 | 829 | 3414 |
| cmpfit (analytic) | **14** | **13** | 0 | 1263 | 7827 |
| levmar `bc_der` | 7 | 9 | 0 | — | — |
| SciPy `trf` (analytic) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (analytic) | 9 | 7 | 0 | 1622 | — |
| Ceres (analytic) | 4 | 6 | 0 | — | — |
| [`lmdif_bc`](../src/lmdif.c) | **14** | 11 | 0 | **798** | **3412** |
| cmpfit (differences) | **14** | **13** | 0 | 1264 | 8001 |
| levmar `bc_dif` | 7 | 7 | 8 (21840 calls) | — | — |
| SciPy `trf` (`2-point`) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (`2-point`) | 10 | 8 | 0 | 1653 | — |
| lmfit-py (`leastsq`) | 6 | 6 | 0 | — | — |
| Ceres (forward differences) | 4 | 6 | 8 (3667 calls) | — | — |

With `mode` 2, the three cminpack solvers also solve all 14 runs, at 3511, 3274 and 3502 evaluations (`lmder_bc`, `lmdif_bc`, `lmstr_bc`; lower is better), 12 of them with a stationarity of at most $`10^{-6}`$.

**Performance profiles** [[DM02]](#ref-dm02) show the costs run by run: $`\pi(r)`$ is the fraction of the 14 runs that a solver solves at a cost of at most $`r`$ times that of the cheapest successful solver in its group; it is dimensionless, and higher is better.

| Analytic Jacobian, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | **0.57** | **0.93** | **1.00** | **1.00** | **1.00** |
| `lmstr_bc` | 0.50 | **0.93** | **1.00** | **1.00** | **1.00** |
| cmpfit | 0.07 | 0.50 | 0.93 | 0.93 | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | 0.07 | 0.36 | 0.71 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.50 | 0.50 | 0.64 | 0.64 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

The chart draws the same values:

```mermaid
---
config:
  themeVariables:
    xyChart:
      plotColorPalette: "#257de0, #cc7711, #444455, #eebb11, #ff44aa, #779955, #6600cc"
---
xychart-beta
    title "Analytic Jacobian, 14 runs (higher is better)"
    x-axis "r, cost relative to the cheapest successful solver" ["1", "2", "4", "8", "16"]
    y-axis "π(r), fraction of the runs solved" 0 --> 1
    line [0.57, 0.93, 1.00, 1.00, 1.00]
    line [0.50, 0.93, 1.00, 1.00, 1.00]
    line [0.07, 0.50, 0.93, 0.93, 1.00]
    line [0.00, 0.00, 0.00, 0.07, 0.14]
    line [0.07, 0.36, 0.71, 0.71, 0.71]
    line [0.21, 0.50, 0.50, 0.64, 0.64]
    line [0.00, 0.07, 0.07, 0.14, 0.21]
```

Lines, from top to bottom at $`r = 16`$: blue `lmder_bc`, orange `lmstr_bc` and dark grey cmpfit (all three at 1.00), pink SciPy `trf`, green SciPy `dogbox`, violet Ceres, yellow levmar. `lmstr_bc` lies under `lmder_bc` from $`r = 2`$. The lines join the values at the ticks, where $`r`$ doubles from one tick to the next; $`\pi(r)`$ between the ticks is not measured.

| Finite differences, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` | **0.50** | **0.93** | **1.00** | **1.00** | **1.00** |
| cmpfit | 0.14 | 0.50 | 0.93 | 0.93 | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | 0.14 | 0.36 | 0.71 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.57 | 0.57 | 0.71 | 0.71 |
| lmfit-py | 0.00 | 0.14 | 0.21 | 0.29 | 0.29 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

```mermaid
---
config:
  themeVariables:
    xyChart:
      plotColorPalette: "#257de0, #444455, #eebb11, #ff44aa, #779955, #771100, #6600cc"
---
xychart-beta
    title "Finite differences, 14 runs (higher is better)"
    x-axis "r, cost relative to the cheapest successful solver" ["1", "2", "4", "8", "16"]
    y-axis "π(r), fraction of the runs solved" 0 --> 1
    line [0.50, 0.93, 1.00, 1.00, 1.00]
    line [0.14, 0.50, 0.93, 0.93, 1.00]
    line [0.00, 0.00, 0.00, 0.07, 0.14]
    line [0.14, 0.36, 0.71, 0.71, 0.71]
    line [0.21, 0.57, 0.57, 0.71, 0.71]
    line [0.00, 0.14, 0.21, 0.29, 0.29]
    line [0.00, 0.07, 0.07, 0.14, 0.21]
```

Lines, from top to bottom at $`r = 16`$: blue `lmdif_bc` and dark grey cmpfit (both at 1.00), green SciPy `dogbox` and pink SciPy `trf` (both at 0.71; `trf` lies under `dogbox` from $`r = 8`$), maroon lmfit-py, violet Ceres, yellow levmar; the other solvers keep their colours of the analytic chart. As above, the lines join the values at the ticks, and $`\pi(r)`$ between the ticks is not measured.

In plain terms: cminpack and cmpfit solve all 14 runs, and no other solver does. Over the 14 runs, `lmder_bc` costs 43% of cmpfit's analytic total and `lmdif_bc` 43% of cmpfit's with differences, and every cminpack run is within a factor 2 of the cheapest solver, except propane from $`10\,x_s`$ (172 evaluations, 2.9 times SciPy `dogbox`). cmpfit is cheaper on that run and on Kojima-Shindo from $`x = 2`$; `lmder_bc` is cheaper on the other Kojima-Shindo run (55 evaluations against 65), and on the Moré-Toraldo seed 5 `lmstr_bc` is the cheapest analytic solver (931 evaluations, against 2202 for cmpfit and 1736 for SciPy `trf`). cmpfit is more often stationary to $`10^{-6}`$, because its default `ftol` is tighter ($`10^{-10}`$, instead of $`1.5 \cdot 10^{-8}`$). Among the others, SciPy `dogbox` fails the Moré-Toraldo seeds 2, 4 and 5; Ceres stops on its parameter tolerance at non-stationary points on GENROSEB, Kojima-Shindo and the Moré-Toraldo runs; levmar reaches its iteration limit on most runs; lmfit-py fails the Moré-Toraldo seeds 1 to 4; SciPy `trf`, levmar, Ceres and lmfit-py stop far from $`x^*`$ on NONSCOMP with $`n = 25`$; and cmpfit, SciPy `trf` and Ceres solve HS25. cminpack, cmpfit, SciPy, lmfit-py and levmar's `bc_der` never call the function outside the box; levmar's `bc_dif` and Ceres's differences do. [Appendix B](#appendix-b-per-run-comparison-results) gives the results run by run.

### 10.4 The second hard set

The 32 runs of the second hard set were run with the solvers, settings and criterion of [section 10.3](#103-the-hard-set), on the same platform, with SciPy 1.18.1, NumPy 2.5.5 and Python 3.15.2, and Ceres 2.2.0 from its Homebrew bottle 2.2.0_6. Where the solution is unique and not known by construction, it was computed with several solvers (random multistart with SciPy, refined by [`lmder_bc`](../src/lmder.c) with a tolerance of $`10^{-16}`$); the PALMER1, 1A and 1B values match the SIF's to 6 to 8 digits, and the EX14 roots match MINLPLib's `.sol` files. The solution check applies only where the solution is unique, so not to DECONVB, PALMER1, LINVERSE, the heart dipole set 2, EX14_1_4, 6 and 9; it is what rejects the runs that stop at $`\|f\| = 10^{-3}`$ on EX14_1_3 from the midpoint (with $`\|f(x_0)\| = 2 \cdot 10^5`$, the term $`10^{-8}(1 + \|f(x_0)\|)`$ of the $`\|f\|`$ test is $`2 \cdot 10^{-3}`$), and the runs on FJS_POWSING_B that stop 2 to 20 times $`10^{-3}`$ from $`\bar x`$.

The cminpack rows were measured on the problems of `tlmbcc` for problems 18 to 24 and on reconstructions of the other runs, made from the descriptions of [appendix A](#appendix-a-the-test-problems); these differ from the instances that the other solvers ran in the FJS problems and in Mathiesen, whose definitions in the other solvers' drivers were not kept, and in a few costs on PALMER1 and LINVERSE. The columns are those of [section 10.3](#103-the-hard-set), with runs of 32 (higher is better), and the cost in evaluations (lower is better) over the 12 runs that `lmder_bc`, `lmstr_bc`, `lmdif_bc`, cmpfit and both SciPy methods solve, with either Jacobian: PALMER1A, PALMER1B, the heart dipole set 2, EX14_1_4 from both starts, EX14_1_6 from the corner, EX14_1_9 from the midpoint, and FJS on Rosenbrock (two), on a vertex of Powell singular, BROWNBS_A and EXTROS_A ("—" for a solver that fails one of them). `mode` 1 unless marked.

| Solver | Solved (of 32, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 12 common runs (evaluations, lower is better) |
|---|---|---|---|---|
| `lmder_bc` | **21** | 23 | 0 | **670** |
| [`lmstr_bc`](../src/lmstr.c) | **21** | 23 | 0 | **670** |
| `lmder_bc`, `mode` 2 | 20 | 23 | 0 | 1017 |
| `lmstr_bc`, `mode` 2 | 20 | 22 | 0 | 1017 |
| cmpfit (analytic) | 20 | **28** | 0 | 838 |
| levmar `bc_der` | 18 | 18 | 0 | — |
| SciPy `trf` (analytic) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (analytic) | 20 | 19 | 0 | 1038 |
| Ceres (analytic) | 17 | 16 | 0 | — |
| [`lmdif_bc`](../src/lmdif.c) | **21** | 23 | 0 | **670** |
| `lmdif_bc`, `mode` 2 | 20 | 22 | 0 | 1037 |
| cmpfit (differences) | 19 | **25** | 0 | 891 |
| levmar `bc_dif` | 16 | 17 | 11 (10543 calls) | — |
| SciPy `trf` (`2-point`) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (`2-point`) | 19 | 19 | 0 | 1061 |
| lmfit-py (`leastsq`) | 12 | 10 | 0 | — |
| Ceres (forward differences) | 17 | 16 | 15 (1292 calls) | — |

No solver solves 6 runs: the heart dipole sets 3 to 5, EX14_1_7 from the midpoint and EX14_1_8 from both starts. On them, every solver stops at the same kind of stationary point, a local minimizer on a bound or in another basin, so these runs measure which basin a solver lands in. On FJS_POWSING_B, every solver reaches $`\|f(\bar x)\|`$, but most stop 2 to 20 times $`10^{-3}`$ from $`\bar x`$, as on Powell singular without bounds, at a stationarity of $`10^{-6}`$ to $`8 \cdot 10^{-5}`$; cmpfit with an analytic Jacobian, whose tighter `ftol` takes it to $`10^{-15}`$, and `lmdif_bc` on our reconstruction solve it. Only levmar solves PALMER1 (59946 evaluations), and only SciPy `dogbox` PALMER7A, a flat valley.

Against cmpfit with an analytic Jacobian, cminpack solves DECONVB (cmpfit stops at its iteration limit, $`\|f\| = 7 \cdot 10^{-6}`$), PALMER5B (its iteration limit, stationarity 0.4) and LINVERSE (cmpfit: $`\|f\| = 2.685`$, stationarity 0.3), and cmpfit solves EX14_1_3 from the corner, where cminpack stops at the local minimizer of problem 23, and FJS_POWSING_B. With differences, `lmdif_bc` solves LINVERSE, FJS on the helical valley and FJS_POWSING_B, and cmpfit EX14_1_3 from the corner. On the other runs, both solve or both stop in the same basin. cmpfit is more often stationary to $`10^{-6}`$, because of its tighter `ftol`. The calls outside the box are those of [section 10.3](#103-the-hard-set): only levmar's `bc_dif` and Ceres's differences make them. [Appendix B](#appendix-b-per-run-comparison-results) gives the results run by run, and the remaining limitations of the results: they are from one platform and compiler, several runs change with multiply-add contraction, most reference solutions are computed rather than published, the EX14 starts are ours, and the FJS problems are our adaptation, not the TOMS 774 generator.

## 11. Limitations

The evaluation of [section 10](#10-evaluation) leaves some runs unsolved, and the theory of [section 9](#9-convergence) does not cover where the solver stops. This section describes the known limitations, with their mechanisms where they are understood, and ends with the open questions.

### 11.1 MINPACK's stall at a constant radius

In the middle band, $`1/4 \lt \rho \lt 3/4`$ with $`\lambda \gt 0`$, MINPACK keeps $`\Delta`$ ([section 3.2](#32-minpacks-levenberg-marquardt-iteration)), and the iterates can then creep at a constant radius until `maxfev`, with or without bounds. Traced in double precision with Apple clang on arm64, the stall has two mechanisms:
- **A radius pinned by curvature** (NONSCOMP with $`n = 25`$: a zero residual and a curved valley along a nearly null direction of $`J`$). The unbounded [`lmder1`](../src/lmder1.c), started from a point in the valley ($`\|f\| = 5.3 \cdot 10^{-9}`$, every residual tiny, far from the solution along $`x_i = x_{i-1}^2`$), reaches `maxfev` with $`x_{25} - 1 = 0.091`$. Its steps first alternate between $`\rho \approx 0.96`$ at $`\Delta`$ and $`\rho \approx 0.1`$ at $`2\Delta`$, then stay in the middle band: $`\Delta`$ already has the size that the curvature allows, and a rule that grows it only oscillates around that size. From $`x = 3`$ without bounds (long forms, `factor` 100, tolerances $`\sqrt\varepsilon`$), [`lmdif`](../src/lmdif.c) and [`lmstr`](../src/lmstr.c) reach `maxfev` too in `mode` 1, and all three solvers in `mode` 2; whether a run enters the valley depends on rounding and on the first steps, and the bounded solvers, whose $`\Delta_L`$ keeps the first steps in the box, do not enter it from that start.
- **A ratio independent of the radius** (Watson with $`n = 12`$, MGH 11, with a bound on $`x_1`$: a nonzero residual and an ill-conditioned $`J`$). With $`S = \sum_i f_i \nabla^2 f_i`$, an LM step $`s`$ with parameter $`\lambda`$ has, to second order, $`\rho = 1 - s^\top S s / (\|Js\|^2 + 2\lambda\|Ds\|^2)`$; when $`\lambda\|Ds\|^2 \ll \|Js\|^2`$, this is $`1 - s^\top S s / \|Js\|^2`$, which does not depend on the length of $`s`$, so $`\rho`$ stays in the band and $`\Delta`$ neither grows nor shrinks. [`lmder_bc`](../src/lmder.c) with `mode` 2 stays there with a median $`\rho = 0.38`$ and reaches `maxfev` at $`\|f\| = 0.594`$, where 0.5038 is reachable; with $`\Delta^+ = 2\|Ds\|`$ at each step of the band, $`\rho`$ stays in the band while $`\Delta`$ grows, and the run converges in 758 evaluations instead of reaching `maxfev` at 16588 (table below).

| Watson $`n = 12`$, `lmder_bc`, `mode` 2: rule in the middle band | Steps in the band (of all steps) | $`\Delta`$ in the band (units of $`x`$, $`D = I`$) | $`\rho`$ in the band |
|---|---|---|---|
| MINPACK's, $`\Delta^+ = \Delta`$ | 1210 of 1308 | $`7.5 \cdot 10^{-3}`$, constant | median 0.38 |
| $`\Delta^+ = 2\lVert Ds\rVert `$ | not counted | doubles from 1.4 to 22 | 0.42 to 0.68 |

The table describes the paths: for none of its columns is higher or lower better. MINPACK's radius rule is nevertheless kept, for reasons that [section 12.9](#129-the-middle-band) gives with the measurements.

### 11.2 Blocked steps

The step is still scaled as a whole by $`\alpha`$ when one variable hits a bound ([section 5.6](#56-shortening-and-snapping)). The repair, $`\Delta_L`$ and the fixing rule make the resulting zigzag of tiny steps next to a bound rare, but do not remove it.

### 11.3 Huge Jacobians on a face

A Jacobian that is very large near a face can still slow a solver or stop it at a wrong point. The mechanism is clearest on HATFLDB (problem 4) with the huge Jacobian, from the standard start and with `mode` 2. The first step, which is repaired, puts $`x_4`$ exactly on its bound 0, where its column has the norm $`1/(2\varepsilon)`$; the second moves it off by the Gauss-Newton increment under that column, about $`0.65\,\varepsilon`$, to a point $`a`$, and is accepted ($`\rho = 0.012`$). There, with $`D = I`$, the square of the column $`1/(2\sqrt a)`$ dwarfs $`\lambda`$, so every LM step moves $`x_4`$ to nearly $`a + 2r\sqrt a`$ whatever the radius, where $`r \approx 0.3216`$ is the residual $`x_3 - \sqrt{x_4}`$ at $`a`$, which the linear model predicts the step to cancel. As $`\Delta`$ shrinks, $`\rho`$ tends to

```math
\rho_\infty \approx \frac{2\sqrt 2\, a^{1/4}}{\sqrt r} ,
```

below the acceptance threshold $`10^{-4}`$ with every long double, so that the poor-step rule shrinks $`\Delta`$ to the `xtol` threshold, where the restart of [section 5.11](#511-the-restart) accepts the last trial, and above it in double precision:

| HATFLDB, huge Jacobian, `mode` 2, from the third iteration | double | x87 long double | quad long double | double-double |
|---|---|---|---|---|
| $`x_4 = a`$ after the second step | $`1.4 \cdot 10^{-16}`$ | $`7.0 \cdot 10^{-20}`$ | $`1.2 \cdot 10^{-34}`$ | $`1.6 \cdot 10^{-32}`$ |
| norm of the column of $`x_4`$, $`1/(2\sqrt a)`$ | $`4.2 \cdot 10^{7}`$ | $`1.9 \cdot 10^{9}`$ | $`4.5 \cdot 10^{16}`$ | $`4.0 \cdot 10^{15}`$ |
| $`x_4`$ at the trial points, $`\approx 2r\sqrt a`$ | $`7.7 \cdot 10^{-9}`$ | $`1.7 \cdot 10^{-10}`$ | $`7.2 \cdot 10^{-18}`$ | $`8.1 \cdot 10^{-17}`$ |
| change in $`\sqrt{x_4}`$ (predicted: 0.32) | $`8.8 \cdot 10^{-5}`$ | $`1.3 \cdot 10^{-5}`$ | $`2.7 \cdot 10^{-9}`$ | $`9.0 \cdot 10^{-9}`$ |
| $`\rho_\infty`$ | $`5.5 \cdot 10^{-4}`$ | $`8.1 \cdot 10^{-5}`$ | $`1.7 \cdot 10^{-8}`$ | $`5.6 \cdot 10^{-8}`$ |
| outcome | step accepted at $`\rho = 2.7 \cdot 10^{-4}`$, converges | every trial rejected down to the `xtol` threshold, the last at $`\rho = 8.1 \cdot 10^{-5}`$; the restart accepts it, and the run converges | the restart accepts a trial, and the run converges | the restart accepts a trial, and the run converges |

$`x_4`$ is in units of $`x`$, the change in $`\sqrt{x_4}`$ in units of $`f`$, and the column norm in units of $`f`$ per unit of $`x`$; measured with Apple clang on arm64 (double) and on x86_64 under Rosetta (x87), and with gcc on Linux aarch64 (quad) and ppc64le (double-double); for the quad and double-double long doubles, the trial point and $`\rho_\infty`$ are those of the trial that the restart accepts. The table describes the paths, and for none of its rows is higher or lower better, except that a step is accepted only if $`\rho \ge 10^{-4}`$ or by the restart. The point that the restart accepts with the x87 long double has $`x_4 = 1.7 \cdot 10^{-10}`$, where the column of $`x_4`$ has the norm $`3.8 \cdot 10^4`$ and the model is accurate again. No acceptance threshold or safeguarded step does this in every precision. The Cauchy step moves $`x_4`$ by about the same increment, with 95% of the model decrease of the LM step, so a step that passes the safeguard must move $`x_4`$ by at least about 5% of the increment, and for such a step $`\rho \le 2.3\,\rho_\infty`$; with $`a \approx 0.65\,\varepsilon`$, this bound falls as $`\varepsilon^{1/4}`$. The residual $`x_3 - \sqrt{x_4}`$ is outside the hypothesis of the convergence theory that $`f`$ is continuously differentiable on an open set containing the box: its derivative is unbounded at the face and it is undefined below it, and `tlmbcc` gives a capped derivative there. `mode` 1 converges from this start in every precision.

From other starts, stops at a wrong point remain with the huge Jacobian, mostly with `mode` 1 (not analysed), and none with the moderate cap of `tlmbcc`'s HATFLDB, the derivative at $`\sqrt\varepsilon`$ below $`\sqrt\varepsilon`$:

| HATFLDB, 500 random starts: runs at a wrong point (of 500, lower is better) | single | double | x87 long double |
|---|---|---|---|
| huge Jacobian, `mode` 2, `lmder_bc` | 1 | 7 | 7 |
| huge Jacobian, `mode` 2, `lmstr_bc` | 1 | 7 | 9 |
| huge Jacobian, `mode` 1, `lmder_bc` | 2 | 32 | 24 |
| huge Jacobian, `mode` 1, `lmstr_bc` | 2 | 50 | 47 |
| moderate cap, either mode and solver | 0 | 0 | 0 |

*Protocol:* each $`x_{0,i}`$ is 0 with probability 1/4 and otherwise uniform in $`(0, 1)`$, with $`x_{0,2}`$ cut to 0.8 (with [`drand48`](https://pubs.opengroup.org/onlinepubs/9799919799/functions/drand48.html) seeded with 42, one draw for the choice and one for the value); the long forms with $`D = I`$ in `mode` 2, `ftol` = `xtol` = $`\sqrt\varepsilon`$ ($`10^{-6}`$ in single precision), `gtol` = 0, `factor` 100 and `maxfev` = 500; Apple clang `-O3`, on arm64 for single and double precision and on x86_64 under Rosetta for the x87 long double. A run is at a wrong point if `info` is not 1 to 4 or $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \gt 10^{-3}`$. [`lmstr_bc`](../src/lmstr.c) is the less robust choice on such problems: [`rwupdt`](../src/rwupdt.c) applies unpivoted Givens rotations to columns of norm about $`10^{15}`$. The advice of [section 7](#7-edge-cases) follows: cap the derivative moderately; `mode` 2 can help, or else move the bound off the singularity.

### 11.4 Precision-dependent stops

On DECONVB (problem 18), a zero-residual problem with many variables on a bound, the solvers reach the zero residual, to $`\|f\| \le 1.2 \cdot 10^{-7}`$, from every start tried in double precision and with the x87 long double. In single precision that threshold is the rounding level of the residuals, and `lmdif1_bc` still stops on `ftol` with $`\|f\| \gt 10^{-5}`$ from half the starts: its difference columns for the variables a rounding error from a bound are rounding noise. With the quad and double-double long doubles, they reach it from the SIF start too. In single precision, NONSCOMP with $`n = 25`$ and `lmder_bc` in `mode` 2 stops on `ftol` and `xtol` (`info` 3) at $`\|f\| = 7.2 \cdot 10^{-7}`$, $`1.3 \cdot 10^{-2}`$ from $`x^*`$, which is why `tlmbcc` checks only the guarantees there; in half precision, a few MGH runs stop with `info` 1 or 2 at stationarity measures of 0.3 to 0.9, which with 11 bits are rounding noise.

### 11.5 Rank deficiency next to a bound

On PALMER1 (problem 22), whose solutions form a curve that ends on a bound, the three solvers stop with a stationarity measure of $`8 \cdot 10^{-3}`$ to 0.6, as every Levenberg-Marquardt solver of [section 10.4](#104-the-second-hard-set) but levmar does, but at the optimal $`\|f\|`$.

### 11.6 Where the solver stops

`info` 1 to 4 reports convergence, but MINPACK's tests do not prove stationarity, and the tests of `tlmbcc` check it separately. At a nonzero residual, the relative `ftol` test can also stop just short of an exact solution. On FJS_EXTROS_A (problem 21, $`\|f(\bar x)\|^2 = 5`$), `lmder1_bc` and `lmstr1_bc` in single precision stop that way: their last trial point is $`\bar x`$ itself, but its relative decrease of $`\|f\|^2`$, $`6.8 \cdot 10^{-9}`$, is below $`\varepsilon`$, so $`\rho = 0`$, and the `ftol` test then stops at the previous point, $`1.5 \cdot 10^{-5}`$ from $`\bar x`$, with a stationarity measure of $`1.3 \cdot 10^{-3}`$, within the $`6 \cdot 10^{-3}`$ that an `ftol` stop allows there; in double precision, the runs end at $`\bar x`$. Whether the last accepted step lands on $`\bar x`$ depends on the path, not on the bounded steps: putting $`x_8`$ at $`\bar x_8`$ from $`2 \cdot 10^{-6}`$ away reduces $`\|f\|^2`$ by a relative $`8 \cdot 10^{-11}`$, far below `ftol`. On the large-residual MGH problems (the rank-1 linear functions MGH 2 and 3, Freudenstein-Roth MGH 7), an `ftol` stop near the minimum likewise leaves a large stationarity measure.

### 11.7 Open questions

- **Huge Jacobians on a face:** the stops at a wrong point that remain with the huge Jacobian of HATFLDB, mostly with `mode` 1 ([section 11.3](#113-huge-jacobians-on-a-face)).
- **Blocked steps:** a treatment of the steps still scaled as a whole by $`\alpha`$ ([section 11.2](#112-blocked-steps)) that keeps away from the zigzag next to a bound.
- **Basin-dependent runs:** on the heart dipole sets 3 to 5 and EX14_1_7 and _8, every solver of the comparison stops at a local minimizer or another stationary point, and on EX14_1_3 from the corner cminpack does where cmpfit and SciPy find the root; whether a different choice of step at the first iterations would reach the solution, without a global method, is open.
- **The generalized Cauchy point** of [[CGT88a]](#ref-cgt88a), the exact first minimizer of the model along the projected path, instead of backtracking: it would let identification rest on Theorem 14 of [[CGT88a]](#ref-cgt88a).
- **A proof of identification** of the active bounds for this Cauchy point and radius rule, for example through [[BMT90]](#ref-bmt90), Theorem 7.2.
- **The cost on easier problems.** The comparison of [section 10](#10-evaluation) is on problems that are hard because of the bounds; on the easier problems of `tlmbcc`, no comparison with other solvers has been run with the method as it is.

## 12. Alternatives considered

Each rule of [section 5](#5-the-stages-of-an-iteration) was chosen against alternatives, which were implemented and measured on the sets of [section 10.2](#102-test-sets-and-success-criterion), with the success criterion defined there. Most measurements were made while other rules of the method were still different from the final ones; each table says against which method it was measured, and its counts are comparable only within the table. The MGH probe counts in particular use the $`\|f\|_{\text{best}}`$ of their own comparison:

| Comparison (section) | Baseline method | $`\lVert f\rVert _{\text{best}}`$ over | MGH probe solved, baseline (of 774, higher is better) |
|---|---|---|---|
| the fixing rule ([12.7](#127-the-fixing-rule)) | the method with zeroing instead of the fixing rule | the variants of the fixing rule | 684 |
| the Cauchy point ([12.3](#123-the-cauchy-point)) | the same | the two Cauchy points | 665 |
| the middle band ([12.9](#129-the-middle-band)) | the same | every rule, mode and solver of the comparison, also unbounded | 582 |
| the adopted method | — | the variants of the fixing rule | 713, at 410441 evaluations |

The rest of this section takes the decisions in the order of the method: the overall approach, then the stages of [section 5](#5-the-stages-of-an-iteration), then the interface. Further measurements behind some decisions are in [appendix C](#appendix-c-evidence-for-the-adopted-rules).

### 12.1 The approach

Five options were compared before any code was written (qualitative; no numerical columns):

| Option | Library change | Solution on a bound | Unbounded results unchanged | Convergence theory |
|---|---|---|---|---|
| A. Change of variables, packaged as a helper ([section 2.1](#21-changes-of-variables)) | none | approached, never reached | yes | MINPACK's, but in $`v`$ |
| B. cmpfit's method as is ([section 2.2](#22-minpack-with-clipped-steps-cmpfit)) | in [`lmdif`](../src/lmdif.c)/[`lmder`](../src/lmder.c) | exact | yes | none, and a wrong predicted reduction |
| **B′. cmpfit's method, fixed and safeguarded (chosen)** | the same places, plus the safeguard | exact | yes | yes |
| C. [[KYF04]](#ref-kyf04), reimplemented ([section 2.3](#23-projected-levenberg-marquardt-steps-and-line-searches)) | new line-search code | exact | yes | for equations; the fast local rate only with a zero residual |
| D. Trust-region reflective, as SciPy's `trf` [[BCL99]](#ref-bcl99) ([section 2.5](#25-interior-and-reflective-methods)) | a new solver | exact | n/a | yes |

B′ keeps MINPACK's iteration, its stopping tests and its results when no bound is active, reaches solutions on a bound exactly, and gets a convergence theory for a modest amount of code. A does not reach solutions on a bound, B has no theory and a known error, C targets equations rather than fits, and D would be a new solver with a different behaviour on unbounded problems.

### 12.2 The safeguard's repair

Freezing already zeroes the steps that the gradient pushes out of the box, so a candidate leaves a bound active at the Cauchy point only through a variable on a bound with $`g_j = 0`$, or through a variable off its bound that the Cauchy path reaches and the candidate does not. Four treatments of such candidates were compared: rejecting them outright (replacing them by the Cauchy step), the adopted repair, the repair only when the unrepaired step passes the decrease test, and dropping the condition altogether (testing only the decrease). Costs in evaluations, lower is better:

| Rule | Keeps H6 | Moré-Toraldo seed 5, `lmder_bc`, `mode` 1 | Moré-Toraldo seed 3 | Kojima-Shindo from $`x = 2`$, `lmstr_bc`, `mode` 1 | Hard set, `mode` 1, `lmder_bc` / `lmdif_bc` / `lmstr_bc` |
|---|---|---|---|---|---|
| reject, with a single radius | yes | 5550 (139 of 179 steps replaced by Cauchy steps) | not measured | not measured | not measured |
| **repair (adopted)** | yes | 2822 (21 of 91 steps replaced) | 311 | 109 (13 iterations) | 5668 / 5726 / 5593 |
| repair only if the unrepaired step passes | yes | 1706 | 404 | not measured | not measured |
| no active-bound condition | no | not measured | not measured | 667 (75 iterations) | 5621 / 6570 / 6182 |

The measurements are on the method with zeroing instead of the fixing rule; the reject row has, in addition, a single radius and no rescaling. Rejecting replaced most LM steps on seed 5 by Cauchy steps, although those LM steps often had 10 to 20 times the Cauchy decrease. Repairing only the steps that already pass changes the costs both ways, and repairing first and testing once is the simpler code. Dropping the condition solves the same 84 hard runs at a similar cost, and `tlmbcc` passes, but it gives up H6, the hypothesis of the identification theorems ([[CGT88a]](#ref-cgt88a), Lemma 13 and Theorems 14 and 15; [[CGT00]](#ref-cgt00), Lemma 12.3.7, Theorem 12.3.8 and Corollary 12.3.9; [[BMT90]](#ref-bmt90), Theorem 7.2) and of [[BMT90]](#ref-bmt90), Theorem 6.6 and Corollary 6.7, and its cost shows on Kojima-Shindo, where the active set changes until iteration 73. Applying the condition only to the bounds with $`g_j \ne 0`$ had no effect on seed 5, where every rejection was a bound that the Cauchy path reaches, and `tlmbcc` failed 4 checks there.

### 12.3 The Cauchy point

The backtracking Cauchy point of [section 5.8](#58-the-cauchy-step) was compared with the generalized Cauchy point of [[CGT88a]](#ref-cgt88a), the exact first local minimizer of the model along the projected path, with the repair in both cases, and with a backtracking search that starts at the model minimizer along $`-D^{-2}g`$, at $`\min(t_0, t^*)`$ instead of $`t_0`$:

| Cauchy point | MGH probe solved (of 774, higher is better) | Hard set, `mode` 1, cost relative to backtracking (lower is better) | Other effects |
|---|---|---|---|
| **backtracking from $`t_0`$ (adopted)** | 665 | 1 | — |
| generalized Cauchy point | 705 | 1.08 to 1.38 | a regression on Meyer (MGH 10) with `mode` 2, not understood; about 80 lines for the breakpoint search |
| backtracking from $`\min(t_0, t^*)`$ | not measured | not measured | 21% more function evaluations with inactive bounds, 3 more failures (Watson $`n = 12`$, Osborne 1, `maxfev`), and 40% more when measured again on another probe |

The generalized Cauchy point and the adopted one were measured on the method with zeroing instead of the fixing rule; the search from the model minimizer on the method without the repair, $`\Delta_L`$ and the rescaling, on the inactive-bounds probe of [section 8](#8-cost) and with bounds on $`x_1`$ to $`x_3`$, where it helped `lmder_bc` (7323 to 6782 function evaluations) but not `lmdif_bc` (35717 to 37702). In the runs that it slowed, most LM steps are shortened a lot and lose to a better Cauchy point, so the iteration becomes projected steepest descent. The generalized Cauchy point solves more MGH probe runs, but costs more on the hard set and has an unexplained regression; it remains an open question ([section 11.7](#117-open-questions)). Excluding the frozen components from $`\|D^{-1}g\|`$ in $`t_0`$ had no measurable effect.

### 12.4 The scaling and the `xtol` test

The rules of [sections 5.3](#53-the-scaling) and [5.12](#512-the-stopping-tests) were added one by one, each against a run that failed without it; with HATFLDB's derivative of $`\sqrt{x}`$ capped at $`x = c`$, which gives a column norm of about $`1/(2\sqrt{c})`$ on a face, and HS25 from its flat start. The table gives the outcome of each rule on the run that required it (costs in evaluations, lower is better; "wrong point" with its `info`):

| Rule, on the run that required it | Without the rule | With the rule |
|---|---|---|
| $`d_j`$ not updated on a bound: HATFLDB from the standard start, `lmder1_bc`, cap $`c = \varepsilon^2`$ | wrong point (`info` 1) | solved |
| $`d_j = 1`$ at the start for a variable on a bound: HATFLDB from $`x_3 = 0`$, `lmder1_bc`, caps $`\varepsilon`$, $`10^{-30}`$, $`\varepsilon^2`$ | wrong point (`info` 1 or 2) | solved |
| the rescaling of the radii and the `xtol` test without the provisional scales: HS25, `mode` 1, `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc` | wrong point (`info` 2) at $`\lVert f\rVert  = 3.52`$, stationarity 0.43 | 80 / 80 / 80 |
| the rescaling alone, or the `xtol` change alone, on the same runs | — | not enough |

Three alternatives were dropped. The scale $`d_j = \min(1, \|Je_j\|)`$ for a variable that starts on a bound, instead of the `xtol` change, loses HS25 with `lmdif_bc` in `mode` 1, where the difference column of $`x_1`$ at the flat start is exactly 0, so $`d_1`$ falls back to 1. The `xtol` test over the free variables (without every variable on a bound) gives the same runs and costs as the adopted test, but changes the meaning of `xtol` for more variables. The column norm as the scale of a variable that leaves its bound, $`d_j = \|Je_j\|`$ even below 1 while $`d_j`$ is still the provisional 1, changes few runs and solves or loses none ([appendix C.2](#c2-the-scaling)), but needs $`n`$ flags that persist between iterations, for which `wab` has no room, and a larger `wab` would change the API and ABI.

### 12.5 The second radius

$`\Delta_L`$ and its rules ([section 5.10](#510-the-trust-region-radii)) were measured against a single radius and against variants of each rule:

| Rule | Measured on | Outcome |
|---|---|---|
| a single radius, with the reject rule of [section 12.2](#122-the-safeguards-repair) | `tlmbcc`: HATFLDB from $`x_2 = 0`$, NONSCOMP $`n = 25`$, seed 5 | zigzag next to a bound (HATFLDB, seed 5) and a stall in NONSCOMP's curved valley: `maxfev` far from the solution ([appendix C.3](#c3-the-rules-that-a-single-radius-and-the-reject-rule-lacked)) |
| **the adopted rules** | the same | solved |
| $`\Delta_L^+ = 2\lVert Ds\rVert `$ after a good shortened step, without the floor $`\Delta_L/2`$ | `tlmbcc` | fails on HATFLDB with the huge Jacobian from $`x_3 = 0`$ |
| $`\Delta_L^+ = \max(2\lVert Ds\rVert , \Delta_L)`$ after a good shortened step, without the halving | hard set, `mode` 2 | about 70000 evaluations for `lmder_bc` and for `lmstr_bc`, against 3500 (lower is better): the zigzag comes back |
| $`\Delta_L^+ = \min(\Delta, 2\Delta_L)`$ in the middle band | NONSCOMP $`n = 25`$, `mode` 2 | a step with $`\rho = -82`$, after which both radii collapse and the iterates stall at $`\Delta = \Delta_L = 3.7 \cdot 10^{-5}`$ until `maxfev` |
| $`\Delta^+ = 2\lVert Ds\rVert `$ when $`\Delta_L`$ binds, instead of keeping $`\Delta`$ | hard set | about 15% cheaper, but the radius can then shrink after a very successful step, a new departure from H4 |
| $`\Delta^+ = \max(\Delta, 2\lVert Ds\rVert )`$ after every good step, not only shortened ones | the helical valley with inactive bounds, `lmdif_bc`, three starts | 187, 212 and 190 evaluations, against 35, 56 and 39 with the adopted rule ([`lmdif`](../src/lmdif.c): 35, 65 and 67; lower is better): the radius never shrinks after Gauss-Newton steps, so the `xtol` test cannot end the iteration |

The adopted rule without the halving was measured with the fixing rule; the others on the method with zeroing instead of it.

### 12.6 Shortening and snapping

The whole-step scaling by $`\alpha`$ was kept, and the snapping tolerance $`\varepsilon\max(|\ell_j|, |x_j|)`$, which is 0 for a variable leaving a bound at 0, was compared with two tolerances that snap such a variable back: $`\varepsilon\max(|\ell_j|, |x_j|, 1)`$ (S1) and $`\varepsilon\max(|\ell_j|, |x_j|, \|Dx\|/d_j)`$ (S2). On HATFLDB with the huge Jacobian ([section 11.3](#113-huge-jacobians-on-a-face)), both snap $`x_4`$ back onto its bound, where no LM step moves it by more than a rounding error, so it stays there and every run with the huge Jacobian stops at a wrong point (`info` 2 or 3). A tolerance relative to the step, $`\varepsilon|s_j|`$, or to a finite opposite bound would not snap $`x_4`$ there, since $`|s_4| \approx x_4`$ and $`u_4 = \infty`$. Measured with `tlmbcc`, on the method with zeroing instead of the fixing rule (lower is better in every column):

| Snapping tolerance | Failed checks, double | Failed checks, single | Failed checks, x87 long double | `tlmbcc` calls, double | single | x87 long double |
|---|---|---|---|---|---|---|
| $`\varepsilon\max(\lvert\ell_j\rvert, \lvert x_j\rvert)`$ (adopted) | 0 | 0 | 0 (2 runs exempted) | 69902 | 47822 | 85223 |
| S1 | 32 | 32 | 24 | 68393 | 47607 | 84278 |
| S2 | 34 | 33 | 25 | 88578 | 45464 | 84252 |

Two treatments of blocked steps ([section 11.2](#112-blocked-steps)) were also tried and dropped, against the slow progress on DECONVB: projecting $`x + p`$ onto the box instead of scaling the whole step, and putting the blocking variables on their bound and scaling the rest of the step by the $`\alpha`$ of the others ([appendix C.4](#c4-the-fixing-rule)).

### 12.7 The fixing rule

Before the fixing rule, a variable on a bound that the LM step moved outward had its component zeroed, as in cmpfit. On DECONVB, this stopped most runs on `ftol` far from the solution: the zeroed steps failed the safeguard, the Cauchy steps that replaced them left another variable a rounding error from its bound, and the next LM steps were blocked there ([appendix C.4](#c4-the-fixing-rule) gives the trace). The fixing rule was compared with zeroing and with variants that fix other variables or recompute less often: fixing only the variable that blocks the step (the one that limits $`\alpha`$), fixing both that variable and those that the step moves outward (always, or only when the blocking $`\alpha`$ is below 0.5, 0.1 or $`10^{-3}`$), and a lazy rule that recomputes only when the zeroed step fails the safeguard. The prototypes recomputed the step from a new QR factorization, the adopted rule from the reordered one, with the same results. DECONVB was run from 44 starts a rounding error apart ([appendix C.4](#c4-the-fixing-rule)):

| Rule | DECONVB solved, `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc`, contraction on (of 44, higher is better) | `tlmbcc` failed checks, double / single / x87 long double (lower is better) | `tlmbcc` calls, same order (lower is better) | Hard set: solved (of 84, higher is better), evaluations (lower is better) | MGH probe: solved (of 774, higher is better), evaluations (lower is better) |
|---|---|---|---|---|---|
| zeroing | 11 / 2 / 14 | 0 / 0 / 0 | 69902 / 47822 / 85223 | 84, 37608 | 684, 408038 |
| **the fixing rule (adopted)** | **44 / 44 / 44** | 0 / 2 / 0 (0 / 0 / 0 with the gate of [section 10.1](#101-the-test-program-tlmbcc)) | 57659 / 37853 / 60712 | 84, 20509 | 713, 410441 |
| the blocking variable only | 33 / 28 / 21 | 3 / 0 / 2 | 76322 / 32692 / 90419 | 83, 11594 | 695, 331502 |
| both | **44 / 44 / 44** | 0 / 0 / 0 | 49347 / 31619 / 51783 | 82, 9258 | 702, 331360 |
| both, blocking $`\alpha \lt 0.5`$ / $`0.1`$ / $`10^{-3}`$ | **44 / 44 / 44** each | 0 / not run / not run; 0 / 2 / not run; 0 / not run / not run | 52279 / 53953 / 54999 (double) | 84, 13079 / 16990 / 19456 | 708 / 711 / 714, 5.6% / 3.0% / 4.1% more than the adopted rule |
| lazy | 41 / 24 / 36 | 0 / 0 / 0 | 90446 / 42627 / 175859 | 84, 25502 | 714, 404232 |

The "both" rules are the cheapest, but fixing the blocking variable changes the basin of many runs: "both" changes 606 of the 774 MGH runs, losing 43 (mostly other local minimizers: Bard and Kowalik-Osborne from $`10\,x_0`$, Watson) and gaining 61, and loses Kojima-Shindo from $`x = 2`$ and LINVERSE with `mode` 2; already with a blocking $`\alpha`$ of 0.55, fixing the blocking variable changes the basin. The lazy rule solves fewer DECONVB runs at a higher cost, since a zeroed step that passes the safeguard is still a poor step. The adopted rule loses no hard run or second-hard-set run against zeroing, and gains 4 runs of the second hard set, all on DECONVB; its costs, its losses and its results in the other precisions are in [appendix C.4](#c4-the-fixing-rule).

### 12.8 The restart

The restart of [section 5.11](#511-the-restart) was chosen against the x87 stop on HATFLDB with the huge Jacobian ([section 11.3](#113-huge-jacobians-on-a-face)), among rules that change the scaling, the snapping, the step or the acceptance threshold, and variants of the restart:
- **A1:** the Coleman-Li scaling of SciPy's `trf` ([`CL_scaling_vector`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L467-L508)) in the trust region and the Cauchy step, `mode` 2: $`d_j/\sqrt{v_j}`$, with $`v_j`$ the distance to the bound that $`-g`$ points to (at most 1, at least $`\varepsilon`$), and $`v_j = 1`$ otherwise; **A2:** A1 with $`v_j`$ the distance to the nearest finite bound; **A3:** A2 for the LM step only;
- **B:** freezing, rather than snapping, a variable within $`4\varepsilon\max(1, |\ell_j|)`$ of a bound when $`-g`$ points out of the box;
- **C:** the Cauchy step after two rejected trials at a point;
- **D:** the acceptance threshold $`10^{-5}`$ instead of $`10^{-4}`$ with bounds;
- **R0, R1, R-once:** the restart with the radii kept at their small value and the `xtol` test skipped at the restart (R0), or reset to those before the last update (R1), and the adopted restart at most once per call (R-once).

Each rule was measured on the method with the fixing rule, the rules other than the restart variants without the restart: `tlmbcc` failed checks and calls, and runs at a wrong point from the 500 random starts of [section 11.3](#113-huge-jacobians-on-a-face) with `mode` 2, `lmder_bc` / `lmstr_bc`; every count is lower-is-better:

| Rule | Failed checks, single / double / x87 | `tlmbcc` calls, single / double / x87 | HATFLDB with the huge Jacobian, standard start, x87 | Random starts, double | Random starts, x87 |
|---|---|---|---|---|---|
| none | 0 / 2 / 6 | 38000 / 57718 / 60781 | `info` 2, wrong point | 29 / 20 | 128 / 128 |
| A1 | 0 / 2 / 2 | 37370 / 58220 / 61488 | converges | 23 / 14 | 135 / 135 |
| A2 | 2 / 11 / 11 | 40388 / 68547 / 70288 | converges | 28 / 28 | 30 / 30 |
| A3 | 19 / 49 / 46 | 70943 / 59095 / 63071 | `info` 2, wrong point | 294 / 294 | 328 / 328 |
| B | 0 / 2 / 6 | 37435 / 57709 / 60738 | `info` 2, wrong point | 29 / 20 | 128 / 128 |
| C | 12 / 21 / 6 | 37930 / 57205 / 61526 | converges | 135 / 126 | 141 / 141 |
| D | 0 / 2 / 2 | 38000 / 57718 / 60903 | converges | 29 / 20 | 27 / 27 |
| R0 | 0 / 4 / 4 | 38000 / 57725 / 61047 | converges | 29 / 20 | 31 / 52 |
| R1 | 0 / 4 / 0 | 38000 / 57725 / 61306 | converges | 28 / 19 | 4 / 8 |
| R-once | 0 / 0 / 2 | 38000 / 57872 / 60968 | converges | 7 / 7 | 28 / 28 |
| **restart (adopted)** | 0 / 0 / 0 | 38000 / 57872 / 61086 | converges | 7 / 7 | 7 / 9 |

No rule leaves fewer random starts at a wrong point than the restart in both precisions, and only the restart fails no check in any precision. A1 costs about 1% more calls, but leaves more random starts at a wrong point with the x87 long double than no rule at all; A2, A3 and C fail checks elsewhere in `tlmbcc`; B changes none of these runs with `mode` 2; D moves the limit of [section 11.3](#113-huge-jacobians-on-a-face) below $`\rho_\infty`$ for the x87 long double but not for a quad long double. R1 does better than the adopted restart on the random starts with the x87 long double (4 / 8 against 7 / 9), and worse in double precision (28 / 19 against 7 / 7). The restart changes no run of the MGH probe in half, single, double or x87 long double precision, nor with BLAS and LAPACK, and no solved count on the hard set and the second hard set ([appendix C.5](#c5-the-restart) gives the details and the results with `mode` 1).

### 12.9 The middle band

MINPACK keeps $`\Delta`$ in the middle band, which causes the stall of [section 11.1](#111-minpacks-stall-at-a-constant-radius). Rules that change $`\Delta^+`$ there ($`1/4 \lt \rho \lt 3/4`$, $`\lambda \gt 0`$, step not shortened) were applied to every run ("global") or only when a bound is finite ("bounded only"):
- **A:** $`\Delta^+ = 2\|Ds\|`$ if $`\rho \ge 1/2`$ and $`\|Ds\| \ge 0.9\Delta`$; **B:** the same for every $`\rho`$ in the band; **C:** B only after 3 such steps in a row;
- **D:** Nielsen's factor [[Nie99]](#ref-nie99), as Ceres applies it to its radius ([`levenberg_marquardt_strategy.cc` L158-165](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/levenberg_marquardt_strategy.cc#L158-L165)): $`\Delta^+ = \Delta/\max(1/3, 1 - (2\rho - 1)^3)`$, between $`0.89\Delta`$ and $`1.14\Delta`$;
- **E:** the rule of TRON ([[LM99]](#ref-lm99), (2.3) p. 1103 and p. 1119; [`tron.cpp` L134-152](https://github.com/cjlin1/liblinear/blob/ad7f66074e46c118915baaa3cb6070c761719674/tron.cpp#L134-L152) in LIBLINEAR) with a cap of $`2\Delta`$ instead of $`4\Delta`$ and the scaled norm $`\|Ds\|`$ instead of $`\|s\|`$: $`\Delta^+ = \max(\Delta/4, \min(t^*\|Ds\|, 2\Delta))`$, where $`t^*`$ minimizes the quadratic that interpolates $`\phi`$ along $`s`$, the quadratic interpolation MINPACK uses for $`\tau`$ after a poor step; **F:** E, but never below $`\Delta`$.

They were measured on the method with zeroing instead of the fixing rule, with the settings of [section 10.2](#102-test-sets-and-success-criterion), on the hard set, the MGH probe and an unbounded probe: the same 27 MGH problems from $`x_0`$ and $`10\,x_0`$ without bounds, with [`lmder`](../src/lmder.c), `lmdif` and [`lmstr`](../src/lmstr.c) in both modes (324 runs). Every rule solves the 84 hard runs. Every global rule changes 6 or 7 of the reference outputs of the unbounded tests ([`examples/ref`](../examples/ref)), and no bounded-only rule changes any; the last column lists the tests that then fail.

| Rule | MGH probe solved /774 (higher is better) | MGH probe evaluations (lower is better) | Unbounded probe solved /324 (higher is better) | Unbounded probe evaluations (lower is better) | `tlmbcc` calls (lower is better) | ctest failures (fewer is better) |
|---|---|---|---|---|---|---|
| MINPACK's (adopted) | 582 | 408038 | 266 | 89429 | 51555 | none |
| A, global | 587 | 373938 | 264 | 90664 | not measured | [`tlmderc_box`](../examples/tlmderc_box.c) |
| B, global | 602 | 357164 | 261 | 90201 | not measured | `tlmderc_box`, `crosscheck_lmfdrvc` |
| C, global | 577 | 398084 | 263 | 91997 | not measured | none |
| D, global | 570 | 432514 | 263 | 90822 | not measured | `tlmderc_box` |
| E, global | 588 | 334016 | 264 | 93141 | not measured | none |
| F, global | 580 | 439751 | 266 | 89577 | not measured | none |
| A, bounded only | 583 | 373134 | 266 | 89429 | 52749 | none |
| B, bounded only | 587 | 356980 | 266 | 89429 | 53496 | none |
| E, bounded only | 588 | 332117 | 266 | 89429 | 53418 | none |

Rules within constant multiples of $`\Delta`$ from below and above, as [[BMT90]](#ref-bmt90) (p. 314) allow, keep H4 and the theorem, but none of those tried moves the NONSCOMP valley: from the stalled point, every rule still reaches `maxfev`, with $`x_{25} - 1`$ between 0.090 and 0.094 (0.091 with MINPACK's rule), and so does a geodesic acceleration ([[TS12]](#ref-ts12), as in [[GSL]](#ref-gsl)), whose correction is $`2 \cdot 10^{-6}`$ of the step. Watson (MGH 11) accounts for most of the gains: $`-68973`$ of the $`-75921`$ evaluations of E, bounded only, which gains 13 runs and loses 7, 6 of them by `ftol` stops just above the margin of $`\|f\|_{\text{best}}`$. Applied to every run, the rules change the results of MINPACK's own drivers (B and E raise the total `nfev` of [`lmddrvc`](../examples/lmddrv.c), [`lmfdrvc`](../examples/lmfdrv.c) and [`lmsdrvc`](../examples/lmsdrv.c); B from 2962, 2354 and 3820 to 3082, 2638 and 3959), the test [`tlmderc_box`](../examples/tlmderc_box.c) (the [`lmder`](../src/lmder.c) example [`tlmderc`](../examples/tlmderc.c) with its bounds simulated by the change of variables of [section 2.1](#21-changes-of-variables)) fails with some of them, and they would also have to be applied to the f2c versions. Applied only when a bound is finite, they would change the iteration under inactive bounds, which the restart does only where the `xtol` test would stop the solver, and cost `tlmbcc` 2% to 4% more calls. Making the rule an option would need a new `mode` value, an API change. Among other codes, SciPy's `trf` and `dogbox`, [[GSL]](#ref-gsl) and [[CGT00]](#ref-cgt00) (Algorithm 6.1.5, $`\Delta^+ \le \Delta`$ in the band) do not grow the radius in the middle band; TRON does. MINPACK's rule is kept.

### 12.10 The difference retry

The retry of [section 5.1](#51-the-jacobian-of-lmdif_bc) was reached in two steps. Retrying a difference column only when it is exactly zero cured the linear function with $`x_1 \ge 0`$ (problem 11), but not with $`x_1 \ge \pm 2.98 \cdot 10^{-8}`$, where the column is 1 or 2 ulps of noise and the solver stopped at $`\|f\| = 3.162`$ instead of 2.449. Comparing each change with its own residual then stopped [`lmdif1_bc`](../src/lmdif1.c) on the helical valley with $`x_1 \le 0`$ at a wrong point, which comparing with the largest residual fixes; `tlmbcc` part 3 tests both runs. A difference step $`\eta`$ instead of $`\eta|x_j|`$ when $`|x_j| \lt \eta`$, tried against DECONVB before the fixing rule, removed the noisy columns there but not the slow progress ([appendix C.4](#c4-the-fixing-rule)).

### 12.11 Non-finite Jacobians on a bound

A non-finite Jacobian column stops the solver, also on a bound (`info` 0, [section 7](#7-edge-cases)), rather than freezing the variable when the infinite slope points out of the box ($`g_j = +\infty`$ at $`\ell_j`$, or $`-\infty`$ at $`u_j`$, where $`x_j`$ is optimal along $`e_j`$). Freezing would also need `lmstr_bc` to compute $`g_j`$ from the rows, since one infinite entry makes $`R`$ NaN and loses the sign; it would report a non-finite Jacobian that comes from a bug as a converged run with a zero variance; and the theorem of [section 9.3](#93-what-the-proof-gives), which assumes $`f`$ continuously differentiable on an open set containing the box, covers neither behaviour. A prototype of freezing was run on four problems with a $`\sqrt{x}`$ singularity on a face: HATFLDB from the four starts of `tlmbcc`, where the slope on the face points into the box, and three small ones from ten starts, where it points out of the box, either way (depending on another variable), or is NaN ($`\infty\cdot 0`$ gives a NaN where the residual vanishes on the face). Each start was run with the three long forms in `mode` 1 and 2, 84 runs, 28 of them with `lmdif_bc`, whose differences are finite on the face, with the settings of [section 10.2](#102-test-sets-and-success-criterion); the prototype is not in the repository. A run counts as solved if `info` is 1 to 4 and $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$. Runs solved (higher is better):

| Jacobian on the face | `lmder_bc` and `lmstr_bc`, of 56, stopping (adopted) | `lmder_bc` and `lmstr_bc`, of 56, freezing | `lmdif_bc`, of 28, either rule |
|---|---|---|---|
| exact (infinite or NaN on the face) | 0 | 24 | 28 |
| capped at the derivative at $`\sqrt\varepsilon`$ or at $`\varepsilon^2`$ | 56 | 56 (nothing to freeze) | 28 |

Freezing solved the 24 analytic-Jacobian runs whose slope points out of the box; the capped derivative solved all 84 runs, also with the huge cap $`1/(2\varepsilon)`$ (the derivative at $`\varepsilon^2`$), so the advice of a moderate cap rests on [section 11.3](#113-huge-jacobians-on-a-face), not on these runs.

### 12.12 The interface

The interface decisions are qualitative:
1. **Names:** [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c), [`lmstr_bc`](../src/lmstr.c) ("bound-constrained"), with the short forms [`lmder1_bc`](../src/lmder1.c), [`lmdif1_bc`](../src/lmdif1.c) and [`lmstr1_bc`](../src/lmstr1.c).
2. **`lmstr_bc` is included**, since freezing carries over to its triangular factor ([section 5.13](#513-lmstr_bc)).
3. **Argument order:** the bounds right after `x`, which they constrain, and `wab` at the end of the long forms; the rest is exactly `lmder`, `lmdif` or `lmstr`, so existing calls convert mechanically and the existing work arrays keep their meanings.
4. **A starting point outside the box is an error** (`info` 0, no call), as in SciPy's `least_squares` ([L901-902](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L901-L902)); clamping it silently would hide bugs in the caller. levmar projects it with a warning ([section 2.3](#23-projected-levenberg-marquardt-steps-and-line-searches)).
5. **Equal bounds** are allowed, unlike in SciPy, and cost no evaluation in `lmdif_bc`.
6. **No bounds for the equation solvers [`hybrd`](../src/hybrd.c) and [`hybrj`](../src/hybrj.c):** a root may not exist inside the box, and `lmder_bc` can be used on the equations instead.
7. **No f2c versions.** cminpack keeps two implementations of each routine in sync, the pure C one and the f2c conversion of the FORTRAN code. FORTRAN MINPACK has no bounded routines, so there is nothing to convert, and the `_bc` functions exist only in the pure C API, a deliberate exception to that rule.
8. **cmpfit's predicted-reduction error** was reported upstream, with a proposed fix ([section 2.2](#22-minpack-with-clipped-steps-cmpfit)).

## 13. API summary

The functions are declared in [`include/cminpack.h`](../include/cminpack.h), in every precision: `__cminpack_func__` names them (`lmder_bc`, `slmder_bc`, `ldlmder_bc`), and the callback types are those of [`lmder`](../src/lmder.c), [`lmdif`](../src/lmdif.c) and [`lmstr`](../src/lmstr.c). The man page [lmder_bc(3)](lmder_bc.3), also rendered as [HTML](lmder_bc.html), documents the arguments in full; in brief:
- **`lb`, `ub`:** arrays of $`n`$ bounds, or `NULL` for no bound on that side, right after `x`; elements may be infinite, and $`\ell_j = u_j`$ keeps $`x_j`$ constant ([section 7](#7-edge-cases)).
- **`x`:** on input, a starting point in the box; on output, the final estimate, in the box. A variable is on a bound exactly when $`x_j = \ell_j`$ or $`x_j = u_j`$.
- **`wab`:** a work array of $`3n`$ reals at the end of the long forms (the gradient, which must survive [`lmpar`](../src/lmpar.c), the Cauchy point and the Cauchy step, and between iterations the last step); it may be `NULL` if no bound is finite.
- **`lwa`:** at least $`8n + m`$ for [`lmder1_bc`](../src/lmder1.c) and [`lmstr1_bc`](../src/lmstr1.c), and $`mn + 8n + m`$ for [`lmdif1_bc`](../src/lmdif1.c).
- **Return value:** the `info` of the unbounded function ([section 3.2](#32-minpacks-levenberg-marquardt-iteration)), with the same meanings (the short forms map 8 to 4), except that with `mode` 1 the `xtol` test leaves out the variables whose scale is still the provisional 1 ([section 5.12](#512-the-stopping-tests)), and 0 for the invalid inputs and non-finite values of [section 7](#7-edge-cases).
- **Covariance:** [`covar`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar.c) and [`covar1`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar1.c) work on the returned `fjac` and `ipvt`. A frozen variable, or one with equal bounds, has a zero column, which `covar` treats as singular ([`src/covar.c` L79-85](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar.c#L79-L85)), so its variance is reported as 0, which is not an uncertainty estimate; `covar1` then divides the residual sum of squares by $`m`$ minus the estimated rank of the Jacobian, the number of free variables when the free columns have full rank ([`src/covar1.c` L151-160](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar1.c#L151-L160)).

For example, in C, with any precision's `real`:

```c
real lb[3] = { 0., 0.1, 0.5 }, ub[3] = { 2., 1.5, 2.3 };
real x[3] = { 1., 1., 1. }, fvec[15], fjac[15*3], wa[8*3 + 15];
int ipvt[3];
int info = __cminpack_func__(lmder1_bc)(fcn, &data, 15, 3, x, lb, ub,
                                        fvec, fjac, 15, tol, ipvt,
                                        wa, 8*3 + 15);
```

[`include/cminpackcpp.hpp`](../include/cminpackcpp.hpp) has the same six functions in namespace `cminpack`, with the same names and arguments, except that any callable (a lambda, a functor, a `std::function` or a plain function) takes the place of `fcn` and `p`; exceptions thrown by the callable, const callables and plain functions behave as in the other wrappers. The C++ API mirrors the C one, with raw pointers: the C++ Core Guidelines would prefer spans (I.13, F.24), but the header is meant to mirror the C API in every precision, header-only and in C++11, and a container-based layer would be a new API.

## References

Each entry links back to the sections that cite it (↩).

### Methods and software

- <a id="ref-bcl99"></a>**[BCL99]** M. A. Branch, T. F. Coleman, Y. Li, "A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems", SIAM J. Sci. Comput. 21(1), 1-23, 1999 (SciPy's `trf`). https://doi.org/10.1137/S1064827595289108 [↩ §2](#2-previous-work) [↩ §12](#12-alternatives-considered)
- <a id="ref-ceres"></a>**[Ceres]** Ceres Solver, http://ceres-solver.org/. Bounds handling in [`internal/ceres/trust_region_minimizer.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) (commit `5858496`). [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-ceres187"></a>**[Ceres187]** Ceres Solver issue 187, "Bounds constrained optimization algorithm is not correct", opened 2015, open as of 2026: https://github.com/ceres-solver/ceres-solver/issues/187 [↩ §2](#2-previous-work)
- <a id="ref-cgt92"></a>**[CGT92]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *LANCELOT: A Fortran Package for Large-Scale Nonlinear Optimization (Release A)*, Springer Series in Computational Mathematics 17, Springer, 1992. https://doi.org/10.1007/978-3-662-12211-2 [↩ §2](#2-previous-work)
- <a id="ref-cmpfit"></a>**[cmpfit]** C. B. Markwardt, cmpfit (MPFIT in C), https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html. The code was read in [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) of the mirror https://github.com/acinostroza/cmpfit at commit [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c). (The page https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html refuses automated requests and was not re-checked.) [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-cmpfit1"></a>**[cmpfit1]** cmpfit mirror issue 1, "Predicted reduction is too small after a step is shortened at a parameter limit", 2026: https://github.com/acinostroza/cmpfit/issues/1 [↩ §2](#2-previous-work)
- <a id="ref-galahad"></a>**[GALAHAD]** GALAHAD, including LANCELOT B: https://www.galahad.rl.ac.uk/ [↩ §2](#2-previous-work)
- <a id="ref-gsl"></a>**[GSL]** GNU Scientific Library, "Nonlinear Least-Squares Fitting": https://www.gnu.org/software/gsl/doc/html/nls.html (The page refuses automated requests and was not re-checked.) [↩ §12](#12-alternatives-considered)
- <a id="ref-jr75"></a>**[JR75]** F. James, M. Roos, "Minuit - a system for function minimization and analysis of the parameter errors and correlations", Comput. Phys. Commun. 10(6), 343-367, 1975. https://doi.org/10.1016/0010-4655(75)90039-9 [↩ §2](#2-previous-work)
- <a id="ref-kyf04"></a>**[KYF04]** C. Kanzow, N. Yamashita, M. Fukushima, "Levenberg-Marquardt methods with strong local convergence properties for solving nonlinear equations with convex constraints", J. Comput. Appl. Math. 172, 375-397, 2004. https://doi.org/10.1016/j.cam.2004.02.013. It was published again by mistake in volume 173; the erratum (vol. 177, p. 241, 2005, https://doi.org/10.1016/j.cam.2004.12.022) says to cite volume 172. [↩ §1](#1-introduction) [↩ §2](#2-previous-work) [↩ §12](#12-alternatives-considered) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-levmar"></a>**[levmar]** M. I. A. Lourakis, levmar 2.6, https://users.ics.forth.gr/~lourakis/levmar/ (tarball [`levmar-2.6.tgz`](https://users.ics.forth.gr/~lourakis/levmar/levmar-2.6.tgz)). The bounded solver is in `lmbc_core.c`, and the test problems are in `lmdemo.c`. [↩ §2](#2-previous-work) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §10](#10-evaluation) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-lm99"></a>**[LM99]** C.-J. Lin, J. J. Moré, "Newton's method for large bound-constrained optimization problems", SIAM J. Optim. 9(4), 1100-1127, 1999 (TRON). https://doi.org/10.1137/S1052623498345075 [↩ §2](#2-previous-work) [↩ §12](#12-alternatives-considered)
- <a id="ref-lmfit"></a>**[lmfit]** lmfit's constraint hint, archived: https://web.archive.org/web/20190204223728/http://apps.jcns.fz-juelich.de/doku/sc/lmfit:constraints [↩ §2](#2-previous-work)
- <a id="ref-lmfit-py"></a>**[lmfit-py]** lmfit-py, "Bounds implementation": https://lmfit.github.io/lmfit-py/bounds.html [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-mar09"></a>**[Mar09]** C. B. Markwardt, "Non-linear least squares fitting in IDL with MPFIT", ASP Conference Series 411, 251, 2009. https://arxiv.org/abs/0902.2850 [↩ §2](#2-previous-work)
- <a id="ref-nie99"></a>**[Nie99]** H. B. Nielsen, "Damping parameter in Marquardt's method", technical report IMM-REP-1999-05, Technical University of Denmark, 1999. http://www2.imm.dtu.dk/documents/ftp/tr99/tr05_99.pdf [↩ §12](#12-alternatives-considered)
- <a id="ref-scipy"></a>**[SciPy]** SciPy `least_squares`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-tgt07"></a>**[TGT07]** A. Tröltzsch, S. Gratton, Ph. L. Toint, "Benchmarking of bound-constrained optimization software", CERFACS working note WN/PA/07/143, 2007. https://www.cerfacs.fr/algor/reports/2007/WN_PA_07_143.pdf [↩ §2](#2-previous-work)
- <a id="ref-ts12"></a>**[TS12]** M. K. Transtrum, J. P. Sethna, "Improvements to the Levenberg-Marquardt algorithm for nonlinear least-squares minimization", 2012. https://arxiv.org/abs/1201.5885 [↩ §12](#12-alternatives-considered)
- <a id="ref-vl04"></a>**[VL04]** C. Voglis, I. E. Lagaris, "A rectangular trust region dogleg approach for unconstrained and bound constrained nonlinear optimization", WSEAS International Conference on Applied Mathematics, 2004 (SciPy's `dogbox`; no DOI). https://www.cs.uoi.gr/~lagaris/papers/PREPRINTS/dogbox.pdf [↩ §2](#2-previous-work)

### Convergence theory

- <a id="ref-bm88"></a>**[BM88]** J. V. Burke, J. J. Moré, "On the identification of active constraints", SIAM J. Numer. Anal. 25(5), 1197-1211, 1988. https://doi.org/10.1137/0725068 [↩ §2](#2-previous-work) [↩ §9](#9-convergence)
- <a id="ref-bmt90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §11](#11-limitations) [↩ §12](#12-alternatives-considered)
- <a id="ref-cgst93"></a>**[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009 The content cited, (2.13), was not checked against the paper. [↩ §2](#2-previous-work) [↩ §9](#9-convergence)
- <a id="ref-cgt00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. Chapter 12: first-order convergence p. 459, keeping the Cauchy step's active constraints p. 461, identification Theorem 12.3.8 and Corollary 12.3.9. https://doi.org/10.1137/1.9780898719857 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §12](#12-alternatives-considered)
- <a id="ref-cgt88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029 [↩ §2](#2-previous-work) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §11](#11-limitations) [↩ §12](#12-alternatives-considered)
- <a id="ref-ckprs13"></a>**[CKPRS13]** P. D. Conejo, E. W. Karas, L. G. Pedroso, A. A. Ribeiro, M. Sachine, "Global convergence of trust-region algorithms for convex constrained minimization without derivatives", Appl. Math. Comput. 220, 324-330, 2013. https://doi.org/10.1016/j.amc.2013.06.041 The content cited was not checked against the paper. [↩ §9](#9-convergence)
- <a id="ref-mor78"></a>**[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in Numerical Analysis, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700 [↩ §1](#1-introduction) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §9](#9-convergence)
- <a id="ref-mor88"></a>**[Mor88]** J. J. Moré, "Trust regions and projected gradients", in System Modelling and Optimization, Lecture Notes in Control and Information Sciences 113, 1-13, Springer, 1988. https://doi.org/10.1007/BFb0042769 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence)

### Test problems and benchmarking

- <a id="ref-acmx92"></a>**[ACMX92]** B. M. Averick, R. G. Carter, J. J. Moré, G.-L. Xue, "The MINPACK-2 test problem collection", Argonne National Laboratory, ANL/MCS-TM-150 (Revised), 1992 (preprint MCS-P153-0692); section 2.6, the human heart dipole, and sections 2.7 and 2.8, the combustion of propane. https://doi.org/10.2172/79972. The Fortran code is at https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/ ([`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f), [`dcpffj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcpffj.f) and [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f); [`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f) was read from the Internet Archive's copy, the server returning errors when the problems were transcribed). (The ftp.mcs.anl.gov files refuse automated requests and were not re-checked.) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-cgt88b"></a>**[CGT88b]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Testing a class of methods for solving minimization problems with simple bounds on the variables", Math. Comp. 50(182), 399-430, 1988. https://doi.org/10.1090/S0025-5718-1988-0929544-3 [↩ §10](#10-evaluation)
- <a id="ref-df95"></a>**[DF95]** S. P. Dirkse, M. C. Ferris, "MCPLIB: a collection of nonlinear mixed complementarity problems", Optim. Methods Softw. 5(4), 319-345, 1995. https://doi.org/10.1080/10556789508805619. The GAMS files are at ftp://ftp.cs.wisc.edu/math-prog/mcplib/gams/ (`mathinum.gms`). [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-dm02"></a>**[DM02]** E. D. Dolan, J. J. Moré, "Benchmarking optimization software with performance profiles", Math. Programming 91, 201-213, 2002. https://doi.org/10.1007/s101070100263 [↩ §10](#10-evaluation)
- <a id="ref-dstvb18"></a>**[dSTVB18]** D. di Serafino, G. Toraldo, M. Viola, J. Barlow, "A two-phase gradient method for quadratic programming problems with a single linear constraint and bounds on the variables", SIAM J. Optim. 28(4), 2809-2838, 2018; section 5.1 spells out the generator of [[MT89]](#ref-mt89). https://doi.org/10.1137/17M1128538, https://arxiv.org/abs/1705.01797 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-fjs97"></a>**[FJS97]** F. Facchinei, J. Júdice, J. Soares, "Generating box-constrained optimization problems", ACM Trans. Math. Software 23(3), 443-447, 1997, https://doi.org/10.1145/275323.275331; and "Algorithm 774: FORTRAN subroutines for generating box-constrained optimization problems", ibid., 448-450, https://doi.org/10.1145/275323.275332 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-fp99"></a>**[FP99]** C. A. Floudas, P. M. Pardalos et al., *Handbook of Test Problems in Local and Global Optimization*, Kluwer, 1999. https://doi.org/10.1007/978-1-4757-3040-1 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-got15"></a>**[GOT15]** N. I. M. Gould, D. Orban, Ph. L. Toint, "CUTEst: a constrained and unconstrained testing environment with safe threads for mathematical optimization", Comput. Optim. Appl. 60, 545-557, 2015 (HATFLDB, HATFLDC). https://doi.org/10.1007/s10589-014-9687-3 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-hs81"></a>**[HS81]** W. Hock, K. Schittkowski, *Test Examples for Nonlinear Programming Codes*, Lecture Notes in Economics and Mathematical Systems 187, Springer, 1981. https://doi.org/10.1007/978-3-642-48320-2 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-kp07"></a>**[KP07]** C. Kanzow, S. Petra, "Projected filter trust region methods for a semismooth least squares formulation of mixed complementarity problems", Optim. Methods Softw. 22(5), 713-735, 2007. https://doi.org/10.1080/10556780701296455 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-ks86"></a>**[KS86]** M. Kojima, S. Shindo, "Extension of Newton and quasi-Newton methods to systems of PC¹ equations", J. Oper. Res. Soc. Japan 29(4), 352-375, 1986; problem 1, p. 369. https://doi.org/10.15807/jorsj.29.352 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-les91"></a>**[Les91]** M. Lescrenier, "Convergence of trust region algorithms for optimization with bounds when strict complementarity does not hold", SIAM J. Numer. Anal. 28(2), 476-495, 1991 (NONSCOMP). https://doi.org/10.1137/0728026 [↩ §2](#2-previous-work) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-mat87"></a>**[Mat87]** L. Mathiesen, "An algorithm based on a sequence of linear complementarity problems applied to a Walrasian equilibrium model: an example", Math. Programming 37, 1-18, 1987. https://doi.org/10.1007/BF02591680 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-mgh81"></a>**[MGH81]** J. J. Moré, B. S. Garbow, K. E. Hillstrom, "Testing unconstrained optimization software", ACM Trans. Math. Software 7(1), 17-41, 1981 (the problems in cminpack's [`examples/ssqfcn.c`](../examples/ssqfcn.c) and [`examples/vecfcn.c`](../examples/vecfcn.c)). https://doi.org/10.1145/355934.355936 [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-minlplib"></a>**[MINLPLib]** MINLPLib, a library of mixed-integer and continuous nonlinear programming instances, https://www.minlplib.org/ (`ex14_1_3.gms` and its solution file `ex14_1_3.p1.sol`). [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-mt89"></a>**[MT89]** J. J. Moré, G. Toraldo, "Algorithms for bound constrained quadratic programming problems", Numer. Math. 55, 377-400, 1989. https://doi.org/10.1007/BF01396045 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-nas84"></a>**[Nas84]** S. G. Nash, "Newton-type minimization via the Lanczos method", SIAM J. Numer. Anal. 21(4), 770-788, 1984 (GENROSEB). https://doi.org/10.1137/0721052 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-pm88"></a>**[PM88]** S. K. Park, K. W. Miller, "Random number generators: good ones are hard to find", Commun. ACM 31(10), 1192-1201, 1988. https://doi.org/10.1145/63039.63042 [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-scipy-tests"></a>**[SciPy-tests]** SciPy's tests, [`scipy/optimize/tests/test_least_squares.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py) (commit `e40beba`). [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ App. A](#appendix-a-the-test-problems)
- <a id="ref-sif"></a>**[SIF]** The CUTEst SIF test problems, https://github.com/ralna/sif at commit [`5458867`](https://github.com/ralna/sif/tree/54588673de0b7105a0e78d432a767236cbfd27a4): [`HATFLDB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDB.SIF), [`HATFLDC.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDC.SIF), [`NONSCOMP.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/NONSCOMP.SIF), [`GENROSEB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/GENROSEB.SIF), [`HS25.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HS25.SIF), [`DECONVB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DECONVB.SIF), [`LINVERSE.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/LINVERSE.SIF) and [`PALMER1.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/PALMER1.SIF). The first five were read from the original Bitbucket workspace, now deactivated, and the other three from this mirror. [↩ App. A](#appendix-a-the-test-problems)

## Appendix A. The test problems

This appendix gives the sources, bounds, starting points and solutions of the 24 problems of [`tlmbcc`](../examples/tlmbcc.c) listed in [section 3.4](#34-the-test-problems), what each one stresses, the construction of the FJS problems, and the problems of the second hard set that `tlmbcc` does not include.

### A.1 The problems of `tlmbcc`

The table has no numerical results; $`n`$ is the number of variables and $`m`$ of residuals. Problems 1 to 11 come mostly from levmar's demo program [[levmar]](#ref-levmar) (`lmdemo.c`; levmar is distributed as a tarball, so its code is cited by file and line) or from SciPy's tests [[SciPy-tests]](#ref-scipy-tests), so that the same cases can be run with those solvers. Problems 12 to 17 come from a search for problems that are hard *because of the bounds*: degenerate and nearly degenerate solutions, nonzero residuals with many active bounds, bad scaling, and functions undefined outside the box. They were transcribed from their primary sources: the CUTEst SIF files [[SIF]](#ref-sif) (NONSCOMP, GENROSEB, HS25; SIF variables have a lower bound of 0 unless declared free), the MINPACK-2 report and its Fortran code [[ACMX92]](#ref-acmx92), the paper of Kojima and Shindo [[KS86]](#ref-ks86), and the generator of Moré and Toraldo [[MT89]](#ref-mt89) as spelled out by [[dSTVB18]](#ref-dstvb18). Problems 18 to 24 come from the second hard set of [section 10.2](#102-test-sets-and-success-criterion): the SIF files again (DECONVB, LINVERSE, PALMER1), the Fortran code of MINPACK-2 (the heart dipole), MINLPLib [[MINLPLib]](#ref-minlplib) (EX14_1_3, from [[FP99]](#ref-fp99)), MCPLIB [[DF95]](#ref-df95) (Mathiesen's equilibrium [[Mat87]](#ref-mat87)), and our least-squares adaptation of the generator of Facchinei, Júdice and Soares [[FJS97]](#ref-fjs97), described after the table.

| # | Problem and source | $`n`$, $`m`$ | Bounds | Start | Solution |
|---|---|---|---|---|---|
| 1 | **HS1**: Rosenbrock with one bound ([[HS81]](#ref-hs81) problem 1; `lmdemo.c` lines 377 and 1029) | 2, 2 | $`x_2 \ge -1.5`$ | $`(-2, 1)`$ | $`(1, 1)`$, bound inactive |
| 2 | **Rosenbrock** with the bounds of SciPy's [`test_rosenbrock_bounds`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L506-L528), five runs | 2, 2 | $`x_2 \ge 1.5`$; $`x_1 \le 1`$ and $`x_2 \ge 1.5`$; $`[1, 3] \times [1.5, 3]`$; $`[-50, 0.5] \times [0, 100]`$ | $`(2, 2)`$ and $`(-2, 2)`$; $`(0, 2)`$; $`(2, 2)`$; $`(-1.2, 1)`$ | $`(1, 1.5)`$ and $`(0.5, 0.25)`$ checked |
| 3 | **Modified HS21** ([[HS81]](#ref-hs81) problem 21, without its linear constraint, which is inactive; `lmdemo.c` lines 400 and 1045) | 2, 2 | $`2 \le x_1 \le 50`$, $`-50 \le x_2 \le 50`$ | $`(3, -1)`$ | $`(2, 0)`$, on a bound |
| 4 | **HATFLDB** (levmar's version, `lmdemo.c` lines 424 and 1061; also in CUTEst [[GOT15]](#ref-got15)): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$; also with a "huge Jacobian", a derivative of $`1/(2\varepsilon)`$ at 0 | 4, 4 | $`x \ge 0`$, $`x_2 \le 0.8`$, as in `lmdemo.c` (CUTEst's [`HATFLDB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDB.SIF) has $`x \ge 10^{-7}`$) | $`x_i = 0.1`$; also with $`x_3 = 0`$, with $`x_2 = 0`$, and with $`x_3 = x_4 = 0`$ | $`(0.947214, 0.8, 0.64, 0.4096)`$ |
| 5 | **HATFLDC**, levmar's version (`lmdemo.c` lines 463 and 1079): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$ for $`1 \lt i \lt n`$, $`f_n = x_n - 1`$. CUTEst's [`HATFLDC.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDC.SIF) [[GOT15]](#ref-got15) is another function, with $`n = 25`$, $`f_i = x_{i+1} - x_i^2`$ and $`x_n`$ free | 4, 4 | $`0 \le x \le 10`$ | $`x_i = 0.9`$ | $`(1, 1, 1, 1)`$, interior |
| 6 | **Equilibrium combustion** ([[FP99]](#ref-fp99) problem 14.1.2; `lmdemo.c` lines 672 and 1096; [[KYF04]](#ref-kyf04), Table 1): the reduced formulation of the combustion of propane of MINPACK-2 ([[ACMX92]](#ref-acmx92) section 2.8, [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f), after Meintjes and Morgan), except for one coefficient: `lmdemo.c` has `3*R10*x2^2` in $`f_2`$ where MINPACK-2's report and [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f) have `2*R10*x2^2`, and this test keeps `3*R10` to stay comparable with levmar. MINPACK-2's version is the one consistent with the full formulation (problem 15): its positive root is the image of the solution of problem 15 in the element variables, to 12 digits, so `3*R10` is a typo in `lmdemo.c`. MINPACK-2's system has four real solutions, only one with all components positive | 5, 5 | $`10^{-4} \le x \le 100`$ | every $`x_i`$ on its lower bound | $`(0.0034, 31.3265, 0.0684, 0.8595, 0.0370)`$, zero residual |
| 7 | **Bounded Broyden tridiagonal** ([[MGH81]](#ref-mgh81) problem 30, as in [`vecfcn.c`](../examples/vecfcn.c); bounds as in SciPy's [`BroydenTridiagonal`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L93-L107)) | 100, 100 | $`\ell`$ from $`-2`$ to $`-1.5`$, $`u`$ from $`-0.8`$ to $`0`$, perturbed with a fixed seed | $`x_i = -1`$, perturbed, strictly feasible | many active bounds |
| 8 | **Degenerate bound**: Rosenbrock | 2, 2 | $`x_1 \le 1`$ | $`(-1.2, 1)`$ | $`(1, 1)`$, on the bound with $`g_1 = 0`$ |
| 9 | **A bound right next to the start**: Rosenbrock | 2, 2 | $`x_1 \le -1.2 + 100\,\varepsilon \cdot 1.2`$ | $`(-1.2, 1)`$ | on the bound |
| 10 | **A narrow box and equal bounds** (HATFLDC) | 4, 4 | problem 5, with $`x_1 \in [1 - \sqrt{\varepsilon}/10,\ 1 + \sqrt{\varepsilon}/10]`$ and $`\ell_3 = u_3 = 1`$ | $`x_i = 0.9`$, except $`x_1 = \ell_1`$ and $`x_3 = 1`$ | $`(1, 1, 1, 1)`$ |
| 11 | **Linear function, full rank** (MGH 1 in [`ssqfcn.c`](../examples/ssqfcn.c), from [[MGH81]](#ref-mgh81)), three runs | 5, 10 | $`x_1 \ge c`$, $`c \in \{0, 2\sqrt{\varepsilon}, -2\sqrt{\varepsilon}\}`$ | $`x_i = 1`$ | $`(c, -1, \dots, -1)`$ |
| 12 | **NONSCOMP** ([`NONSCOMP.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/NONSCOMP.SIF); [[Les91]](#ref-les91)): $`f_1 = x_1 - 1`$, $`f_i = 2(x_i - x_{i-1}^2)`$ (the SIF group scale 0.25 gives the factor 2) | 10, 10; and 25, 25 | $`-100 \le x \le 100`$, and $`x_i \ge 1`$ for odd $`i`$ | $`x_i = 3`$ | $`x = 1`$, zero residual, every bound $`x_i \ge 1`$ active with $`g_i = 0`$ |
| 13 | **GENROSEB** ([`GENROSEB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/GENROSEB.SIF), the generalized Rosenbrock function of [[Nas84]](#ref-nas84), problem 5, with bounds): $`f_1 = 1`$ (the SIF constant group), then $`10(x_i - x_{i-1}^2)`$ and $`x_i - 1`$ for $`i = 2, \dots, n`$ | 5, 9 and 10, 19 | $`0.2 \le x \le 0.5`$ | $`x_i = i/(n+1)`$, projected onto the box (the SIF start is outside it) | computed: $`(0.5, t, 0.2, \dots, 0.2)`$, $`t = 0.3193983219241599585\ldots`$ |
| 14 | **HS25** ([[HS81]](#ref-hs81) problem 25; [`HS25.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HS25.SIF)): $`f_i = \exp\bigl(-(u_i - x_2)^{x_3}/x_1\bigr) - i/100`$, $`u_i = 25 + (-50\ln(i/100))^{2/3}`$, $`i = 1, \dots, 99`$ | 3, 99 | $`0.1 \le x_1 \le 100`$, $`0 \le x_2 \le 25.6`$, $`0 \le x_3 \le 5`$ | $`(100, 12.5, 3)`$, $`x_1`$ on its upper bound; with `mode` 1 and with `mode` 2 | $`(50, 25, 1.5)`$, zero residual, interior |
| 15 | **Combustion of propane, full formulation** ([[ACMX92]](#ref-acmx92) section 2.7, [`dcpffj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcpffj.f), with MINPACK-2's parameters `p` = 40 and `R` = 10): 11 equations in the moles of 10 products and their total, with square roots of products of variables and $`p/x_{11}`$ | 11, 11 | $`x \ge 0`$ | MINPACK-2's $`x_s`$, and $`10\,x_s`$ | computed, all positive, zero residual: $`x_1 = 2.915725423895224`$, $`x_6 = 7.227665908841685 \cdot 10^{-4}`$, $`x_8 = 4.210996933917681 \cdot 10^{-4}`$, $`x_{11} = 27.06223781579009`$ (all 11 to 22 digits in [`tlmbcc.c`](../examples/tlmbcc.c)) |
| 16 | **Kojima-Shindo** ([[KS86]](#ref-ks86), problem 1), a nonlinear complementarity problem $`x \ge 0`$, $`F(x) \ge 0`$, $`x^\top F(x) = 0`$, as the bounded system $`(F(x) - y,\ x_1 y_1, \dots, x_4 y_4) = 0`$ in $`z = (x, y)`$ (this least-squares form is ours) | 8, 8 | $`z \ge 0`$ | $`x = (2, 2, 2, 2)`$ and $`(1, 0, 0, 1)`$ (their $`(1, -1, -1, 1)`$ projected), $`y = \max(F(x), 0)`$ | $`x^* = (\sqrt6/2, 0, 0, 1/2)`$, $`y^* = F(x^*) = (0, 2 + \sqrt6/2, 0, 0)`$, degenerate: $`x_3 = 0`$ and $`F_3 = 0`$ |
| 17 | **Moré-Toraldo generator** ([[MT89]](#ref-mt89), as in [[dSTVB18]](#ref-dstvb18) section 5.1), five seeds, as linear least squares (below) | 30, 30 | $`[-1, 1]`$, with $`\ell_j`$ or $`u_j`$ at $`x^*_j`$ for the active variables | about a fraction `nax0` of the variables on a bound, the others at the midpoint | $`x^*`$ by construction |
| 18 | **DECONVB** ([`DECONVB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DECONVB.SIF), a deconvolution problem of J. P. Rasson): $`f_k = \sum_{i=1}^{11} s_i c_{k-i+1} - t_k`$, $`k = 1, \dots, 40`$, with $`c_j = 0`$ for $`j \le 0`$ (the SIF fixes them), padded with 11 zero residuals, since MINPACK needs $`m \ge n`$ | 51, 51 | $`c \ge 0`$, $`0 \le s \le 3`$ | the SIF's: $`c = 0`$, and $`s_6 = 3`$ (41 variables on a bound) | zero residual, not unique |
| 19 | **LINVERSE** ([`LINVERSE.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/LINVERSE.SIF), with its parameter $`N = 10`$): residuals bilinear in the diagonal $`A_i`$ and subdiagonal $`B_i`$ of a lower bidiagonal matrix, with coefficients $`\sin i \cos j`$ (written out in [`tlmbcc.c`](../examples/tlmbcc.c)) | 19, 27 | $`A_i \ge 10^{-8}`$ | $`-1`$, projected: every $`A_i`$ on its bound | $`\lVert f\rVert ^2 = 6`$, not unique |
| 20 | **Human heart dipole**, data sets 1 and 3 ([[ACMX92]](#ref-acmx92) section 2.6, [`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f)) | 8, 8 | $`-20 \le x \le 20`$ and $`x_1 \le 0`$ (the tasks `XL` and `XU` of `dhhdfj.f`) | `XS`, projected: for set 1, $`x_1 = 0.299`$ becomes 0 | set 1: interior, zero residual, computed: $`x_1 = -6.32 \cdot 10^{-3}`$ (all 8 to 22 digits in [`tlmbcc.c`](../examples/tlmbcc.c)); set 3: $`\lVert f\rVert  = 2.2 \cdot 10^{-3}`$, on the bound $`x_8 = -20`$ |
| 21 | **FJS**: our least-squares adaptation of [[FJS97]](#ref-fjs97) (below), on extended Rosenbrock ([[MGH81]](#ref-mgh81) problem 21, $`n = 10`$), Brown badly scaled (problem 4) and Powell singular (problem 13): FJS_EXTROS_A, FJS_BROWNBS_A and _B, FJS_POWSING_B | 10, 15; 2, 4; 4, 5 | a bound at $`\bar x`$ on 8, 2 and 2 variables (below) | the MGH start, projected | $`\bar x`$, by construction |
| 22 | **PALMER1** ([`PALMER1.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/PALMER1.SIF)): $`f_i = A X_i^2 + B/(C + X_i^2/D) - Y_i`$, 31 data points | 4, 31 | $`B, C, D \ge 10^{-5}`$ | $`(1, 1, 1, 1)`$ | not unique: $`\lVert f\rVert ^2 = 11754.6025\ldots`$ on a curve |
| 23 | **EX14_1_3** (MINLPLib's `ex14_1_3.gms`; [[FP99]](#ref-fp99) problem 14.1.3, from Bullard and Biegler): the GAMS model minimizes the largest $`\lVert e_i\rVert `$, so the residuals are $`e = (10^4 x_1 x_2 - 1,\ e^{-x_1} + e^{-x_2} - 1.001)`$ | 2, 2 | $`5.49 \cdot 10^{-6} \le x_1 \le 4.553`$, $`0.0021961 \le x_2 \le 18.21`$ | the midpoint of the box, and its lower corner | $`(1.45067 \cdot 10^{-5}, 6.89335)`$, interior, zero residual |
| 24 | **Mathiesen's Walrasian equilibrium** (MCPLIB's `mathinum.gms`, [[Mat87]](#ref-mat87)), with the price $`p_3 = 3`$ fixed as in the GAMS file: $`x = (y, p_1, p_2) \ge 0`$, $`F(x) \ge 0`$, $`x^\top F(x) = 0`$ with $`F = \bigl(p_2 + 3 - p_1,\ y - 0.9(5p_2 + 9)/p_1,\ 5 - y - 0.1(5p_2 + 9)/p_2\bigr)`$, in the least-squares form of problem 16, $`z = (x, w)`$ | 6, 6 | $`z \ge 0`$, and $`p \ge 10^{-3}`$ | GAMS runs 1 and 3, $`(y, p_1, p_2) = (2.5, 5.5, 1.5)`$ and $`(2.5, 1.5, 1.5)`$, $`w = \max(F, 0)`$ | $`x^* = (3, 3.6, 0.6)`$, $`w^* = 0`$ |

What each problem stresses:

1. The curved valley: steps may hit the bound and be shortened, but the solver must leave it, since it is inactive at the solution.
2. Solutions on a bound with a nonzero residual, approached from either side of the valley.
3. Linear residuals, so the model is exact and few iterations should be needed.
4. The $`\sqrt{x_i}`$ terms are undefined (NaN) below 0 and have an infinite derivative at 0, so no trial point or difference step may leave the box, and $`J`$ is unbounded near the lower bounds. The solution is on the bound $`x_2 \le 0.8`$. The analytic Jacobian uses the derivative at $`\sqrt{\varepsilon}`$ below $`\sqrt{\varepsilon}`$ (the forward difference at 0 is of the same order), and the huge-Jacobian variant tests the scaling rules. The lower bound 0, levmar's, puts the singularity of $`d\sqrt{x}/dx`$ on the face; CUTEst's $`10^{-7}`$ keeps the derivative finite in the box.
5. Inactive bounds, again with $`\sqrt{x_i}`$: the result must match the unbounded solution.
6. Starting in a corner, with every variable on a bound at the first iteration, and variables over four orders of magnitude, which tests the scaling. [[KYF04]](#ref-kyf04) report 10 iterations and 11 evaluations.
7. Many bounds becoming active together. cmpfit's shortening adds at most one active bound per step; the Cauchy step can add many. (SciPy's `BroydenTridiagonal` uses a different coefficient in the same family; this test uses the MGH function of [`vecfcn.c`](../examples/vecfcn.c).)
8. Strict complementarity fails, so identification is not guaranteed; stationarity and the solution are checked.
9. The first step is cut to about $`100\,\varepsilon`$, in a variable not yet frozen, and the bound is closer than the difference step.
10. A box narrower than the finite-difference step, and equal bounds.
11. The first step lands on the bound and leaves the other variables within rounding of $`c`$.
12. Degenerate by design [[Les91]](#ref-les91): half of the bounds are active at the solution with a zero gradient, and the iterates approach those bounds from inside, where the Newton step overshoots them ($`x_i = 1 - (x_{i-1} - 1)^2`$ after a Newton step that puts $`x_{i-1}`$ at 1). The Jacobian is lower bidiagonal with a condition number of about $`2^{n-1}`$.
13. A nonzero residual with many active bounds: the box excludes the unconstrained minimizer, and at the solution $`x_1`$ is on its upper bound, $`x_3, \dots, x_n`$ on their lower bounds (all non-degenerate), and only $`x_2`$ is free. The SIF file gives the unconstrained minimum value, not this solution, which was computed: the solvers give this active set in every precision, and the first-order conditions on $`x_2`$ reduce to $`200t^3 + 61t - 26 = 0`$, whose derivative is positive, so $`t`$ is its only real root, computed with 50-digit Newton iterations; the gradient components on the active bounds then have the right signs.
14. Bad scaling at the start: the residuals there are flat ($`\exp(-(u_i - 12.5)^3/100) \le e^{-22}`$), so the Jacobian columns of $`x_2`$ and $`x_3`$ have norms of about $`10^{-9}`$, and $`x_1`$ starts on a bound. The bound $`x_2 \le 25.6`$ is 0.032 from $`u_{99} = 25.632`$, where $`(u_i - x_2)^{x_3}`$ stops being defined. The SIF file truncates the exponent $`2/3`$ to 0.66666666666; the test uses $`2/3`$, which gives the zero residual at $`(50, 25, 1.5)`$.
15. Square roots of products of variables and of $`p/x_{11}`$, so the function is undefined outside the box; MINPACK-2 notes that from $`10\,x_s`$ an unconstrained solver is likely to generate an iterate with a negative component. The derivatives of the square roots use the cap of problem 4. MINPACK-2 gives no solution; the one in the table was computed with the three solvers from both starts (the same point, $`\|f\| \approx 10^{-14}`$) and checked independently by Newton's method in 50-digit decimal arithmetic, which converges quadratically from it and moves it by $`3 \cdot 10^{-15}`$; all its components are positive, so no bound is active.
16. A degenerate complementarity solution: at $`x^*`$, $`x_3 = y_3 = 0`$, both on their bounds, so the residual $`x_3 y_3`$ has a zero gradient there and $`J`$ is singular. Kojima and Shindo's problem has a second, non-degenerate solution, $`x = (1, 0, 3, 0)`$; from both starts, the three solvers reach the degenerate one. A semismooth least-squares formulation, as in [[KP07]](#ref-kp07), would be another test.
17. Known solutions with a chosen structure. The generator ([[dSTVB18]](#ref-dstvb18) section 5.1, for bound-constrained quadratic programs, `linear` = 0) draws $`x^* \in (-1, 1)^n`$, $`H = G \Lambda G^\top`$ with $`G`$ a product of three Householder reflections and $`\Lambda = \mathrm{diag}(10^{\text{ncond}\,(i-1)/(n-1)})`$, a set of active variables (fraction `naxsol`), of which a fraction `degvar` are degenerate (a zero gradient component $`g^*_i`$) and the others have $`|g^*_i| = 10^{-\theta_i\,\text{ndeg}}`$, $`\theta_i \in (0, 1)`$, and the bounds that make $`x^*`$ stationary. Here $`H`$ is positive definite (`zeroeig` = `negeig` = 0), so $`x^*`$ is the solution, and the problem is written as $`f(x) = J(x - x^*) + \Lambda^{-1/2}G^\top g^*`$ with $`J = \Lambda^{1/2}G^\top`$, so that $`J^\top J = H`$ and the gradient at $`x^*`$ is $`g^*`$: a nonzero residual. The random numbers come from the minimal standard generator of Park and Miller [[PM88]](#ref-pm88), drawn in a fixed order (described in [`tlmbcc.c`](../examples/tlmbcc.c)), so the problems are the same on every platform and in every precision. The five seeds: (1) degenerate, `degvar` = 0.5 (13 of the 16 active bounds degenerate); (2) and (3) nearly degenerate, `ndeg` = 3 and 6 (gradient components on the active bounds down to $`1.3 \cdot 10^{-3}`$ and $`1.9 \cdot 10^{-6}`$), with 10% of the variables on a bound at the start for seed 3; (4) `ncond` = 4, half the variables on a bound at the start; (5) `ncond` = 6, 28 of the 30 bounds active, 90% of the variables on a bound at the start.
18. A zero residual with minimizers on faces, many variables starting on a bound, and $`n = 51`$. SciPy's `trf`, and cminpack with `mode` 2 under the reject rule of [section 12.2](#122-the-safeguards-repair), stop at a face minimizer with $`\|f\| = 0.058`$ and 20 active bounds.
19. Nearly degenerate bounds: at the solutions found, six $`A_i`$ are on their bounds with multipliers of $`2 \cdot 10^{-10}`$ to $`5 \cdot 10^{-8}`$; cmpfit stopped at $`\|f\| = 2.685`$, against $`\sqrt 6 = 2.449`$.
20. Set 1: $`x_1`$ starts on its bound, and the solution is $`0.006`$ inside it; `mode` 1 and `mode` 2 reach different points. Its solution was computed with [`lmder1_bc`](../src/lmder1.c) and refined by Newton's method in 60-digit arithmetic, which converges quadratically from it. Set 3: both zero-residual points lie outside the box, so, contrary to [[ACMX92]](#ref-acmx92), which says that the solutions lie in $`[-20, 20]^8`$, the solution has a nonzero residual, with $`x_8 = -20`$ active and a multiplier of $`2 \cdot 10^{-5}`$ (found by random multistart). From `XS`, every solver of [section 10.4](#104-the-second-hard-set) stops at a local minimizer with $`x_1 = 0`$ and $`x_7 = -20`$, $`\|f\| = 0.10`$.
21. Known multipliers, from degenerate to 1, with the free variables and the singular or badly scaled directions of the MGH functions (below).
22. Rank deficiency next to a bound: $`f`$ depends on $`B`$, $`C`$ and $`D`$ only through $`BD`$ and $`CD`$, so $`J`$ has rank 3, and the solutions form a curve that ends on $`C = 10^{-5}`$. Every solver of [section 10.4](#104-the-second-hard-set) but levmar stops with a stationarity measure of $`7 \cdot 10^{-3}`$ to 1.
23. Bad scaling, $`\|f(x_0)\| = 2 \cdot 10^5`$ from the midpoint. cminpack stops at stationary points on bounds from both starts, from the corner at a local minimizer on $`x_2 = 0.0021961`$ ($`g_2 = 18.6`$, $`\|f\| = 0.95`$), where SciPy (both starts) and cmpfit (from the corner) find the root.
24. A second complementarity problem, non-degenerate, whose function has poles at $`p = 0`$, next to the bounds.

### A.2 The FJS problems

**The FJS problems.** The generator of [[FJS97]](#ref-fjs97) makes a chosen point $`\bar x`$ stationary on a box with chosen multipliers $`\beta_i`$, by adding $`\pm\beta_i (x_i - \bar x_i)`$ to a function. Our least-squares adaptation takes an MGH residual $`r`$ whose only zero in the box is $`\bar x`$, and appends one residual per bound active at $`\bar x`$ with $`\beta_k \gt 0`$ (on the variable $`i_k`$):

```math
e_k(x) = 1 + s_k \beta_k \,(x_{i_k} - \bar x_{i_k}), \qquad s_k = \begin{cases} 1 & \text{lower bound},\\ -1 & \text{upper bound}. \end{cases}
```

In the box, $`s_k (x_{i_k} - \bar x_{i_k}) \ge 0`$, so $`\|f\|^2 \ge K`$, the number of the $`e_k`$, with equality only at $`\bar x`$: $`\bar x`$ is the unique global minimizer in the box, and the gradient there is $`s_k \beta_k`$ on the active bounds. $`\tfrac12 e_k^2`$ is FJS's linear term plus a constant and a curvature $`\beta_k^2`$ that the original does not have; a degenerate bound ($`\beta = 0`$) gets no residual. The four instances of `tlmbcc` start from the MGH starting points, projected onto the box; the box extends from $`\bar x`$ by 3 (extended Rosenbrock), by 4 (Powell singular) or without limit (Brown badly scaled), except on the side of an active bound (no numerical results in the table):

| Instance | $`\bar x`$ | Active bounds at $`\bar x`$ (variable: bound, $`\beta`$) | Free variables | What it stresses |
|---|---|---|---|---|
| FJS_EXTROS_A | $`1`$ | $`x_1`$: lower, 1; $`x_2`$: lower, 0; $`x_4`$: upper, 0; $`x_5`$: upper, $`10^{-3}`$; $`x_6`$: upper, 0.1; $`x_7`$: upper, $`10^{-6}`$; $`x_9`$: lower, 0; $`x_{10}`$: lower, $`10^{-4}`$ | $`x_3`$, $`x_8`$ | multipliers from $`10^{-6}`$ to 1, three degenerate bounds, and six variables starting on a bound |
| FJS_BROWNBS_A | $`(10^6, 2 \cdot 10^{-6})`$ | $`x_1`$: upper, 1; $`x_2`$: lower, 0 | none | $`J^\top J \approx 10^{12}`$ on $`x_2`$, a degenerate bound |
| FJS_BROWNBS_B | $`(10^6, 2 \cdot 10^{-6})`$ | $`x_1`$: upper, 0; $`x_2`$: lower, $`10^{-2}`$ | none | the same, with the degenerate bound on $`x_1`$ |
| FJS_POWSING_B | $`0`$ | $`x_1`$: lower, $`10^{-6}`$; $`x_2`$: upper, 0 | $`x_3`$, $`x_4`$ | a degenerate and a nearly degenerate bound, and a singular free subspace: at $`\bar x`$, the Jacobian of $`r`$ in $`(x_3, x_4)`$ has rank 1, so $`x`$ stops about $`10^{-3}`$ from $`\bar x`$, as for Powell singular without bounds |

The instances that the other solvers of [section 10.4](#104-the-second-hard-set) ran follow the same rule, with the same active sets and multipliers, but their definitions were not kept: the instances of `tlmbcc` are reconstructions, and the other solvers' results on FJS instances do not apply to them exactly.

### A.3 The other problems of the second hard set

**The problems.** Each was transcribed from its primary source and checked at its start, and at the solution or another point, against an independent transcription in Python: $`f`$ agrees to $`3.6 \cdot 10^{-15}`$ relative (to $`2.3 \cdot 10^{-13}`$ relative to $`\|f(x_0)\|`$ on EX14_1_7, whose residuals cancel terms of about 200), and the Jacobians agree with central differences to $`5 \cdot 10^{-9}`$ ($`2 \cdot 10^{-6}`$ on FJS_HELIX_A, truncation error near the origin). HHD_$`k`$ is the heart dipole with data set $`k`$; `_MID` and `_LO` are the midpoint and the lower corner of the box. Besides problems 18 to 24:
- **The CUTEst search.** The classification lines of the SIF files [[SIF]](#ref-sif) list 76 problems `SB..` (sum of squares, bounds only); six are in [`tlmbcc`](../examples/tlmbcc.c) (GENROSEB, HATFLDB, HATFLDC, HS1, HS25, NONSCOMP), and of the other 70, only DECONVB, PALMER1, LINVERSE and TRIGON1B have a bound active at the solution. TRIGON1B was dropped, since its corner solution is reached in 3 evaluations. The others are interior or easy (among them WEEDS, KOEBHELB, YFIT, EXP2B, HATFLDA, POWERSUMB, CHEBYQAD, SCOND1LS, 3PK, SPECAN, HS2 and HS110), multimodal global-optimization boxes (DEVGLA1B and 2B, EGGCRATEB, ELATVIDUB, JUDGEB, PRICE3B and 4B, QINGB, STRTCHDVB, TRIGON2B, WAYSEA1B and 2B, the LEVYMONT problems, SANTALS), the other PALMER problems, or were not checked (FBRAINLS, FBRAIN2LS and BLEACHNG, with large data files; CYCLOOCTLS, whose bounds only fix variables); AIRCRFTB, AIRCRFTB2, BIGGS3, BIGGS5, BOX2 and DECONVU are `SX..`, with fixed variables only.
- **PALMER1A** ($`n = 6`$, $`m = 35`$), **PALMER1B** (4, 35), **PALMER5B** (9, 12) and **PALMER7A** (6, 13): $`B, C \ge 10^{-5}`$, from 1, interior solutions, kept for context. 5B is ill-conditioned, and 7A has a flat valley ($`B \approx 4.6 \cdot 10^4`$). The SIF solution values of PALMER5B, 6A, 7A, 8A and 5E to 8E are copies of those of 4A or 4E, so they are wrong.
- **HHD_2, 4 and 5**: HHD_2 has two roots in the box, so no solution check; HHD_4 and HHD_5 have zero-residual interior solutions. From `XS`, every solver stops on HHD_3 to HHD_5 at local minimizers with $`x_1 = 0`$ ($`\|f\| = 0.10`$ to 0.15).
- **EX14_1_4, 6, 7, 8 and 9** (MINLPLib, from [[FP99]](#ref-fp99), chapter 14), turned into square systems as EX14_1_3, with the bounds of the `.gms` files. EX14_1_6 from the midpoint and EX14_1_7 from the corner were dropped: gradient components there are exactly 0 and stay 0. The `.p1.sol` points of 14_1_6, 14_1_7 and 14_1_8 are not zero-residual points; `.p2`, `.p3` and `.p2` are. 14_1_4 has two interior roots, 14_1_6 (INTBIS) 16, and 14_1_9 (Smith) three, so no solution check, and on its bound $`J`$ has a factor of about $`3 \cdot 10^{-33}`$; 14_1_7 (circuit design) has one root, and from the midpoint every solver stops at $`\|f\| = 0.249`$ with $`x_6 = 10`$ and $`x_7 = 0`$; 14_1_8 (CSTRs) has one root and two interior local minimizers, which every solver reaches.
- **FJS_ROSEN_A and _B, FJS_HELIX_A and FJS_POWSING_A** (a vertex, with a singular $`J`$): the rule of [appendix A.2](#a2-the-fjs-problems) on Rosenbrock, the helical valley and Powell singular. A first design, with bounds $`x_2 \ge 1`$, had a spurious local minimizer, so its bounds were changed.
- **Not added:** from MCPLIB, `josephy` (close to Kojima-Shindo), `billups` (in this least-squares form, its start is a local minimizer that is not a solution) and `degen` (easy); COPS 3.0 has no small box-constrained least-squares problems; SciPy's [`lsq_problems.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/benchmarks/benchmarks/lsq_problems.py), Ceres's [`nist.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/examples/nist.cc), GSL's nonlinear least-squares documentation and NIST StRD have no bounds. The test sets of [[KP07]](#ref-kp07) and STRSCNE are behind paywalls and were not read, and the CoDoSol site was unreachable.

## Appendix B. Per-run comparison results

This appendix gives the runs behind the summaries of [sections 10.3](#103-the-hard-set) and [10.4](#104-the-second-hard-set), with the settings and the success criterion given there. The other solvers were run once, on the drivers described there; the cminpack runs are those of the method as it is.

### B.1 The hard set

cminpack, cost in evaluations (lower is better); every run is solved.

| Run | `mode` 1: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) | `mode` 2: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) |
|---|---|---|
| NONSCOMP n=10 | 133 / 144 / 133 | 89 / 89 / 89 |
| NONSCOMP n=25 | 287 / 287 / 287 | 339 / 236 / 339 |
| GENROSEB n=5 | 49 / 49 / 49 | 49 / 49 / 49 |
| GENROSEB n=10 | 111 / 111 / 111 | 100 / 100 / 100 |
| HS25 | 80 / 80 / 80 | 83 / 83 / 83 |
| propane x_s | 61 / 61 / 61 | 61 / 61 / 61 |
| propane 10x_s | 172 / 172 / 172 | 157 / 146 / 157 |
| Kojima-Shindo x=2 | 118 / 92 / 109 | 128 / 125 / 119 |
| Kojima-Shindo x=(1,0,0,1) | 55 / 86 / 82 | 82 / 86 / 82 |
| M-T seed 1 | 156 / 156 / 187 | 342 / 342 / 342 |
| M-T seed 2 | 621 / 621 / 621 | 559 / 559 / 559 |
| M-T seed 3 | 249 / 249 / 249 | 156 / 156 / 156 |
| M-T seed 4 | 342 / 342 / 342 | 280 / 280 / 311 |
| M-T seed 5 | 962 / 962 / 931 | 1086 / 962 / 1055 |
| **total** | 3396 / 3412 / 3414 | 3511 / 3274 / 3502 |

The other solvers, per run. Each cell: solved (**yes**/no), cost (evaluations, lower is better), stationarity (dimensionless, lower is better), and "**k out**" for k calls outside the box (lower is better).

Analytic Jacobians:

| Run | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres |
|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1055, 0e+00 | **yes** 1079, 1e-10 | no 7030, 5e-08 | **yes** 110, 4e-11 | **yes** 6011, 1e-12 |
| NONSCOMP n=25 | **yes** 446, 0e+00 | no 26994, 4e-15 | no 632, 1e-06 | **yes** 1482, 1e-08 | no 331, 4e-11 |
| GENROSEB n=5 | **yes** 86, 4e-07 | **yes** 13850, 2e-08 | **yes** 72, 6e-06 | **yes** 66, 5e-06 | no 584, 1e-02 |
| GENROSEB n=10 | **yes** 244, 7e-07 | **yes** 17235, 4e-08 | **yes** 121, 5e-07 | **yes** 165, 1e-05 | no 1021, 1e-02 |
| HS25 | **yes** 169, 4e-15 | no 5001, 1e-08 | **yes** 86, 2e-11 | no 4, 1e-08 | **yes** 110, 5e-11 |
| propane x_s | **yes** 62, 4e-15 | **yes** 253, 2e-11 | **yes** 228, 4e-10 | **yes** 60, 2e-13 | **yes** 356, 6e-11 |
| propane 10x_s | **yes** 62, 2e-19 | no 391148, 7e-01 | **yes** 180, 3e-12 | **yes** 60, 2e-13 | **yes** 559, 9e-13 |
| Kojima-Shindo x=2 | **yes** 83, 9e-15 | no 26764, 5e-03 | no 189, 4e-05 | **yes** 90, 9e-12 | no 1245, 2e-02 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 65, 6e-15 | no 25588, 5e-04 | no 144, 3e-05 | no 28, 1e-01 | no 1228, 7e-07 |
| M-T seed 1 | **yes** 249, 9e-15 | **yes** 18600, 2e-08 | **yes** 558, 2e-05 | **yes** 248, 3e-15 | no 3005, 2e-01 |
| M-T seed 2 | **yes** 1520, 6e-17 | **yes** 14629, 9e-09 | **yes** 496, 1e-07 | no 93000, 4e-02 | no 3071, 1e-01 |
| M-T seed 3 | **yes** 560, 4e-06 | **yes** 15566, 3e-09 | **yes** 558, 5e-06 | **yes** 1023, 2e-04 | no 2832, 9e-02 |
| M-T seed 4 | **yes** 1024, 5e-15 | no 35054, 1e-02 | **yes** 930, 1e-05 | no 248, 7e-04 | no 3956, 5e-02 |
| M-T seed 5 | **yes** 2202, 2e-13 | no 32399, 9e-02 | **yes** 1736, 2e-07 | no 279, 6e-05 | no 4627, 3e-01 |

Finite differences:

| Run | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres |
|---|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1055, 0e+00 | **yes** 1189, 2e-09 | no 7030, 5e-08 | **yes** 110, 7e-11 | **yes** 22003, 3e-07 | **yes** 6501, 3e-12 |
| NONSCOMP n=25 | **yes** 314, 0e+00 | no 27994, 3e-12 | no 632, 1e-06 | **yes** 1482, 2e-08 | no 886, 7e-10 | no 344, 5e-11 |
| GENROSEB n=5 | **yes** 86, 4e-07 | **yes** 3076, 2e-05, **47 out** | **yes** 72, 6e-06 | **yes** 66, 5e-06 | no 51, 2e-02 | no 693, 1e-02, **257 out** |
| GENROSEB n=10 | **yes** 244, 7e-07 | **yes** 2591, 1e-05, **34 out** | **yes** 121, 5e-07 | **yes** 165, 1e-05 | no 65, 1e-02 | no 1120, 1e-02, **217 out** |
| HS25 | **yes** 219, 4e-15 | no 6001, 1e-08, **1000 out** | **yes** 70, 4e-09 | no 4, 1e-08 | no 22, 5e-01 | **yes** 139, 1e-13, **18 out** |
| propane x_s | **yes** 62, 1e-14 | **yes** 274, 1e-12 | **yes** 228, 4e-10 | **yes** 60, 1e-13 | **yes** 64, 3e-12 | **yes** 387, 4e-13 |
| propane 10x_s | **yes** 62, 2e-14 | no 1592, 7e-01 | **yes** 180, 3e-12 | **yes** 60, 2e-13 | **yes** 100, 2e-13 | **yes** 595, 6e-11 |
| Kojima-Shindo x=2 | **yes** 83, 3e-15 | no 27770, 5e-03 | no 189, 4e-05 | **yes** 90, 9e-12 | **yes** 2735, 1e-11 | no 1403, 2e-02 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 65, 2e-14 | no 26588, 5e-04 | no 144, 3e-05 | **yes** 72, 1e-10 | **yes** 193, 3e-12 | no 1374, 7e-07 |
| M-T seed 1 | **yes** 250, 3e-08 | **yes** 20027, 2e-09, **2531 out** | **yes** 558, 2e-05 | **yes** 279, 5e-09 | no 36597, 2e-04 | no 3104, 2e-01, **361 out** |
| M-T seed 2 | **yes** 1552, 9e-09 | **yes** 12898, 7e-09, **1746 out** | **yes** 496, 1e-07 | no 93000, 4e-02 | no 35, 2e-02 | no 3172, 1e-01, **518 out** |
| M-T seed 3 | **yes** 560, 5e-06 | **yes** 17212, 2e-10, **1623 out** | **yes** 558, 5e-06 | **yes** 1023, 2e-04 | no 13325, 1e-04 | no 2925, 9e-02, **138 out** |
| M-T seed 4 | **yes** 1339, 1e-09 | no 35854, 1e-02, **8246 out** | **yes** 930, 1e-05 | no 248, 7e-04 | no 2132, 1e-02 | no 4086, 5e-02, **1005 out** |
| M-T seed 5 | **yes** 2110, 2e-08 | no 33399, 9e-02, **6613 out** | **yes** 1364, 2e-07 | no 279, 6e-05 | **yes** 5617, 5e-06 | no 4779, 3e-01, **1153 out** |

### B.2 The second hard set

cminpack, on the problems of `tlmbcc` for problems 18 to 24 and on reconstructions of the other runs ([section 10.4](#104-the-second-hard-set)); cost in evaluations (lower is better), struck out when the run is not solved.

| Run | `lmder_bc` | `lmstr_bc` | `lmdif_bc` | `lmder_bc` mode 2 | `lmstr_bc` mode 2 | `lmdif_bc` mode 2 |
|---|---|---|---|---|---|---|
| DECONVB | 2917 | 1665 | 234 | 3381 | 2029 | 379 |
| PALMER1 | ~~90~~ | ~~90~~ | ~~90~~ | ~~161~~ | ~~159~~ | ~~172~~ |
| PALMER1A | 103 | 103 | 103 | 334 | 334 | 348 |
| PALMER1B | 70 | 70 | 70 | 121 | 121 | 121 |
| PALMER5B | 4708 | 4708 | ~~2003~~ | 3089 | 3089 | ~~2004~~ |
| PALMER7A | ~~3916~~ | ~~3916~~ | ~~1406~~ | ~~3958~~ | ~~3958~~ | ~~1402~~ |
| LINVERSE | 345 | 345 | 503 | 308 | 308 | 730 |
| HHD_1 | 150 | 150 | 150 | ~~535~~ | ~~535~~ | ~~535~~ |
| HHD_2 | 37 | 37 | 37 | 37 | 37 | 37 |
| HHD_3 | ~~768~~ | ~~768~~ | ~~768~~ | ~~846~~ | ~~846~~ | ~~846~~ |
| HHD_4 | ~~960~~ | ~~960~~ | ~~960~~ | ~~891~~ | ~~891~~ | ~~891~~ |
| HHD_5 | ~~659~~ | ~~659~~ | ~~659~~ | ~~894~~ | ~~894~~ | ~~894~~ |
| EX14_1_3_MID | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ |
| EX14_1_3_LO | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ |
| EX14_1_4_MID | 19 | 19 | 19 | 26 | 26 | 26 |
| EX14_1_4_LO | 19 | 19 | 19 | 16 | 16 | 16 |
| EX14_1_6_LO | 64 | 64 | 64 | 64 | 64 | 64 |
| EX14_1_7_MID | ~~307~~ | ~~307~~ | ~~327~~ | ~~1213~~ | ~~392~~ | ~~419~~ |
| EX14_1_8_MID | ~~51~~ | ~~51~~ | ~~51~~ | ~~63~~ | ~~63~~ | ~~63~~ |
| EX14_1_8_LO | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ |
| EX14_1_9_MID | 21 | 21 | 21 | 21 | 21 | 21 |
| EX14_1_9_LO | 14 | 14 | 12 | 11 | 11 | 11 |
| FJS_ROSEN_A | 43 | 43 | 43 | 49 | 49 | 49 |
| FJS_ROSEN_B | 54 | 54 | 54 | 62 | 62 | 62 |
| FJS_HELIX_A | 20 | 21 | 20 | 16 | 17 | 16 |
| FJS_POWSING_A | 25 | 25 | 25 | 25 | 25 | 25 |
| FJS_POWSING_B | ~~56~~ | ~~56~~ | 57 | ~~56~~ | ~~56~~ | 57 |
| FJS_BROWNBS_A | 46 | 46 | 46 | 58 | 58 | 64 |
| FJS_BROWNBS_B | 45 | 45 | 45 | 57 | 57 | 63 |
| FJS_EXTROS_A | 169 | 169 | 169 | 204 | 204 | 204 |
| MATHIESEN_1 | 43 | 50 | 43 | 43 | 43 | 52 |
| MATHIESEN_3 | 101 | 108 | 94 | 101 | 94 | 126 |

The other solvers, per run, on their own drivers, whose FJS and Mathiesen instances differ from the reconstructions above. Each cell: solved (**yes**/no), cost (evaluations, lower is better), stationarity (dimensionless, lower is better; rounded to one digit, while the counts of [section 10.4](#104-the-second-hard-set) use the unrounded values, so a cell printed `1e-06` may be above $`10^{-6}`$), and "**k out**" for k calls outside the box (lower is better).

Analytic Jacobians:

| Run | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres |
|---|---|---|---|---|---|
| DECONVB | no 10425, 3e-08 | no 57190, 5e-07 | no 1196, 3e-09 | no 104, 9e-01 | no 5871, 6e-05 |
| PALMER1 | no 126, 8e-03 | **yes** 59946, 5e-04 | no 85, 7e-01 | no 160, 9e-01 | no 136, 1e+00 |
| PALMER1A | **yes** 115, 6e-08 | **yes** 2727, 4e-06 | **yes** 127, 6e-06 | **yes** 251, 1e-06 | no 636, 1e-02 |
| PALMER1B | **yes** 78, 2e-07 | **yes** 1645, 7e-06 | **yes** 65, 1e-06 | **yes** 60, 1e-06 | **yes** 137, 2e-04 |
| PALMER5B | no 2025, 4e-01 | no 12954, 3e-02 | **yes** 1675, 1e-05 | **yes** 397, 6e-06 | no 25957, 3e-01 |
| PALMER7A | no 1458, 1e-01 | no 7689, 4e-01 | no 3312, 9e-02 | **yes** 490, 4e-06 | no 13102, 3e-01 |
| LINVERSE | no 283, 3e-01 | **yes** 22549, 4e-04 | no 2892, 8e-04 | no 13217, 2e-02 | no 1413, 3e-03 |
| HHD_1 | **yes** 158, 4e-15 | no 11787, 4e-03 | no 856, 4e-08 | no 487, 1e-07 | no 1504, 2e-01 |
| HHD_2 | **yes** 47, 4e-14 | **yes** 37, 6e-12 | **yes** 54, 6e-11 | **yes** 45, 4e-14 | **yes** 85, 1e-09 |
| HHD_3 | no 781, 5e-10 | no 74817, 8e-04 | no 1107, 3e-03 | no 791, 2e-03 | no 1502, 2e-01 |
| HHD_4 | no 971, 6e-10 | no 51774, 3e-03 | no 2005, 9e-05 | no 472, 1e-06 | no 1380, 1e-01 |
| HHD_5 | no 668, 5e-07 | no 38600, 3e-03 | no 1038, 2e-05 | no 367, 2e-05 | no 1317, 3e-02 |
| EX14_1_3_MID | no 13, 8e-12 | no 4056, 2e-07 | **yes** 208, 1e-10 | **yes** 22, 7e-12 | **yes** 156, 6e-10 |
| EX14_1_3_LO | **yes** 109, 4e-12 | **yes** 1432, 2e-07 | **yes** 160, 3e-11 | **yes** 108, 9e-12 | **yes** 248, 3e-10 |
| EX14_1_4_MID | **yes** 23, 0e+00 | **yes** 16, 1e-09 | **yes** 21, 2e-12 | **yes** 18, 1e-09 | **yes** 30, 1e-09 |
| EX14_1_4_LO | **yes** 20, 9e-16 | **yes** 13, 1e-10 | **yes** 24, 3e-10 | **yes** 18, 1e-15 | **yes** 22, 3e-13 |
| EX14_1_6_LO | **yes** 65, 2e-16 | **yes** 55, 4e-12 | **yes** 90, 6e-15 | **yes** 90, 6e-11 | **yes** 102, 1e-09 |
| EX14_1_7_MID | no 377, 5e-09 | no 48308, 7e-01 | no 437, 3e-09 | no 243, 5e-07 | no 1406, 5e-02 |
| EX14_1_8_MID | no 66, 4e-07 | no 6059, 9e-07 | no 77, 7e-08 | no 55, 2e-07 | no 80, 1e-07 |
| EX14_1_8_LO | no 43, 4e-08 | no 1148, 4e-10 | no 147, 9e-06 | no 50, 5e-06 | no 928, 4e-02 |
| EX14_1_9_MID | **yes** 22, 0e+00 | **yes** 39, 1e-10 | **yes** 22, 0e+00 | **yes** 20, 1e-11 | **yes** 28, 1e-11 |
| EX14_1_9_LO | **yes** 12, 0e+00 | **yes** 21, 6e-14 | **yes** 12, 4e-12 | no 10, 1e-10 | **yes** 13, 0e+00 |
| FJS_ROSEN_A | **yes** 44, 0e+00 | **yes** 162, 0e+00 | **yes** 80, 5e-06 | **yes** 55, 0e+00 | **yes** 81, 0e+00 |
| FJS_ROSEN_B | **yes** 54, 0e+00 | **yes** 76, 0e+00 | **yes** 81, 2e-09 | **yes** 68, 0e+00 | **yes** 89, 0e+00 |
| FJS_HELIX_A | **yes** 21, 0e+00 | **yes** 36, 0e+00 | **yes** 88, 2e-06 | **yes** 20, 0e+00 | **yes** 24, 0e+00 |
| FJS_POWSING_A | **yes** 31, 1e-12 | **yes** 15, 0e+00 | **yes** 90, 3e-06 | **yes** 55, 9e-13 | **yes** 22, 0e+00 |
| FJS_POWSING_B | **yes** 78, 1e-15 | no 10901, 9e-06 | no 90, 1e-06 | no 50, 2e-05 | no 72, 8e-05 |
| FJS_BROWNBS_A | **yes** 46, 5e-11 | no 4001, 5e-01 | **yes** 105, 7e-06 | **yes** 111, 5e-11 | **yes** 17, 5e-11 |
| FJS_BROWNBS_B | **yes** 46, 0e+00 | no 4001, 1e+00 | no 108, 8e-03 | **yes** 117, 0e+00 | **yes** 20, 1e-04 |
| FJS_EXTROS_A | **yes** 293, 0e+00 | **yes** 15365, 4e-07 | **yes** 401, 1e-05 | **yes** 247, 1e-05 | no 591, 4e-03 |
| MATHIESEN_1 | **yes** 44, 0e+00 | **yes** 36, 1e-09 | no 126, 1e-05 | **yes** 42, 2e-10 | **yes** 78, 2e-10 |
| MATHIESEN_3 | **yes** 87, 9e-16 | **yes** 84, 3e-10 | no 126, 1e-05 | **yes** 85, 1e-12 | **yes** 116, 6e-13 |

Finite differences:

| Run | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres |
|---|---|---|---|---|---|---|
| DECONVB | **yes** 1410, 7e-10 | no 58190, 5e-07, **1000 out** | no 1196, 6e-09 | no 104, 9e-01 | no 104003, 8e-04 | no 5985, 6e-05, **37 out** |
| PALMER1 | no 165, 3e-02 | no 4824, 7e-02 | no 81, 5e-01 | no 1976, 9e-01 | no 197, 9e-01 | no 167, 1e+00 |
| PALMER1A | **yes** 108, 3e-07 | **yes** 2152, 2e-05 | **yes** 127, 6e-06 | **yes** 251, 2e-06 | **yes** 669, 3e-06 | no 736, 1e-02 |
| PALMER1B | **yes** 78, 1e-07 | **yes** 1938, 1e-04 | **yes** 65, 1e-06 | **yes** 60, 1e-07 | **yes** 90, 5e-05 | **yes** 169, 2e-04 |
| PALMER5B | no 2023, 4e-01 | no 13693, 2e-02 | **yes** 1675, 1e-05 | **yes** 407, 3e-05 | no 194, 1e-03 | no 28650, 3e-01 |
| PALMER7A | no 1458, 4e-01 | no 8689, 4e-01 | no 3306, 9e-02 | no 790, 1e-01 | no 88, 2e-03 | no 3191, 7e-02 |
| LINVERSE | no 816, 5e-04 | no 23524, 3e-03 | no 2892, 8e-04 | no 18935, 4e-02 | no 33, 6e-01 | no 1486, 3e-03 |
| HHD_1 | **yes** 158, 4e-15 | no 12788, 6e-03, **1000 out** | no 856, 3e-08 | no 488, 1e-07 | no 21, 2e-01 | no 1683, 2e-01, **165 out** |
| HHD_2 | **yes** 47, 8e-14 | **yes** 41, 2e-10 | **yes** 54, 6e-11 | **yes** 45, 8e-14 | **yes** 40, 3e-12 | **yes** 95, 2e-09 |
| HHD_3 | no 781, 4e-08 | no 77036, 1e-02, **44 out** | no 1107, 3e-03 | no 791, 2e-03 | no 1528, 2e-04 | no 1679, 2e-01, **176 out** |
| HHD_4 | no 961, 7e-06 | no 50116, 2e-03, **339 out** | no 2016, 8e-07 | no 473, 1e-06 | no 3752, 3e-05 | no 1543, 1e-01, **159 out** |
| HHD_5 | no 668, 5e-07 | no 49468, 5e-03, **255 out** | no 1038, 2e-05 | no 367, 2e-05 | no 774, 4e-05 | no 1473, 3e-02, **150 out** |
| EX14_1_3_MID | no 14, 1e-09 | no 4997, 2e-07 | **yes** 208, 1e-10 | **yes** 22, 8e-12 | **yes** 70, 9e-06 | **yes** 219, 6e-10 |
| EX14_1_3_LO | **yes** 109, 6e-12 | **yes** 1483, 1e-07 | **yes** 160, 3e-11 | **yes** 108, 4e-12 | **yes** 111, 8e-06 | **yes** 355, 3e-10 |
| EX14_1_4_MID | **yes** 23, 0e+00 | **yes** 25, 2e-12 | **yes** 21, 2e-12 | **yes** 18, 1e-09 | **yes** 25, 4e-16 | **yes** 42, 1e-09 |
| EX14_1_4_LO | **yes** 20, 0e+00 | **yes** 17, 5e-10 | **yes** 24, 3e-10 | **yes** 18, 0e+00 | no 61, 1e-05 | **yes** 31, 3e-13 |
| EX14_1_6_LO | **yes** 65, 6e-17 | **yes** 61, 4e-12, **2 out** | **yes** 90, 6e-15 | **yes** 90, 6e-11 | **yes** 131, 4e-10 | **yes** 114, 1e-09, **4 out** |
| EX14_1_7_MID | no 367, 2e-07 | no 49271, 7e-01 | no 437, 2e-07 | no 243, 6e-07 | no 981, 5e-05 | no 1556, 5e-02, **456 out** |
| EX14_1_8_MID | no 66, 4e-07 | no 1398, 3e-07 | no 77, 9e-08 | no 55, 2e-07 | no 87, 1e-07 | no 113, 5e-08 |
| EX14_1_8_LO | no 40, 4e-08 | no 1804, 3e-06 | no 151, 7e-06 | no 50, 5e-06 | no 136, 7e-06 | no 959, 4e-02, **20 out** |
| EX14_1_9_MID | **yes** 22, 0e+00 | **yes** 58, 4e-10 | **yes** 22, 0e+00 | **yes** 20, 1e-11 | **yes** 28, 0e+00 | **yes** 47, 7e-11 |
| EX14_1_9_LO | **yes** 12, 0e+00 | **yes** 31, 6e-14 | **yes** 12, 4e-12 | no 10, 1e-10 | **yes** 43, 0e+00 | **yes** 22, 0e+00 |
| FJS_ROSEN_A | **yes** 44, 0e+00 | **yes** 190, 0e+00, **3 out** | **yes** 80, 5e-06 | **yes** 55, 0e+00 | no 18, 5e-02 | **yes** 117, 0e+00, **14 out** |
| FJS_ROSEN_B | **yes** 54, 0e+00 | **yes** 92, 0e+00, **3 out** | **yes** 81, 2e-09 | **yes** 68, 0e+00 | no 16, 1e-01 | **yes** 122, 0e+00, **5 out** |
| FJS_HELIX_A | no 14, 1e-02 | **yes** 44, 0e+00, **12 out** | **yes** 88, 2e-06 | **yes** 20, 0e+00 | **yes** 119, 7e-06 | **yes** 31, 0e+00, **13 out** |
| FJS_POWSING_A | **yes** 31, 3e-13 | **yes** 18, 0e+00, **1 out** | **yes** 90, 3e-06 | **yes** 55, 9e-13 | no 1896, 5e-04 | **yes** 27, 0e+00, **2 out** |
| FJS_POWSING_B | no 57, 3e-06 | no 11967, 7e-06 | no 90, 1e-06 | no 50, 2e-05 | no 66, 5e-05 | no 88, 8e-05 |
| FJS_BROWNBS_A | **yes** 106, 5e-11 | no 5001, 5e-01 | **yes** 105, 7e-06 | **yes** 123, 5e-11 | no 61, 7e-08 | **yes** 24, 5e-11, **2 out** |
| FJS_BROWNBS_B | **yes** 49, 0e+00 | no 5001, 1e+00 | no 108, 8e-03 | **yes** 125, 5e-04 | no 64, 2e-10 | **yes** 28, 1e-04, **3 out** |
| FJS_EXTROS_A | **yes** 293, 4e-13 | **yes** 16315, 4e-07, **7884 out** | **yes** 401, 1e-05 | **yes** 258, 1e-05 | no 23, 4e-02 | no 648, 4e-03, **86 out** |
| MATHIESEN_1 | **yes** 44, 1e-15 | **yes** 41, 4e-09 | no 126, 1e-05 | **yes** 42, 2e-10 | **yes** 151, 7e-13 | **yes** 90, 2e-10 |
| MATHIESEN_3 | **yes** 87, 6e-16 | **yes** 95, 2e-10 | no 126, 1e-05 | **yes** 86, 5e-24 | **yes** 137, 7e-13 | **yes** 134, 4e-13 |

**Not verified:** the results are from one platform and compiler, and several runs change with multiply-add contraction (DECONVB: [appendix C.4](#c4-the-fixing-rule)); most reference solutions are computed, not published; the EX14 starts are ours, and the handbook's were not checked; the FJS problems are our adaptation, not the TOMS 774 generator; costs count an analytic Jacobian as $`n`$ evaluations even when $`f`$ comes with it (cmpfit with `side` = 3, Ceres), and Ceres's extra Jacobian evaluations were not traced.

## Appendix C. Evidence for the adopted rules

This appendix gives the measurements behind some decisions of [section 12](#12-alternatives-considered) that its tables summarize. Unless stated otherwise, they are in double precision with Apple clang on arm64, with the settings of [section 10.2](#102-test-sets-and-success-criterion).

### C.1 The Cauchy search

The halvings of the search of [section 5.8](#58-the-cauchy-step) were counted with an instrumented copy of the library (not in the repository), before the last try was added, and the effect of the last try afterwards. Counts are numbers of runs or of searches; no direction is better.

| Set (runs) | Cauchy searches (count) | Runs where the 60 halvings ran out (count) | Where | Last-try successes (of the searches that ran out) |
|---|---|---|---|---|
| hard set (84) | 1622 | 6 | only in the last two steps of a run | 4 of 109, over both sets |
| MGH probe (774) | 42394 | 43 | only in the last two steps of a run, except 4 runs on Bard (MGH 8, $`n = 3`$, a bound on $`x_1`$, no minimizer in the box), 15 to 17 times each | |

The most halvings in a solved run were 56, on Kojima-Shindo from $`(1, 0, 0, 1)`$ with [`lmder_bc`](../src/lmder.c). The last try changed no result on the hard set or the MGH probe. In [`tlmbcc`](../examples/tlmbcc.c), it fires 19 times in double precision and 82 times with the x87 long double, and changes 2 runs in double precision (HATFLDB with the huge Jacobian, [`lmstr1_bc`](../src/lmstr1.c) from $`x_2 = 0`$ and [`lmstr_bc`](../src/lmstr.c) with `mode` 2 from there, which become cheaper) and 7 with the x87 long double (HATFLDB with the huge Jacobian, and Kojima-Shindo from $`x = 2`$ with [`lmder1_bc`](../src/lmder1.c), which becomes dearer); all still pass. At a converged point, the last try can find a decrease at rounding level and so delay the final stop. The scale-back of [section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back) never fired in these tests, and the largest $`\|Ds\|/\Delta`$ of a repaired step, measured with zeroing instead of the fixing rule, was 1.093, against the bound 1.49 of H1 ([section 9.2](#92-the-hypotheses-of-the-theory)).

### C.2 The scaling

The rules of [section 5.3](#53-the-scaling), measured in `tlmbcc` calls (lower is better) when each was added to a method with the reject rule of [section 12.2](#122-the-safeguards-repair) and a single radius; later changes alter these counts, and `tlmbcc` prints the current ones. HATFLDB has its derivative of $`\sqrt{x}`$ capped at $`x = c`$. The first rule ($`d_j`$ not updated on a bound), from the standard start with `lmder1_bc`:

| Cap $`c`$ | Calls without the rule (lower is better) | Calls with the rule (lower is better) |
|---|---|---|
| $`\sqrt{\varepsilon}`$ | 48 | 36 |
| $`\varepsilon`$ | 83 | 55 |
| $`10^{-30}`$ | 137 | 87 |
| $`\varepsilon^2`$ | wrong point (`info` 1) | 87 |

On the MGH problems with inactive or halfway bounds, no run changed between pass and fail, and the evaluation totals changed by $`-0.1\%`$ to $`+7\%`$, almost all on MGH 14 from $`100\,x_0`$, which is not stationary either way. The second rule ($`d_j = 1`$ at the first iteration for a variable on a bound), from $`x_3 = 0`$:

| Cap $`c`$ | `lmder1_bc` without (calls, lower is better) | `lmder1_bc` with the rule | `lmstr1_bc` without | `lmstr1_bc` with the rule |
|---|---|---|---|---|
| $`\sqrt{\varepsilon}`$ | 968 | 38 | 2411 | 92 |
| $`\varepsilon`$ | wrong point (`info` 1) | 58 | wrong point (`info` 1) | 142 |
| $`10^{-30}`$ | wrong point (`info` 2) | 102 | wrong point (`info` 2) | 252 |
| $`\varepsilon^2`$ | wrong point (`info` 2) | 106 | wrong point (`info` 2) | 262 |

With the second rule, [`lmdif1_bc`](../src/lmdif1.c), whose differences do not see the cap, went from 151 to 92 calls, and combustion (problem 6), where every variable starts on its lower bound, became cheaper with the three solvers, with the same solution.

The column norm as the scale of a variable that leaves its bound ([section 12.4](#124-the-scaling-and-the-xtol-test)), against the adopted method; the changed runs are those where a variable starts on a bound and its column norm is below 1 once it leaves (combustion and HS25). Costs, lower is better:

| Set | Runs | Changed | Cost, adopted rule | Cost, column norm |
|---|---|---|---|---|
| hard set, `mode` 1, `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations) | 42 | 3 (HS25, 80 to 71 each) | 5668 / 5726 / 5593 | 5659 / 5717 / 5584 |
| hard set, `mode` 2 (evaluations) | 42 | 0 ($`D`$ is the user's) | 7099 / 6444 / 7078 | 7099 / 6444 / 7078 |
| `tlmbcc`, double (calls) | 205 | 6 | 51555 | 51327 |
| `tlmbcc`, single (calls) | 202 | 5 | 35037 | 34694 |
| MGH probe (evaluations) | 774 | 0 | 408038 | 408038 |

Every row was measured with zeroing instead of the fixing rule. Testing $`d_j = 1`$ exactly, instead of a flag, needs no storage, but a variable whose column norm is exactly 1 could then decrease its scale again, which weakens the bound on $`D`$ that H5 uses.

### C.3 The rules that a single radius and the reject rule lacked

The repair, $`\Delta_L`$, the rescaling of the radii and the `xtol` test of [section 5.12](#512-the-stopping-tests) were each added against a run of `tlmbcc` that failed with the reject rule of [section 12.2](#122-the-safeguards-repair) and a single radius. The table gives the outcome of these runs with those rules and with the adopted method, in evaluations (lower is better); the outcome alone is given where the earlier cost was counted otherwise.

| Failure | Run | Solver | Reject rule, single radius | Adopted method (evaluations) |
|---|---|---|---|---|
| slow progress next to a bound | HATFLDB from $`x_2 = 0`$ | [`lmder1_bc`](../src/lmder1.c) / [`lmdif1_bc`](../src/lmdif1.c) / [`lmstr1_bc`](../src/lmstr1.c) | `maxfev`, far from the solution (each) | 101 / 101 / 101 |
| | Moré-Toraldo seed 5 | `lmder_bc`, `mode` 1 / `lmdif1_bc` | 5550 / 5891 (of 6200 allowed) | 962 / 962 |
| false stop at the start | HATFLDB with the huge Jacobian, from $`x_3 = x_4 = 0`$ | `lmder1_bc` / `lmstr1_bc` / [`lmder_bc`](../src/lmder.c), `mode` 2 | `info` 2 at the start (each) | 243 / 243 / 92 |
| stall in a curved valley | NONSCOMP, $`n = 25`$ | the three short forms | `maxfev`, far from the solution | 287 / 287 / 287 |
| | NONSCOMP, $`n = 10`$, long forms | `lmder_bc` / `lmdif_bc` / `lmstr_bc` | 1352 / 1362 / 1362 | 133 / 144 / 133 |
| false stop from a flat start | HS25, `mode` 1, long forms | the same | 13 each, `info` 2 at a wrong point | 80 / 80 / 80 |

**Slow progress next to a bound.** When a variable is close to a bound but neither on it nor frozen, the LM step can point outward in it, and the whole step is scaled by a small $`\alpha`$. At the next iteration, zeroing the outward component can leave a step that increases the model, so the safeguard takes the Cauchy step, which moves the variable off the bound again. On HATFLDB from $`x_2 = 0`$, $`x_2`$ alternated between $`0.8`$ and $`0.8 - 2.3 \cdot 10^{-6}`$, the LM step was scaled by $`\alpha \approx 3 \cdot 10^{-5}`$, and the radius, about 640, never bound. On seed 5, 176 of the 178 steps of `lmder1_bc` were shortened and 139 replaced by the Cauchy step, all 111 rejections for a bound of the Cauchy point left. The repair keeps most of those steps, and $`\Delta_L`$ makes the next LM steps short enough to fit in the box.

**A false stop at the start.** From $`x_3 = x_4 = 0`$ with the derivative capped at $`\varepsilon^2`$, $`x_4`$ is on its bound with $`g_4 = 0`$, so it is not frozen, and the Cauchy point leaves it there. The LM step moved $`x_4`$ by about $`10^{-30}`$, and the reject rule replaced it, although its model decrease was about 160 times that of the Cauchy step. The Cauchy step needed 52 to 55 halvings, since $`d_3 = 1`$ under a column of norm about $`10^{15}`$, and moved $`x_3`$ by $`3 \cdot 10^{-16}`$; the poor-step rule then made $`\Delta`$ of order $`10^{-15}`$, and the `xtol` test stopped the solver. The repair puts $`x_4`$ back on its bound and keeps the rest of the LM step.

**A stall in a curved valley.** NONSCOMP with $`n = 25`$, from $`x = 3`$: the first steps were cut by the bound $`x_{25} \ge 1`$ ($`\alpha = 3 \cdot 10^{-4}`$, then $`2 \cdot 10^{-3}`$) and replaced by Cauchy steps, which led the iterates into the valley of [section 11.1](#111-minpacks-stall-at-a-constant-radius), where every step was a full LM step with $`\|Dp\| = 0.93\,\Delta`$ and $`\rho = 0.595`$, so MINPACK kept $`\Delta = 9.5 \cdot 10^{-5}`$. With $`\Delta_L`$, the steps after the first shortened ones fit in the box, and the iterates no longer enter the valley.

**A false stop from a flat start.** HS25 from $`(100, 12.5, 3)`$ with `mode` 1: the flat residuals give $`x_2`$ and $`x_3`$ scales of about $`8 \cdot 10^{-10}`$ and $`9 \cdot 10^{-9}`$, while $`x_1`$, on its bound, has the provisional scale 1. After a full Gauss-Newton step, MINPACK's rule set $`\Delta = 2\|Ds\| = 3.7 \cdot 10^{-8}`$, while $`\|Dx\| = 100`$ came from the provisional scale of $`x_1`$, and the `xtol` test stopped the solver at $`(100, 25.6, 2.828)`$; the unbounded [`lmder1`](../src/lmder1.c) stops at a wrong point too. The rescaling of the radii and the `xtol` test that leaves out the provisional scales address the two factors; each alone is not enough. cmpfit's tolerances of $`10^{-10}`$, or `mode` 2, also avoid this stop, and with cminpack's $`\sqrt{\varepsilon}`$ tolerances, cmpfit makes the same stop.

On 96 runs of HATFLDB (4 derivative caps, 4 starts, 3 solvers, 2 modes), the reject rule with a single radius solved 74, and the adopted method all 96.

**Margins.** The Moré-Toraldo seed 3 passes the stationarity test of `tlmbcc` by a factor of about 8 in double precision with every compiler tried (2 with the reject rule and a single radius), and 1.5 with the x87 long double (3.8).

### C.4 The fixing rule

**The 44 DECONVB starts.** With zeroing instead of the fixing rule, whether a run on DECONVB (problem 18) reached the zero residual, to $`\|f\| \le 1.2 \cdot 10^{-7}`$ (the success threshold $`10^{-8}(1 + \|f(x_0)\|)`$, with $`\|f(x_0)\| = 10.5`$), depended on the rounding errors along the path: multiply-add contraction in the residual function alone changed the outcome. The outcomes are therefore counted over 44 starts a rounding error apart: the SIF start with one of its 11 variables $`s_i`$ multiplied by $`1 - k\varepsilon`$, $`k = 1, \dots, 4`$; short forms, `tol` $`= \sqrt\varepsilon`$, the library and the residuals compiled with the default contraction ("on") or `-ffp-contract=off` ("off", the path of gcc without contraction). Costs are calls of the user function, one per Jacobian row for `lmstr1_bc`.

| Solver, contraction | Solved, zeroing / fixing rule (of 44, higher is better) | $`\lVert f\rVert  \gt 10^{-5}`$, same order (of 44, lower is better) | Median $`\lVert f\rVert `$, same order (lower is better) | Median calls, same order (lower is better) |
|---|---|---|---|---|
| [`lmder1_bc`](../src/lmder1.c), on | 11 / 44 | 10 / 0 | $`6.5 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 755 / 61 |
| `lmder1_bc`, off | 5 / 44 | 15 / 0 | $`8.7 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 644 / 64 |
| [`lmstr1_bc`](../src/lmstr1.c), on | 14 / 44 | 6 / 0 | $`5.2 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 14379 / 1513 |
| `lmstr1_bc`, off | 17 / 44 | 9 / 0 | $`4.9 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 20594 / 1719 |
| [`lmdif1_bc`](../src/lmdif1.c), on | 2 / 44 | 27 / 0 | $`2.3 \cdot 10^{-5}`$ / $`4.6 \cdot 10^{-9}`$ | 4419 / 229 |
| `lmdif1_bc`, off | 2 / 44 | 36 / 0 | $`4.3 \cdot 10^{-5}`$ / $`3.1 \cdot 10^{-9}`$ | 4873 / 543 |

The method also solves the 44 starts with each solver with the x87 long double (median calls 70, 1615 and 1028 for `lmder1_bc`, `lmstr1_bc` and `lmdif1_bc`) and with BLAS and LAPACK (Accelerate, contraction on), where zeroing solved 8, 13 and 0 of 44. From the SIF start itself, `lmdif1_bc` went from 1743 evaluations and $`\|f\| = 1.2 \cdot 10^{-6}`$ to 234 and $`5.5 \cdot 10^{-9}`$, and with `mode` 2 the three long forms from $`\|f\| \approx 0.05`$ to at most $`1.4 \cdot 10^{-9}`$.

**The trace.** With zeroing, the runs that stopped short all ended in the same regime. $`\rho`$ was typically about 1, so the model was accurate, but the steps cycled. A few LM steps, each doubling $`\Delta_L`$, reached a point where a variable on its bound was no longer frozen ($`-g`$ pushed it inward) but the LM step moved it outward. Its component was zeroed, the zeroed step failed the safeguard, and the Cauchy step that replaced it ($`\|Ds\| \approx 4 \cdot 10^{-8}`$) left another variable about $`4 \cdot 10^{-10}`$ from its bound; the next LM steps were blocked there ($`\alpha \approx 2 \cdot 10^{-5}`$), each of these short steps halved $`\Delta_L`$, and the `ftol` test stopped the iteration when the predicted reduction of one of them fell below it. The stops were not local minimizers, and the cause was not the rank deficiency of $`J`$ on the solution manifold: without bounds, [`lmder1`](../src/lmder1.c), [`lmdif1`](../src/lmdif1.c) and [`lmstr1`](../src/lmstr1.c) solve all 44 starts. The fixing rule removes the zeroed LM steps at their source: the recomputed step is an LM step on the face, which passes the safeguard.

**Rules tried before the fixing rule**, against the method with zeroing, on 22 of the 44 starts in the two builds (44 runs per solver), and on `tlmbcc` in double and single precision:
- **V1:** no `ftol` stop (`info` 1 or 3) after a shortened step;
- **V2:** $`\Delta_L^+ = \max(2\|Ds\|, \Delta_L)`$ after a good shortened step, without the halving;
- **V3:** the halving only when $`\alpha \lt 1`$ or a component was zeroed, not after a repair or a Cauchy step alone;
- **V4:** $`x + p`$ projected onto the box instead of the whole-step $`\alpha`$;
- **V5, V6:** the blocking variables with $`\alpha_j \le 10^{-3}`$ (V5) or $`\le 0.1`$ (V6) put on their bound, and the rest of the step scaled by the $`\alpha`$ of the others;
- **V7** (`lmdif_bc` only): the difference step $`\eta`$ instead of $`\eta|x_j|`$ when $`|x_j| \lt \eta`$. In the regime, `lmdif1_bc` takes steps with $`\rho`$ as low as $`-3800`$: a variable left $`7 \cdot 10^{-12}`$ from its bound gets the difference step $`\eta|x_j| = 10^{-19}`$, its column is rounding noise, and the poor-step rule then collapses both radii.

| Rule | Solved, `lmder1_bc` / `lmstr1_bc` / `lmdif1_bc` (of 44, higher is better) | $`\lVert f\rVert  \gt 10^{-5}`$, same order (of 44, lower is better) | DECONVB calls, total over the 44 runs and the 3 solvers (lower is better) | `tlmbcc` failed checks, double / single (lower is better) | `tlmbcc` calls, double / single (lower is better) |
|---|---|---|---|---|---|
| zeroing | 6 / 20 / 2 | 12 / 7 / 32 | 1317030 | 0 / 0 | 69902 / 47822 |
| V1 | 19 / 29 / 2 | 0 / 0 / 32 | 4463919 | 2 / 3 | 71838 / 48744 |
| V2 | 12 / 19 / 18 | 0 / 1 / 9 | 3366192 | 18 / 4 | 208575 / 48297 |
| V3 | 6 / 20 / 2 | 13 / 7 / 32 | 1315695 | 0 / 0 | 69888 / 47817 |
| V4 | 17 / 9 / 14 | 18 / 13 / 18 | 1460046 | 6 / 0 | 150863 / 55956 |
| V5 | 6 / 13 / 3 | 5 / 7 / 21 | 1286922 | 0 / 0 | 68867 / 45916 |
| V6 | 6 / 6 / 9 | 4 / 1 / 20 | 1490088 | 0 / 0 | 81805 / 55404 |
| V7 | 6 / 20 / 2 | 12 / 7 / 31 | 1431182 | 0 / 0 | 78428 / 45306 |

V1 ends the regime by never stopping in it, at 3 times the calls and with `maxfev` stops, and loses runs where converged points on a bound end with shortened steps (`info` 6 on MGH 1, Moré-Toraldo seeds 1 and 3, LINVERSE). V2 shows that the halving of $`\Delta_L`$ sets the cycle, but it brings back the zigzag next to a bound on HATFLDB from $`x_2 = 0`$ ([appendix C.3](#c3-the-rules-that-a-single-radius-and-the-reject-rule-lacked)), and fails HATFLDB with the huge Jacobian from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$. V5 keeps `tlmbcc` (with the x87 long double too) and shortens the tail, but solves fewer `lmstr1_bc` runs; V6 trades more of the same. V7 removes the noisy columns but not the regime. The hard set and the MGH probe were not run, since no rule was kept.

**The fixing rule against zeroing, on the second hard set** (the drivers of [section 10.4](#104-the-second-hard-set)). "Gained" lists runs (no run is lost); costs are in evaluations, over the runs that both solve (lower is better).

| Solver | Solved, zeroing / fixing rule (of 32, higher is better) | Gained | Cost, zeroing / fixing rule (evaluations, lower is better) |
|---|---|---|---|
| `lmder_bc` | 21 / 21 | — | 10725 / 9013 |
| `lmstr_bc` | 21 / 21 | — | 9628 / 7776 |
| `lmdif_bc` | 20 / 21 | DECONVB | 1514 / 1594 |
| `lmder_bc`, `mode` 2 | 19 / 20 | DECONVB | 4773 / 4642 |
| `lmstr_bc`, `mode` 2 | 19 / 20 | DECONVB | 4753 / 4636 |
| `lmdif_bc`, `mode` 2 | 19 / 20 | DECONVB | 1808 / 2092 |

With differences, LINVERSE costs more (387 to 503 and 420 to 730 evaluations), which accounts for the higher costs of `lmdif_bc`.

### C.5 The restart

The rules of [section 12.8](#128-the-restart) on the start $`x = (0.5, 0, 0, 0)`$ of HATFLDB with the huge Jacobian and `mode` 2, which `tlmbcc` checks (one or two failed checks per solver where it fails): D, R0 and R1 leave it at a wrong point in double precision, and D, R0 and R-once with the x87 long double. With `mode` 1, the 500 random starts of [section 11.3](#113-huge-jacobians-on-a-face) leave these runs at a wrong point (`lmder_bc` / `lmstr_bc`, of 500, lower is better):

| Rule, `mode` 1 | Double | x87 long double |
|---|---|---|
| none | 62 / 79 | 51 / 73 |
| **restart (adopted)**, and R-once | 32 / 50 | 24 / 47 |
| R0 | 38 / 59 | 28 / 55 |
| R1 | 34 / 56 | 25 / 52 |
| B | 62 / 50 | 51 / 51 |

B rescues only `lmstr_bc` runs. R0 and R1 rescue the standard start only because the next step happens to grow the radius above the `xtol` threshold. Besides the MGH probe, the restart changes no run of the problems of `tlmbcc` with the long forms in either mode, on arm64 in single and double precision, except from $`x = (0.5, 0, 0, 0)`$, and with the x87 long double except the standard start of HATFLDB with the huge Jacobian and `mode` 2; on x86_64, one other run restarts in double precision (Mathiesen, `lmstr1_bc`, 57 calls instead of 50, the same $`\|f\|`$). With BLAS and LAPACK, only Kojima-Shindo from $`(1, 0, 0, 1)`$ with `lmder_bc` and `lmdif_bc` takes more calls on the hard sets (`lmder_bc` 91 instead of 82 with `mode` 1 and 100 instead of 82 with `mode` 2, `lmdif_bc` 108 instead of 88 in both modes), and is still solved.
