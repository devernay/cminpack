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

## References

Each entry links back to the sections that cite it (↩).

### Methods and software

- <a id="ref-bcl99"></a>**[BCL99]** M. A. Branch, T. F. Coleman, Y. Li, "A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems", SIAM J. Sci. Comput. 21(1), 1-23, 1999 (SciPy's `trf`). https://doi.org/10.1137/S1064827595289108 [↩ §2](#2-previous-work)
- <a id="ref-ceres"></a>**[Ceres]** Ceres Solver, http://ceres-solver.org/. Bounds handling in [`internal/ceres/trust_region_minimizer.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) (commit `5858496`). [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-ceres187"></a>**[Ceres187]** Ceres Solver issue 187, "Bounds constrained optimization algorithm is not correct", opened 2015, open as of 2026: https://github.com/ceres-solver/ceres-solver/issues/187 [↩ §2](#2-previous-work)
- <a id="ref-cgt92"></a>**[CGT92]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *LANCELOT: A Fortran Package for Large-Scale Nonlinear Optimization (Release A)*, Springer Series in Computational Mathematics 17, Springer, 1992. https://doi.org/10.1007/978-3-662-12211-2 [↩ §2](#2-previous-work)
- <a id="ref-cmpfit"></a>**[cmpfit]** C. B. Markwardt, cmpfit (MPFIT in C), https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html. The code was read in [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) of the mirror https://github.com/acinostroza/cmpfit at commit [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c). (The page https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html refuses automated requests and was not re-checked.) [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-cmpfit1"></a>**[cmpfit1]** cmpfit mirror issue 1, "Predicted reduction is too small after a step is shortened at a parameter limit", 2026: https://github.com/acinostroza/cmpfit/issues/1 [↩ §2](#2-previous-work)
- <a id="ref-galahad"></a>**[GALAHAD]** GALAHAD, including LANCELOT B: https://www.galahad.rl.ac.uk/ [↩ §2](#2-previous-work)
- <a id="ref-jr75"></a>**[JR75]** F. James, M. Roos, "Minuit - a system for function minimization and analysis of the parameter errors and correlations", Comput. Phys. Commun. 10(6), 343-367, 1975. https://doi.org/10.1016/0010-4655(75)90039-9 [↩ §2](#2-previous-work)
- <a id="ref-kyf04"></a>**[KYF04]** C. Kanzow, N. Yamashita, M. Fukushima, "Levenberg-Marquardt methods with strong local convergence properties for solving nonlinear equations with convex constraints", J. Comput. Appl. Math. 172, 375-397, 2004. https://doi.org/10.1016/j.cam.2004.02.013. It was published again by mistake in volume 173; the erratum (vol. 177, p. 241, 2005, https://doi.org/10.1016/j.cam.2004.12.022) says to cite volume 172. [↩ §1](#1-introduction) [↩ §2](#2-previous-work)
- <a id="ref-levmar"></a>**[levmar]** M. I. A. Lourakis, levmar 2.6, https://users.ics.forth.gr/~lourakis/levmar/ (tarball [`levmar-2.6.tgz`](https://users.ics.forth.gr/~lourakis/levmar/levmar-2.6.tgz)). The bounded solver is in `lmbc_core.c`, and the test problems are in `lmdemo.c`. [↩ §2](#2-previous-work) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §10](#10-evaluation)
- <a id="ref-lm99"></a>**[LM99]** C.-J. Lin, J. J. Moré, "Newton's method for large bound-constrained optimization problems", SIAM J. Optim. 9(4), 1100-1127, 1999 (TRON). https://doi.org/10.1137/S1052623498345075 [↩ §2](#2-previous-work)
- <a id="ref-lmfit"></a>**[lmfit]** lmfit's constraint hint, archived: https://web.archive.org/web/20190204223728/http://apps.jcns.fz-juelich.de/doku/sc/lmfit:constraints [↩ §2](#2-previous-work)
- <a id="ref-lmfit-py"></a>**[lmfit-py]** lmfit-py, "Bounds implementation": https://lmfit.github.io/lmfit-py/bounds.html [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-mar09"></a>**[Mar09]** C. B. Markwardt, "Non-linear least squares fitting in IDL with MPFIT", ASP Conference Series 411, 251, 2009. https://arxiv.org/abs/0902.2850 [↩ §2](#2-previous-work)
- <a id="ref-scipy"></a>**[SciPy]** SciPy `least_squares`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html [↩ §2](#2-previous-work) [↩ §10](#10-evaluation)
- <a id="ref-tgt07"></a>**[TGT07]** A. Tröltzsch, S. Gratton, Ph. L. Toint, "Benchmarking of bound-constrained optimization software", CERFACS working note WN/PA/07/143, 2007. https://www.cerfacs.fr/algor/reports/2007/WN_PA_07_143.pdf [↩ §2](#2-previous-work)
- <a id="ref-vl04"></a>**[VL04]** C. Voglis, I. E. Lagaris, "A rectangular trust region dogleg approach for unconstrained and bound constrained nonlinear optimization", WSEAS International Conference on Applied Mathematics, 2004 (SciPy's `dogbox`; no DOI). https://www.cs.uoi.gr/~lagaris/papers/PREPRINTS/dogbox.pdf [↩ §2](#2-previous-work)

### Convergence theory

- <a id="ref-bm88"></a>**[BM88]** J. V. Burke, J. J. Moré, "On the identification of active constraints", SIAM J. Numer. Anal. 25(5), 1197-1211, 1988. https://doi.org/10.1137/0725068 [↩ §2](#2-previous-work) [↩ §9](#9-convergence)
- <a id="ref-bmt90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence)
- <a id="ref-cgst93"></a>**[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009 The content cited, (2.13), was not checked against the paper. [↩ §2](#2-previous-work) [↩ §9](#9-convergence)
- <a id="ref-cgt00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. Chapter 12: first-order convergence p. 459, keeping the Cauchy step's active constraints p. 461, identification Theorem 12.3.8 and Corollary 12.3.9. https://doi.org/10.1137/1.9780898719857 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence)
- <a id="ref-cgt88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029 [↩ §2](#2-previous-work) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence)
- <a id="ref-ckprs13"></a>**[CKPRS13]** P. D. Conejo, E. W. Karas, L. G. Pedroso, A. A. Ribeiro, M. Sachine, "Global convergence of trust-region algorithms for convex constrained minimization without derivatives", Appl. Math. Comput. 220, 324-330, 2013. https://doi.org/10.1016/j.amc.2013.06.041 The content cited was not checked against the paper. [↩ §9](#9-convergence)
- <a id="ref-mor78"></a>**[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in Numerical Analysis, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700 [↩ §1](#1-introduction) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §9](#9-convergence)
- <a id="ref-mor88"></a>**[Mor88]** J. J. Moré, "Trust regions and projected gradients", in System Modelling and Optimization, Lecture Notes in Control and Information Sciences 113, 1-13, Springer, 1988. https://doi.org/10.1007/BFb0042769 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence)

### Test problems and benchmarking

- <a id="ref-cgt88b"></a>**[CGT88b]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Testing a class of methods for solving minimization problems with simple bounds on the variables", Math. Comp. 50(182), 399-430, 1988. https://doi.org/10.1090/S0025-5718-1988-0929544-3 [↩ §10](#10-evaluation)
- <a id="ref-dm02"></a>**[DM02]** E. D. Dolan, J. J. Moré, "Benchmarking optimization software with performance profiles", Math. Programming 91, 201-213, 2002. https://doi.org/10.1007/s101070100263 [↩ §10](#10-evaluation)
- <a id="ref-les91"></a>**[Les91]** M. Lescrenier, "Convergence of trust region algorithms for optimization with bounds when strict complementarity does not hold", SIAM J. Numer. Anal. 28(2), 476-495, 1991 (NONSCOMP). https://doi.org/10.1137/0728026 [↩ §2](#2-previous-work)
- <a id="ref-mgh81"></a>**[MGH81]** J. J. Moré, B. S. Garbow, K. E. Hillstrom, "Testing unconstrained optimization software", ACM Trans. Math. Software 7(1), 17-41, 1981 (the problems in cminpack's [`examples/ssqfcn.c`](../examples/ssqfcn.c) and [`examples/vecfcn.c`](../examples/vecfcn.c)). https://doi.org/10.1145/355934.355936 [↩ §3](#3-problem-notation-and-minpacks-iteration)
- <a id="ref-scipy-tests"></a>**[SciPy-tests]** SciPy's tests, [`scipy/optimize/tests/test_least_squares.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py) (commit `e40beba`). [↩ §3](#3-problem-notation-and-minpacks-iteration)


