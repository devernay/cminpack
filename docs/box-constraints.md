# Bound-constrained least squares in cminpack

**TL;DR.** cminpack's [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c) add bounds $`\ell \le x \le u`$ to MINPACK's Levenberg-Marquardt solvers. Every step stays in the box and must reduce the model by a tenth of a projected-gradient (Cauchy) step, which gives global convergence in exact arithmetic; without finite bounds, the results are bit-identical to MINPACK's.

## Summary

MINPACK's least-squares solvers have no bounds on the variables, and the usual workaround, a change of variables such as $`x = c + w\tanh((v - c)/w)`$, never reaches a solution on a bound, which is when bounds matter. cminpack adds `lmder_bc`, `lmdif_bc`, `lmstr_bc` and their short forms, in every precision and in the C++ header. They keep MINPACK's Levenberg-Marquardt trust-region iteration and change it only when some bound is finite.

A variable on a bound that the gradient pushes outward is frozen; one that the Levenberg-Marquardt step still moves outward is fixed on its bound and the step of the others recomputed. A step that leaves the box is clamped to it if that keeps most of its model decrease, and is otherwise scaled as a whole, as in cmpfit, a C port of MINPACK with bounds; its predicted reduction is computed exactly. A safeguard compares it with a backtracking projected-gradient (Cauchy) step, repairs it to keep the bounds active at the Cauchy point, and replaces it by the Cauchy step unless it reduces the model by a tenth as much. A second radius follows the steps that fit in the box, the scaling and the radii follow the bounds, and `lmdif_bc` takes its differences inside the box.

These rules meet the hypotheses of the convergence theory of trust-region methods with bounds. A companion document proves that, in exact arithmetic, `lmder_bc` and `lmstr_bc` either stop at a stationary point or drive the stationarity measure to 0, and that the sequence converges to an isolated limit point where the Jacobian has no null direction tangent to the box.

The test program `tlmbcc` checks, in every precision, that no call leaves the box and that results are stationary. Measured once, on macOS arm64 with Apple clang in double precision: on 14 runs that are hard because of the bounds, the three solvers solve all 14, as cmpfit does, at 29% of cmpfit's cost in evaluations, while SciPy, levmar, Ceres and lmfit-py solve 4 to 10; on a second set of 32 runs, cminpack solves 21 or 22 and cmpfit 19 or 20. The remaining limitations are MINPACK's stall at a constant radius, `ftol` stops just short of a solution, stops under a Jacobian that is huge on a face, and rank deficiency next to a bound.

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

The appendices hold the test problems, the per-run results and the detailed evidence. Users mainly need sections [7](#7-edge-cases), [11](#11-limitations) and [13](#13-api-summary).

Citations such as [[KYF04]](#ref-kyf04) link to the [references](#references), which link back to the sections that cite them. Links to cminpack's own files point to their current version; the links of [section 3.2](#32-minpacks-levenberg-marquardt-iteration) to MINPACK's unbounded iteration, and those to `covar` and `covar1` in [section 13](#13-api-summary), point to release 1.3.16 ([`07eea43`](https://github.com/devernay/cminpack/tree/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07)), whose code is MINPACK's, before the iteration was shared with the bounded solvers. Links to other projects' code point to exact lines at a fixed commit. The companion document [Global convergence of the bounded solvers](box-constraints-proof.md) holds the proof.

## 2. Previous work

Bounds have been added to least-squares solvers in five ways: by changing the variables, by clipping MINPACK's steps, by projecting Levenberg-Marquardt steps with a line search, by trust-region methods that measure every step against a projected-gradient step, and by interior and reflective methods. This section reviews each family, with the libraries that implement it, and ends with what none of them gives a MINPACK user.

### 2.1 Changes of variables

The solver works on an unbounded $`v`$, and the model is evaluated at

```math
x = c + w \tanh\!\left(\frac{v - c}{w}\right), \qquad c = \frac{\ell + u}{2}, \quad w = \frac{u - \ell}{2},
```

or at $`x = e^{v}`$ for $`x \gt 0`$, with the Jacobian and covariance corrected by $`dx/dv`$. MINUIT [[JR75]](#ref-jr75) uses $`x = \ell + (\sin v + 1)(u - \ell)/2`$, which lmfit-py [[lmfit-py]](#ref-lmfit-py) applies over MINPACK; the C library lmfit recommends a $`\tanh`$ [[lmfit]](#ref-lmfit), and cminpack documented that hint before it had bounded solvers ([`examples/tlmderc.c`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/examples/tlmderc.c#L85-L92) with `BOX_CONSTRAINTS`). No library change is needed, but a $`\tanh`$ or an exponential reaches the bound only at infinity, and the $`\sin`$ transform has a zero derivative there, so a solution on a bound is never reached; the stopping tests measure $`v`$, not $`x`$; and the problem becomes more nonlinear even with no bound active.

### 2.2 MINPACK with clipped steps: cmpfit

cmpfit [[Mar09]](#ref-mar09) [[cmpfit]](#ref-cmpfit), a C port of MINPACK's `lmdif` with bounds, keeps MINPACK's iteration and adds, in [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c): **freezing** ([L496-524](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L496-L524)), which zeroes the Jacobian column of a variable on a bound when the gradient $`g = J^\top f`$ points out of the box; **shortening and snapping** ([L665-716](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L665-L716)), which zeroes the outward components of the Levenberg-Marquardt step $`p`$, scales it by the largest $`\alpha \le 1`$ that keeps it in the box, and snaps points within rounding of a bound onto it; and **one-sided differences** at the upper bound only ([L1148-1153](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L1148-L1153)). It has no convergence theory, and its predicted reduction is wrong for shortened steps. With the model $`q(s) = \tfrac12\|f + Js\|^2`$, the scaled predicted reduction of a step $`s`$ is

```math
\text{prered} = \frac{2\bigl(q(0) - q(s)\bigr)}{\|f\|^2} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} ,
```

which for $`s = \alpha p`$, with $`f^\top Jp = -(\|Jp\|^2 + \lambda\|Dp\|^2)`$, is $`\bigl(\alpha(2-\alpha)\|Jp\|^2 + 2\alpha\lambda\|Dp\|^2\bigr)/\|f\|^2`$. cmpfit applies MINPACK's formula to the already shortened step and multiplies by $`\alpha`$ again ([L775-777](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L775-L777)), which gives $`(\alpha^4\|Jp\|^2 + 2\alpha^3\lambda\|Dp\|^2)/\|f\|^2`$, too small by a factor between about $`\alpha^3/2`$ and $`\alpha^2`$: poor steps are accepted and the radius grows when it should shrink. This was reported, with a fix, to the cmpfit mirror [[cmpfit1]](#ref-cmpfit1). The bounded solvers borrow cmpfit's freezing, shortening and snapping, and replace its predicted reduction by the exact one.

### 2.3 Projected Levenberg-Marquardt steps and line searches

Kanzow, Yamashita and Fukushima [[KYF04]](#ref-kyf04) solve nonlinear *equations* on a convex set: their Algorithm 3.12 (p. 392) takes a projected Levenberg-Marquardt step if it reduces $`\|F\|`$ enough, and a projected-gradient step otherwise. Every limit point is stationary, but the fast local rate needs a zero residual, and their tests are zero-residual equations only. levmar [[levmar]](#ref-levmar) implements it in `levmar_bc_der` and `_dif` (`lmbc_core.c`, line 353; levmar is a tarball, so its code is cited by file and line), with a line search along the projected direction (line 819), and projects an infeasible start with a warning (line 516). Ceres Solver [[Ceres]](#ref-ceres) runs a [projected line search](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L103-L107) along its unconstrained step; [its source says](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) that this is "incorrect and not terribly effective", and its issue on bounds is open [[Ceres187]](#ref-ceres187). For fitting, where residuals are rarely zero, these methods are a weak basis.

### 2.4 Trust regions with a Cauchy point

Trust-region methods for bounds measure every step against a *Cauchy step* along the projected-gradient path $`P(x - tg) - x`$: a step that reduces the model by a fixed fraction of the Cauchy step's reduction inherits its global convergence. Conn, Gould and Toint [[CGT88a]](#ref-cgt88a) proved it for bounds with diagonal scaling, with a *generalized Cauchy point* (the first local minimizer of the model along the path), and the identification of the active bounds if the step keeps those of the Cauchy point; the identification (Theorem 14) assumes strict complementarity (AS.7, p. 451). Moré [[Mor88]](#ref-mor88) used a Cauchy step found by backtracking, and gave only global convergence results, leaving the "rate of convergence results" for later (p. 2). Burke and Moré [[BM88]](#ref-bm88) characterized the algorithms that identify the active constraints in a finite number of iterations, under a nondegeneracy assumption equivalent to strict complementarity (p. 1197). Burke, Moré and Toraldo [[BMT90]](#ref-bmt90) extended the theory to convex sets, with identification and rates for linear constraints; the generalized Cauchy point of [[CGT88a]](#ref-cgt88a) "is therefore not covered by our theory" (p. 316). Lescrenier [[Les91]](#ref-les91) treated degenerate solutions, where only the strongly active constraints are identified (as reported in [[CGT00]](#ref-cgt00), p. 473; the paper itself was not checked). LANCELOT [[CGT92]](#ref-cgt92), now in GALAHAD [[GALAHAD]](#ref-galahad), uses the generalized Cauchy point, in a package for general large-scale nonlinear optimization. Conn, Gould, Sartenaer and Toint [[CGST93]](#ref-cgst93) allowed inexact projections, general norms and approximate gradients (abstract and introduction, pp. 164-165). TRON [[LM99]](#ref-lm99) is a trust-region Newton method whose minor iterates use projected searches and preconditioned conjugate gradients, with a radius update by quadratic interpolation; its superlinear rate needs the Hessian $`\nabla^2 f`$ and a strong second-order sufficiency condition ((5.2), p. 1111). [[CGT00]](#ref-cgt00) (chapter 12) gathers the theory; its identification theorem (Theorem 12.3.8) assumes the nondegeneracy condition AO.4b. In a benchmark of bound-constrained solvers [[TGT07]](#ref-tgt07), LANCELOT needed the fewest evaluations (the report's conditions were not checked). None of them is a least-squares solver with MINPACK's interface. The bounded solvers take their safeguard from this family.

### 2.5 Interior and reflective methods

The trust-region reflective method of Branch, Coleman and Li [[BCL99]](#ref-bcl99), SciPy's `least_squares` method `trf` [[SciPy]](#ref-scipy), scales the trust region by the distance to the bounds and reflects steps that would leave the box; SciPy moves a start within $`10^{-10}`$ of a bound inside ([`make_strictly_feasible`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L440-L464)). The rectangular trust-region dogleg of Voglis and Lagaris [[VL04]](#ref-vl04), SciPy's `dogbox`, intersects a box-shaped trust region with the bounds. Both are new solvers, and SciPy rejects equal bounds ([L897-899](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L897-L899)).

### 2.6 The gap

None of these gives a MINPACK user MINPACK's iteration and results when no bound is active, exact solutions and starts on a bound, no evaluation outside the box (also for differences), and a convergence theory for nonzero residuals. The bounded solvers combine cmpfit's structure, corrected, with the Cauchy-step safeguard of [section 2.4](#24-trust-regions-with-a-cauchy-point).

## 3. Problem, notation and MINPACK's iteration

This section states the problem and its optimality conditions, MINPACK's iteration, whose rules the later sections change, the measures used throughout, and the test problems.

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

`lmpar` ([`src/lmpar.c` L277-288](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmpar.c#L277-L288)) has five **exits**: the Gauss-Newton exit ($`\lambda = 0`$ when the Gauss-Newton step has $`\|Dp\| \le 1.1\Delta`$); the normal exit ($`\bigl|\|Dp\| - \Delta\bigr| \le 0.1\Delta`$); two **short exits**, when its lower bound on $`\lambda`$ is zero and $`\|Dp\| - \Delta`$ is negative and no longer increasing (possible when $`J`$ is rank-deficient), or when $`\|Dp\| = 0`$ (cminpack only), where $`\|Dp\|`$ can be arbitrarily smaller than $`\Delta`$; and the 10th iteration, where $`\|Dp\|`$ is not constrained. So $`\|Dp\| \le 1.1\Delta`$ on every exit but the 10th.

The step is accepted if the ratio of the actual to the predicted reduction,

```math
\rho = \frac{\phi(x) - \phi(x+s)}{q(0) - q(s)} ,
```

is at least $`10^{-4}`$. A step is **poor** if $`\rho \le 1/4`$, and **good** if $`\rho \ge 3/4`$, or $`\lambda = 0`$ and $`\rho \gt 1/4`$; the other steps, with $`1/4 \lt \rho \lt 3/4`$ and $`\lambda \gt 0`$, are in the **middle band**. MINPACK then updates the radius ([L435-L455](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L435-L455)):

```math
\Delta^+ =
\begin{cases}
\tau \min(\Delta, 10\|Ds\|), \quad \tau \in [0.1, 0.5] & \text{poor step},
\\ 2\|Ds\| & \text{good step},
\\ \Delta & \text{middle band}.
\end{cases}
```

On the first iteration, $`\Delta`$ is reduced to the first step's length ([L390](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L390)). In the code, `pnorm` is $`\|Ds\|`$, and `prered` is the scaled predicted reduction $`2(q(0) - q(s))/\|f\|^2`$ ([L414-425](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L414-L425)).

The solvers return `info`: 0 for improper input (no call); 1, 2 or 3 when the `ftol` test (relative reductions at most `ftol`), the `xtol` test ($`\Delta \le \text{xtol}\cdot\|Dx\|`$) or both stop the solver; 4 for the `gtol` test; 5 at `maxfev`; 6 to 8 when a tolerance is too small (the short forms report 8 as 4). Values 1 to 4 report convergence, but do not prove stationarity.

### 3.3 Measures and units

**Stationarity** is measured by

```math
\frac{\|P(x - g) - x\|_\infty}{1 + \|g\|_\infty} ,
```

which is 0 exactly at the stationary points (dimensionless, lower is better). **Cost** is counted in **evaluations** (lower is better): $`n_f + n\,n_J`$ for $`n_f`$ function and $`n_J`$ analytic Jacobian evaluations, also when `lmstr_bc` gets the Jacobian one row at a time, and MINPACK's `nfev` for `lmdif_bc`. Whole-suite totals of the test program [`tlmbcc`](../examples/tlmbcc.c) are counted in **calls** of the callback (a Jacobian of `lmstr1_bc` costs $`m`$ calls), labelled "`tlmbcc` calls", and never compared with evaluations.

The **MGH problems** are the test problems of Moré, Garbow and Hillstrom [[MGH81]](#ref-mgh81) in cminpack's [`examples/testdata/ssq.data`](../examples/testdata/ssq.data) (computed by [`examples/ssqfcn.c`](../examples/ssqfcn.c)), numbered as there (MGH 1 to 18; 18 functions, 28 instances).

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
    FX -- no --> G["clamp or scale p to the box, and snap it: candidate step"]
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
3. **shortens** the step to stay in the box, by clamping it or by scaling it as a whole, and **snaps** it onto the bounds, which gives the candidate step;
4. computes the **Cauchy step** $`s_C`$ for the radius $`\Delta`$, **repairs** the candidate so that it keeps the bounds active at the Cauchy point, and keeps it only if it passes the **safeguard**, a test of its model decrease against that of $`s_C`$; otherwise it takes $`s = s_C`$;
5. evaluates $`f(x + s)`$, and computes $`\rho`$ with the **exact predicted reduction** of $`s`$;
6. updates the **radii** $`\Delta`$ and $`\Delta_L`$, and accepts the step if $`\rho \ge 10^{-4}`$, or by a **restart**, when the `xtol` test would otherwise stop the solver after a rejected step that decreased $`\|f\|`$.

The stopping tests are MINPACK's, except that with `mode` 1 the `xtol` test leaves out the variables with the provisional scale 1, and that the restart replaces some `xtol` stops. Two parts of the method, the scale-back of step 1 and the last try of the Cauchy search of step 4, are not needed in practice but make the hypotheses of the convergence theory hold at every iteration; they are called the **two guards** below, to keep them apart from the safeguard.

## 5. The stages of an iteration

This section describes the stages of [section 4](#4-overview-of-the-method) in the order in which the code runs them, each with what it does, how, and why. The iteration is `lmcore` in [`src/lmder.c`](../src/lmder.c), shared by `lmder`, `lmdif`, `lmder_bc` and `lmdif_bc`, and `lmstrcore` in [`src/lmstr.c`](../src/lmstr.c) for `lmstr` and `lmstr_bc`; both take the bounds and the work array `wab` as their last arguments, `NULL` for the unbounded functions, and run their bounded code in blocks behind `if (bounded)`. The steps between `lmpar` and the evaluation of $`f(x+s)`$ are in [`src/lmbc.c`](../src/lmbc.c): [`lmbc_step`](../src/lmbc.c#L276-L512) calls the fixing rule, the shortening and snapping, the exact model decrease [`lmbc_decrease`](../src/lmbc.c#L69-L95), the Cauchy search [`lmbc_cauchy`](../src/lmbc.c#L105-L172), the repair and the safeguard. Line numbers below are those of `lmcore` unless another file is named.

### 5.1 The Jacobian of `lmdif_bc`

The iteration starts at a new point with its Jacobian. [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) call the user's, and [`lmdif_bc`](../src/lmdif.c) approximates it by forward differences in [`lmdif_bc_jac`](../src/lmdif.c#L288-L359), a copy of [`fdjac2`](../src/fdjac2.c) whose difference points stay in the box ([`lmdif_bc_point`](../src/lmdif.c#L262-L286)); the public `fdjac2` is unchanged. For column $`j`$, with $`\eta = \sqrt{\max(\text{epsfcn}, \varepsilon)}`$ and $`h = \eta|x_j|`$ (or $`\eta`$ if $`x_j = 0`$), the difference point is

```math
x_j' = \begin{cases}
x_j + h & \text{if } x_j + h \le u_j,
\\ x_j - h & \text{if } x_j + h \gt u_j \text{ and } x_j - h \ge \ell_j,
\\ \text{the farther bound} & \text{otherwise (the box is narrower than } h \text{ on both sides)},
\end{cases}
```

and the column divides by the actual step $`x_j' - x_j`$, which may differ from $`h`$ (rounding, or a point clamped to the box). A variable with equal bounds gets a zero column without any function evaluation. So the function is never evaluated outside the box, since the trial points of the later stages stay in it too.

**The retry rule.** After a step onto a bound at or near 0, other variables can be left within rounding of 0 (for example $`10^{-16}`$ or $`3 \cdot 10^{-8}`$). The step $`\eta|x_j|`$ then changes $`f`$ only by rounding, so the column is zero or noise, the scaled gradient vanishes, and the solver would report convergence at a wrong point. So, if $`|x_j| \lt 1`$ and

```math
|f_i(x + h e_j) - f_i(x)| \le 10\,\varepsilon \max_k |f_k(x)| \quad \text{for every } i ,
```

the column is computed again, once, with the step $`\eta`$, still towards the inside (unless that point is the first one). The change is compared with the *largest* residual, so that a residual that is itself tiny, such as $`f_3 = x_3`$ in the helical valley (MGH 5), does not count as a change; `nfev` counts the retries.

### 5.2 Freezing

With the Jacobian, `lmcore` computes the gradient $`g = J^\top f`$, before the factorization ([L315-L345](../src/lmder.c#L315-L345)), and stops with `info` 0 (4 at a zero residual) if it is not finite. The **frozen set** ([`lmbc_frozen`](../src/lmbc.c#L35-L51)) is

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

where $`s`$ is the last accepted step, and $`\lambda`$ (only the starting value of `lmpar`) is divided by $`r^2`$. This is skipped at the first iteration. $`s`$ is kept in `wab + n`, free between iterations, so there is no API or ABI change. *Why:* when $`D`$ jumps, the trust region shrinks by the same factor in the units of $`x`$, and the `ftol` or `xtol` test stops the solver; on HS25 (problem 14), $`d_3`$ grows by $`2.9 \cdot 10^8`$ at the second Jacobian. Every rule of the method is homogeneous of degree 1 in $`(D, \Delta, \Delta_L)`$, so the rescaled method is the method without rescaling run with the scaling $`D_k/\varrho_k`$, $`\varrho_k = \prod_{i\lt k} r_i`$, except for the variables that the `xtol` test of [section 5.12](#512-the-stopping-tests) leaves out.

### 5.4 The Levenberg-Marquardt step and the scale-back

`lmpar` computes the LM step $`p`$, as in MINPACK, for the radius $`\min(\Delta, \Delta_L)`$ ([L501-L507](../src/lmder.c#L501-L507)). $`\Delta_L`$ is **binding** when $`\Delta_L \lt \Delta`$ and `lmpar` returned $`\lambda \gt 0`$.

**The scale-back** ([L518-L534](../src/lmder.c#L518-L534)). If $`\|Dp\| \gt 1.1\min(\Delta, \Delta_L)`$, which only `lmpar`'s 10th exit can return ([section 3.2](#32-minpacks-levenberg-marquardt-iteration)), $`p`$ is scaled to $`\|Dp\| = 1.1\min(\Delta, \Delta_L)`$, and the step counts as shortened. *Why:* every step then stays within a fixed multiple of its radius, which the convergence theory needs; it is the first of the two guards.

`lmpar`'s other exits can also return a step much shorter than the radius, which MINPACK's radius rule then turns into a smaller radius after a good step: with the rows $`(1, 1)`$ and $`(0, 0)`$ of $`J`$, $`f = (-1, 0)`$, $`D = \mathrm{diag}(10, 0.1)`$ and $`\Delta = 1`$, `lmpar` returns $`\lambda \approx 10^{-18}`$ and $`\|Dp\| \approx 0.1\,\Delta`$. The proof shows that this happens only when $`\Delta`$ is large compared with the gradient, so not once the radius is small.

On the first iteration, MINPACK reduces the initial radius to the first step's length; the bounded solvers use the length of the LM step *before* the later stages shorten it (after the scale-back), for $`\Delta`$ and for $`\Delta_L`$ ([L536-L548](../src/lmder.c#L536-L548)). With the length of the shortened step, as in cmpfit, a start near a bound would make the radius tiny, and the `xtol` test would stop the solver far from the solution. The radii of this first trial at each point are kept for the restart of [section 5.11](#511-the-restart).

### 5.5 The fixing rule

`lmcore` then hands the step to [`lmbc_step`](../src/lmbc.c#L276-L512), whose first stage is the fixing rule ([L322-L403 of `lmbc.c`](../src/lmbc.c#L322-L403)). If $`p`$ moves a variable that is on a bound, and not frozen, outward ($`p_j \lt 0`$ with $`x_j = \ell_j`$, or $`p_j \gt 0`$ with $`x_j = u_j`$), the variables on a bound that $`p`$ moves outward or leaves in place are **fixed** on their bound, and $`p`$ is replaced by the LM step of the others: `lmpar` is called again, on their columns only, for the same radius $`\min(\Delta, \Delta_L)`$, starting from the same $`\lambda`$, and its step is scaled back as in [section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back). This is repeated while the new step moves another variable on a bound outward. A fixed variable has $`p_j = 0`$ in the next round, so the set of fixed variables grows strictly, and there are at most $`n`$ rounds; the step counts as shortened.

*Why:* the LM step can move a variable on a bound outward through its coupling with the others, although its gradient points inward. Zeroing that component, as cmpfit does, leaves a step that is no longer an LM step and often fails the safeguard; the Cauchy step that replaces it can leave a neighbouring variable a rounding error from its bound, where the next steps are blocked ([appendix C.4](#c4-the-fixing-rule)). The recomputed step is the LM step on the face where the fixed variables stay, as in the inner loop of active-set methods.

*How:* the columns of the fixed variables are moved to the end of the QR factorization $`J\Pi = QR`$ by Givens rotations ([`lmbc_move`](../src/lmbc.c#L213-L270)), `lmpar` runs on the leading block of $`R`$, and the columns are moved back: no function evaluation and no new factorization, one `lmpar` call plus $`O(n^2)`$ per moved column per round. The column order is kept in `wab` as reals, so there is no API or ABI change; reals hold column numbers exactly only up to $`2/\varepsilon`$, so when $`n \gt 2/\varepsilon`$ (in practice only in half precision, $`n \gt 2048`$) the components are zeroed instead.

### 5.6 Shortening and snapping

The step is then made feasible ([L405-L467 of `lmbc.c`](../src/lmbc.c#L405-L467)):
1. **Zero** the components that still move a variable on a bound outward (by rounding, or when $`n \gt 2/\varepsilon`$), and $`p_j`$ for $`j \in F`$, which is already 0 up to rounding.
2. **Clamp or scale**, if $`x + p`$ is outside the box. The clamped step $`p^\Omega = P(x + p) - x`$ cuts only the components that cross a bound; the scaled step $`\alpha p`$ cuts them all by the same factor, the largest $`\alpha \le 1`$ that keeps $`x + \alpha p`$ in the box:

```math
\alpha = \min\Bigl(1,\ \min_{p_j \lt 0} \frac{\ell_j - x_j}{p_j},\ \min_{p_j \gt 0} \frac{u_j - x_j}{p_j}\Bigr) .
```

The clamped step is taken if it keeps most of the model decrease of $`p`$,

```math
q(0) - q(p^\Omega) \;\ge\; \theta_c\,\bigl(q(0) - q(p)\bigr), \qquad \theta_c = 0.97 ,
```

and the scaled step otherwise. *Why:* with scaling alone, one variable close to its bound stops all the others, and the iterates zigzag next to the bound in tiny steps. Clamping stops only that variable, but it changes the direction of the step, and when the variables are strongly coupled the clamped step can lose most of the decrease of $`p`$, or increase the model. The test tells the two cases apart, for two model evaluations ([section 5.7](#57-the-exact-predicted-reduction)) and no function evaluation. Clamping without this test loses runs ([section 12.6](#126-shortening-and-snapping)).

3. **Snap.** In a scaled step, the component that limits $`\alpha`$ is set exactly to its bound; in both, every component $`y_j`$ of the new point $`y`$ with

```math
y_j \lt \ell_j + \varepsilon\max(|\ell_j|, |x_j|) \;\Rightarrow\; y_j = \ell_j ,
\qquad
y_j \gt u_j - \varepsilon\max(|u_j|, |x_j|) \;\Rightarrow\; y_j = u_j .
```

The tolerance uses $`|x_j|`$ as well as the bound, so that a bound at 0 also snaps. It is 0 for a variable that leaves a bound at 0, which is therefore not snapped back however small its move: snapping it back would keep a variable on a face where no LM step can move it by more than a rounding error.

The **candidate step** is the difference between the snapped point and $`x`$. A step is **shortened** if it is not $`p`$: scaled back, recomputed with variables fixed, clamped or scaled, a component zeroed, or, in the next stages, repaired or replaced by the Cauchy step; snapping alone does not count, since it moves a point by a rounding error. Snapping puts a variable that reaches a bound exactly on it, so the freezing test uses exact equality; a variable left a little inside a bound, by more than the snapping tolerance, is not snapped.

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

This is a backtracking (Armijo) point, as in [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90); every trial has $`\|Ds(t)\| \le t\|D^{-1}g\| \le \Delta`$, since the projection only shortens each component. It is not the generalized Cauchy point of [[CGT88a]](#ref-cgt88a) ((9)-(11)), the first local minimizer of the model along the path inside the trust region; [[BMT90]](#ref-bmt90) (p. 316) note that this choice "is not covered by our theory", and [[CGT00]](#ref-cgt00) (chapter 12) uses a third form, a Goldstein-type condition ((12.2.1)-(12.2.2), p. 453). Each trial costs $`O(n^2)`$ (the model decrease of [section 5.7](#57-the-exact-predicted-reduction)) and no function evaluation. $`t_0`$ uses the whole gradient, including its frozen components, which the projection puts back on their bound (leaving them out of $`\|D^{-1}g\|`$ had no measurable effect). The search uses the radius $`\Delta`$, not $`\min(\Delta, \Delta_L)`$: $`\Delta_L`$ changes only the candidate.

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

**Without the two guards**, the scale-back and the last try, the bound on $`\|Ds\|`$ and the existence of a Cauchy point at every non-stationary point would become assumptions of the theory; the second cannot be assumed, since near a zero-residual limit the halvings needed grow without bound.

### 5.9 The repair and the safeguard

**The repair** ([L475-L492 of `lmbc.c`](../src/lmbc.c#L475-L492)). Let $`x_C = x + s_C`$ and $`A_C = \{j : x_{C,j} \in \{\ell_j, u_j\}\}`$, the variables on a bound at the Cauchy point. The candidate step $`\tilde s`$ of [section 5.6](#56-shortening-and-snapping) is replaced by

```math
s^R_j = \begin{cases} s_{C,j} & j \in A_C,\\ \tilde s_j & j \notin A_C , \end{cases}
```

which puts $`x_j + s^R_j`$ on the bound for $`j \in A_C`$, and its model decrease is computed again, exactly. If $`\tilde s`$ already keeps those bounds, $`s^R = \tilde s`$; otherwise the step counts as shortened. The repaired step stays in the box, and every bound active at $`x_C`$ is active at $`x + s^R`$. *Why:* keeping the bounds of the Cauchy point is the hypothesis of the identification theorems [[CGT88a]](#ref-cgt88a) [[BMT90]](#ref-bmt90); rejecting outright a step that leaves one would replace by Cauchy steps many LM steps that reduce the model far more, while the repair keeps them.

**The safeguard** ([L494-L512 of `lmbc.c`](../src/lmbc.c#L494-L512)). The step, repaired or not, is kept only if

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
\tau\min(\Delta, 10\|Ds\|) & \text{poor step (MINPACK)},
\\ \max(\Delta,\ 2\|Ds\|) & \text{good step, shortened},
\\ \Delta & \text{good step, not shortened, } \Delta_L \text{ binding},
\\ 2\|Ds\| & \text{good step, not shortened, not binding (MINPACK)},
\\ \Delta & \text{middle band (MINPACK)},
\end{cases}
```

```math
\Delta_L^+ = \min\left(\Delta^+,\; \begin{cases}
\tau\min(\Delta_L, 10\|Ds\|) & \text{poor step},
\\ \max(2\|Ds\|,\ \Delta_L/2) & \text{good step, shortened},
\\ 2\|Ds\| & \text{good step, not shortened, } \Delta_L \text{ binding},
\\ \Delta^+ & \text{good step, not shortened, not binding},
\\ \Delta_L & \text{middle band}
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

So $`0 \lt \Delta_L \le \Delta`$ at every iteration, unless a zero step makes both radii 0 (and MINPACK's tests then stop the solver). Both radii are scaled by the same factor when the scaling grows ([section 5.3](#53-the-scaling)). Each departure from MINPACK has a reason. After a good shortened step, $`\max(\Delta, 2\|Ds\|)`$ gives the $`\Delta^+ \ge \Delta`$ that the theory requires after a very successful step ([[BMT90]](#ref-bmt90), p. 314), where MINPACK's $`2\|Ds\|`$ would shrink the radius; unshortened steps keep MINPACK's rule, so that the radius still shrinks after Gauss-Newton steps near a solution and inactive bounds do not change the iteration. Keeping $`\Delta`$ when $`\Delta_L`$ binds avoids the same shrinking, since $`2\|Dp\| \approx 2\Delta_L`$ can be far below $`\Delta`$. $`\Delta_L`$ itself gives the LM step the small radius that cmpfit's single radius gets after a shortened step, so that the next LM steps fit in the box, while $`\Delta`$ keeps the rules of the theory; its floor $`\Delta_L/2`$ lets a series of short steps shrink it only gradually. $`\Delta`$ still shrinks after a good unshortened step with $`\lambda = 0`$ (MINPACK's rule) or on `lmpar`'s short exits; the proof covers both.

### 5.11 The restart

After the radius update ([L660-L673](../src/lmder.c#L660-L673)), if the trial step is rejected ($`\rho \lt 10^{-4}`$) although it decreased the sum of squares (actual and predicted reductions both positive), $`\Delta`$ is at the `xtol` threshold ($`\Delta \le \text{xtol}\cdot\|Dx\|`$), and the `ftol` test does not stop the solver, the trial point is accepted, and $`\Delta`$ and $`\Delta_L`$ are reset to the radii of the first trial at the point just left (at the starting point, after MINPACK's first-iteration cut of the radius to the step length); $`\lambda`$ is not reset, since `lmpar` clamps its starting value to its own bounds. All the stopping tests then apply at the new point: with `maxfev` reached, for example, the solver stops with `info` 5 instead of the `xtol` stop.

*Why:* when the radius reaches the `xtol` threshold through rejected trials, the stop says that the model is inaccurate at every larger radius, not that the iterates converge, and the solver holds a point with a lower sum of squares. Under a Jacobian column that grows without bound at a face, the model of a variable a hair inside the bound can overestimate the decrease by a factor $`10^4`$ at every such radius ([section 11.3](#113-huge-jacobians-on-a-face)). Each restart costs an evaluation and lowers the sum of squares, so `maxfev` bounds their number; the restart needs `xtol` > 0, so the method without stopping tests, which the theory is about, never restarts.

### 5.12 The stopping tests

When a step is accepted ([L675-L703](../src/lmder.c#L675-L703)), it is kept in `wab + n` for the rescaling of [section 5.3](#53-the-scaling), and the norm $`\|Dx\|`$ of the `xtol` test is computed. With `mode` 1, the `xtol` test (`info` 2 or 3) and the `info` 7 test become

```math
\Delta \le \text{xtol}\cdot\|Dx\|_{\ne 1}, \qquad \Delta \le \varepsilon\,\|Dx\|_{\ne 1}, \qquad
\|Dx\|_{\ne 1} = \Bigl(\sum_{j:\ d_j \ne 1} d_j^2 x_j^2\Bigr)^{1/2} ,
```

which leave out the variables whose $`d_j`$ is exactly 1: the provisional scale of a variable that started on a bound (or of a zero column, as in MINPACK), as long as its column norm has not exceeded 1. The initial $`\Delta = \text{factor}\cdot\|Dx\|`$ uses the whole norm. *Why:* on HS25, $`x_1 = 100`$ starts on its bound with $`d_1 = 1`$, so $`\|Dx\| \approx 100`$ comes from $`x_1`$ alone, and the test would stop the solver after one Gauss-Newton step, far from the solution. Leaving terms out can only delay an `xtol` stop; if every $`d_j`$ is 1, the run ends on another test. With `mode` 2, and without bounds, the tests are MINPACK's ([L705-L718](../src/lmder.c#L705-L718)).

### 5.13 `lmstr_bc`

[`lmstr`](../src/lmstr.c) does not store $`J`$: it builds the triangular factor $`R`$ one Jacobian row at a time with [`rwupdt`](../src/rwupdt.c). If $`J = QR`$, zeroing column $`j`$ of $`J`$ only zeroes column $`j`$ of $`R`$, which stays triangular. So [`lmstr_bc`](../src/lmstr.c) builds $`R`$ exactly as `lmstr` does, computes the gradient as $`g = R^\top(Q^\top f)`$, zeroes the frozen columns of $`R`$ ([`src/lmstr.c` L317-L349](../src/lmstr.c#L317-L349)), and lets `lmstr`'s existing rank-deficient path ([`qrfac`](../src/qrfac.c) with pivoting) handle the zero diagonal. The rest is the iteration of [`lmder_bc`](../src/lmder.c), with the same blocks in `lmstrcore`.

## 6. Parameters

The stages of [section 5](#5-the-stages-of-an-iteration) use a few constants of their own, besides MINPACK's, which are unchanged (the acceptance threshold $`10^{-4}`$, the bounds $`1/4`$ and $`3/4`$ on $`\rho`$, the shrink factor $`\tau \in [0.1, 0.5]`$ and the factor 2 of the radius growth). None is a user argument. The table lists them with their role and the reason for their value (no numerical results).

| Constant | Value | Code | Role | Why this value |
|---|---|---|---|---|
| $`\kappa`$ | 0.1 | [`lmbc.c` L494-L512](../src/lmbc.c#L494-L512) | fraction of the Cauchy decrease that a kept step must reach ([section 5.9](#59-the-repair-and-the-safeguard)) | any fixed fraction in $`(0, 1)`$ gives the theory; 0.1 keeps most repaired LM steps |
| $`\mu_0`$ | 0.1 | [`lmbc.c` L105-L172](../src/lmbc.c#L105-L172) | the Armijo constant of the Cauchy search ([section 5.8](#58-the-cauchy-step)) | a standard value; it sets the last-try constant |
| `LMBC_PMAX` | 1.1 | [`cminpackP.h` L129](../src/cminpackP.h#L129) | the scale-back of a long LM step ([section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back)) | `lmpar`'s own bound on every exit but the 10th |
| `LMBC_MAXHALF` | 60 | [`lmbc.c` L97-L99](../src/lmbc.c#L97-L99) | the halvings of the Cauchy search | $`2^{-60} \approx 10^{-18}`$: enough whenever $`\lVert JD^{-1}\rVert ^2 \le n`$ and $`\lVert D^{-1}g\rVert `$ is not tiny |
| `LMBC_LASTT` | 1.8 | [`lmbc.c` L101-L103](../src/lmbc.c#L101-L103) | the last try $`\hat t = \min(t_0, 1.8/\hat\beta)`$ | $`2(1 - \mu_0)`$, the largest $`t\hat\beta`$ for which the decrease condition is proved |
| $`\theta_c`$ (`LMBC_CLAMP`) | 0.97 | [`lmbc.c` L272-L274](../src/lmbc.c#L272-L274) | fraction of the model decrease of $`p`$ that the clamped step must keep ([section 5.6](#56-shortening-and-snapping)) | values from 0.95 to 0.99 lose no run of the hard sets ([section 12.6](#126-shortening-and-snapping)) |
| snapping tolerance | $`\varepsilon\max(\lvert\text{bound}\rvert, \lvert x_j\rvert)`$ | [`lmbc.c` L448-L467](../src/lmbc.c#L448-L467) | snap a point within rounding of a bound onto it ([section 5.6](#56-shortening-and-snapping)) | relative to the bound and to $`x_j`$, so that a bound at 0 snaps, but 0 for a variable leaving a bound at 0 |
| $`\Delta_L`$ floor | $`\Delta_L/2`$ | [L612-L658](../src/lmder.c#L612-L658) | the smallest $`\Delta_L^+`$ after a good shortened step ([section 5.10](#510-the-trust-region-radii)) | lets $`\Delta_L`$ follow short steps, at most halving it per step |
| provisional scale | 1 | [L366-L382](../src/lmder.c#L366-L382) | $`d_j`$ of a variable that starts on a bound ([section 5.3](#53-the-scaling)) | MINPACK's value for a zero column |
| retry threshold | $`10\,\varepsilon\max_k\lvert f_k\rvert`$, for $`\lvert x_j\rvert \lt 1`$ | [`lmdif.c` L288-L359](../src/lmdif.c#L288-L359) | a difference column that is rounding noise is computed again ([section 5.1](#51-the-jacobian-of-lmdif_bc)) | ten rounding errors of the largest residual |
| fixing-rule limit | $`n \le 2/\varepsilon`$ | [`lmbc.c` L322-L403](../src/lmbc.c#L322-L403) | the largest $`n`$ for which the fixing rule runs ([section 5.5](#55-the-fixing-rule)) | the largest integer that a real holds exactly, with its neighbours |

The restart of [section 5.11](#511-the-restart) has no constant of its own: it uses the `xtol` threshold and the `ftol` test of the user.

## 7. Edge cases

The stages of [section 5](#5-the-stages-of-an-iteration) assume a box with some finite bound, a starting point inside it and a finite Jacobian. This section lists what the solvers do at the edges of those assumptions.

**No finite bound.** When both bound arrays are `NULL`, or contain only infinite elements, the `_bc` functions call the iteration of `lmdif`, `lmder` or `lmstr` without bounds, and their results, including `nfev` and `njev`, are bit-identical (the tests check this). `lmdif`, `lmder` and `lmstr` themselves run the same operations as before the bounded code was added, and share their iteration with it: with clang, and with gcc and `-ffp-contract=off`, the outputs of the existing tests are byte-identical to those of the code before the change. With gcc's default multiply-add contraction, a few driver outputs differ in the last digits, which the cross-check tolerates.

**One-sided and partial bounds.** Either array may be `NULL` for no bound on that side, and an element may be `-HUGE_VAL` or `HUGE_VAL` (or `-INFINITY`, `INFINITY`) for no bound on one variable.

**Equal bounds.** $`\ell_j = u_j`$ keeps $`x_j`$ constant: it is frozen at every iteration ([section 5.2](#52-freezing)), and `lmdif_bc` spends no evaluation on its column ([section 5.1](#51-the-jacobian-of-lmdif_bc)). Its variance reported by `covar` is 0.

**Invalid input.** The solvers return `info` 0, without any call to the function and with `nfev` (and `njev`) set to 0, if some $`x_j`$ is not in $`[\ell_j, u_j]`$, which also rejects $`\ell_j \gt u_j`$ and NaN bounds (and a NaN in $`x`$, when a bound array is given), or if `wab` is `NULL` and some bound is finite ([`lmbc_check`](../src/lmbc.c#L12-L33)).

**A start on a bound.** A variable that starts on a bound gets the provisional scale 1 with `mode` 1 ([section 5.3](#53-the-scaling)), is frozen if the gradient pushes it outward, and leaves the bound if the LM step or the Cauchy step moves it inward. Combustion (problem 6) starts with every variable on its lower bound.

**Non-finite values.** A NaN or infinite function value at the start, or a non-finite gradient or Jacobian at any iterate (also a column on a bound, which is checked before freezing zeroes it), stops the C solvers with `info` 0, unless the residual is zero, where they return the usual code of convergence. A non-finite value at a trial point is a failed step: its actual reduction is negative, and the poor-step rule shrinks both radii as for a large value. The solver does not use a non-finite derivative: a NaN has no sign, and an infinite slope into the box leaves no finite step. The f2c versions, like FORTRAN MINPACK, do not check.

**The Jacobian on the faces of the box.** The function is never evaluated outside the box, but the iterates can be exactly on a bound, so the Jacobian must be finite there. For $`\sqrt{x_j}`$ with $`\ell_j = 0`$, a derivative with a moderate cap, such as $`1/(2\sqrt{\max(x_j, \sqrt\varepsilon)})`$, as [`tlmbcc`](../examples/tlmbcc.c) uses, is the derivative at $`\sqrt\varepsilon`$, $`1/(2\varepsilon^{1/4})`$, below $`x_j = \sqrt\varepsilon`$. `lmdif_bc` needs no cap: its forward differences stay in the box, and for $`\sqrt{x_j}`$ at 0 they are finite, $`1/\sqrt h`$.

**A box narrower than the difference step.** `lmdif_bc` then takes the difference to the farther bound ([section 5.1](#51-the-jacobian-of-lmdif_bc)); problem 10 tests it, with a box of width $`\sqrt\varepsilon/5`$.

**A bound within rounding of the start.** The first step can be cut to a rounding error (problem 9, with a bound $`100\,\varepsilon`$ from the start); the first-iteration radius uses the length of the LM step before shortening, so that the `xtol` test does not stop the solver there ([section 5.4](#54-the-levenberg-marquardt-step-and-the-scale-back)).

**Other edges**, described with their stages: no Cauchy point and a zero step ([section 5.9](#59-the-repair-and-the-safeguard)), every scale provisional ([section 5.12](#512-the-stopping-tests)), and $`n \gt 2/\varepsilon`$ in half precision ([section 5.5](#55-the-fixing-rule)).

## 8. Cost

The bounded stages add work to each iteration, but no function evaluation, except for the retried difference columns of `lmdif_bc`. With $`n`$ variables and $`m`$ residuals, MINPACK's iteration costs $`O(mn^2)`$ operations per new point (the QR factorization) and one `lmpar` call plus one function evaluation per trial step. The bounded solvers add, per new point, the gradient $`J^\top f`$ ($`O(mn)`$; $`O(n^2)`$ in `lmstr_bc`, from $`R`$), the freezing and the scaling rules ($`O(n)`$), and, per trial step:
- the exact model decrease of each step considered, $`O(n^2)`$, done for the candidate, for the repaired step and for every trial of the Cauchy search, and for the LM step and the clamped step when the LM step leaves the box;
- the Cauchy search: at most 61 trials (60 halvings and the last try), each $`O(n^2)`$, plus $`O(n^2)`$ for $`\hat\beta`$ when the last try runs;
- the fixing rule: at most $`n`$ rounds, each with one `lmpar` call and $`O(n^2)`$ operations per column moved out of place and back; the round $`r`$ moves at most $`r`$ columns, so the worst case is $`n`$ `lmpar` calls and $`O(n^4)`$ operations;
- the shortening, the snapping and the repair, $`O(n)`$.

So the worst case per trial step is $`n + 1`$ `lmpar` calls and $`O(n^4)`$ operations, against MINPACK's one `lmpar` call; the number of fixing rounds was not measured, and the per-iteration cost of the Cauchy search was not timed. The function evaluations per trial are MINPACK's: one, plus, for `lmdif_bc`, the $`n`$ evaluations of a difference Jacobian at each new point and at most one retry per column, so at most $`2n`$. The memory is the work array `wab` of $`3n`$ reals, and the short forms need $`8n + m`$ reals of work space instead of $`5n + m`$ ($`mn + 8n + m`$ instead of $`mn + 5n + m`$ for `lmdif1_bc`).

Bounds that are not active at the solution still change the path, since they can be hit on the way and since the safeguard can replace an LM step even when no bound is active. A probe measured that cost on the 28 MGH problems of [`ssq.data`](../examples/testdata/ssq.data), from $`x_0`$, $`10\,x_0`$ and $`100\,x_0`$ (84 runs), with the long forms, `ftol` = `xtol` = $`\sqrt\varepsilon`$, `gtol` = 0, `factor` 100, `mode` 1 and `maxfev` = $`100(n+1)`$ ($`200(n+1)`$ with differences), and bounds $`10(1 + |v|)`$ outside both the start and the unbounded solution $`v`$, on each side; it was run once, in double precision with Apple clang `-O3` on arm64, with a driver that is not in the repository:

| Total cost over the 84 runs (evaluations, lower is better) | Without bounds | With inactive bounds | Runs bit-identical to the unbounded run (of 84, no direction) |
|---|---|---|---|
| [`lmder`](../src/lmder.c) / [`lmder_bc`](../src/lmder.c) | 35732 | 36831 | 28 |
| [`lmdif`](../src/lmdif.c) / [`lmdif_bc`](../src/lmdif.c) | 24850 | 23477 | 11 |

The bounded runs cost 3.1% more in total with `lmder_bc` and 5.5% less with `lmdif_bc`, and end at a higher $`\|f\|`$ than the unbounded run (by more than a relative $`10^{-6}`$) in 14 runs and at a lower one in 9 with `lmder_bc`, and in 15 and 15 runs with `lmdif_bc`; the changed runs are mostly on Brown almost-linear, Chebyquad, Brown and Dennis and Watson (MGH 16, 15, 14 and 11), ending in another basin or a few digits apart.

## 9. Convergence

The rules of [section 5](#5-the-stages-of-an-iteration) were chosen so that the convergence theory of trust-region methods with bounds applies to them. This section recalls what is known for MINPACK, states the hypotheses of that theory, the results of the companion proof, how they relate to the published theorems, and what is not covered. The arguments are in the proof.

### 9.1 What is known for MINPACK

[[Mor78]](#ref-mor78) (Theorem, p. 113) states, for $`f`$ continuously differentiable, that the iterates of an idealization of MINPACK's iteration satisfy $`\liminf_k \|(J_k D_k^{-1})^\top f_k\| = 0`$, and the full limit if $`J`$ is uniformly continuous; the proof is "presented elsewhere". The idealization needs $`2\|Dp\| \ge 1.8\Delta`$ after a good step with $`\lambda \gt 0`$, which shortened steps break: the bounded method needs a theory of its own.

### 9.2 The hypotheses of the theory

The trust-region methods with bounds of [section 2.4](#24-trust-regions-with-a-cauchy-point), analysed by [[CGT88a]](#ref-cgt88a), [[Mor88]](#ref-mor88), [[BMT90]](#ref-bmt90), [[CGST93]](#ref-cgst93) and [[CGT00]](#ref-cgt00) (chapter 12), require at every iteration:
- **(H1)** a step in the box with $`\|Ds\| \le c\,\Delta`$ for a fixed $`c`$: here $`c = \sqrt{1 + 1.1^2} \approx 1.49`$, from the scale-back and the repair;
- **(H2)** a model decrease at least a fixed fraction of that of a Cauchy step: the safeguard, with $`\kappa = 0.1`$, against a Cauchy point that the last try makes exist at every non-stationary point;
- **(H3)** the ratio test with the model decrease of the step taken: the exact predicted reduction;
- **(H4)** a radius update within fixed bounds, with $`\Delta^+ \ge \Delta`$ after very successful steps: the rules of [section 5.10](#510-the-trust-region-radii), except after a Gauss-Newton step or on `lmpar`'s short exits;
- **(H5)** bounded model Hessians and scaling: with `mode` 1, $`\|JD^{-1}\|^2 \le n`$ for the variables whose scale is updated, and the rescaling makes the method that of a bounded, but not monotone, scaling ([[CGST93]](#ref-cgst93) needs only a weaker condition on the model curvatures, AS.4, p. 181);
- **(H6)**, for identification only, a step that keeps the bounds active at the Cauchy point: the repair.

Under H1 to H5, every limit point is stationary ([[BMT90]](#ref-bmt90), Theorem 5.4; [[CGT00]](#ref-cgt00), p. 459), and the sequence converges to an isolated limit point under a rank condition ([[BMT90]](#ref-bmt90), Theorem 6.5). With H6 and more, the active bounds of a non-degenerate limit are identified after finitely many iterations ([[CGT88a]](#ref-cgt88a), Theorem 14; [[CGT00]](#ref-cgt00), Theorem 12.3.8; [[BMT90]](#ref-bmt90), Theorem 7.2).

### 9.3 What the proof gives

The companion document [Global convergence of the bounded solvers](box-constraints-proof.md) proves, for [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c), in `mode` 1 or 2, run without the stopping tests and in exact arithmetic:
- **Theorem.** If $`f`$ is continuously differentiable on an open set containing the box and the level set $`\{x : \phi(x) \le \phi(x_0)\}`$ in the box is bounded, the solver either stops at a stationary point, or the stationarity measure $`\|P(x_k - g_k) - x_k\|`$ tends to 0, so every limit point is stationary.
- **Corollary.** If, in addition, $`x^*`$ is an isolated limit point where $`J(x^*)w \ne 0`$ for every nonzero $`w`$ tangent to the box with $`g(x^*)^\top w = 0`$ (for example, $`J(x^*)`$ of full rank), the whole sequence converges to $`x^*`$.

### 9.4 Comparison with the published theorems

The proof is direct rather than a reduction to Theorem 5.4 of [[BMT90]](#ref-bmt90), for three reasons: that theorem needs its conditions (3.5)-(3.8) for the unscaled projected path, while the Cauchy path of the method, $`P(x_k - tD_k^{-2}g_k)`$, is scaled by a $`D_k`$ that changes with $`k`$; a backtracking search that starts at the trust-region boundary does not establish (3.6)-(3.7) at every iteration; and MINPACK's radius rule departs from that of [[BMT90]](#ref-bmt90) after a Gauss-Newton step and on `lmpar`'s short exits. [[CGT88a]](#ref-cgt88a) allow the scaled path, with any diagonal scaling bounded above and below (AS.3, p. 437; AS.5, p. 449), but only for their generalized Cauchy point; the radius rules of [[Mor88]](#ref-mor88), [[CGT88a]](#ref-cgt88a), [[CGST93]](#ref-cgst93) ((2.42)-(2.45), p. 171) and [[CGT00]](#ref-cgt00) are stricter than MINPACK's ($`\Delta^+ \le \Delta`$ in the middle band, a fixed fraction of $`\Delta`$ as a lower bound). The proof needs no assumption for these departures. The repair gives H6 exactly: it is (6.7) of [[BMT90]](#ref-bmt90), (155) of [[CGT88a]](#ref-cgt88a) and AA.5 of [[CGT00]](#ref-cgt00), with the backtracking point in place of theirs. The largest $`\|Ds\|/\Delta`$ of a repaired step measured was 1.093 ([appendix C.1](#c1-the-cauchy-search)), against the bound 1.49.

### 9.5 What is not covered

- **Identification of the active bounds.** No identification theorem has been checked for this method. [[CGT88a]](#ref-cgt88a) (Theorem 14) and [[CGT00]](#ref-cgt00) (Theorem 12.3.8) assume their own Cauchy point and radius rule and strict complementarity; [[BMT90]](#ref-bmt90) (Theorem 7.2) assumes that the iterates converge to a non-degenerate point and a model accuracy condition that the Gauss-Newton model meets only for zero or linear residuals, and its proof goes through an unscaled Cauchy point. $`\lim\chi(x_k) = 0`$ alone does not give identification ([[BM88]](#ref-bm88), Corollary 3.6), and degenerate limit points may not be identified.
- **[`lmdif_bc`](../src/lmdif.c).** Not covered. The theories with approximate gradients need the error of the model gradient $`\tilde g_k`$ to shrink with the radius at every iteration, $`\|\tilde g_k - g_k\| = O(\Delta_k)`$: (2.13) of [[CGST93]](#ref-cgst93) (p. 168), which may require a new gradient whenever $`\Delta`$ decreases (note 2, p. 171), and hypothesis H4 of the derivative-free theory of [[CKPRS13]](#ref-ckprs13) (p. 326; Theorem 3.5, p. 329). Forward differences have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so neither theory applies to `lmdif_bc`, nor to [`lmdif`](../src/lmdif.c).
- **Floating point:** the snapping tolerance, and a Cauchy search that fails by rounding.
- **Where the solver stops.** The `ftol` and `xtol` tests can stop far from stationarity, since they measure relative reductions and the radius, not the gradient ([section 11.6](#116-where-the-solver-stops)). The restart accepts a step with $`\rho \lt 10^{-4}`$, outside H3 and H4, but only when `xtol` > 0; each restart lowers the sum of squares, so the iterates stay in the level set and `maxfev` bounds the restarts.
- **Rates**, and whole-sequence convergence without an isolated limit point.

## 10. Evaluation

The theory of [section 9](#9-convergence) says nothing about where the solver stops in floating point, or at what cost. This section describes the tests that check the guarantees in every precision, then the test sets and the success criterion of the measurements, and the comparison with other solvers on two sets of problems that are hard because of the bounds.

### 10.1 The test program `tlmbcc`

[`examples/tlmbcc.c`](../examples/tlmbcc.c) is a self-checking test, run in every precision (`stlmbcc`, `tlmbcc`, `ldtlmbcc` and the C++ `half` build) by CTest and by the Makefile's `check` target. It prints one line per run, with its calls of the user's callback, $`\|f\|`$ and the stationarity measure, and fails if any check fails. It has four parts:
- **API tests.** With `NULL` and with infinite bounds, the six bounded functions give bit-identical `x`, `fvec`, `info`, `nfev` and `njev` to the unbounded ones; invalid input ($`\ell_j \gt u_j`$, NaN, $`x_0`$ outside the box, a `NULL` `wab` with a finite bound) gives `info` 0 without a call; [`lmdif_bc`](../src/lmdif.c) spends no evaluation on a variable with equal bounds, and its `nfev` counts every call; from a start next to four bounds, the first step of `lmder_bc` is clamped, not scaled.
- **The problems of [section 3.4](#34-the-test-problems)**, with [`lmder1_bc`](../src/lmder1.c), [`lmdif1_bc`](../src/lmdif1.c) and [`lmstr1_bc`](../src/lmstr1.c), and for some also the long forms with `mode` 2. A run passes if `info` is 1 to 4, $`x`$ is in the box and no call left it, $`x`$ is stationary to $`\varepsilon^{1/4}`$ (the `ftol` test stops nonzero-residual problems with a gradient of that order), $`x`$ matches the solution where it is known (to $`10\sqrt{\varepsilon}`$, or to $`\sqrt{\mathrm{tol}}`$ for nonzero residuals), and `lmstr1_bc` reaches the $`\|f\|`$ of `lmder1_bc`. The runs without a unique solution, or that end at a local minimizer (parts of problems 18 to 24), are checked on $`\|f\|`$ or for the guarantees only, each with its reason in `tlmbcc.c`. The analytic Jacobians are checked against central differences, and problems 18 to 24 against independent transcriptions in Python. Some runs gate particular rules: HATFLDB from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$ (the repair and $`\Delta_L`$), NONSCOMP with $`n = 25`$ and the Moré-Toraldo seed 5 ($`\Delta_L`$), HS25 with `mode` 1 (the rescaling and the `xtol` test), DECONVB (the fixing rule), and HATFLDB with the huge Jacobian from $`(0.5, 0, 0, 0)`$ (the restart).
- **The difference retry** of [section 5.1](#51-the-jacobian-of-lmdif_bc), on the linear function with $`x_1 \ge 0`$ and the helical valley with $`x_1 \le 0`$.
- **The MGH problems with a bound** on $`x_1`$, halfway between the start and the unbounded solution, in the spirit of [[CGT88b]](#ref-cgt88b): the guarantees in every precision, and stationarity to $`10^{-3}`$ in double precision, except where no minimizer exists in the box (Osborne 1) or where an `ftol` stop allows a large measure (the rank-1 linear function, checked on $`\|f\|`$).

The tolerances are relative to $`\varepsilon`$ or to `tol`, so they mean the same in every precision. In single precision, a few runs whose conditioning is near $`1/\varepsilon`$ or whose differences are rounding noise are checked for the guarantees only; in half precision (11 bits), parts 1 and 3 are checked in full and the other runs for the guarantees only. [`examples/tcppwrap.cpp`](../examples/tcppwrap.cpp) calls the six C++ wrappers with capturing lambdas, with inactive and equal bounds.

### 10.2 Test sets and success criterion

Measuring how often and at what cost the solvers succeed needs larger sets than `tlmbcc`, with drivers that are not in the repository:
- the **hard set**: the 14 runs of problems 12 to 17 (NONSCOMP with $`n = 10`$ and 25, GENROSEB with $`n = 5`$ and 10, HS25, propane from $`x_s`$ and $`10\,x_s`$, Kojima-Shindo from both starts, Moré-Toraldo seeds 1 to 5); with the three long forms in `mode` 1 and 2, 84 runs;
- the **second hard set**: 32 runs, from which problems 18 to 24 were taken, with the PALMER, heart dipole, EX14 and FJS variants of [appendix A.3](#a3-the-other-problems-of-the-second-hard-set); 192 runs;
- the **MGH probe**: the 27 MGH instances of `tlmbcc` (those of `ssq.data` but Chebyquad with $`n = 1`$) from $`x_0`$ and $`10\,x_0`$, with bounds halfway to the unbounded [`lmder1`](../src/lmder1.c) solution on the first, the first three or all of the variables that move; 774 runs.

Unless stated otherwise, the measurements are in double precision, on macOS arm64 with Apple clang 21 `-O3` and its default `-ffp-contract=on`, with `ftol` = `xtol` = $`\sqrt{\varepsilon}`$, `gtol` = 0, `factor` 100 and `maxfev` = $`100(n+1)`$ ($`200(n+1)`$ for `lmdif_bc`), and were run once. A run is **solved** if
- $`x`$ is in the box;
- $`\|f\| \le (1 + 10^{-6})\|f\|_{\text{best}} + 10^{-8}(1 + \|f(x_0)\|)`$, where $`\|f\|_{\text{best}}`$ is the best $`\|f\|`$ reached on that problem by any solver or rule of the measurement at hand (the absolute term is needed for zero residuals);
- the stationarity measure is at most $`10^{-3}`$;
- and, where the solution $`x^*`$ is unique, $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$ (on NONSCOMP with $`n = 25`$, $`\|f\|`$ cannot tell a stall in its curved valley from the solution).

The criterion is the same everywhere; only $`\|f\|_{\text{best}}`$ depends on the solvers or rules compared, so counts are comparable within a table, and may differ by a few runs between tables.

### 10.3 The hard set

The 14 runs in `mode` 1 were run with cmpfit 1.5 [[cmpfit]](#ref-cmpfit) (default configuration), levmar 2.6 [[levmar]](#ref-levmar) (`dlevmar_bc_der` and `_dif`, at most 1000 iterations), SciPy 1.18.1 `least_squares` [[SciPy]](#ref-scipy) (`trf` and `dogbox`, default tolerances), lmfit-py 1.3.4 [[lmfit-py]](#ref-lmfit-py) (`leastsq` with `min`/`max`, MINUIT's transformation over MINPACK's [`lmdif`](../src/lmdif.c)) and Ceres Solver 2.2.0 [[Ceres]](#ref-ceres) (Levenberg-Marquardt, `DENSE_QR`, at most 1000 iterations); the C library lmfit has no bounds. Every solver evaluates the same compiled C functions of [`tlmbcc.c`](../examples/tlmbcc.c) (Python through `ctypes`), and calls are counted in the callbacks, which also record any call outside the box. Costs count an analytic Jacobian as $`n`$ evaluations. "Solved" and "stationary" count runs of 14 (higher is better); "runs calling outside the box" counts runs, with the calls in parentheses (lower is better); the costs are in evaluations (lower is better), over the 6 runs that cminpack, cmpfit and both SciPy methods solve, and over all 14 for the solvers that solve them all ("—" otherwise). The other solvers were run once, alongside an earlier version of cminpack; the cminpack rows were measured later with the same drivers, platform and settings, and $`\|f\|_{\text{best}}`$ is over all of them.

| Solver | Solved (of 14, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 6 common runs (evaluations, lower is better) | Cost on the 14 runs (evaluations, lower is better) |
|---|---|---|---|---|---|
| [`lmder_bc`](../src/lmder.c) | **14** | 12 | 0 | **727** | **2277** |
| [`lmstr_bc`](../src/lmstr.c) | **14** | 12 | 0 | **727** | 2328 |
| cmpfit (analytic) | **14** | **13** | 0 | 1263 | 7827 |
| levmar `bc_der` | 7 | 9 | 0 | — | — |
| SciPy `trf` (analytic) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (analytic) | 9 | 7 | 0 | 1622 | — |
| Ceres (analytic) | 4 | 6 | 0 | — | — |
| [`lmdif_bc`](../src/lmdif.c) | **14** | 12 | 0 | **690** | **2312** |
| cmpfit (differences) | **14** | **13** | 0 | 1264 | 8001 |
| levmar `bc_dif` | 7 | 7 | 8 (21840 calls) | — | — |
| SciPy `trf` (`2-point`) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (`2-point`) | 10 | 8 | 0 | 1653 | — |
| lmfit-py (`leastsq`) | 6 | 6 | 0 | — | — |
| Ceres (forward differences) | 4 | 6 | 8 (3667 calls) | — | — |

cminpack and cmpfit solve all 14 runs, and no other solver does; with `mode` 2, cminpack also solves all 14. `lmder_bc` and `lmdif_bc` cost 29% of cmpfit's totals; cmpfit is more often stationary to $`10^{-6}`$ because its default `ftol` is tighter ($`10^{-10}`$). Only levmar's `bc_dif` and Ceres's differences call the function outside the box.

**Performance profiles** [[DM02]](#ref-dm02) show the costs run by run: $`\pi(r)`$ is the fraction of the 14 runs that a solver solves at a cost of at most $`r`$ times that of the cheapest successful solver of its group (dimensionless, higher is better).

| Analytic Jacobian, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | **0.57** | **0.93** | **0.93** | **1.00** | **1.00** |
| `lmstr_bc` | **0.57** | **0.93** | **0.93** | **1.00** | **1.00** |
| cmpfit | 0.00 | 0.43 | 0.71 | 0.86 | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | 0.07 | 0.21 | 0.57 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.43 | 0.50 | 0.64 | 0.64 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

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
    line [0.57, 0.93, 0.93, 1.00, 1.00]
    line [0.57, 0.93, 0.93, 1.00, 1.00]
    line [0.00, 0.43, 0.71, 0.86, 1.00]
    line [0.00, 0.00, 0.00, 0.07, 0.14]
    line [0.07, 0.21, 0.57, 0.71, 0.71]
    line [0.21, 0.43, 0.50, 0.64, 0.64]
    line [0.00, 0.07, 0.07, 0.14, 0.21]
```

Lines, from top to bottom at $`r = 16`$: orange `lmstr_bc`, which hides the identical blue line of `lmder_bc`, and dark grey cmpfit (all at 1.00), pink SciPy `trf`, green SciPy `dogbox`, violet Ceres, yellow levmar; $`\pi(r)`$ between the ticks is not measured.

| Finite differences, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` | **0.50** | **0.93** | **1.00** | **1.00** | **1.00** |
| cmpfit | 0.14 | 0.43 | 0.79 | 0.86 | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | 0.14 | 0.21 | 0.57 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.50 | 0.57 | 0.71 | 0.71 |
| lmfit-py | 0.00 | 0.14 | 0.21 | 0.21 | 0.29 |
| Ceres | 0.00 | 0.07 | 0.07 | 0.14 | 0.21 |

Every cminpack run is within a factor 2 of the cheapest solver, except propane from $`10\,x_s`$ (3.5 to 4.1 times SciPy `dogbox`). [Appendix B.1](#b1-the-hard-set) gives the runs.

### 10.4 The second hard set

The 32 runs were run with the solvers and settings of [section 10.3](#103-the-hard-set). Reference solutions were computed where they are not known by construction (random multistart with SciPy, refined by [`lmder_bc`](../src/lmder.c)), and the solution check applies only where the solution is unique. The cminpack rows were measured on `tlmbcc`'s problems 18 to 24 and on reconstructions of the other runs, which differ from the other solvers' instances of the FJS problems and of Mathiesen. The columns are those of [section 10.3](#103-the-hard-set), with runs of 32, and the cost over the 12 runs that cminpack, cmpfit and both SciPy methods solve with either Jacobian.

| Solver | Solved (of 32, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 12 common runs (evaluations, lower is better) |
|---|---|---|---|---|
| `lmder_bc` | **22** | 23 | 0 | **666** |
| [`lmstr_bc`](../src/lmstr.c) | **22** | 23 | 0 | **666** |
| `lmder_bc`, `mode` 2 | 20 | 23 | 0 | 990 |
| `lmstr_bc`, `mode` 2 | 20 | 23 | 0 | 990 |
| cmpfit (analytic) | 20 | **28** | 0 | 838 |
| levmar `bc_der` | 18 | 18 | 0 | — |
| SciPy `trf` (analytic) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (analytic) | 20 | 19 | 0 | 1038 |
| Ceres (analytic) | 17 | 16 | 0 | — |
| [`lmdif_bc`](../src/lmdif.c) | **21** | 23 | 0 | **666** |
| `lmdif_bc`, `mode` 2 | 20 | 23 | 0 | 1008 |
| cmpfit (differences) | 19 | **25** | 0 | 891 |
| levmar `bc_dif` | 16 | 17 | 11 (10543 calls) | — |
| SciPy `trf` (`2-point`) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (`2-point`) | 19 | 19 | 0 | 1061 |
| lmfit-py (`leastsq`) | 12 | 10 | 0 | — |
| Ceres (forward differences) | 17 | 16 | 15 (1292 calls) | — |

No solver solves 5 runs (the heart dipole sets 3 to 5, EX14_1_8 from both starts): every solver stops at a local minimizer on a bound or in another basin. On EX14_1_7 from the midpoint, all do but `lmder_bc` and `lmstr_bc` with `mode` 1, and this success is fragile: of 80 runs from random points within about 10% of the midpoint (40 per solver), they solve 4 in one draw and 12 in another, against 6 and 6 when every step that leaves the box is scaled. Against cmpfit, cminpack solves DECONVB, PALMER5B and LINVERSE, where cmpfit stops at its iteration limit or at $`\|f\| = 2.685`$, and cmpfit solves EX14_1_3 from the corner, where cminpack stops at the local minimizer of problem 23, and FJS_POWSING_B, where most solvers stop 2 to 20 times $`10^{-3}`$ from $`\bar x`$. [Appendix B.2](#b2-the-second-hard-set) gives the runs and the limits of these results: one platform and compiler, several runs sensitive to multiply-add contraction, computed reference solutions, and our adaptation of the FJS generator.

## 11. Limitations

This section describes the known limitations of the solvers, with their mechanisms where they are understood, and ends with the open questions.

### 11.1 MINPACK's stall at a constant radius

In the middle band, $`1/4 \lt \rho \lt 3/4`$ with $`\lambda \gt 0`$, MINPACK keeps $`\Delta`$ ([section 3.2](#32-minpacks-levenberg-marquardt-iteration)), and the iterates can creep at a constant radius until `maxfev`, with or without bounds. Two mechanisms were traced:
- **A radius pinned by curvature** (NONSCOMP with $`n = 25`$, a curved valley along a nearly null direction of $`J`$): the unbounded [`lmder1`](../src/lmder1.c), started in the valley, reaches `maxfev` with $`x_{25} - 1 = 0.091`$, since $`\Delta`$ already has the size that the curvature allows. The bounded solvers, whose $`\Delta_L`$ keeps the first steps in the box, do not enter the valley from the standard start.
- **A ratio independent of the radius** (Watson with $`n = 12`$, MGH 11, with a bound on $`x_1`$): with $`S = \sum_i f_i \nabla^2 f_i`$ and $`\lambda\|Ds\|^2 \ll \|Js\|^2`$, $`\rho \approx 1 - s^\top S s / \|Js\|^2`$ does not depend on the length of $`s`$, so $`\rho`$ stays in the band and $`\Delta`$ neither grows nor shrinks. [`lmder_bc`](../src/lmder.c) with `mode` 2 reaches `maxfev` at $`\|f\| = 0.594`$, where 0.5038 is reachable; with $`\Delta^+ = 2\|Ds\|`$ in the band, it converges in 758 evaluations instead of 16588:

| Watson $`n = 12`$, `lmder_bc`, `mode` 2: rule in the middle band | Steps in the band (of all steps) | $`\Delta`$ in the band (units of $`x`$, $`D = I`$) | $`\rho`$ in the band |
|---|---|---|---|
| MINPACK's, $`\Delta^+ = \Delta`$ | 1210 of 1308 | $`7.5 \cdot 10^{-3}`$, constant | median 0.38 |
| $`\Delta^+ = 2\lVert Ds\rVert `$ | not counted | doubles from 1.4 to 22 | 0.42 to 0.68 |

The table describes the paths (no better direction). MINPACK's rule is kept, since no measured alternative moves the NONSCOMP valley, and each changes MINPACK's results or costs `tlmbcc` more calls ([section 12.9](#129-the-middle-band)).

### 11.2 Blocked steps

When clamping would lose more than 3% of the model decrease of the LM step, the step is still scaled as a whole by $`\alpha`$ ([section 5.6](#56-shortening-and-snapping)). The clamping, the repair, $`\Delta_L`$ and the fixing rule make the resulting zigzag of tiny steps next to a bound rare, but do not remove it.

Clamping changes the path, and so the outcome of a few runs. From random starts around the standard ones, two problems with `mode` 2 are solved less often than with the scaled step alone: Kojima-Shindo ends more often at a local minimizer, and PALMER5B ([appendix A.3](#a3-the-other-problems-of-the-second-hard-set)) stops in some runs on the `xtol` test at $`\|f\| \approx 0.13`$, where 0.0988 is reachable. The second hard set as a whole gains runs, mostly on DECONVB with `mode` 2:

| Random starts (solved runs, higher is better) | Scaled step only | Adopted rule |
|---|---|---|
| Kojima-Shindo, `mode` 2, first draw (of 240) | 232 | 224 |
| Kojima-Shindo, `mode` 2, second draw (of 240) | 234 | 225 |
| PALMER5B, `mode` 2, first / second draw (of 120) | 80 / 80 | 71 / 71 |
| DECONVB, `mode` 2, first / second draw (of 120) | 38 / 27 | 64 / 64 |
| the hard set, first / second draw (of 3360) | 3302 / 3306 | 3295 / 3297 |
| the second hard set, first / second draw (of 7680) | 5353 / 5267 | 5366 / 5303 |

Each run of the sets of [section 10.2](#102-test-sets-and-success-criterion) is started from 40 points $`x_0 + 0.1\,u\max(|x_0|, 0.1)`$, componentwise, with $`u`$ uniform in $`(-1, 1)`$ ([`drand48`](https://pubs.opengroup.org/onlinepubs/9799919799/functions/drand48.html)), clipped to the box, with the three long forms in both modes.

### 11.3 Huge Jacobians on a face

A Jacobian that is very large near a face can slow a solver or stop it at a wrong point. On HATFLDB (problem 4) with the huge Jacobian, from the standard start with `mode` 2, the second step moves $`x_4`$ off its bound to a point $`a`$ about $`0.65\,\varepsilon`$ above it, where the column of $`x_4`$, of norm $`1/(2\sqrt a)`$, dwarfs $`\lambda`$: every LM step then moves $`x_4`$ to about $`a + 2r\sqrt a`$ whatever the radius ($`r \approx 0.3216`$ is the residual $`x_3 - \sqrt{x_4}`$ that the model predicts the step to cancel), and as $`\Delta`$ shrinks, $`\rho`$ tends to

```math
\rho_\infty \approx \frac{2\sqrt 2\, a^{1/4}}{\sqrt r} ,
```

which falls as $`\varepsilon^{1/4}`$: above the acceptance threshold $`10^{-4}`$ in double precision, below it with the long doubles, where the poor-step rule shrinks $`\Delta`$ to the `xtol` threshold and the restart of [section 5.11](#511-the-restart) accepts the last trial:

| HATFLDB, huge Jacobian, `mode` 2, from the third iteration | double | x87 long double | quad long double | double-double |
|---|---|---|---|---|
| $`x_4 = a`$ after the second step | $`1.4 \cdot 10^{-16}`$ | $`7.0 \cdot 10^{-20}`$ | $`1.2 \cdot 10^{-34}`$ | $`1.6 \cdot 10^{-32}`$ |
| norm of the column of $`x_4`$, $`1/(2\sqrt a)`$ | $`4.2 \cdot 10^{7}`$ | $`1.9 \cdot 10^{9}`$ | $`4.5 \cdot 10^{16}`$ | $`4.0 \cdot 10^{15}`$ |
| $`x_4`$ at the trial points, $`\approx 2r\sqrt a`$ | $`7.7 \cdot 10^{-9}`$ | $`1.7 \cdot 10^{-10}`$ | $`7.2 \cdot 10^{-18}`$ | $`8.1 \cdot 10^{-17}`$ |
| change in $`\sqrt{x_4}`$ (predicted: 0.32) | $`8.8 \cdot 10^{-5}`$ | $`1.3 \cdot 10^{-5}`$ | $`2.7 \cdot 10^{-9}`$ | $`9.0 \cdot 10^{-9}`$ |
| $`\rho_\infty`$ | $`5.5 \cdot 10^{-4}`$ | $`8.1 \cdot 10^{-5}`$ | $`1.7 \cdot 10^{-8}`$ | $`5.6 \cdot 10^{-8}`$ |

$`x_4`$ is in units of $`x`$, the change in $`\sqrt{x_4}`$ in units of $`f`$; double on arm64, x87 under Rosetta, quad on Linux aarch64, double-double on ppc64le; no better direction. No acceptance threshold or safeguarded step avoids this in every precision: a step that passes the safeguard moves $`x_4`$ by at least about 5% of the Cauchy increment, so $`\rho \le 2.3\,\rho_\infty`$. The residual $`x_3 - \sqrt{x_4}`$ is outside the theory's hypothesis of a continuously differentiable $`f`$ on an open set containing the box. From random starts, stops at a wrong point remain with the huge Jacobian, mostly with `mode` 1 (not analysed), and none with the moderate cap of `tlmbcc`:

| HATFLDB, 500 random starts: runs at a wrong point (of 500, lower is better) | single | double | x87 long double |
|---|---|---|---|
| huge Jacobian, `mode` 2, `lmder_bc` | 1 | 2 | 9 |
| huge Jacobian, `mode` 2, `lmstr_bc` | 1 | 2 | 9 |
| huge Jacobian, `mode` 1, `lmder_bc` | 5 | 34 | 26 |
| huge Jacobian, `mode` 1, `lmstr_bc` | 4 | 23 | 26 |
| moderate cap, either mode and solver | 0 | 0 | 0 |

Each $`x_{0,i}`$ is 0 with probability 1/4 and otherwise uniform in $`(0, 1)`$ (with $`x_{0,2}`$ cut to 0.8; [`drand48`](https://pubs.opengroup.org/onlinepubs/9799919799/functions/drand48.html) seeded with 42); long forms, $`D = I`$ in `mode` 2, tolerances $`\sqrt\varepsilon`$ ($`10^{-6}`$ in single precision), `maxfev` 500. A run is at a wrong point if `info` is not 1 to 4 or $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \gt 10^{-3}`$. The runs of `lmstr_bc` differ from those of `lmder_bc` since [`rwupdt`](../src/rwupdt.c) applies unpivoted Givens rotations to columns of norm about $`10^{15}`$. Hence the advice of [section 7](#7-edge-cases): cap the derivative moderately.

### 11.4 Precision-dependent stops

In single precision, the zero residual of DECONVB (problem 18) is at the rounding level of its residuals, and `lmdif1_bc` stops on `ftol` with $`\|f\| \gt 10^{-5}`$ from 28 of the 44 starts of [appendix C.4](#c4-the-fixing-rule), since its difference columns for variables a rounding error from a bound are noise; NONSCOMP with $`n = 25`$ and `lmder_bc` in `mode` 2 stops at $`1.3 \cdot 10^{-2}`$ from $`x^*`$. In half precision, a few MGH runs stop at stationarity measures that are rounding noise.

### 11.5 Rank deficiency next to a bound

On PALMER1 (problem 22), whose solutions form a curve that ends on a bound, the solvers reach the optimal $`\|f\|`$ but stop with a stationarity measure of $`8 \cdot 10^{-3}`$ to 0.6, as every Levenberg-Marquardt solver of [section 10.4](#104-the-second-hard-set) but levmar does.

### 11.6 Where the solver stops

`info` 1 to 4 reports convergence, but MINPACK's tests do not prove stationarity, and the relative `ftol` test can stop just short of a solution at a nonzero residual. On MGH 2 (linear, of rank 1) with $`m = 50`$ and a bound on $`x_1`$, `lmdif1_bc` in double precision stops with a stationarity measure of 0.14, although $`\|f\|^2`$ is above its minimum by a relative $`2 \cdot 10^{-9}`$ only: near the minimum, the measure decreases as the square root of that excess. On MGH 7 in single precision, an `ftol` stop likewise leaves a measure of about $`10^{-2}`$.

Conversely, a run can fail to stop at an exact solution. In quad long double (Linux aarch64), `lmder1_bc` reaches the zero residual of Kojima-Shindo from $`x = 2`$, but returns `info` 5: every step is shortened, so $`\Delta`$ does not shrink ([section 5.10](#510-the-trust-region-radii)) and the `xtol` test never holds, while $`\|f\|`$ keeps decreasing toward the underflow threshold until `maxfev`.

### 11.7 Open questions

- **Huge Jacobians on a face:** the stops at a wrong point that remain, mostly with `mode` 1 ([section 11.3](#113-huge-jacobians-on-a-face)).
- **Blocked steps:** a treatment of the steps still scaled as a whole by $`\alpha`$, where clamping loses too much of the model decrease ([section 11.2](#112-blocked-steps)).
- **Basin-dependent runs:** on the heart dipole sets 3 to 5 and EX14_1_8 every solver stops at a local minimizer, and on EX14_1_3 from the corner cminpack does where cmpfit and SciPy find the root.
- **The generalized Cauchy point** of [[CGT88a]](#ref-cgt88a) instead of backtracking, which would let identification rest on its Theorem 14, and **a proof of identification** for this Cauchy point and radius rule, for example through [[BMT90]](#ref-bmt90), Theorem 7.2.
- **The cost on easier problems:** no comparison with other solvers has been run on them with the method as it is.

## 12. Alternatives considered

Each rule of [section 5](#5-the-stages-of-an-iteration) was chosen against alternatives that were implemented and measured with the criterion of [section 10.2](#102-test-sets-and-success-criterion). Most measurements were made while other rules were still different, and all but those of the clamping ([section 12.6](#126-shortening-and-snapping)) with every step that leaves the box scaled as a whole; each table says against which method, and its counts compare only within it, and `tlmbcc` itself grew between measurements, so its calls compare only within a table. The MGH probe counts use the $`\|f\|_{\text{best}}`$ of their own comparison:

| Comparison (section) | Baseline method | $`\lVert f\rVert _{\text{best}}`$ over | MGH probe solved, baseline (of 774, higher is better) |
|---|---|---|---|
| the fixing rule ([12.7](#127-the-fixing-rule)) | the method with zeroing instead of the fixing rule | the variants of the fixing rule | 684 |
| the Cauchy point ([12.3](#123-the-cauchy-point)) | the same | the two Cauchy points | 665 |
| the middle band ([12.9](#129-the-middle-band)) | the same | every rule, mode and solver of the comparison, also unbounded | 582 |
| the clamping ([12.6](#126-shortening-and-snapping)) | the method with the fixing rule and the scaled step only | the variants of the clamping | 651, at 410441 evaluations |
| the same method | — | the variants of the fixing rule | 713, at 410441 evaluations |

Further measurements are in [appendix C](#appendix-c-evidence-for-the-adopted-rules).

### 12.1 The approach

Qualitative comparison of five options (no numerical columns):

| Option | Library change | Solution on a bound | Unbounded results unchanged | Convergence theory |
|---|---|---|---|---|
| A. Change of variables, packaged as a helper ([section 2.1](#21-changes-of-variables)) | none | approached, never reached | yes | MINPACK's, but in $`v`$ |
| B. cmpfit's method as is ([section 2.2](#22-minpack-with-clipped-steps-cmpfit)) | in [`lmdif`](../src/lmdif.c)/[`lmder`](../src/lmder.c) | exact | yes | none, and a wrong predicted reduction |
| **B′. cmpfit's method, fixed and safeguarded (chosen)** | the same places, plus the safeguard | exact | yes | yes |
| C. [[KYF04]](#ref-kyf04), reimplemented ([section 2.3](#23-projected-levenberg-marquardt-steps-and-line-searches)) | new line-search code | exact | yes | for equations; the fast local rate only with a zero residual |
| D. Trust-region reflective, as SciPy's `trf` [[BCL99]](#ref-bcl99) ([section 2.5](#25-interior-and-reflective-methods)) | a new solver | exact | n/a | yes |

B′ keeps MINPACK's iteration and its results with inactive bounds, reaches solutions on a bound exactly, and has a convergence theory, for a modest amount of code.

### 12.2 The safeguard's repair

A candidate can leave a bound active at the Cauchy point only through a variable on a bound with $`g_j = 0`$, or a variable that the Cauchy path reaches and the candidate does not. The **reject rule** replaces by $`s_C`$ any candidate that leaves a bound active at the Cauchy point. Five treatments, costs in evaluations (lower is better), measured with zeroing instead of the fixing rule (the reject row also with a single radius):

| Rule | Keeps H6 | Moré-Toraldo seed 5, `lmder_bc`, `mode` 1 | Moré-Toraldo seed 3 | Kojima-Shindo from $`x = 2`$, `lmstr_bc`, `mode` 1 | Hard set, `mode` 1, `lmder_bc` / `lmdif_bc` / `lmstr_bc` |
|---|---|---|---|---|---|
| reject, with a single radius | yes | 5550 (139 of 179 steps replaced by Cauchy steps) | not measured | not measured | not measured |
| **repair (adopted)** | yes | 2822 (21 of 91 steps replaced) | 311 | 109 (13 iterations) | 5668 / 5726 / 5593 |
| repair only if the unrepaired step passes | yes | 1706 | 404 | not measured | not measured |
| the condition only for the bounds with $`g_j \ne 0`$ | no | no effect: all 111 rejections on seed 5 were bounds that the Cauchy path reaches; `tlmbcc` failed 4 checks on seed 5 | not measured | not measured | not measured |
| no active-bound condition | no | not measured | not measured | 667 (75 iterations) | 5621 / 6570 / 6182 |

Rejecting replaced most LM steps on seed 5 by Cauchy steps with a tenth of their decrease; dropping the condition costs about the same but gives up H6, the hypothesis of the identification theorems, and changes the active set until iteration 73 on Kojima-Shindo.

### 12.3 The Cauchy point

Measured with zeroing instead of the fixing rule; the search from the model minimizer $`\min(t_0, t^*)`$ on an earlier method, on the inactive-bounds probe of [section 8](#8-cost):

| Cauchy point | MGH probe solved (of 774, higher is better) | Hard set, `mode` 1, cost relative to backtracking (lower is better) | Other effects |
|---|---|---|---|
| **backtracking from $`t_0`$ (adopted)** | 665 | 1 | — |
| generalized Cauchy point | 705 | 1.08 to 1.38 | a regression on Meyer (MGH 10) with `mode` 2, not understood; about 80 lines for the breakpoint search |
| backtracking from $`\min(t_0, t^*)`$ | not measured | not measured | 21% more function evaluations with inactive bounds, 3 more failures (Watson $`n = 12`$, Osborne 1, `maxfev`), and 40% more when measured again on another probe |

The generalized Cauchy point of [[CGT88a]](#ref-cgt88a) solves more probe runs but costs more on the hard set and has an unexplained regression; it stays an open question ([section 11.7](#117-open-questions)).

### 12.4 The scaling and the `xtol` test

Each rule of [sections 5.3](#53-the-scaling) and [5.12](#512-the-stopping-tests) was added against a run that failed without it (HATFLDB with its derivative capped at $`x = c`$; HS25 from its flat start):

| Rule, on the run that required it | Without the rule | With the rule |
|---|---|---|
| $`d_j`$ not updated on a bound: HATFLDB from the standard start, `lmder1_bc`, cap $`c = \varepsilon^2`$ | wrong point (`info` 1) | solved |
| $`d_j = 1`$ at the start for a variable on a bound: HATFLDB from $`x_3 = 0`$, `lmder1_bc`, caps $`\varepsilon`$, $`10^{-30}`$, $`\varepsilon^2`$ | wrong point (`info` 1 or 2) | solved |
| the rescaling of the radii and the `xtol` test without the provisional scales: HS25, `mode` 1, `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc` | wrong point (`info` 2) at $`\lVert f\rVert  = 3.52`$, stationarity 0.43 | 80 / 80 / 80 |
| the rescaling alone, or the `xtol` change alone, on the same runs | — | not enough |

The scale $`\min(1, \|Je_j\|)`$ for a variable that starts on a bound loses HS25 with `lmdif_bc`; an `xtol` test over the free variables gives the same results but changes the meaning of `xtol` for more variables; and the column norm as the scale of a variable that leaves its bound changes few runs ([appendix C.2](#c2-the-scaling)) but needs $`n`$ flags that `wab` has no room for.

### 12.5 The second radius

Rules for $`\Delta`$ and $`\Delta_L`$ ([section 5.10](#510-the-trust-region-radii)); the adopted rule without the halving was measured with the fixing rule, the others with zeroing:

| Rule | Measured on | Outcome |
|---|---|---|
| a single radius, with the reject rule of [section 12.2](#122-the-safeguards-repair) | `tlmbcc`: HATFLDB from $`x_2 = 0`$, NONSCOMP $`n = 25`$, seed 5 | zigzag next to a bound (HATFLDB, seed 5) and a stall in NONSCOMP's curved valley: `maxfev` far from the solution ([appendix C.3](#c3-the-rules-that-a-single-radius-and-the-reject-rule-lacked)) |
| **the adopted rules** | the same | solved |
| $`\Delta_L^+ = 2\lVert Ds\rVert `$ after a good shortened step, without the floor $`\Delta_L/2`$ | `tlmbcc` | fails on HATFLDB with the huge Jacobian from $`x_3 = 0`$ |
| $`\Delta_L^+ = \max(2\lVert Ds\rVert , \Delta_L)`$ after a good shortened step, without the halving | hard set, `mode` 2 | about 70000 evaluations for `lmder_bc` and for `lmstr_bc`, against 3500 (lower is better): the zigzag comes back |
| $`\Delta_L^+ = \min(\Delta, 2\Delta_L)`$ in the middle band | NONSCOMP $`n = 25`$, `mode` 2 | a step with $`\rho = -82`$, after which both radii collapse and the iterates stall at $`\Delta = \Delta_L = 3.7 \cdot 10^{-5}`$ until `maxfev` |
| $`\Delta^+ = 2\lVert Ds\rVert `$ when $`\Delta_L`$ binds, instead of keeping $`\Delta`$ | hard set | about 15% cheaper, but the radius can then shrink after a very successful step, a new departure from H4 |
| $`\Delta^+ = \max(\Delta, 2\lVert Ds\rVert )`$ after every good step, not only shortened ones | the helical valley with inactive bounds, `lmdif_bc`, three starts | 187, 212 and 190 evaluations, against 35, 56 and 39 with the adopted rule ([`lmdif`](../src/lmdif.c): 35, 65 and 67; lower is better): the radius never shrinks after Gauss-Newton steps, so the `xtol` test cannot end the iteration |

### 12.6 Shortening and snapping

The snapping tolerance $`\varepsilon\max(|\ell_j|, |x_j|)`$ is 0 for a variable leaving a bound at 0. Two tolerances that snap such a variable back, S1 $`= \varepsilon\max(|\ell_j|, |x_j|, 1)`$ and S2 $`= \varepsilon\max(|\ell_j|, |x_j|, \|Dx\|/d_j)`$, put $`x_4`$ of HATFLDB with the huge Jacobian ([section 11.3](#113-huge-jacobians-on-a-face)) back on its bound, where it stays, so those runs stop at a wrong point. `tlmbcc`, with zeroing instead of the fixing rule (lower is better):

| Snapping tolerance | Failed checks, double | Failed checks, single | Failed checks, x87 long double | `tlmbcc` calls, double | single | x87 long double |
|---|---|---|---|---|---|---|
| $`\varepsilon\max(\lvert\ell_j\rvert, \lvert x_j\rvert)`$ (adopted) | 0 | 0 | 0 (2 runs exempted) | 69902 | 47822 | 85223 |
| S1 | 32 | 32 | 24 | 68393 | 47607 | 84278 |
| S2 | 34 | 33 | 25 | 88578 | 45464 | 84252 |

**Clamping or scaling.** Before the fixing rule, projecting $`x + p`$ onto the box, or putting the blocking variables on their bound, did not cure the slow progress on DECONVB ([appendix C.4](#c4-the-fixing-rule)). With the fixing rule, the rules below choose between the clamped step $`p^\Omega`$ and the scaled step $`\alpha p`$ of [section 5.6](#56-shortening-and-snapping). They are measured on the sets of [section 10.2](#102-test-sets-and-success-criterion), on the Moré-Toraldo problems with seeds 1 to 100 (600 runs, all solved by every rule), and on DECONVB from 100 starts with its variables $`s_i`$ multiplied by $`1 + 0.1u`$, $`u`$ uniform in $`(-1, 1)`$ (600 runs). Each cell gives the solved runs (higher is better) and the evaluations (lower is better):

| Rule | `tlmbcc` failed checks, double (lower is better) | Hard set (of 84) | Second hard set (of 192) | MGH probe (of 774) | Moré-Toraldo, 100 seeds (evaluations) | DECONVB, 100 starts (of 600) |
|---|---|---|---|---|---|---|
| scale only | 0 | 84, 20509 | 141, 79735 | 651, 410441 | 287350 | 488, 2546832 |
| clamp only | 9 | 81, 170364 | 135, 71075 | 644, 440925 | 176680 | 294, 3832618 |
| clamp; halve $`p`$, up to 3 times, if the safeguard fails | 3 | 83, 16727 | 138, 70520 | 631, 447738 | 120012 | 411, 2320268 |
| clamp; scale if the safeguard fails | 3 | 82, 14249 | 138, 67281 | 650, 457682 | 117439 | 493, 1924263 |
| clamp if $`\alpha \lt 0.5`$, otherwise scale | 0 | 84, 13470 | 140, 66506 | 657, 404271 | 136132 | 486, 2180340 |
| clamp if $`\alpha \lt 0.1`$, otherwise scale | 0 | 84, 14642 | 140, 68509 | 657, 406374 | 197264 | 488, 2420606 |
| clamp if it keeps $`\theta_c = 0.93`$ of the decrease | 0 | 84, 15222 | 143, 70497 | 650, 410727 | 145618 | 483, 2212123 |
| $`\theta_c = 0.95`$ | 0 | 84, 15317 | 144, 78449 | 650, 411176 | 149989 | 485, 2283479 |
| **$`\theta_c = 0.97`$ (adopted)** | 0 | 84, 12777 | 143, 81637 | 651, 410752 | 158080 | 485, 2256387 |
| $`\theta_c = 0.99`$ | 0 | 84, 16008 | 141, 78291 | 651, 412319 | 186135 | 486, 2161423 |

The rules that clamp first fail `tlmbcc` on MGH 7 with a bound on $`x_1`$. Six rules lose runs of the hard sets that scaling solves:
- clamping only: NONSCOMP with $`n = 25`$ and the heart dipole set 3, both with `mode` 2 (3 runs each), FJS_POWSING_B with `lmdif_bc` and PALMER5B with `mode` 2 (2 runs each);
- the two other rules that clamp first: Kojima-Shindo with `mode` 2 (1 or 2 runs), and the same FJS_POWSING_B and PALMER5B runs;
- the rules on $`\alpha`$ and $`\theta_c = 0.93`$: the PALMER5B runs only.

With $`\theta_c \ge 0.95`$, no such run is lost. On DECONVB from the 100 starts, most runs that fail (72 of 115 with the adopted rule, 64 of 112 with scaling only) end at another stationary point, at $`\|f\| \approx 3.9 \cdot 10^{-7}`$; the others stop between $`1.2 \cdot 10^{-7}`$ and $`3 \cdot 10^{-6}`$.

The gain of the adopted rule comes mostly from the Moré-Toraldo problems, where many bounds are active. On the other problems, the total changes little on average, and can change either way:

| Evaluations (lower is better) | Scale only | Adopted rule |
|---|---|---|
| hard set, the 30 Moré-Toraldo runs | 14135 | 6354 |
| hard set, the 54 other runs | 6374 | 6423 |
| second hard set (192 runs) | 79735 | 81637 |
| second hard set, random starts, first draw (7680 runs) | 4674307 | 3991849 |
| the same, without multiply-add contraction | 5399703 | 4140235 |
| second hard set, random starts, second draw (7680 runs) | 5065714 | 4331500 |
| the same, without multiply-add contraction | 4777977 | 5579042 |

The value of $`\theta_c`$ was chosen on the sets of the first table. On the other random draws (Moré-Toraldo seeds 101 to 200, 100 other DECONVB starts, and the starts of [section 11.2](#112-blocked-steps)), with and without multiply-add contraction, the adopted rule takes fewer evaluations than scaling only, except in the last row, where it takes 17% more. On the second hard set from its standard starts, no rule changes the total by more than 17%.

### 12.7 The fixing rule

With zeroing, as in cmpfit, most DECONVB runs stopped on `ftol` far from the solution ([appendix C.4](#c4-the-fixing-rule)). Variants fix only the variable that limits $`\alpha`$ ("blocking"), both it and the outward-moving ones ("both", optionally only below a blocking $`\alpha`$), or recompute only when the zeroed step fails the safeguard ("lazy"); DECONVB from 44 starts a rounding error apart:

| Rule | DECONVB solved, `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc`, contraction on (of 44, higher is better) | `tlmbcc` failed checks, double / single / x87 long double (lower is better) | `tlmbcc` calls, same order (lower is better) | Hard set: solved (of 84, higher is better), evaluations (lower is better) | MGH probe: solved (of 774, higher is better), evaluations (lower is better) |
|---|---|---|---|---|---|
| zeroing | 11 / 2 / 14 | 0 / 0 / 0 | 69902 / 47822 / 85223 | 84, 37608 | 684, 408038 |
| **the fixing rule (adopted)** | **44 / 44 / 44** | 0 / 2 / 0 (0 / 0 / 0 with the gate of [section 10.1](#101-the-test-program-tlmbcc)) | 57659 / 37853 / 60712 | 84, 20509 | 713, 410441 |
| the blocking variable only | 33 / 28 / 21 | 3 / 0 / 2 | 76322 / 32692 / 90419 | 83, 11594 | 695, 331502 |
| both | **44 / 44 / 44** | 0 / 0 / 0 | 49347 / 31619 / 51783 | 82, 9258 | 702, 331360 |
| both, blocking $`\alpha \lt 0.5`$ / $`0.1`$ / $`10^{-3}`$ | **44 / 44 / 44** each | 0 / not run / not run; 0 / 2 / not run; 0 / not run / not run | 52279 / 53953 / 54999 (double) | 84, 13079 / 16990 / 19456 | 708 / 711 / 714, 5.6% / 3.0% / 4.1% more than the adopted rule |
| lazy | 41 / 24 / 36 | 0 / 0 / 0 | 90446 / 42627 / 175859 | 84, 25502 | 714, 404232 |

"Both" is cheapest but changes the basin of 606 of the 774 MGH runs (43 lost, 61 gained) and loses Kojima-Shindo and LINVERSE runs; the lazy rule solves fewer DECONVB runs at a higher cost. The adopted rule loses no hard run.

### 12.8 The restart

Against the x87 stop on HATFLDB with the huge Jacobian ([section 11.3](#113-huge-jacobians-on-a-face)): A1 to A3 are Coleman-Li scalings as in SciPy's `trf` ([`CL_scaling_vector`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L467-L508)), in both steps (A1, A2: distance to the bound $`-g`$ points to, or to the nearest finite bound) or in the LM step only (A3); B freezes a variable within $`4\varepsilon\max(1, |\ell_j|)`$ of a bound; C takes the Cauchy step after two rejected trials; D lowers the acceptance threshold to $`10^{-5}`$; R0, R1 and R-once are restarts that keep the small radii, reset them to the previous ones, or restart at most once. Measured with the fixing rule; random starts are those of [section 11.3](#113-huge-jacobians-on-a-face), `mode` 2, `lmder_bc` / `lmstr_bc`; every count is lower-is-better:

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

Only the restart fails no check in any precision and leaves the fewest random starts at a wrong point in both precisions; it changes no MGH probe run and no solved count on the hard sets ([appendix C.5](#c5-the-restart)).

### 12.9 The middle band

Rules that change $`\Delta^+`$ for $`1/4 \lt \rho \lt 3/4`$, $`\lambda \gt 0`$, against MINPACK's stall of [section 11.1](#111-minpacks-stall-at-a-constant-radius), applied to every run ("global") or only with a finite bound: A, $`\Delta^+ = 2\|Ds\|`$ if $`\rho \ge 1/2`$ and $`\|Ds\| \ge 0.9\Delta`$; B, the same for every $`\rho`$ in the band; C, B after 3 such steps in a row; D, Nielsen's factor [[Nie99]](#ref-nie99) as in Ceres ([`levenberg_marquardt_strategy.cc` L158-165](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/levenberg_marquardt_strategy.cc#L158-L165)); E, the quadratic-interpolation rule of TRON ([[LM99]](#ref-lm99), (2.3)) capped at $`2\Delta`$; F, E never below $`\Delta`$. Measured with zeroing, on the MGH probe and an unbounded probe (the 27 MGH problems from $`x_0`$ and $`10\,x_0`$ with [`lmder`](../src/lmder.c), [`lmdif`](../src/lmdif.c) and [`lmstr`](../src/lmstr.c) in both modes, 324 runs); every rule solves the 84 hard runs:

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

No rule moves the NONSCOMP valley (every one still reaches `maxfev`, as does geodesic acceleration [[TS12]](#ref-ts12) as in [[GSL]](#ref-gsl)), and the gains are mostly on Watson. Global rules change MINPACK's results and reference outputs (and would need the f2c versions changed); bounded-only rules cost `tlmbcc` 2% to 4% more calls. SciPy, [[GSL]](#ref-gsl) and [[CGT00]](#ref-cgt00) (Algorithm 6.1.5) do not grow the radius in the band either. MINPACK's rule is kept.

### 12.10 The difference retry

Retrying a difference column only when it is exactly zero cured the linear function with $`x_1 \ge 0`$, but not with $`x_1 \ge \pm 2.98 \cdot 10^{-8}`$, where the column is 1 or 2 ulps of noise; comparing each change with its own residual then failed on the helical valley with $`x_1 \le 0`$, which comparing with the largest residual fixes ([section 5.1](#51-the-jacobian-of-lmdif_bc)).

### 12.11 Non-finite Jacobians on a bound

Freezing a variable whose column is infinite on its bound, when the slope points out of the box, was prototyped on four problems with a $`\sqrt{x}`$ singularity on a face (84 runs, the three long forms, both modes). Runs solved (higher is better):

| Jacobian on the face | `lmder_bc` and `lmstr_bc`, of 56, stopping (adopted) | `lmder_bc` and `lmstr_bc`, of 56, freezing | `lmdif_bc`, of 28, either rule |
|---|---|---|---|
| exact (infinite or NaN on the face) | 0 | 24 | 28 |
| capped at the derivative at $`\sqrt\varepsilon`$ or at $`\varepsilon^2`$ | 56 | 56 (nothing to freeze) | 28 |

Freezing solves the 24 runs whose slope points out of the box, but would need `lmstr_bc` to compute $`g_j`$ from the rows, would report a Jacobian bug as convergence with a zero variance, and is outside the theorem's hypothesis of a continuously differentiable $`f`$; a capped derivative solves every run. The solver stops instead (`info` 0, [section 7](#7-edge-cases)).

### 12.12 The interface

- **Names** `lmder_bc`, `lmdif_bc`, `lmstr_bc` and the short forms; `lmstr_bc` is included, since freezing carries over to its triangular factor ([section 5.13](#513-lmstr_bc)).
- **Arguments:** the bounds right after `x`, `wab` at the end of the long forms, the rest as in the unbounded functions, so calls convert mechanically.
- **A start outside the box is an error** (`info` 0), as in SciPy ([L901-902](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L901-L902)); clamping would hide bugs in the caller.
- **Equal bounds** are allowed, unlike in SciPy.
- **No bounds for [`hybrd`](../src/hybrd.c) and [`hybrj`](../src/hybrj.c):** a root may not exist in the box, and `lmder_bc` can be used on the equations.
- **No f2c versions:** FORTRAN MINPACK has no bounded routines to convert, a deliberate exception to cminpack's rule of keeping both implementations.
- **cmpfit's predicted-reduction error** was reported upstream ([section 2.2](#22-minpack-with-clipped-steps-cmpfit)).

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
- <a id="ref-bmt90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §11](#11-limitations)
- <a id="ref-cgst93"></a>**[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009 [↩ §2](#2-previous-work) [↩ §9](#9-convergence)
- <a id="ref-cgt00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. Chapter 12: first-order convergence p. 459, keeping the Cauchy step's active constraints p. 461, identification Theorem 12.3.8 and Corollary 12.3.9. https://doi.org/10.1137/1.9780898719857 [↩ §2](#2-previous-work) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §12](#12-alternatives-considered)
- <a id="ref-cgt88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029 [↩ §2](#2-previous-work) [↩ §3](#3-problem-notation-and-minpacks-iteration) [↩ §5](#5-the-stages-of-an-iteration) [↩ §9](#9-convergence) [↩ §11](#11-limitations) [↩ §12](#12-alternatives-considered)
- <a id="ref-ckprs13"></a>**[CKPRS13]** P. D. Conejo, E. W. Karas, L. G. Pedroso, A. A. Ribeiro, M. Sachine, "Global convergence of trust-region algorithms for convex constrained minimization without derivatives", Appl. Math. Comput. 220, 324-330, 2013. https://doi.org/10.1016/j.amc.2013.06.041 [↩ §9](#9-convergence)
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
| 6 | **Equilibrium combustion** ([[FP99]](#ref-fp99) problem 14.1.2; `lmdemo.c` lines 672 and 1096; [[KYF04]](#ref-kyf04), Table 1): the reduced formulation of the combustion of propane of MINPACK-2 ([[ACMX92]](#ref-acmx92) section 2.8, [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f), after Meintjes and Morgan), except that `lmdemo.c` has `3*R10*x2^2` in $`f_2`$ where MINPACK-2 has `2*R10*x2^2` (a typo, by comparison with problem 15); the test keeps `3*R10` to stay comparable with levmar | 5, 5 | $`10^{-4} \le x \le 100`$ | every $`x_i`$ on its lower bound | $`(0.0034, 31.3265, 0.0684, 0.8595, 0.0370)`$, zero residual |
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

Notes on the problems (what each one stresses is in [section 3.4](#34-the-test-problems)):
- **4, HATFLDB.** The analytic Jacobian uses the derivative at $`\sqrt{\varepsilon}`$ below $`\sqrt{\varepsilon}`$; the lower bound 0, levmar's, puts the singularity of $`d\sqrt{x}/dx`$ on the face, where CUTEst's $`10^{-7}`$ keeps it finite.
- **6, combustion.** [[KYF04]](#ref-kyf04) report 10 iterations and 11 evaluations.
- **12, NONSCOMP.** Half of the bounds are active with a zero gradient, approached from inside, where the Newton step overshoots them [[Les91]](#ref-les91); $`\mathrm{cond}(J) \approx 2^{n-1}`$.
- **13, GENROSEB.** The solution was computed: the solvers give its active set in every precision, and the first-order condition on $`x_2`$ reduces to $`200t^3 + 61t - 26 = 0`$, whose only real root was computed with 50-digit Newton iterations.
- **14, HS25.** The flat start gives the columns of $`x_2`$ and $`x_3`$ norms of about $`10^{-9}`$; the SIF file truncates the exponent $`2/3`$ to 0.66666666666, and the test uses $`2/3`$, which gives the zero residual.
- **15, propane.** The solution was computed with the three solvers from both starts and checked by Newton's method in 50-digit arithmetic, which moves it by $`3 \cdot 10^{-15}`$.
- **16, Kojima-Shindo.** The problem has a second, non-degenerate solution, $`x = (1, 0, 3, 0)`$; the solvers reach the degenerate one.
- **17, Moré-Toraldo.** The generator ([[dSTVB18]](#ref-dstvb18) section 5.1) draws $`x^*`$, $`H = G\Lambda G^\top`$ ($`G`$ three Householder reflections, $`\Lambda = \mathrm{diag}(10^{\text{ncond}(i-1)/(n-1)})`$), a set of active variables with degenerate or small gradient components, and the bounds that make $`x^*`$ stationary; here $`f(x) = J(x - x^*) + \Lambda^{-1/2}G^\top g^*`$ with $`J = \Lambda^{1/2}G^\top`$, a nonzero residual. The random numbers come from the generator of Park and Miller [[PM88]](#ref-pm88), so the problems are the same everywhere. Seeds: (1) 13 of 16 active bounds degenerate; (2), (3) gradient components down to $`1.3 \cdot 10^{-3}`$ and $`1.9 \cdot 10^{-6}`$; (4) `ncond` = 4; (5) `ncond` = 6, 28 of 30 bounds active.
- **20, heart dipole.** Set 1's solution was computed with [`lmder1_bc`](../src/lmder1.c) and refined in 60-digit arithmetic. For set 3, both zero-residual points lie outside the box, contrary to [[ACMX92]](#ref-acmx92), so the solution has a nonzero residual with $`x_8 = -20`$ active.
- **22, PALMER1.** $`f`$ depends on $`B`$, $`C`$ and $`D`$ only through $`BD`$ and $`CD`$, so $`J`$ has rank 3.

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
- **The CUTEst search.** Of the 76 SIF problems [[SIF]](#ref-sif) classified `SB..` (sum of squares, bounds only), six are in [`tlmbcc`](../examples/tlmbcc.c), and of the other 70 only DECONVB, PALMER1, LINVERSE and TRIGON1B (dropped: solved in 3 evaluations) have a bound active at the solution; the others are interior, easy, multimodal global-optimization boxes, other PALMER problems, or were not checked (large data files).
- **PALMER1A** ($`n = 6`$, $`m = 35`$), **PALMER1B** (4, 35), **PALMER5B** (9, 12) and **PALMER7A** (6, 13): $`B, C \ge 10^{-5}`$, from 1, interior solutions, kept for context. 5B is ill-conditioned, and 7A has a flat valley ($`B \approx 4.6 \cdot 10^4`$). The SIF solution values of PALMER5B, 6A, 7A, 8A and 5E to 8E are copies of those of 4A or 4E, so they are wrong.
- **HHD_2, 4 and 5**: HHD_2 has two roots in the box, so no solution check; HHD_4 and HHD_5 have zero-residual interior solutions. From `XS`, every solver stops on HHD_3 to HHD_5 at local minimizers with $`x_1 = 0`$ ($`\|f\| = 0.10`$ to 0.15).
- **EX14_1_4, 6, 7, 8 and 9** (MINLPLib, from [[FP99]](#ref-fp99), chapter 14), turned into square systems as EX14_1_3, with the bounds of the `.gms` files. EX14_1_6 from the midpoint and EX14_1_7 from the corner were dropped: gradient components there are exactly 0 and stay 0. The `.p1.sol` points of 14_1_6, 14_1_7 and 14_1_8 are not zero-residual points; `.p2`, `.p3` and `.p2` are. 14_1_4 has two interior roots, 14_1_6 (INTBIS) 16, and 14_1_9 (Smith) three, so no solution check, and on its bound $`J`$ has a factor of about $`3 \cdot 10^{-33}`$; 14_1_7 (circuit design) has one root, and from the midpoint every solver stops at $`\|f\| = 0.249`$ with $`x_6 = 10`$ and $`x_7 = 0`$; 14_1_8 (CSTRs) has one root and two interior local minimizers, which every solver reaches.
- **FJS_ROSEN_A and _B, FJS_HELIX_A and FJS_POWSING_A** (a vertex, with a singular $`J`$): the rule of [appendix A.2](#a2-the-fjs-problems) on Rosenbrock, the helical valley and Powell singular. A first design, with bounds $`x_2 \ge 1`$, had a spurious local minimizer, so its bounds were changed.
- **Not added:** MCPLIB's `josephy`, `billups` and `degen` (close to Kojima-Shindo, a local minimizer at the start, easy); SciPy's, Ceres's, GSL's and NIST's test sets have no bounds; the sets of [[KP07]](#ref-kp07) and STRSCNE were not read (paywalls).

## Appendix B. Per-run comparison results

This appendix gives the runs behind the summaries of [sections 10.3](#103-the-hard-set) and [10.4](#104-the-second-hard-set), with the settings and the success criterion given there. The other solvers were run once, alongside an earlier version of cminpack; the cminpack rows were measured later with the same drivers, platform and settings, and $`\|f\|_{\text{best}}`$ is over all of them.

### B.1 The hard set

cminpack, cost in evaluations (lower is better); every run is solved.

| Run | `mode` 1: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) | `mode` 2: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) |
|---|---|---|
| NONSCOMP n=10 | 133 / 144 / 133 | 89 / 89 / 89 |
| NONSCOMP n=25 | 262 / 287 / 287 | 339 / 236 / 339 |
| GENROSEB n=5 | 49 / 49 / 49 | 49 / 49 / 49 |
| GENROSEB n=10 | 122 / 122 / 122 | 100 / 100 / 100 |
| HS25 | 80 / 80 / 80 | 83 / 83 / 83 |
| propane x_s | 61 / 61 / 61 | 61 / 61 / 61 |
| propane 10x_s | 245 / 208 / 245 | 157 / 146 / 157 |
| Kojima-Shindo x=2 | 100 / 112 / 82 | 119 / 121 / 101 |
| Kojima-Shindo x=(1,0,0,1) | 73 / 66 / 55 | 73 / 66 / 55 |
| M-T seed 1 | 94 / 94 / 94 | 125 / 125 / 125 |
| M-T seed 2 | 187 / 187 / 187 | 156 / 156 / 156 |
| M-T seed 3 | 156 / 156 / 156 | 156 / 156 / 156 |
| M-T seed 4 | 218 / 218 / 280 | 280 / 280 / 280 |
| M-T seed 5 | 497 / 528 / 497 | 218 / 218 / 218 |
| **total** | 2277 / 2312 / 2328 | 2005 / 1886 / 1969 |

The other solvers, per run. Each cell: solved (**yes**/no), cost (evaluations, lower is better), and "**k out**" for k calls outside the box (lower is better).

Analytic Jacobians:

| Run | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres |
|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1055 | **yes** 1079 | no 7030 | **yes** 110 | **yes** 6011 |
| NONSCOMP n=25 | **yes** 446 | no 26994 | no 632 | **yes** 1482 | no 331 |
| GENROSEB n=5 | **yes** 86 | **yes** 13850 | **yes** 72 | **yes** 66 | no 584 |
| GENROSEB n=10 | **yes** 244 | **yes** 17235 | **yes** 121 | **yes** 165 | no 1021 |
| HS25 | **yes** 169 | no 5001 | **yes** 86 | no 4 | **yes** 110 |
| propane x_s | **yes** 62 | **yes** 253 | **yes** 228 | **yes** 60 | **yes** 356 |
| propane 10x_s | **yes** 62 | no 391148 | **yes** 180 | **yes** 60 | **yes** 559 |
| Kojima-Shindo x=2 | **yes** 83 | no 26764 | no 189 | **yes** 90 | no 1245 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 65 | no 25588 | no 144 | no 28 | no 1228 |
| M-T seed 1 | **yes** 249 | **yes** 18600 | **yes** 558 | **yes** 248 | no 3005 |
| M-T seed 2 | **yes** 1520 | **yes** 14629 | **yes** 496 | no 93000 | no 3071 |
| M-T seed 3 | **yes** 560 | **yes** 15566 | **yes** 558 | **yes** 1023 | no 2832 |
| M-T seed 4 | **yes** 1024 | no 35054 | **yes** 930 | no 248 | no 3956 |
| M-T seed 5 | **yes** 2202 | no 32399 | **yes** 1736 | no 279 | no 4627 |

Finite differences:

| Run | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres |
|---|---|---|---|---|---|---|
| NONSCOMP n=10 | **yes** 1055 | **yes** 1189 | no 7030 | **yes** 110 | **yes** 22003 | **yes** 6501 |
| NONSCOMP n=25 | **yes** 314 | no 27994 | no 632 | **yes** 1482 | no 886 | no 344 |
| GENROSEB n=5 | **yes** 86 | **yes** 3076, **47 out** | **yes** 72 | **yes** 66 | no 51 | no 693, **257 out** |
| GENROSEB n=10 | **yes** 244 | **yes** 2591, **34 out** | **yes** 121 | **yes** 165 | no 65 | no 1120, **217 out** |
| HS25 | **yes** 219 | no 6001, **1000 out** | **yes** 70 | no 4 | no 22 | **yes** 139, **18 out** |
| propane x_s | **yes** 62 | **yes** 274 | **yes** 228 | **yes** 60 | **yes** 64 | **yes** 387 |
| propane 10x_s | **yes** 62 | no 1592 | **yes** 180 | **yes** 60 | **yes** 100 | **yes** 595 |
| Kojima-Shindo x=2 | **yes** 83 | no 27770 | no 189 | **yes** 90 | **yes** 2735 | no 1403 |
| Kojima-Shindo x=(1,0,0,1) | **yes** 65 | no 26588 | no 144 | **yes** 72 | **yes** 193 | no 1374 |
| M-T seed 1 | **yes** 250 | **yes** 20027, **2531 out** | **yes** 558 | **yes** 279 | no 36597 | no 3104, **361 out** |
| M-T seed 2 | **yes** 1552 | **yes** 12898, **1746 out** | **yes** 496 | no 93000 | no 35 | no 3172, **518 out** |
| M-T seed 3 | **yes** 560 | **yes** 17212, **1623 out** | **yes** 558 | **yes** 1023 | no 13325 | no 2925, **138 out** |
| M-T seed 4 | **yes** 1339 | no 35854, **8246 out** | **yes** 930 | no 248 | no 2132 | no 4086, **1005 out** |
| M-T seed 5 | **yes** 2110 | no 33399, **6613 out** | **yes** 1364 | no 279 | **yes** 5617 | no 4779, **1153 out** |

### B.2 The second hard set

cminpack, on the problems of `tlmbcc` for problems 18 to 24 and on reconstructions of the other runs ([section 10.4](#104-the-second-hard-set)); cost in evaluations (lower is better), struck out when the run is not solved.

| Run | `lmder_bc` | `lmstr_bc` | `lmdif_bc` | `lmder_bc` mode 2 | `lmstr_bc` mode 2 | `lmdif_bc` mode 2 |
|---|---|---|---|---|---|---|
| DECONVB | 2813 | 1665 | 273 | 3225 | 1978 | 219 |
| PALMER1 | ~~90~~ | ~~90~~ | ~~90~~ | ~~161~~ | ~~159~~ | ~~172~~ |
| PALMER1A | 103 | 103 | 103 | 334 | 334 | 348 |
| PALMER1B | 70 | 70 | 70 | 121 | 121 | 121 |
| PALMER5B | 4708 | 4708 | ~~2003~~ | 3089 | 3089 | ~~2004~~ |
| PALMER7A | ~~3952~~ | ~~3952~~ | ~~1401~~ | ~~3958~~ | ~~3958~~ | ~~1402~~ |
| LINVERSE | 270 | 270 | 358 | 265 | 265 | 355 |
| HHD_1 | 150 | 150 | 150 | ~~535~~ | ~~535~~ | ~~535~~ |
| HHD_2 | 37 | 37 | 37 | 37 | 37 | 37 |
| HHD_3 | ~~784~~ | ~~784~~ | ~~784~~ | ~~894~~ | ~~894~~ | ~~894~~ |
| HHD_4 | ~~960~~ | ~~960~~ | ~~960~~ | ~~891~~ | ~~891~~ | ~~891~~ |
| HHD_5 | ~~659~~ | ~~659~~ | ~~659~~ | ~~875~~ | ~~875~~ | ~~875~~ |
| EX14_1_3_MID | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ | ~~10~~ |
| EX14_1_3_LO | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ | ~~21~~ |
| EX14_1_4_MID | 19 | 19 | 19 | 26 | 26 | 26 |
| EX14_1_4_LO | 19 | 19 | 19 | 16 | 16 | 16 |
| EX14_1_6_LO | 64 | 64 | 64 | 64 | 64 | 64 |
| EX14_1_7_MID | 635 | 635 | ~~441~~ | ~~1429~~ | ~~1429~~ | ~~1448~~ |
| EX14_1_8_MID | ~~51~~ | ~~51~~ | ~~51~~ | ~~63~~ | ~~63~~ | ~~63~~ |
| EX14_1_8_LO | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ | ~~43~~ |
| EX14_1_9_MID | 21 | 21 | 21 | 21 | 21 | 21 |
| EX14_1_9_LO | 14 | 14 | 12 | 11 | 11 | 11 |
| FJS_ROSEN_A | 43 | 43 | 43 | 49 | 49 | 49 |
| FJS_ROSEN_B | 54 | 54 | 54 | 62 | 62 | 62 |
| FJS_HELIX_A | 20 | 21 | 20 | 16 | 17 | 16 |
| FJS_POWSING_A | 25 | 25 | 25 | 25 | 25 | 25 |
| FJS_POWSING_B | ~~56~~ | ~~56~~ | 57 | ~~56~~ | ~~56~~ | 57 |
| FJS_BROWNBS_A | 43 | 43 | 43 | 43 | 43 | 47 |
| FJS_BROWNBS_B | 43 | 43 | 43 | 42 | 42 | 46 |
| FJS_EXTROS_A | 168 | 168 | 168 | 192 | 192 | 192 |
| MATHIESEN_1 | 43 | 50 | 43 | 43 | 43 | 54 |
| MATHIESEN_3 | 94 | 101 | 98 | 108 | 101 | 104 |

The other solvers, per run, on their own drivers, whose FJS and Mathiesen instances differ from the reconstructions above. Each cell: solved (**yes**/no), cost (evaluations, lower is better), and "**k out**" for k calls outside the box (lower is better).

Analytic Jacobians:

| Run | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres |
|---|---|---|---|---|---|
| DECONVB | no 10425 | no 57190 | no 1196 | no 104 | no 5871 |
| PALMER1 | no 126 | **yes** 59946 | no 85 | no 160 | no 136 |
| PALMER1A | **yes** 115 | **yes** 2727 | **yes** 127 | **yes** 251 | no 636 |
| PALMER1B | **yes** 78 | **yes** 1645 | **yes** 65 | **yes** 60 | **yes** 137 |
| PALMER5B | no 2025 | no 12954 | **yes** 1675 | **yes** 397 | no 25957 |
| PALMER7A | no 1458 | no 7689 | no 3312 | **yes** 490 | no 13102 |
| LINVERSE | no 283 | **yes** 22549 | no 2892 | no 13217 | no 1413 |
| HHD_1 | **yes** 158 | no 11787 | no 856 | no 487 | no 1504 |
| HHD_2 | **yes** 47 | **yes** 37 | **yes** 54 | **yes** 45 | **yes** 85 |
| HHD_3 | no 781 | no 74817 | no 1107 | no 791 | no 1502 |
| HHD_4 | no 971 | no 51774 | no 2005 | no 472 | no 1380 |
| HHD_5 | no 668 | no 38600 | no 1038 | no 367 | no 1317 |
| EX14_1_3_MID | no 13 | no 4056 | **yes** 208 | **yes** 22 | **yes** 156 |
| EX14_1_3_LO | **yes** 109 | **yes** 1432 | **yes** 160 | **yes** 108 | **yes** 248 |
| EX14_1_4_MID | **yes** 23 | **yes** 16 | **yes** 21 | **yes** 18 | **yes** 30 |
| EX14_1_4_LO | **yes** 20 | **yes** 13 | **yes** 24 | **yes** 18 | **yes** 22 |
| EX14_1_6_LO | **yes** 65 | **yes** 55 | **yes** 90 | **yes** 90 | **yes** 102 |
| EX14_1_7_MID | no 377 | no 48308 | no 437 | no 243 | no 1406 |
| EX14_1_8_MID | no 66 | no 6059 | no 77 | no 55 | no 80 |
| EX14_1_8_LO | no 43 | no 1148 | no 147 | no 50 | no 928 |
| EX14_1_9_MID | **yes** 22 | **yes** 39 | **yes** 22 | **yes** 20 | **yes** 28 |
| EX14_1_9_LO | **yes** 12 | **yes** 21 | **yes** 12 | no 10 | **yes** 13 |
| FJS_ROSEN_A | **yes** 44 | **yes** 162 | **yes** 80 | **yes** 55 | **yes** 81 |
| FJS_ROSEN_B | **yes** 54 | **yes** 76 | **yes** 81 | **yes** 68 | **yes** 89 |
| FJS_HELIX_A | **yes** 21 | **yes** 36 | **yes** 88 | **yes** 20 | **yes** 24 |
| FJS_POWSING_A | **yes** 31 | **yes** 15 | **yes** 90 | **yes** 55 | **yes** 22 |
| FJS_POWSING_B | **yes** 78 | no 10901 | no 90 | no 50 | no 72 |
| FJS_BROWNBS_A | **yes** 46 | no 4001 | **yes** 105 | **yes** 111 | **yes** 17 |
| FJS_BROWNBS_B | **yes** 46 | no 4001 | no 108 | **yes** 117 | **yes** 20 |
| FJS_EXTROS_A | **yes** 293 | **yes** 15365 | **yes** 401 | **yes** 247 | no 591 |
| MATHIESEN_1 | **yes** 44 | **yes** 36 | no 126 | **yes** 42 | **yes** 78 |
| MATHIESEN_3 | **yes** 87 | **yes** 84 | no 126 | **yes** 85 | **yes** 116 |

Finite differences:

| Run | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres |
|---|---|---|---|---|---|---|
| DECONVB | **yes** 1410 | no 58190, **1000 out** | no 1196 | no 104 | no 104003 | no 5985, **37 out** |
| PALMER1 | no 165 | no 4824 | no 81 | no 1976 | no 197 | no 167 |
| PALMER1A | **yes** 108 | **yes** 2152 | **yes** 127 | **yes** 251 | **yes** 669 | no 736 |
| PALMER1B | **yes** 78 | **yes** 1938 | **yes** 65 | **yes** 60 | **yes** 90 | **yes** 169 |
| PALMER5B | no 2023 | no 13693 | **yes** 1675 | **yes** 407 | no 194 | no 28650 |
| PALMER7A | no 1458 | no 8689 | no 3306 | no 790 | no 88 | no 3191 |
| LINVERSE | no 816 | no 23524 | no 2892 | no 18935 | no 33 | no 1486 |
| HHD_1 | **yes** 158 | no 12788, **1000 out** | no 856 | no 488 | no 21 | no 1683, **165 out** |
| HHD_2 | **yes** 47 | **yes** 41 | **yes** 54 | **yes** 45 | **yes** 40 | **yes** 95 |
| HHD_3 | no 781 | no 77036, **44 out** | no 1107 | no 791 | no 1528 | no 1679, **176 out** |
| HHD_4 | no 961 | no 50116, **339 out** | no 2016 | no 473 | no 3752 | no 1543, **159 out** |
| HHD_5 | no 668 | no 49468, **255 out** | no 1038 | no 367 | no 774 | no 1473, **150 out** |
| EX14_1_3_MID | no 14 | no 4997 | **yes** 208 | **yes** 22 | **yes** 70 | **yes** 219 |
| EX14_1_3_LO | **yes** 109 | **yes** 1483 | **yes** 160 | **yes** 108 | **yes** 111 | **yes** 355 |
| EX14_1_4_MID | **yes** 23 | **yes** 25 | **yes** 21 | **yes** 18 | **yes** 25 | **yes** 42 |
| EX14_1_4_LO | **yes** 20 | **yes** 17 | **yes** 24 | **yes** 18 | no 61 | **yes** 31 |
| EX14_1_6_LO | **yes** 65 | **yes** 61, **2 out** | **yes** 90 | **yes** 90 | **yes** 131 | **yes** 114, **4 out** |
| EX14_1_7_MID | no 367 | no 49271 | no 437 | no 243 | no 981 | no 1556, **456 out** |
| EX14_1_8_MID | no 66 | no 1398 | no 77 | no 55 | no 87 | no 113 |
| EX14_1_8_LO | no 40 | no 1804 | no 151 | no 50 | no 136 | no 959, **20 out** |
| EX14_1_9_MID | **yes** 22 | **yes** 58 | **yes** 22 | **yes** 20 | **yes** 28 | **yes** 47 |
| EX14_1_9_LO | **yes** 12 | **yes** 31 | **yes** 12 | no 10 | **yes** 43 | **yes** 22 |
| FJS_ROSEN_A | **yes** 44 | **yes** 190, **3 out** | **yes** 80 | **yes** 55 | no 18 | **yes** 117, **14 out** |
| FJS_ROSEN_B | **yes** 54 | **yes** 92, **3 out** | **yes** 81 | **yes** 68 | no 16 | **yes** 122, **5 out** |
| FJS_HELIX_A | no 14 | **yes** 44, **12 out** | **yes** 88 | **yes** 20 | **yes** 119 | **yes** 31, **13 out** |
| FJS_POWSING_A | **yes** 31 | **yes** 18, **1 out** | **yes** 90 | **yes** 55 | no 1896 | **yes** 27, **2 out** |
| FJS_POWSING_B | no 57 | no 11967 | no 90 | no 50 | no 66 | no 88 |
| FJS_BROWNBS_A | **yes** 106 | no 5001 | **yes** 105 | **yes** 123 | no 61 | **yes** 24, **2 out** |
| FJS_BROWNBS_B | **yes** 49 | no 5001 | no 108 | **yes** 125 | no 64 | **yes** 28, **3 out** |
| FJS_EXTROS_A | **yes** 293 | **yes** 16315, **7884 out** | **yes** 401 | **yes** 258 | no 23 | no 648, **86 out** |
| MATHIESEN_1 | **yes** 44 | **yes** 41 | no 126 | **yes** 42 | **yes** 151 | **yes** 90 |
| MATHIESEN_3 | **yes** 87 | **yes** 95 | no 126 | **yes** 86 | **yes** 137 | **yes** 134 |

**Not verified:** the results are from one platform and compiler, and several runs change with multiply-add contraction (DECONVB: [appendix C.4](#c4-the-fixing-rule)); most reference solutions are computed, not published; the EX14 starts are ours, and the handbook's were not checked; the FJS problems are our adaptation, not the TOMS 774 generator; costs count an analytic Jacobian as $`n`$ evaluations even when $`f`$ comes with it (cmpfit with `side` = 3, Ceres), and Ceres's extra Jacobian evaluations were not traced.

## Appendix C. Evidence for the adopted rules

This appendix gives the measurements behind some decisions of [section 12](#12-alternatives-considered) that its tables summarize. Unless stated otherwise, they are in double precision with Apple clang on arm64, with the settings of [section 10.2](#102-test-sets-and-success-criterion). They were made before the clamping of [section 5.6](#56-shortening-and-snapping) was added, so "the adopted method" is here the method with every step that leaves the box scaled as a whole.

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

**Mechanisms.** *Slow progress:* a variable close to, but not on, a bound makes the LM step scale by a tiny $`\alpha`$; zeroing its outward component at the next iteration can leave a step that fails the safeguard, and the Cauchy step moves it off the bound again (on HATFLDB from $`x_2 = 0`$, $`\alpha \approx 3 \cdot 10^{-5}`$ while the radius, about 640, never bound; on seed 5 with `lmder1_bc`, 139 of 178 steps were Cauchy steps). *False stop at the start:* from $`x_3 = x_4 = 0`$ with the cap $`\varepsilon^2`$, the reject rule replaced an LM step with 160 times the Cauchy decrease, the Cauchy step needed 52 to 55 halvings under a column of norm $`10^{15}`$ with $`d_3 = 1`$, and the poor-step rule made $`\Delta`$ of order $`10^{-15}`$. *Stall:* on NONSCOMP with $`n = 25`$, steps cut by the bound $`x_{25} \ge 1`$ and replaced by Cauchy steps led the iterates into the valley of [section 11.1](#111-minpacks-stall-at-a-constant-radius). *Flat start:* on HS25, a full Gauss-Newton step set $`\Delta = 3.7 \cdot 10^{-8}`$ while $`\|Dx\| = 100`$ came from the provisional scale of $`x_1`$, and the `xtol` test stopped the solver; the rescaling and the `xtol` change are each not enough alone, and cmpfit with cminpack's tolerances makes the same stop.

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

V1 never stops in the regime, at 3 times the calls, and loses converged runs that end with shortened steps; V2 brings back the zigzag next to a bound and fails HATFLDB with the huge Jacobian; V5 and V6 solve fewer `lmstr1_bc` runs; V7 removes the noisy columns but not the regime. The hard set and the MGH probe were not run, since no rule was kept.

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
