# Bound-constrained least squares in cminpack

**TL;DR.** cminpack's [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c) add bounds $`\ell \le x \le u`$ to MINPACK's Levenberg-Marquardt solvers: every step stays in the box and is safeguarded against a projected-gradient (Cauchy) step, which gives a proof of global convergence. Without finite bounds they are bit-identical to MINPACK; they solve all 14 runs of a hard bounded test set, at about 43% of cmpfit's cost, and 21 of the 32 runs of a second one, against cmpfit's 20.

**Abstract.** MINPACK's least-squares solvers have no bounds on the variables. The usual workaround, a change of variables such as $`x = c + w\tanh((v - c)/w)`$, never reaches a solution on a bound, which is when bounds matter. cminpack adds `lmder_bc`, `lmdif_bc` and `lmstr_bc` and their short forms, in every precision and in the C++ header. They keep MINPACK's Levenberg-Marquardt trust-region iteration and change it only when some bound is finite. A variable on a bound that the gradient pushes outward is frozen. When the Levenberg-Marquardt step still moves a variable on a bound outward, that variable is fixed on its bound and the step of the others is recomputed. The step is then shortened to stay in the box and snapped onto the bounds, as in cmpfit, but with an exact predicted reduction. A safeguard compares the step with a projected-gradient (Cauchy) step found by backtracking, repairs it to keep the bounds that the Cauchy point makes active, and replaces it by the Cauchy step unless it reduces the model by at least a tenth as much. A second, smaller radius follows the Levenberg-Marquardt steps that fit in the box. With `mode` 1, the scaling of a variable does not grow while it is on a bound. When the `xtol` test would stop the solver after rejected steps, although the last one decreased the sum of squares, that step is accepted and the radii restart. `lmdif_bc` takes its differences inside the box. Without finite bounds, the results are bit-identical to MINPACK's.

These rules meet the hypotheses of the convergence theory of trust-region methods with bounds: a companion document proves that, in exact arithmetic, for continuously differentiable residuals with a bounded level set, `lmder_bc` and `lmstr_bc` either stop at a stationary point or drive the stationarity measure to 0, and that the whole sequence converges to an isolated limit point where the Jacobian has no null direction tangent to the box. The identification of the active bounds, and `lmdif_bc`, are not covered.

The test program [`tlmbcc`](../examples/tlmbcc.c) runs 24 bound-constrained problems and the MGH problems with a bound, in every precision, and checks that no call leaves the box and that the result is stationary and, where known, the solution. On 14 runs of six problems that are hard because of the bounds, the three solvers solve all 14, as cmpfit does, at about 43% of its cost, and more than SciPy, levmar, Ceres and lmfit-py, though SciPy's `dogbox` is cheaper on several easier problems. On a second set of 32 such runs, `lmder_bc` and `lmstr_bc` solve 21 and cmpfit 20 (`lmdif_bc` 20 and cmpfit 19 with differences), and the zero-residual DECONVB is solved from all 44 starts tried, a rounding error apart; on 6 runs, every solver stops at a local minimizer or another stationary point. The remaining limitations include MINPACK's own stall at a constant radius, `ftol` stops just short of a solution, and rank deficiency next to a bound. The document ends with the decisions and open questions; appendices give the fixed limitations, the measurements behind the rules, the ideas dropped and the comparison details.

## Contents

1. [Introduction](#1-introduction)
2. [Background and notation](#2-background-and-notation)
3. [How other libraries handle bounds](#3-how-other-libraries-handle-bounds)
4. [Options considered](#4-options-considered)
5. [The method](#5-the-method)
6. [Convergence](#6-convergence)
7. [Current limitations](#7-current-limitations)
8. [C API](#8-c-api)
9. [C++ API](#9-c-api)
10. [Where the code is](#10-where-the-code-is)
11. [Tests](#11-tests)
12. [Comparison with other solvers](#12-comparison-with-other-solvers)
13. [Decisions](#13-decisions)
14. [Open questions and future work](#14-open-questions-and-future-work)
15. [References](#15-references)
- Appendices: [A. The fixed limitations](#appendix-a-the-fixed-limitations) · [B. Measurements behind the method](#appendix-b-measurements-behind-the-method) · [C. Tried and dropped](#appendix-c-tried-and-dropped) · [D. Comparison details](#appendix-d-comparison-details)

## 1. Introduction

A least-squares fit adjusts $`n`$ parameters $`x`$ so that $`m`$ residuals $`f(x)`$ are small. The parameters often have physical limits: a concentration is nonnegative, a fraction lies in $`[0, 1]`$, a model is undefined outside some range. The problem is then to minimize $`\tfrac12\|f(x)\|^2`$ subject to $`\ell \le x \le u`$, a box. MINPACK's solvers [`lmdif`](../src/lmdif.c), [`lmder`](../src/lmder.c) and [`lmstr`](../src/lmstr.c) [[Mor78]](#ref-mor78) have no bounds.

Before the bounded solvers, cminpack documented a change of variables ([`docs/index.html`](https://devernay.github.io/cminpack), "Simulating box constraints", and [`examples/tlmderc.c`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/examples/tlmderc.c#L85-L92) compiled with `BOX_CONSTRAINTS`), a hint from the documentation of the lmfit library [[lmfit]](#ref-lmfit). The solver works on an unbounded $`v`$, and the model is evaluated at

```math
x = c + w \tanh\!\left(\frac{v - c}{w}\right), \qquad c = \frac{\ell + u}{2}, \quad w = \frac{u - \ell}{2},
```

or $`x = e^{v}`$ for $`x > 0`$, with the Jacobian and the covariance corrected by $`dx/dv`$. This needs no library change, but $`\tanh`$ reaches $`\pm 1`$ only at infinity: a solution on a bound is never reached, since $`v`$ drifts outward while the Jacobian column vanishes, and the solver stops near the bound (on `xtol` or `maxfev`) rather than on it. The stopping tests measure $`v`$, not $`x`$; the problem becomes more nonlinear even when no bound is active; a start on a bound is impossible; and every user must write the transform and the covariance correction.

cminpack now has bounded versions of the three solvers, [`lmdif_bc`](../src/lmdif.c), [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) ("bound-constrained"), with short forms [`lmdif1_bc`](../src/lmdif1.c), [`lmder1_bc`](../src/lmder1.c) and [`lmstr1_bc`](../src/lmstr1.c), in every precision and in the C++ header. They take the arguments of the unbounded functions plus the bounds, and keep MINPACK's iteration, changing it only when some bound is finite: steps stay in the box and land exactly on the bounds, as in cmpfit [[Mar09]](#ref-mar09), a C port of MINPACK with bounds; the predicted reduction is computed for the step actually taken; and each step is safeguarded against a projected-gradient step, the standard device of bound-constrained trust-region methods [[CGT88a]](#ref-cgt88a) [[BMT90]](#ref-bmt90). Without finite bounds, their results are bit-identical to those of the unbounded functions.

The method was built in two stages, and the measurements quote both. The **first version** already froze variables on a bound, shortened the steps and snapped them onto the bounds, computed the predicted reduction of the step taken and safeguarded each step against a projected-gradient step, but it had a single trust-region radius, and its safeguard rejected outright any step that moved off a bound active at the projected-gradient point. The **current version**, described in [section 5](#5-the-method), repairs such steps instead, gives the Levenberg-Marquardt step a second, smaller radius, rescales the radii and the `xtol` stopping test with the scaling, adds two safeguards that the proof needs, and, when the Levenberg-Marquardt step moves a variable on a bound outward, fixes that variable and recomputes the step of the others instead of only zeroing that component (the **fixing rule**); these changes fix five limitations of the first version ([appendix A](#appendix-a-the-fixed-limitations)). Each version went through intermediate states while it was developed, and the measurements made on one say so: an **early first version**, the current version before the two safeguards were added, or the current version **before the fixing rule**. Unless a version is named, the text describes the current one.

The safeguard is what gives the method a convergence theory: a companion document, [box-constraints-proof.md](box-constraints-proof.md), proves global convergence of `lmder_bc` and `lmstr_bc` in exact arithmetic, for continuously differentiable residuals with a bounded level set. In practice, the self-checking test [`tlmbcc`](../examples/tlmbcc.c) passes in every precision, and on six problems chosen because the bounds make them hard, the bounded solvers solve every run, as cmpfit does, at a lower cost, and more runs than SciPy, levmar, Ceres or lmfit-py; on a second set of such problems, they solve at least as many runs as cmpfit.

Citations such as [[KYF04]](#ref-kyf04) link to the [references](#15-references), and links to external code point to exact lines at a fixed commit; those to cminpack's own code point to release 1.3.16.

**Who should read what.** Users need [section 8](#8-c-api) or [section 9](#9-c-api) (the API) and [section 7](#7-current-limitations) (the limitations); [section 5](#5-the-method) describes the method, [section 6](#6-convergence) its convergence, [sections 10 and 11](#10-where-the-code-is) the code and the tests, and [section 12](#12-comparison-with-other-solvers) the comparison with other solvers. The appendices hold the history and the measurements, for maintainers.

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

[`lmder`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmder.c) (and [`lmdif`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c), which approximates $`J`$ by forward differences) is a trust-region method [[Mor78]](#ref-mor78). At the current point $`x`$, the linear model of the residuals gives the quadratic model of $`\phi`$ (written $`q`$, as in [[CGT88a]](#ref-cgt88a), since $`m`$ is the number of residuals)

```math
q(s) = \tfrac12 \|f + J s\|^2 .
```

It looks for a step $`s`$ in the trust region $`\|D s\| \le \Delta`$, where $`\Delta`$ is the radius (`delta`) and $`D = \mathrm{diag}(d_1, \dots, d_n)`$ the scaling (`diag`): with `mode` 1, $`d_j`$ is the largest norm of column $`j`$ of $`J`$ seen so far, and with `mode` 2 it is the user's ([`src/lmdif.c` L286-294](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L286-L294), [L365](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L365); the links of this section point to [`lmdif.c`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c) as in release 1.3.16, before [`lmcore`](../src/lmder.c), with the same code).

The step is the Levenberg-Marquardt (LM) step: for a parameter $`\lambda \ge 0`$ (`par`), computed by [`lmpar`](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmpar.c) so that $`\|Dp\| \approx \Delta`$, it solves

```math
(J^\top J + \lambda D^\top D)\, p = -J^\top f .
```

`lmpar` ([`src/lmpar.c` L277-288](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmpar.c#L277-L288)) returns on the first of these **exits**:
1. the Gauss-Newton exit: $`\lambda = 0`$, before any iteration, if the Gauss-Newton step has $`\|Dp\| \le 1.1\Delta`$;
2. the normal exit: $`\bigl|\|Dp\| - \Delta\bigr| \le 0.1\Delta`$;
3. its lower bound on $`\lambda`$ is zero and $`\|Dp\| - \Delta`$ is negative and has not increased: then $`\|Dp\| < \Delta`$, smaller by an arbitrary factor. The lower bound starts at zero when the factor $`R`$ of $`J`$ is rank-deficient, and stays zero until a trial gives $`\|Dp\| > \Delta`$;
4. 10 iterations: $`\|Dp\|`$ is then not constrained;
5. $`\|Dp\| = 0`$ (cminpack only).

So $`\|Dp\| \le 1.1\Delta`$ on every exit except the 10th iteration, and $`\|Dp\| \ge 0.9\Delta`$ only on the normal exit.

The step is accepted if the ratio of the actual to the predicted reduction,

```math
\rho = \frac{\phi(x) - \phi(x+s)}{q(0) - q(s)} ,
```

is at least $`10^{-4}`$. A step is **poor** if $`\rho \le 1/4`$, and **good** if $`\rho \ge 3/4`$, or $`\lambda = 0`$ and $`\rho > 1/4`$. MINPACK then updates the radius ([L447-452](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L447-L452)):

```math
\Delta^+ =
\begin{cases}
\tau \min(\Delta, 10\|Ds\|), \quad \tau \in [0.1, 0.5] & \text{poor step},\\
2\|Ds\| & \text{good step},\\
\Delta & \text{otherwise}.
\end{cases}
```

On the first iteration, $`\Delta`$ is reduced to the first step's length ([L390](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L390)). In the code, `pnorm` is $`\|Ds\|`$, and `prered` is the scaled predicted reduction $`2(q(0) - q(s))/\|f\|^2`$ ([L414-425](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/lmdif.c#L414-L425)).

The solvers return `info`, which says why they stopped:
- 0: improper input (the function is not called);
- 1: the actual and predicted relative reductions of $`\phi`$ are at most `ftol`;
- 2: the relative change of $`x`$ is at most `xtol` (the test is $`\Delta \le \text{xtol}\cdot\|Dx\|`$);
- 3: both 1 and 2;
- 4: the cosine of the angle between $`f`$ and every column of $`J`$ is at most `gtol` (the `gtol` test);
- 5: the number of function evaluations reached `maxfev`;
- 6, 7, 8: `ftol`, `xtol` or `gtol` is too small for further progress (the short forms report 8 as 4).

Values 1 to 4 report convergence, but do not prove that the final point is stationary.

### 2.3 Test problems and costs

The rest of the document uses the problems of the test program [`tlmbcc`](../examples/tlmbcc.c) as examples. They are listed in the table below (no numerical results; $`n`$ is the number of variables and $`m`$ of residuals). Problems 1 to 11 come mostly from levmar's demo program [[levmar]](#ref-levmar) (`lmdemo.c`; levmar is distributed as a tarball, so its code is cited by file and line) or from SciPy's tests [[SciPy-tests]](#ref-scipy-tests), so that the same cases can be run with those solvers. Problems 12 to 17 come from a first search for problems that are hard *because of the bounds*: degenerate and nearly degenerate solutions, nonzero residuals with many active bounds, bad scaling, and functions undefined outside the box. They were transcribed from their primary sources: the CUTEst SIF files [[SIF]](#ref-sif) (NONSCOMP, GENROSEB, HS25; SIF variables have a lower bound of 0 unless declared free), the MINPACK-2 report and its Fortran code [[ACMX92]](#ref-acmx92), the paper of Kojima and Shindo [[KS86]](#ref-ks86), and the generator of Moré and Toraldo [[MT89]](#ref-mt89) as spelled out by [[dSTVB18]](#ref-dstvb18). Problems 18 to 24 come from a second search for such problems, with measurements that compared the two versions of the method and other solvers on them: the SIF files again (DECONVB, LINVERSE, PALMER1), the Fortran code of MINPACK-2 (the heart dipole), MINLPLib [[MINLPLib]](#ref-minlplib) (EX14_1_3, from [[FP99]](#ref-fp99)), MCPLIB [[DF95]](#ref-df95) (Mathiesen's equilibrium [[Mat87]](#ref-mat87)), and our least-squares adaptation of the generator of Facchinei, Júdice and Soares [[FJS97]](#ref-fjs97), described after the table.

| # | Problem and source | $`n`$, $`m`$ | Bounds | Start | Solution |
|---|---|---|---|---|---|
| 1 | **HS1**: Rosenbrock with one bound ([[HS81]](#ref-hs81) problem 1; `lmdemo.c` lines 377 and 1029) | 2, 2 | $`x_2 \ge -1.5`$ | $`(-2, 1)`$ | $`(1, 1)`$, bound inactive |
| 2 | **Rosenbrock** with the bounds of SciPy's [`test_rosenbrock_bounds`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L506-L528), five runs | 2, 2 | $`x_2 \ge 1.5`$; $`x_1 \le 1`$ and $`x_2 \ge 1.5`$; $`[1, 3] \times [1.5, 3]`$; $`[-50, 0.5] \times [0, 100]`$ | $`(2, 2)`$ and $`(-2, 2)`$; $`(0, 2)`$; $`(2, 2)`$; $`(-1.2, 1)`$ | $`(1, 1.5)`$ and $`(0.5, 0.25)`$ checked |
| 3 | **Modified HS21** ([[HS81]](#ref-hs81) problem 21, without its linear constraint, which is inactive; `lmdemo.c` lines 400 and 1045) | 2, 2 | $`2 \le x_1 \le 50`$, $`-50 \le x_2 \le 50`$ | $`(3, -1)`$ | $`(2, 0)`$, on a bound |
| 4 | **HATFLDB** (levmar's version, `lmdemo.c` lines 424 and 1061; also in CUTEst [[GOT15]](#ref-got15)): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$; also with a "huge Jacobian", a derivative of $`1/(2\varepsilon)`$ at 0 | 4, 4 | $`x \ge 0`$, $`x_2 \le 0.8`$, as in `lmdemo.c` (CUTEst's [`HATFLDB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDB.SIF) has $`x \ge 10^{-7}`$) | $`x_i = 0.1`$; also with $`x_3 = 0`$, with $`x_2 = 0`$, and with $`x_3 = x_4 = 0`$ | $`(0.947214, 0.8, 0.64, 0.4096)`$ |
| 5 | **HATFLDC**, levmar's version (`lmdemo.c` lines 463 and 1079): $`f_1 = x_1 - 1`$, $`f_i = x_{i-1} - \sqrt{x_i}`$ for $`1 < i < n`$, $`f_n = x_n - 1`$. CUTEst's [`HATFLDC.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDC.SIF) [[GOT15]](#ref-got15) is another function, with $`n = 25`$, $`f_i = x_{i+1} - x_i^2`$ and $`x_n`$ free | 4, 4 | $`0 \le x \le 10`$ | $`x_i = 0.9`$ | $`(1, 1, 1, 1)`$, interior |
| 6 | **Equilibrium combustion** ([[FP99]](#ref-fp99) problem 14.1.2; `lmdemo.c` lines 672 and 1096; [[KYF04]](#ref-kyf04), Table 1): the reduced formulation of the combustion of propane of MINPACK-2 ([[ACMX92]](#ref-acmx92) section 2.8, [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f), after Meintjes and Morgan), except for one coefficient: `lmdemo.c` has `3*R10*x2^2` in $`f_2`$ where MINPACK-2's report and [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f) have `2*R10*x2^2`, and this test keeps `3*R10` to stay comparable with levmar. MINPACK-2's version is the one consistent with the full formulation (problem 15): its positive root is the image of the solution of problem 15 in the element variables, to 12 digits, so `3*R10` is a typo in `lmdemo.c`. MINPACK-2's system has four real solutions, only one with all components positive | 5, 5 | $`10^{-4} \le x \le 100`$ | every $`x_i`$ on its lower bound | $`(0.0034, 31.3265, 0.0684, 0.8595, 0.0370)`$, zero residual |
| 7 | **Bounded Broyden tridiagonal** ([[MGH81]](#ref-mgh81) problem 30, as in [`vecfcn.c`](../examples/vecfcn.c); bounds as in SciPy's [`BroydenTridiagonal`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py#L93-L107)) | 100, 100 | $`\ell`$ from $`-2`$ to $`-1.5`$, $`u`$ from $`-0.8`$ to $`0`$, perturbed with a fixed seed | $`x_i = -1`$, perturbed, strictly feasible | many active bounds |
| 8 | **Degenerate bound**: Rosenbrock | 2, 2 | $`x_1 \le 1`$ | $`(-1.2, 1)`$ | $`(1, 1)`$, on the bound with $`g_1 = 0`$ |
| 9 | **A bound right next to the start**: Rosenbrock | 2, 2 | $`x_1 \le -1.2 + 100\,\varepsilon \cdot 1.2`$ | $`(-1.2, 1)`$ | on the bound |
| 10 | **A narrow box and a fixed variable** (HATFLDC) | 4, 4 | problem 5, with $`x_1 \in [1 - \sqrt{\varepsilon}/10,\ 1 + \sqrt{\varepsilon}/10]`$ and $`x_3 = 1`$ fixed | $`x_i = 0.9`$, except $`x_1 = \ell_1`$ and $`x_3 = 1`$ | $`(1, 1, 1, 1)`$ |
| 11 | **Linear function, full rank** (MGH 1 in [`ssqfcn.c`](../examples/ssqfcn.c), from [[MGH81]](#ref-mgh81)), three runs | 5, 10 | $`x_1 \ge c`$, $`c \in \{0, 2\sqrt{\varepsilon}, -2\sqrt{\varepsilon}\}`$ | $`x_i = 1`$ | $`(c, -1, \dots, -1)`$ |
| 12 | **NONSCOMP** ([`NONSCOMP.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/NONSCOMP.SIF); [[Les91]](#ref-les91)): $`f_1 = x_1 - 1`$, $`f_i = 2(x_i - x_{i-1}^2)`$ (the SIF group scale 0.25 gives the factor 2) | 10, 10; and 25, 25 | $`-100 \le x \le 100`$, and $`x_i \ge 1`$ for odd $`i`$ | $`x_i = 3`$ | $`x = 1`$, zero residual, every bound $`x_i \ge 1`$ active with $`g_i = 0`$ |
| 13 | **GENROSEB** ([`GENROSEB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/GENROSEB.SIF), the generalized Rosenbrock function of [[Nas84]](#ref-nas84), problem 5, with bounds): $`f_1 = 1`$ (the SIF constant group), then $`10(x_i - x_{i-1}^2)`$ and $`x_i - 1`$ for $`i = 2, \dots, n`$ | 5, 9 and 10, 19 | $`0.2 \le x \le 0.5`$ | $`x_i = i/(n+1)`$, projected onto the box (the SIF start is outside it) | computed: $`(0.5, t, 0.2, \dots, 0.2)`$, $`t = 0.3193983219241599585\ldots`$ |
| 14 | **HS25** ([[HS81]](#ref-hs81) problem 25; [`HS25.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HS25.SIF)): $`f_i = \exp\bigl(-(u_i - x_2)^{x_3}/x_1\bigr) - i/100`$, $`u_i = 25 + (-50\ln(i/100))^{2/3}`$, $`i = 1, \dots, 99`$ | 3, 99 | $`0.1 \le x_1 \le 100`$, $`0 \le x_2 \le 25.6`$, $`0 \le x_3 \le 5`$ | $`(100, 12.5, 3)`$, $`x_1`$ on its upper bound; with `mode` 1 and with `mode` 2 | $`(50, 25, 1.5)`$, zero residual, interior |
| 15 | **Combustion of propane, full formulation** ([[ACMX92]](#ref-acmx92) section 2.7, [`dcpffj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcpffj.f), with MINPACK-2's parameters `p` = 40 and `R` = 10): 11 equations in the moles of 10 products and their total, with square roots of products of variables and $`p/x_{11}`$ | 11, 11 | $`x \ge 0`$ | MINPACK-2's $`x_s`$, and $`10\,x_s`$ | computed, all positive, zero residual: $`x_1 = 2.915725423895224`$, $`x_6 = 7.227665908841685 \cdot 10^{-4}`$, $`x_8 = 4.210996933917681 \cdot 10^{-4}`$, $`x_{11} = 27.06223781579009`$ (all 11 to 22 digits in [`tlmbcc.c`](../examples/tlmbcc.c)) |
| 16 | **Kojima-Shindo** ([[KS86]](#ref-ks86), problem 1), a nonlinear complementarity problem $`x \ge 0`$, $`F(x) \ge 0`$, $`x^\top F(x) = 0`$, as the bounded system $`(F(x) - y,\ x_1 y_1, \dots, x_4 y_4) = 0`$ in $`z = (x, y)`$ (this least-squares form is ours) | 8, 8 | $`z \ge 0`$ | $`x = (2, 2, 2, 2)`$ and $`(1, 0, 0, 1)`$ (their $`(1, -1, -1, 1)`$ projected), $`y = \max(F(x), 0)`$ | $`x^* = (\sqrt6/2, 0, 0, 1/2)`$, $`y^* = F(x^*) = (0, 2 + \sqrt6/2, 0, 0)`$, degenerate: $`x_3 = 0`$ and $`F_3 = 0`$ |
| 17 | **Moré-Toraldo generator** ([[MT89]](#ref-mt89), as in [[dSTVB18]](#ref-dstvb18) section 5.1), five seeds, as linear least squares (below) | 30, 30 | $`[-1, 1]`$, with $`\ell_j`$ or $`u_j`$ at $`x^*_j`$ for the active variables | about a fraction `nax0` of the variables on a bound, the others at the midpoint | $`x^*`$ by construction |
| 18 | **DECONVB** ([`DECONVB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DECONVB.SIF), a deconvolution problem of J. P. Rasson): $`f_k = \sum_{i=1}^{11} s_i c_{k-i+1} - t_k`$, $`k = 1, \dots, 40`$, with $`c_j = 0`$ for $`j \le 0`$ (the SIF fixes them), padded with 11 zero residuals, since MINPACK needs $`m \ge n`$ | 51, 51 | $`c \ge 0`$, $`0 \le s \le 3`$ | the SIF's: $`c = 0`$, and $`s_6 = 3`$ (41 variables on a bound) | zero residual, not unique |
| 19 | **LINVERSE** ([`LINVERSE.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/LINVERSE.SIF), with its parameter $`N = 10`$): residuals bilinear in the diagonal $`A_i`$ and subdiagonal $`B_i`$ of a lower bidiagonal matrix, with coefficients $`\sin i \cos j`$ (written out in [`tlmbcc.c`](../examples/tlmbcc.c)) | 19, 27 | $`A_i \ge 10^{-8}`$ | $`-1`$, projected: every $`A_i`$ on its bound | $`\|f\|^2 = 6`$, not unique |
| 20 | **Human heart dipole**, data sets 1 and 3 ([[ACMX92]](#ref-acmx92) section 2.6, [`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f)) | 8, 8 | $`-20 \le x \le 20`$ and $`x_1 \le 0`$ (the tasks `XL` and `XU` of `dhhdfj.f`) | `XS`, projected: for set 1, $`x_1 = 0.299`$ becomes 0 | set 1: interior, zero residual, computed: $`x_1 = -6.32 \cdot 10^{-3}`$ (all 8 to 22 digits in [`tlmbcc.c`](../examples/tlmbcc.c)); set 3: $`\|f\| = 2.2 \cdot 10^{-3}`$, on the bound $`x_8 = -20`$ |
| 21 | **FJS**: our least-squares adaptation of [[FJS97]](#ref-fjs97) (below), on extended Rosenbrock ([[MGH81]](#ref-mgh81) problem 21, $`n = 10`$), Brown badly scaled (problem 4) and Powell singular (problem 13): FJS_EXTROS_A, FJS_BROWNBS_A and _B, FJS_POWSING_B | 10, 15; 2, 4; 4, 5 | a bound at $`\bar x`$ on 8, 2 and 2 variables (below) | the MGH start, projected | $`\bar x`$, by construction |
| 22 | **PALMER1** ([`PALMER1.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/PALMER1.SIF)): $`f_i = A X_i^2 + B/(C + X_i^2/D) - Y_i`$, 31 data points | 4, 31 | $`B, C, D \ge 10^{-5}`$ | $`(1, 1, 1, 1)`$ | not unique: $`\|f\|^2 = 11754.6025\ldots`$ on a curve |
| 23 | **EX14_1_3** (MINLPLib's `ex14_1_3.gms`; [[FP99]](#ref-fp99) problem 14.1.3, from Bullard and Biegler): the GAMS model minimizes the largest $`\|e_i\|`$, so the residuals are $`e = (10^4 x_1 x_2 - 1,\ e^{-x_1} + e^{-x_2} - 1.001)`$ | 2, 2 | $`5.49 \cdot 10^{-6} \le x_1 \le 4.553`$, $`0.0021961 \le x_2 \le 18.21`$ | the midpoint of the box, and its lower corner | $`(1.45067 \cdot 10^{-5}, 6.89335)`$, interior, zero residual |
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
10. A box narrower than the finite-difference step, and a fixed variable.
11. The first step lands on the bound and leaves the other variables within rounding of $`c`$.
12. Degenerate by design [[Les91]](#ref-les91): half of the bounds are active at the solution with a zero gradient, and the iterates approach those bounds from inside, where the Newton step overshoots them ($`x_i = 1 - (x_{i-1} - 1)^2`$ after a Newton step that puts $`x_{i-1}`$ at 1). The Jacobian is lower bidiagonal with a condition number of about $`2^{n-1}`$.
13. A nonzero residual with many active bounds: the box excludes the unconstrained minimizer, and at the solution $`x_1`$ is on its upper bound, $`x_3, \dots, x_n`$ on their lower bounds (all non-degenerate), and only $`x_2`$ is free. The SIF file gives the unconstrained minimum value, not this solution, which was computed: the solvers give this active set in every precision, and the first-order conditions on $`x_2`$ reduce to $`200t^3 + 61t - 26 = 0`$, whose derivative is positive, so $`t`$ is its only real root, computed with 50-digit Newton iterations; the gradient components on the active bounds then have the right signs.
14. Bad scaling at the start: the residuals there are flat ($`\exp(-(u_i - 12.5)^3/100) \le e^{-22}`$), so the Jacobian columns of $`x_2`$ and $`x_3`$ have norms of about $`10^{-9}`$, and $`x_1`$ starts on a bound. The bound $`x_2 \le 25.6`$ is 0.032 from $`u_{99} = 25.632`$, where $`(u_i - x_2)^{x_3}`$ stops being defined. The SIF file truncates the exponent $`2/3`$ to 0.66666666666; the test uses $`2/3`$, which gives the zero residual at $`(50, 25, 1.5)`$.
15. Square roots of products of variables and of $`p/x_{11}`$, so the function is undefined outside the box; MINPACK-2 notes that from $`10\,x_s`$ an unconstrained solver is likely to generate an iterate with a negative component. The derivatives of the square roots use the cap of problem 4. MINPACK-2 gives no solution; the one in the table was computed with the three solvers from both starts (the same point, $`\|f\| \approx 10^{-14}`$) and checked independently by Newton's method in 50-digit decimal arithmetic, which converges quadratically from it and moves it by $`3 \cdot 10^{-15}`$; all its components are positive, so no bound is active.
16. A degenerate complementarity solution: at $`x^*`$, $`x_3 = y_3 = 0`$, both on their bounds, so the residual $`x_3 y_3`$ has a zero gradient there and $`J`$ is singular. Kojima and Shindo's problem has a second, non-degenerate solution, $`x = (1, 0, 3, 0)`$; from both starts, the three solvers reach the degenerate one. A semismooth least-squares formulation, as in [[KP07]](#ref-kp07), would be another test.
17. Known solutions with a chosen structure. The generator ([[dSTVB18]](#ref-dstvb18) section 5.1, for bound-constrained quadratic programs, `linear` = 0) draws $`x^* \in (-1, 1)^n`$, $`H = G \Lambda G^\top`$ with $`G`$ a product of three Householder reflections and $`\Lambda = \mathrm{diag}(10^{\text{ncond}\,(i-1)/(n-1)})`$, a set of active variables (fraction `naxsol`), of which a fraction `degvar` are degenerate (a zero gradient component $`g^*_i`$) and the others have $`|g^*_i| = 10^{-\theta_i\,\text{ndeg}}`$, $`\theta_i \in (0, 1)`$, and the bounds that make $`x^*`$ stationary. Here $`H`$ is positive definite (`zeroeig` = `negeig` = 0), so $`x^*`$ is the solution, and the problem is written as $`f(x) = J(x - x^*) + \Lambda^{-1/2}G^\top g^*`$ with $`J = \Lambda^{1/2}G^\top`$, so that $`J^\top J = H`$ and the gradient at $`x^*`$ is $`g^*`$: a nonzero residual. The random numbers come from the minimal standard generator of Park and Miller [[PM88]](#ref-pm88), drawn in a fixed order (described in [`tlmbcc.c`](../examples/tlmbcc.c)), so the problems are the same on every platform and in every precision. The five seeds: (1) degenerate, `degvar` = 0.5 (13 of the 16 active bounds degenerate); (2) and (3) nearly degenerate, `ndeg` = 3 and 6 (gradient components on the active bounds down to $`1.3 \cdot 10^{-3}`$ and $`1.9 \cdot 10^{-6}`$), with 10% of the variables on a bound at the start for seed 3; (4) `ncond` = 4, half the variables on a bound at the start; (5) `ncond` = 6, 28 of the 30 bounds active, 90% of the variables on a bound at the start.
18. A zero residual with minimizers on faces, many variables starting on a bound, and $`n = 51`$. In the second search, `mode` 2 and SciPy's `trf` stopped at a face minimizer with $`\|f\| = 0.058`$ and 20 active bounds, and the first version at $`\|f\| = 2 \cdot 10^{-6}`$.
19. Nearly degenerate bounds: at the solutions found in the second search, six $`A_i`$ are on their bounds with multipliers of $`2 \cdot 10^{-10}`$ to $`5 \cdot 10^{-8}`$; cmpfit stopped at $`\|f\| = 2.685`$, against $`\sqrt 6 = 2.449`$.
20. Set 1: $`x_1`$ starts on its bound, and the solution is $`0.006`$ inside it; `mode` 1 and `mode` 2 reach different points. Its solution was computed with [`lmder1_bc`](../src/lmder1.c) and refined by Newton's method in 60-digit arithmetic, which converges quadratically from it. Set 3: both zero-residual points lie outside the box, so, contrary to [[ACMX92]](#ref-acmx92), which says that the solutions lie in $`[-20, 20]^8`$, the solution has a nonzero residual, with $`x_8 = -20`$ active and a multiplier of $`2 \cdot 10^{-5}`$ (found in the second search by random multistart). From `XS`, every solver compared in the second search stopped at a local minimizer with $`x_1 = 0`$ and $`x_7 = -20`$, $`\|f\| = 0.10`$.
21. Known multipliers, from degenerate to 1, with the free variables and the singular or badly scaled directions of the MGH functions (below).
22. Rank deficiency next to a bound: $`f`$ depends on $`B`$, $`C`$ and $`D`$ only through $`BD`$ and $`CD`$, so $`J`$ has rank 3, and the solutions form a curve that ends on $`C = 10^{-5}`$. In the second search, every solver but levmar stopped with a stationarity measure of $`7 \cdot 10^{-3}`$ to 1.
23. Bad scaling, $`\|f(x_0)\| = 2 \cdot 10^5`$ from the midpoint. In the second search, cminpack stopped at stationary points on bounds from both starts, from the corner at a local minimizer on $`x_2 = 0.0021961`$ ($`g_2 = 18.6`$, $`\|f\| = 0.95`$), where SciPy (both starts) and cmpfit (from the corner) found the root.
24. A second complementarity problem, non-degenerate, whose function has poles at $`p = 0`$, next to the bounds.

**The FJS problems.** The generator of [[FJS97]](#ref-fjs97) makes a chosen point $`\bar x`$ stationary on a box with chosen multipliers $`\beta_i`$, by adding $`\pm\beta_i (x_i - \bar x_i)`$ to a function. Our least-squares adaptation takes an MGH residual $`r`$ whose only zero in the box is $`\bar x`$, and appends one residual per bound active at $`\bar x`$ with $`\beta_k > 0`$ (on the variable $`i_k`$):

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

The instances measured in the second search follow the same rule, with the same active sets and multipliers, but their definitions were not kept: these are reconstructions, and the measurements of the second search on its FJS instances do not apply to them exactly. Where this document quotes such measurements on an FJS instance, they are of the second search's instance.

The **MGH problems** are the test problems of Moré, Garbow and Hillstrom [[MGH81]](#ref-mgh81) in cminpack's [`examples/testdata/ssq.data`](../examples/testdata/ssq.data) (computed by [`examples/ssqfcn.c`](../examples/ssqfcn.c)), numbered as there (MGH 1 to 18).

Three larger sets were used for measurements, not in the repository:
- the **hard set**: the 14 runs of problems 12 to 17 (NONSCOMP with $`n = 10`$ and 25, GENROSEB with $`n = 5`$ and 10, HS25, propane from $`x_s`$ and $`10\,x_s`$, Kojima-Shindo from both starts, and Moré-Toraldo seeds 1 to 5), each with the long forms [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c), in `mode` 1 and in `mode` 2 ($`D = I`$): 84 runs;
- the **second hard set**: the 32 runs of the second search, from which problems 18 to 24 were taken: DECONVB, LINVERSE, PALMER1 and the PALMER problems 1A, 1B, 5B and 7A, the heart dipole with its five data sets (HHD_1 to HHD_5), the MINLPLib problems EX14_1_3, EX14_1_4, _6, _7, _8 and _9 from the midpoint and from the lower corner of their boxes (suffixes `_MID` and `_LO`; less two starts where a gradient component is exactly 0 and stays 0), eight FJS instances (those of problem 21, and two on Rosenbrock, one on the helical valley and one on a vertex of Powell singular), and Mathiesen from both starts;
- the **MGH probe**: the 27 MGH problems of `tlmbcc` part 4, from $`x_0`$ and $`10\,x_0`$, with bounds halfway to the unbounded [`lmder1`](../src/lmder1.c) solution on the first one, the first three, or all of the variables that move (129 distinct configurations), with the three long forms in both modes: 774 runs.

**Stationarity** is measured, in the tests and in the comparisons, by

```math
\frac{\|P(x - g) - x\|_\infty}{1 + \|g\|_\infty} ,
```

which is 0 exactly at the stationary points (lower is better).

**Costs** are counted in one of three units, all lower-is-better:
- **calls**, in `tlmbcc`: calls to the user function, counted in the callback. For `lmder1_bc` and [`lmdif1_bc`](../src/lmdif1.c), a function or a Jacobian evaluation is one call; the callback of [`lmstr1_bc`](../src/lmstr1.c) returns one Jacobian row per call, so a Jacobian costs $`m`$ calls;
- **evaluations**, in the comparisons: $`n_f + n\,n_J`$ for analytic Jacobians ($`n_f`$ function and $`n_J`$ Jacobian evaluations, a Jacobian counting as $`n`$ function evaluations), and all function calls for finite differences;
- `nfev`, MINPACK's own counter, in a few older measurements: the function evaluations (for `lmdif_bc`, including those of the differences), without the Jacobian evaluations.

## 3. How other libraries handle bounds

The table compares the methods qualitatively (no numerical columns).

| Library | Bounded method | Convergence theory |
|---|---|---|
| **SciPy** `least_squares` [[SciPy]](#ref-scipy) | `trf`: trust-region reflective [[BCL99]](#ref-bcl99), with iterates kept strictly inside the box. `dogbox`: dogleg with a rectangular trust region intersected with the box [[VL04]](#ref-vl04). Its MINPACK method `lm` "doesn't handle bounds". | `trf`: yes |
| **cmpfit / MPFIT** [[Mar09]](#ref-mar09) (C and IDL, MINPACK-style license) | Inside MINPACK's [`lmdif`](../src/lmdif.c): freezing, shortening and snapping ([section 3.1](#31-cmpfits-method)). | None published, and its predicted reduction is wrong for shortened steps |
| **levmar** [[levmar]](#ref-levmar) (C, GPL) | `levmar_bc_der` cites [[KYF04]](#ref-kyf04) ([section 3.2](#32-kanzow-yamashita-and-fukushima-used-by-levmar)) in `lmbc_core.c` line 353. It tries a projected LM step first, then a line search along the projected direction (line 819), then a projected-gradient step (line 874). Its damping starts at "Kanzow's starting mu" (line 673). Diagonal scaling is optional and user-supplied. An infeasible starting point is projected onto the box with a warning (line 516). | For equations: every limit point stationary, also with a nonzero residual; the fast local rate needs a zero residual |
| **Ceres Solver** [[Ceres]](#ref-ceres) (C++) | Bounds per parameter. It computes the LM or dogleg step ignoring the bounds and [runs a projected line search along it](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L103-L107), then applies its trust-region test. Its stopping test uses the [projected gradient](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L282-L302). | None. [Its source says](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) that the implementation "does not do anything illegal but is incorrect and not terribly effective", and its issue on bounds is still open [[Ceres187]](#ref-ceres187). |
| **lmfit** (C) | None. Its author recommends the change of variables, e.g. $`p' = 10\tanh(p)`$ for $`-10 < p' < 10`$ [[lmfit]](#ref-lmfit). | n/a |
| **lmfit-py** (Python) | On top of MINPACK, a change of variables with MINUIT's $`\sin`$/$`\arcsin`$ transform [[lmfit-py]](#ref-lmfit-py). | n/a |
| **LANCELOT B** [[GALAHAD]](#ref-galahad) (Fortran) | A trust region with a generalized Cauchy point, the family of methods used here, for general objective functions. In a 2007 benchmark of bound-constrained solvers [[TGT07]](#ref-tgt07), it needed the fewest function and gradient evaluations. | Yes [[CGT88a]](#ref-cgt88a) [[CGT00]](#ref-cgt00) |

### 3.1 cmpfit's method

cmpfit's [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) [[cmpfit]](#ref-cmpfit) adds three things to [`lmdif`](../src/lmdif.c):

- **Freezing ("pegging")** ([L496-524](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L496-L524)). After computing $`J`$, if $`x_j = \ell_j`$ and $`g_j > 0`$, or $`x_j = u_j`$ and $`g_j < 0`$, the descent direction $`-g_j`$ points out of the box. Column $`j`$ of $`J`$ is then set to zero, which gives $`x_j`$ a zero step.
- **Shortening and snapping** ([L665-716](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c#L665-L716)). After [`lmpar`](../src/lmpar.c):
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

That is too small by a factor between about $`\alpha^2`$ (when the $`\lambda`$ term dominates) and $`\alpha^3/(2-\alpha)`$ (when $`\lambda = 0`$), which lies between $`\alpha^3/2`$ and $`\alpha^3`$. When the actual reduction is positive, the ratio $`\rho`$ is then too large, so poor steps are accepted and the radius grows when it should shrink. Moreover, the identity for $`f^\top J p`$ no longer holds once components have been zeroed, and after snapping the step taken is not exactly $`\alpha p`$. This was reported, with a proposed fix, to the cmpfit mirror [[cmpfit1]](#ref-cmpfit1).

### 3.2 Kanzow, Yamashita and Fukushima (used by levmar)

[[KYF04]](#ref-kyf04) solves nonlinear *equations* $`F(x) = 0`$ with $`x`$ in a convex set.
- **Algorithm (their Algorithm 3.12, p. 392):** with $`\mu_k = \mu\|F(x_k)\|^2`$, a projected LM step is accepted if $`\|F(P(x+d))\| \le 0.99995\,\|F(x)\|`$; otherwise a projected-gradient step is taken. The tested MATLAB code adds a line search along $`P(x+d) - x`$ in between, like levmar.
- **Theory:** every limit point is stationary, also for a nonzero residual (proved for their first algorithm, Theorem 2.13, and only stated for Algorithm 3.12); the fast local rate needs a solution with zero residual. Near the minimum of a fit with a nonzero residual, the acceptance test must eventually fail, and the method falls back to slower steps.
- **Tests:** zero-residual bounded equations only (pp. 392-396), with no fitting problems and no comparison with MINPACK or cmpfit.
- **Their assessment** (p. 396): the trust-region methods they compare with "use more sophisticated globalization strategies … and therefore seem to have a slightly better numerical behaviour, at least if their local assumptions are satisfied".

For fitting, which is cminpack's main use, a trust-region method is the better basis, and MINPACK already is one.

## 4. Options considered

The table compares the options qualitatively (no numerical columns).

| Option | Library change | Solution on a bound | Unbounded results unchanged | Convergence theory |
|---|---|---|---|---|
| A. Change of variables, packaged as a helper | none | approached, never reached | yes | MINPACK's, but in $`v`$ |
| B. cmpfit's method as is | in [`lmdif`](../src/lmdif.c)/[`lmder`](../src/lmder.c) | exact | yes | none, and a wrong predicted reduction |
| **B′. cmpfit's method, fixed and safeguarded (chosen)** | the same places, plus the safeguard | exact | yes | yes |
| C. [[KYF04]](#ref-kyf04), reimplemented | new line-search code | exact | yes | for equations; the fast local rate only with a zero residual |
| D. Trust-region reflective, as SciPy's `trf` [[BCL99]](#ref-bcl99) | a new solver | exact | n/a | yes |

**B′** was chosen. It keeps MINPACK's iteration, its stopping tests and its results when no bound is active, reaches solutions on a bound exactly, and gets a convergence theory for a modest amount of code. A was not enough ([section 1](#1-introduction)), B has no theory and a known error, C targets equations rather than fits, and D would be a new solver with a different behaviour on unbounded problems.

## 5. The method

### 5.1 One iteration

When at least one bound is finite, [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c) change MINPACK's iteration as in the flowchart: the changes are the freezing, the update of the scaling and of the radii, the second radius $`\Delta_L`$, and everything between [`lmpar`](../src/lmpar.c) and the evaluation of $`f(x + s)`$.

```mermaid
flowchart TD
    A["new point x: Jacobian J and gradient g"] --> B["freeze: zero the columns of the frozen variables"]
    B --> C["QR factorization and gtol test"]
    C --> D["update the scaling D; with mode 1, rescale both radii if D grew"]
    D --> E["lmpar: LM step p for the radius min(Δ, Δ_L)"]
    E --> F["scale p back if longer than 1.1 min(Δ, Δ_L)"]
    F --> FX{"does p move a variable on a bound, not frozen, outward?"}
    FX -- "yes: fix them, and the variables on a bound it leaves in place" --> FR["lmpar on the other variables: LM step p for the same radius, scaled back"]
    FR --> FX
    FX -- no --> G["shorten and snap p: candidate step"]
    G --> H["Cauchy step for the radius Δ"]
    H --> I["repair the candidate: keep the bounds active at the Cauchy point"]
    I --> K{"model decrease > 0 and at least 0.1 times the Cauchy decrease?"}
    K -- yes --> L["step s = candidate"]
    K -- no --> M["step s = Cauchy step"]
    L --> N["evaluate f(x + s); ratio ρ with the exact predicted reduction"]
    M --> N
    N --> O["update Δ and Δ_L; stopping tests"]
    O --> P{"ρ ≥ 1e-4, or a restart?"}
    P -- "yes: accept x + s" --> A
    P -- no --> E
```

At each new point, after the Jacobian:
1. compute $`g = J^\top f`$, and **freeze** the variables on a bound that $`-g`$ pushes outward, and the fixed variables ($`\ell_j = u_j`$), by zeroing their columns of $`J`$ before the QR factorization ([5.2](#52-freezing));
2. after the QR factorization and the `gtol` test, update the **scaling**, and with `mode` 1 **rescale the radii** if it grew ([5.7](#57-the-scaling)).

Then, until a step is accepted:

3. compute the LM step $`p`$ with `lmpar`, as MINPACK does, for the radius $`\min(\Delta, \Delta_L)`$ ([5.6](#56-the-trust-region-radii));
4. **scale it back** if it is too long; while it moves a variable on a bound outward, **fix** that variable on its bound and **recompute** the LM step of the others; then **shorten** it to stay in the box, and **snap** it onto the bounds ([5.3](#53-shortening-and-snapping));
5. compute the **Cauchy step** $`s_C`$ for the radius $`\Delta`$, **repair** the candidate so that it keeps the bounds active at the Cauchy point, and keep it only if it passes the **safeguard**; otherwise take $`s = s_C`$ ([5.5](#55-the-safeguard-the-cauchy-step));
6. evaluate $`f(x + s)`$, and compute $`\rho`$ with the **exact predicted reduction** of $`s`$ ([5.4](#54-the-exact-predicted-reduction));
7. update the **radii** $`\Delta`$ and $`\Delta_L`$ ([5.6](#56-the-trust-region-radii)), and accept the step if $`\rho \ge 10^{-4}`$, or by a **restart**, when the `xtol` test would otherwise stop the solver after a rejected step that decreased $`\|f\|`$ ([5.6](#56-the-trust-region-radii)).

The stopping tests are MINPACK's, except that with `mode` 1 the `xtol` test leaves out the variables with the provisional scale 1 ([5.7](#57-the-scaling)), and that the restart replaces some `xtol` stops. `lmdif_bc` computes its Jacobian by forward differences that stay in the box ([5.8](#58-finite-differences-lmdif_bc)), and `lmstr_bc` freezes the columns of the triangular factor instead of those of $`J`$ ([5.9](#59-lmstr_bc)).

### 5.2 Freezing

The gradient $`g = J^\top f`$ is computed from the Jacobian, before the factorization. The **frozen set** is

```math
F = \{\, j : \ell_j = u_j \,\} \;\cup\; \{\, j : x_j = \ell_j,\ g_j > 0 \,\} \;\cup\; \{\, j : x_j = u_j,\ g_j < 0 \,\} ,
```

and the columns $`j \in F`$ of $`J`$ are set to zero, as cmpfit does. MINPACK's QR factorization with column pivoting moves the zero columns to the end, [`lmpar`](../src/lmpar.c) handles the rank deficiency, and the LM step has $`p_j = 0`$ for $`j \in F`$. Since the frozen columns are zero, the `gtol` test measures the scaled gradient on the variables that are not frozen, which is the part of the gradient that matters for stationarity.

### 5.3 Shortening and snapping

After [`lmpar`](../src/lmpar.c), the step is made feasible:

1. **Scale back.** If $`\|Dp\| > 1.1\min(\Delta, \Delta_L)`$, which only `lmpar`'s 10th exit can return ([2.2](#22-minpacks-levenberg-marquardt-iteration)), $`p`$ is scaled to $`\|Dp\| = 1.1\min(\Delta, \Delta_L)`$. *Why:* every step then stays within 1.1 times its radius, which the convergence theory needs.
2. **Fix and recompute.** If $`p`$ moves a variable that is on a bound, and not frozen, outward ($`p_j < 0`$ with $`x_j = \ell_j`$, or $`p_j > 0`$ with $`x_j = u_j`$), the variables on a bound that $`p`$ moves outward or leaves in place are **fixed** on their bound, and $`p`$ is replaced by the LM step of the others: `lmpar` is called again, on their columns only, for the radius $`\min(\Delta, \Delta_L)`$ after MINPACK's first-iteration rule, starting from the same $`\lambda`$, and its step is scaled back as in step 1. This is repeated while the new step moves another variable on a bound outward. A fixed variable has $`p_j = 0`$ in the next round, so the set of fixed variables grows strictly, and there are at most $`n`$ rounds.

   *Why:* a variable on a bound that is not frozen has a gradient that points into the box, or is zero, but the LM step can still move it outward, through its coupling with the other variables. Zeroing that component alone, as the earlier version of the method did, leaves a step that is no longer an LM step and often reduces the model by less than a tenth of the Cauchy step; the safeguard then takes the Cauchy step, which can be tiny and leave a neighbouring variable a rounding error from its bound, where the next steps are blocked in turn. On DECONVB ([section 2.3](#23-test-problems-and-costs)), this cycle stopped most runs on `ftol` far from the solution. The recomputed step is the LM step on the face of the box where the fixed variables stay, as in the inner loop of active-set methods, with the variables chosen by the sign of the step rather than that of the gradient.

   *How:* recomputing needs no function evaluation and no new factorization. The columns of the fixed variables are moved to the end of the QR factorization $`J\Pi = QR`$ of the frozen Jacobian by Givens rotations, which keep $`R`$ upper triangular and update $`Q^\top f`$ accordingly; `lmpar` runs on the leading block of $`R`$, whose columns are those of the other variables; then the columns are moved back, so that the Cauchy step and the exact predicted reduction ([5.4](#54-the-exact-predicted-reduction)) use the factorization of the whole frozen Jacobian. A round costs $`O(n^2)`$ operations per moved column, plus one `lmpar` call. The order of the columns is kept in the work array `wab`, and `lmpar` uses the work arrays of the step, so there is no API or ABI change. In half precision, whose reals hold the column numbers exactly only up to 2048, the step is not recomputed when $`n > 2048`$, and step 3 zeroes the components instead.
3. **Zero** the components that still move a variable on a bound outward (by rounding, or in half precision for $`n > 2048`$), and $`p_j`$ for $`j \in F`$, which is already 0 up to rounding.
4. **Scale** by the largest $`\alpha \le 1`$ that keeps $`x + \alpha p`$ in the box:

```math
\alpha = \min\Bigl(1,\ \min_{p_j < 0} \frac{\ell_j - x_j}{p_j},\ \min_{p_j > 0} \frac{u_j - x_j}{p_j}\Bigr) .
```

5. **Snap.** The component that limits $`\alpha`$ is set exactly to its bound, and every component $`y_j = x_j + \alpha p_j`$ with

```math
y_j < \ell_j + \varepsilon\max(|\ell_j|, |x_j|) \;\Rightarrow\; y_j = \ell_j ,
\qquad
y_j > u_j - \varepsilon\max(|u_j|, |x_j|) \;\Rightarrow\; y_j = u_j .
```

The tolerance uses $`|x_j|`$ as well as the bound, so that a bound at 0 also snaps. It is 0 for a variable that leaves a bound at 0, which is therefore not snapped back however small its move; snapping it back was measured worse ([appendix C](#appendix-c-tried-and-dropped)).

The candidate step is the difference between the snapped point and $`x`$. A step is **shortened** if it is not $`p`$: scaled back, recomputed with variables fixed, $`\alpha < 1`$, a component zeroed, or (below) repaired or replaced by the Cauchy step; snapping alone does not count, since it moves a point by a rounding error. Snapping puts a variable that reaches a bound exactly on it, so the freezing test uses exact equality; a variable left a little inside a bound, by more than the snapping tolerance, is not snapped.

### 5.4 The exact predicted reduction

The predicted reduction is computed for the step actually taken, with the general formula of [section 3.1](#31-cmpfits-method):

```math
\text{prered} = \frac{-2\,g^\top s - \|J s\|^2}{\|f\|^2} ,
\qquad
\|J s\| = \|R\,\Pi^\top s\| ,
```

where $`J\Pi = QR`$ is the QR factorization of the frozen Jacobian. This is exact because $`s_j = 0`$ for $`j \in F`$, so the frozen Jacobian and the full one give the same $`Js`$. It costs $`O(n^2)`$ and no function evaluation. The directional derivative used by MINPACK's shrink factor $`\tau`$ (`dirder`) is likewise replaced by $`g^\top s/\|f\|^2`$. MINPACK's own computation of `prered` and `dirder` is left in place; its results are overwritten when there are bounds.

### 5.5 The safeguard: the Cauchy step

Let $`s(t) = P(x - t D^{-2} g) - x`$ be the scaled projected-gradient path: the steepest-descent direction, bent along the faces of the box [[CGT88a]](#ref-cgt88a). The **Cauchy step** $`s_C = s(t)`$ is taken at the first value of

```math
t = t_0\, 2^{-k}, \quad k = 0, 1, \dots, 59, \qquad t_0 = \frac{\Delta}{\|D^{-1} g\|} ,
```

such that $`g^\top s(t) < 0`$ and

```math
q(s(t)) - q(0) \le \mu_0\, g^\top s(t), \qquad \mu_0 = 0.1 .
```

This is a backtracking (Armijo) point, as in [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90); every trial has $`\|Ds(t)\| \le t\|D^{-1}g\| \le \Delta`$, since the projection only shortens each component. It is not the generalized Cauchy point of [[CGT88a]](#ref-cgt88a) ((9)-(11)), the first local minimizer of the model along the path inside the trust region; [[BMT90]](#ref-bmt90) (p. 316) note that this choice "is not covered by our theory", and [[CGT00]](#ref-cgt00) (chapter 12) uses a third form, a Goldstein-type condition ((12.2.1)-(12.2.2), p. 453). Each trial costs $`O(n^2)`$ (the model decrease of [5.4](#54-the-exact-predicted-reduction)) and no function evaluation. $`t_0`$ uses the whole gradient, including its frozen components, which the projection puts back on their bound.

**The number of halvings.** With `mode` 1, if $`d_j \ge \|Je_j\|`$ for every variable that moves, then $`\|JD^{-1}\|^2 \le n`$, and $`-g^\top s(t) \ge \|Ds(t)\|^2/t`$ (the inequality (4.1) of [[Mor88]](#ref-mor88), in the scaled variables). Then

```math
q(s(t)) - q(0) = g^\top s(t) + \tfrac12\|J s(t)\|^2 \le \Bigl(1 - \frac{n t}{2}\Bigr)\, g^\top s(t) ,
```

so the decrease condition holds for every $`t \le 2(1-\mu_0)/n = 1.8/n`$, and the 60 values of $`t`$ are enough unless $`\|D^{-1}g\|`$ is below about $`10^{-18}\, n\Delta`$. When a variable on a bound keeps the provisional $`d_j = 1`$ under a huge column ([5.7](#57-the-scaling)), or with `mode` 2, $`\|JD^{-1}\|`$ is not bounded this way, and many more halvings can be needed; the rescaling of the radii ([5.7](#57-the-scaling)) can add about $`\log_2 \varrho`$ halvings, where $`\varrho`$ is the product of the rescaling factors so far.

**The last try.** When the 60 values fail, the search tries

```math
\hat t = \min\bigl(t_0,\ 1.8/\hat\beta\bigr), \qquad \hat\beta = \|R\,\Pi^\top D^{-1}\|_F^2 = \|JD^{-1}\|_F^2 \ge \|JD^{-1}\|^2 ,
```

computed from the QR factors in $`O(n^2)`$. By the bound above with $`\hat\beta`$ in place of $`n`$, the decrease condition holds at $`\hat t`$ in exact arithmetic whenever the path moves, so a point that is not stationary always has a Cauchy point, up to rounding. In the measurements, the 60 halvings ran out only in the last two steps of a run, where the decrease is at rounding level, apart from a problem with no minimizer in the box ([appendix B](#appendix-b-measurements-behind-the-method)).

**The repair.** Let $`x_C = x + s_C`$ and $`A_C = \{j : x_{C,j} \in \{\ell_j, u_j\}\}`$, the variables on a bound at the Cauchy point. The candidate step $`\tilde s`$ of [5.3](#53-shortening-and-snapping) is replaced by

```math
s^R_j = \begin{cases} s_{C,j} & j \in A_C,\\ \tilde s_j & j \notin A_C , \end{cases}
```

which puts $`x_j + s^R_j`$ on the bound for $`j \in A_C`$, and its model decrease is computed again, exactly ([5.4](#54-the-exact-predicted-reduction)). If $`\tilde s`$ already keeps those bounds, $`s^R = \tilde s`$; otherwise the step counts as shortened. The repaired step stays in the box, and every bound active at $`x_C`$ is active at $`x + s^R`$.

**The test.** The step, repaired or not, is kept only if

```math
q(0) - q(s^R) \;>\; 0
\qquad\text{and}\qquad
q(0) - q(s^R) \;\ge\; \kappa\,\bigl(q(0) - q(s_C)\bigr), \quad \kappa = 0.1 ;
```

otherwise $`s_C`$ is taken, and the step counts as shortened. With the decrease condition of $`s_C`$, a kept step has $`q(s) - q(0) \le \kappa\mu_0\, g^\top s_C = 0.01\, g^\top s_C`$. The test has the form of conditions (12) and (155) of [[CGT88a]](#ref-cgt88a), and AA.1b and AA.5 of [[CGT00]](#ref-cgt00), with the backtracking Cauchy point in place of theirs. Near a non-degenerate solution, freezing selects the same variables as the Cauchy step, so the candidate normally needs no repair and passes, and the iteration is MINPACK's.

*Why the repair.* Rejecting outright a step that moves off a bound active at the Cauchy point, the rule of the first version, replaced most LM steps by Cauchy steps on the Moré-Toraldo seed 5, although those LM steps often had 10 to 20 times the Cauchy decrease; the repair keeps them ([appendix B](#appendix-b-measurements-behind-the-method)).

**No Cauchy point.** The decrease condition holds for every small enough $`t`$ if the path moves, so the search fails only if the path does not move (the gradient is zero on the variables that are not frozen, a stationary point) or by rounding. Then the candidate step is not repaired, and is kept if it decreases the model. If it does not decrease the model either, the step is zero, its predicted and actual reductions are 0, both radii drop to 0, and MINPACK's tests stop the solver (`ftol` and `xtol` together give `info` 3).

### 5.6 The trust-region radii

The ratio test is unchanged ($`\rho \ge 10^{-4}`$), with the exact predicted reduction. There are two radii:
- $`\Delta`$, the radius of the theory: it bounds the Cauchy step, and it is the radius of the `xtol` test;
- $`\Delta_L \le \Delta`$, the radius of the LM step only: [`lmpar`](../src/lmpar.c) computes $`p`$ for the radius $`\min(\Delta, \Delta_L)`$. $`\Delta_L`$ is **binding** when $`\Delta_L < \Delta`$ and `lmpar` returned $`\lambda > 0`$.

With "poor" and "good" as in [2.2](#22-minpacks-levenberg-marquardt-iteration), $`s`$ the step taken and $`\tau \in [0.1, 0.5]`$ MINPACK's factor, the radii are updated by

```math
\Delta^+ =
\begin{cases}
\tau\min(\Delta, 10\|Ds\|) & \text{poor step (MINPACK)},\\
\max(\Delta,\ 2\|Ds\|) & \text{good step, shortened},\\
\Delta & \text{good step, not shortened, } \Delta_L \text{ binding},\\
2\|Ds\| & \text{good step, not shortened, not binding (MINPACK)},\\
\Delta & \text{otherwise (MINPACK)},
\end{cases}
```

```math
\Delta_L^+ = \min\left(\Delta^+,\
\begin{cases}
\tau\min(\Delta_L, 10\|Ds\|) & \text{poor step},\\
\max(2\|Ds\|,\ \Delta_L/2) & \text{good step, shortened},\\
2\|Ds\| & \text{good step, not shortened, } \Delta_L \text{ binding},\\
\Delta^+ & \text{good step, not shortened, not binding},\\
\Delta_L & \text{otherwise}
\end{cases}
\right).
```

The two rules decide their cases in this order, the middle band second (the boxes marked MINPACK keep its rule for $`\Delta`$):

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

On the first iteration, MINPACK reduces the initial radius to the first step's length; the bounded version uses the length of the LM step *before* shortening (after the scale-back), for $`\Delta`$ and for $`\Delta_L`$, which starts equal to $`\Delta`$. So $`0 < \Delta_L \le \Delta`$ at every iteration, unless a zero step makes both radii 0 (and MINPACK's tests then stop the solver). Both radii are scaled by the same factor when the scaling grows ([5.7](#57-the-scaling)).

Why each departure from MINPACK:
- **$`\max(\Delta, 2\|Ds\|)`$ after a good shortened step.** The theory requires $`\Delta^+ \ge \Delta`$ after a very successful step ([[Mor88]](#ref-mor88), p. 5; [[CGT88a]](#ref-cgt88a), (21); [[BMT90]](#ref-bmt90), p. 314). After an unshortened step with $`\lambda > 0`$ on `lmpar`'s normal exit, $`2\|Dp\| \ge 1.8\Delta`$ is an expansion; a shortened step can be much shorter, and MINPACK's rule would then *shrink* the radius after a good step. Applied to every step, the maximum would stop the radius from shrinking after Gauss-Newton steps near a solution, so that the `xtol` test could not end the iteration ([appendix C](#appendix-c-tried-and-dropped)): unshortened steps keep MINPACK's rule, and inactive bounds do not change the iteration, except that the restart below can replace an `xtol` stop.
- **$`\Delta`$ kept when $`\Delta_L`$ binds.** Then $`2\|Dp\| \approx 2\Delta_L`$ can be far below $`\Delta`$; keeping $`\Delta`$ is allowed after a successful step ([[BMT90]](#ref-bmt90), p. 314).
- **$`\Delta_L`$.** After a shortened step, cmpfit sets its single radius to $`2\|Ds\|`$, and the smaller radius raises $`\lambda`$, so that the next LM steps fit in the box. With a single radius kept large for the theory, the next LM steps, with $`\lambda \approx 0`$, pointed out of the box again, were cut to a tiny $`\alpha`$ and replaced by Cauchy steps (in the first version, the slow progress next to a bound of [appendix A](#appendix-a-the-fixed-limitations), and the first steps that led the iterates into its stall in a curved valley). $`\Delta_L`$ gives the LM step cmpfit's small radius, while $`\Delta`$ keeps the rules of the theory. The floor $`\Delta_L/2`$ and keeping $`\Delta_L`$ in the middle band were each needed by a test ([appendix C](#appendix-c-tried-and-dropped)). A side effect: when $`\Delta_L`$ binds, `lmpar`'s short exits no longer shrink $`\Delta`$.
- **The first iteration.** With the length of the shortened step, a start near a bound would make the radius tiny, and the `xtol` test ($`\Delta \le \text{xtol}\cdot\|Dx\|`$) would stop the solver far from the solution.

The rule shrinks $`\Delta`$ after a good unshortened step in two cases: with $`\lambda = 0`$ (MINPACK's own rule), and with $`\lambda > 0`$ on one of `lmpar`'s short exits. The companion proof covers both.

**The restart.** After the radius update, if the trial step is rejected ($`\rho < 10^{-4}`$) although it decreased the sum of squares (actual and predicted reductions both positive), $`\Delta`$ is at the `xtol` threshold ($`\Delta \le \text{xtol}\cdot\|Dx\|`$), and the `ftol` test does not stop the solver, the trial point is accepted, and $`\Delta`$ and $`\Delta_L`$ are reset to the radii of the first trial at the point just left (at the starting point, after MINPACK's first-iteration cut of the radius to the step length); $`\lambda`$ is not reset, since `lmpar` clamps its starting value to its own bounds. All the stopping tests then apply at the new point: with `maxfev` reached, for example, the solver stops with `info` 5 instead of the `xtol` stop. The number of restarts is bounded only by `maxfev`: each one costs an evaluation and strictly lowers the sum of squares, but with `ftol` = 0, steps that lower it by a rounding error near a minimizer could restart until `maxfev`, where MINPACK would stop with `info` 2; no run tried does so. *Why:* when the radius reaches the `xtol` threshold through rejected trials, the stop says that the model is inaccurate at every radius above it, not that the iterates converge, and the solver holds a point with a lower sum of squares. Under a Jacobian column that grows without bound at a face, such as that of $`\sqrt{x_j}`$ at $`\ell_j = 0`$, the linear model of a variable a hair inside the bound can overestimate the decrease by a factor $`10^4`$ at every radius above that threshold, while the step still decreases $`\|f\|`$; the point it reaches, farther from the face, has a moderate column. Keeping the small radius instead, or resetting it to the radius before the last update, rescues fewer runs in total, and so does a single restart per call ([appendix C](#appendix-c-tried-and-dropped)). The restart needs `xtol` > 0, so it changes only runs that the `xtol` test would end: the method without stopping tests, which the convergence theory is about, never restarts.

### 5.7 The scaling

With `mode` 1, MINPACK's $`d_j`$ is the largest column norm seen so far, and never decreases. Bounded iterates can be exactly on a bound, where the Jacobian can be huge (e.g. $`d\sqrt{x}/dx`$ at $`x = 0`$, problem 4), and one such norm would make $`x_j`$'s scale huge for the rest of the run, freezing it in practice. So:
- **$`d_j`$ is not updated while $`x_j`$ is on a bound;**
- **at the first iteration, $`d_j = 1`$ for a variable that starts on a bound**, as MINPACK does for a zero column (a variable frozen at the start already has a zero column). This value is provisional: once $`x_j`$ leaves the bound, MINPACK's update makes $`d_j`$ the column norm if that is larger. Replacing it by the column norm even when that is smaller changed few runs, and solved or lost no run ([appendix C](#appendix-c-tried-and-dropped)).

With `mode` 2, $`D`$ is the user's and is not changed.

**Rescaling the radii** (`mode` 1). When the update at a new Jacobian makes $`D`$ grow, $`\Delta`$ and $`\Delta_L`$ are multiplied by the same factor

```math
r = \frac{\|D_{\text{new}}\, s\|}{\|D_{\text{old}}\, s\|} \;\ge\; 1 ,
```

where $`s`$ is the last accepted step, and $`\lambda`$ (only the starting value of [`lmpar`](../src/lmpar.c)) is divided by $`r^2`$. This is skipped at the first iteration. $`\|D_{\text{old}}\, s\|`$ is the accepted step's `pnorm`, and $`s`$ is kept in `wab + n` between iterations, which is free there (no API or ABI change). *Why:* when $`D`$ jumps, the trust region shrinks by the same factor in the units of $`x`$, and the `ftol` or `xtol` test then stops the solver: on HS25 (problem 14), the flat start gives $`d_2`$ and $`d_3`$ of about $`10^{-9}`$, and $`d_3`$ grows by $`2.9 \cdot 10^8`$ at the second Jacobian. With the rescaling, the region keeps its size along $`s`$ in the units of $`x`$. Every rule of the method is homogeneous of degree 1 in $`(D, \Delta, \Delta_L)`$ (with $`\lambda`$ scaled by $`\varrho^2`$), so with $`\varrho_k = \prod_{i<k} r_i`$, the rescaled method is the method without rescaling, run with the scaling $`D_k/\varrho_k`$ and the radii $`\Delta_k/\varrho_k`$; the only exception is the choice of the variables that the `xtol` test below leaves out, a stopping test.

**The `xtol` test** (`mode` 1). The `xtol` test (`info` 2 or 3) and the `info` 7 test become

```math
\Delta \le \text{xtol}\cdot\|Dx\|_{\ne 1}, \qquad \Delta \le \varepsilon\,\|Dx\|_{\ne 1}, \qquad
\|Dx\|_{\ne 1} = \Bigl(\sum_{j:\ d_j \ne 1} d_j^2 x_j^2\Bigr)^{1/2} ,
```

which leave out the variables whose $`d_j`$ is exactly 1: the provisional scale of a variable that started on a bound (or of a zero column, as in MINPACK), as long as its column norm has not exceeded 1. The initial $`\Delta = \text{factor}\cdot\|Dx\|`$ uses the whole norm. *Why:* on HS25 from its standard start, $`x_1 = 100`$ sits on its bound with $`d_1 = 1`$, so $`\|Dx\| \approx 100`$ came from $`x_1`$ alone, and the test stopped the solver after one Gauss-Newton step, far from the solution; `info` 7 uses the same norm, so that "`xtol` is too small" cannot be reported before the `xtol` test itself could fire. Leaving terms out can only delay an `xtol` stop. A variable whose column norm stays at most 1 is left out for the whole run. If every $`d_j`$ is 1, $`\|Dx\|_{\ne 1} = 0`$, and neither test fires unless the radius drops to 0: the run ends on `ftol`, `gtol`, a zero residual or `maxfev`. With `mode` 2, and without bounds, the tests are MINPACK's. (cmpfit leaves out of its $`\|Dx\|`$ only the parameters the user fixed.)

### 5.8 Finite differences (`lmdif_bc`)

The function is never evaluated outside the box. For column $`j`$, with $`\eta = \sqrt{\max(\text{epsfcn}, \varepsilon)}`$ and $`h = \eta|x_j|`$ (or $`\eta`$ if $`x_j = 0`$), the difference point is

```math
x_j' = \begin{cases}
x_j + h & \text{if } x_j + h \le u_j,\\
x_j - h & \text{if } x_j + h > u_j \text{ and } x_j - h \ge \ell_j,\\
\text{the farther bound} & \text{otherwise (the box is narrower than } h \text{ on both sides)},
\end{cases}
```

and the column divides by the actual step $`x_j' - x_j`$, which may differ from $`h`$ (rounding, or a point clamped to the box). A fixed variable ($`\ell_j = u_j`$) gets a zero column without any function evaluation.

**The retry rule.** After a step onto a bound at or near 0, other variables can be left within rounding of 0 (for example $`10^{-16}`$ or $`3 \cdot 10^{-8}`$). The step $`\eta|x_j|`$ then changes $`f`$ only by rounding, so the column is zero or noise, the scaled gradient vanishes, and the solver reports convergence at a wrong point. So, if $`|x_j| < 1`$ and

```math
|f_i(x + h e_j) - f_i(x)| \le 10\,\varepsilon \max_k |f_k(x)| \quad \text{for every } i ,
```

the column is computed again, once, with the step $`\eta`$ (still towards the inside). The retry is skipped when its point is the first one (for $`x_j = 0`$, whose step is already $`\eta`$, or when both points are clamped to the same bound). A column that is genuinely constant, with $`|x_j| < 1`$, costs one extra evaluation per Jacobian. The change is compared with the *largest* residual, not with $`|f_i|`$: a residual that is itself tiny, such as $`f_3 = x_3`$ in the helical valley (MGH 5), must not count as a change (comparing with $`|f_i|`$ stopped [`lmdif1_bc`](../src/lmdif1.c) on the helical valley with $`x_1 \le 0`$ at a wrong point, in an early first version). `nfev` counts every evaluation, including the retries.

### 5.9 `lmstr_bc`

[`lmstr`](../src/lmstr.c) does not store $`J`$: it builds the triangular factor $`R`$ one Jacobian row at a time with [`rwupdt`](../src/rwupdt.c). If $`J = QR`$, zeroing column $`j`$ of $`J`$ only zeroes column $`j`$ of $`R`$, which stays triangular. So [`lmstr_bc`](../src/lmstr.c) builds $`R`$ exactly as `lmstr` does, computes the gradient as $`g = R^\top(Q^\top f)`$, zeroes the frozen columns of $`R`$, and lets `lmstr`'s existing rank-deficient path ([`qrfac`](../src/qrfac.c) with pivoting) handle the zero diagonal. The rest is the iteration of [`lmder_bc`](../src/lmder.c).

## 6. Convergence

### 6.1 What is known for MINPACK

[[Mor78]](#ref-mor78) (Theorem, p. 113) states, for $`f`$ continuously differentiable, that the iterates of its Algorithm (7.1), an idealization of MINPACK's iteration, satisfy

```math
\liminf_{k\to\infty} \|(J_k D_k^{-1})^\top f_k\| = 0 ,
```

which becomes $`\liminf \|J_k^\top f_k\| = 0`$ if $`J`$ is bounded, and a full limit if $`J`$ is uniformly continuous. The proof is "presented elsewhere". Algorithm (7.1) assumes the two-sided bound of [`lmpar`](../src/lmpar.c)'s normal exit whenever $`\lambda > 0`$, a poor-step radius in $`[\Delta/10, \Delta/2]`$, and $`\Delta^+ = 2\|Dp\|`$ after a good step, as in MINPACK; with $`\lambda > 0`$, $`2\|Dp\| \ge 1.8\Delta`$ is then an expansion. Shortened steps break that, which is why the bounded method needs a theory of its own.

### 6.2 The theory for bounds

The trust-region methods with bounds analysed by [[CGT88a]](#ref-cgt88a) (bounds and diagonal scaling), [[Mor88]](#ref-mor88) and [[BMT90]](#ref-bmt90) (convex sets), [[CGST93]](#ref-cgst93) (also scaled norms and inexact gradients) and [[CGT00]](#ref-cgt00) (chapter 12) require, at every iteration:
- **(H1)** a step in the box, with $`\|Ds\| \le c\,\Delta`$ for a fixed $`c`$;
- **(H2)** a model decrease at least a fixed fraction of that of a Cauchy step, which each reference defines in its own way;
- **(H3)** the ratio test with the model decrease of the step actually taken;
- **(H4)** a radius update within fixed bounds, with $`\Delta^+ \ge \Delta`$ after very successful steps;
- **(H5)** model Hessians that stay bounded, and a scaling bounded below and above;
- **(H6)**, for the identification of the active bounds only: the step keeps the bounds active at the Cauchy point.

Under H1 to H5, every limit point is stationary ([[BMT90]](#ref-bmt90), Theorem 5.4; [[CGT00]](#ref-cgt00), p. 459), and the whole sequence converges to an isolated limit point under a rank condition there ([[BMT90]](#ref-bmt90), Theorem 6.5). With H6 and more, the bounds active at a non-degenerate limit point are identified after finitely many iterations ([[CGT88a]](#ref-cgt88a), Theorem 14; [[CGT00]](#ref-cgt00), Theorem 12.3.8; [[BMT90]](#ref-bmt90), Theorem 7.2); [[BM88]](#ref-bm88) (Corollary 3.6) show why some rule such as H6 is needed, since identification is equivalent to the projected gradient tending to zero, which global convergence alone does not give.

The method of [section 5](#5-the-method) is built to meet these hypotheses:
- **H1:** the scale-back gives $`\|Dp\| \le 1.1\min(\Delta, \Delta_L)`$ on every exit of [`lmpar`](../src/lmpar.c), and for every step recomputed by the fixing rule; shortening only reduces $`\|Ds\|`$; $`\|Ds_C\| \le \Delta`$; and a repaired step takes each component from one of the two, so $`\|Ds\| \le \sqrt{1.1^2 + 1}\,\Delta \approx 1.49\,\Delta`$.
- **H2:** the safeguard, with $`\kappa = 0.1`$ against the backtracking Cauchy step at the full radius $`\Delta`$, made to exist at every non-stationary point by the last try.
- **H3:** the exact predicted reduction, which corrects cmpfit.
- **H4:** the radius rules of [5.6](#56-the-trust-region-radii), apart from the two cases where $`\Delta`$ shrinks after a good unshortened step; $`\Delta_L`$ changes only the trial step, which the safeguard then tests against the Cauchy step at $`\Delta`$.
- **H5:** with `mode` 1, $`d_j \ge \|Je_j\|`$ for the variables that move, so $`\|JD^{-1}\|^2 \le n`$, and $`D`$ is bounded below since it never decreases; it is bounded above if $`J`$ is bounded on the level set. The rescaling makes the method that of the scaling $`D_k/\varrho_k`$, with $`1 \le \varrho_k \le \prod_j d_j^{\max}/d_{j,0}`$: bounded, but with constants that can be huge and a scaling no longer monotone.
- **H6:** the repair keeps it exactly, whenever there is a Cauchy point.

The comparison of each rule with the hypotheses of each paper, and the departures, are in the appendix [Relation to the published theorems](box-constraints-proof.md#appendix-relation-to-the-published-theorems) of the proof.

### 6.3 What the proof gives

[box-constraints-proof.md](box-constraints-proof.md) proves directly, rather than by reduction to a published theorem, the following for [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c), in `mode` 1 or 2, run without the stopping tests:

- **Theorem.** If $`f`$ is continuously differentiable on an open set containing the box and the level set $`\{x : \phi(x) \le \phi(x_0)\}`$ in the box is bounded, then in exact arithmetic the solver either stops at a stationary point, or the stationarity measure $`\|P(x_k - g_k) - x_k\|`$ tends to 0. So every limit point is stationary.
- **Corollary.** If, in addition, $`x^*`$ is an isolated limit point where $`J(x^*)w \ne 0`$ for every nonzero $`w`$ tangent to the box with $`g(x^*)^\top w = 0`$ (for example, $`J(x^*)`$ of full rank), the whole sequence converges to $`x^*`$ (the condition (6.4) of [[BMT90]](#ref-bmt90), Theorem 6.5).

The proof covers what the published theorems leave open for this method: the start of the Cauchy search at the trust-region boundary, the rescaling, the radius shrinking after a good step with $`\lambda = 0`$ or on [`lmpar`](../src/lmpar.c)'s short exits (every $`\lambda > 0`$ that `lmpar` returns is bounded, so its steps are not short once the radius is small), the two safeguards of the implementation, the scale-back and the last try, and the steps recomputed by the fixing rule, which are Levenberg-Marquardt steps of a reduced problem.

### 6.4 What is not covered

- **Identification of the active bounds.** The method keeps H6, but no identification theorem has been checked for it: [[CGT88a]](#ref-cgt88a), Theorem 14 and [[CGT00]](#ref-cgt00), Theorem 12.3.8 assume their own Cauchy point and radius rule, $`f`$ twice continuously differentiable, a compact level set with a nonempty interior and strict complementarity at every limit point; [[BMT90]](#ref-bmt90), Theorem 7.2 fits the backtracking Cauchy point, but assumes that the iterates converge and a model accuracy condition, (5.3), that the Gauss-Newton model meets when $`\sum_i f_i \nabla^2 f_i`$ vanishes at the limit (zero or linear residuals). **Degenerate limit points** (a zero gradient component on an active bound) may not be identified [[BM88]](#ref-bm88). Once the active bounds are identified, every step stays on the face of the solution, and the iteration is MINPACK's on the free variables: quadratic for zero residuals, linear otherwise (an observation, not a theorem).
- **[`lmdif_bc`](../src/lmdif.c).** The theorems assume exact gradients, or gradient errors of order $`\Delta`$ ([[CGST93]](#ref-cgst93), (2.13)); the derivative-free theory for convex constraints [[CKPRS13]](#ref-ckprs13) likewise needs models whose gradient error is of order $`\Delta`$. The forward differences of `lmdif_bc` have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so the results apply to it only approximately, as for the unbounded [`lmdif`](../src/lmdif.c).
- **Floating point.** The snapping tolerance, and a Cauchy search that fails by rounding (then the candidate is kept without a repair if it decreases the model, [5.5](#55-the-safeguard-the-cauchy-step)), are outside the proof.
- **Where the solver stops.** The theorem is about the infinite sequence. MINPACK's `ftol` and `xtol` tests (`info` 1 to 3) can stop the iteration far from stationarity: with blocked steps, with huge Jacobians on a face, or with large residuals (Freudenstein-Roth, MGH 7). The restart of [5.6](#56-the-trust-region-radii), which replaces some `xtol` stops, accepts a step with $`\rho < 10^{-4}`$ and resets the radii, outside H3 and H4, but only when `xtol` > 0, where the theorem does not apply anyway. Each restart strictly lowers the sum of squares and costs a function evaluation, so the iterates stay in the level set, the restarts cannot cycle, and `maxfev` bounds their number.
- **Rates**, and whole-sequence convergence without an isolated limit point.

## 7. Current limitations

**MINPACK's stall at a constant radius.** In the middle band, $`1/4 < \rho < 3/4`$ with $`\lambda > 0`$, MINPACK keeps $`\Delta`$ ([2.2](#22-minpacks-levenberg-marquardt-iteration)), and the iterates can then creep at a constant radius until `maxfev`, with or without bounds. Traced in double precision with Apple clang on arm64, the stall has two mechanisms:
- **A radius pinned by curvature** (NONSCOMP with $`n = 25`$: a zero residual and a curved valley along a nearly null direction of $`J`$). The unbounded [`lmder1`](../src/lmder1.c), started from the point where the first version of the method stalled, reaches `maxfev` with $`x_{25} - 1 = 0.091`$. Its steps first alternate between $`\rho \approx 0.96`$ at $`\Delta`$ and $`\rho \approx 0.1`$ at $`2\Delta`$, then stay in the middle band: $`\Delta`$ already has the size that the curvature allows, and a rule that grows it only oscillates around that size. From $`x = 3`$ without bounds (long forms, `factor` 100, tolerances $`\sqrt\varepsilon`$), [`lmdif`](../src/lmdif.c) and [`lmstr`](../src/lmstr.c) reach `maxfev` too in `mode` 1, and all three solvers in `mode` 2; whether a run enters the valley depends on rounding, and the current bounded solvers no longer enter it ([appendix A](#appendix-a-the-fixed-limitations)).
- **A ratio independent of the radius** (Watson with $`n = 12`$, MGH 11, with a bound on $`x_1`$: a nonzero residual and an ill-conditioned $`J`$). With $`S = \sum_i f_i \nabla^2 f_i`$, an LM step $`s`$ with parameter $`\lambda`$ has, to second order, $`\rho = 1 - s^\top S s / (\|Js\|^2 + 2\lambda\|Ds\|^2)`$; when $`\lambda\|Ds\|^2 \ll \|Js\|^2`$, this is $`1 - s^\top S s / \|Js\|^2`$, which does not depend on the length of $`s`$, so $`\rho`$ stays in the band and $`\Delta`$ neither grows nor shrinks. [`lmder_bc`](../src/lmder.c) with `mode` 2 stays there with a median $`\rho = 0.38`$ and reaches `maxfev` at $`\|f\| = 0.594`$, where 0.5038 is reachable; with $`\Delta^+ = 2\|Ds\|`$ at each step of the band, $`\rho`$ stays in the band while $`\Delta`$ grows, and the run converges in 758 evaluations instead of reaching `maxfev` at 16588 (table below).

| Watson $`n = 12`$, `lmder_bc`, `mode` 2: rule in the middle band | Steps in the band (of all steps) | $`\Delta`$ in the band (units of $`x`$, $`D = I`$) | $`\rho`$ in the band |
|---|---|---|---|
| MINPACK's, $`\Delta^+ = \Delta`$ | 1210 of 1308 | $`7.5 \cdot 10^{-3}`$, constant | median 0.38 |
| $`\Delta^+ = 2\|Ds\|`$ | not counted | doubles from 1.4 to 22 | 0.42 to 0.68 |

The table describes the paths: for none of its columns is higher or lower better.

MINPACK's radius rule is kept. Rules that change $`\Delta`$ in the middle band, within constant multiples of $`\Delta`$ from below and above, as [[BMT90]](#ref-bmt90) (p. 314) allow, keep H4 and the theorem of [6.3](#63-what-the-proof-gives), but none of those tried moves the NONSCOMP valley, and their gains are almost all on Watson. Applied to every run, they change the results of MINPACK's own test drivers, and the test [`tlmderc_box`](../examples/tlmderc_box.c) (the [`lmder`](../src/lmder.c) example [`tlmderc`](../examples/tlmderc.c) with its bounds simulated by the change of variables of [section 1](#1-introduction)) fails with some of them; they would also have to be applied to the f2c versions. Applied only when a bound is finite, they would change the iteration under inactive bounds, which the restart of [5.6](#56-the-trust-region-radii) does only where the `xtol` test would stop the solver, and cost [`tlmbcc`](../examples/tlmbcc.c) 2% to 4% more calls. Making the rule an option would need a new `mode` value, an API change. The rules and their measurements are in [appendix C](#appendix-c-tried-and-dropped).

**Blocked steps.** The step is still scaled as a whole by $`\alpha`$ when one variable hits a bound. The repair and $`\Delta_L`$ make the resulting zigzag of tiny steps rare, but do not remove it.

**Huge Jacobians on a face.** A Jacobian that is very large near a face can still slow a solver or stop it at a wrong point. The mechanism is clearest on HATFLDB with the huge Jacobian, from the standard start and with `mode` 2, where `lmder_bc` and [`lmstr_bc`](../src/lmstr.c) stopped with `info` 2 at a wrong point (stationarity 1) with the x87 long double (x86_64) before the restart of [5.6](#56-the-trust-region-radii), while the run converges in double precision (arm64 and x86_64, clang and gcc). The first step, which is repaired, puts $`x_4`$ exactly on its bound 0, where its column has the norm $`1/(2\varepsilon)`$; the second moves it off by the Gauss-Newton increment under that column, about $`0.65\,\varepsilon`$, to a point $`a`$, and is accepted ($`\rho = 0.012`$). There, with $`D = I`$, the square of the column $`1/(2\sqrt a)`$ dwarfs $`\lambda`$, so every LM step moves $`x_4`$ to nearly $`a + 2r\sqrt a`$ whatever the radius, where $`r \approx 0.3216`$ is the residual $`x_3 - \sqrt{x_4}`$ at $`a`$, which the linear model predicts the step to cancel. As $`\Delta`$ shrinks, $`\rho`$ tends to

```math
\rho_\infty \approx \frac{2\sqrt 2\, a^{1/4}}{\sqrt r} ,
```

below the acceptance threshold $`10^{-4}`$ with every long double, so that the poor-step rule shrinks $`\Delta`$ to the `xtol` threshold, and above it in double precision:

| HATFLDB, huge Jacobian, `mode` 2, from the third iteration | double | x87 long double | quad long double | double-double |
|---|---|---|---|---|
| $`x_4 = a`$ after the second step | $`1.4 \cdot 10^{-16}`$ | $`7.0 \cdot 10^{-20}`$ | $`1.2 \cdot 10^{-34}`$ | $`1.6 \cdot 10^{-32}`$ |
| norm of the column of $`x_4`$, $`1/(2\sqrt a)`$ | $`4.2 \cdot 10^{7}`$ | $`1.9 \cdot 10^{9}`$ | $`4.5 \cdot 10^{16}`$ | $`4.0 \cdot 10^{15}`$ |
| $`x_4`$ at the trial points, $`\approx 2r\sqrt a`$ | $`7.7 \cdot 10^{-9}`$ | $`1.7 \cdot 10^{-10}`$ | $`7.2 \cdot 10^{-18}`$ | $`8.1 \cdot 10^{-17}`$ |
| change in $`\sqrt{x_4}`$ (predicted: 0.32) | $`8.8 \cdot 10^{-5}`$ | $`1.3 \cdot 10^{-5}`$ | $`2.7 \cdot 10^{-9}`$ | $`9.0 \cdot 10^{-9}`$ |
| $`\rho_\infty`$ | $`5.5 \cdot 10^{-4}`$ | $`8.1 \cdot 10^{-5}`$ | $`1.7 \cdot 10^{-8}`$ | $`5.6 \cdot 10^{-8}`$ |
| outcome | step accepted at $`\rho = 2.7 \cdot 10^{-4}`$, converges | every trial rejected down to the `xtol` threshold, the last at $`\rho = 8.1 \cdot 10^{-5}`$; the restart accepts it, and the run converges | stops at a wrong point without the restart; with it, converges | stops at a wrong point without the restart; with it, converges |
| calls to convergence, `lmder_bc` / `lmstr_bc` | 58 / 127 | 72 / 129 | 116 / 194 | 108 / 180 |

$`x_4`$ is in units of $`x`$, the change in $`\sqrt{x_4}`$ in units of $`f`$, the column norm in units of $`f`$ per unit of $`x`$, and calls are evaluations of $`f`$ or $`J`$ in [`tlmbcc`](../examples/tlmbcc.c), with Apple clang on arm64 (double) and on x86_64 under Rosetta (x87), and with gcc on Linux aarch64 (quad) and ppc64le (double-double); for the quad and double-double long doubles, the trial point and $`\rho_\infty`$ are those of the trial that the restart accepts. The table describes the paths, and for none of its rows is higher or lower better, except that a step is accepted only if $`\rho \ge 10^{-4}`$ or by the restart, and that fewer calls are better. The point that the restart accepts with the x87 long double has $`x_4 = 1.7 \cdot 10^{-10}`$, where the column of $`x_4`$ has the norm $`3.8 \cdot 10^4`$ and the model is accurate again. No acceptance threshold or safeguarded step does this in every precision. The Cauchy step moves $`x_4`$ by about the same increment, with 95% of the model decrease of the LM step, so a step that passes the safeguard must move $`x_4`$ by at least about 5% of the increment, and for such a step $`\rho \le 2.3\,\rho_\infty`$; with $`a \approx 0.65\,\varepsilon`$, this bound falls as $`\varepsilon^{1/4}`$. Snapping $`x_4`$ back onto its bound would keep it there ([5.3](#53-shortening-and-snapping)). The residual $`x_3 - \sqrt{x_4}`$ is outside the hypothesis of the convergence theory that $`f`$ is continuously differentiable on an open set containing the box ([hypothesis (P)](box-constraints-proof.md#32-hypotheses) of the proof): its derivative is unbounded at the face and it is undefined below it, and `tlmbcc` gives a capped derivative there. `mode` 1 converges from this start in every precision.

From other starts, stops at a wrong point remain with the huge Jacobian, mostly with `mode` 1 (not analysed), and none with the moderate cap of `tlmbcc`'s HATFLDB, the derivative at $`\sqrt\varepsilon`$ below $`\sqrt\varepsilon`$:

| HATFLDB, 500 random starts: runs at a wrong point, before / with the restart | single | double | x87 long double |
|---|---|---|---|
| huge Jacobian, `mode` 2, `lmder_bc` | 1 / 1 | 29 / 7 | 128 / 7 |
| huge Jacobian, `mode` 2, `lmstr_bc` | 1 / 1 | 20 / 7 | 128 / 9 |
| huge Jacobian, `mode` 1, `lmder_bc` | 2 / 2 | 62 / 32 | 51 / 24 |
| huge Jacobian, `mode` 1, `lmstr_bc` | 2 / 2 | 79 / 50 | 73 / 47 |
| moderate cap, either mode and solver | 0 / 0 | 0 / 0 | 0 / 0 |

*Protocol:* "before" is the current method with the restart disabled. Each $`x_{0,i}`$ is 0 with probability 1/4 and otherwise uniform in $`(0, 1)`$, with $`x_{0,2}`$ cut to 0.8 (with [`drand48`](https://pubs.opengroup.org/onlinepubs/9799919799/functions/drand48.html) seeded with 42, one draw for the choice and one for the value); the long forms with $`D = I`$ in `mode` 2, `ftol` = `xtol` = $`\sqrt\varepsilon`$ ($`10^{-6}`$ in single precision), `gtol` = 0, `factor` 100 and `maxfev` = 500; Apple clang `-O3`, on arm64 for single and double precision and on x86_64 under Rosetta for the x87 long double. A run is at a wrong point if `info` is not 1 to 4 or $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) > 10^{-3}`$; counts are runs of 500 (lower is better). The restart makes no run worse. The fixing rule of [5.3](#53-shortening-and-snapping) changes these counts both ways: without it, the restart leaves 3 / 3 runs at a wrong point in double precision with `mode` 2, so the fixing rule costs four of these starts there, but 81 / 101 with the x87 long double and `mode` 1, most of which the fixing rule rescues. `lmstr_bc` is the less robust choice on such problems: [`rwupdt`](../src/rwupdt.c) applies unpivoted Givens rotations to columns of norm about $`10^{15}`$ ([appendix B](#appendix-b-measurements-behind-the-method)).

**DECONVB in single precision.** On DECONVB (problem 18), a zero-residual problem with many variables on a bound, the solvers reach the zero residual, to $`\|f\| \le 1.2 \cdot 10^{-7}`$, from every start tried in double precision and with the x87 long double, since the fixing rule of [5.3](#53-shortening-and-snapping) ([appendix A](#appendix-a-the-fixed-limitations)). In single precision that threshold is the rounding level of the residuals, and `lmdif1_bc` still stops on `ftol` with $`\|f\| > 10^{-5}`$ from half the starts: its difference columns for the variables a rounding error from a bound are rounding noise. With the quad and double-double long doubles, they reach it from the SIF start too.

**Rank deficiency next to a bound.** On PALMER1 (problem 22), whose solutions form a curve that ends on a bound, the three solvers stop with a stationarity measure of $`8 \cdot 10^{-3}`$ to 1, as every Levenberg-Marquardt solver but levmar did in the second search, but at the optimal $`\|f\|`$.

**Runs that the current version made worse.** Before the fixing rule, on the hard set, no run is lost and three cost more; on the MGH probe, the current version solves 665 runs of 774 instead of the first version's 653 (higher is better), at a total of 408038 evaluations instead of 429421 (lower is better), with 17 runs lost and 29 gained. Of the 17 lost, 14 end at the same $`\|f\|`$ (within a relative $`10^{-6}`$) or a lower one, and lose only on the stationarity measure. MGH 2 and 3 with [`lmdif_bc`](../src/lmdif.c) are the rank-1 linear functions, large-residual problems: an `ftol` stop near the minimum leaves a large stationarity measure. Meyer (MGH 10) is badly scaled, and Osborne 1 (MGH 17) has no minimizer in the box. The other three are genuinely worse. The table lists the runs that cost more or are worse (both versions, double precision, Apple clang on arm64):

| Set | Run | Solver, `mode` | Cost, first version (evaluations, lower is better) | Cost, current version (evaluations, lower is better) | $`\|f\|`$, first → current version (lower is better) |
|---|---|---|---|---|---|
| hard | Moré-Toraldo seed 5 | `lmder_bc` and `lmstr_bc`, 2 | 3504 | 4093 | the solution, both |
| hard | Moré-Toraldo seed 1 | `lmder_bc`, 2 | 280 | 404 | the solution, both |
| hard | propane from $`10\,x_s`$ | `lmdif_bc`, 1 | 109 | 205 | the solution, both |
| MGH probe | Watson $`n = 12`$ from $`x_0`$, 1 or 3 bounds | `lmdif_bc`, 1 | 789 | 2607 (`maxfev`) | 0.5105 → 0.629 |
| MGH probe | Watson $`n = 9`$ from $`10\,x_0`$, 1 bound | `lmdif_bc`, 2 | 620 | 2004 (`maxfev`) | 75.813 → 75.818 |

On the Watson runs with $`n = 12`$, one rescaling ($`r \le 1.08`$) changes the path, which then enters MINPACK's stall at a constant radius ($`\rho \approx 0.33`$, no shortened step; the median of 0.38 above is of another run, `lmder_bc` in `mode` 2). The Watson run with $`n = 9`$ is lost by any change to the safeguard tried in the second search.

**Runs that the fixing rule made worse.** Against the current version before the fixing rule, with the same success criterion and the best $`\|f\|`$ over the two, in double precision: on the hard set, no run is lost and the total cost drops from 37608 to 20509 evaluations; on the second hard set (192 runs: the 32 of [2.3](#23-test-problems-and-costs), three solvers, two modes), no run is lost and 4 are gained, all on DECONVB; on the MGH probe, the solved runs go from 677 to 713 of 774 (higher is better), 2 lost and 38 gained, at 410441 evaluations instead of 408038, and 305701 instead of 309976 on the 675 runs that both solve (lower is better). Both lost runs are `lmdif_bc` with `mode` 2 on the rank-1 linear functions, MGH 2 and 3, at the same $`\|f\|`$ with a larger stationarity measure: the `ftol` stop described above for the large-residual problems. The table lists the runs that cost more than 20% more, or that are lost:

| Set | Run | Solver, `mode` | Cost before the rule (evaluations, lower is better) | Cost with the rule (evaluations, lower is better) | Outcome, before → with the rule |
|---|---|---|---|---|---|
| hard | propane from $`10\,x_s`$ | `lmder_bc` and `lmstr_bc`, 1 | 109 | 172 | solved, both |
| second hard set | LINVERSE | `lmdif_bc`, 1 | 387 | 503 | solved, both |
| second hard set | LINVERSE | `lmdif_bc`, 2 | 420 | 730 | solved, both |
| MGH probe | linear function, rank 1 (MGH 2), $`m = 10`$, from $`x_0`$, 5 bounds | `lmdif_bc`, 2 | 43 | 25 | lost: stationarity $`4.8 \cdot 10^{-4}`$ → $`6.6 \cdot 10^{-3}`$, same $`\|f\|`$ |
| MGH probe | linear function, rank 1 with zero columns and rows (MGH 3), $`m = 50`$, from $`10\,x_0`$, 3 bounds | `lmdif_bc`, 2 | 32 | 44 | lost: stationarity $`1.6 \cdot 10^{-8}`$ → 0.16, same $`\|f\|`$ |
| MGH probe | MGH 2, $`m = 50`$, from $`x_0`$, 3 bounds | `lmdif_bc`, 1 | 31 | 48 | unsolved, both |
| MGH probe | Watson (MGH 11), $`n = 6`$, from $`10\,x_0`$, 3 bounds | `lmder_bc`, 2 | 2932 | 3842 | solved, both |
| MGH probe | Chebyquad (MGH 15), $`n = 9`$, from $`x_0`$, 3 bounds | the three, 2 | 91 | 136 | solved, both |
| MGH probe | Chebyquad, $`n = 9`$, from $`x_0`$, 8 bounds | `lmdif_bc`, 2 | 71 | 91 | solved, both |
| MGH probe | Osborne 1 (MGH 17), from $`10\,x_0`$, 3 bounds | `lmder_bc` / `lmdif_bc` / `lmstr_bc`, 2 | 304 / 293 / 304 | 2955 / 1205 / 2965 (`maxfev`) | unsolved, both: no minimizer in the box, $`\|f\|`$ lower with the rule |

The setup is that of the hard set in [12.1](#121-the-hard-bound-constrained-problems) (long forms, MINPACK's default tolerances, Apple clang `-O3` on arm64). On the runs that cost more, the recomputed steps take another path to the same point; on Osborne 1, whose infimum is not attained in the box, the steps keep decreasing $`\|f\|`$ instead of stopping on `ftol`. In the other precisions, the net counts go both ways (table below; the same runs and success criterion, with the tolerances widened where the precision cannot meet them: $`\max(10^{-6}, 100\varepsilon)`$ relative and $`\max(10^{-8}, 100\varepsilon)`$ absolute on $`\|f\|`$, $`\max(10^{-3}, 10\sqrt\varepsilon)`$ on the stationarity measure and the error to the solution).

| Runs solved, before → with the fixing rule (higher is better) | Hard set (of 84) | Second hard set (of 192) | MGH probe |
|---|---|---|---|
| single precision | 72 → 79 | 118 → 114 | 531 → 541 (of 738) |
| x87 long double | 84 → 84 | 141 → 145 | 733 → 744 (of 792) |
| half precision | 56 → 59 | 81 → 83 | 351 → 347 (of 522) |

The MGH probe has fewer or more runs than in double precision where its bounds coincide. In single precision, the second hard set loses four runs, all with `lmdif_bc`: on LINVERSE (both modes) and the heart dipole set 3, at the same $`\|f\|`$ with a stationarity measure above the gate, at the noise level of the differences; and on EX14_1_7 from the midpoint, which ends at the local minimizer that every solver reaches in double precision ([12.2](#122-the-second-hard-set)). The hard set loses one run in single precision, NONSCOMP with $`n = 25`$ with `lmder_bc` in `mode` 2, a genuine loss: it stops on `ftol` and `xtol` (`info` 3) at $`\|f\| = 7.2 \cdot 10^{-7}`$, $`1.3 \cdot 10^{-2}`$ from $`x^*`$, where it reached the zero residual before the rule. In half precision, the 12 runs lost on the MGH probe (Watson, MGH 11; Brown almost-linear, MGH 16; the helical valley, MGH 7) stop with `info` 2 or 1 at stationarity measures of 0.3 to 0.9, 9 of them at a lower $`\|f\|`$ than before: with 11 bits, these measures are rounding noise. The x87 long double loses three `lmdif_bc` runs on MGH 2, the large-residual `ftol` stop described above.

**Where the solver stops.** `info` 1 to 4 reports convergence, but MINPACK's tests do not prove stationarity, and the tests of `tlmbcc` check it separately. At a nonzero residual, the relative `ftol` test can also stop just short of an exact solution. On the second search's FJS_EXTROS_A (problem 21, $`\|f(\bar x)\|^2 = 5`$), the current version before the fixing rule stopped on `ftol` with $`x_8 - 1 = 2 \cdot 10^{-6}`$, so $`g_8 = 100(x_8 - x_7^2) = 2 \cdot 10^{-4}`$ and a stationarity measure of $`10^{-4}`$, while the first version ended exactly at $`\bar x`$, three function calls later. Putting $`x_8`$ at $`\bar x_8`$ reduces $`\|f\|^2`$ by $`(10 \cdot 2 \cdot 10^{-6})^2 = 4 \cdot 10^{-10}`$, a relative $`8 \cdot 10^{-11}`$, far below `ftol`, so whether the last accepted step lands on $`\bar x`$ depends on the path, not on the bounded steps. In `tlmbcc`'s instance, the runs in double precision end at $`\bar x`$, and so does `lmdif1_bc` in single precision, while `lmder1_bc` and `lmstr1_bc` in single precision stop the same way: their last trial point is $`\bar x`$ itself, but its relative decrease of $`\|f\|^2`$, $`6.8 \cdot 10^{-9}`$, is below $`\varepsilon`$, so $`\rho = 0`$, and the `ftol` test then stops at the previous point, $`1.5 \cdot 10^{-5}`$ from $`\bar x`$. With the fixing rule, that point has a stationarity measure of $`1.3 \cdot 10^{-3}`$ ($`10^{-4}`$ before the rule), within the $`6 \cdot 10^{-3}`$ that an `ftol` stop allows there.

## 8. C API

The functions are declared in [`include/cminpack.h`](../include/cminpack.h), in every precision: `__cminpack_func__` names them ([`lmder_bc`](../src/lmder.c), `slmder_bc`, `ldlmder_bc`), and the callback types are those of [`lmder`](../src/lmder.c), [`lmdif`](../src/lmdif.c) and [`lmstr`](../src/lmstr.c).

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

Here `real` stands for the precision's type, and the actual declarations use the header's macros (`__cminpack_decl_fcnder_mn__`, `__cminpack_real__`). The man page is [`docs/lmder_bc.3`](lmder_bc.3), also rendered as [`docs/lmder_bc.html`](lmder_bc.html).

**Arguments.**
- **Order:** the bounds come right after `x`, which they constrain. The rest is exactly `lmder`, `lmdif` or `lmstr`, plus the work array `wab` at the end of the long forms, so existing calls convert mechanically and the existing work arrays keep their meanings.
- **`lb`, `ub`:** arrays of $`n`$ bounds, or `NULL` for no bound on that side. An element may be `-HUGE_VAL` or `HUGE_VAL` (or `-INFINITY`, `INFINITY`) for no bound on one variable, and $`\ell_j = u_j`$ keeps $`x_j`$ fixed.
- **`x`:** on input, a starting point in the box; on output, the final estimate, in the box. A variable is on a bound exactly when $`x_j = \ell_j`$ or $`x_j = u_j`$.
- **`wab`:** a work array of length $`3n`$: the gradient (which must survive [`lmpar`](../src/lmpar.c)), the Cauchy point and the Cauchy step, and between iterations the last step. It may be `NULL` if no bound is finite.
- **`lwa`:** at least $`8n + m`$ for [`lmder1_bc`](../src/lmder1.c) and [`lmstr1_bc`](../src/lmstr1.c), and $`mn + 8n + m`$ for [`lmdif1_bc`](../src/lmdif1.c) (the unbounded short forms need $`5n + m`$ and $`mn + 5n + m`$).

**Return value.** The value `info` of the unbounded function, with the same meanings (the short forms map 8 to 4, as [`lmder1`](../src/lmder1.c) does), except that with `mode` 1 the `xtol` test leaves out the variables whose scale is still the provisional 1 ([5.7](#57-the-scaling)). It is also 0, without any call to the function and with `nfev` (and `njev`) set to 0, if:
- some $`x_j`$ is not in $`[\ell_j, u_j]`$, which also rejects $`\ell_j > u_j`$ and NaN bounds (and a NaN in $`x`$, when a bound array is given);
- `wab` is `NULL` and some bound is finite.

The other cases where `info` is 0 are those of the unbounded functions: $`n \le 0`$, $`m < n`$, a negative tolerance, and so on, and, for the short forms, `lwa` too small.

**The Jacobian on the faces of the box.** The function is never evaluated outside the box, but the iterates can be exactly on a bound, so the Jacobian must be finite there, and moderate. A NaN or infinite function value at the start, or a non-finite Jacobian (also a column on a bound, which is checked before freezing zeroes it), stops the C solvers with `info` = 0, unless the residual is zero; a non-finite value at a trial point is a failed step. The solver does not use a non-finite derivative: a NaN has no sign, and an infinite slope into the box leaves no finite step. For $`\sqrt{x_j}`$ with $`\ell_j = 0`$, return a derivative with a moderate cap, such as $`1/(2\sqrt{\max(x_j, \sqrt\varepsilon)})`$, as [`tlmbcc`](../examples/tlmbcc.c) does: below $`x_j = \sqrt\varepsilon`$, this is the derivative at $`\sqrt\varepsilon`$, $`1/(2\varepsilon^{1/4})`$. A Jacobian that is very large near a face can slow the solver, or stop it at a wrong point ([section 7](#7-current-limitations)); `mode` 2 can help, or else move the bound off the singularity. [`lmdif_bc`](../src/lmdif.c) needs no cap: its forward differences stay in the box, and for $`\sqrt{x_j}`$ at 0 they are finite, $`1/\sqrt h`$.

**Covariance.** [`covar`](../src/covar.c) and [`covar1`](../src/covar1.c) work on the returned `fjac` and `ipvt`.
- A frozen (or fixed) variable has a zero column, which `covar` treats as singular ([`src/covar.c` L79-85](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar.c#L79-L85)), so its variance is reported as 0. A zero variance is not an uncertainty estimate.
- `covar1` then divides the residual sum of squares by $`m`$ minus the estimated rank of the Jacobian, which is the number of free variables when the free columns have full rank ([`src/covar1.c` L151-160](https://github.com/devernay/cminpack/blob/07eea43dd3c6ea7a7bb38433cd06a7a75fda2c07/src/covar1.c#L151-L160)).

**Unchanged results without bounds.** When no bound is finite (both arrays `NULL`, or only infinite elements), the `_bc` functions call the iteration of `lmdif`, `lmder` or `lmstr` without bounds, and their results, including `nfev` and `njev`, are bit-identical (the tests check this). `lmdif`, `lmder` and `lmstr` themselves run the same operations as before the bounded code was added, and share their iteration with it: with clang, and with gcc and `-ffp-contract=off`, the outputs of the existing tests are byte-identical to those of the code before the change (checked for each version of the bounded code). With gcc's default multiply-add contraction, a few driver outputs differ in the last digits and a few iteration counts of the hardest driver problems (6 of 110 when the first version was added), because the added code changes how gcc contracts the shared multiply-adds in [`lmcore`](../src/lmder.c); other compiler differences already cause such changes, and the cross-check tolerates them.

**Example.**

```c
real lb[3] = { 0., 0.1, 0.5 }, ub[3] = { 2., 1.5, 2.3 };
real x[3] = { 1., 1., 1. }, fvec[15], fjac[15*3], wa[8*3 + 15];
int ipvt[3];
int info = __cminpack_func__(lmder1_bc)(fcn, &data, 15, 3, x, lb, ub,
                                        fvec, fjac, 15, tol, ipvt,
                                        wa, 8*3 + 15);
```

## 9. C++ API

[`include/cminpackcpp.hpp`](../include/cminpackcpp.hpp) has the same six functions in namespace `cminpack`, with the same names and the same arguments as the C functions, except that any callable (a lambda, a functor, a `std::function` or a plain function) takes the place of `fcn` and `p`. They use the header's existing mechanism, so exceptions thrown by the callable, const callables and plain functions behave as in the other wrappers. For example, in any precision:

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

## 10. Where the code is

- **`lmcore`** ([`src/lmder.c`](../src/lmder.c)) is the iteration shared by `lmder`, `lmdif`, `lmder_bc` and `lmdif_bc`. It calls the user's function and Jacobian through two callbacks, and takes the bounds and `wab` as its last arguments, all `NULL` for the unbounded functions. The bounded code is in blocks behind `if (bounded)`: the gradient and the freezing before [`qrfac`](../src/qrfac.c), the scaling rule and the rescaling of the radii, the radius $`\Delta_L`$ (`deltal`) passed to [`lmpar`](../src/lmpar.c), the scale-back of a long step, the call to [`lmbc_step`](../src/lmbc.c) after `lmpar`, the replacement of `prered` and `dirder`, the radius rules, the copy of the accepted step, and the norm of the `xtol` test. `lmder_bc` is at the end of the file.
- **`lmstrcore`** ([`src/lmstr.c`](../src/lmstr.c)) is the iteration of `lmstr` and `lmstr_bc`, with the same blocks ([5.9](#59-lmstr_bc)).
- **[`src/lmbc.c`](../src/lmbc.c)** holds the bounded steps shared by `lmcore` and `lmstrcore`, declared in [`src/cminpackP.h`](../src/cminpackP.h): `lmbc_check` (the input check), `lmbc_frozen` (the freezing test), and `lmbc_step` (the fixing rule, shortening, snapping, the exact model decrease, the Cauchy step with its last try, the repair and the safeguard). For the fixing rule, `lmbc_move` moves a column of the QR factorization to another position with Givens rotations, updating $`R`$, `ipvt` and $`Q^\top f`$, and `lmbc_step` calls [`lmpar`](../src/lmpar.c) on the leading block. The CUDA port includes it, and `lmpar`, through [`cuda/lmbc.cu`](../cuda/lmbc.cu).
- **`lmdif_bc`** ([`src/lmdif.c`](../src/lmdif.c)) passes `lmcore` a Jacobian callback, `lmdif_bc_jac`, which is [`fdjac2`](../src/fdjac2.c) with the rules of [5.8](#58-finite-differences-lmdif_bc). The public `fdjac2` is unchanged.
- **The wrappers:** each `_bc` function checks its input with `lmbc_check`, and calls the iteration with the bounds, or with `NULL` bounds if none is finite. The short forms are in [`src/lmder1.c`](../src/lmder1.c), [`src/lmdif1.c`](../src/lmdif1.c) and [`src/lmstr1.c`](../src/lmstr1.c), the C++ wrappers in [`include/cminpackcpp.hpp`](../include/cminpackcpp.hpp).
- **BLAS and LAPACK builds** need no change: the bounded code is in the main loop, outside `qrfac`, `lmpar` and [`enorm`](../src/enorm.c).

**No f2c versions.** cminpack keeps two implementations of each routine in sync, the pure C one and the f2c conversion of the FORTRAN code. FORTRAN MINPACK has no bounded routines, so there is nothing to convert, and the `_bc` functions exist only in the pure C API. This is a deliberate exception to the rule.

## 11. Tests

### 11.1 `tlmbcc`

[`examples/tlmbcc.c`](../examples/tlmbcc.c) is a self-checking test, run in every precision (`stlmbcc`, [`tlmbcc`](../examples/tlmbcc.c), `ldtlmbcc`) by CTest and by the Makefile's `ctest` target. It prints one line per run, with its calls ([2.3](#23-test-problems-and-costs)), $`\|f\|`$ and the stationarity measure, and fails if any check fails. It has four parts.

**Part 1: API tests.**
- **No finite bound:** on Rosenbrock and HATFLDC, with `NULL` bounds and with infinite bounds, [`lmder1_bc`](../src/lmder1.c), [`lmdif1_bc`](../src/lmdif1.c), [`lmstr1_bc`](../src/lmstr1.c), [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c) and [`lmstr_bc`](../src/lmstr.c) give bit-identical `x`, `fvec` and `info` (and `nfev`, `njev` for the long forms) to the unbounded functions.
- **Invalid input:** $`\ell_j > u_j`$, NaN in `lb`, `ub` or `x`, $`x`$ outside the box (also with one bound array `NULL`), and, for the long forms, a `NULL` `wab` with a finite bound: `info` is 0 and the function is not called. One-sided bounds (one array `NULL`) work.
- **Fixed variable:** `lmdif_bc` on HATFLDC with $`x_3`$ fixed keeps $`x_3 = 1`$, converges, and `nfev` equals the number of calls.

**Part 2: the bound-constrained problems** of [2.3](#23-test-problems-and-costs). Each problem runs with `lmder1_bc` (analytic Jacobian), `lmdif1_bc` (finite differences) and `lmstr1_bc` (analytic Jacobian, one row at a time); HATFLDB, HS25, DECONVB and the heart dipole also run with the long forms and `mode` 2 ($`D = I`$). A run passes if:
- `info` is between 1 and 4;
- $`x`$ is in the box, exactly;
- $`x`$ is stationary: $`\|P(x - g) - x\|_\infty \le \varepsilon^{1/4}\,(1 + \|g\|_\infty)`$. The `ftol` test, with a tolerance of about $`\sqrt{\varepsilon}`$, stops nonzero-residual problems with a gradient of order $`\varepsilon^{1/4}`$, hence that tolerance;
- $`x`$ matches the solution, where it is known: $`|x_j - x^*_j| \le 10\sqrt{\varepsilon}\,(1 + |x^*_j|)`$, or $`10^{-5}`$ for HATFLDB and $`10^{-4}`$ for combustion, whose solutions are published to 6 and 4 digits. For GENROSEB and the Moré-Toraldo problems, which have a nonzero residual and a solution known to more digits than the solvers reach, the tolerance is $`\sqrt{\mathrm{tol}}\,(1 + |x^*_j|)`$, where `tol` is the tolerance of the runs: the `ftol` test stops them with a gradient of order $`\sqrt{\mathrm{tol}}`$, so $`x`$ is that far from $`x^*`$;
- the function is never called with an $`x`$ outside the box (the callback records it);
- for `lmstr1_bc`, $`\|f\|`$ is within a relative $`10^{-6}`$ plus $`10\varepsilon\,(1 + \|f(x_0)\|)`$ of the $`\|f\|`$ reached by `lmder1_bc` on the same problem; the last term is the rounding level of a zero residual whose terms are of the order of $`\|f(x_0)\|`$ (40 for the propane problem).

The analytic Jacobians are also checked against central differences, to catch errors in the test itself (except that of problem 17, which is the matrix the residuals are computed with). The runs of the limitations of the first version that the current version fixed ([appendix A](#appendix-a-the-fixed-limitations)) are gated: HATFLDB from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$, NONSCOMP with $`n = 25`$, HS25 with `mode` 1, `lmdif1_bc` on the Moré-Toraldo seed 5, and DECONVB, whose gate is in the next table. HATFLDB with the huge Jacobian and `mode` 2 from $`x = (0.5, 0, 0, 0)`$, which the restart of [5.6](#56-the-trust-region-radii) rescues in double precision and with the x87 long double ([section 7](#7-current-limitations)), is gated too. Seed 3 is solved only to the $`\sqrt{\mathrm{tol}}`$ tolerance: with gradient components of $`10^{-6}`$ on its active bounds, the `ftol` test stops before the last variables reach their bounds, so it tests small multipliers rather than near-degeneracy.

Problems 18 to 24 were checked, at their start and at a second point, against independent transcriptions in Python, made from the same sources: $`f`$ agrees to $`2 \cdot 10^{-16}`$ relative, and the analytic Jacobians agree with central differences to $`3 \cdot 10^{-9}`$ ($`4 \cdot 10^{-6}`$ on Brown badly scaled, rounding error with residuals of $`10^6`$). Several of them have no unique solution or end at a local minimizer, so their runs check less than the list above (no numerical columns; "all" is the list above; `tol` is the tolerance of the runs):

| Problem | Checks | Why |
|---|---|---|
| 18, DECONVB, `mode` 1 and 2 | the guarantees, stationarity, and, in double precision and with the long doubles, $`\|f\| \le 1.2 \cdot 10^{-7}`$ instead of $`x^*`$ | the solution is not unique; the $`\|f\|`$ gate is the fix of [appendix A](#appendix-a-the-fixed-limitations), and single precision cannot reach it ([section 7](#7-current-limitations)); the stationarity gate has no worst-case bound, and its margin is empirical |
| 19, LINVERSE | all, with stationarity $`\le 30\sqrt{\mathrm{tol}}`$, and $`\|f\| \le \sqrt 6\,(1 + 100\,\mathrm{tol})`$ instead of $`x^*`$ | nearly degenerate: the `ftol` test stops with a gradient of order $`\sqrt{\mathrm{tol}}\,\|f\|\,\|J\|`$, a stationarity of up to $`9 \cdot 10^{-4}`$ with `lmdif1_bc` in double precision and $`8 \cdot 10^{-3}`$ in single precision, where $`\|f\|`$ exceeds $`\sqrt 6`$ by up to $`7 \cdot 10^{-6}`$ |
| 20, heart dipole, set 1, `mode` 1 | all, with $`x^*`$ | |
| 20, heart dipole, set 1, `mode` 2, and set 3 | the guarantees, and $`\|f\|`$ at most that of the point reached, 0.1020461 (set 1) or 0.1007859 (set 3), times $`1 + 100\,\mathrm{tol}`$ | a stationary point on bounds, or a local minimizer ($`x_1 = 0`$ and $`x_5`$ or $`x_7`$ at $`-20`$), which every solver reaches in both modes; an `ftol` stop there allows a stationarity of order $`\sqrt{\mathrm{tol}}\,\|J\|\,\|f\|`$, up to 0.1, so $`\|f\|`$ is checked instead |
| 21, FJS_EXTROS_A | all, with stationarity $`\le 10^{-3}`$ (the default $`\varepsilon^{1/4}`$ in single precision), and $`\bar x`$ to $`\sqrt{\mathrm{tol}}\,(1 + \|\bar x_j\|)`$ | the `ftol` stop of [section 7](#7-current-limitations); an `ftol` stop allows about $`6 \cdot 10^{-3}`$, so the margin is empirical; in single precision, `lmder1_bc` and `lmstr1_bc` stop at a stationarity of $`1.3 \cdot 10^{-3}`$, and the error to $`\bar x`$, $`7.6 \cdot 10^{-6}`$, is the check |
| 21, FJS_BROWNBS_A and _B | all, with $`\bar x`$ to $`\sqrt{\mathrm{tol}}\,(1 + \|\bar x_j\|)`$ | a nonzero residual |
| 21, FJS_POWSING_B | the guarantees, stationarity, and $`\|f\| \le \|f(\bar x)\|\,(1 + 100\,\mathrm{tol})`$ | the singular free subspace: $`x`$ stops about $`10^{-3}`$ from $`\bar x`$; the stationarity margin is empirical, as for FJS_EXTROS_A |
| 22, PALMER1 | the guarantees, and $`\|f\| \le 108.4187\,(1 + 100\,\mathrm{tol})`$ | rank deficiency ([section 7](#7-current-limitations)): not stationary, but every solver reaches the optimal $`\|f\| = 108.418645`$ (108.41865 in single precision) |
| 23, EX14_1_3, from the midpoint | the guarantees and stationarity (an empirical margin) | a stationary point on bounds, not the root |
| 23, EX14_1_3, from the lower corner | the guarantees, and $`\|f\| \le 0.9513939\,(1 + 100\,\mathrm{tol})`$ | the local minimizer on $`x_2 = 0.0021961`$, where an `ftol` stop allows a stationarity of $`2.5 \cdot 10^{-3}`$ |
| 24, Mathiesen, both starts | all, with $`x^*`$ | |

**Part 3: the difference retry.** `lmdif_bc` on the linear function with $`x_1 \ge 0`$ must reach the solution to $`10\sqrt{\varepsilon}`$, with `nfev` equal to the number of calls. `lmdif1_bc` on the helical valley (MGH 5, written in the test's precision, since [`ssqfcn.c`](../examples/ssqfcn.c) computes in double in the long double builds) with $`x_1 \le 0`$, from $`(-1, 0, 0)`$, must reach the $`\|f\|`$ of `lmder1_bc` within a relative $`10\sqrt{\varepsilon}`$: the wrong stop caused by comparing with $`|f_i|`$ ([5.8](#58-finite-differences-lmdif_bc)).

**Part 4: the MGH problems with a bound.** Every MGH problem with $`n \ge 2`$ (Chebyquad with $`n = 1`$ is left out), from its standard starting point, gets a bound on $`x_1`$ halfway between the start and the unbounded solution found by [`lmder1`](../src/lmder1.c), in the spirit of [[CGT88b]](#ref-cgt88b), and runs with the three solvers. The problems where $`x_1`$ does not move are skipped, with a line saying so: in double precision, MGH 3 with $`m = 10`$ and $`m = 50`$ and MGH 11 with $`n = 12`$, which leaves 24 problems and 72 runs; in single precision, also MGH 11 with $`n = 9`$, which leaves 69 runs. These are hard problems with an active bound: bad scaling (Powell and Brown badly scaled, Meyer), flat valleys (Box 3D, Biggs), and large residuals (Freudenstein-Roth). The guarantees are checked in every precision: no call outside the box, $`x`$ in the box, and a positive `info`. Stationarity is printed, and checked to $`10^{-3}`$ in double precision, except for MGH 17 (Osborne 1, 3 runs), which has no minimizer in the box and reaches `maxfev`, and MGH 2, which is checked on the function value instead. MGH 8 (Bard) with $`x_1 \ge`$ the midpoint has no minimizer in the box either, but passes: its infimum is approached along an asymptote ($`x_2 \to +\infty`$ and $`x_3 \to -\infty`$, with $`x_2 + x_3`$ near 4.2), where the gradient tends to zero, and the solvers stop far out on it with a small stationarity measure.

MGH 2 (linear function, rank 1, with $`m = 10`$ and $`m = 50`$) is $`f = a\,(b^T x) - 1`$ with $`a_i = i`$ and $`b_j = j`$; its minimizers form the hyperplane $`b^T x = 3/(2m+1)`$, which the bound does not cut (the side of the bound depends on the build), so the bounded minimum is the unbounded one, $`\|f^*\|^2 = m(m-1)/(2(2m+1))`$. With $`c = |a^T f|`$, $`\|f\|^2 - \|f^*\|^2 = c^2/\|a\|^2`$, while the stationarity measure is about $`nc/(1+nc)`$ with $`n = 5`$: with $`m = 50`$, $`\|a\|^2 = 42925`$, and an `ftol` stop allows a measure up to about 0.3 whatever the Jacobian. So the six MGH 2 runs are checked on the function value, $`(\|f\|^2 - \|f^*\|^2)/\|f^*\|^2 \le 10\,\mathrm{tol}`$ plus the rounding error of $`b^T x`$, in every precision; that rounding term matters only in single precision, where $`x`$ drifts to components of a few hundred along the hyperplane.

**Precisions.** The tolerances are relative to $`\varepsilon`$ or to `tol` (solution to $`10\sqrt{\varepsilon}`$ or $`\sqrt{\mathrm{tol}}`$, stationarity to $`\varepsilon^{1/4}`$, the bounds of problems 9 to 11), so they mean the same in every precision. The runs of part 2 use a `tol` of $`10^{-6}`$ in single precision instead of $`\sqrt{\varepsilon} \approx 3.5 \cdot 10^{-4}`$, which stops HATFLDB, moving slowly along its bound $`x_2 \le 0.8`$, far from the solution. Problems 12 to 24 compute in the precision of the build, and their solutions are written with 22 digits, enough for a quad-precision long double. [`examples/ssqfcn.c`](../examples/ssqfcn.c) computes in double even in the long double builds (it does not include [`minpackP.h`](../src/minpackP.h)), so with a quad-precision long double the difference step of `lmdif1_bc` is below double rounding and the part 4 results of `lmdif1_bc` are only reported; making [`ssqfcn.c`](../examples/ssqfcn.c) precision-correct changes the outputs of the long double drivers, and is left for later. In half precision (the C++ `half` build: 11 bits, $`\varepsilon \approx 10^{-3}`$), the test checks the guarantees and the exactness of the API: parts 1 and 3 are checked as in the other precisions, and the runs of parts 2 and 4 check the guarantees, `info` $`\le 4`$ and the analytic Jacobian where the other precisions do, but not stationarity, the error to the solution or $`\|f\|`$, whose tolerances are below what 11 bits can reach. The runs whose function, or Jacobian if the solver uses it, is not finite at the start in half (HS25, EX14_1_3 from the middle, More-Toraldo with seed 5) must return `info` = 0 with no call outside the box; FJS_BROWNBS, whose bounds around its solution $`10^6`$ are beyond the largest half, is skipped. In part 4, half skips 11 problems instead of 3, among them MGH 2, MGH 10 and MGH 14, where the unbounded `lmder1` run that places the bound fails (`info` 0 or 5). The other runs where only the guarantees are checked are these (no numerical columns):

| Runs | Builds | Why only the guarantees are checked |
|---|---|---|
| HATFLDB with the huge Jacobian, from $`x_3 = 0`$, `mode` 1 | long double | with a quad long double, the derivative on the face is about $`2.6 \cdot 10^{33}`$, and `lmder1_bc` and `lmstr1_bc` stop at a wrong point (`info` 3); not analysed (x87 passes) |
| HATFLDB with the huge Jacobian, from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$, `mode` 1 | long double wider than x87's (quad, double-double) | a wrong point (`info` 3) or `maxfev`, as from $`x_3 = 0`$; not analysed |
| NONSCOMP, $`n = 25`$ | single | the condition number of $`J`$, about $`2^{24} \approx 1/\varepsilon`$ |
| HS25, `lmdif1_bc` and `lmdif_bc` | single | the residuals at $`x_0`$ change by less than their rounding over the difference step, so the difference Jacobian is zero and the solver stops at $`x_0`$ |
| propane from $`10\,x_s`$ | single | the path depends on the compiler, the optimization level and multiply-add contraction, and `lmdif1_bc` or `lmder1_bc` may stop at a wrong point (`info` 2) |
| Moré-Toraldo seed 5 | single | $`\mathrm{cond}(H)\,\varepsilon \approx 0.1`$, so the gradient cannot be computed to the stationarity tolerance |
| heart dipole, set 3 | single | the stationarity measure ends at $`5 \cdot 10^{-4}`$ to $`10^{-2}`$, too close to $`\varepsilon^{1/4} = 1.9 \cdot 10^{-2}`$, and with gcc `lmdif_bc` in `mode` 2 can stop at another point ($`\|f\| = 0.51`$) |
| FJS_BROWNBS_A and _B, `lmdif1_bc` | single | $`f_1 = x_1 - 10^6`$ and $`e_1`$, of order $`10^6`$, change by less than their rounding over the difference step of $`x_1`$, as for HS25 |
| EX14_1_3 from the midpoint, `lmdif1_bc` | single | $`f_2 = e^{-x_1} + e^{-x_2} - 1.001`$ changes by less than its rounding over the difference step of $`x_2`$, and `lmdif1_bc` stops at a stationarity measure of 0.3 (`info` 2) |

In single precision, the central differences that check the analytic Jacobians of LINVERSE and Brown badly scaled are rounding noise (next to $`A_i = 10^{-8}`$, and with residuals of $`10^6`$), so that check is left out there.

### 11.2 `tcppwrap`

[`examples/tcppwrap.cpp`](../examples/tcppwrap.cpp) calls the six C++ wrappers with capturing lambdas on a quadratic fit, with bounds that are inactive at the solution ($`-3 \le c_1 \le 0`$, with $`c_1 = -1`$ at the solution) and one fixed coefficient ($`c_2 = 2`$), and checks `info` and the solution.

### 11.3 The cost of inactive bounds

A probe run on an early first version (not part of the tests) measured what bounds that are not active at the solution cost: the MGH problems from three starting points each ($`x_0`$, $`10\,x_0`$ and $`100\,x_0`$; 84 runs, double precision, long forms), with bounds $`10(1 + |x_j|)`$ outside both the start and the unbounded solution. Such bounds can still be hit on the way (Rosenbrock from $`100\,x_0`$ hits one on its first step); 80 of the 168 bounded runs matched the unbounded run exactly.

| Total `nfev` over the 84 runs (function evaluations, lower is better) | Without bounds | With inactive bounds |
|---|---|---|
| [`lmder`](../src/lmder.c) / [`lmder_bc`](../src/lmder.c) | 5410 | 5772 |
| [`lmdif`](../src/lmdif.c) / [`lmdif_bc`](../src/lmdif.c) | 24850 | 21772 |

## 12. Comparison with other solvers

Three comparisons were run once, with drivers that are not in the repository, so none can be rerun from it: on the hard problems 12 to 17 with the first version, on the second hard set with both versions, and on the easier problems with an early first version. All use the stationarity measure and the cost in evaluations of [2.3](#23-test-problems-and-costs). The setups and the per-run results are in [appendix D](#appendix-d-comparison-details).

### 12.1 The hard bound-constrained problems

The 14 runs of the hard set ([2.3](#23-test-problems-and-costs)), with the long forms in `mode` 1 and MINPACK's default tolerances, on macOS arm64 with Apple clang, in double precision. The other solvers were run alongside the first version of cminpack, and were not run again; the rows of the current version were measured later, with the same drivers, settings and platform, after the fixing rule. A run is **solved** if $`x`$ is in the box, its $`\|f\|`$ is within $`(1 + 10^{-6})\|f\|_{\text{best}} + 10^{-8}(1 + \|f(x_0)\|)`$ of the best $`\|f\|`$ any solver reached, its stationarity is at most $`10^{-3}`$, and $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$ (on NONSCOMP with $`n = 25`$, $`\|f\|`$ cannot tell the valley stall from the solution).

**Summary.** "Solved" and "stationary" count runs, of 14, higher is better (stationary runs are counted whether solved or not); "runs calling outside the box" counts runs, with the calls in parentheses, lower is better; the last two columns are costs in evaluations, lower is better: over the 6 runs that cminpack, cmpfit and both SciPy methods solve (GENROSEB $`n = 5`$ and 10, propane from both starts, Moré-Toraldo seeds 1 and 3), and over all 14 runs for the solvers that solve them all ("—" otherwise).

| Solver | Solved (of 14, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 6 common runs (evaluations, lower is better) | Cost on the 14 runs (evaluations, lower is better) |
|---|---|---|---|---|---|
| [`lmder_bc`](../src/lmder.c) (current version) | **14** | 11 | 0 | **798** | **3396** |
| [`lmstr_bc`](../src/lmstr.c) (current version) | **14** | 11 | 0 | 829 | 3414 |
| cmpfit (analytic) | **14** | **13** | 0 | 1263 | 7827 |
| levmar `bc_der` | 7 | 9 | 0 | — | — |
| SciPy `trf` (analytic) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (analytic) | 9 | 7 | 0 | 1622 | — |
| Ceres (analytic) | 4 | 6 | 0 | — | — |
| [`lmdif_bc`](../src/lmdif.c) (current version) | **14** | 11 | 0 | **798** | **3412** |
| cmpfit (differences) | **14** | **13** | 0 | 1264 | 8001 |
| levmar `bc_dif` | 7 | 7 | 8 (21840 calls) | — | — |
| SciPy `trf` (`2-point`) | 10 | 7 | 0 | 1717 | — |
| SciPy `dogbox` (`2-point`) | 10 | 8 | 0 | 1653 | — |
| lmfit-py (`leastsq`) | 6 | 6 | 0 | — | — |
| Ceres (forward differences) | 4 | 6 | 8 (3667 calls) | — | — |
| *`lmder_bc` (first version)* | 12 | 10 | 0 | 1477 | — |
| *`lmstr_bc` (first version)* | 12 | 10 | 0 | 1570 | — |
| *`lmdif_bc` (first version)* | 12 | 10 | 0 | 1465 | — |

With `mode` 2, the three solvers of the current version also solve all 14 runs, at 3511, 3274 and 3502 evaluations (`lmder_bc`, `lmdif_bc`, `lmstr_bc`; lower is better), 12 of them with a stationarity of at most $`10^{-6}`$. Before the fixing rule, the totals were 5668, 5726 and 5593 in `mode` 1, and 7099, 6444 and 7078 in `mode` 2.

**Performance profiles** [[DM02]](#ref-dm02): $`\pi(r)`$ is the fraction of the 14 runs that a solver solves at a cost of at most $`r`$ times that of the cheapest successful solver in its group, with the current version of the cminpack solvers; dimensionless, higher is better.

| Analytic Jacobian, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | **0.57** | **0.93** | **1.00** | **1.00** | **1.00** |
| `lmstr_bc` | 0.50 | **0.93** | **1.00** | **1.00** | **1.00** |
| cmpfit | 0.07 | 0.50 | 0.93 | 0.93 | **1.00** |
| levmar | 0.00 | 0.00 | 0.00 | 0.07 | 0.14 |
| SciPy `trf` | 0.07 | 0.36 | 0.71 | 0.71 | 0.71 |
| SciPy `dogbox` | 0.21 | 0.50 | 0.50 | 0.64 | 0.64 |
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

**Notable cases.**
- **cminpack and cmpfit** solve all 14 runs, and no other solver does. Over the 14 runs, `lmder_bc` costs 43% of cmpfit's analytic total and `lmdif_bc` 43% of cmpfit's with differences, and every cminpack run is within a factor 2 of the cheapest solver, except propane from $`10\,x_s`$ (172 evaluations, 2.9 times SciPy `dogbox`). cmpfit is cheaper on that run and on Kojima-Shindo from $`x = 2`$; `lmder_bc` is cheaper on the other Kojima-Shindo run (55 evaluations against 65), and on the Moré-Toraldo seed 5 `lmstr_bc` is the cheapest analytic solver (931 evaluations, against 2202 for cmpfit and 1736 for SciPy `trf`). cmpfit is more often stationary to $`10^{-6}`$, because its default `ftol` is tighter ($`10^{-10}`$, instead of $`1.5 \cdot 10^{-8}`$).
- **The runs that the current version fixed** ([appendix A](#appendix-a-the-fixed-limitations)): HS25 with `mode` 1, which cmpfit, SciPy `trf` and Ceres also solve; NONSCOMP with $`n = 25`$, which only cmpfit and SciPy `dogbox` also solve, while SciPy `trf`, levmar, Ceres and lmfit-py stop far from $`x^*`$; and the Moré-Toraldo seed 5, where the current version costs 0.44 times cmpfit, against 2.5 for the first version.
- **Others:** SciPy `dogbox` fails the Moré-Toraldo seeds 2, 4 and 5; Ceres stops on its parameter tolerance at non-stationary points on GENROSEB, Kojima-Shindo and the Moré-Toraldo runs; levmar reaches its iteration limit on most runs; lmfit-py fails the Moré-Toraldo seeds 1 to 4.
- **Calls outside the box:** cminpack, cmpfit, SciPy, lmfit-py and levmar's `bc_der` never call the function outside the box; levmar's `bc_dif` and Ceres's differences do.

### 12.2 The second hard set

The 32 runs of the second hard set ([2.3](#23-test-problems-and-costs)), with the solvers, settings, platform and success criterion of [12.1](#121-the-hard-bound-constrained-problems), the best $`\|f\|`$ being taken over all solvers and both versions of cminpack. The solution check applies only where the solution is unique, so not to DECONVB, PALMER1, LINVERSE, the heart dipole set 2, EX14_1_4, 6 and 9; it is what rejects the runs that stop at $`\|f\| = 10^{-3}`$ on EX14_1_3 from the midpoint (with $`\|f(x_0)\| = 2 \cdot 10^5`$, the term $`10^{-8}(1 + \|f(x_0)\|)`$ of the $`\|f\|`$ test is $`2 \cdot 10^{-3}`$), and the runs on FJS_POWSING_B that stop 2 to 20 times $`10^{-3}`$ from $`\bar x`$.

**Summary.** The columns are those of [12.1](#121-the-hard-bound-constrained-problems), with runs of 32 (higher is better) and the cost in evaluations (lower is better) over the 12 runs that [`lmder_bc`](../src/lmder.c), [`lmstr_bc`](../src/lmstr.c), [`lmdif_bc`](../src/lmdif.c), cmpfit and both SciPy methods solve, with either Jacobian: PALMER1A, PALMER1B, the heart dipole set 2, EX14_1_4 from both starts, EX14_1_6 from the corner, EX14_1_9 from the midpoint, and FJS on Rosenbrock (two), on a vertex of Powell singular, BROWNBS_A and EXTROS_A ("—" for a solver that fails one of them). `mode` 1 unless marked. The rows of the current version are measured with the fixing rule, on the instances of the next table: the drivers of `tlmbcc` and reconstructions of the other runs, which differ from the drivers of the other rows in the instances of the FJS problems and of Mathiesen. On the drivers of the other rows and before the rule, the current version solved 21, 21 and 19 runs (`lmder_bc`, `lmstr_bc`, `lmdif_bc`) in `mode` 1 and 19, 19 and 18 in `mode` 2, ended with a stationarity of at most $`10^{-6}`$ on 21 runs (20 for `lmstr_bc` in `mode` 2), and cost 755 evaluations on the 12 common runs in `mode` 1 and 1106, 1106 and 1127 in `mode` 2.

| Solver | Solved (of 32, higher is better) | Stationarity $`\le 10^{-6}`$ (runs, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 12 common runs (evaluations, lower is better) |
|---|---|---|---|---|
| `lmder_bc` (current version) | **21** | 23 | 0 | **670** |
| `lmstr_bc` (current version) | **21** | 23 | 0 | **670** |
| cmpfit (analytic) | 20 | **28** | 0 | 838 |
| levmar `bc_der` | 18 | 18 | 0 | — |
| SciPy `trf` (analytic) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (analytic) | 20 | 19 | 0 | 1038 |
| Ceres (analytic) | 17 | 16 | 0 | — |
| `lmder_bc` (current version), `mode` 2 | 20 | 23 | 0 | 1017 |
| `lmstr_bc` (current version), `mode` 2 | 20 | 22 | 0 | 1017 |
| `lmdif_bc` (current version) | **21** | 23 | 0 | **670** |
| cmpfit (differences) | 19 | **25** | 0 | 891 |
| levmar `bc_dif` | 16 | 17 | 11 (10543 calls) | — |
| SciPy `trf` (`2-point`) | 17 | 15 | 0 | 1160 |
| SciPy `dogbox` (`2-point`) | 19 | 19 | 0 | 1061 |
| lmfit-py (`leastsq`) | 12 | 10 | 0 | — |
| Ceres (forward differences) | 17 | 16 | 15 (1292 calls) | — |
| `lmdif_bc` (current version), `mode` 2 | 20 | 22 | 0 | 1037 |
| *`lmder_bc` (first version)* | 20 | 23 | 0 | 787 |
| *`lmstr_bc` (first version)* | 20 | 23 | 0 | 787 |
| *`lmdif_bc` (first version)* | 19 | 23 | 0 | 787 |
| *`lmder_bc` (first version), `mode` 2* | 19 | 21 | 0 | 995 |
| *`lmstr_bc` (first version), `mode` 2* | 19 | 21 | 0 | 995 |
| *`lmdif_bc` (first version), `mode` 2* | 17 | 21 | 0 | 1001 |

**The fixing rule.** The same 32 runs, with the drivers of [`tlmbcc`](../examples/tlmbcc.c) for problems 18 to 24 and reconstructions of the others from appendix D.2, which differ from the drivers above in the instances of the FJS problems and of Mathiesen, and in a few costs on PALMER1 and LINVERSE; with the settings and the criterion above, against the current version before the rule. "Lost" and "gained" list runs; costs are in evaluations, over the runs that both solve (lower is better).

| Solver | Solved, before the rule (of 32, higher is better) | Solved, with the rule (of 32, higher is better) | Lost | Gained | Cost, before / with the rule (evaluations, lower is better) | Stationarity $`\le 10^{-6}`$, with the rule (runs, higher is better) |
|---|---|---|---|---|---|---|
| `lmder_bc` | 21 | 21 | — | — | 10725 / 9013 | 23 |
| `lmstr_bc` | 21 | 21 | — | — | 9628 / 7776 | 23 |
| `lmdif_bc` | 20 | 21 | — | DECONVB | 1514 / 1594 | 23 |
| `lmder_bc`, `mode` 2 | 19 | 20 | — | DECONVB | 4773 / 4642 | 23 |
| `lmstr_bc`, `mode` 2 | 19 | 20 | — | DECONVB | 4753 / 4636 | 22 |
| `lmdif_bc`, `mode` 2 | 19 | 20 | — | DECONVB | 1808 / 2092 | 22 |

On these instances, the cost on the 12 common runs of the summary was 699 evaluations before the rule for each solver in `mode` 1, and 1035, 1035 and 1055 in `mode` 2. With differences, LINVERSE costs more (387 → 503 and 420 → 730 evaluations), which accounts for the higher costs of `lmdif_bc`.

**The current version against the first.** Before the fixing rule. "Lost" and "gained" list runs; costs are in evaluations, over the runs that both versions solve (lower is better).

| Solver | Solved, first version (of 32, higher is better) | Solved, current version (of 32, higher is better) | Lost | Gained | Cost, first / current version (evaluations, lower is better) |
|---|---|---|---|---|---|
| `lmder_bc` | 20 | 21 | — | DECONVB | 6038 / 6202 |
| `lmstr_bc` | 20 | 21 | — | DECONVB | 6017 / 6196 |
| `lmdif_bc` | 19 | 19 | — | — | 1676 / 1586 |
| `lmder_bc`, `mode` 2 | 19 | 19 | — | — | 4939 / 4854 |
| `lmstr_bc`, `mode` 2 | 19 | 19 | — | — | 4905 / 4854 |
| `lmdif_bc`, `mode` 2 | 17 | 18 | — | LINVERSE | 1280 / 1404 |

**Notable cases.**
- **No solver solves 6 runs**: the heart dipole sets 3 to 5, EX14_1_7 from the midpoint and EX14_1_8 from both starts. On them, every solver stops at the same kind of stationary point, a local minimizer on a bound or in another basin: these runs measure which basin a solver lands in. Only cmpfit with an analytic Jacobian solves FJS_POWSING_B: every solver reaches $`\|f(\bar x)\|`$, but the others stop 2 to 20 times $`10^{-3}`$ from $`\bar x`$, as on Powell singular without bounds, at a stationarity of $`10^{-6}`$ to $`8 \cdot 10^{-5}`$, while cmpfit's tighter `ftol` takes it to $`10^{-15}`$. Only levmar solves PALMER1 (59946 evaluations), and only SciPy `dogbox` PALMER7A, a flat valley.
- **The current version against the first,** before the fixing rule and on the drivers of the other rows: no run is lost, and the costs are about the same. The gain on DECONVB was that of one run before the fixing rule, which solves it from the 44 starts of [appendix A](#appendix-a-the-fixed-limitations) and gains it in four more runs here. `lmder_bc` has two runs fewer with a stationarity of at most $`10^{-6}`$: it ends less stationary on FJS_EXTROS_A ($`10^{-4}`$ instead of 0, the `ftol` stop of [section 7](#7-current-limitations)), PALMER1A and EX14_1_8 from the midpoint, and more on PALMER1B.
- **Against cmpfit:** before the fixing rule; with an analytic Jacobian, the current version solves DECONVB (cmpfit stops at its iteration limit, $`\|f\| = 7 \cdot 10^{-6}`$), PALMER5B (its iteration limit, stationarity 0.4) and LINVERSE (cmpfit: $`\|f\| = 2.685`$, stationarity 0.3), and cmpfit solves EX14_1_3 from the corner, where cminpack stops at the local minimizer of problem 23, and FJS_POWSING_B. With differences, `lmdif_bc` solves LINVERSE and FJS on the helical valley, and cmpfit EX14_1_3 from the corner and DECONVB, where `lmdif_bc` made an `xtol` stop at $`\|f\| = 1.2 \cdot 10^{-6}`$, which the fixing rule turns into a solved run ($`\|f\| = 5.5 \cdot 10^{-9}`$ in 234 evaluations). cmpfit is more often stationary to $`10^{-6}`$, because of its tighter `ftol`. On the other runs, both solve or both stop in the same basin.
- **Calls outside the box:** cminpack, cmpfit, SciPy, lmfit-py and levmar's `bc_der` never call the function outside the box; levmar's `bc_dif` and Ceres's differences do.

### 12.3 The easier problems, with an early first version

The 15 problems then in [`tlmbcc`](../examples/tlmbcc.c) part 2 and the 24 MGH problems of part 4, without Bard and Osborne 1, which have no minimizer in the box: 37 problems, on Ubuntu x86_64 with gcc 13.3 `-O3`, in double precision, with an early first version, before the first-iteration scaling rule of [5.7](#57-the-scaling) and the fix of the difference retry of [5.8](#58-finite-differences-lmdif_bc) (the comparison with the largest residual). The success criterion has no solution check (only $`x`$ in the box, $`\|f\|`$ within a relative $`10^{-6}`$ of the best, and stationarity at most $`10^{-3}`$). The platform differs from that of [12.1](#121-the-hard-bound-constrained-problems), so the costs of the two are not comparable.

| Solver (cminpack: early first version) | Solved (problems of 37, higher is better) | Stationarity $`\le 10^{-6}`$ (problems, higher is better) | Runs calling outside the box (calls; lower is better) | Cost on the 17 problems all solve (evaluations, lower is better) |
|---|---|---|---|---|
| [`lmder_bc`](../src/lmder.c) | **36** | 29 | 0 | 2237 |
| [`lmstr_bc`](../src/lmstr.c) | **36** | 29 | 0 | 2239 |
| cmpfit (analytic) | 35 | **31** | 0 | 2655 |
| levmar `bc_der` | 26 | 25 | 0 | 223908 |
| SciPy `trf` (analytic) | 35 | 26 | 0 | 2534 |
| SciPy `dogbox` (analytic) | 35 | 26 | 0 | **2032** |
| [`lmdif_bc`](../src/lmdif.c) | 32 (35 after the retry fix) | 24 | 0 | 2257 |
| cmpfit (differences) | 29 | 24 | 1 (5 calls) | 2381 |
| levmar `bc_dif` | 26 | 19 | **15 (11456 calls)** | 140850 |
| SciPy `trf` (`2-point`) | 35 | 26 | 0 | 2534 |
| SciPy `dogbox` (`2-point`) | 35 | 27 | 0 | **2032** |

$`\pi(r)`$ as in [12.1](#121-the-hard-bound-constrained-problems), over the 37 problems (dimensionless, higher is better):

| Analytic Jacobian, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | 0.30 | **0.86** | **0.92** | **0.97** | **0.97** |
| `lmstr_bc` | 0.35 | **0.86** | **0.92** | **0.97** | **0.97** |
| cmpfit | 0.03 | 0.76 | **0.92** | 0.95 | 0.95 |
| levmar | 0.08 | 0.14 | 0.27 | 0.27 | 0.27 |
| SciPy `trf` | 0.16 | 0.57 | 0.84 | 0.86 | 0.95 |
| SciPy `dogbox` | **0.43** | 0.81 | 0.89 | 0.92 | 0.92 |

| Finite differences, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` (before the retry fix) | 0.38 | 0.76 | 0.84 | 0.86 | 0.86 |
| cmpfit | 0.14 | 0.68 | 0.78 | 0.78 | 0.78 |
| levmar | 0.03 | 0.11 | 0.16 | 0.19 | 0.19 |
| SciPy `trf` | 0.19 | 0.68 | 0.86 | 0.86 | **0.95** |
| SciPy `dogbox` | **0.41** | **0.84** | **0.89** | **0.92** | 0.92 |

**Notable cases.**
- SciPy `dogbox` is the cheapest solver more often, and cheapest in total; for example, combustion costs it 170 evaluations, against 520 for `lmder_bc` and `lmstr_bc`, and Meyer 24 against 133 for `lmder_bc`. cmpfit is cheaper on HATFLDB (45 against 87).
- On Brown almost-linear with $`n = 40`$ and a bound, `lmder_bc`, `lmstr_bc` and cmpfit (analytic) stop near $`\|f\| = 1`$, in a different basin, while `lmdif_bc` and SciPy reach 0.2529.
- With a bound $`100\,\varepsilon`$ from the start (problem 9), cmpfit and SciPy `dogbox` stay at the start; cminpack and `trf` converge. On the linear function with $`x_1 \ge 0`$ (problem 11), cmpfit with differences stops at the wrong point that `tlmbcc` part 3 tests.
- SciPy rejects $`\ell_j = u_j`$, so it fails the problem with a fixed variable. levmar hits its iteration limit on 10 problems.

## 13. Decisions

1. **Names:** [`lmder_bc`](../src/lmder.c), [`lmdif_bc`](../src/lmdif.c), [`lmstr_bc`](../src/lmstr.c) ("bound-constrained"), with the short forms [`lmder1_bc`](../src/lmder1.c), [`lmdif1_bc`](../src/lmdif1.c) and [`lmstr1_bc`](../src/lmstr1.c), fixed before any release.
2. **`lmstr_bc` is included**, since freezing carries over to its triangular factor ([5.9](#59-lmstr_bc)).
3. **Argument order:** the bounds right after `x`, and `wab` at the end ([section 8](#8-c-api)).
4. **A starting point outside the box is an error** (`info` 0, no call), as in SciPy's `least_squares` ([L901-902](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/least_squares.py#L901-L902)); clamping it silently would hide bugs in the caller. levmar projects it with a warning (`lmbc_core.c` line 516), and SciPy's `trf` moves points within $`10^{-10}`$ of a bound inside ([`make_strictly_feasible`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L440-L464)).
5. **Fixed variables** ($`\ell_j = u_j`$) are allowed, unlike in SciPy, and cost no evaluation in `lmdif_bc` ([5.8](#58-finite-differences-lmdif_bc)).
6. **No bounds for the equation solvers [`hybrd`](../src/hybrd.c) and [`hybrj`](../src/hybrj.c):** a root may not exist inside the box, and `lmder_bc` can be used on the equations instead.
7. **No f2c versions** ([section 10](#10-where-the-code-is)).
8. **cmpfit's predicted-reduction error** was reported upstream, with a proposed fix ([section 3.1](#31-cmpfits-method)).
9. **The repair, not dropping the active-bound condition** of the safeguard, which would cost H6 ([5.5](#55-the-safeguard-the-cauchy-step); [appendix C](#appendix-c-tried-and-dropped)).
10. **The backtracking Cauchy point, not CGT88a's generalized Cauchy point**, for now: the generalized point remains an open question.
11. **A non-finite Jacobian column stops the solver, also on a bound** (`info` 0), rather than freezing the variable ([section 8](#8-c-api)): freezing would help only an infinite slope pointing out of the box, `lmstr_bc` would need the gradient computed from the rows, since one infinite entry makes $`R`$ NaN, a non-finite Jacobian from a bug would be reported as a converged run, and the theorem of [6.3](#63-what-the-proof-gives) assumes $`f`$ continuously differentiable ([appendix C](#appendix-c-tried-and-dropped)).
12. **MINPACK's radius rule is kept** in the middle band ([section 7](#7-current-limitations)).
13. **The fixing rule, not zeroing alone:** a variable on a bound that the LM step moves outward is fixed there and the LM step of the others recomputed ([5.3](#53-shortening-and-snapping)), rather than only zeroing its component; fixing only the variable that blocks the step, or both, cost more runs elsewhere ([appendix C](#appendix-c-tried-and-dropped)).

## 14. Open questions and future work

- **Non-finite values** are handled: the C solvers stop with `info` = 0 on a non-finite function value at the start or a non-finite Jacobian (with a zero residual, they return its usual code), and treat a non-finite value at a trial point as a failed step; the f2c versions, like FORTRAN MINPACK, do not check.
- **Huge Jacobians on a face:** the stops at a wrong point that remain with the huge Jacobian of HATFLDB, mostly with `mode` 1 ([section 7](#7-current-limitations)). Trust regions that see the distance to a bound, as the affine scaling of trust-region reflective methods [[BCL99]](#ref-bcl99) does, were tried against the x87 stop and dropped ([appendix C](#appendix-c-tried-and-dropped)).
- **Blocked steps:** a treatment of the blocked steps, still scaled as a whole by $`\alpha`$ ([section 7](#7-current-limitations)), that keeps away from the zigzag next to a bound that $`\Delta_L`$ prevents on HATFLDB (putting the blocking variables on their bound and projecting $`x + p`$ onto the box were tried and dropped, [appendix C](#appendix-c-tried-and-dropped)). Fixing the blocking variable as well as those that the step moves outward was cheaper still on the hard set, but changed the basin of many MGH runs ([appendix C](#appendix-c-tried-and-dropped)).
- **Basin-dependent runs:** on the heart dipole sets 3 to 5 and EX14_1_7 and _8, every solver of the comparison stops at a local minimizer or another stationary point, and on EX14_1_3 from the corner cminpack does where cmpfit and SciPy find the root; whether a different choice of step at the first iterations would reach the solution, without a global method, is open.
- **The generalized Cauchy point** of [[CGT88a]](#ref-cgt88a), the exact first minimizer of the model along the projected path, instead of backtracking. It is cheap for bounds ([[CGT00]](#ref-cgt00), section 17.3), is what LANCELOT does, and would let identification rest on Theorem 14 of [[CGT88a]](#ref-cgt88a). With the repair, it solved 705 runs of the MGH probe, against 665 (higher is better), but it costs a breakpoint search (about 80 lines), was 8% to 38% dearer on the hard set with `mode` 1, and has a regression on Meyer with `mode` 2 to be understood first (measured on the hard set and the MGH probe).
- **A proof of identification** of the active bounds for this Cauchy point and radius rule, for example through [[BMT90]](#ref-bmt90), Theorem 7.2.
- **Where cminpack is slower** than SciPy's `dogbox` on the easier problems ([12.3](#123-the-easier-problems-with-an-early-first-version)), for example on combustion and Meyer.

## 15. References

### Methods and software

- <a id="ref-bcl99"></a>**[BCL99]** M. A. Branch, T. F. Coleman, Y. Li, "A subspace, interior, and conjugate gradient method for large-scale bound-constrained minimization problems", SIAM J. Sci. Comput. 21(1), 1-23, 1999 (SciPy's `trf`). https://doi.org/10.1137/S1064827595289108
- <a id="ref-ceres"></a>**[Ceres]** Ceres Solver, http://ceres-solver.org/. Bounds handling in [`internal/ceres/trust_region_minimizer.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/trust_region_minimizer.cc#L589-L596) (commit `5858496`).
- <a id="ref-ceres187"></a>**[Ceres187]** Ceres Solver issue 187, "Bounds constrained optimization algorithm is not correct", opened 2015, open as of 2026: https://github.com/ceres-solver/ceres-solver/issues/187
- <a id="ref-cmpfit"></a>**[cmpfit]** C. B. Markwardt, cmpfit (MPFIT in C), https://pages.physics.wisc.edu/~craigm/idl/cmpfit.html. The code was read in [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) of the mirror https://github.com/acinostroza/cmpfit at commit [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c).
- <a id="ref-cmpfit1"></a>**[cmpfit1]** cmpfit mirror issue 1, "Predicted reduction is too small after a step is shortened at a parameter limit", 2026: https://github.com/acinostroza/cmpfit/issues/1
- <a id="ref-galahad"></a>**[GALAHAD]** GALAHAD, including LANCELOT B: https://www.galahad.rl.ac.uk/
- <a id="ref-gsl"></a>**[GSL]** GNU Scientific Library, "Nonlinear Least-Squares Fitting": https://www.gnu.org/software/gsl/doc/html/nls.html
- <a id="ref-kyf04"></a>**[KYF04]** C. Kanzow, N. Yamashita, M. Fukushima, "Levenberg-Marquardt methods with strong local convergence properties for solving nonlinear equations with convex constraints", J. Comput. Appl. Math. 172, 375-397, 2004. https://doi.org/10.1016/j.cam.2004.02.013. It was published again by mistake in volume 173; the erratum (vol. 177, p. 241, 2005, https://doi.org/10.1016/j.cam.2004.12.022) says to cite volume 172.
- <a id="ref-levmar"></a>**[levmar]** M. I. A. Lourakis, levmar 2.6, https://users.ics.forth.gr/~lourakis/levmar/ (tarball [`levmar-2.6.tgz`](https://users.ics.forth.gr/~lourakis/levmar/levmar-2.6.tgz)). The bounded solver is in `lmbc_core.c`, and the test problems are in `lmdemo.c`.
- <a id="ref-lmfit"></a>**[lmfit]** lmfit's constraint hint, archived: https://web.archive.org/web/20190204223728/http://apps.jcns.fz-juelich.de/doku/sc/lmfit:constraints
- <a id="ref-lmfit-py"></a>**[lmfit-py]** lmfit-py, "Bounds implementation": https://lmfit.github.io/lmfit-py/bounds.html
- <a id="ref-lm99"></a>**[LM99]** C.-J. Lin, J. J. Moré, "Newton's method for large bound-constrained optimization problems", SIAM J. Optim. 9(4), 1100-1127, 1999 (TRON). https://doi.org/10.1137/S1052623498345075
- <a id="ref-mar09"></a>**[Mar09]** C. B. Markwardt, "Non-linear least squares fitting in IDL with MPFIT", ASP Conference Series 411, 251, 2009. https://arxiv.org/abs/0902.2850
- <a id="ref-nie99"></a>**[Nie99]** H. B. Nielsen, "Damping parameter in Marquardt's method", technical report IMM-REP-1999-05, Technical University of Denmark, 1999. http://www2.imm.dtu.dk/documents/ftp/tr99/tr05_99.pdf
- <a id="ref-scipy"></a>**[SciPy]** SciPy `least_squares`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html
- <a id="ref-tgt07"></a>**[TGT07]** A. Tröltzsch, S. Gratton, Ph. L. Toint, "Benchmarking of bound-constrained optimization software", CERFACS working note WN/PA/07/143, 2007. https://www.cerfacs.fr/algor/reports/2007/WN_PA_07_143.pdf
- <a id="ref-ts12"></a>**[TS12]** M. K. Transtrum, J. P. Sethna, "Improvements to the Levenberg-Marquardt algorithm for nonlinear least-squares minimization", 2012. https://arxiv.org/abs/1201.5885
- <a id="ref-vl04"></a>**[VL04]** C. Voglis, I. E. Lagaris, "A rectangular trust region dogleg approach for unconstrained and bound constrained nonlinear optimization", WSEAS International Conference on Applied Mathematics, 2004 (SciPy's `dogbox`; no DOI). https://www.cs.uoi.gr/~lagaris/papers/PREPRINTS/dogbox.pdf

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

- <a id="ref-acmx92"></a>**[ACMX92]** B. M. Averick, R. G. Carter, J. J. Moré, G.-L. Xue, "The MINPACK-2 test problem collection", Argonne National Laboratory, ANL/MCS-TM-150 (Revised), 1992 (preprint MCS-P153-0692); section 2.6, the human heart dipole, and sections 2.7 and 2.8, the combustion of propane. https://doi.org/10.2172/79972. The Fortran code is at https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/ ([`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f), [`dcpffj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcpffj.f) and [`dcprfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dcprfj.f); [`dhhdfj.f`](https://ftp.mcs.anl.gov/pub/MINPACK-2/tprobs/dhhdfj.f) was read from the Internet Archive's copy, the server returning errors when the problems were transcribed).
- <a id="ref-cgt88b"></a>**[CGT88b]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Testing a class of methods for solving minimization problems with simple bounds on the variables", Math. Comp. 50(182), 399-430, 1988. https://doi.org/10.1090/S0025-5718-1988-0929544-3
- <a id="ref-df95"></a>**[DF95]** S. P. Dirkse, M. C. Ferris, "MCPLIB: a collection of nonlinear mixed complementarity problems", Optim. Methods Softw. 5(4), 319-345, 1995. https://doi.org/10.1080/10556789508805619. The GAMS files are at ftp://ftp.cs.wisc.edu/math-prog/mcplib/gams/ (`mathinum.gms`).
- <a id="ref-dm02"></a>**[DM02]** E. D. Dolan, J. J. Moré, "Benchmarking optimization software with performance profiles", Math. Programming 91, 201-213, 2002. https://doi.org/10.1007/s101070100263
- <a id="ref-dstvb18"></a>**[dSTVB18]** D. di Serafino, G. Toraldo, M. Viola, J. Barlow, "A two-phase gradient method for quadratic programming problems with a single linear constraint and bounds on the variables", SIAM J. Optim. 28(4), 2809-2838, 2018; section 5.1 spells out the generator of [[MT89]](#ref-mt89). https://doi.org/10.1137/17M1128538, https://arxiv.org/abs/1705.01797
- <a id="ref-fjs97"></a>**[FJS97]** F. Facchinei, J. Júdice, J. Soares, "Generating box-constrained optimization problems", ACM Trans. Math. Software 23(3), 443-447, 1997, https://doi.org/10.1145/275323.275331; and "Algorithm 774: FORTRAN subroutines for generating box-constrained optimization problems", ibid., 448-450, https://doi.org/10.1145/275323.275332
- <a id="ref-fp99"></a>**[FP99]** C. A. Floudas, P. M. Pardalos et al., *Handbook of Test Problems in Local and Global Optimization*, Kluwer, 1999. https://doi.org/10.1007/978-1-4757-3040-1
- <a id="ref-got15"></a>**[GOT15]** N. I. M. Gould, D. Orban, Ph. L. Toint, "CUTEst: a constrained and unconstrained testing environment with safe threads for mathematical optimization", Comput. Optim. Appl. 60, 545-557, 2015 (HATFLDB, HATFLDC). https://doi.org/10.1007/s10589-014-9687-3
- <a id="ref-hs81"></a>**[HS81]** W. Hock, K. Schittkowski, *Test Examples for Nonlinear Programming Codes*, Lecture Notes in Economics and Mathematical Systems 187, Springer, 1981. https://doi.org/10.1007/978-3-642-48320-2
- <a id="ref-kp07"></a>**[KP07]** C. Kanzow, S. Petra, "Projected filter trust region methods for a semismooth least squares formulation of mixed complementarity problems", Optim. Methods Softw. 22(5), 713-735, 2007. https://doi.org/10.1080/10556780701296455
- <a id="ref-ks86"></a>**[KS86]** M. Kojima, S. Shindo, "Extension of Newton and quasi-Newton methods to systems of PC¹ equations", J. Oper. Res. Soc. Japan 29(4), 352-375, 1986; problem 1, p. 369. https://doi.org/10.15807/jorsj.29.352
- <a id="ref-les91"></a>**[Les91]** M. Lescrenier, "Convergence of trust region algorithms for optimization with bounds when strict complementarity does not hold", SIAM J. Numer. Anal. 28(2), 476-495, 1991 (NONSCOMP). https://doi.org/10.1137/0728026
- <a id="ref-mat87"></a>**[Mat87]** L. Mathiesen, "An algorithm based on a sequence of linear complementarity problems applied to a Walrasian equilibrium model: an example", Math. Programming 37, 1-18, 1987. https://doi.org/10.1007/BF02591680
- <a id="ref-mgh81"></a>**[MGH81]** J. J. Moré, B. S. Garbow, K. E. Hillstrom, "Testing unconstrained optimization software", ACM Trans. Math. Software 7(1), 17-41, 1981 (the problems in cminpack's [`examples/ssqfcn.c`](../examples/ssqfcn.c) and [`examples/vecfcn.c`](../examples/vecfcn.c)). https://doi.org/10.1145/355934.355936
- <a id="ref-minlplib"></a>**[MINLPLib]** MINLPLib, a library of mixed-integer and continuous nonlinear programming instances, https://www.minlplib.org/ (`ex14_1_3.gms` and its solution file `ex14_1_3.p1.sol`).
- <a id="ref-mt89"></a>**[MT89]** J. J. Moré, G. Toraldo, "Algorithms for bound constrained quadratic programming problems", Numer. Math. 55, 377-400, 1989. https://doi.org/10.1007/BF01396045
- <a id="ref-nas84"></a>**[Nas84]** S. G. Nash, "Newton-type minimization via the Lanczos method", SIAM J. Numer. Anal. 21(4), 770-788, 1984 (GENROSEB). https://doi.org/10.1137/0721052
- <a id="ref-pm88"></a>**[PM88]** S. K. Park, K. W. Miller, "Random number generators: good ones are hard to find", Commun. ACM 31(10), 1192-1201, 1988. https://doi.org/10.1145/63039.63042
- <a id="ref-scipy-tests"></a>**[SciPy-tests]** SciPy's tests, [`scipy/optimize/tests/test_least_squares.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/tests/test_least_squares.py) (commit `e40beba`).
- <a id="ref-sif"></a>**[SIF]** The CUTEst SIF test problems, https://github.com/ralna/sif at commit [`5458867`](https://github.com/ralna/sif/tree/54588673de0b7105a0e78d432a767236cbfd27a4): [`HATFLDB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDB.SIF), [`HATFLDC.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HATFLDC.SIF), [`NONSCOMP.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/NONSCOMP.SIF), [`GENROSEB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/GENROSEB.SIF), [`HS25.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/HS25.SIF), [`DECONVB.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/DECONVB.SIF), [`LINVERSE.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/LINVERSE.SIF) and [`PALMER1.SIF`](https://github.com/ralna/sif/blob/54588673de0b7105a0e78d432a767236cbfd27a4/PALMER1.SIF). The first five were read from the original Bitbucket workspace, now deactivated, and the other three from this mirror.

## Appendix A. The fixed limitations

Five limitations of the first version ([section 1](#1-introduction)) were found with the problems of [2.3](#23-test-problems-and-costs), traced, and fixed by the current version, the last one by the fixing rule of [5.3](#53-shortening-and-snapping). The first version is the method of [section 5](#5-the-method) without the repair, $`\Delta_L`$, the rescaling of the radii, the `xtol` test of [5.7](#57-the-scaling), the scale-back and the last try (the two safeguards that the proof needs): its safeguard rejected every step that moved off a bound active at the Cauchy point. The table gives, for the runs of [`tlmbcc`](../examples/tlmbcc.c) that showed them, the result of each version, in calls (lower is better), in double precision with Apple clang on arm64. The first-version cells of the HATFLDB rows were measured on an early first version, and those of the DECONVB rows on the current version before the fixing rule.

| Limitation | Run | Solver | First version (calls, lower is better) | Current version (calls, lower is better) |
|---|---|---|---|---|
| slow progress next to a bound | HATFLDB from $`x_2 = 0`$ | [`lmder1_bc`](../src/lmder1.c) | 999, `maxfev`, far from the solution | 41 |
| | | [`lmdif1_bc`](../src/lmdif1.c) | 1001, `maxfev` | 101 |
| | | [`lmstr1_bc`](../src/lmstr1.c) | 2496, `maxfev` | 101 |
| | Moré-Toraldo seed 5 | `lmder1_bc` | 359 | 63 |
| | | `lmdif1_bc` | 5891 (of 6200 allowed) | 962 |
| false stop at the start | HATFLDB with the huge Jacobian, from $`x_3 = x_4 = 0`$ | `lmder1_bc` | 3, `info` 2 at the start | 99 |
| | | `lmstr1_bc` | 6, `info` 2 at the start | 243 |
| | | [`lmder_bc`](../src/lmder.c), `mode` 2 | 3, `info` 2 at the start | 41 |
| stall in a curved valley | NONSCOMP, $`n = 25`$ | `lmder1_bc` | 5188, `maxfev`, far from the solution | 23 |
| | | `lmdif1_bc`, `lmstr1_bc` | `maxfev`, far from the solution | 287 each |
| | NONSCOMP, $`n = 10`$ | `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc` | 254 / 1362 / 1362 | 25 / 144 / 133 |
| false stop from a flat start | HS25, `mode` 1 | `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc` | 7 / 13 / 301, `info` 2 at a wrong point | 42 / 80 / 1904 |
| slow progress stopped by `ftol` | DECONVB from the SIF start | `lmdif1_bc` | 1743, $`\|f\| = 1.2 \cdot 10^{-6}`$ | 234, $`\|f\| = 5.5 \cdot 10^{-9}`$ |
| | DECONVB from the SIF start, `mode` 2 | `lmder_bc` / [`lmdif_bc`](../src/lmdif.c) / [`lmstr_bc`](../src/lmstr.c) | 82 / 2360 / 2396, $`\|f\| = 0.058`$ / 0.052 / 0.058 | 131 / 379 / 2029, $`\|f\| \le 1.4 \cdot 10^{-9}`$ |

On 96 runs of HATFLDB measured while the current version was designed (4 derivative caps, 4 starts, 3 solvers, 2 modes), the first version solved 74 and the current version all 96.

**Slow progress next to a bound.** When a variable is close to a bound but neither on it (so not snapped) nor frozen, the LM step can point outward in that variable, and the whole step is scaled by a small $`\alpha`$. The variable is then on its bound; at the next iteration, zeroing the outward component can leave a step that increases the model, so the safeguard takes the Cauchy step, which moves the variable off the bound again. The iteration zigzags with tiny steps, while the radius does not bind: on HATFLDB from $`x_2 = 0`$, $`x_2`$ alternated between $`0.8`$ and $`0.8 - 2.3 \cdot 10^{-6}`$, the LM step was scaled by $`\alpha \approx 3 \cdot 10^{-5}`$, and the radius, about 640, never bound. On the Moré-Toraldo seed 5, 176 of the 178 steps of `lmder1_bc` were shortened, and 139 replaced by the Cauchy step, so the iteration was mostly projected steepest descent; `lmdif1_bc` reached `maxfev` with some compilers and builds. The cause was the whole-step scaling, inherited from cmpfit, with a radius that stays large after a shortened step, so that the next LM steps are cut again, and the rejection of every step that left a bound active at the Cauchy point. The repair keeps most of those steps, and $`\Delta_L`$ makes the next LM steps short enough to fit in the box; the whole-step rule is unchanged.

**A false stop at the start, with a huge Jacobian on a face.** From $`x_3 = x_4 = 0`$ with the derivative capped at $`\varepsilon^2`$, $`x_4`$ is on its bound with $`g_4 = 0`$, so it is not frozen, and the Cauchy point leaves it on the bound. The LM step moved $`x_4`$ by about $`10^{-30}`$, so it dropped a bound active at the Cauchy point, and the safeguard rejected it, although its model decrease was about 160 times that of the Cauchy step. The Cauchy step needed 52 to 55 halvings, since $`d_3 = 1`$ under a column of norm about $`10^{15}`$, and moved $`x_3`$ by $`3 \cdot 10^{-16}`$ only; the poor-step rule then made $`\Delta`$ of order $`10^{-15}`$, and the `xtol` test stopped the solver. The repair puts $`x_4`$ back on its bound and keeps the rest of the LM step.

**A stall in a curved valley.** NONSCOMP with $`n = 25`$, from $`x = 3`$: the three solvers reached `maxfev` with all residuals tiny ($`\|f\| = 5.3 \cdot 10^{-9}`$) but far from the solution along the valley $`x_i = x_{i-1}^2`$, with no variable on a bound. In the stall, every step was a full LM step with $`\lambda = 5.4 \cdot 10^{-13}`$, $`\|Dp\| = 0.93\,\Delta`$ and $`\rho = 0.595`$, so MINPACK kept $`\Delta = 9.5 \cdot 10^{-5}`$; the unbounded [`lmder1`](../src/lmder1.c), started from the stalled point, stalls the same way, so the stall is MINPACK's radius rule along a nearly null direction of $`J`$ (whose condition number is about $`2^{24}`$). The bounds only led the iterates there: the first steps were cut by the bound $`x_{25} \ge 1`$ ($`\alpha = 3 \cdot 10^{-4}`$, then $`2 \cdot 10^{-3}`$) and replaced by Cauchy steps. With $`\Delta_L`$, the steps after the first shortened ones fit in the box, and the iterates no longer enter the valley; MINPACK's stall itself remains ([section 7](#7-current-limitations)).

**A false stop from a flat start.** HS25 from $`(100, 12.5, 3)`$ with `mode` 1: the three solvers stopped with `info` 2 at $`(100, 25.6, 2.828)`$, where $`\|f\| = 3.52`$ and the stationarity measure is 0.43 (the unbounded `lmder1` stops at a wrong point too). The flat residuals give $`x_2`$ and $`x_3`$ scales of about $`8 \cdot 10^{-10}`$ and $`9 \cdot 10^{-9}`$, while $`x_1`$, on its bound, has the provisional scale 1. After a full Gauss-Newton step, MINPACK's rule set $`\Delta = 2\|Ds\| = 3.7 \cdot 10^{-8}`$, while $`\|Dx\| = 100`$ came from the provisional scale of $`x_1`$, and the `xtol` test stopped the solver. The rescaling of the radii and the `xtol` test that leaves out the provisional scales ([5.7](#57-the-scaling)) address the two factors; each alone is not enough (measured while the current version was designed). cmpfit's tolerances of $`10^{-10}`$, or `mode` 2, also avoid this stop.

**Slow progress stopped by `ftol` on DECONVB.** On DECONVB (problem 18), whether the current version before the fixing rule reached the zero residual, to $`\|f\| \le 1.2 \cdot 10^{-7}`$ (about $`10^{-8}(1 + \|f(x_0)\|)`$ with $`\|f(x_0)\| = 10.5`$, the success threshold of the comparisons on this problem), depended on the rounding errors along the path: one build reached it from the SIF start and another did not, and multiply-add contraction in the residual function alone changed the outcome. The table therefore counts the outcomes over 44 starts a rounding error apart.

| Solver, contraction | Solved, first / before the rule / current (of 44, higher is better) | $`\|f\| > 10^{-5}`$, same order (of 44, lower is better) | Median $`\|f\|`$, same order (lower is better) | Median calls, before the rule / current (lower is better) |
|---|---|---|---|---|
| [`lmder1_bc`](../src/lmder1.c), on | 0 / 11 / 44 | 0 / 10 / 0 | $`1.8 \cdot 10^{-6}`$ / $`6.5 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 755 / 61 |
| `lmder1_bc`, off | 0 / 5 / 44 | 0 / 15 / 0 | $`1.8 \cdot 10^{-6}`$ / $`8.7 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 644 / 64 |
| [`lmstr1_bc`](../src/lmstr1.c), on | 3 / 14 / 44 | 0 / 6 / 0 | $`1.7 \cdot 10^{-6}`$ / $`5.2 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 14379 / 1513 |
| `lmstr1_bc`, off | 0 / 17 / 44 | 0 / 9 / 0 | $`1.7 \cdot 10^{-6}`$ / $`4.9 \cdot 10^{-7}`$ / $`4.4 \cdot 10^{-10}`$ | 20594 / 1719 |
| [`lmdif1_bc`](../src/lmdif1.c), on | 2 / 2 / 44 | 15 / 27 / 0 | $`2.6 \cdot 10^{-6}`$ / $`2.3 \cdot 10^{-5}`$ / $`4.6 \cdot 10^{-9}`$ | 4419 / 229 |
| `lmdif1_bc`, off | 5 / 2 / 44 | 8 / 36 / 0 | $`2.5 \cdot 10^{-6}`$ / $`4.3 \cdot 10^{-5}`$ / $`3.1 \cdot 10^{-9}`$ | 4873 / 543 |

*Protocol:* each start is the SIF start with one of its 11 variables $`s_i`$ multiplied by $`1 - k\varepsilon`$, $`k = 1, \dots, 4`$ (the SIF start itself is not among them); short forms, `tol` $`= \sqrt\varepsilon`$, double precision, Apple clang `-O3` on arm64, the library and the residuals compiled with the default contraction ("on") or `-ffp-contract=off` ("off", the path of gcc without contraction); the three versions run with the same program. Counts are runs of 44; $`\|f\|`$ is the final residual norm; calls are calls of the user function, Jacobian calls included, one per Jacobian row for `lmstr1_bc` (the first version's calls were counted otherwise, and are left out). The current version also solves DECONVB from the 44 starts with each solver with the x87 long double (median calls 70, 1615 and 1028 for `lmder1_bc`, `lmstr1_bc` and `lmdif1_bc`) and with BLAS and LAPACK (Accelerate, contraction on), where the version before the rule solved 8, 13 and 0 of 44.

Before the fixing rule, the runs that stopped short all ended in the same regime. $`\rho`$ was typically about 1, so the model was accurate, but the steps cycled. A few LM steps, each doubling $`\Delta_L`$, reached a point where a variable on its bound was no longer frozen ($`-g`$ pushed it inward) but the LM step moved it outward. Its component was zeroed, the zeroed step failed the safeguard, and the Cauchy step that replaced it ($`\|Ds\| \approx 4 \cdot 10^{-8}`$) left another variable about $`4 \cdot 10^{-10}`$ from its bound; the next LM steps were blocked there ($`\alpha \approx 2 \cdot 10^{-5}`$), each of these short steps halved $`\Delta_L`$ by the rule $`\Delta_L^+ = \max(2\|Ds\|, \Delta_L/2)`$ of [5.6](#56-the-trust-region-radii), and the `ftol` test stopped the iteration when the predicted reduction of one of them fell below it. This is the zigzag next to a bound above, made rarer by $`\Delta_L`$ but not removed. The stops were not local minimizers, and the cause was not the rank deficiency of $`J`$ on the solution manifold: without bounds, [`lmder1`](../src/lmder1.c), [`lmdif1`](../src/lmdif1.c) and [`lmstr1`](../src/lmstr1.c) solve all 44 starts. The fixing rule removes the zeroed LM steps at their source: the recomputed step is an LM step on the face, which passes the safeguard, so the tiny Cauchy steps and the blocked steps that followed them no longer occur.

## Appendix B. Measurements behind the method

**The Cauchy search.** The halvings were counted with an instrumented copy of the library (not in the repository), before the last try was added, and the effect of the last try afterwards. In the table, counts are numbers of runs or of searches; no direction is better.

| Set (runs) | Cauchy searches (count) | Runs where the 60 halvings ran out (count) | Where | Last-try successes (of the searches that ran out) |
|---|---|---|---|---|
| hard set (84) | 1622 | 6 | only in the last two steps of a run | 4 of 109, over both sets |
| MGH probe (774) | 42394 | 43 | only in the last two steps of a run, except 4 runs on Bard (MGH 8, $`n = 3`$, a bound on $`x_1`$, no minimizer in the box), 15 to 17 times each, as in the first version | |

The most halvings in a solved run were 56, on Kojima-Shindo from $`(1, 0, 0, 1)`$ with [`lmder_bc`](../src/lmder.c). The last try changed no result on the hard set or the MGH probe. In [`tlmbcc`](../examples/tlmbcc.c), it fires 19 times in double precision and 82 times with the x87 long double, and changes 2 runs in double precision (HATFLDB with the huge Jacobian, [`lmstr1_bc`](../src/lmstr1.c) from $`x_2 = 0`$ and [`lmstr_bc`](../src/lmstr.c) with `mode` 2 from there: 342 → 312 and 96 → 90 calls) and 7 with the x87 long double (HATFLDB with the huge Jacobian, and Kojima-Shindo from $`x = 2`$ with [`lmder1_bc`](../src/lmder1.c), 25 → 81 calls); all still pass. At a converged point, the last try can find a decrease at rounding level and so delay the final stop. The scale-back of [5.3](#53-shortening-and-snapping) never fired in these tests, and the largest $`\|Ds\|/\Delta`$ of a repaired step was 1.093, against the bound 1.49.

**The repair on the Moré-Toraldo seed 5** (`lmder_bc`, `mode` 1). Counts of steps, out of the run's steps; lower is better for the Cauchy replacements, and the cost is in evaluations, lower is better. Freezing already zeroes the steps that the gradient pushes out of the box, so the old rule rejected an LM step only through a variable on a bound with $`g_j = 0`$, or a variable off its bound that the Cauchy path reaches and the LM step does not; on seed 5, all 111 rejections were of the second kind.

| Rule | Steps | Cauchy replacements | Of which: decrease test failed | Of which: a bound of the Cauchy point left | Repairs kept | Repairs that failed the test | Cost (evaluations) |
|---|---|---|---|---|---|---|---|
| reject (first version) | 179 | 139 | 28 | 111 | — | — | 5550 |
| repair (current version) | 91 | 21 | 17 | 0 | 24 | 4 | 2822 |

**The scaling rules** (`mode` 1), measured in `tlmbcc` calls (lower is better) when each rule was added to the first version; later changes alter these counts, and `tlmbcc` prints the current ones. HATFLDB has its derivative of $`\sqrt{x}`$ capped at $`x = c`$, which gives a column norm of about $`1/(2\sqrt{c})`$ on a face. The first rule ($`d_j`$ not updated on a bound), from the standard start with `lmder1_bc`:

| Cap $`c`$ | Calls before the rule (lower is better) | Calls with the rule (lower is better) |
|---|---|---|
| $`\sqrt{\varepsilon}`$ | 48 | 36 |
| $`\varepsilon`$ | 83 | 55 |
| $`10^{-30}`$ | 137 | 87 |
| $`\varepsilon^2`$ | wrong point (`info` 1) | 87 |

On the MGH problems with inactive or halfway bounds, no run changed between pass and fail, and the evaluation totals changed by $`-0.1\%`$ to $`+7\%`$, almost all on MGH 14 from $`100\,x_0`$, which is not stationary either way. The second rule ($`d_j = 1`$ at the first iteration for a variable on a bound), from $`x_3 = 0`$, measured against the code just before the rule:

| Cap $`c`$ | `lmder1_bc` before (calls, lower is better) | `lmder1_bc` with the rule | `lmstr1_bc` before | `lmstr1_bc` with the rule |
|---|---|---|---|---|
| $`\sqrt{\varepsilon}`$ | 968 | 38 | 2411 | 92 |
| $`\varepsilon`$ | wrong point (`info` 1) | 58 | wrong point (`info` 1) | 142 |
| $`10^{-30}`$ | wrong point (`info` 2) | 102 | wrong point (`info` 2) | 252 |
| $`\varepsilon^2`$ | wrong point (`info` 2) | 106 | wrong point (`info` 2) | 262 |

With the second rule, [`lmdif1_bc`](../src/lmdif1.c), whose differences do not see the cap, went from 151 to 92 calls, and combustion (problem 6), where every variable starts on its lower bound, became cheaper with the three solvers, with the same solution. With `mode` 2 and $`D = I`$ at that time, `lmder_bc` converged on HATFLDB from most starts with every cap, but stopped at a wrong point from $`x_2 = 0`$ with the cap $`\varepsilon`$, and `lmstr_bc` from $`x_2 = 0`$ with the caps $`10^{-30}`$ and $`\varepsilon^2`$; a likely explanation for `lmstr_bc`, not measured, is that [`rwupdt`](../src/rwupdt.c) applies unpivoted Givens rotations to columns of norm about $`10^{15}`$.

**Margins.** The Moré-Toraldo seed 3 passes the stationarity test of `tlmbcc` by a factor of about 8 in double precision with every compiler tried (2 with the first version), and 1.5 with the x87 long double (3.8 with the first version).

## Appendix C. Tried and dropped

While the first version was developed (the counts are `nfev`, from the probe of [11.3](#113-the-cost-of-inactive-bounds), lower is better):
- **Starting the Cauchy search at the model minimizer along $`-D^{-2}g`$**, at $`\min(t_0, t^*)`$ instead of $`t_0`$. It made the runs where a bound is hit on the way slower: with inactive bounds, [`lmder_bc`](../src/lmder.c) went from 5772 to 7004, with 3 more failures (Watson with $`n = 12`$ from 356 to 1300, `maxfev`; Osborne 1 from 344 to 600, `maxfev`; Rosenbrock from $`100\,x_0`$ from 9 to 84). It helped only modestly with active bounds (bounds on $`x_1`$ to $`x_3`$: 7323 to 6782 for `lmder_bc`, but 35717 to 37702 for [`lmdif_bc`](../src/lmdif.c)), and cost 40% more with inactive bounds when measured again later with another probe. In these runs most LM steps are shortened a lot and lose to a better Cauchy point, so the iteration becomes projected steepest descent; this points to the scaling, not to the Cauchy rule.
- **Excluding the frozen components from $`\|D^{-1}g\|`$ in $`t_0`$**: no measurable effect.
- **The rule $`\Delta^+ = \max(\Delta, 2\|Ds\|)`$ after every good step**, not only shortened ones: the radius then never shrinks after Gauss-Newton steps near a solution, so the `xtol` test cannot end the iteration. On the helical valley with inactive bounds, `lmdif_bc` took 187, 212 and 190 evaluations from the three starting points, more than 5 times the 35, 56 and 39 with the rule restricted to shortened steps ([`lmdif`](../src/lmdif.c): 35, 65 and 67).
- **Retrying a difference column only when it is exactly zero**: this cured the linear function with $`x_1 \ge 0`$, but not with $`x_1 \ge \pm 2.98 \cdot 10^{-8}`$, where the column is 1 or 2 ulps of noise and the solver stopped at $`\|f\| = 3.162`$ instead of 2.449. Comparing each change with its own residual's size then failed on the helical valley, hence the rule of [5.8](#58-finite-differences-lmdif_bc).

While the current version was designed, against the method adopted, on the hard set and the MGH probe (costs in evaluations, lower is better):
- **Dropping the active-bound condition of the safeguard**, instead of the repair. It solves the same 84 hard runs at a similar cost (5621, 6570 and 6182 in `mode` 1), and [`tlmbcc`](../examples/tlmbcc.c) passes. It was dropped because it gives up H6, the hypothesis of the identification theorems ([[CGT88a]](#ref-cgt88a), Lemma 13 and Theorems 14 and 15; [[CGT00]](#ref-cgt00), Lemma 12.3.7, Theorem 12.3.8 and Corollary 12.3.9; [[BMT90]](#ref-bmt90), Theorem 7.2) and of [[BMT90]](#ref-bmt90), Theorem 6.6 and Corollary 6.7. The cost shows: on Kojima-Shindo from $`x = 2`$ with [`lmstr_bc`](../src/lmstr.c) in `mode` 1, it takes 75 iterations (667 evaluations), and the active set changes until iteration 73; the repair takes 13 iterations (109 evaluations).
- **The active-bound condition only for the bounds with $`g_j \ne 0`$**: no effect on seed 5, where every rejection was a bound that the Cauchy path reaches, and `tlmbcc` failed 4 checks on seed 5.
- **The `xtol` test over the free variables** ($`\|Dx\|`$ without every variable on a bound): the same runs and costs as the test adopted, which leaves out only the variables with the provisional scale 1, and 2 calls fewer in `tlmbcc`. The narrower test was kept, since it changes the meaning of `xtol` only for those variables.
- **The scale $`d_j = \min(1, \|Je_j\|)`$ for a variable that starts on a bound**, instead of the `xtol` change: it loses HS25 with `lmdif_bc` in `mode` 1, where the difference column of $`x_1`$ at the flat start is exactly 0, so $`d_1`$ falls back to 1.
- **Letting $`\Delta_L`$ grow in the middle band**, $`\Delta_L^+ = \min(\Delta, 2\Delta_L)`$: on NONSCOMP with $`n = 25`$ and `mode` 2, it gave a step with $`\rho = -82`$, after which MINPACK's poor-step rule collapsed both radii, and the iterates stalled at $`\Delta = \Delta_L = 3.7 \cdot 10^{-5}`$ until `maxfev`.
- **$`\Delta_L^+ = 2\|Ds\|`$ after a good shortened step**, without the floor $`\Delta_L/2`$: `tlmbcc` fails on HATFLDB with the huge Jacobian from $`x_3 = 0`$.
- **$`\Delta^+ = 2\|Ds\|`$ when $`\Delta_L`$ binds**, instead of keeping $`\Delta`$: about 15% cheaper, but the radius could then shrink after a very successful step, a new departure from H4.
- **The repair only when the unrepaired step passes the decrease test** (a step that fails it is replaced by $`s_C`$ at once): this keeps H6 too, but changes the costs both ways on the Moré-Toraldo seeds (seed 5 in `mode` 1: 1706 against 2822; seed 3: 404 against 311). Repairing first and testing once was kept; it is also the simpler code.

After the method was adopted, against it (Apple clang on arm64, double unless stated):
- **The column norm as the scale of a variable that leaves its bound**, $`d_j = \|Je_j\|`$ even below 1 when $`d_j`$ is still the provisional 1, then MINPACK's rule. No run is gained or lost on the hard set, `tlmbcc` or the MGH probe; the changed runs are those where a variable starts on a bound and its column norm is below 1 once it leaves (combustion and HS25). It was dropped because it needs $`n`$ flags that persist between iterations, for which `wab` has no room, and a larger `wab` would change the API and ABI; testing $`d_j = 1`$ exactly instead needs no storage, but a variable whose column norm is exactly 1 could then decrease its scale again, which weakens the bound on $`D`$ that H5 uses. Costs (lower is better):

  | Set | runs | changed | cost, adopted rule | cost, column norm |
  |---|---|---|---|---|
  | hard set, `mode` 1, `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations) | 42 | 3 (HS25, 80 → 71 each) | 5668 / 5726 / 5593 | 5659 / 5717 / 5584 |
  | hard set, `mode` 2, same order (evaluations) | 42 | 0 ($`D`$ is the user's) | 7099 / 6444 / 7078 | 7099 / 6444 / 7078 |
  | `tlmbcc`, double (function calls) | 205 | 6 | 51555 | 51327 |
  | `tlmbcc`, single (function calls) | 202 | 5 | 35037 | 34694 |
  | MGH probe (evaluations) | 774 | 0 | 408038 | 408038 |

- **Freezing a variable whose Jacobian column is not finite on its bound**, when the infinite slope points out of the box ($`g_j = +\infty`$ at $`\ell_j`$, or $`-\infty`$ at $`u_j`$, where $`x_j`$ is optimal along $`e_j`$), instead of stopping with `info` 0. It would also need `lmstr_bc` to compute $`g_j`$ from the rows, since one infinite entry makes $`R`$ NaN and loses the sign; it would report a non-finite Jacobian that comes from a bug as a converged run with a zero variance; and the theorem of [6.3](#63-what-the-proof-gives), which assumes $`f`$ continuously differentiable on an open set containing the box, covers neither behaviour. A prototype of freezing was run on four problems with a $`\sqrt{x}`$ singularity on a face: HATFLDB from the four starts of `tlmbcc`, where the slope on the face points into the box, and three small ones from ten starts, where it points out of the box, either way (depending on another variable), or is NaN ($`\infty\cdot 0`$ gives a NaN where the residual vanishes on the face). Each start was run with the three long forms in `mode` 1 and 2, 84 runs, 28 of them with `lmdif_bc`, whose differences are finite on the face; the settings were MINPACK's tolerances, in double precision with `-O3`, and the prototype is not in the repository. A run counts as solved if `info` is 1 to 4 and $`\max_j |x_j - x^*_j|/(1 + |x^*_j|) \le 10^{-3}`$. Freezing solved the 24 analytic-Jacobian runs whose slope points out of the box; the capped derivative of [section 8](#8-c-api) solved all 84 runs, also with the huge cap $`1/(2\varepsilon)`$ (the derivative at $`\varepsilon^2`$), so the advice of a moderate cap rests on [section 7](#7-current-limitations), not on these runs. Runs solved (higher is better):

  | Jacobian on the face | `lmder_bc` and `lmstr_bc`, of 56, stopping (adopted) | `lmder_bc` and `lmstr_bc`, of 56, freezing | `lmdif_bc`, of 28, either rule |
  |---|---|---|---|
  | exact (infinite or NaN on the face) | 0 | 24 | 28 |
  | capped at the derivative at $`\sqrt\varepsilon`$ or at $`\varepsilon^2`$ | 56 | 56 (nothing to freeze) | 28 |

- **Snapping a variable that leaves a bound at 0 by a rounding error**, with the tolerance $`\varepsilon\max(|\ell_j|, |x_j|, 1)`$ (S1) or $`\varepsilon\max(|\ell_j|, |x_j|, \|Dx\|/d_j)`$ (S2) instead of $`\varepsilon\max(|\ell_j|, |x_j|)`$, which is 0 for $`x_j = \ell_j = 0`$. Against the x87 failure on HATFLDB with the huge Jacobian of [section 7](#7-current-limitations): both snap $`x_4`$ back onto its bound, where no LM step moves it by more than a rounding error, so it stays there and every run with the huge Jacobian stops at a wrong point (`info` 2 or 3). A tolerance relative to the step, $`\varepsilon|s_j|`$, or to a finite opposite bound would not snap $`x_4`$ there, since $`|s_4| \approx x_4`$ and $`u_4 = \infty`$. `tlmbcc` failed checks (lower is better) and calls (lower is better):

  | Snapping tolerance | Failed checks, double | Failed checks, single | Failed checks, x87 long double | Calls, double | Calls, single | Calls, x87 long double |
  |---|---|---|---|---|---|---|
  | $`\varepsilon\max(\lvert\ell_j\rvert, \lvert x_j\rvert)`$ (adopted) | 0 | 0 | 0 (2 runs exempted) | 69902 | 47822 | 85223 |
  | S1 | 32 | 32 | 24 | 68393 | 47607 | 84278 |
  | S2 | 34 | 33 | 25 | 88578 | 45464 | 84252 |

- **Rules against the x87 stop on HATFLDB with the huge Jacobian** of [section 7](#7-current-limitations), before the restart of [5.6](#56-the-trust-region-radii) was adopted (`mode` 2 only where stated):
  - **A1:** the Coleman-Li scaling of SciPy's `trf` ([`CL_scaling_vector`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/scipy/optimize/_lsq/common.py#L467-L508)) in the trust region and the Cauchy step, `mode` 2: $`d_j/\sqrt{v_j}`$, with $`v_j`$ the distance to the bound that $`-g`$ points to (at most 1, at least $`\varepsilon`$), and $`v_j = 1`$ otherwise. At the stop, $`-g`$ pushes $`x_4`$ into the box, so $`v_4 = 1`$ and $`x_4`$ is not scaled: the standard start passes only because the earlier steps change;
  - **A2:** A1 with $`v_j`$ the distance to the nearest finite bound, so that a variable leaving a bound is scaled too; **A3:** A2 for the LM step only, the Cauchy step and the safeguard keeping $`D`$, which then replaces the shortened LM steps by Cauchy steps;
  - **B:** freezing, rather than snapping, a variable within $`4\varepsilon\max(1, |\ell_j|)`$ of a bound when $`-g`$ points out of the box; at the stop, $`-g`$ points into the box;
  - **C:** the Cauchy step after two rejected trials at a point; it moves $`x_4`$ by about the LM increment ([section 7](#7-current-limitations));
  - **D:** the acceptance threshold $`10^{-5}`$ instead of $`10^{-4}`$ with bounds, which moves the limit of [section 7](#7-current-limitations) below $`\rho_\infty`$ for the x87 long double but not for a quad long double;
  - **R0, R1, R-once:** the restart with the radii kept at their small value and the `xtol` test skipped at the restart (R0), or reset to those before the last update (R1), and the adopted restart at most once per call (R-once).

  A1 to C were measured only on the method before the fixing rule of [5.3](#53-shortening-and-snapping), and on a [`tlmbcc`](../examples/tlmbcc.c) without the check of HATFLDB from $`x = (0.5, 0, 0, 0)`$; none of them did better than the restart. `tlmbcc` failed checks (the x87 long double without its exemption for these runs at the time) and calls, and runs at a wrong point from 500 random starts drawn as in [section 7](#7-current-limitations), but from another draw, with `mode` 2, `lmder_bc` / `lmstr_bc`; calls are evaluations of $`f`$ or $`J`$, and every count is lower-is-better:

  | Rule, before the fixing rule | Failed checks, single / double / x87 | Calls, single / double / x87 | HATFLDB with the huge Jacobian, standard start, x87 | Random starts, double | Random starts, x87 |
  |---|---|---|---|---|---|
  | none | 0 / 0 / 4 | 47822 / 69902 / 85223 | `info` 2, wrong point | 26 / 17 | 120 / 120 |
  | A1 | 0 / 0 / 0 | 47298 / 107056 / 124658 | converges | 21 / 12 | 122 / 122 |
  | A2 | 2 / 6 / 6 | 48187 / 77801 / 91791 | converges | 27 / 27 | 29 / 29 |
  | A3 | 14 / 44 / 41 | 78615 / 68917 / 84587 | `info` 2, wrong point | 315 / 316 | 334 / 334 |
  | B | 0 / 0 / 4 | 48809 / 83586 / 98454 | `info` 2, wrong point | 26 / 17 | 120 / 120 |
  | C | 12 / 19 / 4 | 47467 / 69268 / 86113 | converges | 128 / 119 | 149 / 149 |

  The threshold and the restart variants were measured again on the current method, with the fixing rule; the failed checks include those of the start $`x = (0.5, 0, 0, 0)`$, one or two per solver where it fails, and the random starts are those of [section 7](#7-current-limitations); same units:

  | Rule, with the fixing rule | Failed checks, single / double / x87 | Calls, single / double / x87 | HATFLDB with the huge Jacobian, standard start, x87 | Random starts, double | Random starts, x87 |
  |---|---|---|---|---|---|
  | none | 0 / 2 / 6 | 38000 / 57718 / 60781 | `info` 2, wrong point | 29 / 20 | 128 / 128 |
  | D | 0 / 2 / 2 | 38000 / 57718 / 60903 | converges | 29 / 20 | 27 / 27 |
  | R0 | 0 / 4 / 4 | 38000 / 57725 / 61047 | converges | 29 / 20 | 31 / 52 |
  | R1 | 0 / 4 / 0 | 38000 / 57725 / 61306 | converges | 28 / 19 | 4 / 8 |
  | R-once | 0 / 0 / 2 | 38000 / 57872 / 60968 | converges | 7 / 7 | 28 / 28 |
  | restart (adopted) | 0 / 0 / 0 | 38000 / 57872 / 61086 | converges | 7 / 7 | 7 / 9 |

  D, R0 and R1 leave the start $`x = (0.5, 0, 0, 0)`$ at a wrong point in double precision, and D, R0 and R-once with the x87 long double. R1 does better than the adopted restart on the random starts with the x87 long double and `mode` 2 (4 / 8 against 7 / 9), and worse in double precision (28 / 19 against 7 / 7). With `mode` 1, the runs at a wrong point are 62 / 79 in double precision and 51 / 73 with the x87 long double without a restart; the adopted restart and R-once leave 32 / 50 and 24 / 47, R0 38 / 59 and 28 / 55, and R1 34 / 56 and 25 / 52. R0 and R1 rescue the standard start only because the next step happens to grow the radius above the `xtol` threshold.

  The restart changes no run of the MGH probe in half, single, double or x87 long double precision, nor with BLAS and LAPACK; nor any run of the problems of `tlmbcc` with the long forms in either mode, on arm64 in single and double precision, except from $`x = (0.5, 0, 0, 0)`$, and with the x87 long double except the standard start of HATFLDB with the huge Jacobian and `mode` 2. On x86_64, one other run of `tlmbcc` restarts in double precision (Mathiesen, `lmstr1_bc`, 57 calls instead of 50, the same $`\|f\|`$). On the hard set and the whole second hard set, including the problems that `tlmbcc` does not include, it changes no solved count in half, single, double or x87 long double precision, nor with BLAS and LAPACK, where only Kojima-Shindo from $`(1, 0, 0, 1)`$ with `lmder_bc` and `lmdif_bc` takes more calls (`lmder_bc` 91 instead of 82 with `mode` 1 and 100 instead of 82 with `mode` 2, `lmdif_bc` 108 instead of 88 in both modes), and is still solved.

Rules that change $`\Delta^+`$ in MINPACK's middle band ($`1/4 < \rho < 3/4`$, $`\lambda > 0`$, step not shortened), applied to every run ("global") or only when a bound is finite ("bounded only"):
- **A:** $`\Delta^+ = 2\|Ds\|`$ if $`\rho \ge 1/2`$ and $`\|Ds\| \ge 0.9\Delta`$; **B:** the same for every $`\rho`$ in the band; **C:** B only after 3 such steps in a row;
- **D:** Nielsen's factor [[Nie99]](#ref-nie99), as Ceres applies it to its radius ([`levenberg_marquardt_strategy.cc` L158-165](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/internal/ceres/levenberg_marquardt_strategy.cc#L158-L165)): $`\Delta^+ = \Delta/\max(1/3, 1 - (2\rho - 1)^3)`$, between $`0.89\Delta`$ and $`1.14\Delta`$;
- **E:** the rule of TRON ([[LM99]](#ref-lm99), (2.3) p. 1103 and p. 1119; [`tron.cpp` L134-152](https://github.com/cjlin1/liblinear/blob/ad7f66074e46c118915baaa3cb6070c761719674/tron.cpp#L134-L152) in LIBLINEAR) with a cap of $`2\Delta`$ instead of $`4\Delta`$ and the scaled norm $`\|Ds\|`$ instead of $`\|s\|`$: $`\Delta^+ = \max(\Delta/4, \min(t^*\|Ds\|, 2\Delta))`$, where $`t^*`$ minimizes the quadratic that interpolates $`\phi`$ along $`s`$, the quadratic interpolation MINPACK uses for $`\tau`$ after a poor step; **F:** E, but never below $`\Delta`$.

They were measured on the current version (macOS arm64, Apple clang 21, double precision) with the long forms, `ftol` = `xtol` = $`\sqrt\varepsilon`$, `gtol` = 0, `factor` 100 and `maxfev` = $`100(n+1)`$, or $`200(n+1)`$ for `lmdif` and `lmdif_bc`, on the hard set, the MGH probe ([2.3](#23-test-problems-and-costs)) and an unbounded probe: the same 27 MGH problems from $`x_0`$ and $`10\,x_0`$ without bounds, with [`lmder`](../src/lmder.c), `lmdif` and [`lmstr`](../src/lmstr.c) in both modes (324 runs). A run is solved by the criterion of [12.1](#121-the-hard-bound-constrained-problems), with $`\|f\|_{\text{best}}`$ the best over every solver, mode and rule here, which is stricter than in [section 7](#7-current-limitations) (582 solved MGH probe runs rather than 665 for MINPACK's rule). Every rule solves the 84 hard runs. Costs are evaluations, `tlmbcc` costs are calls. Every global rule changes 6 or 7 of the reference outputs of the unbounded tests ([`examples/ref`](../examples/ref)), and no bounded-only rule changes any; the last column lists the tests that then fail.

| Rule | MGH probe solved /774 (higher is better) | MGH probe evaluations (lower is better) | Unbounded probe solved /324 (higher is better) | Unbounded probe evaluations (lower is better) | `tlmbcc` calls (lower is better) | ctest failures (fewer is better) |
|---|---|---|---|---|---|---|
| MINPACK's (current rule) | 582 | 408038 | 266 | 89429 | 51555 | none |
| A, global | 587 | 373938 | 264 | 90664 | not measured | [`tlmderc_box`](../examples/tlmderc_box.c) |
| B, global | 602 | 357164 | 261 | 90201 | not measured | `tlmderc_box`, `crosscheck_lmfdrvc` |
| C, global | 577 | 398084 | 263 | 91997 | not measured | none |
| D, global | 570 | 432514 | 263 | 90822 | not measured | `tlmderc_box` |
| E, global | 588 | 334016 | 264 | 93141 | not measured | none |
| F, global | 580 | 439751 | 266 | 89577 | not measured | none |
| A, bounded only | 583 | 373134 | 266 | 89429 | 52749 | none |
| B, bounded only | 587 | 356980 | 266 | 89429 | 53496 | none |
| E, bounded only | 588 | 332117 | 266 | 89429 | 53418 | none |

On NONSCOMP with $`n = 25`$, from the stalled point, every rule still reaches `maxfev`, with $`x_{25} - 1`$ between 0.090 and 0.094 (0.091 with MINPACK's rule), and so does a geodesic acceleration ([[TS12]](#ref-ts12), as in [[GSL]](#ref-gsl)), whose correction is $`2 \cdot 10^{-6}`$ of the step. Watson (MGH 11) accounts for most of the gains: $`-68973`$ of the $`-75921`$ evaluations of E, bounded only, which gains 13 runs and loses 7, 6 of them by `ftol` stops just above the margin of $`\|f\|_{\text{best}}`$. The two global rules measured there, B and E, raise the total `nfev` of MINPACK's drivers [`lmddrvc`](../examples/lmddrv.c), [`lmfdrvc`](../examples/lmfdrv.c) and [`lmsdrvc`](../examples/lmsdrv.c) (B: from 2962, 2354 and 3820 to 3082, 2638 and 3959). Among other codes, SciPy's `trf` and `dogbox`, [[GSL]](#ref-gsl) and [[CGT00]](#ref-cgt00) (Algorithm 6.1.5, $`\Delta^+ \le \Delta`$ in the band) do not grow the radius in the middle band; TRON does.

Rules against the slow progress on DECONVB of [appendix A](#appendix-a-the-fixed-limitations), tried before the fixing rule and against the version without it, measured on 22 of its 44 starts in the two builds there (44 runs per solver), and on `tlmbcc` in double and single precision:
- **V1:** no `ftol` stop (`info` 1 or 3) after a shortened step;
- **V2:** $`\Delta_L^+ = \max(2\|Ds\|, \Delta_L)`$ after a good shortened step, without the halving;
- **V3:** the halving only when $`\alpha < 1`$ or a component was zeroed, not after a repair or a Cauchy step alone;
- **V4:** $`x + p`$ projected onto the box instead of the whole-step $`\alpha`$;
- **V5, V6:** the blocking variables with $`\alpha_j \le 10^{-3}`$ (V5) or $`\le 0.1`$ (V6) put on their bound, and the rest of the step scaled by the $`\alpha`$ of the others;
- **V7** (`lmdif_bc` only): the difference step $`\eta`$ instead of $`\eta|x_j|`$ when $`|x_j| < \eta`$. In the regime, [`lmdif1_bc`](../src/lmdif1.c) takes steps with $`\rho`$ as low as $`-3800`$: a variable left $`7 \cdot 10^{-12}`$ from its bound gets the difference step $`\eta|x_j| = 10^{-19}`$, its column is rounding noise, and the poor-step rule then collapses both radii.

| Rule | Solved, [`lmder1_bc`](../src/lmder1.c) / [`lmstr1_bc`](../src/lmstr1.c) / `lmdif1_bc` (of 44, higher is better) | $`\|f\| > 10^{-5}`$, same order (of 44, lower is better) | DECONVB calls, total over the 44 runs and the 3 solvers (lower is better) | `tlmbcc` failed checks, double / single (lower is better) | `tlmbcc` calls, double / single (lower is better) |
|---|---|---|---|---|---|
| before the fixing rule | 6 / 20 / 2 | 12 / 7 / 32 | 1317030 | 0 / 0 | 69902 / 47822 |
| V1 | 19 / 29 / 2 | 0 / 0 / 32 | 4463919 | 2 / 3 | 71838 / 48744 |
| V2 | 12 / 19 / 18 | 0 / 1 / 9 | 3366192 | 18 / 4 | 208575 / 48297 |
| V3 | 6 / 20 / 2 | 13 / 7 / 32 | 1315695 | 0 / 0 | 69888 / 47817 |
| V4 | 17 / 9 / 14 | 18 / 13 / 18 | 1460046 | 6 / 0 | 150863 / 55956 |
| V5 | 6 / 13 / 3 | 5 / 7 / 21 | 1286922 | 0 / 0 | 68867 / 45916 |
| V6 | 6 / 6 / 9 | 4 / 1 / 20 | 1490088 | 0 / 0 | 81805 / 55404 |
| V7 | 6 / 20 / 2 | 12 / 7 / 31 | 1431182 | 0 / 0 | 78428 / 45306 |

V1 ends the regime by never stopping in it, at 3 times the calls and with `maxfev` stops, and loses runs where converged points on a bound end with shortened steps (`info` 6 on MGH 1, Moré-Toraldo seeds 1 and 3, LINVERSE). V2 shows that the halving of $`\Delta_L`$ sets the cycle, but it brings back the zigzag next to a bound on HATFLDB from $`x_2 = 0`$ ([appendix A](#appendix-a-the-fixed-limitations)), and fails HATFLDB with the huge Jacobian from $`x_2 = 0`$ and from $`x_3 = x_4 = 0`$. V5 keeps `tlmbcc` (with the x87 long double too: no failure, 85932 calls instead of 85223) and shortens the tail, but solves fewer `lmstr1_bc` runs; V6 trades more of the same. V7 removes the noisy columns but not the regime. The hard set and the MGH probe were not run, since no rule was kept.

Variants of the fixing rule, measured against it once the trace of [appendix A](#appendix-a-the-fixed-limitations) had shown that the short steps were Cauchy replacements of zeroed LM steps. The prototypes recomputed the step from a new QR factorization, the adopted rule from the reordered one, with the same results:
- **Fixing only the variable that blocks the step** (the one that limits $`\alpha`$) on its bound, and recomputing the step of the others;
- **fixing both** the blocking variable and those that the step moves outward, always, or only when the blocking $`\alpha`$ is below 0.5, 0.1 or $`10^{-3}`$;
- **a lazy rule:** recomputing only when the zeroed step fails the safeguard;
- **the adopted rule without the halving** of $`\Delta_L`$ after a shortened step ($`\Delta_L^+ = \max(2\|Ds\|, \Delta_L)`$).

| Rule | DECONVB solved, `lmder1_bc` / `lmdif1_bc` / `lmstr1_bc`, contraction on (of 44, higher is better) | `tlmbcc` failed checks, double / single / x87 long double (lower is better) | `tlmbcc` calls, same order (lower is better) | Hard set: solved (of 84, higher is better), evaluations (lower is better) | MGH probe: solved (of 774, higher is better), evaluations (lower is better) |
|---|---|---|---|---|---|
| before the fixing rule | 11 / 2 / 14 | 0 / 0 / 0 | 69902 / 47822 / 85223 | 84, 37608 | 684, 408038 |
| **the fixing rule (adopted)** | **44 / 44 / 44** | 0 / 2 / 0 (0 / 0 / 0 with the gate of [section 11](#11-tests)) | 57659 / 37853 / 60712 | 84, 20509 | 713, 410441 |
| the blocking variable only | 33 / 28 / 21 | 3 / 0 / 2 | 76322 / 32692 / 90419 | 83, 11594 | 695, 331502 |
| both | **44 / 44 / 44** | 0 / 0 / 0 | 49347 / 31619 / 51783 | 82, 9258 | 702, 331360 |
| both, blocking $`\alpha < 0.5`$ / $`0.1`$ / $`10^{-3}`$ | **44 / 44 / 44** each | 0 / not run / not run; 0 / 2 / not run; 0 / not run / not run | 52279 / 53953 / 54999 (double) | 84, 13079 / 16990 / 19456 | 708 / 711 / 714, 5.6% / 3.0% / 4.1% more than the adopted rule |
| lazy | 41 / 24 / 36 | 0 / 0 / 0 | 90446 / 42627 / 175859 | 84, 25502 | 714, 404232 |
| adopted, without the halving | **44 / 44 / 44** | 0 / not run / not run | 60768 (double) | 82, 156588 | 702, 414123 |

The MGH counts use the success criterion of [12.1](#121-the-hard-bound-constrained-problems) with the best $`\|f\|`$ over these rules, so they differ slightly from those of [section 7](#7-current-limitations). Fixing both is the cheapest, but changes 606 of the 774 MGH runs, losing 43 (mostly other local minimizers: Bard and Kowalik-Osborne from $`10\,x_0`$, Watson) and gaining 61, and loses Kojima-Shindo from $`x = 2`$ and LINVERSE with `mode` 2; already with a blocking $`\alpha`$ of 0.55, fixing the blocking variable changes the basin. The lazy rule solves fewer DECONVB runs at a higher cost, since a zeroed step that passes the safeguard is still a poor step. Without the halving of $`\Delta_L`$, the zigzag next to a bound comes back: the hard set in `mode` 2 costs about 70000 evaluations for `lmder_bc` and for `lmstr_bc`, against 3500 with the halving.

## Appendix D. Comparison details

### D.1 The hard bound-constrained problems

**Setup.** macOS 27.2.1 on arm64, Apple clang 21.0.0 with `-O3` and its default `-ffp-contract=on`, double precision.
- cminpack in its first version, the long forms with `ftol` = `xtol` = $`\sqrt{\varepsilon}`$, `gtol` = 0, `factor` 100, `maxfev` = $`100(n+1)`$ for [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) and $`200(n+1)`$ for [`lmdif_bc`](../src/lmdif.c); also with `mode` 2, as context. The costs of the current version were measured later with the same drivers and settings, before the two safeguards that the proof needs (the scale-back and the last try) were added; these safeguards change none of these runs ([appendix B](#appendix-b-measurements-behind-the-method)). They were measured again after the fixing rule, with drivers rebuilt from these descriptions, which reproduce the earlier costs of the current version exactly.
- cmpfit 1.5 at [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c), default configuration (`side` = 3 with an analytic Jacobian, the default `side` = 0 with differences).
- levmar 2.6, `dlevmar_bc_der` and `dlevmar_bc_dif`, default `opts`, at most 1000 iterations, built with `HAVE_LAPACK` against Accelerate.
- SciPy 1.18.1 `least_squares`, `trf` and `dogbox`, analytic and `2-point`, default tolerances ($`10^{-8}`$) and `max_nfev` (NumPy 2.5.5, Python 3.14.10).
- lmfit-py 1.3.4, `minimize(method="leastsq")` with `min`/`max` on every parameter: MINUIT's transformation over MINPACK's [`lmdif`](../src/lmdif.c), with differences only (lmfit-py does not transform a user Jacobian), `maxfev` = $`2000(n+1)`$.
- Ceres Solver 2.2.0: Levenberg-Marquardt with `DENSE_QR`, one thread, `SetParameterLowerBound`/`SetParameterUpperBound`, `max_num_iterations` = 1000, analytic (`CostFunction`) and forward differences (`DynamicNumericDiffCostFunction`). With `function_tolerance` = `parameter_tolerance` = $`\sqrt{\varepsilon}`$, every outcome is the same.
- The C library lmfit has no bounds (its `stepbound` is the initial step) and is left out.

Every solver evaluates the same compiled C functions, those of problems 12 to 17 in [`tlmbcc.c`](../examples/tlmbcc.c) (C and C++ solvers link them, Python calls them through `ctypes`), with the same starts, bounds and Jacobians; the stationarity measure is [`tlmbcc`](../examples/tlmbcc.c)'s, and calls are counted in the callbacks. The success criterion takes $`\|f\|_{\text{best}}`$ over all the solvers of this comparison, run alongside the first version of cminpack; the absolute floor $`10^{-8}(1 + \|f(x_0)\|)`$ is needed since seven runs have a zero residual. The solution check changes only NONSCOMP with $`n = 25`$, where the valley stall has $`\|f\| = 5 \cdot 10^{-9}`$, 5% from $`x^*`$.

The mechanisms quoted for NONSCOMP with $`n = 25`$, seed 5 and HS25 ([appendix A](#appendix-a-the-fixed-limitations)) come from a later analysis, traced with print statements in [`lmcore`](../src/lmder.c), [`lmbc_step`](../src/lmbc.c) and cmpfit's [`mpfit.c`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c) (96b39e1), in builds not in the repository, on this platform, with the first version. With cminpack's $`\sqrt{\varepsilon}`$ tolerances, cmpfit makes the same `xtol` stop on HS25 as the first version (`info` 2 after a cost of 5, $`\|f\| = 5.71`$).

**Not verified:** costs count an analytic Jacobian as $`n`$ evaluations even where a solver gets $`f`$ in the same call (cmpfit with `side` = 3, Ceres); Ceres's extra Jacobian evaluations were not traced; the results are from one platform and compiler, and several runs change with the compiler and multiply-add contraction.

**The current version, per run.** Cost in evaluations, lower is better; every run is solved; in parentheses, the cost before the fixing rule where it differs.

| Run | `mode` 1: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) | `mode` 2: `lmder_bc` / `lmdif_bc` / `lmstr_bc` (evaluations, lower is better) |
|---|---|---|
| NONSCOMP n=10 | 133 (155) / 144 (155) / 133 (155) | 89 (90) / 89 / 89 (100) |
| NONSCOMP n=25 | 287 (366) / 287 (366) / 287 (366) | 339 (443) / 236 (418) / 339 (443) |
| GENROSEB n=5 | 49 / 49 / 49 | 49 / 49 / 49 |
| GENROSEB n=10 | 111 (122) / 111 (122) / 111 (122) | 100 (89) / 100 (89) / 100 (89) |
| HS25 | 80 / 80 / 80 | 83 / 83 / 83 |
| propane x_s | 61 / 61 / 61 | 61 / 61 / 61 |
| propane 10x_s | 172 (109) / 172 (205) / 172 (109) | 157 / 146 (157) / 157 |
| Kojima-Shindo x=2 | 118 / 92 (113) / 109 | 128 / 125 (117) / 119 (128) |
| Kojima-Shindo x=(1,0,0,1) | 55 (108) / 86 (75) / 82 (73) | 82 (73) / 86 (75) / 82 (73) |
| M-T seed 1 | 156 (218) / 156 (218) / 187 | 342 (404) / 342 (373) / 342 (373) |
| M-T seed 2 | 621 (559) / 621 (559) / 621 (559) | 559 / 559 / 559 |
| M-T seed 3 | 249 (311) / 249 (311) / 249 (311) | 156 (311) / 156 (311) / 156 (311) |
| M-T seed 4 | 342 (590) / 342 (590) / 342 (590) | 280 (559) / 280 (559) / 311 (559) |
| M-T seed 5 | 962 (2822) / 962 (2822) / 931 (2822) | 1086 (4093) / 962 (3504) / 1055 (4093) |
| **total** | 3396 (5668) / 3412 (5726) / 3414 (5593) | 3511 (7099) / 3274 (6444) / 3502 (7078) |

**All solvers, run alongside the first version of cminpack, per run.** Each cell: solved (**yes**/no), cost (evaluations, lower is better), stationarity (dimensionless, lower is better), and "**k out**" for k calls outside the box (lower is better). The cminpack columns are those of the first version.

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

### D.2 The second hard set

**Setup.** The platform, compiler and solver settings of [D.1](#d1-the-hard-bound-constrained-problems), with both versions of cminpack, SciPy 1.18.1 with NumPy 2.5.5 and Python 3.15.2, and Ceres 2.2.0 from its Homebrew bottle 2.2.0_6. Every solver evaluates the same compiled C functions, from a problem library that is not in the repository, and calls are counted in the callbacks, which also record any call outside the box. On NONSCOMP with $`n = 10`$ and 25, these drivers reproduce every number of D.1, for the other solvers and for both versions of cminpack. Where the solution is unique and not known by construction, it was computed with several solvers (random multistart with SciPy, refined by [`lmder_bc`](../src/lmder.c) with a tolerance of $`10^{-16}`$); the PALMER1, 1A and 1B values match the SIF's to 6 to 8 digits, and the EX14 roots match MINLPLib's `.sol` files.

**The problems.** Each was transcribed from its primary source and checked at its start, and at the solution or another point, against an independent transcription in Python: $`f`$ agrees to $`3.6 \cdot 10^{-15}`$ relative (to $`2.3 \cdot 10^{-13}`$ relative to $`\|f(x_0)\|`$ on EX14_1_7, whose residuals cancel terms of about 200), and the Jacobians agree with central differences to $`5 \cdot 10^{-9}`$ ($`2 \cdot 10^{-6}`$ on FJS_HELIX_A, truncation error near the origin). HHD_$`k`$ is the heart dipole with data set $`k`$; `_MID` and `_LO` are the midpoint and the lower corner of the box. Besides problems 18 to 24 of [2.3](#23-test-problems-and-costs):
- **The CUTEst search.** The classification lines of the SIF files [[SIF]](#ref-sif) list 76 problems `SB..` (sum of squares, bounds only); six are in [`tlmbcc`](../examples/tlmbcc.c) (GENROSEB, HATFLDB, HATFLDC, HS1, HS25, NONSCOMP), and of the other 70, only DECONVB, PALMER1, LINVERSE and TRIGON1B have a bound active at the solution. TRIGON1B was dropped, since its corner solution is reached in 3 evaluations. The others are interior or easy (among them WEEDS, KOEBHELB, YFIT, EXP2B, HATFLDA, POWERSUMB, CHEBYQAD, SCOND1LS, 3PK, SPECAN, HS2 and HS110), multimodal global-optimization boxes (DEVGLA1B and 2B, EGGCRATEB, ELATVIDUB, JUDGEB, PRICE3B and 4B, QINGB, STRTCHDVB, TRIGON2B, WAYSEA1B and 2B, the LEVYMONT problems, SANTALS), the other PALMER problems, or were not checked (FBRAINLS, FBRAIN2LS and BLEACHNG, with large data files; CYCLOOCTLS, whose bounds only fix variables); AIRCRFTB, AIRCRFTB2, BIGGS3, BIGGS5, BOX2 and DECONVU are `SX..`, with fixed variables only.
- **PALMER1A** ($`n = 6`$, $`m = 35`$), **PALMER1B** (4, 35), **PALMER5B** (9, 12) and **PALMER7A** (6, 13): $`B, C \ge 10^{-5}`$, from 1, interior solutions, kept for context. 5B is ill-conditioned, and 7A has a flat valley ($`B \approx 4.6 \cdot 10^4`$). The SIF solution values of PALMER5B, 6A, 7A, 8A and 5E to 8E are copies of those of 4A or 4E, so they are wrong.
- **HHD_2, 4 and 5**: HHD_2 has two roots in the box, so no solution check; HHD_4 and HHD_5 have zero-residual interior solutions. From `XS`, every solver stops on HHD_3 to HHD_5 at local minimizers with $`x_1 = 0`$ ($`\|f\| = 0.10`$ to 0.15).
- **EX14_1_4, 6, 7, 8 and 9** (MINLPLib, from [[FP99]](#ref-fp99), chapter 14), turned into square systems as EX14_1_3, with the bounds of the `.gms` files. EX14_1_6 from the midpoint and EX14_1_7 from the corner were dropped: gradient components there are exactly 0 and stay 0. The `.p1.sol` points of 14_1_6, 14_1_7 and 14_1_8 are not zero-residual points; `.p2`, `.p3` and `.p2` are. 14_1_4 has two interior roots, 14_1_6 (INTBIS) 16, and 14_1_9 (Smith) three, so no solution check, and on its bound $`J`$ has a factor of about $`3 \cdot 10^{-33}`$; 14_1_7 (circuit design) has one root, and from the midpoint every solver stops at $`\|f\| = 0.249`$ with $`x_6 = 10`$ and $`x_7 = 0`$; 14_1_8 (CSTRs) has one root and two interior local minimizers, which every solver reaches.
- **FJS_ROSEN_A and _B, FJS_HELIX_A and FJS_POWSING_A** (a vertex, with a singular $`J`$): the rule of [2.3](#23-test-problems-and-costs) on Rosenbrock, the helical valley and Powell singular. A first design, with bounds $`x_2 \ge 1`$, had a spurious local minimizer, so its bounds were changed.
- **Not added:** from MCPLIB, `josephy` (close to Kojima-Shindo), `billups` (in this least-squares form, its start is a local minimizer that is not a solution) and `degen` (easy); COPS 3.0 has no small box-constrained least-squares problems; SciPy's [`lsq_problems.py`](https://github.com/scipy/scipy/blob/e40beba8de0c3e57170ced967519c83db7419061/benchmarks/benchmarks/lsq_problems.py), Ceres's [`nist.cc`](https://github.com/ceres-solver/ceres-solver/blob/5858496d4c74c11df354736fc9493f6fe007f276/examples/nist.cc), GSL's nonlinear least-squares documentation and NIST StRD have no bounds. The test sets of [[KP07]](#ref-kp07) and STRSCNE are behind paywalls and were not read, and the CoDoSol site was unreachable.

**Per run.** Each cell: solved (**yes**/no), cost (evaluations, lower is better), stationarity (dimensionless, lower is better; rounded to one digit, while the counts of [12.2](#122-the-second-hard-set) use the unrounded values, so a cell printed `1e-06` may be above $`10^{-6}`$), and "**k out**" for k calls outside the box (lower is better); `mode` 1 unless marked. The FJS rows are the second search's instances ([2.3](#23-test-problems-and-costs)).

Analytic Jacobians:

| Run | `lmder_bc` | [`lmstr_bc`](../src/lmstr.c) | cmpfit | levmar `bc_der` | SciPy `trf` | SciPy `dogbox` | Ceres | `lmder_bc` mode 2 | `lmstr_bc` mode 2 |
|---|---|---|---|---|---|---|---|---|---|
| DECONVB | **yes** 4578, 1e-12 | **yes** 3486, 7e-12 | no 10425, 3e-08 | no 57190, 5e-07 | no 1196, 3e-09 | no 104, 9e-01 | no 5871, 6e-05 | no 2082, 1e-08 | no 2396, 4e-07 |
| PALMER1 | no 90, 7e-03 | no 95, 8e-03 | no 126, 8e-03 | **yes** 59946, 5e-04 | no 85, 7e-01 | no 160, 9e-01 | no 136, 1e+00 | no 162, 8e-01 | no 161, 7e-03 |
| PALMER1A | **yes** 103, 3e-06 | **yes** 103, 3e-06 | **yes** 115, 6e-08 | **yes** 2727, 4e-06 | **yes** 127, 6e-06 | **yes** 251, 1e-06 | no 636, 1e-02 | **yes** 334, 6e-06 | **yes** 334, 6e-06 |
| PALMER1B | **yes** 70, 1e-07 | **yes** 70, 1e-07 | **yes** 78, 2e-07 | **yes** 1645, 7e-06 | **yes** 65, 1e-06 | **yes** 60, 1e-06 | **yes** 137, 2e-04 | **yes** 121, 2e-06 | **yes** 121, 2e-06 |
| PALMER5B | **yes** 4708, 3e-06 | **yes** 4708, 3e-06 | no 2025, 4e-01 | no 12954, 3e-02 | **yes** 1675, 1e-05 | **yes** 397, 6e-06 | no 25957, 3e-01 | **yes** 3089, 3e-06 | **yes** 3089, 3e-06 |
| PALMER7A | no 3916, 2e-01 | no 3916, 2e-01 | no 1458, 1e-01 | no 7689, 4e-01 | no 3312, 9e-02 | **yes** 490, 4e-06 | no 13102, 3e-01 | no 3958, 2e-01 | no 3958, 2e-01 |
| LINVERSE | **yes** 347, 1e-04 | **yes** 347, 1e-04 | no 283, 3e-01 | **yes** 22549, 4e-04 | no 2892, 8e-04 | no 13217, 2e-02 | no 1413, 3e-03 | **yes** 407, 5e-05 | **yes** 407, 5e-05 |
| HHD_1 | **yes** 150, 5e-16 | **yes** 150, 2e-15 | **yes** 158, 4e-15 | no 11787, 4e-03 | no 856, 4e-08 | no 487, 1e-07 | no 1504, 2e-01 | no 533, 1e-07 | no 533, 1e-07 |
| HHD_2 | **yes** 37, 5e-14 | **yes** 37, 7e-15 | **yes** 47, 4e-14 | **yes** 37, 6e-12 | **yes** 54, 6e-11 | **yes** 45, 4e-14 | **yes** 85, 1e-09 | **yes** 37, 5e-14 | **yes** 37, 7e-15 |
| HHD_3 | no 784, 1e-07 | no 784, 1e-07 | no 781, 5e-10 | no 74817, 8e-04 | no 1107, 3e-03 | no 791, 2e-03 | no 1502, 2e-01 | no 846, 1e-07 | no 846, 1e-07 |
| HHD_4 | no 1014, 1e-05 | no 1014, 1e-05 | no 971, 6e-10 | no 51774, 3e-03 | no 2005, 9e-05 | no 472, 1e-06 | no 1380, 1e-01 | no 984, 2e-05 | no 984, 2e-05 |
| HHD_5 | no 659, 1e-04 | no 659, 1e-04 | no 668, 5e-07 | no 38600, 3e-03 | no 1038, 2e-05 | no 367, 2e-05 | no 1317, 3e-02 | no 913, 2e-05 | no 913, 2e-05 |
| EX14_1_3_MID | no 10, 8e-12 | no 10, 8e-12 | no 13, 8e-12 | no 4056, 2e-07 | **yes** 208, 1e-10 | **yes** 22, 7e-12 | **yes** 156, 6e-10 | no 10, 8e-12 | no 10, 8e-12 |
| EX14_1_3_LO | no 24, 9e-08 | no 24, 9e-08 | **yes** 109, 4e-12 | **yes** 1432, 2e-07 | **yes** 160, 3e-11 | **yes** 108, 9e-12 | **yes** 248, 3e-10 | no 30, 2e-07 | no 30, 2e-07 |
| EX14_1_4_MID | **yes** 19, 0e+00 | **yes** 19, 0e+00 | **yes** 23, 0e+00 | **yes** 16, 1e-09 | **yes** 21, 2e-12 | **yes** 18, 1e-09 | **yes** 30, 1e-09 | **yes** 26, 4e-16 | **yes** 26, 4e-16 |
| EX14_1_4_LO | **yes** 19, 9e-16 | **yes** 19, 9e-16 | **yes** 20, 9e-16 | **yes** 13, 1e-10 | **yes** 24, 3e-10 | **yes** 18, 1e-15 | **yes** 22, 3e-13 | **yes** 16, 1e-15 | **yes** 16, 1e-15 |
| EX14_1_6_LO | **yes** 82, 2e-16 | **yes** 82, 2e-16 | **yes** 65, 2e-16 | **yes** 55, 4e-12 | **yes** 90, 6e-15 | **yes** 90, 6e-11 | **yes** 102, 1e-09 | **yes** 82, 4e-16 | **yes** 82, 4e-16 |
| EX14_1_7_MID | no 364, 3e-07 | no 364, 3e-07 | no 377, 5e-09 | no 48308, 7e-01 | no 437, 3e-09 | no 243, 5e-07 | no 1406, 5e-02 | no 1360, 1e-07 | no 421, 8e-03 |
| EX14_1_8_MID | no 51, 1e-05 | no 51, 1e-05 | no 66, 4e-07 | no 6059, 9e-07 | no 77, 7e-08 | no 55, 2e-07 | no 80, 1e-07 | no 63, 5e-07 | no 63, 5e-07 |
| EX14_1_8_LO | no 43, 2e-06 | no 43, 2e-06 | no 43, 4e-08 | no 1148, 4e-10 | no 147, 9e-06 | no 50, 5e-06 | no 928, 4e-02 | no 43, 2e-06 | no 43, 2e-06 |
| EX14_1_9_MID | **yes** 21, 0e+00 | **yes** 21, 0e+00 | **yes** 22, 0e+00 | **yes** 39, 1e-10 | **yes** 22, 0e+00 | **yes** 20, 1e-11 | **yes** 28, 1e-11 | **yes** 21, 0e+00 | **yes** 21, 0e+00 |
| EX14_1_9_LO | **yes** 14, 0e+00 | **yes** 14, 0e+00 | **yes** 12, 0e+00 | **yes** 21, 6e-14 | **yes** 12, 4e-12 | no 10, 1e-10 | **yes** 13, 0e+00 | **yes** 11, 0e+00 | **yes** 11, 0e+00 |
| FJS_ROSEN_A | **yes** 43, 0e+00 | **yes** 43, 0e+00 | **yes** 44, 0e+00 | **yes** 162, 0e+00 | **yes** 80, 5e-06 | **yes** 55, 0e+00 | **yes** 81, 0e+00 | **yes** 49, 0e+00 | **yes** 49, 0e+00 |
| FJS_ROSEN_B | **yes** 54, 0e+00 | **yes** 54, 0e+00 | **yes** 54, 0e+00 | **yes** 76, 0e+00 | **yes** 81, 2e-09 | **yes** 68, 0e+00 | **yes** 89, 0e+00 | **yes** 62, 0e+00 | **yes** 62, 0e+00 |
| FJS_HELIX_A | **yes** 20, 0e+00 | **yes** 20, 0e+00 | **yes** 21, 0e+00 | **yes** 36, 0e+00 | **yes** 88, 2e-06 | **yes** 20, 0e+00 | **yes** 24, 0e+00 | **yes** 16, 0e+00 | **yes** 16, 0e+00 |
| FJS_POWSING_A | **yes** 25, 0e+00 | **yes** 25, 0e+00 | **yes** 31, 1e-12 | **yes** 15, 0e+00 | **yes** 90, 3e-06 | **yes** 55, 9e-13 | **yes** 22, 0e+00 | **yes** 25, 0e+00 | **yes** 25, 0e+00 |
| FJS_POWSING_B | no 46, 1e-05 | no 46, 1e-05 | **yes** 78, 1e-15 | no 10901, 9e-06 | no 90, 1e-06 | no 50, 2e-05 | no 72, 8e-05 | no 46, 1e-05 | no 46, 1e-05 |
| FJS_BROWNBS_A | **yes** 46, 5e-11 | **yes** 46, 5e-11 | **yes** 46, 5e-11 | no 4001, 5e-01 | **yes** 105, 7e-06 | **yes** 111, 5e-11 | **yes** 17, 5e-11 | **yes** 65, 5e-11 | **yes** 65, 5e-11 |
| FJS_BROWNBS_B | **yes** 45, 0e+00 | **yes** 45, 0e+00 | **yes** 46, 0e+00 | no 4001, 1e+00 | no 108, 8e-03 | **yes** 117, 0e+00 | **yes** 20, 1e-04 | **yes** 61, 0e+00 | **yes** 61, 0e+00 |
| FJS_EXTROS_A | **yes** 236, 1e-04 | **yes** 236, 1e-04 | **yes** 293, 0e+00 | **yes** 15365, 4e-07 | **yes** 401, 1e-05 | **yes** 247, 1e-05 | no 591, 4e-03 | **yes** 268, 1e-04 | **yes** 268, 1e-04 |
| MATHIESEN_1 | **yes** 56, 0e+00 | **yes** 56, 0e+00 | **yes** 44, 0e+00 | **yes** 36, 1e-09 | no 126, 1e-05 | **yes** 42, 2e-10 | **yes** 78, 2e-10 | **yes** 63, 0e+00 | **yes** 43, 1e-15 |
| MATHIESEN_3 | **yes** 107, 0e+00 | **yes** 101, 4e-16 | **yes** 87, 9e-16 | **yes** 84, 3e-10 | no 126, 1e-05 | **yes** 85, 1e-12 | **yes** 116, 6e-13 | **yes** 101, 1e-15 | **yes** 121, 0e+00 |

Finite differences:

| Run | [`lmdif_bc`](../src/lmdif.c) | cmpfit | levmar `bc_dif` | SciPy `trf` | SciPy `dogbox` | lmfit-py | Ceres | `lmdif_bc` mode 2 |
|---|---|---|---|---|---|---|---|---|
| DECONVB | no 1743, 9e-08 | **yes** 1410, 7e-10 | no 58190, 5e-07, **1000 out** | no 1196, 6e-09 | no 104, 9e-01 | no 104003, 8e-04 | no 5985, 6e-05, **37 out** | no 2360, 5e-07 |
| PALMER1 | no 90, 8e-03 | no 165, 3e-02 | no 4824, 7e-02 | no 81, 5e-01 | no 1976, 9e-01 | no 197, 9e-01 | no 167, 1e+00 | no 178, 8e-01 |
| PALMER1A | **yes** 103, 3e-06 | **yes** 108, 3e-07 | **yes** 2152, 2e-05 | **yes** 127, 6e-06 | **yes** 251, 2e-06 | **yes** 669, 3e-06 | no 736, 1e-02 | **yes** 348, 5e-06 |
| PALMER1B | **yes** 70, 2e-07 | **yes** 78, 1e-07 | **yes** 1938, 1e-04 | **yes** 65, 1e-06 | **yes** 60, 1e-07 | **yes** 90, 5e-05 | **yes** 169, 2e-04 | **yes** 121, 2e-06 |
| PALMER5B | no 2003, 3e-01 | no 2023, 4e-01 | no 13693, 2e-02 | **yes** 1675, 1e-05 | **yes** 407, 3e-05 | no 194, 1e-03 | no 28650, 3e-01 | no 2004, 3e-01 |
| PALMER7A | no 1406, 1e-01 | no 1458, 4e-01 | no 8689, 4e-01 | no 3306, 9e-02 | no 790, 1e-01 | no 88, 2e-03 | no 3191, 7e-02 | no 1402, 1e-01 |
| LINVERSE | **yes** 444, 8e-05 | no 816, 5e-04 | no 23524, 3e-03 | no 2892, 8e-04 | no 18935, 4e-02 | no 33, 6e-01 | no 1486, 3e-03 | **yes** 407, 6e-05 |
| HHD_1 | **yes** 150, 4e-15 | **yes** 158, 4e-15 | no 12788, 6e-03, **1000 out** | no 856, 3e-08 | no 488, 1e-07 | no 21, 2e-01 | no 1683, 2e-01, **165 out** | no 533, 1e-07 |
| HHD_2 | **yes** 37, 4e-14 | **yes** 47, 8e-14 | **yes** 41, 2e-10 | **yes** 54, 6e-11 | **yes** 45, 8e-14 | **yes** 40, 3e-12 | **yes** 95, 2e-09 | **yes** 37, 4e-14 |
| HHD_3 | no 784, 2e-07 | no 781, 4e-08 | no 77036, 1e-02, **44 out** | no 1107, 3e-03 | no 791, 2e-03 | no 1528, 2e-04 | no 1679, 2e-01, **176 out** | no 846, 1e-07 |
| HHD_4 | no 1014, 1e-05 | no 961, 7e-06 | no 50116, 2e-03, **339 out** | no 2016, 8e-07 | no 473, 1e-06 | no 3752, 3e-05 | no 1543, 1e-01, **159 out** | no 984, 2e-05 |
| HHD_5 | no 659, 1e-04 | no 668, 5e-07 | no 49468, 5e-03, **255 out** | no 1038, 2e-05 | no 367, 2e-05 | no 774, 4e-05 | no 1473, 3e-02, **150 out** | no 913, 2e-05 |
| EX14_1_3_MID | no 10, 3e-07 | no 14, 1e-09 | no 4997, 2e-07 | **yes** 208, 1e-10 | **yes** 22, 8e-12 | **yes** 70, 9e-06 | **yes** 219, 6e-10 | no 10, 3e-07 |
| EX14_1_3_LO | no 24, 1e-07 | **yes** 109, 6e-12 | **yes** 1483, 1e-07 | **yes** 160, 3e-11 | **yes** 108, 4e-12 | **yes** 111, 8e-06 | **yes** 355, 3e-10 | no 30, 2e-07 |
| EX14_1_4_MID | **yes** 19, 0e+00 | **yes** 23, 0e+00 | **yes** 25, 2e-12 | **yes** 21, 2e-12 | **yes** 18, 1e-09 | **yes** 25, 4e-16 | **yes** 42, 1e-09 | **yes** 26, 9e-16 |
| EX14_1_4_LO | **yes** 19, 0e+00 | **yes** 20, 0e+00 | **yes** 17, 5e-10 | **yes** 24, 3e-10 | **yes** 18, 0e+00 | no 61, 1e-05 | **yes** 31, 3e-13 | **yes** 16, 1e-15 |
| EX14_1_6_LO | **yes** 82, 1e-16 | **yes** 65, 6e-17 | **yes** 61, 4e-12, **2 out** | **yes** 90, 6e-15 | **yes** 90, 6e-11 | **yes** 131, 4e-10 | **yes** 114, 1e-09, **4 out** | **yes** 82, 3e-16 |
| EX14_1_7_MID | no 486, 2e-07 | no 367, 2e-07 | no 49271, 7e-01 | no 437, 2e-07 | no 243, 6e-07 | no 981, 5e-05 | no 1556, 5e-02, **456 out** | no 1663, 3e-07 |
| EX14_1_8_MID | no 51, 1e-05 | no 66, 4e-07 | no 1398, 3e-07 | no 77, 9e-08 | no 55, 2e-07 | no 87, 1e-07 | no 113, 5e-08 | no 63, 5e-07 |
| EX14_1_8_LO | no 43, 2e-06 | no 40, 4e-08 | no 1804, 3e-06 | no 151, 7e-06 | no 50, 5e-06 | no 136, 7e-06 | no 959, 4e-02, **20 out** | no 43, 2e-06 |
| EX14_1_9_MID | **yes** 21, 0e+00 | **yes** 22, 0e+00 | **yes** 58, 4e-10 | **yes** 22, 0e+00 | **yes** 20, 1e-11 | **yes** 28, 0e+00 | **yes** 47, 7e-11 | **yes** 21, 0e+00 |
| EX14_1_9_LO | **yes** 12, 0e+00 | **yes** 12, 0e+00 | **yes** 31, 6e-14 | **yes** 12, 4e-12 | no 10, 1e-10 | **yes** 43, 0e+00 | **yes** 22, 0e+00 | **yes** 11, 0e+00 |
| FJS_ROSEN_A | **yes** 43, 0e+00 | **yes** 44, 0e+00 | **yes** 190, 0e+00, **3 out** | **yes** 80, 5e-06 | **yes** 55, 0e+00 | no 18, 5e-02 | **yes** 117, 0e+00, **14 out** | **yes** 49, 0e+00 |
| FJS_ROSEN_B | **yes** 54, 0e+00 | **yes** 54, 0e+00 | **yes** 92, 0e+00, **3 out** | **yes** 81, 2e-09 | **yes** 68, 0e+00 | no 16, 1e-01 | **yes** 122, 0e+00, **5 out** | **yes** 62, 0e+00 |
| FJS_HELIX_A | **yes** 20, 0e+00 | no 14, 1e-02 | **yes** 44, 0e+00, **12 out** | **yes** 88, 2e-06 | **yes** 20, 0e+00 | **yes** 119, 7e-06 | **yes** 31, 0e+00, **13 out** | **yes** 16, 0e+00 |
| FJS_POWSING_A | **yes** 25, 0e+00 | **yes** 31, 3e-13 | **yes** 18, 0e+00, **1 out** | **yes** 90, 3e-06 | **yes** 55, 9e-13 | no 1896, 5e-04 | **yes** 27, 0e+00, **2 out** | **yes** 25, 0e+00 |
| FJS_POWSING_B | no 51, 2e-06 | no 57, 3e-06 | no 11967, 7e-06 | no 90, 1e-06 | no 50, 2e-05 | no 66, 5e-05 | no 88, 8e-05 | no 51, 2e-06 |
| FJS_BROWNBS_A | **yes** 46, 5e-11 | **yes** 106, 5e-11 | no 5001, 5e-01 | **yes** 105, 7e-06 | **yes** 123, 5e-11 | no 61, 7e-08 | **yes** 24, 5e-11, **2 out** | **yes** 72, 5e-11 |
| FJS_BROWNBS_B | **yes** 45, 0e+00 | **yes** 49, 0e+00 | no 5001, 1e+00 | no 108, 8e-03 | **yes** 125, 5e-04 | no 64, 2e-10 | **yes** 28, 1e-04, **3 out** | **yes** 67, 0e+00 |
| FJS_EXTROS_A | **yes** 236, 1e-04 | **yes** 293, 4e-13 | **yes** 16315, 4e-07, **7884 out** | **yes** 401, 1e-05 | **yes** 258, 1e-05 | no 23, 4e-02 | no 648, 4e-03, **86 out** | **yes** 268, 1e-04 |
| MATHIESEN_1 | **yes** 50, 0e+00 | **yes** 44, 1e-15 | **yes** 41, 4e-09 | no 126, 1e-05 | **yes** 42, 2e-10 | **yes** 151, 7e-13 | **yes** 90, 2e-10 | **yes** 62, 2e-15 |
| MATHIESEN_3 | **yes** 110, 0e+00 | **yes** 87, 6e-16 | **yes** 95, 2e-10 | no 126, 1e-05 | **yes** 86, 5e-24 | **yes** 137, 7e-13 | **yes** 134, 4e-13 | **yes** 121, 0e+00 |

**The current version against the first, per run.** Each cell is the cost in evaluations, first / current version (lower is better), struck out when the run is not solved.

| Run | `lmder_bc`, first / current | `lmstr_bc`, first / current | `lmdif_bc`, first / current | `lmder_bc` mode 2, first / current | `lmstr_bc` mode 2, first / current | `lmdif_bc` mode 2, first / current |
|---|---|---|---|---|---|---|
| DECONVB | ~~20234~~ / 4578 | ~~32562~~ / 3486 | ~~3672~~ / ~~1743~~ | ~~24186~~ / ~~2082~~ | ~~34640~~ / ~~2396~~ | ~~2831~~ / ~~2360~~ |
| PALMER1 | ~~113~~ / ~~90~~ | ~~83~~ / ~~95~~ | ~~90~~ / ~~90~~ | ~~162~~ / ~~162~~ | ~~161~~ / ~~161~~ | ~~178~~ / ~~178~~ |
| PALMER1A | 123 / 103 | 123 / 103 | 123 / 103 | 202 / 334 | 202 / 334 | 202 / 348 |
| PALMER1B | 73 / 70 | 73 / 70 | 73 / 70 | 121 / 121 | 121 / 121 | 121 / 121 |
| PALMER5B | 4515 / 4708 | 4515 / 4708 | ~~2002~~ / ~~2003~~ | 3348 / 3089 | 3348 / 3089 | ~~2000~~ / ~~2004~~ |
| PALMER7A | ~~3928~~ / ~~3916~~ | ~~3928~~ / ~~3916~~ | ~~1404~~ / ~~1406~~ | ~~3934~~ / ~~3958~~ | ~~3934~~ / ~~3958~~ | ~~1404~~ / ~~1402~~ |
| LINVERSE | 308 / 347 | 308 / 347 | 456 / 444 | 307 / 407 | 307 / 407 | ~~4019~~ / 407 |
| HHD_1 | 157 / 150 | 157 / 150 | 157 / 150 | ~~533~~ / ~~533~~ | ~~533~~ / ~~533~~ | ~~533~~ / ~~533~~ |
| HHD_2 | 37 / 37 | 37 / 37 | 37 / 37 | 37 / 37 | 37 / 37 | 37 / 37 |
| HHD_3 | ~~829~~ / ~~784~~ | ~~829~~ / ~~784~~ | ~~829~~ / ~~784~~ | ~~763~~ / ~~846~~ | ~~763~~ / ~~846~~ | ~~763~~ / ~~846~~ |
| HHD_4 | ~~939~~ / ~~1014~~ | ~~939~~ / ~~1014~~ | ~~939~~ / ~~1014~~ | ~~927~~ / ~~984~~ | ~~927~~ / ~~984~~ | ~~927~~ / ~~984~~ |
| HHD_5 | ~~662~~ / ~~659~~ | ~~662~~ / ~~659~~ | ~~662~~ / ~~659~~ | ~~929~~ / ~~913~~ | ~~929~~ / ~~913~~ | ~~929~~ / ~~913~~ |
| EX14_1_3_MID | ~~10~~ / ~~10~~ | ~~10~~ / ~~10~~ | ~~10~~ / ~~10~~ | ~~10~~ / ~~10~~ | ~~10~~ / ~~10~~ | ~~10~~ / ~~10~~ |
| EX14_1_3_LO | ~~32~~ / ~~24~~ | ~~32~~ / ~~24~~ | ~~32~~ / ~~24~~ | ~~24~~ / ~~30~~ | ~~24~~ / ~~30~~ | ~~24~~ / ~~30~~ |
| EX14_1_4_MID | 19 / 19 | 19 / 19 | 19 / 19 | 26 / 26 | 26 / 26 | 26 / 26 |
| EX14_1_4_LO | 19 / 19 | 19 / 19 | 19 / 19 | 16 / 16 | 16 / 16 | 16 / 16 |
| EX14_1_6_LO | 82 / 82 | 82 / 82 | 82 / 82 | 100 / 82 | 100 / 82 | 100 / 82 |
| EX14_1_7_MID | ~~397~~ / ~~364~~ | ~~397~~ / ~~364~~ | ~~380~~ / ~~486~~ | ~~895~~ / ~~1360~~ | ~~439~~ / ~~421~~ | ~~1012~~ / ~~1663~~ |
| EX14_1_8_MID | ~~64~~ / ~~51~~ | ~~64~~ / ~~51~~ | ~~64~~ / ~~51~~ | ~~63~~ / ~~63~~ | ~~63~~ / ~~63~~ | ~~63~~ / ~~63~~ |
| EX14_1_8_LO | ~~35~~ / ~~43~~ | ~~35~~ / ~~43~~ | ~~35~~ / ~~43~~ | ~~35~~ / ~~43~~ | ~~35~~ / ~~43~~ | ~~35~~ / ~~43~~ |
| EX14_1_9_MID | 21 / 21 | 21 / 21 | 21 / 21 | 21 / 21 | 21 / 21 | 21 / 21 |
| EX14_1_9_LO | 11 / 14 | 11 / 14 | 11 / 12 | 11 / 11 | 11 / 11 | 11 / 11 |
| FJS_ROSEN_A | 43 / 43 | 43 / 43 | 43 / 43 | 49 / 49 | 49 / 49 | 49 / 49 |
| FJS_ROSEN_B | 45 / 54 | 45 / 54 | 45 / 54 | 62 / 62 | 62 / 62 | 62 / 62 |
| FJS_HELIX_A | 24 / 20 | 24 / 20 | 24 / 20 | 16 / 16 | 16 / 16 | 16 / 16 |
| FJS_POWSING_A | 30 / 25 | 30 / 25 | 30 / 25 | 30 / 25 | 30 / 25 | 30 / 25 |
| FJS_POWSING_B | ~~46~~ / ~~46~~ | ~~46~~ / ~~46~~ | ~~51~~ / ~~51~~ | ~~46~~ / ~~46~~ | ~~46~~ / ~~46~~ | ~~51~~ / ~~51~~ |
| FJS_BROWNBS_A | 46 / 46 | 46 / 46 | 46 / 46 | 61 / 65 | 61 / 65 | 67 / 72 |
| FJS_BROWNBS_B | 45 / 45 | 45 / 45 | 45 / 45 | 64 / 61 | 64 / 61 | 71 / 67 |
| FJS_EXTROS_A | 249 / 236 | 249 / 236 | 249 / 236 | 270 / 268 | 270 / 268 | 270 / 268 |
| MATHIESEN_1 | 77 / 56 | 71 / 56 | 92 / 50 | 84 / 63 | 56 / 43 | 60 / 62 |
| MATHIESEN_3 | 114 / 107 | 99 / 101 | 104 / 110 | 114 / 101 | 108 / 121 | 121 / 121 |

**With the fixing rule, per run.** The drivers of the fixing-rule table of [12.2](#122-the-second-hard-set), whose instances of the FJS problems and of Mathiesen, and a few costs on PALMER1 and LINVERSE, differ from those above; each cell is the cost in evaluations (lower is better), struck out when the run is not solved.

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

The performance profiles below were computed before the fixing rule.

**Performance profiles** [[DM02]](#ref-dm02), defined as in [12.1](#121-the-hard-bound-constrained-problems), over the 32 runs (dimensionless, higher is better). The last two tables compare the two versions and cmpfit by themselves, so their $`r = 1`$ columns differ from the first two.

| Analytic Jacobian, current version, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` | 0.25 | 0.56 | 0.62 | 0.62 | 0.66 |
| `lmstr_bc` | 0.28 | 0.56 | 0.62 | 0.62 | 0.66 |
| cmpfit | 0.09 | 0.53 | 0.62 | 0.62 | 0.62 |
| levmar `bc_der` | 0.25 | 0.38 | 0.41 | 0.41 | 0.44 |
| SciPy `trf` | 0.03 | 0.38 | 0.38 | 0.50 | 0.53 |
| SciPy `dogbox` | 0.22 | 0.50 | 0.56 | 0.62 | 0.62 |
| Ceres | 0.06 | 0.38 | 0.50 | 0.53 | 0.53 |

| Finite differences, current version, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` | 0.28 | 0.59 | 0.59 | 0.59 | 0.59 |
| cmpfit | 0.09 | 0.56 | 0.56 | 0.59 | 0.59 |
| levmar `bc_dif` | 0.12 | 0.25 | 0.34 | 0.38 | 0.41 |
| SciPy `trf` | 0.03 | 0.38 | 0.38 | 0.50 | 0.53 |
| SciPy `dogbox` | 0.25 | 0.47 | 0.53 | 0.59 | 0.59 |
| lmfit-py | 0.00 | 0.19 | 0.31 | 0.38 | 0.38 |
| Ceres | 0.06 | 0.25 | 0.50 | 0.50 | 0.53 |

| Analytic Jacobian, both versions and cmpfit, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmder_bc` (current version) | 0.41 | 0.66 | 0.66 | 0.66 | 0.66 |
| `lmder_bc` (first version) | 0.34 | 0.62 | 0.62 | 0.62 | 0.62 |
| `lmstr_bc` (current version) | 0.44 | 0.66 | 0.66 | 0.66 | 0.66 |
| `lmstr_bc` (first version) | 0.34 | 0.62 | 0.62 | 0.62 | 0.62 |
| cmpfit | 0.19 | 0.62 | 0.62 | 0.62 | 0.62 |

| Finite differences, both versions and cmpfit, $`\pi(r)`$ (higher is better) | $`r = 1`$ | 2 | 4 | 8 | 16 |
|---|---|---|---|---|---|
| `lmdif_bc` (current version) | 0.44 | 0.59 | 0.59 | 0.59 | 0.59 |
| `lmdif_bc` (first version) | 0.28 | 0.56 | 0.59 | 0.59 | 0.59 |
| cmpfit | 0.16 | 0.56 | 0.59 | 0.59 | 0.59 |

**Not verified:** the results are from one platform and compiler, and several runs change with multiply-add contraction (DECONVB: [appendix A](#appendix-a-the-fixed-limitations)); most reference solutions are computed, not published; the EX14 starts are ours, and the handbook's were not checked; the FJS problems are our adaptation, not the TOMS 774 generator; costs count an analytic Jacobian as $`n`$ evaluations even when $`f`$ comes with it (cmpfit with `side` = 3, Ceres).

### D.3 The easier problems

**Setup.** Run once, with an early first version. Ubuntu 24.04 x86_64, gcc 13.3 with `-O3`, double precision.
- cminpack in that state, the long forms with MINPACK's defaults, the settings of [`lmder1`](../src/lmder1.c): `ftol` = `xtol` = $`\sqrt{\varepsilon} \approx 1.49 \cdot 10^{-8}`$, `gtol` = 0, `mode` 1 and `factor` 100.
- cmpfit 1.5 at [`96b39e1`](https://github.com/acinostroza/cmpfit/blob/96b39e17853e21c6079794f907333e61b5406c31/mpfit.c), default configuration, with its `fixed` flag for $`\ell_j = u_j`$.
- levmar 2.6, `dlevmar_bc_der` and `dlevmar_bc_dif`, with at most 1000 iterations.
- SciPy 1.16.1 `least_squares`, `trf` and `dogbox`, with the analytic Jacobian and with `2-point` differences.

For SciPy, whose `nfev` does not count the evaluations of its difference Jacobians, a `2-point` Jacobian is counted as $`n`$ evaluations, as an analytic one is; this is consistent with the equal totals of its two variants (2534 and 2032).

**The [`lmdif_bc`](../src/lmdif.c) numbers predate the fix of its difference retry** on the helical valley ([5.8](#58-finite-differences-lmdif_bc)). With the fix, the helical valley and the bounded Watson problems with $`n = 6`$ and $`n = 9`$ reach the best $`\|f\|`$, which gives 35 solved problems; no other run changes, except combustion (523 calls instead of 534, with the same solution). The other `lmdif_bc` figures were not measured again. The comparison also predates the first-iteration scaling rule of [5.7](#57-the-scaling), which among its problems changes only combustion (fewer calls, the same solution), and the current version.

