# Global convergence of the bounded solvers

**TL;DR.** In exact arithmetic, for continuously differentiable residuals with a bounded level set, [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) either stop at a stationary point or drive the stationarity measure $`\|P(x_k - g_k) - x_k\|`$ to 0, so every limit point is stationary; the whole sequence converges to an isolated limit point where $`J`$ has no null direction tangent to the box. Identification of the active bounds and [`lmdif_bc`](../src/lmdif.c) are not covered.

**Abstract.** cminpack's bounded Levenberg-Marquardt solvers keep MINPACK's iteration and, when a bound is finite, fix the variables on a bound that the Levenberg-Marquardt step moves outward and recompute the step of the others, shorten each step to stay in the box, repair it so that it keeps the bounds that a backtracking projected-gradient (Cauchy) step makes active, and test it against that Cauchy step. This document proves the global convergence of `lmder_bc` and `lmstr_bc`, as implemented, in `mode` 1 and 2, with the stopping tests off. The hypotheses are that $`f`$ is continuously differentiable on an open set containing the box, that the level set of the starting point is bounded, and exact arithmetic. Two safeguards of the implementation make these hypotheses enough: a step of [`lmpar`](../src/lmpar.c), first or recomputed, longer than 1.1 times its radius is scaled back, and the Cauchy search ends with a last try at a step length for which its decrease test provably holds. The conclusion is that either the solver stops at a stationary point, or the stationarity measure tends to 0, so that every limit point is stationary. A corollary, from Theorem 6.5 of Burke, Moré and Toraldo, gives convergence of the whole sequence to an isolated limit point at which $`J`$ has no null direction in the tangent cone orthogonal to the gradient. The proof is direct, in the pattern of the unconstrained trust-region proofs of Conn, Gould and Toint: it rests on a Cauchy decrease bound, a lower bound on the length of the Levenberg-Marquardt step for small radii, and the radius rules, after the rescaling of the radii with the scaling is shown to be a change of scaling. It does not cover the identification of the active bounds, the finite-difference solver `lmdif_bc`, rounding errors, or where the stopping tests end the iteration. An appendix relates the method to the hypotheses of the published theorems.

## 1. Introduction

The bounded solvers minimize $`\phi(x) = \tfrac12\|f(x)\|^2`$ subject to $`\ell \le x \le u`$ ([§2.1 of the study](box-constraints.md#21-the-problem)). They run MINPACK's trust-region Levenberg-Marquardt iteration ([§2.2](box-constraints.md#22-minpacks-levenberg-marquardt-iteration)), with the changes of [§5](box-constraints.md#51-one-iteration) when a bound is finite. The study's [§6](box-constraints.md#6-convergence) states what is known for MINPACK, lists the hypotheses of the published theorems for bounds, and summarizes the result proved here.

Every result taken from a paper is cited with its number and printed page, and was checked against the paper or book. The references are those of the [study](box-constraints.md#15-references).

[Section 2](#2-setting-and-notation) sets the notation and explains why the proof is direct. [Section 3](#3-the-algorithm) states the algorithm as implemented, and the hypotheses. Sections [4](#4-lemma-1-the-lm-step) to [8](#8-lemmas-5-and-6-short-lm-steps-and-the-radius-rules) prove the lemmas: the properties of [`lmpar`](../src/lmpar.c)'s output, the rescaling as a change of scaling, the Cauchy step, the step taken, and the radius rules. [Section 9](#9-the-theorem) proves the theorem, [section 10](#10-corollary-convergence-of-the-whole-sequence) the corollary, and [section 11](#11-what-is-not-proved) lists what is not proved. [Section 12](#12-remark-the-method-without-the-two-safeguards) says what the two safeguards add. The [appendix](#appendix-relation-to-the-published-theorems) compares the method with the hypotheses of the published theorems.

## 2. Setting and notation

### 2.1 Notation

The box is $`\Omega = \{x : \ell \le x \le u\}`$, with $`\ell_j \in [-\infty, \infty)`$, $`u_j \in (-\infty, \infty]`$ and $`\ell_j \le u_j`$. $`J`$ is the Jacobian of $`f`$, $`g = J^\top f = \nabla\phi`$, and $`P`$ clips each component onto $`[\ell_j, u_j]`$. Norms without a subscript are Euclidean. The stationarity measure is

```math
\chi(x) = \|P(x - g(x)) - x\| ,
```

so that $`x \in \Omega`$ is stationary if and only if $`\chi(x) = 0`$. It has the same zero set as the measure $`\|P(x - g) - x\|_\infty/(1 + \|g\|_\infty)`$ that [`tlmbcc`](../examples/tlmbcc.c) checks. $`\chi`$ is continuous on $`\Omega`$ wherever $`g`$ is.

The **active set** $`\mathcal A(x)`$ is the set of bounds that $`x`$ is on: the pairs $`(j, \ell)`$ with $`x_j = \ell_j`$ and $`(j, u)`$ with $`x_j = u_j`$. The **level set** is $`\mathcal L = \{x \in \Omega : \phi(x) \le \phi(x_0)\}`$.

Iterations are counted as in [[BMT90]](box-constraints.md#ref-bmt90) (p. 314): $`k`$ counts trial steps, and $`x_{k+1} = x_k`$ after a rejected one. At trial $`k`$: $`J_k = J(x_k)`$, $`f_k`$, $`g_k`$; the scaling $`D_k = \mathrm{diag}(d_{1,k}, \dots, d_{n,k})`$ with $`d_{j,k} > 0`$; the radius $`\Delta_k > 0`$ and the radius of the Levenberg-Marquardt (LM) step $`\Delta_{L,k} > 0`$. The **model** is the Gauss-Newton one,

```math
q_k(s) = g_k^\top s + \tfrac12\|J_k s\|^2 = \tfrac12\|f_k + J_k s\|^2 - \phi(x_k),
\qquad
\mathrm{dec}_k(s) = -q_k(s) ,
```

the study's $`q`$ shifted so that $`q_k(0) = 0`$; it is the quadratic model (3.2) of [[BMT90]](box-constraints.md#ref-bmt90) (p. 313) with $`B_k = J_k^\top J_k`$. The **frozen set** $`F_k`$ is that of [§5.2](box-constraints.md#52-freezing): $`\ell_j = u_j`$, or $`x_{k,j} = \ell_j`$ and $`g_{k,j} > 0`$, or $`x_{k,j} = u_j`$ and $`g_{k,j} < 0`$. $`\tilde J_k`$ is $`J_k`$ with the columns in $`F_k`$ set to zero, $`\tilde g_k = \tilde J_k^\top f_k`$ ($`g_k`$ with the components in $`F_k`$ set to zero), and $`S_k = \{v : v_j = 0 \text{ for } j \in F_k\}`$. For $`v \in S_k`$, $`J_k v = \tilde J_k v`$, so the decrease that the code computes from the QR factorization $`\tilde J_k\Pi = QR`$ ([§5.4](box-constraints.md#54-the-exact-predicted-reduction)) is exactly $`\mathrm{dec}_k(v)`$. Every step below lies in $`S_k`$.

The constants of the method (all dimensionless):

| Constant | Value | Role |
|---|---|---|
| $`\mu_0 = \kappa`$ | 0.1 | decrease test of the Cauchy step, and the safeguard |
| $`\eta_1`$ | $`10^{-4}`$ | acceptance of a step |
| $`\eta_2`$ | 3/4 | very successful step |
| | 1.1 | [`lmpar`](../src/lmpar.c)'s tolerance on $`\|Dp\|`$, and the scale-back |
| | 60 | halvings of the Cauchy search |
| $`2(1 - \mu_0)`$ | 1.8 | numerator of the last try |

### 2.2 Approach

Theorem 5.4 of [[BMT90]](box-constraints.md#ref-bmt90) (pp. 325-326) gives the conclusion sought, but it needs its conditions (3.5)-(3.8) at every iteration for the projected path $`P(x_k - \alpha\nabla\phi(x_k))`$ of one fixed inner product; its remark on scaling (pp. 316-317) changes the norms, not the path. The Cauchy path here is $`P(x_k - tD_k^{-2}g_k)`$, which is BMT90's path in the variables $`y = D_k x`$, and these change with $`k`$. Moreover, a backtracking search that starts at the trust-region boundary does not establish the conditions (3.6)-(3.7) at every iteration, and MINPACK's radius rule departs from BMT90's after a Gauss-Newton step. [[CGT88a]](box-constraints.md#ref-cgt88a) allow the scaled path ((7), p. 435), but for their generalized Cauchy point ((9)-(13), pp. 435-436), which is not the one used here. So the proof is direct, in the pattern of Theorems 6.4.5 and 6.4.6 of [[CGT00]](box-constraints.md#ref-cgt00) (pp. 136-139, unconstrained). It needs only a Cauchy decrease bound, valid at every iteration, a lower bound on the length of the LM step when the radius is small, and the radius rules.

## 3. The algorithm

### 3.1 One iteration

The algorithm is that of `lmcore` ([`src/lmder.c`](../src/lmder.c)), `lmstrcore` ([`src/lmstr.c`](../src/lmstr.c)) and `lmbc_step` ([`src/lmbc.c`](../src/lmbc.c)), with at least one finite bound. At trial $`k`$, with $`x_k \in \Omega`$:

**1. Stop** if $`x_k`$ is stationary. (In exact arithmetic, the `gtol` test with `gtol` = 0 fires exactly then: MINPACK's `gnorm` skips the zero columns, so it is 0 if and only if $`\tilde g_k = 0`$, that is, $`g_{k,j} = 0`$ for every $`j \notin F_k`$, which is stationarity.)

**2. LM step** ([§2.2](box-constraints.md#22-minpacks-levenberg-marquardt-iteration), [§5.3](box-constraints.md#53-shortening-and-snapping)). With $`\hat\Delta_k = \min(\Delta_k, \Delta_{L,k})`$, [`lmpar`](../src/lmpar.c), called with $`\tilde J_k`$, $`D_k`$ and $`\hat\Delta_k`$, returns $`\lambda_k \ge 0`$ and $`p^{\mathrm{lm}}_k`$. $`\Delta_L`$ is **binding** if $`\Delta_{L,k} < \Delta_k`$ and $`\lambda_k > 0`$. The **scale-back** sets

```math
p_k = \min\Bigl(1, \frac{1.1\,\hat\Delta_k}{\|D_k p^{\mathrm{lm}}_k\|}\Bigr)\, p^{\mathrm{lm}}_k ,
```

and marks the step as shortened if the factor is below 1. On every trial of the first outer iteration (before the first successful step), MINPACK's first-iteration rule then sets $`\Delta_k \leftarrow \min(\Delta_k, \|D_kp_k\|)`$ and $`\Delta_{L,k} \leftarrow \min(\Delta_{L,k}, \|D_kp_k\|)`$; steps 3 to 8 use these values.

**3. Fixing and shortening** ([§5.3](box-constraints.md#53-shortening-and-snapping)). Let $`p = p_k`$ and $`\hat\Delta'_k = \min(\Delta_k, \Delta_{L,k})`$ with the radii after the first-iteration rule, so $`\hat\Delta'_k \le \hat\Delta_k`$ and $`\hat\Delta'_k \le \Delta_k`$. While $`p`$ moves a variable $`j \notin F_k`$ on a bound outward ($`p_j < 0`$ with $`x_{k,j} = \ell_j`$, or $`p_j > 0`$ with $`x_{k,j} = u_j`$), and at most $`n`$ times (a **fixing round**): let $`X`$ be the set of the variables $`j \notin F_k`$ on a bound with $`p_j = 0`$ or moving outward; move the columns of $`X`$ to the end of the factorization by Givens rotations, call [`lmpar`](../src/lmpar.c) on the leading block, for $`D_k`$ restricted to the other variables and the radius $`\hat\Delta'_k`$, set $`p_j = 0`$ for $`j \in X`$ and the other components to its step, $`\tilde p`$, move the columns back, and scale $`p`$ back to $`\|D_kp\| \le 1.1\,\hat\Delta'_k`$ as in step 2. Each round fixes at least one variable that the previous ones did not, so the rounds end. Then zero the components of $`p`$ in $`F_k`$ and those that still move a variable on a bound outward; scale the result by the largest $`\alpha \le 1`$ that keeps $`x_k + \alpha p`$ in $`\Omega`$, with the blocking component set exactly on its bound. Call the result $`\hat s_k`$. Then $`x_k + \hat s_k \in \Omega`$, $`\hat s_k \in S_k`$ and $`\|D_k\hat s_k\| \le \|D_kp\|`$.

**4. Cauchy step** ([§5.5](box-constraints.md#55-the-safeguard-the-cauchy-step)). Let $`s_k(t) = P(x_k - t D_k^{-2} g_k) - x_k`$ and $`t_0 = \Delta_k/\|D_k^{-1}g_k\|`$ (the full radius, not $`\hat\Delta_k`$). The trial values are $`t_0 2^{-i}`$ for $`i = 0, \dots, 59`$, then the **last try**

```math
\hat t_k = \min\Bigl(t_0, \frac{1.8}{\hat\beta_k}\Bigr), \qquad \hat\beta_k = \|R\,\Pi^\top D_k^{-1}\|_F^2 = \|\tilde J_k D_k^{-1}\|_F^2
```

($`\hat t_k = t_0`$ if $`\hat\beta_k = 0`$). The Cauchy step $`s_{C,k} = s_k(t_C)`$ is taken at the first trial value $`t_C`$ with

```math
g_k^\top s_k(t_C) < 0 \quad\text{and}\quad \mathrm{dec}_k(s_k(t_C)) \ge \mu_0\,\bigl(-g_k^\top s_k(t_C)\bigr) ,
```

and $`x_{C,k} = x_k + s_{C,k}`$. The search **succeeds** if some trial value passes.

**5. Repair and safeguard.** If the search succeeded, let $`I_k = \{j : x_{C,k,j} \in \{\ell_j, u_j\}\}`$; the repaired step is

```math
s^R_{k,j} = \begin{cases} s_{C,k,j} & j \in I_k,\\ \hat s_{k,j} & j \notin I_k,\end{cases}
\qquad
s_k = \begin{cases} s^R_k & \text{if } \mathrm{dec}_k(s^R_k) > 0 \text{ and } \mathrm{dec}_k(s^R_k) \ge \kappa\,\mathrm{dec}_k(s_{C,k}),\\ s_{C,k} & \text{otherwise.}\end{cases}
```

($`s^R_k = \hat s_k`$ if $`\hat s_k`$ already keeps the bounds active at $`x_{C,k}`$.) If the search failed, there is no repair: $`s_k = \hat s_k`$ if $`\mathrm{dec}_k(\hat s_k) > 0`$, and $`s_k = 0`$ otherwise. The flag $`\nu_k \in \{0, 1\}`$ (the code's `shortened`) is 1 if the step was scaled back, if step 3 made a fixing round, if $`\alpha < 1`$ or a component was zeroed in step 3, if $`s^R_k \ne \hat s_k`$, or if $`s_k = s_{C,k}`$. Under exact arithmetic (A0 below), snapping moves only the blocking component, so $`\nu_k = 1`$ whenever $`s_k \ne p_k`$. The predicted reduction and the directional derivative (`prered`, `dirder`) are those of the step $`s_k`$.

**6. Ratio test.** $`\rho_k = (\phi(x_k) - \phi(x_k + s_k))/\mathrm{dec}_k(s_k)`$ (MINPACK sets $`\rho_k = 0`$ when the predicted reduction is 0). If $`\rho_k \ge \eta_1`$, $`x_{k+1} = x_k + s_k`$ (successful); otherwise $`x_{k+1} = x_k`$. (MINPACK's `actred` = −1 when $`\|f(x_k + s_k)\| \ge 10\|f_k\|`$, or NaN, gives $`\rho_k < 0`$ either way.)

**7. Radius** ([§5.6](box-constraints.md#56-the-trust-region-radii)). A step is *good* if $`\rho_k > 1/4`$ and ($`\lambda_k = 0`$ or $`\rho_k \ge 3/4`$). With $`\tau_k \in [0.1, 0.5]`$ MINPACK's poor-step factor (computed from `actred` and `dirder`; $`\tau_k \le 0.5`$ needs `dirder` < 0, that is, $`g_k^\top s_k < 0`$):

```math
\Delta_{k+1} =
\begin{cases}
\tau_k \min(\Delta_k, 10\|D_k s_k\|) & \rho_k \le 1/4,\\
\max(\Delta_k, 2\|D_k s_k\|) & \text{good},\ \nu_k = 1,\\
\Delta_k & \text{good},\ \nu_k = 0,\ \Delta_L \text{ binding},\\
2\|D_k s_k\| & \text{good},\ \nu_k = 0,\ \text{not binding},\\
\Delta_k & 1/4 < \rho_k < 3/4,\ \lambda_k > 0 .
\end{cases}
```

**8. LM radius.** $`\Delta_{L,k+1} = \min(\Delta'_{L}, \Delta_{k+1})`$, with

```math
\Delta'_{L} =
\begin{cases}
\tau_k \min(\Delta_{L,k}, 10\|D_k s_k\|) & \rho_k \le 1/4,\\
\max(2\|D_k s_k\|, \Delta_{L,k}/2) & \text{good},\ \nu_k = 1,\\
2\|D_k s_k\| & \text{good},\ \nu_k = 0,\ \Delta_L \text{ binding},\\
\Delta_{k+1} & \text{good},\ \nu_k = 0,\ \text{not binding},\\
\Delta_{L,k} & 1/4 < \rho_k < 3/4,\ \lambda_k > 0 .
\end{cases}
```

**9. New point.** After a successful step: a new Jacobian, a new $`F_{k+1}`$, and the scaling update ([§5.7](box-constraints.md#57-the-scaling)). With `mode` 1, $`d_{j,k+1} = \max(d_{j,k}, \|\tilde J_{k+1} e_j\|)`$ for the variables not on a bound, and $`d_{j,k+1} = d_{j,k}`$ for those on a bound; at the start, $`d_{j,0} = \|\tilde J_0 e_j\|`$, or 1 if that is zero or if $`x_{0,j}`$ is on a bound. With `mode` 2, $`D_k = D_0`$, the user's. After a rejected step, nothing changes.

**10. Rescaling** (`mode` 1, after every successful step). With $`r_k = \|D_{k+1}s_k\|/\|D_k s_k\|`$, if $`r_k > 1`$, multiply $`\Delta_{k+1}`$ and $`\Delta_{L,k+1}`$ by $`r_k`$, and `lmpar`'s starting value of $`\lambda`$ by $`1/r_k^2`$.

**Stopping tests.** The theorem is about the sequence generated when no stopping test other than step 1 fires: `ftol` = `xtol` = `gtol` = 0, no `maxfev` limit, and no `info` 6 to 8 tests (with the machine precision replaced by 0, as in exact arithmetic, these never fire: `prered` and $`\Delta`$ stay positive, and `info` 8 would be step 1). The `ftol` and `xtol` tests, including the `xtol` test's omission of the variables whose $`d_j`$ is still exactly 1, only decide where the solver stops. With `xtol` = 0, the restart of [§5.6](box-constraints.md#56-the-trust-region-radii), which accepts a rejected step that decreased $`\phi`$ instead of an `xtol` stop and resets the radii, never occurs either: its condition, that of the `xtol` test, $`\Delta \le \text{xtol}\cdot\|Dx\|`$, would need $`\Delta = 0`$.

**[`lmstr_bc`](../src/lmstr.c)** builds the same $`R`$ factor by Givens rotations and freezes its columns ([§5.9](box-constraints.md#59-lmstr_bc)); in exact arithmetic, its gradient $`g = R^\top Q^\top f`$, its model, its $`\hat\beta_k`$ and every step are those of [`lmder_bc`](../src/lmder.c), so everything below applies to it.

### 3.2 Hypotheses

- **(P)** $`f`$ is continuously differentiable on an open set containing $`\Omega`$, and $`\mathcal L`$ is bounded.
- **(A0)** Exact arithmetic. In particular, the snapping tolerance $`\varepsilon_{\mathrm M}\max(|\ell_j|, |x_j|)`$ of [§5.3](box-constraints.md#53-shortening-and-snapping) ($`\varepsilon_{\mathrm M}`$ the machine precision) is replaced by 0: only the blocking component is snapped, which is exact.

Under (P), $`\mathcal L`$ is compact and $`M = \sup_{\mathcal L}\|J\| < \infty`$. A successful step has $`\rho_k \ge \eta_1 > 0`$, so $`\mathrm{dec}_k(s_k) > 0`$ and $`\phi(x_{k+1}) < \phi(x_k)`$: every iterate is in $`\mathcal L`$.

The proof builds up its results in this order (an arrow from A to B: B rests on A, directly or through the results between them):

```mermaid
flowchart TD
    L1["lmpar's step (Lemma 1)"] --> L2["the rescaling is a change of scaling (Lemma 2)"]
    L2 --> L3["Cauchy decrease (Lemma 3)"]
    L3 --> L4["the step taken (Lemma 4)"]
    L3 --> L5["the LM step is not short for small radii (Lemma 5)"]
    L4 --> L6["the radius rules (Lemma 6)"]
    L4 --> L7["small radii give very successful steps (Lemma 7)"]
    L5 --> L8["liminf χ = 0 (Lemma 8)"]
    L6 --> L8
    L7 --> L8
    L8 --> T["χ(x_k) → 0 (Theorem)"]
    T --> C["convergence of the whole sequence (Corollary)"]
```

## 4. Lemma 1: the LM step

**Lemma 1.** Under A0, at a non-stationary $`x_k`$:

- (a) $`p^{\mathrm{lm}}_k \in S_k`$, and so $`p_k \in S_k`$;
- (b) if $`\lambda_k > 0`$, $`(\tilde J_k^\top\tilde J_k + \lambda_k D_k^2)\,p^{\mathrm{lm}}_k = -\tilde g_k`$;
- (c) if $`\lambda_k = 0`$, $`p_k = p^{\mathrm{lm}}_k`$ minimizes $`q_k`$ over $`S_k`$;
- (d) if $`\lambda_k > 0`$, $`\lambda_k \le \max(\mathtt{dwarf}, \|D_k^{-1}\tilde g_k\|/\hat\Delta_k)`$, where `dwarf` is [`lmpar`](../src/lmpar.c)'s floor, the smallest positive number;
- (e) $`\|D_kp_k\| \le 1.1\,\hat\Delta_k`$, and $`\|D_kp_k\| \le 1.1\,\Delta_k`$ for the radius $`\Delta_k`$ after the first-iteration rule; $`p_k = p^{\mathrm{lm}}_k`$ unless the step was scaled back;
- (f) after a fixing round of step 3, $`p \in S_k`$, $`p_j = 0`$ for the variables fixed in that round, and $`\|D_kp\| \le 1.1\,\hat\Delta'_k \le 1.1\,\Delta_k`$; in exact arithmetic, moving the columns back restores $`R`$ up to the signs of its rows, so the later computations at $`x_k`$ are those without the round.

*Proof.* (b) holds on every exit with $`\lambda > 0`$, since `lmpar` returns the $`\lambda`$ of its last solve. `lmpar` returns $`\lambda = 0`$ only on its Gauss-Newton exit, before it iterates, with MINPACK's basic solution, which is a least-squares solution of $`\tilde J_k p \approx -f_k`$ because the factorization is column-pivoted ([`lmder`](../src/lmder.c) calls [`qrfac`](../src/qrfac.c) with pivoting, and [`lmstr`](../src/lmstr.c) factors again with pivoting when its $`R`$ is singular). That exit has $`\|D_kp^{\mathrm{lm}}_k\| \le 1.1\hat\Delta_k`$, so the step is not scaled back, and $`p_k = p^{\mathrm{lm}}_k`$ minimizes $`q_k`$ over $`S_k`$: (c). The basic solution is zero on the zero columns, which gives (a) for $`\lambda = 0`$; for $`\lambda > 0`$, row $`j \in F_k`$ of (b) reads $`\lambda_k d_{j,k}^2 p^{\mathrm{lm}}_{k,j} = 0`$. cminpack's `lmpar` also has an exit for `dxnorm` = 0, which MINPACK's does not have; with $`\lambda > 0`$, $`p = 0`$ means $`\tilde g_k = 0`$ by (b), a stationary point, so it never fires here.

(d) Let $`\hat g = D^{-1}\tilde g \ne 0`$, $`H = D^{-1}\tilde J^\top\tilde JD^{-1}`$, positive semidefinite, and for $`\lambda > 0`$, $`Dp_\lambda = -(H + \lambda I)^{-1}\hat g`$, the step of (b) in the variables $`y = Dx`$. Let $`\psi(\lambda) = 1/\|Dp_\lambda\| - 1/\hat\Delta`$. By Lemma 7.3.1 of [[CGT00]](box-constraints.md#ref-cgt00) (p. 183), $`\psi`$ is strictly increasing and concave on $`(0, \infty)`$, and on $`[0, \infty)`$ if $`H`$ is nonsingular. So for $`\lambda`$ and $`\mu`$ there, $`\psi(\mu) \le \psi(\lambda) + \psi'(\lambda)(\mu - \lambda) = \psi'(\lambda)(\mu - \lambda^+)`$, where $`\lambda^+ = \lambda - \psi(\lambda)/\psi'(\lambda)`$ is the Newton iterate. Hence **$`\lambda^+ \le \mu`$ for every $`\mu`$ with $`\psi(\mu) \ge 0`$**, the argument of Lemmas 7.3.2 and 7.3.3 of [[CGT00]](box-constraints.md#ref-cgt00) (pp. 185-186) with $`\mu`$ in place of the root. `lmpar`'s correction `par + parc` is this Newton iterate (Moré's iteration (5.4), [[Mor78]](box-constraints.md#ref-mor78), p. 110), and its initial lower bound `parl`, when $`\tilde J`$ has full rank, is the Newton iterate from $`\lambda = 0`$ ([[Mor78]](box-constraints.md#ref-mor78), p. 111). Since $`\|(H + \lambda I)^{-1}\| \le 1/\lambda`$, $`\|Dp_\lambda\| \le \|\hat g\|/\lambda`$, so $`\psi(\mathrm{paru}_0) \ge 0`$ for $`\mathrm{paru}_0 = \|\hat g\|/\hat\Delta`$. Then:
- `parl` $`\le \mathrm{paru}_0`$: the initial `parl` is 0 or a Newton iterate; later, `parl` is set to `par` only when `fp` > 0, that is, $`\psi(\mathtt{par}) < 0 \le \psi(\mathrm{paru}_0)`$, so $`\mathtt{par} < \mathrm{paru}_0`$;
- `paru` starts at $`\mathrm{paru}_0`$ and only decreases;
- the starting `par` is clipped to [`parl`, `paru`]; if that gives 0, it is replaced by `gnorm/dxnorm` $`< \mathrm{paru}_0`$, since the Gauss-Newton `dxnorm` exceeds $`1.1\hat\Delta`$ when `lmpar` iterates;
- at the start of an iteration, `par` = 0 is replaced by $`\max(\mathtt{dwarf}, 0.001\,\mathtt{paru}) \le \max(\mathtt{dwarf}, \mathrm{paru}_0)`$;
- at the end of an iteration, $`\mathtt{par} = \max(\mathtt{parl}, \mathtt{par} + \mathtt{parc}) \le \mathrm{paru}_0`$.

The returned $`\lambda > 0`$ is the last `par` used, which is one of these.

(e) The scale-back gives $`\|D_kp_k\| \le 1.1\hat\Delta_k \le 1.1\Delta_k`$ before the first-iteration rule. If that rule lowers $`\Delta_k`$, it sets $`\Delta_k = \|D_kp_k\|`$.

(f) Givens rotations act on the rows of $`R`$ and of $`Q^\top f`$, so after each move $`R = \bar Q^\top\tilde J_k\bar\Pi`$ is upper triangular for some orthogonal $`\bar Q`$ and the new column order $`\bar\Pi`$, with the updated $`Q^\top f = \bar Q^\top f_k`$. The leading block $`R_{11}`$, of the $`n_r`$ columns not in $`X`$, then satisfies $`R_{11}^\top R_{11} = \bar\Pi_1^\top\tilde J_k^\top\tilde J_k\bar\Pi_1`$ and $`R_{11}^\top(Q^\top f)_{1:n_r} = \bar\Pi_1^\top\tilde g_k`$, since the rows of $`R`$ below $`n_r`$ are zero in these columns: `lmpar` sees the least-squares problem of $`\tilde J_k`$ restricted to those columns. The columns in $`F_k`$ are zero, and stay zero under rotations; so, with $`\lambda > 0`$, row $`j \in F_k`$ of `lmpar`'s equation (b) reads $`\lambda d_{j,k}^2\tilde p_j = 0`$, and on the Gauss-Newton exit the zero diagonal of such a column ends MINPACK's basic solution before it, which is therefore 0 there, as in (a). The components in $`X`$ are set to 0, and the scale-back gives the bound, with $`\hat\Delta'_k \le \Delta_k`$. A variable fixed in a round has $`p_j = 0`$ afterwards, so the next round's $`X`$ contains it, and the variable that triggers the round, which moves outward, is not in the previous $`X`$: $`X`$ grows strictly. Finally, moving the columns back gives an upper triangular $`R' = Q'^\top\tilde J_k\Pi`$ in the original order $`\Pi`$. Column pivoting made the first $`r = \mathrm{rank}\,\tilde J_k`$ columns of $`\tilde J_k\Pi`$ independent and the rest of $`R`$ zero below row $`r`$; by the uniqueness of the QR factorization of a matrix of full column rank, applied to these $`r`$ columns, the first $`r`$ columns of $`Q'`$ are those of $`Q`$ up to signs, so the first $`r`$ rows of $`R' = Q'^\top\tilde J_k\Pi`$ and the first $`r`$ components of $`Q'^\top f`$ are those of $`R`$ and $`Q^\top f`$ up to the same signs. Below row $`r`$, $`R`$ and $`R'`$ are zero (the other columns are in the span of the first $`r`$), and only components of $`Q^\top f`$ that face zero rows of $`R`$ can differ, so that `lmpar`'s step, $`R^\top Q^\top f`$ and the model do not depend on them. $`\square`$

The recomputed step is the step of `lmpar` for a smaller problem, so (b) and (d) hold for it with $`\tilde J_k`$ and $`\tilde g_k`$ restricted to the columns not in $`X`$, whose $`\|D^{-1}\tilde g\|`$ is at most that of the whole; but (c) can fail: in the new order, $`R_{11}`$ need not reveal the rank, and the basic solution of a rank-deficient $`R_{11}`$ need not be a least-squares solution. Nothing below uses (b) to (d) for it: (c) and (d) enter only through $`p_k`$ in case E of Lemma 6, where $`\nu_k = 0`$, so step 3 made no round.

The scale-back changes the step only on `lmpar`'s 10th exit: its other exits return $`\|Dp\| \le 1.1\hat\Delta`$ ([§2.2](box-constraints.md#22-minpacks-levenberg-marquardt-iteration)).

## 5. Lemma 2: the rescaling is a change of scaling

Let $`\varrho_0 = 1`$, $`\varrho_{k+1} = \varrho_k r_k`$ after a successful step where step 10 rescales, and $`\varrho_{k+1} = \varrho_k`$ otherwise (always, with `mode` 2).

**Lemma 2.** (a) With `mode` 1, $`1 \le \varrho_k \le C := \prod_j d_j^{\max}/d_{j,0}`$, where $`d_j^{\max} = \sup_k d_{j,k} \le \max(1, M)`$. Hence, with either mode, for all $`k`$ and $`j`$,

```math
0 < d_{\mathrm{lo}} \le d_{j,k}/\varrho_k \le d_{\mathrm{hi}} < \infty,
\qquad
d_{\mathrm{lo}} = \min_j d_{j,0}/C,\quad d_{\mathrm{hi}} = \max(1, M) \quad (\text{mode } 1),
```

and $`d_{\mathrm{lo}} = \min_j d_{j,0}`$, $`d_{\mathrm{hi}} = \max_j d_{j,0}`$ with `mode` 2.

(b) The points $`x_k`$, steps $`p_k`$, $`s_{C,k}`$, $`s_k`$, ratios $`\rho_k`$ and flags $`\nu_k`$ are those of steps 1 to 9 (without step 10), run with the scaling sequence $`D_k/\varrho_k`$, the radii $`\Delta_k/\varrho_k`$ (whose update follows step 7), the positive LM radii $`\Delta_{L,k}/\varrho_k`$, and an [`lmpar`](../src/lmpar.c) whose outputs $`(p^{\mathrm{lm}}_k, \varrho_k^2\lambda_k)`$ have the properties of Lemma 1 for these arguments, with `dwarf` replaced by $`\lambda_{\min} = C^2\,\mathtt{dwarf}`$ in Lemma 1 (d) ($`\lambda_{\min}`$ = `dwarf` with `mode` 2).

The run of (b) is not the algorithm started from $`D_0`$ without rescaling: its scaling is not produced by step 9, and its `lmpar` outputs need not be those of `lmpar` called with the scaled arguments, since `dwarf` and the starting value of $`\lambda`$ do not scale. It is a run of steps 1 to 9 with a given scaling sequence, which is all the proof needs.

*Proof.* (a) With `mode` 1, $`D`$ never decreases, so $`r_k \le \max_j d_{j,k+1}/d_{j,k} \le \prod_j d_{j,k+1}/d_{j,k}`$, since every factor is at least 1, and step 10 rescales only when $`r_k > 1`$. The product over $`k`$ telescopes: $`1 \le \varrho_k \le \prod_j d_{j,k}/d_{j,0} \le C`$. $`d_{j,k}`$ is either $`d_{j,0}`$, a column norm at $`x_0`$ or 1, or a column norm of $`\tilde J`$ at an iterate, which is in $`\mathcal L`$; so $`d_j^{\max} \le \max(1, M)`$. Then $`d_{j,k}/\varrho_k \in [d_{j,0}/C, d_j^{\max}]`$. With `mode` 2, $`\varrho_k = 1`$ and $`D_k = D_0`$.

(b) Each rule is invariant under $`(D, \Delta, \Delta_L, \lambda) \mapsto (D/c, \Delta/c, \Delta_L/c, c^2\lambda)`$ for $`c > 0`$, except the constant of Lemma 1 (d):
- `lmpar`'s output: $`c^2\lambda\,(D/c)^2 = \lambda D^2`$, so Lemma 1 (b) holds with the same $`p`$; (a) and (c) do not involve $`D`$; $`\lambda = 0`$ if and only if $`c^2\lambda = 0`$; $`\|(D/c)^{-1}\tilde g\|/(\hat\Delta/c) = c^2\|D^{-1}\tilde g\|/\hat\Delta`$, so (d) holds with $`c^2\,\mathtt{dwarf}`$ in place of `dwarf`, and with $`c = 1/\varrho_k`$, $`\varrho_k^2\,\mathtt{dwarf} \le C^2\,\mathtt{dwarf}`$ by (a);
- the scale-back and the first-iteration rule compare $`\|Dp\|`$ with $`1.1\hat\Delta`$ and $`\Delta`$, and are homogeneous of degree 1 in $`(\Delta, \Delta_L, \|Dp\|)`$;
- the fixing rounds choose $`X`$ from $`x_k`$, the bounds and the signs of the components of $`p`$, and their `lmpar` calls and scale-backs transform as the first ones; Lemma 1 (f) does not involve `dwarf`;
- the Cauchy path: $`t_0 \mapsto t_0/c^2`$ and $`x - (t/c^2)(D/c)^{-2}g = x - tD^{-2}g`$, so the 60 trial points are the same; $`\hat\beta \mapsto c^2\hat\beta`$, so $`\hat t \mapsto \hat t/c^2`$ and the last trial point is the same;
- freezing, shortening, the repair, the safeguard and $`\rho`$ do not involve $`D`$, $`\Delta`$ or $`\lambda`$;
- the radius rules of steps 7 and 8 are $`\tau\min(\cdot, 10\|Ds\|)`$, $`\max(\cdot, 2\|Ds\|)`$, $`\max(2\|Ds\|, \Delta_L/2)`$, $`2\|Ds\|`$, the current radius and minima of these, all homogeneous of degree 1; the branch depends on $`\rho`$, $`\nu`$, $`\lambda > 0`$ and $`\Delta_L < \Delta`$, all invariant; $`\tau`$ depends on `actred` and `dirder`, which do not involve $`D`$.

By induction on $`k`$: if at trial $`k`$ the two runs have the same $`x_k`$ and the scaled quantities above, they make the same choices, and the rules give $`\Delta'_{k+1} = h(\Delta_k, \|D_k s_k\|, \dots)`$ for some degree-1 homogeneous $`h`$. Step 10 then sets $`\Delta_{k+1} = r_k\Delta'_{k+1}`$ (or $`\Delta'_{k+1}`$, with $`\varrho_{k+1} = \varrho_k`$), so $`\Delta_{k+1}/\varrho_{k+1} = h(\Delta_k/\varrho_k, \|(D_k/\varrho_k) s_k\|, \dots)`$, the rule of step 7 in the run of (b); likewise for $`\Delta_L`$, which stays positive. After a rejected step, nothing changes. $`\square`$

So the bounds of the theorems on the scaling hold for the equivalent run, with a lower bound worse by the factor $`C`$, which can be huge (on HS25, $`C \ge 2.9\cdot 10^8`$), and its scaling is not monotone. **From now on, $`D_k`$, $`\Delta_k`$, $`\Delta_{L,k}`$ and $`\lambda_k`$ denote the scaling, radii and parameter of the equivalent run of (b)**, with the bounds $`d_{\mathrm{lo}}`$, $`d_{\mathrm{hi}}`$ of (a) and the constant $`\lambda_{\min}`$ in Lemma 1 (d). Define

```math
G = \frac{M\,\|f(x_0)\|}{d_{\mathrm{lo}}} \ \ge\ \|D_k^{-1}g_k\|,
\qquad
\beta = \frac{M^2}{d_{\mathrm{lo}}^2} \ \ge\ \|J_k D_k^{-1}\|^2,
\qquad
\bar t = \frac{2(1-\mu_0)}{\beta},
\qquad
\underline t = \frac{\bar t}{2n},
\qquad
c_D = \min\Bigl(d_{\mathrm{lo}}, \frac{1}{d_{\mathrm{hi}}}\Bigr),
```

($`\bar t = \underline t = \infty`$ if $`\beta = 0`$). The bounds hold because $`x_k \in \mathcal L`$, so $`\|f_k\| \le \|f(x_0)\|`$ and $`\|J_k\| \le M`$. Let $`\beta_k = \|\tilde J_kD_k^{-1}\|^2 \le \beta`$ and $`\bar t_k = 2(1-\mu_0)/\beta_k \ge \bar t`$. Since the Frobenius norm of an $`m \times n`$ matrix is at least its 2-norm and at most $`\sqrt n`$ times it, $`\beta_k \le \hat\beta_k \le n\beta_k \le n\beta`$.

## 6. Lemma 3: the scaled projected path and the Cauchy search

Fix a trial $`k`$ with $`x = x_k`$ not stationary, and drop the index $`k`$. In the variables $`y = Dx`$, the box is $`\{D\ell \le y \le Du\}`$, the gradient of $`\phi`$ is $`D^{-1}g`$, the model Hessian is $`D^{-1}J^\top JD^{-1}`$, and clipping commutes with a positive diagonal scaling, so

```math
v(t) := D\,s(t) = P_y(y - t D^{-1}g) - y
```

is the projected-gradient path (3.4) of [[BMT90]](box-constraints.md#ref-bmt90) (p. 314) in the variables $`y`$. For each $`j`$, let $`a_j = |g_j|/d_j`$ and $`b_j \in [0, \infty]`$ the distance, in $`y_j`$, from $`y_j`$ to the bound in the direction $`-g_j`$. Then $`|v_j(t)| = \min(t a_j, b_j)`$, with the sign of $`-g_j`$. Let $`\hat\chi = \|v(1)\|`$, the scaled stationarity measure.

**Lemma 3.**

- (a) $`s(t) \in S`$ for every $`t \ge 0`$, and $`s(t) \ne 0`$ for $`t > 0`$.
- (b) $`\|D s(t)\| \le t\|D^{-1}g\|`$, so $`\|Ds(t)\| \le \Delta`$ for $`t \le t_0`$; $`\|Ds(t)\|^2 \le t\,(-g^\top s(t))`$; $`\|Ds(t)\|`$ is nondecreasing and $`\|Ds(t)\|/t`$ nonincreasing in $`t`$.
- (c) $`-g^\top s(t) \ge \min(t, 1)\,\hat\chi^2`$ for every $`t > 0`$.
- (d) $`q(s(t)) \le (1 - \beta_k t/2)\, g^\top s(t)`$, so the decrease test of step 4 holds for every $`t \in (0, \bar t_k]`$. Hence the search succeeds, at $`t_C \ge \min(t_0, 0.9/\hat\beta_k)`$, and the branch of step 5 for a failed search is never taken.
- (e) $`\mathrm{dec}(s_C) \ \ge\ \mu_0\,\hat\chi^2 \min\bigl(1,\ \Delta/\|D^{-1}g\|,\ 0.9/\hat\beta_k\bigr)`$.
- (f) $`c_D\,\chi(x) \le \hat\chi \le \|D^{-1}\tilde g\|`$.
- (g) For $`t \in (0, \bar t_k]`$, $`\mathrm{dec}(s(t)) \ge \mu_0\min(t,1)\,\hat\chi^2`$. If $`\lambda = 0`$, then $`\mathrm{dec}(p) \ge \mu_0\,\hat\chi^2\min(1, \bar t_k)`$ and $`\|Dp\| \ge \mathrm{dec}(p)/\|D^{-1}g\|`$.

By (b), the Cauchy step satisfies Moré's length condition, (3.3) of [[Mor88]](box-constraints.md#ref-mor88) (p. 6), with the constant 1.

*Proof.* (a) For $`j \in F`$, $`x_j`$ is on a bound and $`x_j - t g_j/d_j^2`$ is beyond it (or $`\ell_j = u_j`$), so $`s_j(t) = 0`$. If $`s(t) = 0`$ for some $`t > 0`$, every $`j`$ has $`g_j = 0`$ or $`b_j = 0`$ with $`-g_j`$ pointing out of the box, which is stationarity.

(b) $`|v_j(t)| \le t a_j`$ gives the first bound, and $`|v_j(t)|^2 \le t a_j |v_j(t)| = t\,(-g_j/d_j)\,v_j(t)`$, summed over $`j`$, gives the second, since $`(D^{-1}g)^\top v = g^\top s`$; this is the inequality that [[BMT90]](box-constraints.md#ref-bmt90) derive from (2.6) (p. 324). The monotonicity is Lemma 2.4 of [[BMT90]](box-constraints.md#ref-bmt90) (p. 312), and is visible from $`|v_j(t)| = \min(t a_j, b_j)`$.

(c) $`-g^\top s(t) = \sum_j a_j\min(t a_j, b_j)`$ and $`\hat\chi^2 = \sum_j \min(a_j, b_j)^2`$. For $`t \le 1`$, $`a_j\min(t a_j, b_j) \ge t\,a_j\min(a_j, b_j) \ge t\min(a_j, b_j)^2`$; for $`t \ge 1`$, $`a_j\min(t a_j, b_j) \ge \min(a_j, b_j)^2`$.

(d) Since $`s(t) \in S`$, $`Js(t) = \tilde Js(t)`$ and $`q(s(t)) = g^\top s(t) + \tfrac12\|\tilde JD^{-1}v(t)\|^2 \le g^\top s(t) + \tfrac12\beta_k\|v(t)\|^2 \le (1 - \beta_k t/2)\,g^\top s(t)`$ by (b). For $`t \le \bar t_k`$, $`1 - \beta_k t/2 \ge \mu_0`$, and $`g^\top s(t) < 0`$ by (a) and (b), so the test holds. If the search stops at $`t_0`$, $`t_C = t_0`$. If it stops at $`t_02^{-i}`$ with $`1 \le i \le 59`$, the value $`2t_C`$ failed, so $`2t_C > \bar t_k`$ and $`t_C > \bar t_k/2 \ge 0.9/\hat\beta_k`$. Otherwise it reaches the last try, $`\hat t = \min(t_0, 1.8/\hat\beta_k) \le \bar t_k`$ since $`\hat\beta_k \ge \beta_k`$, where the test holds, and $`\hat t \ge \min(t_0, 0.9/\hat\beta_k)`$. (If $`\hat\beta_k = 0`$, $`\tilde J = 0`$, and the test holds at $`t_0`$.)

(e) $`\mathrm{dec}(s_C) \ge \mu_0(-g^\top s_C) \ge \mu_0\min(t_C, 1)\,\hat\chi^2`$ by the test and (c), and (d) bounds $`t_C`$, with $`t_0 = \Delta/\|D^{-1}g\|`$.

(f) Componentwise, $`|\chi(x)_j| = \min(|g_j|, b_j/d_j)`$ and $`|v_j(1)| = \min(|g_j|/d_j, b_j)`$, and $`\min(a/d, d\,b) \ge \min(1/d, d)\min(a, b)`$. For the second inequality, $`|v_j(1)| \le a_j = |\tilde g_j|/d_j`$ for $`j \notin F`$, and $`v_j(1) = 0`$ for $`j \in F`$ by (a).

(g) The first bound follows from (d) and (c). If $`\lambda = 0`$, $`p`$ minimizes $`q`$ over $`S`$ (Lemma 1 (c)), and $`s(t) \in S`$, so $`\mathrm{dec}(p) \ge \mathrm{dec}(s(t))`$ for $`t = \min(1, \bar t_k)`$. Finally $`\mathrm{dec}(p) \le -g^\top p \le \|D^{-1}g\|\,\|Dp\|`$. $`\square`$

## 7. Lemma 4: the step taken

A repaired step takes each component from $`\hat s_k`$ or from $`s_{C,k}`$, so its length is bounded by the constant

```math
\mu_2 = \sqrt{1 + 1.1^2} = \sqrt{2.21} \approx 1.487 ,
```

which plays the role of the constant $`\mu_2`$ of condition (3.8) of [[BMT90]](box-constraints.md#ref-bmt90) (p. 316).

**Lemma 4.** Under A0, if $`x_k`$ is not stationary, the step $`s_k`$ satisfies:

- (a) $`x_k + s_k \in \Omega`$ and $`s_k \in S_k`$;
- (b) $`\mathrm{dec}_k(s_k) \ge \kappa\,\mathrm{dec}_k(s_{C,k}) > 0`$;
- (c) $`\|D_k s_k\| \le \mu_2\Delta_k`$, and $`\|D_k s_k\| \le 1.1\Delta_k`$ unless $`s_k = s^R_k \ne \hat s_k`$;
- (d) $`\mathcal A(x_{C,k}) \subset \mathcal A(x_k + s_k)`$: the bounds active at the Cauchy point stay active (H6 of [§6.2 of the study](box-constraints.md#62-the-theory-for-bounds));
- (e) $`g_k^\top s_k < 0`$.

*Proof.* By Lemma 3 (d), the search succeeds, so $`s_k`$ is $`s_{C,k}`$ or $`s^R_k`$. If $`s_k = s_{C,k}`$, (a) and (d) are clear, (b) is $`\kappa \le 1`$ with $`\mathrm{dec}_k(s_{C,k}) \ge \mu_0(-g_k^\top s_{C,k}) > 0`$, and (c) is $`\|D_k s_{C,k}\| \le \Delta_k`$ (Lemma 3 (b)). Otherwise $`s_k = s^R_k`$, and (b) is the test of step 5.

(a) For $`j \in I_k`$, $`x_{k,j} + s^R_{k,j} = x_{C,k,j} \in [\ell_j, u_j]`$; for $`j \notin I_k`$, it is $`x_{k,j} + \hat s_{k,j} \in [\ell_j, u_j]`$ (step 3). If $`j \in F_k`$, $`x_{k,j}`$ is on a bound and the projection brings $`x_{k,j} - t g_{k,j}/d_{j,k}^2`$ back to it, so $`j \in I_k`$ and $`s^R_{k,j} = s_{C,k,j} = 0`$.

(c) $`I_k`$ and its complement split the components, so, by Lemma 3 (b), step 3, and Lemma 1 (e) and (f),

```math
\|D_k s^R_k\|^2 \le \|D_k s_{C,k}\|^2 + \|D_k \hat s_k\|^2 \le \Delta_k^2 + (1.1\Delta_k)^2 = \mu_2^2\,\Delta_k^2 ;
```

if $`s^R_k = \hat s_k`$, the bound is $`1.1\Delta_k`$.

(d) For $`j \in I_k`$, $`x_{k,j} + s^R_{k,j} = x_{C,k,j}`$.

(e) $`0 < \mathrm{dec}_k(s_k) = -g_k^\top s_k - \tfrac12\|J_k s_k\|^2 \le -g_k^\top s_k`$. $`\square`$

## 8. Lemmas 5 and 6: short LM steps and the radius rules

**Lemma 5 (the LM step is not short for small radii).** If $`\lambda_k > 0`$ and $`p_k = p^{\mathrm{lm}}_k`$, then $`\|D_kp_k\| \ge \|D_k^{-1}\tilde g_k\|/(\beta + \lambda_k)`$. Hence, if $`\chi(x_k) \ge \epsilon`$, $`\hat\Delta_k = \Delta_k`$ and

```math
\Delta_k \ \le\ \delta_{LM} := \frac{\epsilon'}{\beta + \lambda_{\min}},
\qquad \epsilon' = c_D\,\epsilon ,
```

then $`\|D_kp_k\| \ge \Delta_k/2`$.

*Proof.* With the notation of the proof of Lemma 1 (d), $`\|H\| \le \beta`$, so the eigenvalues of $`(H + \lambda I)^{-1}`$ are at least $`1/(\beta + \lambda)`$, whatever the rank of $`\tilde J`$, and $`\|Dp\| \ge \|\hat g\|/(\beta + \lambda)`$. By Lemma 3 (f), $`\|\hat g\| \ge \hat\chi \ge \epsilon'`$. If $`\lambda \le \|\hat g\|/\Delta`$, then $`\|Dp\| \ge \Delta\|\hat g\|/(\beta\Delta + \|\hat g\|) \ge \Delta/2`$, since $`\beta\Delta \le \beta\,\delta_{LM} \le \epsilon' \le \|\hat g\|`$. Otherwise $`\lambda \le \lambda_{\min}`$ by Lemma 1 (d), and $`\|Dp\| \ge \epsilon'/(\beta + \lambda_{\min}) = \delta_{LM} \ge \Delta`$. $`\square`$

So [`lmpar`](../src/lmpar.c)'s exits other than the normal one can return a step with $`\|Dp\| < \Delta/2`$ only when $`\Delta`$ is large compared with $`\hat\chi/\beta`$. They do: with $`J = \begin{pmatrix}1 & 1\\ 0 & 0\end{pmatrix}`$, $`f = (-1, 0)`$, $`D = \mathrm{diag}(10, 0.1)`$ and $`\Delta = 1`$, `lmpar` returns $`\lambda \approx 10^{-18}`$ and $`\|Dp\| \approx 0.1\,\Delta`$, close to the smallest $`\|Dp\|`$ among the least-squares steps; here $`\|D^{-1}g\|/\beta \approx 0.1`$.

**Lemma 6 (the radius rules).** Under A0, for every trial $`k`$ at a non-stationary $`x_k`$:

- (a) $`\Delta_{L,k}`$ enters only through $`\hat\Delta_k`$ in step 2 and the binding test; the Cauchy step, the safeguard, $`\rho_k`$ and the rules for $`\Delta`$ use $`\Delta_k`$. So Lemmas 3 and 4 hold whatever the values $`\Delta_{L,k} > 0`$.
- (b) If $`\rho_k < \eta_1`$ (rejected), $`\Delta_{k+1} \le \tfrac12\Delta_k`$.
- (c) $`\Delta_{k+1} \le \sigma_3\Delta_k`$ with $`\sigma_3 = 2\mu_2 \approx 2.97`$.
- (d) If $`\rho_k \ge 3/4`$, then $`\Delta_{k+1} \ge \Delta_k`$, except in one case **(E)**: $`s_k = p_k = p^{\mathrm{lm}}_k`$, $`\Delta_L`$ is not binding, and $`\Delta_{k+1} = 2\|D_k p_k\| < \Delta_k`$. In case E with $`\lambda_k > 0`$, $`\hat\Delta_k = \Delta_k`$.

*Proof.* (a) is the definition of the algorithm (steps 2 and 4 to 7). (b) A rejected step has $`\rho_k < 10^{-4} \le 1/4`$, and $`\tau_k \le 0.5`$ since $`g_k^\top s_k < 0`$ (Lemma 4 (e)). (c) The other values are $`\Delta_k`$, $`2\|D_k s_k\|`$ and $`\max(\Delta_k, 2\|D_ks_k\|)`$, at most $`2\mu_2\Delta_k`$ by Lemma 4 (c). (d) For $`\rho_k \ge 3/4`$, the value is $`\max(\Delta_k, 2\|D_ks_k\|) \ge \Delta_k`$ if $`\nu_k = 1`$; $`\Delta_k`$ if $`\nu_k = 0`$ and $`\Delta_L`$ is binding; and $`2\|D_kp_k\|`$ otherwise, where $`\nu_k = 0`$ gives $`s_k = p_k`$, not scaled back, so $`p_k = p^{\mathrm{lm}}_k`$. In the last case, if the first-iteration rule lowered $`\Delta_k`$, then $`\|D_kp_k\| = \Delta_k`$ and $`2\|D_kp_k\| > \Delta_k`$, which is not E; otherwise, with $`\lambda_k > 0`$, not binding means $`\Delta_{L,k} \ge \Delta_k`$, so $`\hat\Delta_k = \Delta_k`$. $`\square`$

Case E with $`\lambda_k = 0`$ is MINPACK's rule after a Gauss-Newton step; with $`\lambda_k > 0`$ it needs a short step from one of `lmpar`'s other exits. Lemma 3 (g) and Lemma 5 bound these steps from below; that is how the proof below handles case E.

## 9. The theorem

**Theorem (global convergence).** Assume (P) and A0, and run [`lmder_bc`](../src/lmder.c) or [`lmstr_bc`](../src/lmstr.c), in `mode` 1 or 2, without the stopping tests other than step 1. Then either the solver stops at a stationary point after finitely many trials, or it generates an infinite sequence $`\{x_k\} \subset \mathcal L`$ with

```math
\lim_{k\to\infty} \chi(x_k) = 0 .
```

Consequently, every limit point of $`\{x_k\}`$ is stationary, $`\{x_k\}`$ has at least one, and the distance from $`x_k`$ to the set of stationary points in $`\mathcal L`$ tends to 0.

The conclusion is that of Theorem 5.4 of [[BMT90]](box-constraints.md#ref-bmt90) (p. 325), every limit point stationary, which does not need a bounded level set but then says nothing if there is no limit point. Under (P), $`\mathcal L`$ is compact and $`\chi`$ continuous, so $`\lim\chi(x_k) = 0`$ is equivalent here to every limit point being stationary; it is the form of Theorem 11 of [[CGT88a]](box-constraints.md#ref-cgt88a) (p. 450). The theorem does not use Lemma 4 (d), which matters only for identification.

In what follows, the solver does not stop, so no $`x_k`$ is stationary, and $`\phi(x_k)`$ is nonincreasing and bounded below by 0, hence convergent.

**Lemma 7 (small radii give very successful steps).** For every $`\epsilon > 0`$ there is a $`\delta(\epsilon) > 0`$ such that, if $`\chi(x_k) \ge \epsilon`$ and $`\Delta_k \le \delta(\epsilon)`$, then $`\rho_k \ge 3/4`$.

*Proof.* Let $`\delta_0 = G\min(1, \underline t)`$, $`K = \{z \in \Omega : \mathrm{dist}(z, \mathcal L) \le \mu_2\delta_0/d_{\mathrm{lo}}\}`$, which is compact, and $`\omega`$ a modulus of continuity of $`\nabla\phi`$ on $`K`$. Let $`\chi(x_k) \ge \epsilon`$ and $`\Delta_k \le \delta_0`$. By Lemma 3 (f), $`\hat\chi_k \ge c_D\epsilon`$. Since $`\Delta_k/\|D_k^{-1}g_k\| \ge \Delta_k/G`$, $`0.9/\hat\beta_k \ge \underline t`$ and $`\Delta_k/G \le \min(1, \underline t)`$, Lemma 3 (e) and Lemma 4 (b) give

```math
\mathrm{dec}_k(s_k) \ \ge\ \kappa\mu_0\,c_D^2\epsilon^2\,\frac{\Delta_k}{G} .
```

By Lemma 4 (c), $`\|s_k\| \le \|D_ks_k\|/d_{\mathrm{lo}} \le \mu_2\Delta_k/d_{\mathrm{lo}}`$, so the segment $`[x_k, x_k + s_k]`$ is in $`K`$ ($`\Omega`$ is convex). By the mean-value theorem, for some $`\theta \in (0, 1)`$,

```math
\bigl|\phi(x_k + s_k) - \phi(x_k) - q_k(s_k)\bigr|
= \bigl|(\nabla\phi(x_k + \theta s_k) - g_k)^\top s_k - \tfrac12\|J_ks_k\|^2\bigr|
\le \bigl(\omega(\|s_k\|) + \tfrac12 M^2\|s_k\|\bigr)\|s_k\| .
```

Since $`1 - \rho_k = (\phi(x_k + s_k) - \phi(x_k) - q_k(s_k))/\mathrm{dec}_k(s_k)`$,

```math
|1 - \rho_k| \ \le\ \Bigl(\omega\bigl(\tfrac{\mu_2\Delta_k}{d_{\mathrm{lo}}}\bigr) + \tfrac12 M^2\tfrac{\mu_2\Delta_k}{d_{\mathrm{lo}}}\Bigr)\frac{\mu_2\,G}{d_{\mathrm{lo}}\,\kappa\mu_0\,c_D^2\,\epsilon^2} ,
```

which tends to 0 with $`\Delta_k`$. Choose $`\delta(\epsilon) \le \delta_0`$ such that the right side is at most 1/4. $`\square`$

**Lemma 8.** $`\liminf_{k\to\infty}\chi(x_k) = 0`$.

*Proof.* Suppose that $`\chi(x_k) \ge \epsilon > 0`$ for all $`k \ge k_0`$, and let $`\epsilon' = c_D\epsilon \le \hat\chi_k`$.

*Finitely many successful steps.* Then $`x_k = \bar x`$ for $`k \ge k_1`$, every step is rejected, and $`\Delta_k \to 0`$ by Lemma 6 (b) (the first-iteration rule only lowers $`\Delta_k`$). For $`\Delta_k \le \delta(\epsilon)`$, Lemma 7 makes the step successful: a contradiction.

*Infinitely many successful steps.* On a successful step $`k \ge k_0`$, by $`\rho_k \ge \eta_1`$, Lemma 4 (b) and Lemma 3 (e),

```math
\phi(x_k) - \phi(x_{k+1}) \ \ge\ \eta_1\,\mathrm{dec}_k(s_k) \ \ge\ \eta_1\kappa\mu_0\,\epsilon'^2 \min\Bigl(1,\ \frac{\Delta_k}{G},\ \underline t\Bigr). \qquad\text{(9.1)}
```

The left side sums to at most $`\phi(x_0)`$, so $`\Delta_k \to 0`$ along the successful steps. Between two successful steps $`k_i < k_{i+1}`$, $`\Delta_k \le \sigma_3\Delta_{k_i}`$ by Lemma 6 (b) and (c), so $`\Delta_k \to 0`$. Let

```math
\delta_{GN} = \frac{2\mu_0\,\epsilon'^2\min(1, \bar t)}{G} .
```

Choose $`k_2 \ge k_0`$ with $`\Delta_k \le \min(\delta(\epsilon), \delta_{GN}, \delta_{LM})`$ for $`k \ge k_2`$. For $`k \ge k_2`$, Lemma 7 gives $`\rho_k \ge 3/4`$, and Lemma 6 (d) gives $`\Delta_{k+1} \ge \Delta_k`$, except in case E. In case E with $`\lambda_k = 0`$, Lemma 3 (g) gives $`2\|D_kp_k\| \ge 2\mu_0\epsilon'^2\min(1, \bar t)/G = \delta_{GN} \ge \Delta_k`$. In case E with $`\lambda_k > 0`$, $`\hat\Delta_k = \Delta_k`$ and $`p_k = p^{\mathrm{lm}}_k`$, so Lemma 5 gives $`2\|D_kp_k\| \ge \Delta_k`$. Either way case E does not occur, so $`\Delta_k \ge \Delta_{k_2} > 0`$ for every $`k \ge k_2`$, which contradicts $`\Delta_k \to 0`$. $`\square`$

*Proof of the theorem.* If the solver stops, it is at a stationary point (step 1). Otherwise, suppose that $`\chi(x_k) \ge 2\epsilon`$ for infinitely many $`k`$, for some $`\epsilon > 0`$. By Lemma 8, there are indices $`\underline k_1 < \overline k_1 \le \underline k_2 < \overline k_2 \le \cdots`$ such that $`\chi(x_{\underline k_i}) \ge 2\epsilon`$, $`\chi(x_{\overline k_i}) < \epsilon`$, and $`\chi(x_k) \ge \epsilon`$ for $`\underline k_i \le k < \overline k_i`$ (take $`\overline k_i`$ the first index after $`\underline k_i`$ with $`\chi < \epsilon`$, and $`\underline k_{i+1}`$ the next index after $`\overline k_i`$ with $`\chi \ge 2\epsilon`$). Then (9.1) holds on the successful steps with $`\underline k_i \le k < \overline k_i`$, with $`\epsilon' = c_D\epsilon`$. Its left side tends to 0, since $`\phi(x_k)`$ converges, so for $`i`$ large enough the minimum in (9.1) is $`\Delta_k/G`$, and, with $`\|x_{k+1} - x_k\| = \|s_k\| \le \mu_2\Delta_k/d_{\mathrm{lo}}`$ (Lemma 4 (c)),

```math
\phi(x_k) - \phi(x_{k+1}) \ \ge\ c\,\|x_{k+1} - x_k\|,
\qquad c = \frac{\eta_1\kappa\mu_0\,\epsilon'^2\, d_{\mathrm{lo}}}{G\,\mu_2} .
```

This also holds on the rejected steps, where both sides are 0. Summing from $`\underline k_i`$ to $`\overline k_i - 1`$,

```math
\|x_{\overline k_i} - x_{\underline k_i}\| \ \le\ \frac{\phi(x_{\underline k_i}) - \phi(x_{\overline k_i})}{c} \ \longrightarrow\ 0 .
```

$`\chi`$ is uniformly continuous on the compact $`\mathcal L`$, so $`\chi(x_{\underline k_i}) - \chi(x_{\overline k_i}) \to 0`$. But this difference is greater than $`\epsilon`$: a contradiction. Hence $`\chi(x_k) \to 0`$.

The sequence is in the compact $`\mathcal L`$, so it has limit points, and at a limit point $`x^*`$, $`\chi(x^*) = 0`$ by continuity. If the distance from $`x_k`$ to the (closed) set of stationary points in $`\mathcal L`$ did not tend to 0, a subsequence would stay at a distance $`\ge \epsilon`$ and have a limit point, which is stationary: a contradiction. $`\square`$

## 10. Corollary: convergence of the whole sequence

**Corollary.** Under the assumptions of the theorem, let $`x^*`$ be a limit point of $`\{x_k\}`$ such that

```math
w \in T(x^*),\quad g(x^*)^\top w = 0,\quad w \ne 0 \ \Longrightarrow\ \|J(x^*)\,w\| > 0 , \qquad\text{(10.1)}
```

where $`T(x^*)`$ is the tangent cone of $`\Omega`$ at $`x^*`$ (for example, $`J(x^*)`$ has full column rank). If $`x^*`$ is an isolated limit point, then $`x_k \to x^*`$. This is the case, in particular, if $`x^*`$ is a strict local minimizer of $`\phi`$ on $`\Omega`$ ([[BMT90]](box-constraints.md#ref-bmt90), Theorem 6.1, p. 327), or the only stationary point in a neighbourhood of $`x^*`$ (by the theorem, every limit point is stationary).

*Proof.* This is Theorem 6.5 of [[BMT90]](box-constraints.md#ref-bmt90) (p. 329), whose proof (pp. 329-330) uses: their Lemma 6.4 (pp. 328-329), which holds for any sequence in $`\Omega`$; the quadratic model (6.3) with $`\{B_k\}`$ bounded, here $`B_k = J_k^\top J_k`$ with $`\|B_k\| \le M^2`$; $`q_k(s_k) \le 0`$ and (6.5), $`g_k^\top s_k \le 0`$, which hold by Lemma 4 (b) and (e); the stationarity of $`x^*`$, which the theorem gives; and (6.4) (p. 329) at the limit point $`B^*`$ of $`\{B_k\}`$ along a subsequence $`x_k \to x^*`$. Since $`J`$ is continuous, $`B^* = J(x^*)^\top J(x^*)`$, and (6.4) is (10.1). [[BMT90]](box-constraints.md#ref-bmt90) state (6.4) for every limit point of $`\{(x_k, B_k)\}`$, but their proof uses it only at $`x^*`$. The proof uses no property of the radius, the scaling or the Cauchy point. $`\square`$

Theorem 6.6 and Corollary 6.7 of [[BMT90]](box-constraints.md#ref-bmt90) (pp. 330-331) replace (6.5) by the condition of Lemma 4 (d) and assume a non-degenerate $`x^*`$; with (6.5) available, Theorem 6.5 is enough, and it does not need non-degeneracy.

The results and what their proofs use (an arrow from A to B: the proof of B uses A, with the parts used on the arrow). Every result assumes (P); Lemmas 1, 4 and 6 also use A0. Lemma 2 also defines the constants $`G`$, $`\beta`$, $`c_D`$, $`\lambda_{\min}`$, $`\underline t`$, $`\bar t`$ and $`d_{\mathrm{lo}}`$ used by the results it points to:

```mermaid
flowchart TD
    L1["Lemma 1: lmpar's step"]
    L2["Lemma 2: the rescaling is a change of scaling"]
    L3["Lemma 3: the Cauchy search succeeds, Cauchy decrease"]
    L4["Lemma 4: the step taken"]
    L5["Lemma 5: the LM step is not short for small radii"]
    L6["Lemma 6: the radius rules"]
    L7["Lemma 7: small radii give very successful steps"]
    L8["Lemma 8: liminf χ = 0"]
    T["Theorem: χ(x_k) → 0"]
    C["Corollary: x_k → x*"]
    B65["Theorem 6.5 of BMT90, and (10.1)"]
    L1 -- "(a)-(d)" --> L2
    L1 -- "(c)" --> L3
    L2 --> L3
    L1 -- "(a), (e), (f)" --> L4
    L3 -- "(b), (d)" --> L4
    L1 -- "(d)" --> L5
    L2 --> L5
    L3 -- "(f)" --> L5
    L4 -- "(c), (e)" --> L6
    L2 --> L7
    L3 -- "(e), (f)" --> L7
    L4 -- "(b), (c)" --> L7
    L3 -- "(e), (g)" --> L8
    L4 -- "(b)" --> L8
    L5 --> L8
    L6 -- "(b)-(d)" --> L8
    L7 --> L8
    L2 --> L8
    L4 -- "(c)" --> T
    L8 -- "and its (9.1)" --> T
    L2 --> T
    T --> C
    L4 -- "(b), (e)" --> C
    B65 --> C
```

## 11. What is not proved

- **Identification of the active bounds.** The step keeps the bounds active at the Cauchy point exactly (Lemma 4 (d)), but no identification theorem has been checked for this method:
  - Theorem 7.2 of [[BMT90]](box-constraints.md#ref-bmt90) (p. 332) assumes that $`\{x_k\}`$ converges to a non-degenerate $`x^*`$, which the corollary gives only under (10.1) and isolation, and condition (5.3) (p. 322) whenever (5.2) converges. For the Gauss-Newton model with $`f`$ twice continuously differentiable, (5.3) is equivalent (pp. 322-323) to $`\langle s_k, (J_k^\top J_k - \nabla^2\phi(x_k))s_k\rangle/\|s_k\|^2 \to 0`$, that is, to $`\sum_i f_i(x^*)\nabla^2 f_i(x^*)`$ vanishing on the limiting step directions: it holds for zero or linear residuals, not in general. Its proof also goes through Theorem 5.5 of [[BMT90]](box-constraints.md#ref-bmt90) (p. 326) and its Cauchy point $`P(x_k - \bar\alpha_k\nabla\phi(x_k))`$; redoing that step for the scaled backtracking point, with $`D_k`$ changing, has not been done.
  - Theorem 14 of [[CGT88a]](box-constraints.md#ref-cgt88a) (p. 453) assumes its generalized Cauchy point ((9)-(11), p. 435), and the conditions (12)-(13) (p. 436) and (155) (p. 451) against it. The backtracking point is not that point; conversely, [[BMT90]](box-constraints.md#ref-bmt90) (p. 316) note that CGT88a's point is not covered by their theory. [[BMT90]](box-constraints.md#ref-bmt90) (p. 309) also report a gap in the proof of Theorem 14, filled in a later note that is not at hand.
  - $`\lim\chi(x_k) = 0`$ does not give identification: by Corollary 3.6 of [[BM88]](box-constraints.md#ref-bm88) (p. 1207), at a non-degenerate limit, identification is equivalent to the projected gradient $`\nabla_\Omega\phi(x_k)`$ tending to 0, and $`\|\nabla_\Omega\phi\|`$ is only lower semicontinuous ([[BMT90]](box-constraints.md#ref-bmt90), Lemma 2.1 (c), p. 310), while $`\chi`$ is continuous.
- **Rounding.** A0 is not analysed. In floating point, the snapping tolerance moves components by a rounding error, and the Cauchy search, last try included, can fail by rounding; the code then takes the branch of step 5 for a failed search.
- **[`lmdif_bc`](../src/lmdif.c).** Its model uses a forward-difference Jacobian, whose error, of order $`\sqrt{\varepsilon_{\mathrm M}}`$, does not tend to 0 with $`\Delta_k`$, while Lemma 7 needs the exact gradient. The theorem does not apply to it, as for the unbounded [`lmdif`](../src/lmdif.c).
- **Where the solver stops.** The theorem is about the infinite sequence. The `ftol` and `xtol` tests and the tests of `info` 6 to 8 can stop the solver anywhere; `info` 1 to 4 does not imply stationarity ([§7 of the study](box-constraints.md#7-current-limitations)). The `xtol` test's omission of the variables with $`d_j = 1`$ is not invariant under the change of scaling of Lemma 2, which is harmless here, since the stopping tests are off. With `xtol` > 0, the restart of [§5.6](box-constraints.md#56-the-trust-region-radii) accepts steps with $`\rho_k < \eta_1`$ at step 6 and resets $`\Delta_{k+1}`$ and $`\Delta_{L,k+1}`$ to the radii of the first trial at $`x_k`$, outside steps 6 to 8; the theorem says nothing about such runs, but an accepted step still has $`\phi(x_{k+1}) < \phi(x_k)`$, so the iterates stay in $`\mathcal L`$.
- **Rates**, and convergence of the whole sequence without (10.1) and an isolated limit point.
- **The other Cauchy points that were tried**, the generalized Cauchy point of [[CGT88a]](box-constraints.md#ref-cgt88a) with the repair ([§14 of the study](box-constraints.md#14-open-questions-and-future-work)): Lemma 3 is about the backtracking point.

What the proof uses from the implementation:
- the Cauchy step at the full radius $`\Delta_k`$, not $`\hat\Delta_k`$;
- $`\Delta_{L,k} > 0`$, not $`\Delta_L \le \Delta`$ nor the rules of step 8 or the rescaling of $`\Delta_L`$;
- the flag $`\nu_k`$ set whenever $`s_k \ne p_k`$ (setting it in other cases is harmless);
- the rules of step 7 for $`\Delta`$, with $`\Delta`$ kept after a good unshortened step when $`\Delta_L`$ binds;
- rescaling factors $`r_k > 1`$ only, so that $`\varrho_k \in [1, C]`$;
- `prered` and `dirder` recomputed for the step actually taken, including the repaired step;
- the scale-back of step 2, and of each fixing round of step 3, and the last try of step 4;
- the properties of [`lmpar`](../src/lmpar.c) in Lemma 1.

## 12. Remark: the method without the two safeguards

Without the scale-back of steps 2 and 3, [`lmpar`](../src/lmpar.c)'s 10th exit can return $`\|Dp\| > 1.1\hat\Delta`$, and Lemma 1 (e) and (f), hence Lemma 4 (c), would be assumptions. Without the last try of step 4, the search can fail at a non-stationary point, and the proof would need two assumptions: that a failed search still leaves a step with a positive model decrease (otherwise step 5 takes $`s_k = 0`$ and the radius drops to 0), and that the search fails only finitely often away from stationarity. Success at every iteration cannot be assumed: near a zero-residual limit reached by Gauss-Newton steps, $`\Delta_k`$ is of the order of $`\|x_{k-1} - x^*\|`$ while $`\|D_k^{-1}g_k\|`$ is of the order of $`\|x_{k-1} - x^*\|^2`$, so $`t_0/\bar t_k \to \infty`$ (for $`f(x) = x + x^2`$ from $`x_0 = 1/2`$, 60 halvings are too few after seven iterations). In the measurements of the study, made before the last try was added ([appendix B](box-constraints.md#appendix-b-measurements-behind-the-method)), the 60 halvings ran out only in the last two steps of a run, apart from Bard (MGH 8) with $`n = 3`$, which has no minimizer in the box.

## Appendix: Relation to the published theorems

The study lists, in [§6.2](box-constraints.md#62-the-theory-for-bounds), the hypotheses H1 to H6 that the published convergence theorems for bounds require. This appendix compares the method with them. It is not needed for the proof, which needs no assumption for three departures from those theorems: the start of the Cauchy search at the boundary $`t_0`$ (Lemma 3 (e)), the radius shrinking after a very successful Gauss-Newton step (Lemma 3 (g)), and the radius shrinking after a very successful step on [`lmpar`](../src/lmpar.c)'s other exits (Lemma 5).

**H1, steps in the box with $`\|Ds\| \le (1+\sigma)\Delta`$.** Every trial point is in $`\Omega`$ by construction. By Lemma 4 (c), $`\sigma = 0.1`$ for every step except a repaired one, whose LM part may be recomputed by the fixing rule, for which $`\sigma = \mu_2 - 1 \approx 0.49`$; the largest $`\|Ds\|/\Delta`$ of a repaired step measured in the study's tests ([appendix B](box-constraints.md#appendix-b-measurements-behind-the-method), measured before the fixing rule) was 1.093.

**H2, sufficient decrease against a Cauchy step.** The safeguard enforces it with $`\kappa = 0.1`$ against the backtracking point of step 4 (Lemma 4 (b)). In the variables $`y = Dx`$, the search satisfies conditions of the form of (3.5) of [[BMT90]](box-constraints.md#ref-bmt90) (p. 315), with $`\mu_0 = 0.1`$ and the length bound $`\|Ds_C\| \le \Delta`$, that is, the decrease and length parts of Moré's condition (3.3) ([[Mor88]](box-constraints.md#ref-mor88), p. 6) with the constant 1. If at least one halving occurred, the failed value $`2t_C`$ has $`q(s(2t_C)) > \mu_0\, g^\top s(2t_C) > (1-\mu_0)\, g^\top s(2t_C)`$ (since $`g^\top s(2t_C) < 0`$ and $`\mu_0 < 1 - \mu_0`$), so (3.6)-(3.7) of [[BMT90]](box-constraints.md#ref-bmt90), and Moré's (3.4), hold with $`\gamma_2 = 1/2`$ and $`\tilde\alpha = 2t_C`$. If $`t_C = t_0`$, (3.6) needs $`t_0 \ge \gamma_1`$ or an $`\tilde\alpha \le t_0/\gamma_2`$ satisfying (3.7); $`\tilde\alpha = t_0`$ satisfies its second alternative exactly when $`\|Ds(t_0)\| \ge \mu_1\Delta`$, and when the projection cuts $`Ds(t_0)`$ below that, no larger $`t`$ was tried: the case is open. It is open too when the last try is accepted, since the failed values can be much larger than $`\hat t`$. The proof uses only Lemma 3 (e), which holds in every case.

**H3, the ratio test with the model decrease of the step taken.** It holds: the predicted reduction is exact for the step taken ([§5.4](box-constraints.md#54-the-exact-predicted-reduction)).

**H4, the radius rule.** Against the rule of [[BMT90]](box-constraints.md#ref-bmt90) (p. 314), with $`\eta_1 = 10^{-4}`$, $`\eta_2 = 3/4`$, $`\sigma_1 = 0.1/\mu_2`$, $`\sigma_2 = 1/2`$, $`\sigma_3 = 2\mu_2`$, in the scaled norm, using $`\Delta_{k+1} \ge \min(0.1\Delta_k, \|D_ks_k\|)`$ (since $`\tau_k \ge 0.1`$, and the other values are at least $`\Delta_k`$ or equal to $`2\|D_ks_k\|`$):
- after a poor step ($`\rho_k \le 1/4`$), $`\Delta_{k+1} \in [\sigma_1\|D_ks_k\|, \sigma_2\Delta_k]`$, since $`\min(0.1\Delta_k, \|D_ks_k\|) \ge (0.1/\mu_2)\|D_ks_k\|`$. This is BMT90's variation for $`\rho_k \le \eta_2`$, printed "$`\Delta_{k+1} \in [\sigma_1\|s_k\|, \sigma_1\Delta_k]`$"; its upper end is read as $`\sigma_2\Delta_k`$, the lower end being the change, which is how their proof of Theorem 5.3 uses it ("$`\sigma_1\|s_k\| \le \Delta_{k+1}`$ for any index $`k`$", p. 323);
- for $`1/4 < \rho_k < 3/4`$: $`\Delta_k`$, or (with $`\lambda_k = 0`$) $`2\|D_ks_k\|`$ or $`\max(\Delta_k, 2\|D_ks_k\|)`$, all in $`[\sigma_1\|D_ks_k\|, \sigma_3\Delta_k]`$: BMT90's rule for $`\rho_k \in (\eta_1, \eta_2)`$, $`[\sigma_1\Delta_k, \sigma_3\Delta_k]`$, or its variation, chosen per iteration;
- for $`\rho_k \ge 3/4`$: $`[\Delta_k, \sigma_3\Delta_k]`$, as BMT90 require, except in case E of Lemma 6. Keeping $`\Delta`$ when $`\Delta_L`$ binds is what puts the binding case in this interval: there $`\|D_kp_k\| \approx \Delta_{L,k}`$ can be far below $`\Delta_k`$, and the rule $`\Delta^+ = 2\|Ds\|`$ would shrink $`\Delta`$ after a very successful step.

The rules of [[Mor88]](box-constraints.md#ref-mor88) (p. 5), of [[CGT88a]](box-constraints.md#ref-cgt88a) ((21)-(24)), on which its identification theorem rests, and of Algorithm 12.2.1 of [[CGT00]](box-constraints.md#ref-cgt00) (step 4) are stricter: $`\Delta^+ \le \Delta`$ for $`\eta_1 \le \rho < \eta_2`$, with a lower bound $`\sigma_2\Delta`$ or $`\gamma_1\Delta`$, and, in [[CGT88a]](box-constraints.md#ref-cgt88a) and [[CGT00]](box-constraints.md#ref-cgt00), $`\Delta^+ \ge \gamma_0\Delta`$ for a fixed $`\gamma_0 > 0`$ after every step. MINPACK's rules depart from these: after a short poor step, $`\Delta^+`$ can be much smaller than $`0.1\Delta`$; and with $`\lambda = 0`$, $`\Delta^+ = 2\|Dp\|`$ can be anywhere in $`(0, 2.2\Delta]`$ for $`\rho > 1/4`$. With `mode` 1, the rescaling multiplies $`\Delta`$ by $`r_k \ge 1`$; in the equivalent run of Lemma 2 (b), the radius follows the rules above unchanged.

**H5, bounded model Hessians and scaling.** The model Hessian in the scaled variables is $`D^{-1}J^\top JD^{-1}`$. With `mode` 1, $`d_j \ge \|Je_j\|`$ for the variables whose scale is updated, so its norm is at most $`\|JD^{-1}\|_F^2 \le n`$ without assuming $`J`$ bounded (AS.4 of [[CGT88a]](box-constraints.md#ref-cgt88a)); for a variable on a bound, whose $`d_j`$ is not updated, this can fail while it stays there, and the bound then needs $`J`$ bounded on $`\mathcal L`$. Under the rescaling, the scaling of the equivalent run is bounded above and below (Lemma 2 (a)), with constants worse by $`C`$, and not monotone. [[CGT88a]](box-constraints.md#ref-cgt88a) allow any nonsingular diagonal $`D_k`$ with $`\|D_k^{-1}\|`$ and $`\|D_k\|`$ bounded (AS.3, pp. 437-438, and AS.5, p. 449) and use the same scaled path ((7), p. 435), so they cover it, but for their own Cauchy point; [[BMT90]](box-constraints.md#ref-bmt90) (pp. 316-317) allow uniformly bounded $`D_k`$ and $`D_k^{-1}`$ in the norms, but keep the unscaled path, as explained in [section 2.2](#22-approach).

**H6, keeping the Cauchy point's active bounds.** The repair enforces it exactly (Lemma 4 (d)). It is (6.7) of [[BMT90]](box-constraints.md#ref-bmt90) (p. 330), (155) of [[CGT88a]](box-constraints.md#ref-cgt88a) and AA.5 of [[CGT00]](box-constraints.md#ref-cgt00), with the backtracking point in place of theirs, and it is a hypothesis of their identification results, which [section 11](#11-what-is-not-proved) discusses.

**Inexact gradients.** [[CGST93]](box-constraints.md#ref-cgst93) ((2.13)) allow gradient errors of order $`\Delta`$, and so does the derivative-free theory for convex constraints of [[CKPRS13]](box-constraints.md#ref-ckprs13). The forward differences of [`lmdif_bc`](../src/lmdif.c) have errors of order $`\sqrt{\varepsilon_{\mathrm M}}`$ that do not shrink with $`\Delta`$, so neither extension covers `lmdif_bc`.
