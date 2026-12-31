# Global convergence of the bounded solvers

**TL;DR.** In exact arithmetic, for continuously differentiable residuals with a bounded level set, [`lmder_bc`](../src/lmder.c) and [`lmstr_bc`](../src/lmstr.c) either stop at a stationary point or drive the stationarity measure $`\|P(x_k - g_k) - x_k\|`$ to 0, so every limit point is stationary; the whole sequence converges to an isolated limit point where $`J`$ has no null direction tangent to the box. Identification of the active bounds and [`lmdif_bc`](../src/lmdif.c) are not covered.

**Abstract.** cminpack's bounded Levenberg-Marquardt solvers keep MINPACK's iteration and, when a bound is finite, fix the variables on a bound that the Levenberg-Marquardt step moves outward and recompute the step of the others, shorten each step to stay in the box, repair it so that it keeps the bounds that a backtracking projected-gradient (Cauchy) step makes active, and test it against that Cauchy step. This document proves the global convergence of `lmder_bc` and `lmstr_bc`, as implemented, in `mode` 1 and 2, with the stopping tests off. The hypotheses are that $`f`$ is continuously differentiable on an open set containing the box, that the level set of the starting point is bounded, and exact arithmetic. Two guards of the implementation make these hypotheses enough: a step of [`lmpar`](../src/lmpar.c), first or recomputed, longer than 1.1 times its radius is scaled back, and the Cauchy search ends with a last try at a step length for which its decrease test provably holds. The conclusion is that either the solver stops at a stationary point, or the stationarity measure tends to 0, so that every limit point is stationary. A corollary, from Theorem 6.5 of Burke, Moré and Toraldo [[BMT90]](#ref-bmt90), gives convergence of the whole sequence to an isolated limit point at which $`J`$ has no null direction in the tangent cone orthogonal to the gradient. The proof is direct, in the pattern of the unconstrained trust-region proofs of Conn, Gould and Toint [[CGT00]](#ref-cgt00). It first shows that the rescaling of the radii with the scaling is a change of scaling, then rests on three facts: a Cauchy decrease bound valid at every iteration, a lower bound on the length of the Levenberg-Marquardt step for small radii, which follows from a bound on the parameter that `lmpar` returns, and the radius rules, which never shrink the radius after a very successful step once the radius is small. It does not cover the identification of the active bounds, the finite-difference solver `lmdif_bc`, rounding errors, rates, or where the stopping tests end the iteration.

## 1. Introduction

The bounded solvers minimize $`\phi(x) = \tfrac12\|f(x)\|^2`$ subject to $`\ell \le x \le u`$ ([§3.1 of the study](box-constraints.md#31-the-problem), the document [Bound-constrained least squares in cminpack](box-constraints.md)). They run MINPACK's trust-region Levenberg-Marquardt iteration ([§3.2 of the study](box-constraints.md#32-minpacks-levenberg-marquardt-iteration)), with the changes of [§4 of the study](box-constraints.md#4-overview-of-the-method) when a bound is finite. The study's [§9](box-constraints.md#9-convergence) states what is known for MINPACK and compares the method with the hypotheses of the published convergence theorems for bounds. Those theorems do not apply as they stand: the Cauchy path here is scaled by a matrix that changes with the iteration, the backtracking search does not establish their conditions on the Cauchy step length, and MINPACK's radius rule can shrink the radius after a very successful step. So the proof is direct, in the pattern of Theorems 6.4.5 and 6.4.6 of [[CGT00]](#ref-cgt00) (pp. 136-139, unconstrained).

Every result taken from a paper or book is cited with its number and printed page, and was checked against the paper or book; the references are in [section 12](#12-references).

[Section 2](#2-setting-and-notation) sets the notation. [Section 3](#3-the-algorithm) states the algorithm as implemented, with links to the code, and the hypotheses. Sections [4](#4-lemma-1-the-lm-step) to [8](#8-lemmas-5-and-6-short-lm-steps-and-the-radius-rules) prove the lemmas, in the order in which they build on each other: the properties of [`lmpar`](../src/lmpar.c)'s output, the rescaling as a change of scaling, the Cauchy step, the step taken, and the radius rules. [Section 9](#9-the-theorem) proves the theorem, and [section 10](#10-corollary-convergence-of-the-whole-sequence) the corollary, and ends with a diagram of what each result uses. [Section 11](#11-what-is-not-proved) lists what is not proved and what the proof needs from the implementation.

## 2. Setting and notation

The box is $`\Omega = \{x : \ell \le x \le u\}`$, with $`\ell_j \in [-\infty, \infty)`$, $`u_j \in (-\infty, \infty]`$ and $`\ell_j \le u_j`$. $`J`$ is the Jacobian of $`f`$, $`g = J^\top f = \nabla\phi`$, and $`P`$ clips each component onto $`[\ell_j, u_j]`$. Norms without a subscript are Euclidean. The stationarity measure is

```math
\chi(x) = \|P(x - g(x)) - x\| ,
```

so that $`x \in \Omega`$ is stationary if and only if $`\chi(x) = 0`$. It has the same zero set as the measure $`\|P(x - g) - x\|_\infty/(1 + \|g\|_\infty)`$ that [`tlmbcc`](../examples/tlmbcc.c) checks. $`\chi`$ is continuous on $`\Omega`$ wherever $`g`$ is. The **level set** is $`\mathcal L = \{x \in \Omega : \phi(x) \le \phi(x_0)\}`$.

Iterations are counted as in [[BMT90]](#ref-bmt90) (p. 314): $`k`$ counts trial steps, and $`x_{k+1} = x_k`$ after a rejected one. At trial $`k`$: $`J_k = J(x_k)`$, $`f_k`$, $`g_k`$; the scaling $`D_k = \mathrm{diag}(d_{1,k}, \dots, d_{n,k})`$ with $`d_{j,k} \gt 0`$; the radius $`\Delta_k \gt 0`$ and the radius of the Levenberg-Marquardt (LM) step $`\Delta_{L,k} \gt 0`$. The **model** is the Gauss-Newton one,

```math
q_k(s) = g_k^\top s + \tfrac12\|J_k s\|^2 = \tfrac12\|f_k + J_k s\|^2 - \phi(x_k),
\qquad
\mathrm{dec}_k(s) = -q_k(s) ,
```

the quadratic model (3.2) of [[BMT90]](#ref-bmt90) (p. 313) with $`B_k = J_k^\top J_k`$. The **frozen set** $`F_k`$ is that of [§5.2 of the study](box-constraints.md#52-freezing) ([`lmbc_frozen`](../src/lmbc.c#L38-L51)): $`\ell_j = u_j`$, or $`x_{k,j} = \ell_j`$ and $`g_{k,j} \gt 0`$, or $`x_{k,j} = u_j`$ and $`g_{k,j} \lt 0`$. $`\tilde J_k`$ is $`J_k`$ with the columns in $`F_k`$ set to zero ([`lmder.c`](../src/lmder.c#L338-L344)), $`\tilde g_k = \tilde J_k^\top f_k`$ ($`g_k`$ with the components in $`F_k`$ set to zero), and $`S_k = \{v : v_j = 0 \text{ for } j \in F_k\}`$. For $`v \in S_k`$, $`J_k v = \tilde J_k v`$, so the decrease that the code computes from the QR factorization $`\tilde J_k\Pi = QR`$ ([§5.7 of the study](box-constraints.md#57-the-exact-predicted-reduction), [`lmbc_decrease`](../src/lmbc.c#L69-L95)) is exactly $`\mathrm{dec}_k(v)`$. Every step below lies in $`S_k`$.

The constants of the method are below (dimensionless parameters, not measurements: neither higher nor lower is better). $`\mu_0`$ and $`\kappa`$ are both 0.1 but are separate parameters of [`lmbc.c`](../src/lmbc.c): $`\mu_0`$ is the constant of the Cauchy decrease test ([L159-L162](../src/lmbc.c#L159-L162)) and $`\kappa`$ that of the safeguard ([L494-L496](../src/lmbc.c#L494-L496)); changing one does not change the other.

| Constant | Value | Role |
|---|---|---|
| $`\mu_0`$ | 0.1 | decrease test of the Cauchy step |
| $`\kappa`$ | 0.1 | the safeguard: decrease at least $`\kappa`$ times that of the Cauchy step |
| $`\theta_c`$ | 0.97 | clamping: the fraction of the model decrease that the clamped step must keep |
| $`\eta_1`$ | $`10^{-4}`$ | acceptance of a step |
| $`\eta_2`$ | 3/4 | very successful step |
| | 1.1 | [`lmpar`](../src/lmpar.c)'s tolerance on $`\Vert Dp\Vert`$, and the scale-back |
| | 60 | trial values before the last try |
| $`2(1 - \mu_0)`$ | 1.8 | numerator of the last try |

## 3. The algorithm

### 3.1 One iteration

The algorithm is that of `lmcore` ([`src/lmder.c`](../src/lmder.c)), `lmstrcore` ([`src/lmstr.c`](../src/lmstr.c)) and `lmbc_step` ([`src/lmbc.c`](../src/lmbc.c)), with at least one finite bound; the study's [§4](box-constraints.md#4-overview-of-the-method) and [§5](box-constraints.md#5-the-stages-of-an-iteration) explain each rule. At trial $`k`$, with $`x_k \in \Omega`$:

**1. Stop** if $`x_k`$ is stationary. (In exact arithmetic, the `gtol` test with `gtol` = 0 fires exactly then ([`lmder.c` L437-L457](../src/lmder.c#L437-L457)): MINPACK's `gnorm` skips the zero columns, so it is 0 if and only if $`\tilde g_k = 0`$, that is, $`g_{k,j} = 0`$ for every $`j \notin F_k`$, which is stationarity.)

**2. LM step.** With $`\hat\Delta_k = \min(\Delta_k, \Delta_{L,k})`$, [`lmpar`](../src/lmpar.c), called with $`\tilde J_k`$, $`D_k`$ and $`\hat\Delta_k`$, returns $`\lambda_k \ge 0`$ and $`p^{\mathrm{lm}}_k`$ ([`lmder.c` L501-L507](../src/lmder.c#L501-L507), [§5.4 of the study](box-constraints.md#54-the-levenberg-marquardt-step-and-the-scale-back)). $`\Delta_L`$ is **binding** if $`\Delta_{L,k} \lt \Delta_k`$ and $`\lambda_k \gt 0`$. The **scale-back** ([L518-L534](../src/lmder.c#L518-L534)) sets

```math
p_k = \min\Bigl(1, \frac{1.1\,\hat\Delta_k}{\|D_k p^{\mathrm{lm}}_k\|}\Bigr)\, p^{\mathrm{lm}}_k ,
```

and marks the step as shortened if the factor is below 1. On every trial of the first outer iteration (before the first successful step), MINPACK's **first-iteration rule** ([L538-L543](../src/lmder.c#L538-L543)) then sets $`\Delta_k \leftarrow \min(\Delta_k, \|D_kp_k\|)`$ and $`\Delta_{L,k} \leftarrow \min(\Delta_{L,k}, \|D_kp_k\|)`$; steps 3 to 8 use these values.

**3. Fixing and shortening** ([`lmbc_step` L322-L467](../src/lmbc.c#L322-L467), [§5.5](box-constraints.md#55-the-fixing-rule) and [§5.6](box-constraints.md#56-shortening-and-snapping) of the study). Let $`p = p_k`$ and $`\hat\Delta'_k = \min(\Delta_k, \Delta_{L,k})`$ with the radii after the first-iteration rule, so $`\hat\Delta'_k \le \hat\Delta_k`$ and $`\hat\Delta'_k \le \Delta_k`$. While $`p`$ moves a variable $`j \notin F_k`$ on a bound outward ($`p_j \lt 0`$ with $`x_{k,j} = \ell_j`$, or $`p_j \gt 0`$ with $`x_{k,j} = u_j`$), and at most $`n`$ times (a **fixing round**, [L332-L403](../src/lmbc.c#L332-L403)): let $`X`$ be the set of the variables $`j \notin F_k`$ on a bound with $`p_j = 0`$ or moving outward; move the columns of $`X`$ to the end of the factorization by Givens rotations, call [`lmpar`](../src/lmpar.c) on the leading block, for $`D_k`$ restricted to the other variables and the radius $`\hat\Delta'_k`$, set $`p_j = 0`$ for $`j \in X`$ and the other components to its step, $`\tilde p`$, move the columns back, and scale $`p`$ back to $`\|D_kp\| \le 1.1\,\hat\Delta'_k`$ as in step 2. Then ([L405-L467](../src/lmbc.c#L405-L467)) zero the components of $`p`$ in $`F_k`$ and those that still move a variable on a bound outward; and, if $`x_k + p \notin \Omega`$, replace $`p`$ by the **clamped** step $`P(x_k + p) - x_k`$ if $`\mathrm{dec}_k(P(x_k + p) - x_k) \ge \theta_c\,\mathrm{dec}_k(p)`$, $`\theta_c = 0.97`$, and otherwise by the **scaled** step $`\alpha p`$, with the largest $`\alpha \le 1`$ that keeps $`x_k + \alpha p`$ in $`\Omega`$ and the blocking component set exactly on its bound. Call the result $`\hat s_k`$. Then $`x_k + \hat s_k \in \Omega`$, and $`|\hat s_{k,j}| \le |p_j|`$ for every $`j`$: this is clear for the scaled step, and holds for the clamped one because $`x_k \in \Omega`$, so that clamping $`x_{k,j} + p_j`$ moves it toward $`x_{k,j}`$. Hence $`\hat s_k \in S_k`$ and $`\|D_k\hat s_k\| \le \|D_kp\|`$. The proof uses nothing else of $`\hat s_k`$, so it does not depend on the choice between the two steps.

**4. Cauchy step** ([`lmbc_cauchy`](../src/lmbc.c#L119-L172), [§5.8 of the study](box-constraints.md#58-the-cauchy-step)). Let $`s_k(t) = P(x_k - t D_k^{-2} g_k) - x_k`$ and $`t_0 = \Delta_k/\|D_k^{-1}g_k\|`$ (the full radius, not $`\hat\Delta_k`$). The trial values are $`t_0 2^{-i}`$ for $`i = 0, \dots, 59`$, then the **last try** ([L134-L147](../src/lmbc.c#L134-L147))

```math
\hat t_k = \min\Bigl(t_0, \frac{1.8}{\hat\beta_k}\Bigr), \qquad \hat\beta_k = \|R\,\Pi^\top D_k^{-1}\|_F^2 = \|\tilde J_k D_k^{-1}\|_F^2
```

($`\hat t_k = t_0`$ if $`\hat\beta_k = 0`$). The Cauchy step $`s_{C,k} = s_k(t_C)`$ is taken at the first trial value $`t_C`$ with

```math
g_k^\top s_k(t_C) < 0 \quad\text{and}\quad \mathrm{dec}_k(s_k(t_C)) \ge \mu_0\,\bigl(-g_k^\top s_k(t_C)\bigr) ,
```

and $`x_{C,k} = x_k + s_{C,k}`$. The search **succeeds** if some trial value passes.

**5. Repair and safeguard** ([L475-L505](../src/lmbc.c#L475-L505), [§5.9 of the study](box-constraints.md#59-the-repair-and-the-safeguard)). If the search succeeded, let $`I_k = \{j : x_{C,k,j} \in \{\ell_j, u_j\}\}`$; the repaired step and the step taken are

```math
s^R_{k,j} = \begin{cases} s_{C,k,j} & j \in I_k,\\ \hat s_{k,j} & j \notin I_k,\end{cases}
\qquad
s_k = \begin{cases} s^R_k & \text{if } \mathrm{dec}_k(s^R_k) > 0 \text{ and } \mathrm{dec}_k(s^R_k) \ge \kappa\,\mathrm{dec}_k(s_{C,k}),\\ s_{C,k} & \text{otherwise.}\end{cases}
```

If the search failed, there is no repair: $`s_k = \hat s_k`$ if $`\mathrm{dec}_k(\hat s_k) \gt 0`$, and $`s_k = 0`$ otherwise. The flag $`\nu_k \in \{0, 1\}`$ (the code's `shortened`) is 1 if the step was scaled back, if step 3 made a fixing round, if the step was clamped or scaled or a component was zeroed in step 3, if $`s^R_k \ne \hat s_k`$, or if $`s_k = s_{C,k}`$. In exact arithmetic, snapping moves only the blocking component of a scaled step, so $`\nu_k = 1`$ whenever $`s_k \ne p_k`$. The predicted reduction and the directional derivative (`prered`, `dirder`) are those of the step $`s_k`$.

**6. Ratio test.** $`\rho_k = (\phi(x_k) - \phi(x_k + s_k))/\mathrm{dec}_k(s_k)`$ ([`lmder.c` L607-L610](../src/lmder.c#L607-L610); MINPACK sets $`\rho_k = 0`$ when the predicted reduction is 0). If $`\rho_k \ge \eta_1`$, $`x_{k+1} = x_k + s_k`$ (successful); otherwise $`x_{k+1} = x_k`$. (MINPACK's `actred` = −1 when $`\|f(x_k + s_k)\| \ge 10\|f_k\|`$, or NaN ([L574-L579](../src/lmder.c#L574-L579)), gives $`\rho_k \lt 0`$ either way.)

**7. Radius** ([L614-L658](../src/lmder.c#L614-L658), [§5.10 of the study](box-constraints.md#510-the-trust-region-radii)). A step is *good* if $`\rho_k \gt 1/4`$ and ($`\lambda_k = 0`$ or $`\rho_k \ge 3/4`$). With $`\tau_k \in [0.1, 0.5]`$ MINPACK's poor-step factor (computed from `actred` and `dirder`; $`\tau_k \le 0.5`$ needs `dirder` < 0, that is, $`g_k^\top s_k \lt 0`$):

```math
\Delta_{k+1} =
\begin{cases}
\tau_k \min(\Delta_k, 10\|D_k s_k\|) & \rho_k \le 1/4,
\\ \max(\Delta_k, 2\|D_k s_k\|) & \text{good},\ \nu_k = 1,
\\ \Delta_k & \text{good},\ \nu_k = 0,\ \Delta_L \text{ binding},
\\ 2\|D_k s_k\| & \text{good},\ \nu_k = 0,\ \text{not binding},
\\ \Delta_k & 1/4 < \rho_k < 3/4,\ \lambda_k > 0 .
\end{cases}
```

**8. LM radius.** $`\Delta_{L,k+1} = \min(\Delta'_{L}, \Delta_{k+1})`$, with

```math
\Delta'_{L} =
\begin{cases}
\tau_k \min(\Delta_{L,k}, 10\|D_k s_k\|) & \rho_k \le 1/4,
\\ \max(2\|D_k s_k\|, \Delta_{L,k}/2) & \text{good},\ \nu_k = 1,
\\ 2\|D_k s_k\| & \text{good},\ \nu_k = 0,\ \Delta_L \text{ binding},
\\ \Delta_{k+1} & \text{good},\ \nu_k = 0,\ \text{not binding},
\\ \Delta_{L,k} & 1/4 < \rho_k < 3/4,\ \lambda_k > 0 .
\end{cases}
```

**9. New point.** After a successful step: a new Jacobian, a new $`F_{k+1}`$, and the scaling update ([§5.3 of the study](box-constraints.md#53-the-scaling), [`lmder.c` L369-L382](../src/lmder.c#L369-L382) and [L462-L476](../src/lmder.c#L462-L476)). With `mode` 1, $`d_{j,k+1} = \max(d_{j,k}, \|\tilde J_{k+1} e_j\|)`$ for the variables not on a bound, and $`d_{j,k+1} = d_{j,k}`$ for those on a bound; at the start, $`d_{j,0} = \|\tilde J_0 e_j\|`$, or 1 if that is zero or if $`x_{0,j}`$ is on a bound. With `mode` 2, $`D_k = D_0`$, the user's. After a rejected step, nothing changes.

**10. Rescaling** (`mode` 1, after every successful step, [L478-L493](../src/lmder.c#L478-L493)). With $`r_k = \|D_{k+1}s_k\|/\|D_k s_k\|`$, if $`r_k \gt 1`$, multiply $`\Delta_{k+1}`$ and $`\Delta_{L,k+1}`$ by $`r_k`$, and `lmpar`'s starting value of $`\lambda`$ by $`1/r_k^2`$.

**Stopping tests.** The theorem is about the sequence generated with `ftol` = `xtol` = `gtol` = 0 and no `maxfev` limit. In exact arithmetic (the machine precision replaced by 0), the tests of `info` 6 to 8 then never fire: `prered` and $`\Delta`$ stay positive, and `info` 8 is step 1. Nor does the restart of [§5.11 of the study](box-constraints.md#511-the-restart), whose condition $`\Delta \le \mathtt{xtol}\cdot\|Dx\|`$ ([L667-L669](../src/lmder.c#L667-L669)) would need $`\Delta = 0`$.

**[`lmstr_bc`](../src/lmstr.c)** builds the same $`R`$ factor by Givens rotations, freezes its columns, and factors again with column pivoting when $`R`$ is singular ([`lmstr.c` L351-L391](../src/lmstr.c#L351-L391), [§5.13 of the study](box-constraints.md#513-lmstr_bc)); in exact arithmetic, its gradient $`g = R^\top Q^\top f`$, its model, its $`\hat\beta_k`$ and every step are those of [`lmder_bc`](../src/lmder.c), so everything below applies to it.

### 3.2 Hypotheses

- **(P)** $`f`$ is continuously differentiable on an open set containing $`\Omega`$, and $`\mathcal L`$ is bounded.
- **(A0)** Exact arithmetic. In particular, the snapping tolerance $`\varepsilon_{\mathrm M}\max(|\ell_j|, |x_j|)`$ of [§5.6 of the study](box-constraints.md#56-shortening-and-snapping) ($`\varepsilon_{\mathrm M}`$ the machine precision) is replaced by 0: only the blocking component of a scaled step is snapped, which is exact.

Under (P), $`\mathcal L`$ is compact and $`M = \sup_{\mathcal L}\|J\| \lt \infty`$. A successful step has $`\rho_k \ge \eta_1 \gt 0`$, so $`\mathrm{dec}_k(s_k) \gt 0`$ and $`\phi(x_{k+1}) \lt \phi(x_k)`$: every iterate is in $`\mathcal L`$.

## 4. Lemma 1: the LM step

The first lemma collects what the proof needs from [`lmpar`](../src/lmpar.c). Its exits are: the **Gauss-Newton exit**, before it iterates, when the basic solution has $`\|Dp\| \le 1.1\hat\Delta`$ ([L179-L187](../src/lmpar.c#L179-L187)); three exits in the iteration ([L277-L279](../src/lmpar.c#L277-L279)), the normal one, $`\bigl|\|Dp\| - \hat\Delta\bigr| \le 0.1\hat\Delta`$, one with $`\|Dp\| \lt \hat\Delta`$, and the **10th exit**, after the 10th iteration, whatever $`\|Dp\|`$ is; and an exit for `dxnorm` = 0 ([L287-L289](../src/lmpar.c#L287-L289)), which MINPACK's `lmpar` does not have. Only the 10th exit can return $`\|Dp\| \gt 1.1\hat\Delta`$, so the scale-back changes the step only there.

**Lemma 1.** Under A0, at a non-stationary $`x_k`$:

- (a) $`p^{\mathrm{lm}}_k \in S_k`$, and so $`p_k \in S_k`$;
- (b) if $`\lambda_k \gt 0`$, $`(\tilde J_k^\top\tilde J_k + \lambda_k D_k^2)\,p^{\mathrm{lm}}_k = -\tilde g_k`$;
- (c) if $`\lambda_k = 0`$, $`p_k = p^{\mathrm{lm}}_k`$ minimizes $`q_k`$ over $`S_k`$;
- (d) if $`\lambda_k \gt 0`$, $`\lambda_k \le \max(\mathtt{dwarf}, \|D_k^{-1}\tilde g_k\|/\hat\Delta_k)`$, where `dwarf` is [`lmpar`](../src/lmpar.c)'s floor, the smallest positive number;
- (e) $`\|D_kp_k\| \le 1.1\,\hat\Delta_k`$, and $`\|D_kp_k\| \le 1.1\,\Delta_k`$ for the radius $`\Delta_k`$ after the first-iteration rule; $`p_k = p^{\mathrm{lm}}_k`$ unless the step was scaled back;
- (f) after a fixing round of step 3, $`p \in S_k`$, $`p_j = 0`$ for the variables fixed in that round, and $`\|D_kp\| \le 1.1\,\hat\Delta'_k \le 1.1\,\Delta_k`$; each round fixes a variable that the previous ones did not; and in exact arithmetic, moving the columns back restores $`R`$, and the first $`\mathrm{rank}\,\tilde J_k`$ components of $`Q^\top f`$, up to the signs of their rows; the other components face zero rows of $`R`$, so the later computations at $`x_k`$ are those without the round.

*Proof.* (b) holds on every exit with $`\lambda \gt 0`$, since `lmpar` returns the $`\lambda`$ of its last solve. `lmpar` returns $`\lambda = 0`$ only on its Gauss-Newton exit ([L350-L354](../src/lmpar.c#L350-L354)), with MINPACK's basic solution ([L135-L173](../src/lmpar.c#L135-L173)), which is a least-squares solution of $`\tilde J_k p \approx -f_k`$ because the factorization is column-pivoted ([`lmder`](../src/lmder.c#L349-L350) calls [`qrfac`](../src/qrfac.c) with pivoting, and [`lmstr`](../src/lmstr.c#L351-L391) factors again with pivoting when its $`R`$ is singular). That exit has $`\|D_kp^{\mathrm{lm}}_k\| \le 1.1\hat\Delta_k`$, so the step is not scaled back, and $`p_k = p^{\mathrm{lm}}_k`$ minimizes $`q_k`$ over $`S_k`$: (c). The basic solution is zero from the first zero diagonal of $`R`$ on, which comes before the zero columns, so it is zero on $`F_k`$: (a) for $`\lambda = 0`$; for $`\lambda \gt 0`$, row $`j \in F_k`$ of (b) reads $`\lambda_k d_{j,k}^2 p^{\mathrm{lm}}_{k,j} = 0`$. On the exit for `dxnorm` = 0, $`\lambda \gt 0`$ and $`p = 0`$ would mean $`\tilde g_k = 0`$ by (b), a stationary point, so it never fires here.

(d) Drop the index $`k`$. Let $`\hat g = D^{-1}\tilde g \ne 0`$, $`H = D^{-1}\tilde J^\top\tilde JD^{-1}`$, positive semidefinite, and for $`\lambda \ge 0`$ with $`H + \lambda I`$ nonsingular, $`y_\lambda = Dp_\lambda = -(H + \lambda I)^{-1}\hat g`$, the step of (b) in the variables $`y = Dx`$, and $`\psi(\lambda) = 1/\|y_\lambda\| - 1/\hat\Delta`$. Let $`u_0 = \|\hat g\|/\hat\Delta`$, which is `lmpar`'s initial upper bound `paru` ([L219-L238](../src/lmpar.c#L219-L238): `gnorm` is $`\|D^{-1}R^\top Q^\top f\| = \|\hat g\| \gt 0`$, so the `dwarf` branch is not taken). Two facts:

1. If $`\psi(\mu) \lt 0`$, then $`\mu \lt u_0`$: since $`\|(H + \mu I)^{-1}\| \le 1/\mu`$, $`\|y_\mu\| \le \|\hat g\|/\mu`$, so $`\mu \ge u_0`$ would give $`\|y_\mu\| \le \hat\Delta`$.
2. The Newton iterate $`\lambda^+ = \lambda - \psi(\lambda)/\psi'(\lambda)`$ from any $`\lambda \gt -\lambda_1`$ satisfies $`\lambda^+ \le u_0`$. By Lemma 7.3.1 of [[CGT00]](#ref-cgt00) (p. 183), $`\psi`$ is strictly increasing and concave on $`(-\lambda_1, \infty)`$, $`\lambda_1 \ge 0`$ the smallest eigenvalue of $`H`$; so $`0 \le \psi(u_0) \le \psi(\lambda) + \psi'(\lambda)(u_0 - \lambda) = \psi'(\lambda)(u_0 - \lambda^+)`$ with $`\psi'(\lambda) \gt 0`$.

`lmpar` computes Newton iterates in the form of step 4 of Algorithm 7.3.1 of [[CGT00]](#ref-cgt00) (p. 185), $`\lambda^+ = \lambda + \bigl((\|y\| - \hat\Delta)/\hat\Delta\bigr)\,\|y\|^2/\|w\|^2`$ with $`Lw = y`$ and $`LL^\top = H + \lambda I`$, so that $`\|w\|^2 = y^\top(H + \lambda I)^{-1}y`$ for any such factor $`L`$: its `fp/delta/temp/temp` is that correction, with `temp` $`= \|w\|/\|y\|`$ computed from the Cholesky factor of `qrsolv` for `parc` ([L291-L328](../src/lmpar.c#L291-L328)), and from $`R`$ at $`\lambda = 0`$ for the initial `parl` when $`R`$ is nonsingular ([L193-L215](../src/lmpar.c#L193-L215)). (This is Moré's iteration (5.4) of [[Mor78]](#ref-mor78) (p. 110); his lower bound $`\ell_0 = -\phi(0)/\phi'(0)`$ (pp. 110-111) is smaller than the code's `parl`.)

Hence the invariant: **every value of `parl`, and every `par` with which `lmpar` solves, is at most $`\max(\mathtt{dwarf}, u_0)`$.** The initial `parl` is 0 or a Newton iterate from 0 (fact 2); later, `parl` becomes `par` only when `fp` > 0, that is, $`\psi(\mathtt{par}) \lt 0`$, so $`\mathtt{par} \lt u_0`$ (fact 1). `paru` starts at $`u_0`$ and only decreases ([L330-L337](../src/lmpar.c#L330-L337)). The starting `par` is clipped to [`parl`, `paru`] ([L243-L247](../src/lmpar.c#L243-L247)), and if that gives 0, it becomes `gnorm/dxnorm` $`\lt u_0`$, since `lmpar` iterates only when the Gauss-Newton `dxnorm` exceeds $`1.1\hat\Delta`$. At the start of an iteration, `par` = 0 becomes $`\max(\mathtt{dwarf}, 0.001\,\mathtt{paru})`$ ([L256-L260](../src/lmpar.c#L256-L260)), and at its end, `par` becomes $`\max(\mathtt{parl}, \mathtt{par} + \mathtt{parc})`$, the larger of a `parl` and a Newton iterate ([L342-L343](../src/lmpar.c#L342-L343)). The returned $`\lambda \gt 0`$ is the last `par` used.

(e) The scale-back gives $`\|D_kp_k\| \le 1.1\hat\Delta_k \le 1.1\Delta_k`$ before the first-iteration rule. If that rule lowers $`\Delta_k`$, it sets $`\Delta_k = \|D_kp_k\|`$.

(f) Givens rotations act on the rows of $`R`$ and of $`Q^\top f`$, so after each move $`R = \bar Q^\top\tilde J_k\bar\Pi`$ is upper triangular for some orthogonal $`\bar Q`$ and the new column order $`\bar\Pi`$, with $`Q^\top f = \bar Q^\top f_k`$. The leading block $`R_{11}`$, of the $`n_r`$ columns not in $`X`$, satisfies $`R_{11}^\top R_{11} = \bar\Pi_1^\top\tilde J_k^\top\tilde J_k\bar\Pi_1`$ and $`R_{11}^\top(Q^\top f)_{1:n_r} = \bar\Pi_1^\top\tilde g_k`$, since the rows of $`R`$ below $`n_r`$ are zero in these columns: `lmpar` sees the least-squares problem of $`\tilde J_k`$ restricted to those columns. The columns in $`F_k`$ are zero and stay zero under rotations, so `lmpar`'s step is zero on $`F_k`$: with $`\lambda \gt 0`$, row $`j \in F_k`$ of (b) reads $`\lambda d_{j,k}^2 p_j = 0`$, and on the Gauss-Newton exit the zero diagonal of such a column ends MINPACK's basic solution before it. The components in $`X`$ are set to 0, and the scale-back gives the bound, with $`\hat\Delta'_k \le \Delta_k`$. A variable fixed in a round has $`p_j = 0`$ afterwards, so the next round's $`X`$ contains it, and the variable that triggers a round moves outward, so it is not in the previous $`X`$: $`X`$ grows strictly.

Moving the columns back gives an upper triangular $`R' = Q'^\top\tilde J_k\Pi`$ in the original order $`\Pi`$. Column pivoting made the first $`r = \mathrm{rank}\,\tilde J_k`$ columns $`A_1`$ of $`\tilde J_k\Pi`$ independent and the rows of $`R`$ below $`r`$ zero; the same holds for $`R'`$, since the other columns are in the span of $`A_1`$. With $`Q_1`$, $`Q'_1`$ the first $`r`$ columns, $`A_1 = Q_1R_{1:r,1:r} = Q'_1R'_{1:r,1:r}`$ with nonsingular triangular factors, so $`Z = Q_1'^\top Q_1 = R'_{1:r,1:r}R_{1:r,1:r}^{-1}`$ is upper triangular; it is also orthogonal, since $`Q_1`$ and $`Q'_1`$ are orthonormal bases of the range of $`A_1`$, so $`Z^{-1} = Z^\top`$ is both upper and lower triangular, and $`Z`$ is diagonal with entries $`\pm1`$. Then $`Q'_1 = Q_1Z^\top`$, so the first $`r`$ rows of $`R'`$ and components of $`Q'^\top f`$ are those of $`R`$ and $`Q^\top f`$ multiplied by $`Z`$. The other components of $`Q^\top f`$ face zero rows of $`R`$, so `lmpar`'s step, $`R^\top Q^\top f`$ and the model do not depend on them, nor on the signs. $`\square`$

The recomputed step of a fixing round is the step of `lmpar` for a smaller problem, so (b) and (d) hold for it with $`\tilde J_k`$ and $`\tilde g_k`$ restricted to the columns not in $`X`$; but (c) can fail: in the new order, $`R_{11}`$ need not reveal the rank, and the basic solution of a rank-deficient $`R_{11}`$ need not be a least-squares solution. Nothing below uses (b) to (d) for it: they are used only for $`p_k`$, on trials where step 3 made no fixing round.

## 5. Lemma 2: the rescaling is a change of scaling

The rescaling of step 10 multiplies the radii at a successful step, outside the rules of step 7. This section shows that it only changes the scaling. Let $`\varrho_0 = 1`$, $`\varrho_{k+1} = \varrho_k r_k`$ after a successful step where step 10 rescales, and $`\varrho_{k+1} = \varrho_k`$ otherwise (always, with `mode` 2).

**Lemma 2.** (a) With `mode` 1, $`1 \le \varrho_k \le C := \prod_j d_j^{\max}/d_{j,0}`$, where $`d_j^{\max} = \sup_k d_{j,k} \le \max(1, M)`$. Hence, with either mode, for all $`k`$ and $`j`$,

```math
0 < d_{\mathrm{lo}} \le d_{j,k}/\varrho_k \le d_{\mathrm{hi}} < \infty,
\qquad
d_{\mathrm{lo}} = \min_j d_{j,0}/C,\quad d_{\mathrm{hi}} = \max(1, M) \quad (\text{mode } 1),
```

and $`d_{\mathrm{lo}} = \min_j d_{j,0}`$, $`d_{\mathrm{hi}} = \max_j d_{j,0}`$ with `mode` 2.

(b) The points $`x_k`$, steps $`p_k`$, $`s_{C,k}`$, $`s_k`$, ratios $`\rho_k`$ and flags $`\nu_k`$ are those of steps 1 to 9 (without step 10), run with the scaling sequence $`D_k/\varrho_k`$, the radii $`\Delta_k/\varrho_k`$ (whose update follows step 7), the positive LM radii $`\Delta_{L,k}/\varrho_k`$, and an [`lmpar`](../src/lmpar.c) whose outputs $`(p^{\mathrm{lm}}_k, \varrho_k^2\lambda_k)`$ have the properties of Lemma 1 for these arguments, with `dwarf` replaced by $`\lambda_{\min} = C^2\,\mathtt{dwarf}`$ in Lemma 1 (d) ($`\lambda_{\min}`$ = `dwarf` with `mode` 2).

*Proof.* (a) With `mode` 1, $`D`$ never decreases, so $`r_k \le \max_j d_{j,k+1}/d_{j,k} \le \prod_j d_{j,k+1}/d_{j,k}`$, since every factor is at least 1, and step 10 rescales only when $`r_k \gt 1`$. The product over $`k`$ telescopes: $`1 \le \varrho_k \le \prod_j d_{j,k}/d_{j,0} \le C`$. $`d_{j,k}`$ is either $`d_{j,0}`$, a column norm at $`x_0`$ or 1, or a column norm of $`\tilde J`$ at an iterate, which is in $`\mathcal L`$; so $`d_j^{\max} \le \max(1, M)`$. Then $`d_{j,k}/\varrho_k \in [d_{j,0}/C, d_j^{\max}]`$. With `mode` 2, $`\varrho_k = 1`$ and $`D_k = D_0`$.

(b) Each rule is invariant under $`(D, \Delta, \Delta_L, \lambda) \mapsto (D/c, \Delta/c, \Delta_L/c, c^2\lambda)`$ for $`c \gt 0`$, except the constant of Lemma 1 (d):
- `lmpar`'s output: $`c^2\lambda\,(D/c)^2 = \lambda D^2`$, so Lemma 1 (b) holds with the same $`p`$; (a) and (c) do not involve $`D`$; $`\lambda = 0`$ if and only if $`c^2\lambda = 0`$; $`\|(D/c)^{-1}\tilde g\|/(\hat\Delta/c) = c^2\|D^{-1}\tilde g\|/\hat\Delta`$, so (d) holds with $`c^2\,\mathtt{dwarf}`$ in place of `dwarf`, and with $`c = \varrho_k`$, $`\varrho_k^2\,\mathtt{dwarf} \le C^2\,\mathtt{dwarf}`$ by (a);
- the scale-back and the first-iteration rule compare $`\|Dp\|`$ with $`1.1\hat\Delta`$ and $`\Delta`$, and are homogeneous of degree 1 in $`(\Delta, \Delta_L, \|Dp\|)`$;
- the fixing rounds choose $`X`$ from $`x_k`$, the bounds and the signs of the components of $`p`$, and their `lmpar` calls and scale-backs transform as the first ones; Lemma 1 (f) does not involve `dwarf`;
- the Cauchy path: $`t_0 \mapsto t_0/c^2`$ and $`x - (t/c^2)(D/c)^{-2}g = x - tD^{-2}g`$, so the 60 trial points are the same; $`\hat\beta \mapsto c^2\hat\beta`$, so $`\hat t \mapsto \hat t/c^2`$ and the last trial point is the same;
- freezing, shortening, the repair, the safeguard and $`\rho`$ do not involve $`D`$, $`\Delta`$ or $`\lambda`$;
- the radius rules of steps 7 and 8 are $`\tau\min(\cdot, 10\|Ds\|)`$, $`\max(\cdot, 2\|Ds\|)`$, $`\max(2\|Ds\|, \Delta_L/2)`$, $`2\|Ds\|`$, the current radius and minima of these, all homogeneous of degree 1; the branch depends on $`\rho`$, $`\nu`$, $`\lambda \gt 0`$ and $`\Delta_L \lt \Delta`$, all invariant; $`\tau`$ depends on `actred` and `dirder`, which do not involve $`D`$.

By induction on $`k`$: if at trial $`k`$ the two runs have the same $`x_k`$ and the scaled quantities above, they make the same choices, and the rules give $`\Delta'_{k+1} = h(\Delta_k, \|D_k s_k\|, \dots)`$ for some degree-1 homogeneous $`h`$. Step 10 then sets $`\Delta_{k+1} = r_k\Delta'_{k+1}`$ (or $`\Delta'_{k+1}`$, with $`\varrho_{k+1} = \varrho_k`$), so $`\Delta_{k+1}/\varrho_{k+1} = h(\Delta_k/\varrho_k, \|(D_k/\varrho_k) s_k\|, \dots)`$, the rule of step 7 in the run of (b); likewise for $`\Delta_L`$, which stays positive. After a rejected step, nothing changes. $`\square`$

**From now on, $`D_k`$, $`\Delta_k`$, $`\Delta_{L,k}`$ and $`\lambda_k`$ denote the scaling, radii and parameter of the equivalent run of (b)**, with the bounds $`d_{\mathrm{lo}}`$, $`d_{\mathrm{hi}}`$ of (a) and the constant $`\lambda_{\min}`$ in Lemma 1 (d). Define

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

With the scaling bounded, the Cauchy step gives a decrease bounded below in terms of the stationarity measure. Fix a trial $`k`$ with $`x = x_k`$ not stationary, and drop the index $`k`$. In the variables $`y = Dx`$, the box is $`\{D\ell \le y \le Du\}`$, the gradient of $`\phi`$ is $`D^{-1}g`$, the model Hessian is $`D^{-1}J^\top JD^{-1}`$, and clipping commutes with a positive diagonal scaling, so

```math
v(t) := D\,s(t) = P_y(y - t D^{-1}g) - y
```

is the projected-gradient path (3.4) of [[BMT90]](#ref-bmt90) (p. 314) in the variables $`y`$. For each $`j`$, let $`a_j = |g_j|/d_j`$ and $`b_j \in [0, \infty]`$ the distance, in $`y_j`$, from $`y_j`$ to the bound in the direction $`-g_j`$. Then $`|v_j(t)| = \min(t a_j, b_j)`$, with the sign of $`-g_j`$. Let $`\hat\chi = \|v(1)\|`$, the scaled stationarity measure.

**Lemma 3.**

- (a) $`s(t) \in S`$ for every $`t \ge 0`$, and $`s(t) \ne 0`$ for $`t \gt 0`$.
- (b) $`\|D s(t)\| \le t\|D^{-1}g\|`$, so $`\|Ds(t)\| \le \Delta`$ for $`t \le t_0`$; $`\|Ds(t)\|^2 \le t\,(-g^\top s(t))`$; $`\|Ds(t)\|`$ is nondecreasing and $`\|Ds(t)\|/t`$ nonincreasing in $`t`$.
- (c) $`-g^\top s(t) \ge \min(t, 1)\,\hat\chi^2`$ for every $`t \gt 0`$.
- (d) $`q(s(t)) \le (1 - \beta_k t/2)\, g^\top s(t)`$, so the decrease test of step 4 holds for every $`t \in (0, \bar t_k]`$. Hence the search succeeds, at $`t_C \ge \min(t_0, 0.9/\hat\beta_k)`$, and the branch of step 5 for a failed search is never taken.
- (e) $`\mathrm{dec}(s_C) \ \ge\ \mu_0\,\hat\chi^2 \min\bigl(1,\ \Delta/\|D^{-1}g\|,\ 0.9/\hat\beta_k\bigr)`$.
- (f) $`c_D\,\chi(x) \le \hat\chi \le \|D^{-1}\tilde g\|`$.
- (g) For $`t \in (0, \bar t_k]`$, $`\mathrm{dec}(s(t)) \ge \mu_0\min(t,1)\,\hat\chi^2`$. If $`\lambda = 0`$, then $`\mathrm{dec}(p) \ge \mu_0\,\hat\chi^2\min(1, \bar t_k)`$ and $`\|Dp\| \ge \mathrm{dec}(p)/\|D^{-1}g\|`$.

*Proof.* (a) For $`j \in F`$, $`x_j`$ is on a bound and $`x_j - t g_j/d_j^2`$ is beyond it (or $`\ell_j = u_j`$), so $`s_j(t) = 0`$. If $`s(t) = 0`$ for some $`t \gt 0`$, every $`j`$ has $`g_j = 0`$ or $`b_j = 0`$ with $`-g_j`$ pointing out of the box, which is stationarity.

(b) $`|v_j(t)| \le t a_j`$ gives the first bound, and $`|v_j(t)|^2 \le t a_j |v_j(t)| = t\,(-g_j/d_j)\,v_j(t)`$, summed over $`j`$, gives the second, since $`(D^{-1}g)^\top v = g^\top s`$; this is the inequality that [[BMT90]](#ref-bmt90) derive from (2.6) (p. 312) on p. 324. The monotonicity is Lemma 2.4 of [[BMT90]](#ref-bmt90) (p. 312), and is visible from $`|v_j(t)| = \min(t a_j, b_j)`$.

(c) $`-g^\top s(t) = \sum_j a_j\min(t a_j, b_j)`$ and $`\hat\chi^2 = \sum_j \min(a_j, b_j)^2`$. For $`t \le 1`$, $`a_j\min(t a_j, b_j) \ge t\,a_j\min(a_j, b_j) \ge t\min(a_j, b_j)^2`$; for $`t \ge 1`$, $`a_j\min(t a_j, b_j) \ge \min(a_j, b_j)^2`$.

(d) Since $`s(t) \in S`$, $`Js(t) = \tilde Js(t)`$ and $`q(s(t)) = g^\top s(t) + \tfrac12\|\tilde JD^{-1}v(t)\|^2 \le g^\top s(t) + \tfrac12\beta_k\|v(t)\|^2 \le (1 - \beta_k t/2)\,g^\top s(t)`$ by (b). For $`t \le \bar t_k`$, $`1 - \beta_k t/2 \ge \mu_0`$, and $`g^\top s(t) \lt 0`$ by (a) and (b), so the test holds. If the search stops at $`t_0`$, $`t_C = t_0`$. If it stops at $`t_02^{-i}`$ with $`1 \le i \le 59`$, the value $`2t_C`$ failed, so $`2t_C \gt \bar t_k`$ and $`t_C \gt \bar t_k/2 \ge 0.9/\hat\beta_k`$. Otherwise it reaches the last try, $`\hat t = \min(t_0, 1.8/\hat\beta_k) \le \bar t_k`$ since $`\hat\beta_k \ge \beta_k`$, where the test holds, and $`\hat t \ge \min(t_0, 0.9/\hat\beta_k)`$. (If $`\hat\beta_k = 0`$, $`\tilde J = 0`$, and the test holds at $`t_0`$.)

(e) $`\mathrm{dec}(s_C) \ge \mu_0(-g^\top s_C) \ge \mu_0\min(t_C, 1)\,\hat\chi^2`$ by the test and (c), and (d) bounds $`t_C`$, with $`t_0 = \Delta/\|D^{-1}g\|`$.

(f) Componentwise, $`|\chi(x)_j| = \min(|g_j|, b_j/d_j)`$ and $`|v_j(1)| = \min(|g_j|/d_j, b_j)`$, and $`\min(a/d, d\,b) \ge \min(1/d, d)\min(a, b)`$. For the second inequality, $`|v_j(1)| \le a_j = |\tilde g_j|/d_j`$ for $`j \notin F`$, and $`v_j(1) = 0`$ for $`j \in F`$ by (a).

(g) The first bound follows from (d) and (c). If $`\lambda = 0`$, $`p`$ minimizes $`q`$ over $`S`$ (Lemma 1 (c)), and $`s(t) \in S`$, so $`\mathrm{dec}(p) \ge \mathrm{dec}(s(t))`$ for $`t = \min(1, \bar t_k)`$. Finally $`\mathrm{dec}(p) \le -g^\top p \le \|D^{-1}g\|\,\|Dp\|`$. $`\square`$

## 7. Lemma 4: the step taken

The step taken inherits the Cauchy decrease through the safeguard, and a bounded length. A repaired step takes each component from $`\hat s_k`$ or from $`s_{C,k}`$, so its length is bounded by the constant

```math
\mu_2 = \sqrt{1 + 1.1^2} = \sqrt{2.21} \approx 1.487 ,
```

which plays the role of the constant $`\mu_2`$ of condition (3.8) of [[BMT90]](#ref-bmt90) (p. 316).

**Lemma 4.** Under A0, if $`x_k`$ is not stationary, the step $`s_k`$ satisfies:

- (a) $`x_k + s_k \in \Omega`$ and $`s_k \in S_k`$;
- (b) $`\mathrm{dec}_k(s_k) \ge \kappa\,\mathrm{dec}_k(s_{C,k}) \gt 0`$;
- (c) $`\|D_k s_k\| \le \mu_2\Delta_k`$, and $`\|D_k s_k\| \le 1.1\Delta_k`$ unless $`s_k = s^R_k \ne \hat s_k`$;
- (d) $`g_k^\top s_k \lt 0`$.

*Proof.* By Lemma 3 (d), the search succeeds, so $`s_k`$ is $`s_{C,k}`$ or $`s^R_k`$. If $`s_k = s_{C,k}`$, (a) is clear, (b) is $`\kappa \le 1`$ with $`\mathrm{dec}_k(s_{C,k}) \ge \mu_0(-g_k^\top s_{C,k}) \gt 0`$, and (c) is $`\|D_k s_{C,k}\| \le \Delta_k`$ (Lemma 3 (b)). Otherwise $`s_k = s^R_k`$, and (b) is the test of step 5.

(a) For $`j \in I_k`$, $`x_{k,j} + s^R_{k,j} = x_{C,k,j} \in [\ell_j, u_j]`$; for $`j \notin I_k`$, it is $`x_{k,j} + \hat s_{k,j} \in [\ell_j, u_j]`$ (step 3). If $`j \in F_k`$, $`x_{k,j}`$ is on a bound and the projection brings $`x_{k,j} - t g_{k,j}/d_{j,k}^2`$ back to it, so $`j \in I_k`$ and $`s^R_{k,j} = s_{C,k,j} = 0`$.

(c) $`I_k`$ and its complement split the components, so, by Lemma 3 (b), step 3, and Lemma 1 (e) and (f),

```math
\|D_k s^R_k\|^2 \le \|D_k s_{C,k}\|^2 + \|D_k \hat s_k\|^2 \le \Delta_k^2 + (1.1\Delta_k)^2 = \mu_2^2\,\Delta_k^2 ;
```

if $`s^R_k = \hat s_k`$, the bound is $`1.1\Delta_k`$.

(d) $`0 \lt \mathrm{dec}_k(s_k) = -g_k^\top s_k - \tfrac12\|J_k s_k\|^2 \le -g_k^\top s_k`$. $`\square`$

## 8. Lemmas 5 and 6: short LM steps and the radius rules

MINPACK's radius rule sets $`\Delta_{k+1} = 2\|D_kp_k\|`$ after a good unshortened step, which shrinks the radius when the step is short. Lemma 5 shows that the LM step is not short once the radius is small, and Lemma 6 isolates the one case where the radius can shrink after a very successful step.

**Lemma 5 (the LM step is not short for small radii).** If $`\lambda_k \gt 0`$ and $`p_k = p^{\mathrm{lm}}_k`$, then $`\|D_kp_k\| \ge \|D_k^{-1}\tilde g_k\|/(\beta + \lambda_k)`$. Hence, if $`\chi(x_k) \ge \epsilon`$, $`\hat\Delta_k = \Delta_k`$ and

```math
\Delta_k \ \le\ \delta_{LM} := \frac{\epsilon'}{\beta + \lambda_{\min}},
\qquad \epsilon' = c_D\,\epsilon ,
```

then $`\|D_kp_k\| \ge \Delta_k/2`$.

*Proof.* With the notation of the proof of Lemma 1 (d), $`\|H\| \le \beta`$, so the eigenvalues of $`(H + \lambda I)^{-1}`$ are at least $`1/(\beta + \lambda)`$, whatever the rank of $`\tilde J`$, and $`\|Dp\| \ge \|\hat g\|/(\beta + \lambda)`$. By Lemma 3 (f), $`\|\hat g\| \ge \hat\chi \ge \epsilon'`$. If $`\lambda \le \|\hat g\|/\Delta`$, then $`\|Dp\| \ge \Delta\|\hat g\|/(\beta\Delta + \|\hat g\|) \ge \Delta/2`$, since $`\beta\Delta \le \beta\,\delta_{LM} \le \epsilon' \le \|\hat g\|`$. Otherwise $`\lambda \le \lambda_{\min}`$ by Lemma 1 (d), and $`\|Dp\| \ge \epsilon'/(\beta + \lambda_{\min}) = \delta_{LM} \ge \Delta`$. $`\square`$

So [`lmpar`](../src/lmpar.c)'s exits other than the normal one can return a step with $`\|Dp\| \lt \Delta/2`$ only when $`\Delta`$ is large compared with $`\hat\chi/\beta`$.

**Lemma 6 (the radius rules).** Under A0, for every trial $`k`$ at a non-stationary $`x_k`$:

- (a) $`\Delta_{L,k}`$ enters only through $`\hat\Delta_k`$ in step 2 and the binding test; the Cauchy step, the safeguard, $`\rho_k`$ and the rules for $`\Delta`$ use $`\Delta_k`$. So Lemmas 3 and 4 hold whatever the values $`\Delta_{L,k} \gt 0`$.
- (b) If $`\rho_k \lt \eta_1`$ (rejected), $`\Delta_{k+1} \le \tfrac12\Delta_k`$.
- (c) $`\Delta_{k+1} \le \sigma_3\Delta_k`$ with $`\sigma_3 = 2\mu_2 \approx 2.97`$.
- (d) If $`\rho_k \ge 3/4`$, then $`\Delta_{k+1} \ge \Delta_k`$, except in one case **(E)**: $`s_k = p_k = p^{\mathrm{lm}}_k`$, $`\Delta_L`$ is not binding, and $`\Delta_{k+1} = 2\|D_k p_k\| \lt \Delta_k`$. In case E with $`\lambda_k \gt 0`$, $`\hat\Delta_k = \Delta_k`$.

*Proof.* (a) is the definition of the algorithm (steps 2 and 4 to 7). (b) A rejected step has $`\rho_k \lt 10^{-4} \le 1/4`$, and $`\tau_k \le 0.5`$ since $`g_k^\top s_k \lt 0`$ (Lemma 4 (d)). (c) The other values are $`\Delta_k`$, $`2\|D_k s_k\|`$ and $`\max(\Delta_k, 2\|D_ks_k\|)`$, at most $`2\mu_2\Delta_k`$ by Lemma 4 (c). (d) For $`\rho_k \ge 3/4`$, the value is $`\max(\Delta_k, 2\|D_ks_k\|) \ge \Delta_k`$ if $`\nu_k = 1`$; $`\Delta_k`$ if $`\nu_k = 0`$ and $`\Delta_L`$ is binding; and $`2\|D_kp_k\|`$ otherwise, where $`\nu_k = 0`$ gives $`s_k = p_k`$, not scaled back, so $`p_k = p^{\mathrm{lm}}_k`$. In the last case, if the first-iteration rule lowered $`\Delta_k`$, then $`\|D_kp_k\| = \Delta_k`$ and $`2\|D_kp_k\| \gt \Delta_k`$, which is not E; otherwise, with $`\lambda_k \gt 0`$, not binding means $`\Delta_{L,k} \ge \Delta_k`$, so $`\hat\Delta_k = \Delta_k`$. $`\square`$

Case E with $`\lambda_k = 0`$ is MINPACK's rule after a Gauss-Newton step; with $`\lambda_k \gt 0`$ it needs a short step from one of `lmpar`'s other exits. Lemma 3 (g) and Lemma 5 bound these steps from below, which is how the proof of the theorem excludes case E for small radii.

## 9. The theorem

The lemmas give the ingredients of the unconstrained argument: a decrease bounded below on every successful step, and radii that cannot tend to 0 away from stationarity.

**Theorem (global convergence).** Assume (P) and A0, and run [`lmder_bc`](../src/lmder.c) or [`lmstr_bc`](../src/lmstr.c), in `mode` 1 or 2, without the stopping tests other than step 1. Then either the solver stops at a stationary point after finitely many trials, or it generates an infinite sequence $`\{x_k\} \subset \mathcal L`$ with

```math
\lim_{k\to\infty} \chi(x_k) = 0 .
```

Consequently, every limit point of $`\{x_k\}`$ is stationary, $`\{x_k\}`$ has at least one, and the distance from $`x_k`$ to the set of stationary points in $`\mathcal L`$ tends to 0.

This is the conclusion of Theorem 5.4 of [[BMT90]](#ref-bmt90) (p. 325), every limit point stationary, in the form $`\lim\chi(x_k) = 0`$ of Theorem 11 of [[CGT88a]](#ref-cgt88a) (p. 450).

In what follows, the solver does not stop, so no $`x_k`$ is stationary, and $`\phi(x_k)`$ is nonincreasing and bounded below by 0, hence convergent.

**Lemma 7 (small radii give very successful steps).** For every $`\epsilon \gt 0`$ there is a $`\delta(\epsilon) \gt 0`$ such that, if $`\chi(x_k) \ge \epsilon`$ and $`\Delta_k \le \delta(\epsilon)`$, then $`\rho_k \ge 3/4`$.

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

which tends to 0 with $`\Delta_k`$. Choose $`\delta(\epsilon) \le \delta_0`$ such that the right side is at most 1/4. Then $`\phi(x_k + s_k) \lt \phi(x_k)`$, so $`\|f(x_k + s_k)\| \lt \|f_k\|`$, and the `actred` = −1 branch of step 6 does not apply. $`\square`$

**Lemma 8.** $`\liminf_{k\to\infty}\chi(x_k) = 0`$.

*Proof.* Suppose that $`\chi(x_k) \ge \epsilon \gt 0`$ for all $`k \ge k_0`$, and let $`\epsilon' = c_D\epsilon \le \hat\chi_k`$.

*Finitely many successful steps.* Then $`x_k = \bar x`$ for $`k \ge k_1`$, every step is rejected, and $`\Delta_k \to 0`$ by Lemma 6 (b) (the first-iteration rule only lowers $`\Delta_k`$). For $`\Delta_k \le \delta(\epsilon)`$, Lemma 7 makes the step successful: a contradiction.

*Infinitely many successful steps.* On a successful step $`k \ge k_0`$, by $`\rho_k \ge \eta_1`$, Lemma 4 (b) and Lemma 3 (e),

```math
\phi(x_k) - \phi(x_{k+1}) \ \ge\ \eta_1\,\mathrm{dec}_k(s_k) \ \ge\ \eta_1\kappa\mu_0\,\epsilon'^2 \min\Bigl(1,\ \frac{\Delta_k}{G},\ \underline t\Bigr). \qquad\text{(9.1)}
```

The left side sums to at most $`\phi(x_0)`$, so $`\Delta_k \to 0`$ along the successful steps. Between two successful steps $`k_i \lt k_{i+1}`$, $`\Delta_k \le \sigma_3\Delta_{k_i}`$ by Lemma 6 (b) and (c), so $`\Delta_k \to 0`$. Let

```math
\delta_{GN} = \frac{2\mu_0\,\epsilon'^2\min(1, \bar t)}{G} .
```

Choose $`k_2 \ge k_0`$ with $`\Delta_k \le \min(\delta(\epsilon), \delta_{GN}, \delta_{LM})`$ for $`k \ge k_2`$. For $`k \ge k_2`$, Lemma 7 gives $`\rho_k \ge 3/4`$, and Lemma 6 (d) gives $`\Delta_{k+1} \ge \Delta_k`$, except in case E. In case E with $`\lambda_k = 0`$, Lemma 3 (g) gives $`2\|D_kp_k\| \ge 2\mu_0\epsilon'^2\min(1, \bar t)/G = \delta_{GN} \ge \Delta_k`$. In case E with $`\lambda_k \gt 0`$, $`\hat\Delta_k = \Delta_k`$ and $`p_k = p^{\mathrm{lm}}_k`$, so Lemma 5 gives $`2\|D_kp_k\| \ge \Delta_k`$. Either way case E does not occur, so $`\Delta_k \ge \Delta_{k_2} \gt 0`$ for every $`k \ge k_2`$, with $`\Delta_{k_2}`$ after the first-iteration rule, which contradicts $`\Delta_k \to 0`$. $`\square`$

*Proof of the theorem.* If the solver stops, it is at a stationary point (step 1). Otherwise, suppose that $`\chi(x_k) \ge 2\epsilon`$ for infinitely many $`k`$, for some $`\epsilon \gt 0`$. By Lemma 8, there are indices $`\underline k_1 \lt \overline k_1 \le \underline k_2 \lt \overline k_2 \le \cdots`$ such that $`\chi(x_{\underline k_i}) \ge 2\epsilon`$, $`\chi(x_{\overline k_i}) \lt \epsilon`$, and $`\chi(x_k) \ge \epsilon`$ for $`\underline k_i \le k \lt \overline k_i`$ (take $`\overline k_i`$ the first index after $`\underline k_i`$ with $`\chi \lt \epsilon`$, and $`\underline k_{i+1}`$ the next index after $`\overline k_i`$ with $`\chi \ge 2\epsilon`$). Then (9.1) holds on the successful steps with $`\underline k_i \le k \lt \overline k_i`$, with $`\epsilon' = c_D\epsilon`$. Its left side tends to 0, since $`\phi(x_k)`$ converges, so for $`i`$ large enough the minimum in (9.1) is $`\Delta_k/G`$, and, with $`\|x_{k+1} - x_k\| = \|s_k\| \le \mu_2\Delta_k/d_{\mathrm{lo}}`$ (Lemma 4 (c)),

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

The theorem leaves open whether the whole sequence converges. A published theorem settles this, since its proof uses no property of the radius, the scaling or the Cauchy point.

**Corollary.** Under the assumptions of the theorem, let $`x^*`$ be a limit point of $`\{x_k\}`$ such that

```math
w \in T(x^*),\quad g(x^*)^\top w = 0,\quad w \ne 0 \ \Longrightarrow\ \|J(x^*)\,w\| > 0 , \qquad\text{(10.1)}
```

where $`T(x^*)`$ is the tangent cone of $`\Omega`$ at $`x^*`$ (for example, $`J(x^*)`$ has full column rank). If $`x^*`$ is an isolated limit point, then $`x_k \to x^*`$. This is the case, in particular, if $`x^*`$ is a strict local minimizer of $`\phi`$ on $`\Omega`$ ([[BMT90]](#ref-bmt90), Theorem 6.1, p. 327), or the only stationary point in a neighbourhood of $`x^*`$ (by the theorem, every limit point is stationary).

*Proof.* This is Theorem 6.5 of [[BMT90]](#ref-bmt90) (p. 329). Its hypotheses hold: $`f`$ is continuously differentiable on $`\Omega`$; the model is the quadratic (6.3) with $`B_k = J_k^\top J_k`$, bounded by $`M^2`$; and the step satisfies (6.5), $`g_k^\top s_k \le 0`$, by Lemma 4 (d). Its hypothesis (6.4) asks that every limit point $`(x^*, B^*)`$ of $`\{(x_k, B_k)\}`$ satisfy (10.1) with $`B^*`$ in place of $`J(x^*)^\top J(x^*)`$; its proof (pp. 329-330) uses (6.4) only at the given $`x^*`$, where $`B^* = J(x^*)^\top J(x^*)`$ since $`J`$ is continuous, so (10.1) is enough. The proof also uses their Lemma 6.4 (pp. 328-329), which holds for any sequence in $`\Omega`$, $`q_k(s_k) \le 0`$ and $`x_k + s_k \in \Omega`$ (Lemma 4 (a) and (b)), and the stationarity of $`x^*`$, which the theorem gives. $`\square`$

The results and what their proofs use are in the diagram below (an arrow from A to B: the proof of B uses A, with the parts used on the arrow). Every result assumes (P) and A0. Lemma 2 also defines the constants $`G`$, $`\beta`$, $`c_D`$, $`\lambda_{\min}`$, $`\underline t`$, $`\bar t`$ and $`d_{\mathrm{lo}}`$ used by the results it points to.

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
    L1 -- "(e)" --> L6
    L4 -- "(c), (d)" --> L6
    L2 --> L7
    L3 -- "(e), (f)" --> L7
    L4 -- "(b), (c)" --> L7
    L3 -- "(e), (f), (g)" --> L8
    L4 -- "(b)" --> L8
    L5 --> L8
    L6 -- "(b)-(d)" --> L8
    L7 --> L8
    L2 --> L8
    L4 -- "(c)" --> T
    L8 -- "and its (9.1)" --> T
    L2 --> T
    T --> C
    L4 -- "(a), (b), (d)" --> C
    B65 --> C
```

Lemma 2 rests on all of Lemma 1, Lemmas 3 and 4 on the Cauchy search and the step's length, and Lemmas 5 to 7 feed Lemma 8, whose bound (9.1) the theorem reuses.

## 11. What is not proved

The theorem is about the infinite sequence of exact arithmetic, with the stopping tests off. It does not cover the identification of the active bounds: the step keeps the bounds active at the Cauchy point exactly, but no identification theorem, such as Theorem 7.2 of [[BMT90]](#ref-bmt90) (p. 332), has been checked for this method. It does not cover rounding errors, which can make the Cauchy search fail; [`lmdif_bc`](../src/lmdif.c), whose forward-difference gradient error does not tend to 0 with $`\Delta_k`$, while Lemma 7 needs the exact gradient; rates; or convergence of the whole sequence without (10.1) and an isolated limit point. With `ftol` or `xtol` > 0, the tests of `info` 1 to 4 can stop the solver anywhere, and the restart accepts steps with $`\rho_k \lt \eta_1`$ and resets the radii, outside steps 6 to 8. The study's [§9.5](box-constraints.md#95-what-is-not-covered) and [§11](box-constraints.md#11-limitations) discuss these cases.

What the proof uses from the implementation:
- the Cauchy step at the full radius $`\Delta_k`$, not $`\hat\Delta_k`$;
- $`\Delta_{L,k} \gt 0`$, not $`\Delta_L \le \Delta`$ nor the rules of step 8 or the rescaling of $`\Delta_L`$;
- the flag $`\nu_k`$ set whenever $`s_k \ne p_k`$ (setting it in other cases is harmless);
- the rules of step 7 for $`\Delta`$, with $`\Delta`$ kept after a good unshortened step when $`\Delta_L`$ binds;
- rescaling factors $`r_k \gt 1`$ only, so that $`\varrho_k \in [1, C]`$;
- `prered` and `dirder` recomputed for the step actually taken, including the repaired step;
- the scale-back of step 2, and of each fixing round of step 3, and the last try of step 4;
- the properties of [`lmpar`](../src/lmpar.c) in Lemma 1.

## 12. References

- <a id="ref-bmt90"></a>**[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", *Mathematical Programming* 47, 305-336, 1990. https://doi.org/10.1007/BF01580867. [↩ §2](#2-setting-and-notation) [↩ §6](#6-lemma-3-the-scaled-projected-path-and-the-cauchy-search) [↩ §7](#7-lemma-4-the-step-taken) [↩ §9](#9-the-theorem) [↩ §10](#10-corollary-convergence-of-the-whole-sequence) [↩ §11](#11-what-is-not-proved)
- <a id="ref-cgt88a"></a>**[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", *SIAM Journal on Numerical Analysis* 25(2), 433-460, 1988. https://doi.org/10.1137/0725029. [↩ §9](#9-the-theorem)
- <a id="ref-cgt00"></a>**[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, MPS-SIAM Series on Optimization, SIAM, 2000. https://doi.org/10.1137/1.9780898719857. [↩ §1](#1-introduction) [↩ §4](#4-lemma-1-the-lm-step)
- <a id="ref-mor78"></a>**[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in *Numerical Analysis*, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700. [↩ §4](#4-lemma-1-the-lm-step)
