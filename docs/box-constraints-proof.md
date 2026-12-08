# Global convergence of the bounded solvers (variant R)

*This document proves that every limit point of the iterates of `lmder_bc` and `lmstr_bc` is stationary, for the variant R of the bounded method chosen in issue #252 (the experiment results comment there defines R). It complements [section 6 of the study](box-constraints.md#6-convergence), whose notation it uses, and it states as explicit assumptions the departures from the theory that it cannot remove. The references are those of [section 15 of the study](box-constraints.md#15-references). Every result taken from a paper is cited with its number and printed page, and was checked against the PDF of the paper or book. The proof is direct rather than a reduction to Theorem 5.4 of [BMT90], for the reasons given at the end of [section 4](#4-lemma-2-the-scaled-projected-path).*

**Contents.** [1. Setting](#1-setting-and-notation) · [2. The algorithm](#2-the-algorithm-r) · [3. Lemma 1: rescaling](#3-lemma-1-the-rescaling-c3-is-a-change-of-scaling) · [4. Lemma 2: the projected path](#4-lemma-2-the-scaled-projected-path) · [5. Lemma 3: the repaired step](#5-lemma-3-the-repaired-step) · [6. Lemmas 4 and 5: the LM step and the radii](#6-lemmas-4-and-5-the-lm-step-and-the-radius-rules) · [7. The theorem](#7-the-theorem) · [8. Whole-sequence convergence](#8-corollary-convergence-of-the-whole-sequence) · [9. What is not proved](#9-what-is-not-proved)

## 1. Setting and notation

The box is $`\Omega = \{x : \ell \le x \le u\}`$, with $`\ell_j \in [-\infty, \infty)`$, $`u_j \in (-\infty, \infty]`$ and $`\ell_j \le u_j`$. As in [§2.1 of the study](box-constraints.md#21-the-problem), $`\phi(x) = \tfrac12\|f(x)\|^2`$, $`J`$ is the Jacobian of $`f`$, $`g = J^\top f = \nabla\phi`$, and $`P`$ clips each component onto $`[\ell_j, u_j]`$. Norms without a subscript are Euclidean, and $`\varepsilon_{\mathrm M}`$ is the machine precision. The stationarity measure is

```math
\chi(x) = \|P(x - g(x)) - x\| ,
```

so that $`x \in \Omega`$ is stationary if and only if $`\chi(x) = 0`$ ([§2.1](box-constraints.md#21-the-problem)). $`\chi`$ is continuous on $`\Omega`$ wherever $`g`$ is.

The **active set** $`\mathcal A(x)`$ is the set of bounds that $`x`$ is on: the pairs $`(j, \ell)`$ with $`x_j = \ell_j`$ and $`(j, u)`$ with $`x_j = u_j`$. The **level set** is $`\mathcal L = \{x \in \Omega : \phi(x) \le \phi(x_0)\}`$.

Iterations are counted as in [BMT90] (p. 314): $`k`$ counts trial steps, and $`x_{k+1} = x_k`$ after a rejected one. At trial $`k`$: $`J_k = J(x_k)`$, $`f_k`$, $`g_k`$; the scaling $`D_k = \mathrm{diag}(d_{1,k}, \dots, d_{n,k})`$ with $`d_{j,k} > 0`$; the radius $`\Delta_k > 0`$ and the LM radius $`\Delta_{L,k} > 0`$. The **model** is the Gauss-Newton one,

```math
q_k(s) = g_k^\top s + \tfrac12\|J_k s\|^2 = \tfrac12\|f_k + J_k s\|^2 - \phi(x_k),
\qquad
\mathrm{dec}_k(s) = -q_k(s) ,
```

that is, the study's $`q`$ ([§2.2](box-constraints.md#22-minpacks-levenberg-marquardt-iteration)) shifted by $`\phi(x_k)`$, so that $`q_k(0) = 0`$. It is the quadratic model (3.2) of [BMT90] (p. 313) with $`B_k = J_k^\top J_k`$. The **frozen set** $`F_k`$ is that of [§5.2](box-constraints.md#52-freezing): $`\ell_j = u_j`$, or $`x_{k,j} = \ell_j`$ and $`g_{k,j} > 0`$, or $`x_{k,j} = u_j`$ and $`g_{k,j} < 0`$. $`\tilde J_k`$ is $`J_k`$ with the columns in $`F_k`$ set to zero, $`\tilde g_k = \tilde J_k^\top f_k`$ (which is $`g_k`$ with the components in $`F_k`$ set to zero), and $`S_k = \{v : v_j = 0 \text{ for } j \in F_k\}`$. For $`v \in S_k`$, $`J_k v = \tilde J_k v`$, so the decrease that the code computes from the QR factorization of $`\tilde J_k`$ ([§5.4](box-constraints.md#54-the-exact-predicted-reduction)) is exactly $`\mathrm{dec}_k(v)`$. Every step below lies in $`S_k`$.

The constants of the method are $`\mu_0 = \kappa = 0.1`$ (the Cauchy decrease and the safeguard), $`\eta_1 = 10^{-4}`$ (acceptance), $`\eta_2 = 3/4`$ (very successful step), and

```math
\mu_2 = \sqrt{1 + 1.1^2} = \sqrt{2.21} \approx 1.487 .
```

## 2. The algorithm R

### 2.1 One iteration

R is the bounded method of [§5](box-constraints.md#5-the-method) with the four changes of #252: the repair (1), the LM radius $`\Delta_L`$ with the "keep" middle band (2), the rescaling C3 (3), and the `xtol` change XA1 (4). At trial $`k`$, with $`x_k \in \Omega`$:

1. **Stop** if $`x_k`$ is stationary. (In exact arithmetic, the `gtol` test with `gtol` = 0 fires exactly then: `gnorm` is 0 if and only if $`\tilde g_k = 0`$, that is, if $`g_{k,j} = 0`$ for every $`j \notin F_k`$, which is stationarity.)
2. **LM trial step.** $`\hat\Delta_k = \min(\Delta_k, \Delta_{L,k})`$. `lmpar`, called with $`\tilde J_k`$, $`D_k`$ and $`\hat\Delta_k`$, returns $`\lambda_k \ge 0`$ and $`p_k`$. The proof uses only these properties of its output:
   - **(L1)** $`p_k \in S_k`$;
   - **(L2)** if $`\lambda_k > 0`$, $`(\tilde J_k^\top\tilde J_k + \lambda_k D_k^2)\,p_k = -\tilde g_k`$;
   - **(L3)** if $`\lambda_k = 0`$, $`p_k`$ is a least-squares solution of $`\tilde J_k p \approx -f_k`$, so **$`p_k`$ minimizes $`q_k`$ over $`S_k`$**;
   - **(L4)** if $`\lambda_k > 0`$, $`\lambda_k \le \max(\lambda_{\min}, \|D_k^{-1}\tilde g_k\|/\hat\Delta_k)`$, with $`\lambda_{\min}`$ `lmpar`'s floor `dwarf`, the smallest positive number (Lemma 4 proves it; [Lemma 1](#3-lemma-1-the-rescaling-c3-is-a-change-of-scaling) changes the constant);
   - and $`\|D_kp_k\| \le 1.1\,\hat\Delta_k`$ (assumption A1 below).

   (L2) holds on every exit with $`\lambda > 0`$, since `lmpar` returns the $`\lambda`$ of its last solve. `lmpar` returns $`\lambda = 0`$ only when it has not iterated (`iter == 0`), on its Gauss-Newton exit; $`p_k`$ is then MINPACK's basic solution, which is a least-squares solution because the factorization is column-pivoted: `lmder` calls `qrfac` with pivoting, and `lmstr` factors again with pivoting when its $`R`$ is singular. The basic solution is zero on the zero columns, which gives (L1) for $`\lambda = 0`$; for $`\lambda > 0`$, row $`j \in F_k`$ of (L2) reads $`\lambda_k d_{j,k}^2 p_{k,j} = 0`$. cminpack's `lmpar` also has an exit for `dxnorm` = 0 (issue #76); with $`\lambda > 0`$, $`p = 0`$ means $`\tilde g_k = 0`$ by (L2), a stationary point, so it never fires here.

   On every trial of the first outer iteration (before the first successful step), MINPACK then sets $`\Delta_k = \min(\Delta_k, \|D_kp_k\|)`$, before steps 3 to 7, which use this value. This only lowers $`\Delta_k`$, keeps it positive ($`p_k \ne 0`$ at a non-stationary point), and happens finitely often: only during the first outer iteration, which ends after finitely many trials (at the fixed $`x_0`$, $`\Delta_k \to 0`$ and Lemma 6 applies, as in the proof of Lemma 7). $`\hat\Delta_k \le \Delta_k`$ can fail after it, but then $`\|D_kp_k\| = \Delta_k`$, so **$`\|D_kp_k\| \le 1.1\,\Delta_k`$ holds on every trial**, which is what is used below.
3. **Shortening** ([§5.3](box-constraints.md#53-shortening-and-snapping)): zero the components of $`p_k`$ in $`F_k`$ and those that move a variable on a bound outward; scale the result by the largest $`\alpha \le 1`$ that keeps $`x_k + \alpha p`$ in $`\Omega`$, with the blocking component set exactly on its bound. Call the result $`\hat s_k`$. Then $`x_k + \hat s_k \in \Omega`$, $`\hat s_k \in S_k`$ and $`\|D_k\hat s_k\| \le \|D_k p_k\|`$.
4. **Cauchy step** ([§5.5](box-constraints.md#55-the-safeguard-the-cauchy-step)): $`s_k(t) = P(x_k - t D_k^{-2} g_k) - x_k`$, $`t_0 = \Delta_k/\|D_k^{-1}g_k\|`$ (the full radius, not $`\hat\Delta_k`$), and $`s_{C,k} = s_k(t_C)`$ for the first $`t_C = t_0 2^{-i}`$, $`i = 0, \dots, 59`$, with $`g_k^\top s_k(t_C) < 0`$ and $`\mathrm{dec}_k(s_k(t_C)) \ge \mu_0\,(-g_k^\top s_k(t_C))`$. $`x_{C,k} = x_k + s_{C,k}`$. The search **succeeds** if such a $`t_C`$ exists among the 60 values, and **fails** otherwise.
5. **Repair and safeguard.** If the search succeeded, the repaired step $`s^R_k`$ has $`(s^R_k)_j = (s_{C,k})_j`$ for every $`j`$ with $`x_{C,k,j}`$ on a bound, and $`(s^R_k)_j = (\hat s_k)_j`$ otherwise. Then $`s_k = s^R_k`$ if
   ```math
   \mathrm{dec}_k(s^R_k) > 0 \quad\text{and}\quad \mathrm{dec}_k(s^R_k) \ge \kappa\, \mathrm{dec}_k(s_{C,k}),
   ```
   and $`s_k = s_{C,k}`$ otherwise. If $`\hat s_k`$ already keeps the bounds active at $`x_{C,k}`$, then $`s^R_k = \hat s_k`$. (Whether the implementation tests $`\hat s_k`$ before repairing it does not matter: all that is used below is that $`s_k = s_{C,k}`$, or $`s_k = s^R_k`$ and $`s^R_k`$ passed the test.) If the search failed, there is no repair: $`s_k = \hat s_k`$ if $`\mathrm{dec}_k(\hat s_k) > 0`$, and $`s_k = 0`$ otherwise. The flag $`\nu_k \in \{0, 1\}`$ (the code's `shortened`) is 1 whenever $`s_k \ne p_k`$; in particular a repaired step that differs from $`p_k`$ counts as shortened. The proof uses only this implication. The predicted reduction and the directional derivative (`prered`, `dirder`) are those of the step $`s_k`$ actually taken.
6. **Ratio test.** $`\rho_k = (\phi(x_k) - \phi(x_k + s_k))/\mathrm{dec}_k(s_k)`$. If $`\rho_k \ge \eta_1`$, $`x_{k+1} = x_k + s_k`$ (successful); otherwise $`x_{k+1} = x_k`$. (MINPACK's `actred` = −1 when $`\|f(x_k + s_k)\| \ge 10\|f_k\|`$, or NaN, gives $`\rho_k < 0`$ either way, so the branch taken below is the same.)
7. **Radius update** (MINPACK's rules with the change of [§5.6](box-constraints.md#56-the-trust-region-radius) and C2's exception). $`\Delta_L`$ is **binding** if $`\Delta_{L,k} < \Delta_k`$ and $`\lambda_k > 0`$. With $`\tau_k \in [0.1, 0.5]`$ MINPACK's poor-step factor (computed from `actred` and `dirder`; $`\tau_k \le 0.5`$ needs `dirder` < 0, that is, $`g_k^\top s_k < 0`$):
   ```math
   \Delta_{k+1} =
   \begin{cases}
   \tau_k \min(\Delta_k, 10\|D_k s_k\|) & \rho_k \le 1/4,\\
   \max(\Delta_k, 2\|D_k s_k\|) & \rho_k > 1/4,\ (\lambda_k = 0 \text{ or } \rho_k \ge 3/4),\ \nu_k = 1,\\
   \Delta_k & \rho_k > 1/4,\ (\lambda_k = 0 \text{ or } \rho_k \ge 3/4),\ \nu_k = 0,\ \Delta_L \text{ binding},\\
   2\|D_k s_k\| & \rho_k > 1/4,\ (\lambda_k = 0 \text{ or } \rho_k \ge 3/4),\ \nu_k = 0,\ \text{not binding},\\
   \Delta_k & 1/4 < \rho_k < 3/4,\ \lambda_k > 0 .
   \end{cases}
   ```
8. **LM radius.** $`\Delta_{L,k+1} \in (0, \Delta_{k+1}]`$, by the rules of #252 (poor step: MINPACK's rule applied to $`\Delta_L`$; middle band: keep; good shortened step: $`\max(2\|D_k s_k\|, \Delta_{L,k}/2)`$; good unshortened step: $`\Delta_{k+1}`$, or $`2\|D_k s_k\|`$ when binding). **The proof uses only $`\Delta_{L,k+1} > 0`$.**
9. **New point.** After a successful step: a new Jacobian, a new $`F_{k+1}`$, and the scaling update. With `mode` 1, $`d_{j,k+1} = \max(d_{j,k}, \|\tilde J_{k+1} e_j\|)`$ for the variables not on a bound, and $`d_{j,k+1} = d_{j,k}`$ for those on a bound ([§5.7](box-constraints.md#57-the-scaling)); at the start, $`d_{j,0} = \|\tilde J_0 e_j\|`$, or 1 if that is zero or if $`x_{0,j}`$ is on a bound. With `mode` 2, $`D_k = D_0`$, the user's. After a rejected step, nothing changes.
10. **C3** (`mode` 1, at each new Jacobian after the first, that is, after every successful step): with $`r_k = \|D_{k+1}s_k\|/\|D_k s_k\|`$, if $`r_k > 1`$, multiply $`\Delta_{k+1}`$ and $`\Delta_{L,k+1}`$ by $`r_k`$ (and `lmpar`'s starting value of $`\lambda`$ by $`1/r_k^2`$).

**Stopping tests.** The theorem is about the sequence that R generates when no stopping test other than step 1 fires: `ftol` = `xtol` = `gtol` = 0, no `maxfev` limit, and no `info` 6 to 8 tests. These compare with $`\varepsilon_{\mathrm M}`$; with $`\varepsilon_{\mathrm M}`$ replaced by 0, as in exact arithmetic, they never fire (`prered` and $`\Delta`$ stay positive, and `info` 8 would be step 1). The `ftol` and `xtol` tests, including XA1 (the `xtol` and `info` 7 tests leave out the variables whose $`d_j`$ is still exactly 1), only decide where the solver stops ([section 9](#9-what-is-not-proved)).

**`lmstr_bc`** builds the same $`R`$ factor by Givens rotations and freezes its columns; in exact arithmetic, the gradient $`g = R^\top Q^\top f`$, the model and every step are those of `lmder_bc` ([§5.9](box-constraints.md#59-lmstr_bc)), so everything below applies to it. `lmdif_bc` is not covered ([section 9](#9-what-is-not-proved)).

### 2.2 Assumptions

The problem:

- **(P)** $`f`$ is continuously differentiable on an open set containing $`\Omega`$, and $`\mathcal L`$ is bounded.

Then $`\mathcal L`$ is compact, and $`M = \sup_{\mathcal L}\|J\| < \infty`$: "$`J`$ bounded on the level set" ([§6.2](box-constraints.md#62-the-theory-for-bounds)) is automatic. Every iterate is in $`\mathcal L`$, since a successful step has $`\rho_k \ge \eta_1 > 0`$ and $`\mathrm{dec}_k(s_k) > 0`$ (A3 (i)).

The departures of [§6.3](box-constraints.md#63-checking-the-hypotheses) that the proof cannot remove are assumptions:

- **(A0) Exact arithmetic.** In particular, the snapping tolerance $`\varepsilon_{\mathrm M}\max(|\ell_j|, |x_j|)`$ of [§5.3](box-constraints.md#53-shortening-and-snapping) is replaced by 0 (only the blocking component is snapped, which is exact).
- **(A1) `lmpar`'s 10th exit.** $`\|D_k p_k\| \le 1.1\,\hat\Delta_k`$ for every $`k`$. `lmpar` guarantees this on every exit except the 10th iteration ([§6.3](box-constraints.md#63-checking-the-hypotheses)).
- **(A3) The 60 halvings.** (i) At every non-stationary $`x_k`$, the step taken has $`\mathrm{dec}_k(s_k) > 0`$: the search of step 4 succeeds, or it fails and $`\mathrm{dec}_k(\hat s_k) > 0`$. (ii) For every $`\epsilon > 0`$, the search fails at only finitely many $`k`$ with $`\chi(x_k) \ge \epsilon`$.

(There is no A2: the property it would stand for, that `lmpar`'s other exits do not return short steps near a non-stationary point, is proved, Lemma 4.)

Lemma 2 (d) gives a sufficient condition for the search to succeed: $`t_0 \le 2^{59}\,\bar t_k`$. A3 cannot require success at every $`k`$, which fails generically: near a zero-residual limit $`x^*`$ reached by Gauss-Newton steps, $`\Delta_k = 2\|D_{k-1}s_{k-1}\|`$ is of the order of $`\|x_{k-1} - x^*\|`$, while $`\|D_k^{-1}g_k\|`$ is of the order of $`\|x_k - x^*\| \sim \|x_{k-1} - x^*\|^2`$, so $`t_0/\bar t_k \to \infty`$. For example, $`f(x) = x + x^2`$ from $`x_0 = 1/2`$, with a bound that never becomes active, converges quadratically to 0 with $`\rho_k \approx 1`$, and at $`k = 7`$, $`t_0/\bar t_k \approx 2^{101}`$: the search needs more than 60 halvings. There, $`\chi(x_k) \to 0`$, which (ii) allows. (i) is needed: when the search fails and $`\mathrm{dec}_k(\hat s_k) \le 0`$, step 5 takes $`s_k = 0`$, `prered` is 0, and the poor-step rule sets $`\Delta_{k+1} = 0`$: a stall.

**Remark (the implementation in #255 enforces A1 and A3).** A1 and A3 are assumptions on the method as specified above, but the implementation of R in #255 enforces both, so that in exact arithmetic only A0 remains:
- **A3, by a last try.** When the 60 values fail, #255 tries $`\hat t = \min(t_0, 1.8/\hat\beta_k)`$ with $`\hat\beta_k = \|R\,\Pi^\top D_k^{-1}\|_F^2`$ ($`\tilde J_k\Pi = QR`$; $`\hat t = t_0`$ if $`\hat\beta_k = 0`$). Since $`\hat\beta_k = \|\tilde J_kD_k^{-1}\|_F^2 \ge \beta_k`$, the $`\beta_k`$ of [section 4](#4-lemma-2-the-scaled-projected-path), $`\hat t \le \bar t_k`$, and the test of step 4 holds at $`\hat t`$ by Lemma 2 (d). So the search never fails, and A3 (i) and (ii) hold. $`\hat t`$ is invariant under the change of scaling of Lemma 1 ($`\hat\beta \mapsto c^2\hat\beta`$). Since $`\hat\beta_k \le n\beta_k`$, Lemma 2 (e) and what follows hold with $`\bar t_k/2`$ replaced by $`\bar t_k/\max(2, n)`$.
- **A1, by scaling the step back.** When $`\|D_kp_k\| > 1.1\hat\Delta_k`$, which only `lmpar`'s 10th exit can return, #255 scales $`p_k`$ to $`\|D_kp_k\| = 1.1\hat\Delta_k`$ and counts the step as shortened ($`\nu_k = 1`$). Then A1 holds. The scaled step no longer satisfies (L2), but no lemma needs (L2) for it: (L1) still holds, the steps after it are built from the scaled $`p_k`$, and $`\nu_k = 1`$ excludes case E of Lemma 5 (e), the only place that uses Lemma 4 (b).

Three departures listed in [§6.4](box-constraints.md#64-what-this-gives-and-the-gaps) need **no** assumption: the start of the Cauchy search at $`t_0`$, with the open case of condition (3.4) of [Mor88] (Lemma 2 (e)); the radius shrinking after a very successful Gauss-Newton step, $`\lambda_k = 0`$ (Lemma 2 (h)); and the radius shrinking after a very successful step on `lmpar`'s other exits (Lemma 4). Both radius cases are handled in the proof of Lemma 7.

## 3. Lemma 1: the rescaling C3 is a change of scaling

Let $`R_0 = 1`$, $`R_{k+1} = R_k r_k`$ after a successful step where C3 rescales, and $`R_{k+1} = R_k`$ otherwise (always, with `mode` 2). Define

```math
\tilde D_k = D_k / R_k, \qquad \tilde\Delta_k = \Delta_k / R_k, \qquad \tilde\Delta_{L,k} = \Delta_{L,k}/R_k, \qquad \tilde\lambda_k = R_k^2\lambda_k .
```

**Lemma 1.** (a) The points $`x_k`$, steps $`p_k`$, $`s_{C,k}`$, $`s_k`$, ratios $`\rho_k`$ and flags $`\nu_k`$ of R are those of steps 1 to 8 (without C3), run with the given scaling sequence $`\tilde D_k`$, the radii $`\tilde\Delta_k`$ (whose update follows the rules of step 7), the positive LM radii $`\tilde\Delta_{L,k}`$, and an `lmpar` whose outputs $`(p_k, \tilde\lambda_k)`$ have the properties (L1) to (L4) and A1 for $`(\tilde J_k, \tilde D_k, \min(\tilde\Delta_k, \tilde\Delta_{L,k}))`$, with $`\lambda_{\min} = C^2\,\mathtt{dwarf}`$ in (L4) ($`C`$ as in (b); $`\lambda_{\min}`$ = `dwarf` with `mode` 2).

(b) With `mode` 1, $`1 \le R_k \le C := \prod_j d_j^{\max}/d_{j,0}`$, where $`d_j^{\max} = \sup_k d_{j,k} \le \max(1, M)`$. Hence, with either mode, for all $`k`$ and $`j`$,

```math
0 < d_{\mathrm{lo}} \le \tilde d_{j,k} \le d_{\mathrm{hi}} < \infty,
\qquad
d_{\mathrm{lo}} = \min_j d_{j,0}/C,\quad d_{\mathrm{hi}} = \max(1, M) \quad (\text{mode } 1),
```

and $`d_{\mathrm{lo}} = \min_j d_{j,0}`$, $`d_{\mathrm{hi}} = \max_j d_{j,0}`$ with `mode` 2.

The run of (a) is not R without C3 started from $`\tilde D_0`$: its scaling $`\tilde D_k`$ is not produced by the rule of step 9, and its `lmpar` outputs need not be those of `lmpar` called with the scaled arguments, since the floor `dwarf` and the starting value of $`\lambda`$ do not scale. It is a run of steps 1 to 8 with a given scaling sequence, which is all the proof needs.

*Proof.* (a) Each property and rule is invariant under $`(D, \Delta, \Delta_L, \lambda) \mapsto (D/c, \Delta/c, \Delta_L/c, c^2\lambda)`$ for $`c > 0`$, except the constant of (L4):
- `lmpar`'s output: $`c^2\lambda\,(D/c)^2 = \lambda D^2`$, so (L2) holds with the same $`p`$; (L1) and (L3) do not involve $`D`$; $`\|(D/c)p\| = \|Dp\|/c`$, so A1 is invariant; $`\lambda = 0`$ if and only if $`c^2\lambda = 0`$; $`\|(D/c)^{-1}\tilde g\|/(\hat\Delta/c) = c^2\|D^{-1}\tilde g\|/\hat\Delta`$, so (L4) holds after the change with $`c^2\,\mathtt{dwarf}`$ in place of `dwarf`. With $`c = 1/R_k`$ and $`R_k \le C`$ (from (b)), $`R_k^2\,\mathtt{dwarf} \le C^2\,\mathtt{dwarf}`$;
- the first-iteration rule of step 2, $`\min(\Delta, \|Dp\|)`$, is homogeneous of degree 1 in $`(\Delta, \|Dp\|)`$;
- the Cauchy path: $`t_0 \mapsto t_0/c^2`$ and $`x - (t/c^2)(D/c)^{-2}g = x - tD^{-2}g`$, so the 60 trial points, and the Cauchy step, are the same;
- freezing, shortening, the repair, the safeguard and $`\rho`$ do not involve $`D`$, $`\Delta`$ or $`\lambda`$;
- the radius rules of step 7 are $`\tau\min(\Delta, 10\|Ds\|)`$, $`\max(\Delta, 2\|Ds\|)`$, $`\Delta`$ and $`2\|Ds\|`$, all homogeneous of degree 1 in $`(\Delta, \|Ds\|)`$; the branch depends on $`\rho`$, $`\nu`$, $`\lambda > 0`$ and $`\Delta_L < \Delta`$, all invariant; $`\tau`$ depends on `actred` and `dirder`, which do not involve $`D`$.

By induction on $`k`$: if at trial $`k`$ the two runs have the same $`x_k`$ and the scaled quantities above, they make the same choices at trial $`k`$, and the rules give $`\Delta'_{k+1} = h(\Delta_k, \|D_k s_k\|, \dots)`$ for some degree-1 homogeneous $`h`$. C3 then sets $`\Delta_{k+1} = r_k\Delta'_{k+1}`$ (or $`\Delta'_{k+1}`$ if it does not rescale, with $`R_{k+1} = R_k`$), so $`\tilde\Delta_{k+1} = \Delta_{k+1}/R_{k+1} = h(\tilde\Delta_k, \|\tilde D_k s_k\|, \dots)`$, which is the rule of step 7 in the run of (a). $`\tilde\Delta_{L,k+1} > 0`$ since $`\Delta_{L,k+1} > 0`$. After a rejected step, nothing changes.

(b) With `mode` 1, $`D`$ never decreases, so $`r_k \le \max_j d_{j,k+1}/d_{j,k} \le \prod_j d_{j,k+1}/d_{j,k}`$ since every factor is at least 1, and C3 rescales only when $`r_k > 1`$. The product over $`k`$ telescopes: $`1 \le R_k \le \prod_j d_{j,k}/d_{j,0} \le C`$. $`d_{j,k}`$ is $`d_{j,0}`$, which is a column norm at $`x_0 \in \mathcal L`$ or 1, or a column norm of $`\tilde J`$ at an iterate, which is in $`\mathcal L`$; so $`d_j^{\max} \le \max(1, M)`$. Then $`\tilde d_{j,k} = d_{j,k}/R_k \in [d_{j,0}/C, d_j^{\max}]`$. With `mode` 2, $`R_k = 1`$ and $`D_k = D_0`$. $`\square`$

So H5 holds for the equivalent run, with a lower bound worse by the factor $`C`$, which can be huge (on HS25, $`C \ge 2.9\cdot 10^8`$), and $`\tilde D_k`$ is not monotone. The proof below uses only the bounds of (b). **From now on, $`D_k`$, $`\Delta_k`$, $`\Delta_{L,k}`$ and $`\lambda_k`$ denote the scaling, radii and parameter of the equivalent run of (a)**, $`d_{\mathrm{lo}}`$, $`d_{\mathrm{hi}}`$ their bounds, and $`\lambda_{\min}`$ the constant of (L4) in that run. With these, define

```math
G = \frac{M\,\|f(x_0)\|}{d_{\mathrm{lo}}} \ \ge\ \|D_k^{-1}g_k\|,
\qquad
\beta = \frac{M^2}{d_{\mathrm{lo}}^2} \ \ge\ \|J_k D_k^{-1}\|^2,
\qquad
\bar t = \frac{2(1-\mu_0)}{\beta},
\qquad
c_D = \min\Bigl(d_{\mathrm{lo}}, \frac{1}{d_{\mathrm{hi}}}\Bigr),
```

($`\bar t = \infty`$ if $`\beta = 0`$). The bounds hold because $`x_k \in \mathcal L`$, so $`\|f_k\| \le \|f(x_0)\|`$ and $`\|J_k\| \le M`$. Since $`\|\tilde J_kD_k^{-1}\| \le \|J_kD_k^{-1}\|`$, $`\beta`$ also bounds $`\beta_k = \|\tilde J_kD_k^{-1}\|^2`$, the trial's own value, and $`\bar t_k = 2(1-\mu_0)/\beta_k \ge \bar t`$.

## 4. Lemma 2: the scaled projected path

Fix a trial $`k`$ with $`x = x_k`$ not stationary, and drop the index $`k`$. Change variables to $`y = Dx`$. The box becomes $`\{D\ell \le y \le Du\}`$, the gradient of $`\phi`$ with respect to $`y`$ is $`D^{-1}g`$, its model Hessian is $`D^{-1}J^\top JD^{-1}`$, and clipping commutes with a positive diagonal scaling. So

```math
v(t) := D\,s(t) = P_y(y - t D^{-1}g) - y
```

is the projected-gradient path (3.4) of [BMT90] (p. 314) for the problem in the variables $`y`$, with the Euclidean inner product. For each $`j`$, let $`a_j = |g_j|/d_j`$ and $`b_j \in [0, \infty]`$ the distance, in $`y_j`$, from $`y_j`$ to the bound in the direction $`-g_j`$. Then $`|v_j(t)| = \min(t a_j, b_j)`$, and $`v_j(t)`$ has the sign of $`-g_j`$. Let $`\hat\chi = \|v(1)\|`$, the scaled stationarity measure, and $`\beta_k = \|\tilde JD^{-1}\|^2`$ (any larger value, such as $`\beta`$, can be used instead).

**Lemma 2.**

- (a) $`s(t) \in S`$ for every $`t \ge 0`$, and $`s(t) \ne 0`$ for $`t > 0`$.
- (b) $`\|D s(t)\| \le t\|D^{-1}g\|`$, so $`\|Ds(t)\| \le \Delta`$ for $`t \le t_0`$; $`\|Ds(t)\|^2 \le t\,(-g^\top s(t))`$; $`\|Ds(t)\|`$ is nondecreasing and $`\|Ds(t)\|/t`$ nonincreasing in $`t`$.
- (c) $`-g^\top s(t) \ge \min(t, 1)\,\hat\chi^2`$ for every $`t > 0`$.
- (d) $`q(s(t)) \le (1 - \beta_k t/2)\, g^\top s(t)`$, so the decrease test of step 4 holds for every $`t \in (0, \bar t_k]`$, $`\bar t_k = 2(1-\mu_0)/\beta_k`$. Hence the search stops at $`t_C \ge \min(t_0, \bar t_k/2)`$ if it succeeds, and it succeeds if $`t_0 \le 2^{59}\bar t_k`$.
- (e) If the search succeeds, the Cauchy decrease satisfies
  ```math
  \mathrm{dec}(s_C) \ \ge\ \mu_0\,\hat\chi^2 \min\Bigl(1,\ \frac{\Delta}{\|D^{-1}g\|},\ \frac{\bar t_k}{2}\Bigr).
  ```
- (f) If the search succeeds, then in the variables $`y`$, $`t_C`$ satisfies conditions of the form of (3.5) of [BMT90] (p. 315) with $`\mu_0 = 0.1`$ and $`\mu_2 = \sqrt{2.21}`$ (BMT90 use one $`\mu_2`$ for (3.5) and (3.8); here $`\|Ds_C\| \le \Delta`$), our $`s_C`$ standing for their $`s_k(\alpha_k)`$. If at least one halving occurred, it satisfies (3.6)-(3.7) with $`\gamma_2 = 1/2`$ and $`\tilde\alpha = 2t_C`$. If $`t_C = t_0`$, it satisfies (3.6)-(3.7) when $`\|Ds(t_0)\| \ge \mu_1\Delta`$ (with $`\tilde\alpha = t_0`$), and not necessarily otherwise (the open case of [§6.3](box-constraints.md#63-checking-the-hypotheses)).
- (g) $`c_D\,\chi(x) \le \hat\chi \le \|D^{-1}\tilde g\|`$.
- (h) For $`t \in (0, \bar t_k]`$, $`\mathrm{dec}(s(t)) \ge \mu_0\min(t,1)\,\hat\chi^2`$. If $`\lambda = 0`$, then $`\mathrm{dec}(p) \ge \mu_0\,\hat\chi^2\min(1, \bar t_k)`$ and $`\|Dp\| \ge \mathrm{dec}(p)/\|D^{-1}g\|`$.

*Proof.* (a) For $`j \in F`$, $`x_j`$ is on a bound and $`x_j - t g_j/d_j^2`$ is beyond it (or $`\ell_j = u_j`$), so $`s_j(t) = 0`$. If $`s(t) = 0`$ for some $`t > 0`$, every $`j`$ has $`g_j = 0`$ or $`b_j = 0`$ with $`-g_j`$ pointing out of the box, which is stationarity.

(b) $`|v_j(t)| \le t a_j`$ gives the first bound, and $`|v_j(t)|^2 \le t a_j |v_j(t)| = t\,(-g_j/d_j)\,v_j(t)`$, summed over $`j`$, gives the second, since $`(D^{-1}g)^\top v = g^\top s`$. This is the inequality $`-\langle\nabla f(x_k), s_k(\alpha)\rangle \ge \|s_k(\alpha)\|^2/\alpha`$ that [BMT90] derive from (2.6) (p. 324). The monotonicity is Lemma 2.4 of [BMT90] (p. 312); for a box it is visible from $`|v_j(t)| = \min(t a_j, b_j)`$.

(c) $`-g^\top s(t) = \sum_j a_j\min(t a_j, b_j)`$ and $`\hat\chi^2 = \sum_j \min(a_j, b_j)^2`$. For $`t \le 1`$, $`a_j\min(t a_j, b_j) \ge t\,a_j\min(a_j, b_j) \ge t\min(a_j, b_j)^2`$; for $`t \ge 1`$, $`a_j\min(t a_j, b_j) \ge \min(a_j, b_j)^2`$.

(d) Since $`s(t) \in S`$, $`Js(t) = \tilde Js(t)`$ and $`q(s(t)) = g^\top s(t) + \tfrac12\|\tilde JD^{-1}v(t)\|^2 \le g^\top s(t) + \tfrac12\beta_k\|v(t)\|^2 \le (1 - \beta_k t/2)\,g^\top s(t)`$ by (b). For $`t \le \bar t_k`$, $`1 - \beta_k t/2 \ge \mu_0`$, and $`g^\top s(t) < 0`$ by (a) and (b), so $`q(s(t)) \le \mu_0\, g^\top s(t)`$. If the search halved at least once, $`2t_C`$ failed the test, so $`2t_C > \bar t_k`$. The first $`t_0 2^{-i} \le \bar t_k`$ has $`i \le \max(0, \lceil\log_2(t_0/\bar t_k)\rceil)`$.

(e) $`\mathrm{dec}(s_C) \ge \mu_0(-g^\top s_C) \ge \mu_0\min(t_C, 1)\,\hat\chi^2`$ by the test and (c), and $`t_C \ge \min(t_0, \bar t_k/2)`$ by (d), with $`t_0 = \Delta/\|D^{-1}g\|`$.

(f) (3.5) is the test of step 4 and (b). After a halving, $`2t_C`$ failed the test: since $`g^\top s(2t_C) < 0`$ and $`\mu_0 < 1 - \mu_0`$, $`q(s(2t_C)) > \mu_0\, g^\top s(2t_C) > (1-\mu_0)\, g^\top s(2t_C)`$, which is the first alternative of (3.7), and $`t_C = \tfrac12(2t_C)`$ is (3.6). If $`t_C = t_0`$, (3.6) needs $`t_0 \ge \gamma_1`$, or a $`\tilde\alpha \le t_0/\gamma_2`$ satisfying (3.7); $`\tilde\alpha = t_0`$ satisfies its second alternative exactly when $`\|Ds(t_0)\| \ge \mu_1\Delta`$, and when the projection cuts $`Ds(t_0)`$ below that, no value of $`t`$ above $`t_0`$ was tried.

(g) Componentwise, $`\chi(x)_j = \min(|g_j|, b_j/d_j)`$ and $`v_j(1) = \min(|g_j|/d_j, b_j)`$ in absolute value, and $`\min(a/d, d\,b) \ge \min(1/d, d)\min(a, b)`$. For the second inequality, $`|v_j(1)| \le a_j = |\tilde g_j|/d_j`$ for $`j \notin F`$, and $`v_j(1) = 0`$ for $`j \in F`$ by (a).

(h) The first bound follows from (d) and (c). If $`\lambda = 0`$, $`p`$ minimizes $`q`$ over $`S`$ (L3), and $`s(t) \in S`$ by (a), so $`\mathrm{dec}(p) \ge \mathrm{dec}(s(t))`$ for $`t = \min(1, \bar t_k)`$. Finally $`\mathrm{dec}(p) \le -g^\top p \le \|D^{-1}g\|\,\|Dp\|`$. $`\square`$

**Why not BMT90 Theorem 5.4 directly.** Theorem 5.4 of [BMT90] (pp. 325-326) needs (3.5)-(3.8) at every iteration for the path $`P(x_k - \alpha\nabla f(x_k))`$ of one fixed inner product. Its remark on scaling (pp. 316-317) replaces $`\|\cdot\|`$ by $`\|D_k\cdot\|`$ in the requirements on $`\alpha_k`$ and $`s_k`$, with $`D_k`$, $`D_k^{-1}`$ uniformly bounded, but keeps that path. Lemma 2 shows that our path is BMT90's path in the variables $`y = D_k x`$, which change with $`k`$; it does not show that our Cauchy point is a point of the unscaled path. Moreover, (f) leaves (3.6)-(3.7) open when $`t_C = t_0`$, and the radius rule departs from BMT90's when $`\lambda_k = 0`$ (Lemma 5). The direct proof of [section 7](#7-the-theorem) needs only the bound (e), which holds in every case where the search succeeds, and the bound (h) for the Gauss-Newton step. [CGT88a] allow a scaled path directly (the direction $`w_k`$ with $`D_k^\top D_k w_k = g_k`$, (7), p. 435, with AS.3, p. 437, and AS.5, p. 449), but for their generalized Cauchy point ((9)-(13), pp. 435-436), which is not ours.

## 5. Lemma 3: the repaired step

**Lemma 3.** Under A0, A1 and A3, if $`x_k`$ is not stationary, the step $`s_k`$ of step 5 satisfies (a), (c) and (e), and, if the search of step 4 succeeds, (b) and (d):

- (a) $`x_k + s_k \in \Omega`$ and $`s_k \in S_k`$;
- (b) $`\mathrm{dec}_k(s_k) \ge \kappa\,\mathrm{dec}_k(s_{C,k}) > 0`$, that is, $`q_k(s_k) \le \mu_0\, q_k(s_{C,k})`$: a condition of the form of the first part of (3.8) of [BMT90] (p. 316), with our Cauchy step $`s_{C,k}`$ in place of their $`s_k(\alpha_k)`$, and with the same constant $`\mu_0 = 0.1`$ as in (3.5), since $`\kappa = \mu_0`$;
- (c) $`\|D_k s_k\| \le \mu_2\Delta_k`$, and $`\|D_k s_k\| \le 1.1\Delta_k`$ if $`s_k`$ is not a repaired step that differs from $`\hat s_k`$: the second part of (3.8), in the scaled norm;
- (d) $`\mathcal A(x_{C,k}) \subset \mathcal A(x_k + s_k)`$: a condition of the form of (6.7) of [BMT90] (p. 330), with our Cauchy point in place of theirs, which is H6;
- (e) $`g_k^\top s_k < 0`$: condition (6.5) of [BMT90] (p. 329).

*Proof.* If the search failed, $`s_k = \hat s_k`$ with $`\mathrm{dec}_k(\hat s_k) > 0`$ (A3 (i)): (a) is step 3, (c) is $`\|D_k\hat s_k\| \le \|D_kp_k\| \le 1.1\Delta_k`$ (step 3, A1 and step 2), and (e) is as below. If $`s_k = s_{C,k}`$, (a) and (d) are clear, (b) is $`\kappa \le 1`$ with $`\mathrm{dec}_k(s_{C,k}) \ge \mu_0(-g_k^\top s_{C,k}) > 0`$ (step 4), and (c) is $`\|D_k s_{C,k}\| \le \Delta_k`$ (Lemma 2 (b)). Otherwise $`s_k = s^R_k`$. Let $`I`$ be the set of $`j`$ with $`x_{C,k,j}`$ on a bound.

(a) For $`j \in I`$, $`x_{k,j} + s^R_{k,j} = x_{C,k,j} \in [\ell_j, u_j]`$; for $`j \notin I`$, it is $`x_{k,j} + \hat s_{k,j} \in [\ell_j, u_j]`$ (step 3). If $`j \in F_k`$, $`x_{k,j}`$ is on a bound and the projection brings $`x_{k,j} - t g_{k,j}/d_{j,k}^2`$ back to it, so $`j \in I`$ and $`s^R_{k,j} = s_{C,k,j} = 0`$.

(b) is the test of step 5.

(c) The sets $`I`$ and its complement split the components, so

```math
\|D_k s^R_k\|^2 = \sum_{j\in I} d_{j,k}^2 s_{C,k,j}^2 + \sum_{j\notin I} d_{j,k}^2 \hat s_{k,j}^2
\le \|D_k s_{C,k}\|^2 + \|D_k \hat s_k\|^2
\le \Delta_k^2 + (1.1\Delta_k)^2 = 2.21\,\Delta_k^2 ,
```

using $`\|D_k s_{C,k}\| \le \Delta_k`$ (Lemma 2 (b)) and $`\|D_k\hat s_k\| \le \|D_k p_k\| \le 1.1\Delta_k`$ (step 3, A1 and step 2). If $`s^R_k = \hat s_k`$, the bound is $`1.1\Delta_k`$.

(d) For $`j \in I`$, $`x_{k,j} + s^R_{k,j} = x_{C,k,j}`$, which is on the same bounds as $`x_{C,k,j}`$.

(e) $`0 < \mathrm{dec}_k(s_k) = -g_k^\top s_k - \tfrac12\|J_k s_k\|^2 \le -g_k^\top s_k`$. $`\square`$

The bound $`\mu_2`$ is what the proof needs; the experiments of #252 measured at most $`\|Ds^R\|/\Delta = 1.093`$.

## 6. Lemmas 4 and 5: the LM step and the radius rules

**Lemma 4 (the LM step is not short).** (a) In exact arithmetic, at a non-stationary point, every $`\lambda > 0`$ returned by `lmpar` called with $`\tilde J`$, $`D`$ and $`\hat\Delta`$ satisfies

```math
\lambda \ \le\ \max\bigl(\mathtt{dwarf},\ \mathrm{paru}_0\bigr),
\qquad
\mathrm{paru}_0 = \frac{\|D^{-1}\tilde g\|}{\hat\Delta} ,
```

which is (L4) for R, and, by Lemma 1, (L4) with $`\lambda_{\min} = C^2\,\mathtt{dwarf}`$ for the equivalent run.

(b) In the equivalent run, if $`\lambda_k > 0`$ and $`p_k`$ satisfies (L2), then $`\|D_kp_k\| \ge \|D_k^{-1}\tilde g_k\|/(\beta + \lambda_k)`$. Hence, if $`\chi(x_k) \ge \epsilon`$, $`\hat\Delta_k = \Delta_k`$ and

```math
\Delta_k \ \le\ \delta_{LM} := \frac{\epsilon'}{\beta + \lambda_{\min}},
\qquad \epsilon' = c_D\,\epsilon ,
```

then $`\|D_kp_k\| \ge \Delta_k/2`$.

*Proof.* (a) Let $`\hat g = D^{-1}\tilde g \ne 0`$ (the point is not stationary), $`H = D^{-1}\tilde J^\top\tilde JD^{-1}`$, positive semidefinite, and for $`\lambda > 0`$, $`Dp_\lambda = -(H + \lambda I)^{-1}\hat g`$, the step of (L2) in the variables $`y`$. Let $`\psi(\lambda) = 1/\|Dp_\lambda\| - 1/\hat\Delta`$. By Lemma 7.3.1 of [CGT00] (p. 183), $`\psi`$ is strictly increasing and concave for $`\lambda`$ above minus the smallest eigenvalue of $`H`$, so on $`(0, \infty)`$, and on $`[0, \infty)`$ if $`H`$ is nonsingular. So for $`\lambda`$ and $`\mu`$ there, $`\psi(\mu) \le \psi(\lambda) + \psi'(\lambda)(\mu - \lambda) = \psi'(\lambda)(\mu - \lambda^+)`$, where $`\lambda^+ = \lambda - \psi(\lambda)/\psi'(\lambda)`$ is the Newton iterate. Hence **$`\lambda^+ \le \mu`$ for every $`\mu`$ with $`\psi(\mu) \ge 0`$**: this is the argument of Lemmas 7.3.2 and 7.3.3 of [CGT00] (pp. 185-186), with $`\mu`$ in place of the root. `lmpar`'s correction `par + parc` is this Newton iterate (Moré's iteration (5.4), [Mor78], p. 110), and its initial lower bound `parl`, when $`\tilde J`$ has full rank, is the Newton iterate from $`\lambda = 0`$ ([Mor78], p. 111). Since $`\|(H + \lambda I)^{-1}\| \le 1/\lambda`$, $`\|Dp_\lambda\| \le \|\hat g\|/\lambda`$, so $`\psi(\mathrm{paru}_0) \ge 0`$. Then:
- `parl` $`\le \mathrm{paru}_0`$: the initial `parl` is 0 or a Newton iterate; later, `parl` is set to `par` only when `fp` > 0, that is, $`\psi(\mathtt{par}) < 0 \le \psi(\mathrm{paru}_0)`$, so $`\mathtt{par} < \mathrm{paru}_0`$;
- `paru` starts at $`\mathrm{paru}_0`$ (not 0, since $`\hat g \ne 0`$) and only decreases;
- the starting `par` is clipped to [`parl`, `paru`]; if that gives 0, it is replaced by `gnorm/dxnorm` $`< \mathrm{paru}_0`$, since the Gauss-Newton `dxnorm` exceeds $`1.1\hat\Delta`$ when `lmpar` iterates;
- at the start of an iteration, `par` = 0 is replaced by $`\max(\mathtt{dwarf}, 0.001\,\mathtt{paru}) \le \max(\mathtt{dwarf}, \mathrm{paru}_0)`$;
- at the end of an iteration, $`\mathtt{par} = \max(\mathtt{parl}, \mathtt{par} + \mathtt{parc}) \le \mathrm{paru}_0`$, since both are at most $`\mathrm{paru}_0`$.

The returned $`\lambda > 0`$ is the last `par` used, which is one of these. In the equivalent run, $`R_k^2\lambda`$ satisfies (L4) with $`R_k^2\,\mathtt{dwarf} \le C^2\,\mathtt{dwarf}`$ in place of `dwarf` (proof of Lemma 1 (a)).

(b) $`\|H\| \le \beta`$, so the eigenvalues of $`(H + \lambda I)^{-1}`$ are at least $`1/(\beta + \lambda)`$, whatever the rank of $`\tilde J`$, and $`\|Dp\| \ge \|\hat g\|/(\beta + \lambda)`$. By Lemma 2 (g), $`\|\hat g\| \ge \hat\chi \ge \epsilon'`$. If $`\lambda \le \|\hat g\|/\Delta`$, then $`\|Dp\| \ge \Delta\|\hat g\|/(\beta\Delta + \|\hat g\|) \ge \Delta/2`$, since $`\beta\Delta \le \beta\,\delta_{LM} \le \epsilon' \le \|\hat g\|`$. Otherwise $`\lambda \le \lambda_{\min}`$ by (L4), and $`\|Dp\| \ge \epsilon'/(\beta + \lambda_{\min}) = \delta_{LM} \ge \Delta`$. $`\square`$

So `lmpar`'s exits other than the normal one (the second exit, where `parl` = 0 and `fp` is negative and not increasing, and the 10th) can return a step with $`\|Dp\| < \Delta/2`$ only when $`\Delta`$ is large compared with $`\hat\chi/\beta`$, and they do: with $`J = \begin{pmatrix}1 & 1\\ 0 & 0\end{pmatrix}`$, $`f = (-1, 0)`$, $`D = \mathrm{diag}(10, 0.1)`$ and $`\Delta = 1`$, `lmpar` returns $`\lambda \approx 10^{-18}`$ and $`\|Dp\| \approx 0.0999\,\Delta`$, close to the smallest $`\|Dp\|`$ among the least-squares steps; here $`\|D^{-1}g\|/\beta \approx 0.1`$.

**Lemma 5.** Under A0, A1 and A3, for every trial $`k`$ at a non-stationary $`x_k`$:

- (a) $`\Delta_{L,k}`$ enters only through $`\hat\Delta_k`$ in step 2 and the binding test of step 7. The Cauchy step, the safeguard, $`\rho_k`$ and the rules for $`\Delta`$ use $`\Delta_k`$. So Lemmas 2 and 3 hold whatever the values $`\Delta_{L,k} > 0`$.
- (b) If $`\rho_k < \eta_1`$ (rejected), $`\Delta_{k+1} \le \tfrac12\Delta_k`$.
- (c) $`\Delta_{k+1} \le \sigma_3\Delta_k`$ with $`\sigma_3 = 2\mu_2 \approx 2.97`$.
- (d) $`\Delta_{k+1} \ge \min(0.1\,\Delta_k, \|D_k s_k\|)`$.
- (e) If $`\rho_k \ge 3/4`$, then $`\Delta_{k+1} \ge \Delta_k`$, except in one case **(E)**: $`s_k = p_k`$, $`\Delta_L`$ is not binding, and $`\Delta_{k+1} = 2\|D_k p_k\| < \Delta_k`$. In case E with $`\lambda_k > 0`$, $`\hat\Delta_k = \Delta_k`$.

*Proof.* (a) is the definition of R (steps 2 and 4 to 7). (b) A rejected step has $`\rho_k < 10^{-4} \le 1/4`$, and $`\tau_k\min(\Delta_k, 10\|D_k s_k\|) \le 0.5\Delta_k`$. (c) The other values are $`\Delta_k`$, $`2\|D_k s_k\| \le 2\mu_2\Delta_k`$ and $`\max(\Delta_k, 2\|D_ks_k\|) \le 2\mu_2\Delta_k`$, by Lemma 3 (c). (d) $`\tau_k \ge 0.1`$ gives $`\tau_k\min(\Delta_k, 10\|D_ks_k\|) \ge \min(0.1\Delta_k, \|D_ks_k\|)`$; the other values are at least $`\Delta_k`$ or equal to $`2\|D_ks_k\|`$. (e) For $`\rho_k \ge 3/4`$, the value is $`\max(\Delta_k, 2\|D_ks_k\|) \ge \Delta_k`$ if $`\nu_k = 1`$; $`\Delta_k`$ if $`\nu_k = 0`$ and $`\Delta_L`$ is binding; and $`2\|D_kp_k\|`$ otherwise, where $`\nu_k = 0`$ gives $`s_k = p_k`$ (step 5). In the last case, if the first-iteration rule of step 2 lowered $`\Delta_k`$, then $`\|D_kp_k\| = \Delta_k`$ and $`2\|D_kp_k\| > \Delta_k`$, which is not E; otherwise, with $`\lambda_k > 0`$, not binding means $`\Delta_{L,k} \ge \Delta_k`$, so $`\hat\Delta_k = \Delta_k`$. $`\square`$

**Against BMT90's rule** (p. 314), with $`\eta_1 = 10^{-4}`$, $`\eta_2 = 3/4`$, $`\sigma_1 = 0.1/\mu_2`$, $`\sigma_2 = 1/2`$, $`\sigma_3 = 2\mu_2`$, in the scaled norm:
- after a poor step ($`\rho_k \le 1/4`$, rejected or not), $`\Delta_{k+1} \in [\sigma_1\|D_ks_k\|, \sigma_2\Delta_k]`$, since $`\min(0.1\Delta_k, \|D_ks_k\|) \ge (0.1/\mu_2)\|D_ks_k\|`$. This is BMT90's variation for $`\rho_k \le \eta_2`$, as printed "$`\Delta_{k+1} \in [\sigma_1\|s_k\|, \sigma_1\Delta_k]`$"; we read its upper end as $`\sigma_2\Delta_k`$, the lower end being the change, which is how their proof of Theorem 5.3 uses it ("$`\sigma_1\|s_k\| \le \Delta_{k+1}`$ for any index $`k`$", p. 323). The proof below does not depend on this reading;
- for $`1/4 < \rho_k < 3/4`$: $`\Delta_k`$, or (with $`\lambda_k = 0`$) $`2\|D_ks_k\|`$ or $`\max(\Delta_k, 2\|D_ks_k\|)`$, all in $`[\sigma_1\|D_ks_k\|, \sigma_3\Delta_k]`$. This band is the union of BMT90's rule for $`\rho_k \in (\eta_1, \eta_2)`$, $`[\sigma_1\Delta_k, \sigma_3\Delta_k]`$ (they allow $`\Delta_{k+1} > \Delta_k`$ there), and of its variation $`[\sigma_1\|D_ks_k\|, \sigma_2\Delta_k]`$, chosen per iteration: a value below $`\sigma_1\Delta_k`$ is below $`\sigma_2\Delta_k`$ and fits the variation, and any other fits the rule;
- for $`\rho_k \ge 3/4`$: $`[\Delta_k, \sigma_3\Delta_k]`$, as BMT90 require, except in case E. **The "keep $`\Delta`$ when $`\Delta_L`$ binds" rule is what puts the binding case in this interval**: there $`\|D_kp_k\| \approx \hat\Delta_k = \Delta_{L,k}`$ can be far below $`\Delta_k`$, and $`2\|D_kp_k\|`$ would shrink $`\Delta`$ after a very successful step (variant B of #252). Case E with $`\lambda_k = 0`$ is MINPACK's rule, outside BMT90's; with $`\lambda_k > 0`$ it needs a short step from one of `lmpar`'s other exits. The proof of Lemma 7 handles the first by Lemma 2 (h) and the second by Lemma 4.

## 7. The theorem

**Theorem (global convergence of R).** Assume (P), A0, A1 and A3, and run R (`lmder_bc` or `lmstr_bc`, `mode` 1 or 2) without the stopping tests other than step 1. Then either R stops at a stationary point after finitely many trials, or it generates an infinite sequence $`\{x_k\} \subset \mathcal L`$ with

```math
\lim_{k\to\infty} \chi(x_k) = 0 .
```

Consequently, every limit point of $`\{x_k\}`$ is stationary, $`\{x_k\}`$ has at least one, and the distance from $`x_k`$ to the set of stationary points in $`\mathcal L`$ tends to 0.

The conclusion is that of Theorem 5.4 of [BMT90] (p. 325): every limit point is stationary. Theorem 5.4 does not need a bounded level set, and then says nothing if there is no limit point. Under (P), $`\mathcal L`$ is compact and $`\chi`$ continuous, so the limit $`\lim\chi(x_k) = 0`$ is, equivalently here, the statement that every limit point is stationary (if $`\chi(x_k) \ge \epsilon`$ along a subsequence, it has a limit point $`x^*`$ with $`\chi(x^*) \ge \epsilon`$); it is the form of Theorem 11 of [CGT88a] (p. 450; $`\lim h_k = 0`$ for its own measure). The hypothesis is the one of [§6.4](box-constraints.md#64-what-this-gives-and-the-gaps): $`f`$ continuously differentiable and a bounded level set. The theorem does not use H6 (Lemma 3 (d)), which matters only for identification ([section 9](#9-what-is-not-proved)).

The proof follows the pattern of Theorems 6.4.5 and 6.4.6 of [CGT00] (pp. 136-139; unconstrained), with Lemma 2 (e) as the Cauchy decrease. In what follows, R does not stop, so no $`x_k`$ is stationary, and $`\phi(x_k)`$ is nonincreasing and bounded below by 0, hence convergent.

**Lemma 6 (small radii give very successful steps).** For every $`\epsilon > 0`$ there is a $`\delta(\epsilon) > 0`$ such that, if $`\chi(x_k) \ge \epsilon`$, $`\Delta_k \le \delta(\epsilon)`$ and the search of step 4 succeeds at $`k`$, then $`\rho_k \ge 3/4`$ (so the step is successful).

*Proof.* Let $`\delta_0 = G\min(1, \bar t/2)`$, $`K = \{z \in \Omega : \mathrm{dist}(z, \mathcal L) \le \mu_2\delta_0/d_{\mathrm{lo}}\}`$, which is compact, and $`\omega`$ a modulus of continuity of $`\nabla\phi`$ on $`K`$ ($`\omega(r) \to 0`$ as $`r \to 0`$). Let $`\chi(x_k) \ge \epsilon`$ and $`\Delta_k \le \delta_0`$. By Lemma 2 (g), $`\hat\chi_k \ge c_D\epsilon`$. Since $`\Delta_k/\|D_k^{-1}g_k\| \ge \Delta_k/G`$ and $`\Delta_k/G \le \min(1, \bar t/2) \le \min(1, \bar t_k/2)`$, Lemma 2 (e) and Lemma 3 (b) give

```math
\mathrm{dec}_k(s_k) \ \ge\ \kappa\mu_0\,c_D^2\epsilon^2\,\frac{\Delta_k}{G} .
```

By Lemma 3 (c), $`\|s_k\| \le \|D_ks_k\|/d_{\mathrm{lo}} \le \mu_2\Delta_k/d_{\mathrm{lo}}`$, so the segment $`[x_k, x_k + s_k]`$ is in $`K`$ ($`\Omega`$ is convex). By the mean-value theorem, for some $`\theta \in (0, 1)`$,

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

**Lemma 7.** $`\liminf_{k\to\infty}\chi(x_k) = 0`$.

*Proof.* Suppose that $`\chi(x_k) \ge \epsilon > 0`$ for all $`k \ge k_0`$, and let $`\epsilon' = c_D\epsilon \le \hat\chi_k`$. By A3 (ii), after increasing $`k_0`$, the search of step 4 succeeds at every $`k \ge k_0`$.

*Finitely many successful steps.* Then $`x_k = \bar x`$ for $`k \ge k_1`$, every step is rejected, and $`\Delta_k \to 0`$ by Lemma 5 (b) (the first-iteration rule only lowers $`\Delta_k`$). For $`\Delta_k \le \delta(\epsilon)`$, Lemma 6 makes the step successful: a contradiction.

*Infinitely many successful steps.* On a successful step $`k \ge k_0`$, by $`\rho_k \ge \eta_1`$, Lemma 3 (b) and Lemma 2 (e),

```math
\phi(x_k) - \phi(x_{k+1}) \ \ge\ \eta_1\,\mathrm{dec}_k(s_k) \ \ge\ \eta_1\kappa\mu_0\,\epsilon'^2 \min\Bigl(1,\ \frac{\Delta_k}{G},\ \frac{\bar t}{2}\Bigr). \qquad\text{(7.1)}
```

The left side sums to at most $`\phi(x_0)`$, so $`\Delta_k \to 0`$ along the successful steps. Between two successful steps $`k_i < k_{i+1}`$, $`\Delta_k \le \sigma_3\Delta_{k_i}`$ by Lemma 5 (b) and (c), so $`\Delta_k \to 0`$. Let

```math
\delta_{GN} = \frac{2\mu_0\,\epsilon'^2\min(1, \bar t)}{G} .
```

Choose $`k_2 \ge k_0`$ with $`\Delta_k \le \min(\delta(\epsilon), \delta_{GN}, \delta_{LM})`$ for $`k \ge k_2`$ ($`\delta_{LM}`$ of Lemma 4 (b)). For $`k \ge k_2`$, Lemma 6 gives $`\rho_k \ge 3/4`$, and Lemma 5 (e) gives $`\Delta_{k+1} \ge \Delta_k`$, except in case E, where $`\Delta_{k+1} = 2\|D_kp_k\|`$ and $`s_k = p_k`$. In case E with $`\lambda_k = 0`$, Lemma 2 (h) gives $`2\|D_kp_k\| \ge 2\mu_0\epsilon'^2\min(1, \bar t)/G = \delta_{GN} \ge \Delta_k`$. In case E with $`\lambda_k > 0`$, $`\hat\Delta_k = \Delta_k`$ (Lemma 5 (e)), and $`p_k`$ satisfies (L2), so Lemma 4 (b) gives $`2\|D_kp_k\| \ge \Delta_k`$. Either way case E does not occur, so $`\Delta_k \ge \Delta_{k_2} > 0`$ for every $`k \ge k_2`$, which contradicts $`\Delta_k \to 0`$. $`\square`$

*Proof of the theorem.* If R stops, it is at a stationary point (step 1). Otherwise, suppose that $`\chi(x_k) \ge 2\epsilon`$ for infinitely many $`k`$, for some $`\epsilon > 0`$. By Lemma 7, there are indices $`\underline k_1 < \overline k_1 \le \underline k_2 < \overline k_2 \le \cdots`$ such that $`\chi(x_{\underline k_i}) \ge 2\epsilon`$, $`\chi(x_{\overline k_i}) < \epsilon`$, and $`\chi(x_k) \ge \epsilon`$ for $`\underline k_i \le k < \overline k_i`$ (take $`\overline k_i`$ the first index after $`\underline k_i`$ with $`\chi < \epsilon`$, and $`\underline k_{i+1}`$ the next index after $`\overline k_i`$ with $`\chi \ge 2\epsilon`$). By A3 (ii), for $`i`$ large enough the search succeeds at every $`k \in [\underline k_i, \overline k_i)`$, and then (7.1) holds on the successful steps there, with $`\epsilon' = c_D\epsilon`$. Its left side tends to 0, since $`\phi(x_k)`$ converges, so for $`i`$ large enough the minimum in (7.1) is $`\Delta_k/G`$, and, with $`\|x_{k+1} - x_k\| = \|s_k\| \le \mu_2\Delta_k/d_{\mathrm{lo}}`$ (Lemma 3 (c)),

```math
\phi(x_k) - \phi(x_{k+1}) \ \ge\ c\,\|x_{k+1} - x_k\|,
\qquad c = \frac{\eta_1\kappa\mu_0\,\epsilon'^2\, d_{\mathrm{lo}}}{G\,\mu_2} .
```

This also holds on the rejected steps, where both sides are 0. Summing from $`\underline k_i`$ to $`\overline k_i - 1`$,

```math
\|x_{\overline k_i} - x_{\underline k_i}\| \ \le\ \frac{\phi(x_{\underline k_i}) - \phi(x_{\overline k_i})}{c} \ \longrightarrow\ 0 .
```

$`\chi`$ is continuous on the compact $`\mathcal L`$, hence uniformly continuous there, so $`\chi(x_{\underline k_i}) - \chi(x_{\overline k_i}) \to 0`$. But this difference is greater than $`\epsilon`$: a contradiction. Hence $`\chi(x_k) \to 0`$.

The sequence is in the compact $`\mathcal L`$, so it has limit points, and at a limit point $`x^*`$, $`\chi(x^*) = 0`$ by continuity. If the distance from $`x_k`$ to the (closed) set of stationary points in $`\mathcal L`$ did not tend to 0, a subsequence would stay at a distance $`\ge \epsilon`$ and have a limit point, which is stationary: a contradiction. $`\square`$

## 8. Corollary: convergence of the whole sequence

**Corollary.** Under the assumptions of the theorem, let $`x^*`$ be a limit point of $`\{x_k\}`$ such that

```math
w \in T(x^*),\quad g(x^*)^\top w = 0,\quad w \ne 0 \ \Longrightarrow\ \|J(x^*)\,w\| > 0 , \qquad\text{(8.1)}
```

where $`T(x^*)`$ is the tangent cone of $`\Omega`$ at $`x^*`$ (for example, $`J(x^*)`$ has full column rank). If $`x^*`$ is an isolated limit point, then $`x_k \to x^*`$. This is the case, in particular, if $`x^*`$ is a strict local minimizer of $`\phi`$ on $`\Omega`$ ([BMT90], Theorem 6.1, p. 327), or the only stationary point in a neighbourhood of $`x^*`$ (by the theorem, every limit point is stationary).

*Proof.* This is Theorem 6.5 of [BMT90] (p. 329), whose proof (pp. 329-330) uses: Lemma 6.4 of [BMT90] (pp. 328-329), which holds for any sequence in $`\Omega`$; the quadratic model (6.3) with $`\{B_k\}`$ bounded, here $`B_k = J_k^\top J_k`$ with $`\|B_k\| \le M^2`$ ($`q_k`$ is the model (6.3) on all of $`\mathbb R^n`$); $`q_k(s_k) \le 0`$ and (6.5), which hold by A3 (i) and Lemma 3 (e); the stationarity of $`x^*`$, which the theorem gives; and (6.4) (p. 329) at the limit point $`B^*`$ of $`\{B_k\}`$ along a subsequence $`x_k \to x^*`$. Since $`J`$ is continuous, $`B^* = J(x^*)^\top J(x^*)`$, and (6.4) is (8.1). [BMT90] state (6.4) for every limit point of $`\{(x_k, B_k)\}`$, but their proof uses it only at $`x^*`$. The proof uses no property of the radius, the scaling or the Cauchy point. $`\square`$

Theorem 6.6 and Corollary 6.7 of [BMT90] (pp. 330-331) replace (6.5) by H6 and assume a non-degenerate $`x^*`$; with (6.5) available, Theorem 6.5 is enough, and it does not need non-degeneracy.

## 9. What is not proved

- **Identification of the active bounds.** R keeps H6 exactly (Lemma 3 (d)), but no identification theorem has been checked for it:
  - Theorem 7.2 of [BMT90] (p. 332) assumes that $`\{x_k\}`$ converges to a non-degenerate $`x^*`$, which the corollary gives only under (8.1) and isolation, and condition (5.3) (p. 322) whenever (5.2) converges. For the Gauss-Newton model with $`f`$ twice continuously differentiable, (5.3) is equivalent (pp. 322-323) to $`\langle s_k, (J_k^\top J_k - \nabla^2\phi(x_k))s_k\rangle/\|s_k\|^2 \to 0`$, that is, to $`\sum_i f_i(x^*)\nabla^2 f_i(x^*)`$ vanishing on the limiting step directions: it holds for zero residuals or linear residuals, not in general. Its proof also goes through Theorem 5.5 of [BMT90] (p. 326) and its Cauchy point $`P(x_k - \bar\alpha_k\nabla f(x_k))`$; redoing that step for our scaled backtracking point, with $`D_k`$ changing, has not been done.
  - Theorem 14 of [CGT88a] (p. 453) assumes its generalized Cauchy point ((9)-(11), p. 435), the conditions (12)-(13) (p. 436) against it, and (155) (p. 451) against it. Our backtracking point is not that point; conversely, [BMT90] (p. 316) note that CGT88a's point is not covered by their theory. [BMT90] (p. 309) also report a gap in the proof of Theorem 14, filled in a later note that is not at hand.
  - $`\lim\chi(x_k) = 0`$ does not give identification: by Corollary 3.6 of [BM88] (p. 1207), at a non-degenerate limit, identification is equivalent to the projected gradient $`\nabla_\Omega\phi(x_k)`$ tending to 0, and $`\|\nabla_\Omega\phi\|`$ is only lower semicontinuous ([BMT90], Lemma 2.1 (c), p. 310), while $`\chi`$ is continuous.
- **The assumptions A0, A1 and A3 themselves.** For the method as specified, `lmpar`'s 10th exit (A1) and the 60 halvings (A3) are not proved to be harmless; the implementation in #255 enforces both (remark of [section 2.2](#22-assumptions)), which leaves A0. The #252 measurements found the halving limit reached only at the last two steps of a run, apart from Bard $`n = 3`$ with no minimizer in the box; this is evidence, not proof. Floating point (A0) is not analysed.
- **`lmdif_bc`.** Its model uses a forward-difference Jacobian, whose error, of order $`\sqrt{\varepsilon_{\mathrm M}}`$, does not tend to 0 with $`\Delta_k`$; Lemma 6 needs the exact gradient. The theorem does not apply to it, as for the unbounded `lmdif` ([§6.3](box-constraints.md#63-checking-the-hypotheses)).
- **Where the solver stops.** The theorem is about the infinite sequence. The `ftol` and `xtol` tests (including XA1, which only delays an `xtol` stop) and the tests of `info` 6 to 8 can stop R anywhere; `info` 1 to 4 does not imply stationarity ([§6.5](box-constraints.md#65-known-limitations)). XA1's test $`d_j = 1`$ is also not invariant under the change of scaling of Lemma 1 (in the equivalent run, $`\tilde d_j = d_j/R_k`$); this is harmless here, since the stopping tests are off.
- **Rates**, and convergence of the whole sequence without (8.1) and an isolated limit point.
- **The other candidates of #252** (G and GR, with CGT88a's generalized Cauchy point) are not covered: Lemma 2 is about the backtracking point.

**What the proof uses from the implementation of R:**
- the Cauchy step at the full radius $`\Delta_k`$, not $`\hat\Delta_k`$;
- $`\Delta_{L,k} > 0`$ (not $`\Delta_L \le \Delta`$, nor how $`\Delta_L`$ is updated or rescaled);
- the flag "shortened" set whenever $`s_k \ne p_k`$ (only this direction: setting it in other cases is harmless);
- the rules of step 7 for $`\Delta`$, with $`\Delta`$ kept after a good unshortened step when $`\Delta_L`$ binds;
- C3 rescale factors $`r_k`$ whose product stays in $`[1, C]`$ (rescaling only when $`r_k > 1`$);
- `prered` and `dirder` recomputed for the step actually taken, including the repaired step;
- for A1 and A3, #255's scaling back of a step longer than $`1.1\hat\Delta_k`$ (counted as shortened) and its last try at $`\hat t`$ ([section 2.2](#22-assumptions));
- `lmpar`'s properties (L1) to (L4); its cminpack-only `dxnorm` = 0 exit (#76) is harmless, since it means $`D^{-1}\tilde g = 0`$, a stationary point.

The rest of R is not used: $`\Delta_L \le \Delta`$ and the rules for $`\Delta_L`$, the rescaling of $`\Delta_L`$ and of `lmpar`'s starting $`\lambda`$, and XA1.
