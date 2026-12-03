# Convergence of the bounded Levenberg-Marquardt solvers

This note checks the convergence theory behind `lmder_bc`, `lmdif_bc` and `lmstr_bc` (proposed in [issue #204](https://github.com/devernay/cminpack/issues/204), implemented in `src/lmbc.c`, `src/lmder.c` and `src/lmstr.c`). There is no proof written for this exact method. Instead, it is built to meet the hypotheses of published theorems for trust-region methods with bounds, and this note goes through them one by one, including the points where it departs from them.

## The problem and the method

Minimize $`f(x) = \tfrac12\|F(x)\|^2`$ subject to $`\ell \le x \le u`$, with $`F: \mathbb{R}^n \to \mathbb{R}^m`$, Jacobian $`J`$, gradient $`g = J^\top F`$, the scaling $`D = \mathrm{diag}(d_j)`$ of MINPACK, the trust-region radius $`\Delta`$, and the Gauss-Newton model $`m(s) = \tfrac12\|F + Js\|^2`$. $`P`$ is the projection on the box.

Each iteration, when some bound is finite:
1. computes $`g`$, and freezes the variables on a bound that $`-g`$ pushes outward (and the fixed ones), by zeroing their columns of $`J`$ (of $`R`$ in `lmstr_bc`);
2. computes the Levenberg-Marquardt step $`p`$ with `lmpar`, zeroes its components that point outward from a bound, scales it by the largest $`\alpha \le 1`$ that keeps it in the box, and snaps onto the bounds the components within rounding of them; call $`s`$ the result;
3. computes the generalized Cauchy step $`s_C = P(x - tD^{-2}g) - x`$, for the first $`t = t_0, t_0/2, \dots`$ (at most 60 halvings) with $`m(s_C) - m(0) \le 0.1\, g^\top s_C`$, where $`t_0 = \Delta/\|D^{-1}g\|`$;
4. keeps $`s`$ if $`m(0) - m(s) \ge 0.1\,(m(0) - m(s_C))`$ and every bound active at $`x + s_C`$ is active at $`x + s`$, and takes $`s_C`$ otherwise;
5. accepts the step if $`\rho = \text{actred}/\text{prered} \ge 10^{-4}`$, where prered is computed for the step taken, $`2(m(0) - m(s))/\|F\|^2`$;
6. updates the radius as MINPACK does, except that after a good step that was shortened (step 2 changed $`p`$, or step 4 took $`s_C`$), $`\Delta^+ = \max(\Delta, 2\|Ds\|)`$;
7. updates $`D`$ as MINPACK does with `mode = 1` ($`d_j`$ is the largest column norm so far), except that $`d_j`$ is not updated while $`x_j`$ is on a bound.

## The theory

The class analysed by [CGT88a] (bounds, diagonal scaling) and by [Mor88] and [BMT90] (convex sets) requires, at every iteration:
- (H1) a step in the box, with $`\|Ds\| \le (1+\sigma)\Delta`$;
- (H2) a model decrease at least a fixed fraction of that of a generalized Cauchy step;
- (H3) the ratio test with the model decrease of the step actually taken;
- (H4) a radius that is not decreased after very successful steps, and is decreased by a bounded factor after unsuccessful ones;
- (H5) model Hessians that stay bounded, and a scaling bounded below and above.

Under these, every limit point of the iterates is stationary ([BMT90], Theorem 5.4; [CGT00], p. 459). If, in addition, the step keeps the bounds active at the Cauchy point (H6), the active bounds are identified after finitely many iterations at a non-degenerate limit point ([CGT88a], Theorem 14; [CGT00], Theorem 12.3.8), and from then on the iteration is the unbounded one on the free variables.

## Checking the hypotheses

**H1, steps in the box.** `lmpar` returns $`p`$ with $`\|Dp\| \le 1.1\Delta`$ ($`\sigma = 0.1`$). Shortening and zeroing only reduce $`\|Ds\|`$, snapping moves a component by a rounding error, and $`\|Ds_C\| \le \Delta`$ at every trial, since the unprojected step has length $`t_0\|D^{-1}g\| = \Delta`$ and the projection only shortens it. All trial points are in the box by construction (the tests check that the function is never called outside it).

**H2, sufficient decrease.** Step 4 enforces it with $`\kappa = 0.1`$, against a Cauchy step satisfying the decrease condition (3.3) of [Mor88] with $`\mu_0 = 0.1`$ and the length condition (3.4). The model decrease is exact: the frozen components of $`s`$ and $`s_C`$ are zero (for $`s_C`$, the projection keeps a frozen variable on its bound), so $`\|Js\| = \|R\Pi^\top s\|`$ with the factorization of the frozen Jacobian. Two departures:
- the backtracking starts at the trust-region boundary, $`t_0 = \Delta/\|D^{-1}g\|`$, instead of a fixed $`\gamma`$; starting at the boundary is the usual form of the Cauchy step, but the constants in the proof of [Mor88] (Theorem 4.2 and the bound used for global convergence) should be checked for this choice;
- in floating point, the search stops after 60 halvings. Then there is no Cauchy point, and the candidate step is kept if it decreases the model. In exact arithmetic the search always ends ([Mor88], Theorem 4.2), and in practice this only happens near convergence, when the decrease is at rounding level.

**H3, ratio test.** prered is computed for the step actually taken, $`(-2g^\top s - \|Js\|^2)/\|F\|^2`$. This corrects the formula of cmpfit (see #204, section 5.2).

**H4, radius.** After a poor step ($`\rho < 1/4`$), MINPACK's rule gives $`\Delta^+ = \tau\min(\Delta, 10\|Ds\|)`$ with $`\tau \in [0.1, 0.5]`$, so $`0.1\min(\Delta, \|Ds\|) \le \Delta^+ \le 0.5\,\Delta`$, within the rule allowed by [Mor88] (p. 5) and [BMT90] (p. 314). After a good step:
- when the step was shortened, $`\Delta^+ = \max(\Delta, 2\|Ds\|) \ge \Delta`$, as required;
- when it was not, MINPACK's $`\Delta^+ = 2\|Dp\|`$ is kept. If $`\lambda > 0`$, `lmpar` gives $`\|Dp\| \ge 0.9\Delta`$, so $`\Delta^+ \ge 1.8\Delta`$. **If $`\lambda = 0`$** (the Gauss-Newton step is inside the region), $`2\|Dp\|`$ can be smaller than $`\Delta`$, and the radius shrinks after a good step. This is MINPACK's own behaviour, covered for the unbounded problem by [Mor78], but it departs from H4. Applying the maximum to these steps too would stop the radius from ever shrinking near a solution, so that the `xtol` test could not end the iteration; on the Moré, Garbow & Hillstrom problems with inactive bounds, this cost up to 5 times more evaluations, which is why the exception is kept.

**H5, bounded model and scaling.** The model Hessian is $`D^{-1}J^\top JD^{-1}`$ in the scaled variables. With `mode = 1`, $`d_j \ge \|Je_j\|`$ for the free variables, so its norm is at most $`\|JD^{-1}\|_F^2 \le n`$, without assuming that $`J`$ is bounded ([CGT88a], AS.4). The scaling is bounded below, since $`d_j`$ starts positive and never decreases ([CGT88a], AS.3); not updating $`d_j`$ while $`x_j`$ is on a bound keeps that property. It is bounded above if $`J`$ is bounded on the level set ([CGT88a], AS.5; [BMT90], pp. 316-317). With `mode = 2`, $`D`$ is constant, and H5 holds if $`J`$ is bounded on the level set.

One caveat: for a variable on a bound that is not frozen, the column norm is not taken into account while it stays on the bound, so the bound $`d_j \ge \|Je_j\|`$ can fail for that column during those iterations. The model Hessian is still bounded if $`J`$ is bounded on the level set.

**H6, keeping the Cauchy point's active bounds.** Step 4 enforces it, except when there is no Cauchy point (see H2).

**Finite differences.** The theorems assume exact gradients, or gradient errors of order $`\Delta`$ ([CGST93], (2.13)). The forward differences of `lmdif_bc` have errors of order $`\sqrt{\varepsilon}`$ that do not shrink with $`\Delta`$, so the results apply to `lmdif_bc` only approximately, as for the unbounded `lmdif`. `lmdif_bc` takes each difference step towards the inside of the box, and retries a column with a larger step when the change in $`F`$ is at rounding level.

## What this gives

For `lmder_bc` and `lmstr_bc`, under the usual assumptions ($`F`$ continuously differentiable and $`J`$ bounded on the level set, which is bounded), and up to the departures above (the start of the Cauchy search, the 60-halving limit, and the $`\lambda = 0`$ radius exception):
- every limit point is stationary for the bounded problem;
- at a non-degenerate limit point, the active bounds are identified after finitely many iterations, and the iteration is then MINPACK's Levenberg-Marquardt iteration on the free variables, with its usual local behaviour.

Whole-sequence convergence needs more, for example isolated limit points ([BMT90], Theorem 6.6). Degenerate limit points (a zero gradient component on an active bound) may not be identified ([BM88]); only stationarity is then guaranteed.

## References

- **[BM88]** J. V. Burke, J. J. Moré, "On the identification of active constraints", SIAM J. Numer. Anal. 25(5), 1197-1211, 1988. https://doi.org/10.1137/0725068
- **[BMT90]** J. V. Burke, J. J. Moré, G. Toraldo, "Convergence properties of trust region methods for linear and convex constraints", Math. Programming 47, 305-336, 1990. https://doi.org/10.1007/BF01580867
- **[CGST93]** A. R. Conn, N. I. M. Gould, A. Sartenaer, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization using inexact projections on convex constraints", SIAM J. Optim. 3(1), 164-221, 1993. https://doi.org/10.1137/0803009
- **[CGT88a]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, "Global convergence of a class of trust region algorithms for optimization with simple bounds", SIAM J. Numer. Anal. 25(2), 433-460, 1988. https://doi.org/10.1137/0725029
- **[CGT00]** A. R. Conn, N. I. M. Gould, Ph. L. Toint, *Trust-Region Methods*, SIAM, 2000. https://doi.org/10.1137/1.9780898719857
- **[Mor78]** J. J. Moré, "The Levenberg-Marquardt algorithm: implementation and theory", in Numerical Analysis, Lecture Notes in Mathematics 630, 105-116, Springer, 1978. https://doi.org/10.1007/BFb0067700
- **[Mor88]** J. J. Moré, "Trust regions and projected gradients", in System Modelling and Optimization, Lecture Notes in Control and Information Sciences 113, 1-13, Springer, 1988. https://doi.org/10.1007/BFb0042769
