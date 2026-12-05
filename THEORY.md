# Theory: selecting formulas with instruments

Phase 5 of the plan in [README.md](README.md) (§7, §11). This file states the setting, the assumptions and the results, with proofs. The Monte Carlo evidence each result explains is in README §12; the two simulations written for this phase are in §7.1 below and in [experiments/phase5/summary.md](experiments/phase5/summary.md).

Second pass (2026-10-01): every proof was re-derived line by line; §9 lists what was wrong in the first pass and what changed. Third pass (2026-10-01): two fresh-context referees (separate model instances with no memory of writing the document, one per half) read the proofs cold; §9 lists their findings and the fixes. The theorem statements and proofs stood; Proposition 5 and two informal readings did not, and were repaired. Fourth pass (2026-10-15): the deterministic content of every result was formalized and machine-checked in Lean 4 with Mathlib ([lean/](lean/), report in [lean/REPORT.md](lean/REPORT.md)); §9 lists the two gaps it found and the wording it tightened. Fifth pass (2026-10-16): an independent re-review of every proof, of the alignment with the paper and of the citations, in two rounds of fresh-context instances; §9 lists the findings and the fixes. Sixth pass (2026-12-03): the selection statistic of §0 was compared with the code, which uses a two-step statistic with a weight per candidate; Proposition 1.2 was added to cover it (§9). Seventh pass (2026-12-04): the selection statistic was changed to Hansen's $J$ with one robust weight from a pilot fit, the same for all candidates; §0 defines it, Remark 5 to Theorem 1 and the remark after Corollary 2.5 say what the results cover, and every Monte Carlo figure quoted here was recomputed with it (§9). A human reading before submission remains advisable.

Notation in the paper ([paper/](paper/)) differs from this file in three symbols, to avoid clashes with the Monte Carlo designs and the formula alphabet: the variance ratio $\rho := \bar\sigma^2/\sigma^2$ of Setting (F) is written $\nu$, the moment-noise vector $Z := \sqrt n\,\bar u/\sigma$ is written $U$, and the conditional-moment map $m(h)$ of the discrete-instrument section is written $\mu(h)$; the paper also numbers the results in order of appearance (Theorem 1(iii) of this file is its Theorem 2, Theorem 2 its Theorem 3, and so on; the full correspondence is in [REPLICATION.md](REPLICATION.md) §6.2), and its Assumption (A4) is (A5) here. Result numbering is the same in both.

**Status**

| Result | What it says | Status |
|---|---|---|
| Lemma 1 | Bounded constants make the identification gap positive | Proved |
| Lemma 2 | Spline-GMM and kernel (MMR) criteria satisfy the conditions used below | Proved (standard tools) |
| Theorem 1 (i)–(ii) | Consistency and selection of a minimal true formula, for any candidate generator that covers the truth | Proved for the common-scale statistic. The pilot-weight statistic the code selects with is covered, under (A2$_K$), when the eigenvalues of the pilot weight are bounded and bounded away from zero in probability (Remark 5); for a sieve dimension chosen from a finite grid this follows from fixed-dimension convergence of the pilot, which is not verified for sample-quantile knots; the deterministic core of the remark is machine-checked (Lean unit U16), the probabilistic steps are not |
| Corollary 1.1 | Parametric rate $n^{-1/2}$ when the law is in the class | Proved; for the pilot-weight statistic under the same condition |
| Proposition 1.2 | Theorem 1 (i)–(ii) and the parametric rate for the two-step statistic (a weight per candidate), which Phases 2–3 select with | Proved; not machine-checked (added in the sixth pass) |
| Theorem 1 (iii) | Split-sample normality, Hansen's $J$, Anderson–Rubin sets | Proved (standard GMM results, applied conditionally); simulated in §7.1 |
| Proposition 5 | An identification-robust confidence set for the formula: the diagnostic that reports weak identification instead of a formula | Proved for the plain statistic; the two implementation guards (sample envelope, winsorized weight) need condition (E) and a slowly growing cap, stated with their costs; evaluated on the Phase 4 runs in §7.1 |
| Theorem 2 | Finite-sample selection bound with two failure channels, separation and complexity; all constants explicit | Proved for GMM with population-orthonormal instruments, a known scale, sub-Gaussian errors and a bounded Lipschitz class |
| Corollary 2.2 | A per-node structure penalty removes the size of the tree from the complexity condition, except through $k_s$ and the local deviation; the maximal size enters through $3\log L$ and the level of that deviation | Proved; its constants certify nothing at practical $n$, so it fixes the direction of the structure term, not its weight (§4, Numbers) |
| Corollary 2.3 | Candidates from an independent sample shrink the union bound to the candidate set | Proved; simulated in §7.1 |
| Proposition 2.4 | The bound survives perturbed weights: the sample-orthonormalized instruments of the code's first step, an estimated common scale (one more event) | Proved. For the pilot-weight statistic the code selects with, it gives the bound on an event whose probability is not bounded (remark after Corollary 2.5); the two-step statistic is further from it |
| Proposition 4 (a)–(b) | Discrete instruments: formulas with $\ge J$ constants can zero the criterion | Proved |
| Conjecture 4 (c) | Fewer constants than support points: generically identified | Precise transversality hypothesis stated; a design family of dimension $\ge J - p_s$ is needed. *Beyond the paper* |
| Theorem 3 (a) | Fixed size, misspecified law: convergence to the pseudo-true set | Proved |
| Theorem 3 (b) | Growing size: consistency on a compact support, any number of regressors | Proved. The unbounded-support version is *beyond the paper* |
| Proposition 3.3 | Rates for growing size reduce to a modulus of injectivity on the sieve | Proved; bounding the modulus is open. *Beyond the paper* |
| Kernel criterion, exact | Theorem 2 for the $O(n^2)$ kernel criterion | Open; the Nyström version is covered when its landmarks, bandwidth and standardization are fixed or come from an independent sample, which the code does not do. *Beyond the paper* |

**Scope for the paper.** The paper contains Theorems 1 and 2 with their corollaries and Propositions 2.4 and 5, Theorem 3 (a) and (b) on a compact support, Proposition 4 (a)–(b), and the simulations of §7.1. Four items are **beyond the paper**; they are marked as such where they appear below and will be stated as open problems in the paper, not resolved:
1. the rate problem for growing formula size (Proposition 3.3: bounding the sieve modulus);
2. Theorem 3 (b) on an unbounded support (§6, remark);
3. Theorem 2 for the exact kernel criterion and for the estimation error of an estimated weight, the pilot weight of the selection statistic included (§4, remarks);
4. Conjecture 4 (c), generic identification below $J$ constants (§5).

---

## 0. Setting

**Data.** Observations $W_i = (y_i, X_i, Z_i)$, $i = 1, \dots, n$, are i.i.d. copies of $W = (y, X, Z)$, with $X \in \mathcal X \subseteq \mathbb R^d$.

*Clustered data.* Every result below is stated and proved for i.i.d. observations. The two applications of README §12.9 have observations that are sampled or shocked in groups (households of one primary sampling unit; stores in one week). There the code replaces the moment variance $n^{-1}\sum_i b_ib_i'r_i^2$ by its cluster-robust version, $n^{-1}\sum_g(\sum_{i \in g} b_ir_i)(\sum_{i \in g} b_ir_i)'$, in the pilot weight, the two-step weight, the S statistic and the Wald standard errors (`symiv.criteria.clustered`). With i.i.d. clusters of bounded size this is the i.i.d. theory with the cluster as the observation and the cluster's summed moment contribution as its moment, and the number of clusters in the role of $n$ in the limit statements; that restatement is not written out, the BIC penalty in the code keeps $\ln n$ with $n$ the number of rows, and no result here covers few large clusters.

**Model.**

$$y = f_0(X) + u, \qquad E[u \mid Z] = 0, \qquad E[y^2] < \infty.$$

Write $\lVert \cdot \rVert$ for $L^2$ norms, and let $T$ be the conditional-expectation operator, $(Th)(z) = E[h(X) \mid Z = z]$, from $L^2(P_X)$ to $L^2(P_Z)$. It satisfies $\lVert Th \rVert \le \lVert h \rVert$.

**Formulas.**
- **Trees.** A tree $s$ is an expression tree over an alphabet of $m$ symbols: binary and unary operators, the $d$ variables, and a constant placeholder. It has $\ell_s$ nodes and $p_s$ constant placeholders, and defines $f_s(x;\theta)$ for $\theta$ in its parameter set $\Theta_s$.
- **Parameter sets.** $\Theta_s$ is a closed subset of $[-C, C]^{p_s}$ on which $f_s(\cdot;\theta)$ is finite on the support of $X$ and (A3) below holds; it is compact and nonempty (a tree whose parameter set would be empty is dropped from $\mathcal S_L$). Where the formula is finite everywhere, $\Theta_s$ is the whole cube. For $\log(x - c)$ on a support bounded below by $x_{\mathrm{lo}}$, it is $\{c \le x_{\mathrm{lo}} - \eta\}$ for some margin $\eta > 0$. The code discards candidates whose refit gives non-finite residuals, which is the sample version of this restriction.
- **Formula class.** $\mathcal S_L$ is the set of trees with at most $L$ nodes. Write $\mathcal F_s = \{f_s(\cdot;\theta) : \theta \in \Theta_s\}$ and $\mathcal F_L = \bigcup_{s \in \mathcal S_L} \mathcal F_s$.
- **How many trees.** Unary-binary plane trees with $\ell$ nodes are counted by a Motzkin number, which is at most $3^{\ell}$. Each node gets one of $m$ labels, so there are at most $(3m)^{\ell}$ trees of size $\ell$ (an overcount: labels must match arities), and

  $$\log\lvert\mathcal S_L\rvert \le L\log(3m) + \log 2.$$

**True trees.**
- **(A0) Well-specified:** $f_0 \in \mathcal F_L$. Throughout, $f_0 \in L^2(P_X)$: (A0) with (A3) gives it, and the results that drop (A0) assume it.
- **True and wrong trees.** $\mathcal S_0 = \{s : f_0 \in \mathcal F_s\}$ is the set of true trees, equality being in $L^2(P_X)$. Every other tree in $\mathcal S_L$ is *wrong*: $f_s(\cdot;\theta) \ne f_0$ for every $\theta \in \Theta_s$.
- **Minimal true trees.** $p_0 = \min_{s \in \mathcal S_0} p_s$ is the smallest number of constants that can represent $f_0$. The minimal true trees are $\mathcal S_0^{\min} = \{s \in \mathcal S_0 : p_s = p_0\}$.
- **Zero sets.** For $s \in \mathcal S_0$, $\Theta_s^0 = \{\theta \in \Theta_s : f_s(\cdot;\theta) = f_0\}$.

$\mathcal S_0^{\min}$ usually has several elements; for example, $a + b\log x$ and $\log(c\,x^{b})$ are both minimal trees for the log law. "Recovering the form" means selecting *some* element of $\mathcal S_0^{\min}$. That is exactly the Monte Carlo's criterion: refit the constants to the noise-free $f_0$, then require an exact fit and $p \le p_0$.

**Assumptions.**
- **(A1)** $E[u \mid Z] = 0$.
- **(A2) Restricted identification:** for $f \in \mathcal F_L$, $T(f - f_0) = 0$ implies $f = f_0$.
- **(A3) Regularity:** each $f_s(\cdot;\theta)$ is measurable; for every $s$ and every $x$, $\theta \mapsto f_s(x;\theta)$ is continuous on $\Theta_s$, and $\sup_{\theta \in \Theta_s} \lvert f_s(x;\theta)\rvert \le F(x)$ with $F$ measurable and $E[F(X)^2] < \infty$.

**Estimator.** Given a sample criterion $Q_n$ (Section 2), the estimator works in three steps:
1. **Refit.** Each candidate $s$ gets $\hat\theta_s \in \arg\min_{\theta \in \Theta_s} Q_n(f_s(\cdot;\theta))$; write $\hat Q_s = Q_n(f_s(\cdot;\hat\theta_s))$.
2. **Select.**

   $$\hat s \in \arg\min_{s \in \hat{\mathcal S}} \ \mathrm{crit}_n(s), \qquad \mathrm{crit}_n(s) = J_n(s) + \mathrm{pen}_n(s), \qquad \mathrm{pen}_n(s) = p_s\kappa_n + w\,\ell_s\log m.$$

   Ties go to fewer constants, then fewer nodes.
3. **Estimate.** $\hat f$ is the selected formula with its refitted constants.

**The statistic.** $J_n(s)$ scores the fit of every candidate with one weight. For the GMM criterion with instruments $b(Z) \in \mathbb R^K$ and moments $\hat g(s,\theta) = n^{-1}\sum_i b(Z_i)(y_i - f_s(X_i;\theta))$,

$$J_n(s) = n\min_{\theta \in \Theta_s}\hat g(s,\theta)'\hat\Omega^{-1}\hat g(s,\theta), \qquad \hat\Omega = \frac1n\sum_i b(Z_i)b(Z_i)'\bigl(y_i - \tilde f(X_i)\bigr)^2, \qquad \hat f = f_{\hat s}(\cdot;\tilde\theta_{\hat s}),$$

where $\tilde f$ is a pilot estimate that does not depend on the candidates, in the code a sieve 2SLS curve whose number of terms is chosen by cross-validation on the moment criterion, and $\tilde\theta_s$ is the minimizer. This is Hansen's $J$ with a heteroskedasticity-robust weight that is the same for every candidate: the **pilot-weight statistic**. In the notation of the three steps it is $n\hat Q_s$ for the criterion $Q_n(f) = \hat g(f)'\hat\Omega^{-1}\hat g(f)$, a GMM criterion in the sense of Lemma 2(a) whenever $\hat\Omega$ converges in probability to a positive definite matrix, for which $\tilde f$ need not be consistent (Remark 5 to Theorem 1). It is what `symiv.selection` computes by default (`symiv.gmm.pilot_weight`, then `fit_gmm(..., weight=W)`) and what the experiments of Phases 4–8 select with.

Two other versions of the statistic appear below:
- **Common scale.** $J_n(s) = n\hat Q_s/\hat\sigma^2$ and $\hat f = f_{\hat s}(\cdot;\hat\theta_{\hat s})$, with $Q_n$ any criterion of Section 2 and $\hat\sigma^2 \to_p \sigma_*^2 \in (0, \infty)$ a scale common to all candidates. Theorems 1–3 are stated for it. The pilot-weight statistic is the case with the weight $\hat\Omega^{-1}$ inside the criterion and $\hat\sigma^2 = 1$; the 2SLS weight with $\hat\sigma^2$ a residual variance is the case that is efficient under conditional homoskedasticity $E[u^2 \mid Z] = \sigma^2$.
- **Two-step.** Each candidate gets the heteroskedasticity-robust weight of its own first-step residuals, $\hat\Omega_s = n^{-1}\sum_i b(Z_i)b(Z_i)'(y_i - f_s(X_i;\hat\theta_s))^2$, where $\hat\theta_s$ minimizes the criterion with the 2SLS weight, a second step $\tilde\theta_s$ that lowers the weighted criterion from its value at $\hat\theta_s$, and

  $$J_n(s) = n\,\hat g(s,\tilde\theta_s)'\hat\Omega_s^{-1}\hat g(s,\tilde\theta_s), \qquad \hat f = f_{\hat s}(\cdot;\tilde\theta_{\hat s}).$$

  This is Hansen's $J$ of each candidate after its own two-step GMM (`fit_gmm` without a `weight` argument). It was the selection statistic of the code until the seventh pass, and it remains the statistic of the experiments of Phases 2 and 3, which were not rerun. Proposition 1.2 (§3) shows that selection with it is consistent, but a weight that depends on the candidate scores a badly fitting formula leniently; §7.1 compares the three versions on the same candidates.

The other ingredients:
- $\hat{\mathcal S} \subseteq \mathcal S_L$ is the candidate set, from any generator;
- Theorem 1 needs only an $O_p(1)$ bound on the statistic at the truth ((C3)), not its $\chi^2$ calibration;
- $\kappa_n$ is the per-constant penalty: $\ln n$ (BIC), $2.01\ln\ln n$ (HQIC) or $2$ (AIC);
- $w \ge 0$ is the weight of the structure term.

This is the rule of every experiment; the phases differ in the statistic and in $w$ (Phases 2–3: the two-step statistic and $w = 0$; from Phase 4 on: the pilot-weight statistic, with $w = 0.5$ as the default and the other rules for comparison). MMSC-BIC (README §6.3) is $\kappa_n = \ln n$, $w = 0$, since $J - (K - p)\ln n = \mathrm{crit}_n - K\ln n$. "BIC + structure" is $w = 0.5$ or $1$. In the code the alphabet has $m = 10$ symbols for one regressor: six binary operators, two unary, the constant, the variable.

**Coverage** is the event $\{\hat{\mathcal S} \cap \mathcal S_0^{\min} \neq \emptyset\}$: the candidates contain a minimal true tree. If it fails, the failure is a search failure. Coverage is not guaranteed by anything below: it is a property of the generator, and the Monte Carlo reports it separately.

---

## 1. Identification on a bounded formula class

**Lemma 1.** Assume (A3); for (b) and (c) assume also (A2). Minima and infima over empty sets are $+\infty$ (in (b), a class without wrong trees; in (c), $\varepsilon$ beyond the diameter of $\mathcal F_L$).

(a) $\theta \mapsto f_s(\cdot;\theta)$ is continuous from $\Theta_s$ into $L^2(P_X)$, so each $\mathcal F_s$, and therefore $\mathcal F_L$, is compact.

(b) Every wrong tree has a positive separation $\delta_s := \min_{\theta \in \Theta_s} \lVert T(f_s(\cdot;\theta) - f_0)\rVert^2 > 0$. Hence $\delta_L := \min_{s \notin \mathcal S_0} \delta_s > 0$.

(c) For every $\varepsilon > 0$,

$$\omega_L(\varepsilon) := \inf\{\lVert T(f - f_0)\rVert^2 : f \in \mathcal F_L,\ \lVert f - f_0\rVert \ge \varepsilon\} > 0.$$

*Proof.*
- (a) If $\theta_k \to \theta$ in $\Theta_s$, then $f_s(x;\theta_k) \to f_s(x;\theta)$ for every $x$, and $\lvert f_s(x;\theta_k) - f_s(x;\theta)\rvert^2 \le 4F(x)^2$. Dominated convergence gives $L^2$ convergence. A continuous image of a compact set is compact, and a finite union of compact sets is compact.
- (b) $\theta \mapsto \lVert T(f_s(\cdot;\theta) - f_0)\rVert^2$ is continuous, by (a) and the continuity of $T$. It is positive on $\Theta_s$ by (A2), because a wrong tree never equals $f_0$. A positive continuous function on a compact set has a positive minimum.
- (c) The set $\{f \in \mathcal F_L : \lVert f - f_0\rVert \ge \varepsilon\}$ is closed in the compact $\mathcal F_L$, hence compact. The map $f \mapsto \lVert T(f - f_0)\rVert^2$ is continuous, and by (A2) it is positive there. $\blacksquare$

**Remark (ill-posedness).** $\omega_L$ is a modulus of injectivity of $T$ at $f_0$ on $\mathcal F_L$: the squared inverse function of the modulus of continuity of $T^{-1}$ on $T(\mathcal F_L)$, large when identification is strong. Theorem 1 uses the same argument with $Q$ in place of $\lVert T(\cdot)\rVert^2$, and Proposition 5(c) with the identity-weight criterion.
- **Why bounded constants regularize.** Over a ball of functions, the analogous modulus is zero; that is why nonparametric IV is ill-posed. Over bounded-constant formulas of bounded size it is positive.
- **What it does not give.** It gives no rate: $\omega_L(\varepsilon)$ can be tiny, and it shrinks as $L$ or $C$ grows.
- **Link to §7 of the README.** The separation constant $\delta_L$ is the part of this modulus that comes from wrong trees.

---

## 2. Criteria

All results below use three properties of a sample criterion $Q_n$ and its population limit $Q$:

- **(C1)** $Q \ge 0$, $Q$ is continuous on $\mathcal F_L$ in the $L^2$ norm, and for $f \in \mathcal F_L$: $Q(f) = 0 \iff f = f_0$.
- **(C2)** $\sup_{f \in \mathcal F_L} \lvert Q_n(f) - Q(f)\rvert \to_p 0$.
- **(C3)** $n\,Q_n(f_0) = O_p(1)$.

**Lemma 2.**

(a) **Spline-GMM (criterion (b) of README §6.2).**
- *Setting.* Fix $K$. The instruments $b(Z) \in \mathbb R^K$ have $E[bb']$ nonsingular, $E[\lVert b\rVert^2 (y^2 + F(X)^2)] < \infty$ and $E[\lVert b\rVert^2 u^2] < \infty$.
- *Criterion.* $Q_n(f) = \hat g(f)'\hat W \hat g(f)$, where $\hat g(f) = n^{-1}\sum_i b(Z_i)\,(y_i - f(X_i))$ and $\hat W$ is positive semidefinite for every $n$ (as the 2SLS and efficient weights are, so that $Q_n \ge 0$) with $\hat W \to_p W$ positive definite. With 2SLS weights $\hat W = (n^{-1}\sum_i b_i b_i')^{-1}$, this is the code's $\lVert A'r\rVert^2/n$, and $Q(f) = \lVert \Pi_K T(f_0 - f)\rVert^2$, where $\Pi_K$ projects onto $\mathrm{span}(b)$.
- *Result.* (C2) and (C3) hold. (C1) holds if and only if

  **(A2$_K$)** for $f \in \mathcal F_L$, $\Pi_K T(f - f_0) = 0$ implies $f = f_0$.

(b) **Kernel MMR (criterion (c)).**
- *Setting.* The kernel $k$ is bounded ($\sup_z k(z,z) \le \bar\kappa$), continuous on a separable space of instruments (so its RKHS $\mathcal H$ is separable, [Steinwart & Christmann 2008](https://doi.org/10.1007/978-0-387-77242-4), Lemma 4.33, and $z \mapsto k(z,\cdot)$ is Bochner integrable), and integrally strictly positive definite in the sense of [Sriperumbudur, Fukumizu & Lanckriet (2011)](https://jmlr.org/papers/v12/sriperumbudur11a.html): $\iint k\,d\mu\,d\mu > 0$ for every nonzero finite signed Borel measure $\mu$, which the Gaussian kernel satisfies.
- *Criterion.* $Q_n(f) = n^{-2}\sum_{i,j} r_i r_j\, k(Z_i, Z_j)$ with $r_i = y_i - f(X_i)$. Its limit is $Q(f) = E[\,T(f_0 - f)(Z)\; T(f_0 - f)(Z')\; k(Z, Z')\,]$, with $Z'$ an independent copy of $Z$.
- *Result.* (C1) holds under (A2) alone, and (C2)–(C3) hold under (A3) and $E[y^2] < \infty$.

*Proof.*
- **(a), (C2).** The uniform law of large numbers ([Newey & McFadden 1994](https://doi.org/10.1016/S1573-4412(05)80005-4), Lemma 2.4) applies to $\theta \mapsto b(z)(y - f_s(x;\theta))$ on each compact $\Theta_s$. The map is continuous, with integrable envelope $\lVert b(z)\rVert(\lvert y\rvert + F(x))$ (integrable by Cauchy–Schwarz). There are finitely many trees, and $\hat W \to_p W$.
- **(a), (C3).** $\sqrt n\,\hat g(f_0) = n^{-1/2}\sum_i b(Z_i)u_i$ has mean zero, because $E[bu] = E[b\,E(u \mid Z)] = 0$. Its second moment is $E[\lVert b\rVert^2u^2] < \infty$, so it is $O_p(1)$ by Chebyshev's inequality.
- **(a), (C1).** $Q(f) = 0$ if and only if $g(f) = 0$, if and only if $\Pi_K T(f_0 - f) = 0$. Continuity follows from $\lVert g(f) - g(f')\rVert \le (E\lVert b\rVert^2)^{1/2}\lVert f - f'\rVert$.
- **(b), (C2).** Write $Q_n(f) = \lVert n^{-1}\sum_i r_i\varphi(Z_i)\rVert_{\mathcal H}^2$ with $\varphi(z) = k(z, \cdot)$ and $\lVert\varphi(z)\rVert_{\mathcal H} \le \sqrt{\bar\kappa}$. The same uniform-law argument works in the separable Hilbert space $\mathcal H$, using Mourier's strong law in separable Banach spaces ([Mourier 1953](https://www.numdam.org/item/AIHP_1953__13_3_161_0/)) at the grid points.
- **(b), (C3).** $E\lVert n^{-1/2}\sum_i u_i\varphi(Z_i)\rVert_{\mathcal H}^2 = E[u^2k(Z,Z)] \le \bar\kappa E[u^2]$. The cross terms vanish because $E[u\varphi(Z)] = 0$.
- **(b), (C1).** $Q(f) = \lVert E[T(f_0 - f)(Z)\varphi(Z)]\rVert_{\mathcal H}^2$. Continuity: $\lVert E[h\varphi]\rVert_{\mathcal H} \le \sqrt{\bar\kappa}\,\lVert h\rVert$ and $\lVert T\rVert \le 1$. For an integrally strictly positive definite kernel, $\lVert E[h(Z)\varphi(Z)]\rVert_{\mathcal H}^2 = \iint k\,d\mu\,d\mu$ with $\mu := h\,dP_Z$ a finite signed measure ($h \in L^2 \subseteq L^1$), so it vanishes only if $\mu = 0$, i.e. $h = 0$ almost surely (Sriperumbudur, Fukumizu & Lanckriet 2011; the criterion is that of [Zhang et al. 2020](https://arxiv.org/abs/2010.07684) and Muandet et al. 2020). $\blacksquare$

**Remark.** (A2$_K$) is stronger than (A2), and it fails for discrete instruments once formulas have many constants (Section 5). The exact kernel criterion needs only (A2), which is one argument for it. The Nyström approximation, with landmarks fixed in advance or drawn from an independent sample, is a GMM criterion with $K$ landmark instruments (remark after Corollary 2.5), to which Lemma 2(a) applies, so it needs (A2$_K$) for those instruments; the code draws its landmarks from the selection sample. In Phase 4 kernel instruments selected as well as the spline instruments (55% recovery with either).

---

## 3. Theorem 1: consistency and selection

**Theorem 1.** Assume (A0), (A1), (A3), and a nonnegative criterion $Q_n$ satisfying (C1)–(C3). Let $\kappa_n \ge 0$ with $\kappa_n \to \infty$ and $\kappa_n/n \to 0$, let $w \ge 0$ be fixed, and let $\hat\sigma^2 \to_p \sigma_*^2 \in (0,\infty)$. The candidate set $\hat{\mathcal S}$ may depend on the data in any way.

(i) If $P(\hat{\mathcal S} \cap \mathcal S_0 \neq \emptyset) \to 1$, then $\lVert \hat f - f_0\rVert \to_p 0$.

(ii) If $P(\hat{\mathcal S} \cap \mathcal S_0^{\min} \neq \emptyset) \to 1$, then $P(\hat s \in \mathcal S_0^{\min}) \to 1$.

*Proof.*

**Setup.** Let $R_n := \sup_{f \in \mathcal F_L}\lvert Q_n(f) - Q(f)\rvert = o_p(1)$, by (C2). Let $E_n$ be the coverage event. On $E_n$, pick $s^* \in \hat{\mathcal S} \cap \mathcal S_0$ (for (ii), in $\mathcal S_0^{\min}$) and $\theta^* \in \Theta_{s^*}^0$. Then $\hat Q_{s^*} \le Q_n(f_0)$, so

$$\mathrm{crit}_n(s^*) \le \frac{n\,Q_n(f_0)}{\hat\sigma^2} + \mathrm{pen}_n(s^*) = O_p(1) + O(\kappa_n). \tag{3.1}$$

**(i)**
1. Because $\hat s$ minimizes $\mathrm{crit}_n$ over $\hat{\mathcal S}$ and penalties are nonnegative, $n\hat Q_{\hat s}/\hat\sigma^2 \le \mathrm{crit}_n(s^*)$.
2. Then $\hat Q_{\hat s} \le \hat\sigma^2\,\mathrm{crit}_n(s^*)/n = o_p(1)$, by (3.1) and $\kappa_n/n \to 0$.
3. Hence $Q(\hat f) \le \hat Q_{\hat s} + R_n = o_p(1)$.
4. Fix $\varepsilon > 0$. By (C1) and Lemma 1(a), $\eta(\varepsilon) := \inf\{Q(f) : f \in \mathcal F_L,\ \lVert f - f_0\rVert \ge \varepsilon\} > 0$, since it is the infimum of a positive continuous function over a compact set.
5. So $P(\lVert\hat f - f_0\rVert \ge \varepsilon) \le P(Q(\hat f) \ge \eta(\varepsilon)) + P(E_n^c) \to 0$.

**(ii), wrong trees.** For a wrong $s$, $\delta_s^Q := \min_\theta Q(f_s(\cdot;\theta)) > 0$, by (C1) and compactness. On $E_n$,

$$\mathrm{crit}_n(s) \ge n\hat Q_s/\hat\sigma^2 \ge n(\delta_s^Q - R_n)/\hat\sigma^2.$$

This exceeds $\mathrm{crit}_n(s^*) = O_p(\kappa_n) = o_p(n)$ with probability tending to one. There are finitely many wrong trees, so $P(\hat s \notin \mathcal S_0) \to 0$.

**(ii), over-parameterized true trees.** For $s \in \mathcal S_0$ with $p_s > p_0$, since $\hat Q_s \ge 0$,

$$\mathrm{crit}_n(s) - \mathrm{crit}_n(s^*) \ \ge\ (p_s - p_0)\kappa_n + w(\ell_s - \ell_{s^*})\log m - \frac{nQ_n(f_0)}{\hat\sigma^2} \ \ge\ \kappa_n - wL\log m - O_p(1) \to \infty.$$

So $P(\hat s \in \mathcal S_0,\ p_{\hat s} > p_0) \to 0$. Every tree outside $\mathcal S_0^{\min}$ is wrong or over-parameterized, there are finitely many, and each loses to $s^*$ with probability tending to one; therefore $P(\hat s \in \mathcal S_0^{\min}) \to 1$. $\blacksquare$

**Remarks.**
1. **Little is needed near the truth.** The proof needs no interior true constants, no rank condition and no $\chi^2$ limit. It uses only (C3), an $O_p(1)$ bound at the truth, and the linear growth of the criterion for wrong trees. Over-parameterized trees, whose extra constants may be unidentified ([Andrews & Cheng 2012](https://doi.org/10.3982/ECTA9456)), do no harm to selection: they lose on the penalty.
2. **Penalties.**
   - BIC and HQIC satisfy $\kappa_n \to \infty$ and $\kappa_n/n \to 0$; AIC does not. Under AIC, over-parameterized true trees win with probability that does not vanish: when $s \supset s^*$ are nested and regular ((A5) below, applied to $s$ with rank $p_s$ in (c), so that the extra constants are identified) and both $J$ statistics use the same efficient weight (or the 2SLS weight under conditional homoskedasticity), $J_n(s^*) - J_n(s) \to_d \chi^2_{p_s - p_0}$, so with $w = 0$, $P(\mathrm{crit}_n(s) < \mathrm{crit}_n(s^*)) \to P(\chi^2_{k} > 2k) > 0$ with $k = p_s - p_0$ (with $w > 0$ the threshold is $2k + w(\ell_s - \ell_{s^*})\log m$ and the limit is still positive). Phases 2 and 4 found AIC the worst of the three penalties.
   - The structure term is bounded by $wL\log m$, so it does not affect consistency. Its role is in finite samples (Theorem 2).
3. **Any generator works.** (ii) holds for every generator whose candidates contain a minimal true tree with probability tending to one. This is the formal version of the Phase 4 finding that the instrument is needed when formulas are scored, not when they are generated.
   - The plain squared-error PySR front qualifies whenever it covers. It covered in 62% of runs, and in all runs of the strong-endogeneity $n$-scaling cells.
   - Selecting by squared error converges to the conditional-mean formula, however large $n$ is.
4. **The cross-fitted criterion has no $\kappa_n$.** Over-parameterized true trees therefore tie with minimal ones in the limit. The criterion is consistent for $f$ but not for the minimal tree, and the Monte Carlo's recovery metric ($p \le p_0$) counts those ties as failures (28% recovery in Phase 4).
5. **The pilot weight.** The pilot-weight statistic of §0 is the common-scale statistic of the GMM criterion of Lemma 2(a) with $\hat W = \hat\Omega^{-1}$ (the pseudo-inverse when $\hat\Omega$ is singular) and $\hat\sigma^2 = 1$. In the setting of that lemma and under (A2$_K$), which is (C1) for this criterion, the theorem and Corollary 1.1 below cover it as soon as $\hat\Omega \to_p \Omega_*$ for some positive definite $\Omega_*$, with the $\hat\theta_s$ of the theorem, of (A5)(a) and of the corollary read as the minimizer $\tilde\theta_s$ of the pilot-weighted criterion.
   - *A sufficient condition* is that the pilot settles on some limit: $n^{-1}\sum_i\lVert b(Z_i)\rVert^2(\tilde f(X_i) - \tilde f_*(X_i))^2 \to_p 0$ for a function $\tilde f_*$ with $E[\lVert b\rVert^2(y - \tilde f_*(X))^2] < \infty$ and $\Omega_* = E[bb'(y - \tilde f_*(X))^2]$ positive definite. Then $\hat\Omega$ differs from its version with $\tilde f_*$ by at most

     $$\frac1n\sum_i\lVert b_i\rVert^2\Delta_i^2 + 2\Bigl(\frac1n\sum_i\lVert b_i\rVert^2(y_i - \tilde f_*(X_i))^2\Bigr)^{1/2}\Bigl(\frac1n\sum_i\lVert b_i\rVert^2\Delta_i^2\Bigr)^{1/2}$$

     in norm, with $\Delta_i = \tilde f(X_i) - \tilde f_*(X_i)$, and the law of large numbers does the rest.
   - *The pilot need not be consistent for $f_0$,* and a sieve of bounded dimension is not unless $f_0$ lies in its span (the log law does for splines in $\log x$, the power law does not). Then $\Omega_* = \Omega + E[bb'(f_0 - \tilde f_*)^2] + 2E[bb'u(f_0 - \tilde f_*)]$, not the efficient weight; it is positive definite when $E[bb']$ is nonsingular and $\mathrm{Var}(u \mid X, Z)$ is bounded away from zero. If the pilot is consistent, $\Omega_* = \Omega$ and at a true tree that satisfies (A5) with a single zero the statistic has the $\chi^2_{K - p_s}$ limit of Hansen's test; otherwise the limit is a weighted sum of $K - p_s$ independent $\chi^2_1$ variables. Neither property is used by the theorem.
   - *Convergence is more than the proof uses.* It is enough that $\lambda_{\max}(\hat\Omega)$ and $1/\lambda_{\min}(\hat\Omega)$ are bounded in probability: at a true tree $J_n(s^*) \le \lVert\sqrt n\,\hat g(f_0)\rVert^2/\lambda_{\min}(\hat\Omega) = O_p(1)$, at a wrong tree $J_n(s) \ge n\min_\theta\lVert\hat g(s,\theta)\rVert^2/\lambda_{\max}(\hat\Omega)$ grows linearly, and the rest is the proof of Proposition 1.2 with $\hat\Omega$ in place of $\hat\Omega_s$. Two consequences: the minimum may be replaced by any $\tilde\theta_s$ whose weighted criterion is no larger than at the 2SLS first-step minimizer, which is what the code returns (the bound on the true tree then carries the condition number of the 2SLS weight as a factor, bounded in probability; found by the Lean check, §9 eighth pass); and for a sieve dimension chosen by any rule from a finite grid (4–10 terms in the code) the bounds hold as soon as the pilot of each fixed dimension settles on a limit with positive definite $\Omega_*$, whether or not the chosen dimension converges.
   - *Not verified.* The fixed-dimension condition for the splines of the code, whose knots are sample quantiles; nothing here covers a sieve dimension growing with $n$. The deterministic steps of the previous point are machine-checked in Lean (`lean/SymbolicIV/PilotWeight.lean`, unit U16); the probabilistic ones are not (§9, eighth pass).

### Corollary 1.1: the rate when the law is in the class

**Assumption (A5)**, for a tree $s \in \mathcal S_0^{\min}$ and the GMM criterion of Lemma 2(a) (whose setting, in particular $E[\lVert b\rVert^2(y^2 + F(X)^2)] < \infty$, is in force) with (A2$_K$):
- (a) $\Theta_s^0$ is a finite set of interior points of $\Theta_s$. It is a singleton for most trees; a sign-symmetric tree such as $(ax)^2$ has two zeros, $\pm a_0$. Write $\theta_{0s}$ for the element of $\Theta_s^0$ nearest to $\hat\theta_s$ (the unique element when there is one).
- (b) $f_s(x;\cdot)$ is continuously differentiable on a neighbourhood $\mathcal N$ of each point of $\Theta_s^0$, with $E[\lVert b(Z)\rVert^2 \sup_{\mathcal N}\lVert\partial_\theta f_s\rVert^2] < \infty$.
- (c) $G_s := E[b(Z)\,\partial_\theta f_s(X;\theta)']$ has full column rank $p_0$ at every $\theta \in \Theta_s^0$.
- (d) $\Omega := E[b(Z)b(Z)'u^2]$ is positive definite.

**Corollary 1.1.** Under the assumptions of Theorem 1(ii), with the GMM criterion of Lemma 2(a), (A2$_K$), and (A5) for every $s \in \mathcal S_0^{\min}$: $\lVert\hat\theta_{\hat s} - \theta_{0\hat s}\rVert = O_p(n^{-1/2})$ on the event $\{\hat s \in \mathcal S_0^{\min}\}$, whose probability tends to one by Theorem 1(ii) (off it, $\theta_{0\hat s}$ is undefined). If moreover $\lVert f_s(\cdot;\theta) - f_s(\cdot;\theta')\rVert \le \Lambda\lVert\theta - \theta'\rVert$ for $\theta, \theta'$ near $\Theta_s^0$ and every $s \in \mathcal S_0^{\min}$, then $\lVert\hat f - f_0\rVert = O_p(n^{-1/2})$.

*Proof.* For a fixed $s \in \mathcal S_0^{\min}$, $\hat\theta_s$, the refit of §0 under the single weight $\hat W$ of Lemma 2(a), is a GMM estimator of a correctly specified moment model whose population moment vanishes exactly on the finite set $\Theta_s^0$, by (A2$_K$) and (A5)(a). Consistency to that set, $\mathrm{dist}(\hat\theta_s, \Theta_s^0) \to_p 0$, follows from the uniform law of Lemma 2(a) and compactness as in Newey & McFadden (1994, Theorem 2.1); with probability tending to one $\hat\theta_s$ then lies in a neighbourhood of a single zero $\theta_{0s}$, on which the moment model is identified, and the local argument of their Theorem 3.4, with the regularity (A5)(b)–(d), gives $\sqrt n(\hat\theta_s - \theta_{0s}) = O_p(1)$. Then, for any $M$,

$$P\bigl(\sqrt n\lVert\hat\theta_{\hat s} - \theta_{0\hat s}\rVert > M\bigr) \le \sum_{s \in \mathcal S_0^{\min}} P\bigl(\sqrt n\lVert\hat\theta_s - \theta_{0s}\rVert > M\bigr) + P(\hat s \notin \mathcal S_0^{\min}),$$

which is small for $M$ and then $n$ large. The function bound follows from the Lipschitz property. $\blacksquare$

The rate in the misspecified, growing-size case is a different matter (Proposition 3.3).

### Proposition 1.2: the two-step statistic

**Proposition 1.2.** Take the setting of Lemma 2(a) with (A2$_K$), and assume (A0), (A1), (A3), that $\Omega := E[b(Z)b(Z)'u^2]$ is positive definite, and $\kappa_n$, $w$ as in Theorem 1. For each tree $s$ let $\hat\theta_s$ be the first-step refit (a minimizer of $Q_n$ over $\Theta_s$; for a true tree it is enough that $Q_n(f_s(\cdot;\hat\theta_s)) \le Q_n(f_0) + O_p(n^{-1})$), $\hat\Omega_s$ the two-step weight of §0, and $q_s(\theta) := \hat g(s,\theta)'\hat\Omega_s^{-1}\hat g(s,\theta)$, with $q_s := +\infty$ when $\hat\Omega_s$ is singular. Let $\tilde\theta_s \in \Theta_s$ be any second step with $q_s(\tilde\theta_s) \le q_s(\hat\theta_s)$: a minimizer of $q_s$, or the end point of a descent started at $\hat\theta_s$. Select with $J_n(s) := n\,q_s(\tilde\theta_s)$ and set $\hat f := f_{\hat s}(\cdot;\tilde\theta_{\hat s})$. The candidate set may depend on the data in any way. Then:

(i) and (ii) of Theorem 1 hold as stated.

(iii) If (A5) holds for every $s \in \mathcal S_0^{\min}$, then $\lVert\tilde\theta_{\hat s} - \theta_{0\hat s}\rVert = O_p(n^{-1/2})$ on the event $\{\hat s \in \mathcal S_0^{\min}\}$, with $\theta_{0s}$ the element of $\Theta_s^0$ nearest to $\tilde\theta_s$.

*Proof.*

**Setup.** Write $g(s,\theta) := E[b(Z)(f_0 - f_s(\cdot;\theta))(X)]$, $D_n := \max_{s}\sup_{\theta}\lVert\hat g(s,\theta) - g(s,\theta)\rVert$ and $B_n := 2n^{-1}\sum_i\lVert b(Z_i)\rVert^2(y_i^2 + F(X_i)^2)$.
1. The uniform law in the proof of Lemma 2(a), with $E[bu] = 0$, gives $D_n \to_p 0$; and $B_n \to_p B := 2E[\lVert b\rVert^2(y^2 + F(X)^2)] < \infty$.
2. For every $s$ and $\theta$, the largest eigenvalue of $n^{-1}\sum_i b(Z_i)b(Z_i)'(y_i - f_s(X_i;\theta))^2$ is at most its trace, which is at most $B_n$ because $(y - f_s)^2 \le 2y^2 + 2F^2$. In particular $\lambda_{\max}(\hat\Omega_s) \le B_n$.
3. $g(s,\cdot)$ is continuous on $\Theta_s$. By (A2$_K$) it vanishes exactly on $\Theta_s^0$ when $s$ is true, and $\delta_s^g := \min_\theta\lVert g(s,\theta)\rVert^2 > 0$ when $s$ is wrong.

**True trees.** Let $s \in \mathcal S_0$ and $\theta_0 \in \Theta_s^0$.
1. $\hat\theta_s$ minimizes $Q_n$ over $\Theta_s$ and $f_s(\cdot;\theta_0) = f_0$, so $\hat g(s,\hat\theta_s)'\hat W\hat g(s,\hat\theta_s) \le Q_n(f_0)$ (or $Q_n(f_0) + O_p(n^{-1})$ for an approximate first step) and

   $$n\lVert\hat g(s,\hat\theta_s)\rVert^2 \le \frac{nQ_n(f_0) + O_p(1)}{\lambda_{\min}(\hat W)} = O_p(1), \tag{3.2}$$

   by (C3) and $\hat W \to_p W$ positive definite.
2. Hence $\lVert g(s,\hat\theta_s)\rVert \le \lVert\hat g(s,\hat\theta_s)\rVert + D_n \to_p 0$, and so $\mathrm{dist}(\hat\theta_s, \Theta_s^0) \to_p 0$: for $\varepsilon > 0$, $\lVert g(s,\cdot)\rVert$ is continuous and positive on the compact set $\{\theta : \mathrm{dist}(\theta, \Theta_s^0) \ge \varepsilon\}$, hence bounded below there. No identification of the constants is used.
3. $\Omega_s(\theta) := E[b(Z)b(Z)'(y - f_s(X;\theta))^2]$ is continuous on $\Theta_s$ (dominated convergence, envelope $2\lVert b\rVert^2(y^2 + F^2)$) and equals $\Omega$ on $\Theta_s^0$, where the residual is $u$. The uniform law of large numbers (Newey & McFadden 1994, Lemma 2.4) with the same envelope gives $\sup_\theta\lVert n^{-1}\sum_i b_ib_i'(y_i - f_s(X_i;\theta))^2 - \Omega_s(\theta)\rVert \to_p 0$. With step 2, $\hat\Omega_s \to_p \Omega$, so $\lambda_{\min}(\hat\Omega_s) \to_p \lambda_{\min}(\Omega) > 0$.
4. By (3.2),

   $$J_n(s) = n\,q_s(\tilde\theta_s) \le n\,q_s(\hat\theta_s) \le \frac{n\lVert\hat g(s,\hat\theta_s)\rVert^2}{\lambda_{\min}(\hat\Omega_s)} = O_p(1). \tag{3.3}$$

5. Also $\lVert\hat g(s,\tilde\theta_s)\rVert^2 \le \lambda_{\max}(\hat\Omega_s)\,q_s(\tilde\theta_s) \le B_nJ_n(s)/n$, so

   $$n\lVert\hat g(s,\tilde\theta_s)\rVert^2 = O_p(1) \qquad (s \in \mathcal S_0). \tag{3.4}$$

**Wrong trees.** If $\hat\Omega_s$ is singular, $J_n(s) = +\infty$. Otherwise

$$J_n(s) \ge \frac{n\lVert\hat g(s,\tilde\theta_s)\rVert^2}{\lambda_{\max}(\hat\Omega_s)} \ge \frac{n\bigl(\sqrt{\delta_s^g} - D_n\bigr)_+^2}{B_n},$$

which is at least $n\delta_s^g/(4(B + 1))$ with probability tending to one.

**(ii).** On the coverage event pick $s^* \in \hat{\mathcal S} \cap \mathcal S_0^{\min}$. By (3.3), $\mathrm{crit}_n(s^*) = O_p(1) + O(\kappa_n) = o_p(n)$, so each wrong tree has a larger criterion with probability tending to one. For $s \in \mathcal S_0$ with $p_s > p_0$, since $J_n(s) \ge 0$, $\mathrm{crit}_n(s) - \mathrm{crit}_n(s^*) \ge \kappa_n - wL\log m - J_n(s^*) \to_p \infty$. There are finitely many trees.

**(i).** With $s^* \in \hat{\mathcal S} \cap \mathcal S_0$, the comparison with wrong trees gives $P(\hat s \in \mathcal S_0) \to 1$. For each $s \in \mathcal S_0$, (3.4) gives $\lVert g(s,\tilde\theta_s)\rVert \le \lVert\hat g(s,\tilde\theta_s)\rVert + D_n \to_p 0$. For $\varepsilon > 0$, $\inf\{\lVert E[b(Z)(f_0 - f)(X)]\rVert : f \in \mathcal F_L,\ \lVert f - f_0\rVert \ge \varepsilon\} > 0$ by (A2$_K$), continuity and compactness, as in Lemma 1(c). So $\lVert f_s(\cdot;\tilde\theta_s) - f_0\rVert \to_p 0$ for each of the finitely many true trees.

**(iii).** Fix $s \in \mathcal S_0^{\min}$.
1. As in step 2 above, (3.4) gives $\mathrm{dist}(\tilde\theta_s, \Theta_s^0) \to_p 0$. $\Theta_s^0$ is finite and interior, so with probability tending to one $\tilde\theta_s$ lies in a closed ball around its nearest zero $\theta_{0s}$ contained in the neighbourhood $\mathcal N$ of (A5)(b).
2. On that event the mean value theorem, applied to each coordinate of $\hat g(s,\cdot)$ on the segment from $\theta_{0s}$ to $\tilde\theta_s$, gives $\hat g(s,\tilde\theta_s) - \hat g(s,\theta_{0s}) = -\hat G_n(\tilde\theta_s - \theta_{0s})$, where row $k$ of $\hat G_n$ is $n^{-1}\sum_i b_k(Z_i)\,\partial_\theta f_s(X_i;\bar\theta_k)'$ with $\bar\theta_k$ on the segment.
3. By the uniform law on the ball (envelope $\lVert b\rVert\sup_{\mathcal N}\lVert\partial_\theta f_s\rVert$, integrable by (A5)(b)) and the continuity of $\theta \mapsto E[b\,\partial_\theta f_s(X;\theta)']$, $\hat G_n - G_s(\theta_{0s}) \to_p 0$. By (A5)(c) there is $c > 0$ with $\lVert G_s(\theta)v\rVert \ge c\lVert v\rVert$ at each of the finitely many zeros.
4. Hence $(c - \lVert\hat G_n - G_s(\theta_{0s})\rVert)\,\lVert\tilde\theta_s - \theta_{0s}\rVert \le \lVert\hat g(s,\tilde\theta_s)\rVert + \lVert\hat g(s,\theta_{0s})\rVert = O_p(n^{-1/2})$, by (3.4) and because $\hat g(s,\theta_0) = n^{-1}\sum_i b(Z_i)u_i$ at every zero. The passage to the selected tree is as in Corollary 1.1. $\blacksquare$

**Remarks.**
1. **What it covers, and what it does not.** This is the consistency result for the two-step statistic, which the experiments of Phases 2–3 select with (those of Phases 4–8 select with the pilot-weight statistic, Remark 5 to Theorem 1), in the same idealization as Theorem 1: a fixed number $K$ of GMM instruments and a first step that reaches the minimum, which the seeded multistart is assumed to deliver. Not covered, as elsewhere in this file: $K$ growing with $n$ (the code uses $K \approx n^{1/3}$), and kernel instruments whose landmarks come from the selection sample.
2. **Code against statement.**
   - *Second step.* A bounded trust-region least-squares fit started at the first-step estimate (clipped by $10^{-8}$ into the cube) on the moments weighted by $\hat\Omega_s^{-1/2}$. The optimizer accepts only steps that lower the criterion, which gives $q_s(\tilde\theta_s) \le q_s(\hat\theta_s)$; the code does not check this separately. When the second step breaks down the code keeps $\hat\theta_s$.
   - *Singular weight.* The code uses a pseudo-inverse that drops eigenvalues below $10^{-10}$ times the largest, which makes its $J$ smaller than the proposition's and finite where the proposition says $+\infty$. The two agree whenever $\hat\Omega_s$ is nonsingular. If $E[b(Z)b(Z)'(y - f_s(X;\theta))^2]$ is positive definite for every tree and every $\theta \in \Theta_s$ (true when the conditional variance of $u$ given $(X, Z)$ is bounded away from zero), the uniform law of step 3 makes every $\hat\Omega_s$ nonsingular with probability tending to one, and the convention is never used.
   - *Failures.* A candidate whose refit breaks down gets $J = +\infty$ and is dropped, true tree or not; the proposition assumes the refit of a true tree succeeds.
   - *Which calls compute it.* `fit_gmm` without a `weight` argument, and `select_mmsc(..., weight=None, structure=0.0)`, the rule that `experiments/phase2.py` and `phase3.py` pin. With the defaults of `symiv.selection` (`WEIGHT = "robust"`, `STRUCTURE = 0.5`) the statistic is the pilot-weight one: the weight is computed once per sample by `symiv.gmm.pilot_weight`, the second step is started at the first-step estimate and at the generator's constants and the lower value is kept, and the same pseudo-inverse and failure conventions apply.
   - *Structure term.* `symiv.selection.mmsc` computes $J - (K - p)\kappa_n$, and `symiv.selection.score` adds the term $w\,\ell_s\log m$; ties go to fewer constants, then fewer nodes.
3. **A weight per candidate matters in finite samples.** The matrix $\hat\Omega_s$ of a wrong tree is computed from residuals $u + (f_0 - f_s)$ that contain its misfit, so it does not converge to $\Omega$ and the statistic does not grow at the rate $n\delta_s^Q/\sigma_*^2$ of the common-scale version. When the misfit raises $\hat\Omega_s$, which it does unless the cross term $E[bb'u(f_0 - f_s)]$ offsets the squared misfit, the weight $\hat\Omega_s^{-1}$ is smaller and $J_n(s)$ grows more slowly: a formula that fits badly is scored leniently. Consistency is unaffected, but the cost in finite samples is measurable, and it is the reason the pilot-weight statistic of §0 takes its weight from a pilot fit that no candidate influences: §7.1 scores the same candidates both ways, and the pilot weight recovers more where separation is weak. The winsorized weight of the diagnostic (§3.2) guards against the same feature in the $S$ statistic.
4. **Not machine-checked.** The proposition was added on 2026-12-03, after the Lean formalization (§9, sixth pass). One fresh-context instance refereed the proof and the match with the code; it found no error in the proof, and its points on coverage and wording are in remarks 1–3.

### Theorem 1 (iii): inference after selection

**Procedure.**
1. Split the sample into $A$ (size $n_A$) and $B$ (size $n_B = n - n_A$), with $n_A/n \to a \in (0,1)$, by a rule that does not depend on the data (fixed index sets, or external randomization).
2. Compute $\hat s$ on $A$ only: the candidate generator, the scale $\hat\sigma^2$, the pilot weight $\hat\Omega$ or the weights $\hat\Omega_s$, and the refits that the selection uses all run on $A$ alone, so that $\hat s$ is a function of $A$ (and, for a randomized search, of randomization independent of the data $(A, B)$).
3. On $B$, estimate the constants of $\hat s$ by two-step efficient GMM with fixed $K$; call the result $\tilde\theta$.

**Assumptions.** The conditions of (ii) hold on $A$, together with (A2$_K$); the setting of Lemma 2(a) holds, and every $s \in \mathcal S_0^{\min}$ satisfies (A5) with $\Theta_s^0$ a singleton $\{\theta_{0s}\}$. (For a sign-symmetric tree such as $(ax)^2$ with $a_0 > 0$, restrict $\Theta_s$ to $a \ge 0$: the zero is then unique and interior. With several zeros the global GMM estimator chooses among the local minimizers by their $J$ statistics, a data-dependent choice under which the studentized statistic is a mixture whose limit need not be normal.)

**Result.** With $\hat V$ the usual estimator of $V_{\hat s} = (G_{\hat s}'\Omega^{-1}G_{\hat s})^{-1}$,

$$\hat V^{-1/2}\sqrt{n_B}\,(\tilde\theta - \theta_{0\hat s}) \to_d N(0, I_{p_0}), \qquad J_B \to_d \chi^2_{K - p_0}\ \ (K > p_0).$$

**With (A5)(c) dropped** and the other assumptions kept ($\hat s \in \mathcal S_0^{\min}$ with probability tending to one by (ii), $\theta_{0\hat s}$ is the zero of (A5)(a), and (A5)(d) makes $\Omega$ invertible): at $\theta = \theta_{0\hat s}$ the Anderson–Rubin statistic $\mathrm{AR}_B(\theta) = n_B\,\hat g_B(\theta)'\hat\Omega_B(\theta)^{-1}\hat g_B(\theta)$, with the continuously-updated weight $\hat\Omega_B(\theta)$ of §3.2 computed on $B$, converges to $\chi^2_K$, so $\{\theta : \mathrm{AR}_B(\theta) \le \chi^2_{K,1-\alpha}\}$ covers $\theta_{0\hat s}$ with probability tending to $1 - \alpha$ ([Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151)). This is pointwise in the data-generating process: the constants may be weakly identified in the sense that $G_{\hat s}$ is rank deficient, but nothing is claimed along drifting weak-instrument sequences, where selection itself fails (Theorem 2). Proposition 5 is the statement that holds without any rank condition.

*Proof.*
1. **Fixed tree.** Fix $s \in \mathcal S_0^{\min}$. On $B$, $\tilde\theta(s)$ is the efficient GMM estimator of a fixed, correctly specified moment model. (A2$_K$) and (A5)(a) with the single zero give identification on $\Theta_s$, so consistency follows as in the proof of Corollary 1.1. Normality and the $J$ limit are then [Hansen (1982)](https://doi.org/10.2307/1912775) and Newey & McFadden (1994, Theorems 2.6 and 3.4); the consistency of $\hat\Omega$ and $\hat V$ uses $E[\lVert b\rVert^2\sup_\theta(y - f_s(X;\theta))^2] < \infty$, which Lemma 2(a)'s setting provides.
2. **Selected tree.** $\hat s$ is a function of $A$ (and of randomization independent of $(A, B)$), and $A$ is independent of $B$ because the split does not depend on the data, so $\hat s$ is independent of $B$. So for any bounded continuous $\phi$ on $\mathbb R^{p_0}$, with $S_B(s)$ the studentized statistic for tree $s$ (and any fixed value for $s \notin \mathcal S_0^{\min}$),

   $$\bigl\lvert E\phi(S_B(\hat s)) - E\phi(N)\bigr\rvert \le \sum_{s \in \mathcal S_0^{\min}} P(\hat s = s)\,\bigl\lvert E\phi(S_B(s)) - E\phi(N)\bigr\rvert + 2\lVert\phi\rVert_\infty P(\hat s \notin \mathcal S_0^{\min}) \to 0,$$

   the last term using $\lvert\phi\rvert \le \lVert\phi\rVert_\infty$ and $\lvert E\phi(N)\rvert \le \lVert\phi\rVert_\infty$.

3. **Other statistics.** The same argument covers $J_B$ and $\mathrm{AR}_B$. The AR limit uses only the CLT for $\sqrt{n_B}\,\bar u_B$ and $\hat\Omega_B \to_p \Omega$. $\blacksquare$

**Remarks.**
- **Pointwise only.** The result is pointwise in the data-generating process, not uniform ([Leeb & Pötscher 2005](https://doi.org/10.1017/S0266466605050036)).
- **Report tree-invariant targets.** Different minimal trees parametrize $f_0$ differently. Report quantities that do not depend on the tree, such as $f_0(x)$ or elasticities at given points, using the delta method.
- **Two kinds of weak identification.** Selection needs the *formula* to be strongly identified ($\delta_s$ large relative to $\kappa_n/n$, so that $n\delta_s/\sigma^2$ exceeds the penalty gap in condition (I) of Proposition 2.1). Inference about constants can tolerate weakly identified *constants* through AR sets. Under weak instruments (design D5) it is the first that fails (Theorem 2).
- **Simulation.** §7.1 checks the coverage of these intervals on fresh samples against same-sample inference after selection, and the AR coverage under the weak instrument.

### 3.2 Proposition 5: a confidence set for the formula, and the identification diagnostic

Selection and the intervals of (iii) assume that the formula is identified. Under a weak instrument (design D5) the selection returns a wrong formula with a good fit, and nothing in the output says so. The Anderson–Rubin statistic is valid without any rank condition, so it can be turned into a diagnostic. This is implemented in `symiv.identification`.

**Setting.** GMM instruments $b(Z) \in \mathbb R^K$ with $K$ fixed, $E[\lVert b\rVert^2u^2] < \infty$, and $\Omega := E[bb'u^2]$ positive definite. For a tree $s$ and $\theta \in \Theta_s$,

$$\mathrm{AR}_s(\theta) := n\,\hat g(s,\theta)'\hat\Omega_s(\theta)^{-1}\hat g(s,\theta), \qquad \hat\Omega_s(\theta) := \frac1n\sum_i b(Z_i)b(Z_i)'\bigl(y_i - f_s(X_i;\theta)\bigr)^2,$$

the weight being evaluated at the same $\theta$ (the continuously-updated objective), with $\mathrm{AR}_s(\theta) := +\infty$ where $\hat\Omega_s(\theta)$ is singular. The **S statistic** of a tree is $S_s := \inf_{\theta \in \Theta_s}\mathrm{AR}_s(\theta)$ (an infimum: with the $+\infty$ convention the minimum need not be attained) ([Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151)), and the **formula confidence set** of a candidate set $\hat{\mathcal S}$ is

$$\mathcal C_\alpha := \{s \in \hat{\mathcal S} : S_s \le \chi^2_{K,1-\alpha}\}.$$

Two implementation details guard against a weakness of the robust weight, which discounts exactly the observations a formula misfits most. Proposition 5 is stated for the plain statistic on $\Theta_s$; what each guard costs is stated after the proof.
- **The sample envelope.** The implementation restricts $\Theta_s$ to $\{\theta : \max_i\lvert f_s(X_i;\theta)\rvert \le 3\max_i\lvert y_i\rvert\}$, a sample version of (A3)'s envelope. Without it, $\mathrm{AR}_s(\theta)$ can be small at absurd constants: when a few observations dominate the residuals, $\hat\Omega_s(\theta)$ is dominated by them and the statistic collapses to roughly the number of those observations. The envelope is data-dependent, so for the true tree to stay feasible it needs
  **(E)** $P\bigl(\max_i\lvert f_0(X_i)\rvert \le 3\max_i\lvert y_i\rvert\bigr) \to 1$,
  which (A1) alone does not imply: an error that systematically offsets the law where it is largest (for instance $u = -0.9\,(X - E[X \mid Z])$, which satisfies (A1)) can violate it. (E) holds when the error at the observation with the largest $\lvert f_0\rvert$ is at most two thirds of that value with probability tending to one, and for a bounded $f_0$ whenever $P(\lvert y\rvert > \lVert f_0\rVert_\infty/3) > 0$, since some observation then exceeds the threshold with probability tending to one. It holds in every Monte Carlo design here.
- **The winsorized weight.** Inside $\hat\Omega_s(\theta)$ only, the residuals are winsorized at $c_n$ robust standard deviations of the formula's own residuals at its two-step fit (never below the 99.5% quantile of their absolute values), with $c_n := \max(5, \sqrt{2\ln n})$; the moments $\hat g$ keep the full residuals. A formula that misfits 2% of the sample by five or more standard deviations would otherwise inflate its own weight by a factor near two and halve the power of the test against it (observed in the Phase 6 labour environment). At the true form the residuals are the errors, so the cap sits at five robust standard deviations of the errors, or at the 99.5% quantile of their absolute values if that is larger, at every sample size used here ($\sqrt{2\ln n} < 5$ for $n < 268{,}000$); the slow growth makes the capped statistic asymptotically exact, and its finite-sample size is stated in the remark after the proof.

**Proposition 5.**

(a) **Coverage, without identification.** Under (A1) and the setting above, for every true tree $s_0 \in \mathcal S_0$ and $\theta_0 \in \Theta_{s_0}^0$, $\mathrm{AR}_{s_0}(\theta_0) \to_d \chi^2_K$. Hence, for any candidate set $\hat{\mathcal S}$, data-dependent or not,

$$\limsup_n P\bigl(s_0 \in \hat{\mathcal S},\ s_0 \notin \mathcal C_\alpha\bigr) \le \alpha.$$

Neither (A2), nor (A2$_K$), nor a rank condition is used: the statement holds however weak the instrument is.

(b) **Detection of statistical failures.** Let $E$ be the event that the selected tree $\hat s$ is wrong while $s_0 \in \hat{\mathcal S}$. Then

$$\limsup_n P\bigl(E \cap \{s_0 \notin \mathcal C_\alpha\}\bigr) \le \alpha:$$

among all samples, those in which a wrong formula is selected, the true form is a candidate, and the confidence set nevertheless fails to contain it are at most a fraction $\alpha$ in the limit. This is a joint, not a conditional, statement: given $E$, the miscoverage is at most $(\alpha + o(1))/P(E)$, informative when $E$ is not rare, and (a) gives nothing sharper because $E$ and $\{\mathrm{AR}_{s_0}(\theta_0) > \chi^2_{K,1-\alpha}\}$ are driven by the same sample. (In the 630 Phase 4 breadth runs $E$ occurred 101 times, and $\mathcal C_\alpha$ contained $s_0$ in 98 of them; §7.1.) When $s_0 \in \mathcal C_\alpha$ it is a tree of a form different from $\hat s$'s, and the diagnostic reports it as "a formula the data also allow" when its S-minimizing fit differs from $\hat f$ by more than $\tau$ standard deviations of $\hat f$, in a trimmed root mean square that discards the 5% largest differences (a pole, or a tail that the moments do not see); the scale is the sample standard deviation of $\hat f$, floored at a tenth of that of $y$, so that a flat selected formula (whose own spread is rounding noise) still measures its alternatives against a meaningful scale. Asymptotically, if the S-minimizing fit of $s_0$ converges to $f_0$ (the strongly identified case; it needs (A2$_K$) together with the uniform law of Lemma 2(a)) and the trimmed scale converges, $s_0$ is reported whenever the limit of $\hat f$ is more than $\tau$ from $f_0$ in that metric. Near-duplicates within $\tau$ are not reported, by design: the function is then identified even though the tree is not minimal.

(c) **Link to identification.** Assume (A3), (A2$_K$), $\sup_z\lVert b(z)\rVert \le \zeta_K$, and (C2) for the identity-weight criterion (the sample envelope is not needed here). Then the set of functions the data do not reject,

$$\mathcal G_\alpha := \{f_s(\cdot;\theta) : s \in \mathcal S_L,\ \theta \in \Theta_s,\ \mathrm{AR}_s(\theta) \le \chi^2_{K,1-\alpha}\},$$

satisfies $\sup_{f \in \mathcal G_\alpha}\lVert f - f_0\rVert \to_p 0$. Without (A2$_K$), nothing forces it to shrink; the width of $\mathcal G_\alpha$ is what the diagnostic measures.

*Proof.*
- (a) At $(s_0, \theta_0)$ the residuals are $u_i$, so $\hat g(s_0,\theta_0) = \bar u := n^{-1}\sum_i b_iu_i$ and $\hat\Omega_{s_0}(\theta_0) = n^{-1}\sum_i b_ib_i'u_i^2 \to_p \Omega$ by the law of large numbers. By (A1), $E[bu] = 0$, and $\sqrt n\,\bar u \to_d N(0, \Omega)$ by the central limit theorem; Slutsky's lemma gives the $\chi^2_K$ limit. Since $\theta_0 \in \Theta_{s_0}$, $S_{s_0} \le \mathrm{AR}_{s_0}(\theta_0)$, so $\{s_0 \in \hat{\mathcal S},\ s_0 \notin \mathcal C_\alpha\} \subseteq \{\mathrm{AR}_{s_0}(\theta_0) > \chi^2_{K,1-\alpha}\}$, whatever the (random) candidate set.
- (b) The event is contained in $\{s_0 \in \hat{\mathcal S},\ s_0 \notin \mathcal C_\alpha\}$, so (a) applies; the rest is the definition of the report.
- (c) For $f = f_s(\cdot;\theta) \in \mathcal G_\alpha$, $\lVert\hat\Omega_s(\theta)\rVert \le \zeta_K^2\,n^{-1}\sum_i(y_i - f(X_i))^2 \le 2\zeta_K^2\,n^{-1}\sum_i\bigl(y_i^2 + F(X_i)^2\bigr) =: B_n$, and $B_n = O_p(1)$ by (A3) and $E[y^2] < \infty$. Then $\lVert\hat g(s,\theta)\rVert^2 \le \chi^2_{K,1-\alpha}\,B_n/n$, so $Q(f) \le \lVert\hat g\rVert^2 + R_n \to_p 0$ uniformly over $\mathcal G_\alpha$, with $R_n$ the uniform deviation of (C2). The argument of Lemma 1(c) applied to $Q$, which is continuous and by (A2$_K$) vanishes on $\mathcal F_L$ only at $f_0$ (since, with $h := f - f_0$, $Q(f) = \lVert E[b\,Th]\rVert^2$ and $E[b\,Th] = 0$ if and only if $\Pi_KTh = 0$), gives $\inf\{Q(f) : f \in \mathcal F_L,\ \lVert f - f_0\rVert \ge \varepsilon\} > 0$ for every $\varepsilon > 0$, hence $\lVert f - f_0\rVert \to_p 0$ uniformly over $\mathcal G_\alpha$. $\blacksquare$

**What the two guards cost.**
- *The envelope.* On the event in (E), $\theta_0$ is feasible, so (a) and (b) hold for the enveloped statistic with the same bound; (c) holds for the enveloped set a fortiori, since it is smaller.
- *The winsorized weight.* Let $\tilde\Omega_{s_0}(\theta_0) := n^{-1}\sum_i b_ib_i'\min(u_i^2, c^2)$ for a cap $c$ and write $\Omega_c := E[bb'\min(u^2, c^2)] \preceq \Omega$, positive definite because $\Omega$ is and $\min(u^2, c^2) > 0$ wherever $u \neq 0$. For a fixed cap, $\tilde\Omega \to_p \Omega_c$, so the capped statistic converges in distribution to $\xi'\Omega^{1/2}\Omega_c^{-1}\Omega^{1/2}\xi$ with $\xi \sim N(0, I_K)$, which stochastically dominates $\chi^2_K$: the capped set under-covers, with asymptotic size at most $P\bigl(\chi^2_K > \lambda_{\min}(\Omega_c\Omega^{-1})\,\chi^2_{K,1-\alpha}\bigr)$. The loss is governed by the excess $\Omega - \Omega_c = E[bb'(u^2 - c^2)_+]$ beyond the cap (at most the share of $E[bb'u^2]$ beyond it), not by that of $E[u^2]$: a global cap bites hardest where the instruments make the error variance large. For errors independent of $Z$, where $\Omega_c\Omega^{-1}$ is the scalar $E[\min(u^2, c^2)]/E[u^2]$: for Gaussian errors and a cap at five standard deviations the share is below $10^{-4}$ and the size is $\alpha$ to three decimals; for $t_3$ errors the cap sits at the 99.5% quantile of $\lvert u\rvert$ (7.5, or 4.3 standard deviations), winsorizing removes about 19% of $E[u^2]$, the statistic is inflated by a factor near $1.24$, and a nominal 5% test rejects the truth about 9–16% of the time for $K$ between 2 and 13. With the implementation's $c_n \to \infty$, $\tilde\Omega - \hat\Omega \to_p 0$ whenever $E[\lVert b\rVert^2u^2] < \infty$ (the omitted mass is at most $E[\lVert b\rVert^2u^2\mathbf 1\{\lvert u\rvert > c_n s\}] \to 0$, with $s > 0$ any number below the limit of the robust scale), so (a)–(b) hold exactly in the limit; at the sample sizes here the cap is five robust standard deviations or the 99.5% quantile of $\lvert u\rvert$, whichever is larger, and the finite-sample size is the one just stated. The cap is computed from the formula's own two-step fit, so this also presumes that fit converges at the true tree, which (A2$_K$) with (A5)(a) gives (Corollary 1.1); under weak identification, where it can fail, the cap is a robust scale of the fitted residuals and may stay random; since $\tilde\Omega$ is nondecreasing in the cap, the size bound above still holds with $\Omega_c$ at any $c$ that the cap exceeds with probability tending to one. The centred weight $\hat\Omega - \hat g\hat g'$ ([Hall 2000](https://doi.org/10.1111/1468-0262.00171)) does not address the problem the cap addresses: with $q := \hat g'\hat\Omega^{-1}\hat g$ it changes the statistic to $nq/(1 - q)$, a negligible change when $\mathrm{AR} \ll n$, whereas the inflation comes from a few large residuals inside $\hat\Omega$ itself.

**The report.** `identification_report` returns a verdict and its reasons:
- **rejected**: the selected formula fails its own S test, $S_{\hat s} > \chi^2_{K,1-\alpha}$: no candidate of this form fits the moment conditions;
- **weakly identified**: some AR interval of the selected formula's constants reaches the constant bound, or $\mathcal C_\alpha$ contains a formula more than $\tau$ away from $\hat f$ in the trimmed metric (the formulas are listed);
- **identified**: otherwise.

It also reports the first-stage $F$ statistic of (log) $X$ on the instruments, the Wald and AR intervals of each constant and their width ratio, and the farthest member of $\mathcal C_\alpha$. The AR intervals are projections of the $K$-dimensional AR set, so even under strong identification, where $\mathrm{AR}(\theta) \approx J + \text{Wald}(\theta)$, their half-width is about $\mathrm{se}\sqrt{\chi^2_{K,1-\alpha} - J}$: wider than the Wald interval by a factor near $\sqrt{(\chi^2_{K,1-\alpha} - J)/\chi^2_{1,1-\alpha}}$ (the width ratio the report prints), and the heteroskedasticity-robust weight gives them little power against differences carried by a few observations, a pole or the tail of $X$: that is why the distance is trimmed, and why the verdict uses only whether an interval reaches the bound.

**What it cannot do.** A search failure, where no candidate has the true form, is detected only if every candidate fails its S test ("rejected"). If a wrong formula fits the moments, which under a strong instrument means it is close to $f_0$ in the directions the instruments see, the report says "identified" and it is wrong about the tree, though usually not about the function. §7.1 measures all of this on the Phase 4 runs.

---

## 4. Theorem 2: a finite-sample selection bound

Theorem 1 says what happens as $n \to \infty$. Theorem 2 says when selection works at a given $n$, and why the two failures seen in Phases 2–4 happen:
- **(I)** a wrong formula that the instruments cannot tell apart from $f_0$ wins: weak separation;
- **(II)** a formula with extra constants or nodes wins by fitting moment noise: the contrived winners.

### Setting (F)

This is the simplest case with explicit constants.
- **(F1) Instruments.** GMM with fixed $K$ and population-orthonormal instruments: $E[bb'] = I_K$ and $\sup_z\lVert b(z)\rVert \le \zeta_K$, so $\zeta_K \ge \sqrt K$. The criterion is $Q_n(s,\theta) = \lVert\hat g(s,\theta)\rVert^2$ with identity weight. The code orthonormalizes on the sample instead; Corollary 2.5 covers that.
- **(F2) Errors.** $E[u \mid Z] = 0$ and $E[e^{\lambda u} \mid Z] \le e^{\lambda^2\bar\sigma^2/2}$ for all $\lambda$. The $J$ statistic is $J_n(s) = (n/\sigma^2)\min_\theta Q_n(s,\theta)$ with a fixed normalization $\sigma^2 > 0$, such as $\mathrm{Var}(u)$, so that the selection criterion is $\mathrm{crit}_n(s) = J_n(s) + \mathrm{pen}_n(s)$ with $\sigma^2$ in place of the estimated scale of Section 0 (Corollary 2.5 treats an estimated scale). Write $\rho := \bar\sigma^2/\sigma^2$.
- **(F3) Formula class.** For all $s$, $\theta, \theta'$ and $x$: $\lvert f_s(x;\theta) - f_0(x)\rvert \le M$, and $\lvert f_s(x;\theta) - f_s(x;\theta')\rvert \le \Lambda\lVert\theta - \theta'\rVert_\infty$.

(F3) needs a bounded class on the support of $X$. The Monte Carlo designs have lognormal regressors, so for them (F3) is an idealization: it holds after truncating the support.

**Notation.**
- **Population moments.** $g(s,\theta) := E[b(Z)(f_0 - f_s(\cdot;\theta))(X)]$, so $\lVert g(s,\theta)\rVert^2 = \lVert\Pi_K T(f_s(\cdot;\theta) - f_0)\rVert^2$. The separation of tree $s$ at this $K$ is $\delta_s := \min_\theta\lVert g(s,\theta)\rVert^2$. It is positive for wrong trees under (A2$_K$).
- **Penalty gap.** Write $\mathrm{pen}(s) := \mathrm{pen}_n(s)$ ($n$ is fixed here) and $\pi_s := \mathrm{pen}(s) - \overline{\mathrm{pen}}_0$, where $\overline{\mathrm{pen}}_0 := \max_{s' \in \mathcal S_0^{\min}}\mathrm{pen}(s')$ is the largest penalty of a minimal true tree. This is the worst case: the conditions below are then the most demanding, and the conclusion holds for whichever minimal true tree the candidate set contains.
- **Moment noise.** $Z := \sqrt n\,\bar u/\sigma$ with $\bar u := n^{-1}\sum_i b(Z_i)u_i$ is the moment noise at the truth (the letter $Z$ is reused: the instrument enters below only through $b(Z_i)$ and $Z_{1:n}$; the paper writes $U$). For every $s^* \in \mathcal S_0^{\min}$ and $\theta^* \in \Theta_{s^*}^0$, $y_i - f_{s^*}(X_i;\theta^*) = u_i$, so $J_n(s^*) \le \lVert Z\rVert^2$.
- **Empirical-process part.** $E_s(\theta) := \sqrt n\,(P_n - P)[\,b(Z)(f_0 - f_s(\cdot;\theta))(X)\,]/\sigma$.

Substituting $y_i = f_0(X_i) + u_i$ gives, for every $s$ and $\theta$,

$$\frac{\sqrt n\,\hat g(s,\theta)}{\sigma} = Z + \frac{\sqrt n\,g(s,\theta)}{\sigma} + E_s(\theta). \tag{4.1}$$

### The deterministic core

**Proposition 2.1.** Assume (A3) and (F1)–(F3). Let $s \notin \mathcal S_0^{\min}$, and suppose $\lVert Z\rVert \le z$ and $\sup_{s,\theta}\lVert E_s(\theta)\rVert \le d$. Then $\mathrm{crit}_n(s) > \mathrm{crit}_n(s^*)$ for every $s^* \in \mathcal S_0^{\min}$ if either condition holds:

- **(I) Separation:** $\sqrt{n\delta_s}/\sigma > 2z + d + \sqrt{(-\pi_s)_+}$.
- **(II) Complexity:** $\pi_s > W_s^2 + 2z\,d_s^{\mathrm{loc}}$.

The quantities in (II) are defined with $r := 2z + d$:
- the localized constants $\Theta_s(r) := \{\theta \in \Theta_s : \sqrt n\lVert g(s,\theta)\rVert/\sigma \le r\}$;
- the directions $\mathcal D_s(r) := \{g(s,\theta)/\lVert g(s,\theta)\rVert : \theta \in \Theta_s(r),\ g(s,\theta) \neq 0\}$;
- $W_s := \sup_{v \in \mathcal D_s(r)}\langle -Z, v\rangle_+$, or $0$ if $\mathcal D_s(r)$ is empty;
- any bound $d_s^{\mathrm{loc}} \ge 0$ with $d_s^{\mathrm{loc}} \ge \sup_{\theta \in \Theta_s(r)}\lVert E_s(\theta)\rVert$.

Moreover $W_s \le \lVert P_{V_s} Z\rVert$, where $V_s := \mathrm{span}\,\mathcal D_s(r)$ and $P_{V_s}$ is the orthogonal projection onto it.

*Proof.*

**Reduction.** $\mathrm{crit}_n(s^*) \le \lVert Z\rVert^2 + \mathrm{pen}(s^*) \le \lVert Z\rVert^2 + \overline{\mathrm{pen}}_0$, so it suffices to show $J_n(s) > \lVert Z\rVert^2 - \pi_s$. By (4.1),

$$J_n(s) = \min_\theta\lVert Z + G(\theta) + E(\theta)\rVert^2, \qquad G(\theta) := \sqrt n\,g(s,\theta)/\sigma.$$

The minimum is attained, as $\theta \mapsto \lVert Z + G(\theta) + E(\theta)\rVert^2$ is continuous on the compact $\Theta_s$, so a strict inequality at every $\theta$ gives a strict inequality for $J_n(s)$.

**(I).** $\lVert G(\theta)\rVert \ge a := \sqrt{n\delta_s}/\sigma$ for every $\theta$, so $\lVert Z + G + E\rVert \ge a - z - d > z + \sqrt{(-\pi_s)_+} \ge 0$. Squaring,

$$J_n(s) > \bigl(z + \sqrt{(-\pi_s)_+}\bigr)^2 \ge z^2 + (-\pi_s)_+ \ge \lVert Z\rVert^2 - \pi_s.$$

**(II), outside the localized set.** Here $\pi_s > 0$. If $\theta \notin \Theta_s(r)$, then

$$\lVert Z + G + E\rVert \ge \lVert G\rVert - z - d > r - z - d = z \ge \lVert Z\rVert.$$

**(II), inside the localized set.** Let $\theta \in \Theta_s(r)$ with $G \neq 0$, and $v = G/\lVert G\rVert$. Minimizing over the length $\lVert G\rVert \ge 0$,

$$\lVert Z + G\rVert^2 = \lVert Z\rVert^2 + 2\lVert G\rVert\langle Z, v\rangle + \lVert G\rVert^2 \ \ge\ \lVert Z\rVert^2 - \langle -Z, v\rangle_+^2 \ \ge\ \lVert Z\rVert^2 - W_s^2,$$

which also holds when $G = 0$. Now let $a := ((\lVert Z\rVert^2 - W_s^2)_+)^{1/2} \le \lVert Z\rVert \le z$ and $\Delta := \lVert E(\theta)\rVert \le d_s^{\mathrm{loc}}$. Using $(a - \Delta)_+^2 \ge a^2 - 2a\Delta$,

$$\lVert Z + G + E\rVert^2 \ \ge\ (a - \Delta)_+^2 \ \ge\ a^2 - 2a\Delta \ \ge\ \lVert Z\rVert^2 - W_s^2 - 2z\,d_s^{\mathrm{loc}} \ >\ \lVert Z\rVert^2 - \pi_s.$$

**The projection bound.** For $v \in \mathcal D_s(r) \subseteq V_s$ with $\lVert v\rVert = 1$, $\langle -Z, v\rangle = \langle -P_{V_s}Z, v\rangle \le \lVert P_{V_s}Z\rVert$. $\blacksquare$

**Remark (tree-specific deviation levels).** The proof uses $d$ only through $\sup_\theta\lVert E_s(\theta)\rVert$ for the tree $s$ at hand, so $d$ and $r$ may depend on $s$: with any $d_s \ge \sup_\theta\lVert E_s(\theta)\rVert$ and $r_s := 2z + d_s$ in the definitions of $\Theta_s(\cdot)$, $\mathcal D_s(\cdot)$, $W_s$ and $d_s^{\mathrm{loc}}$, the statement holds verbatim. Theorem 2 is written with one level $t_L$ for all trees; Corollary 2.2 uses the tree-specific version.

### Concentration

**Lemma 3.** Assume (F1)–(F3) and let $t > 0$; part (c) uses only (F1) (the bound $\zeta_K$ and $E[bb'] = I_K$) and the stated properties of $h$, which is how Theorem 3(b) applies it. Define

$$\varepsilon_n(t) := \sqrt{\frac{2\zeta_K^2(t + \log 2K)}{n}} + \frac{2(\zeta_K^2 + 1)(t + \log 2K)}{3n}.$$

(a) $P(\lVert\hat\Sigma - I_K\rVert > \varepsilon_n(t)) \le e^{-t}$, where $\hat\Sigma := n^{-1}\sum_i b(Z_i)b(Z_i)'$.

(b) On the event in (a), for every $t' > 0$, $P\bigl(\lVert Z\rVert^2 > \rho(1 + \varepsilon_n(t))(K + 2\sqrt{Kt'} + 2t') \bigm| Z_{1:n}\bigr) \le e^{-t'}$; write $z_t^2 := \rho(1 + \varepsilon_n(t))(K + 2\sqrt{Kt} + 2t)$ for the case $t' = t$.

(c) Let $h(x;\theta)$, $\theta \in \Theta' \subseteq [-C,C]^p$, satisfy $\lvert h\rvert \le M'$ for some $M' > 0$ and be $\Lambda$-Lipschitz in $\theta$ in the sup norm. Then

$$P\Bigl(\sup_{\theta \in \Theta'}\sqrt n\,\lVert(P_n - P)[b\,h(\cdot;\theta)]\rVert > M'\bigl[\sqrt K + 2\zeta_K + \zeta_K\sqrt{8(t + p\log(1 + 2C\Lambda\sqrt n/M'))}\bigr]\Bigr) \le e^{-t}.$$

(d) Let $V \subseteq \mathbb R^K$ be a fixed subspace of dimension $k$ and $P_V$ the orthogonal projection onto it. On the event in (a), for every $t' > 0$,

$$P\Bigl(\lVert P_V Z\rVert^2 > \rho(1 + \varepsilon_n(t))\bigl(k + 2\sqrt{kt'} + 2t'\bigr) \Bigm| Z_{1:n}\Bigr) \le e^{-t'}.$$

*Proof.*
- **(a)** Matrix Bernstein ([Tropp 2012](https://doi.org/10.1007/s10208-011-9099-z), Theorem 1.4), applied to the sum of $(b_ib_i' - I)/n$ and to its negative, which gives the factor $2K$ for the operator norm. Each summand has norm at most $(\zeta_K^2 + 1)/n$, and the variance proxy is at most $\zeta_K^2/n$, because $E(bb' - I)^2 = E[\lVert b\rVert^2bb'] - I \preceq \zeta_K^2 I$. Solving $2K\exp\{-x^2/(2v + 2Rx/3)\} = e^{-t}$ for $x$ gives $x \le \sqrt{2v(t + \log 2K)} + 2R(t + \log 2K)/3$.
- **(b)** Conditionally on $Z_{1:n}$, the $u_i$ are independent with $E[e^{\alpha'u} \mid Z_{1:n}] \le e^{\lVert\alpha\rVert^2\bar\sigma^2/2}$. Write $\sqrt n\,\bar u = Mu$, where $M := n^{-1/2}[b(Z_1), \dots, b(Z_n)]$ and $MM' = \hat\Sigma$. Theorem 2.1 of [Hsu, Kakade & Zhang (2012)](https://doi.org/10.1214/ECP.v17-2079) (stated for a square matrix; pad $M$ with zero rows, which changes neither $\lVert Mu\rVert$ nor $M'M$) bounds $\lVert Mu\rVert^2$ by $\bar\sigma^2(\mathrm{tr}\,\hat\Sigma + 2\sqrt{\mathrm{tr}(\hat\Sigma^2)\,t'} + 2\lVert\hat\Sigma\rVert t')$ with probability at least $1 - e^{-t'}$, the trace, the trace of the square and the norm of $M'M$ being those of $MM' = \hat\Sigma$. On (a), $\mathrm{tr}\,\hat\Sigma \le K(1+\varepsilon)$, $\mathrm{tr}\,\hat\Sigma^2 \le K(1+\varepsilon)^2$ and $\lVert\hat\Sigma\rVert \le 1 + \varepsilon$. Divide by $\sigma^2$.
- **(c)**
  1. *Cover.* A cover of the cube at sup-radius $\eta/2$ gives a cover of $\Theta'$ at radius $\eta$ with centres in $\Theta'$ and at most $(1 + 2C/\eta)^p$ points. Take $\eta = M'/(\Lambda\sqrt n)$.
  2. *One centre.* At a fixed centre, $Y_i := b(Z_i)h(X_i) - E[bh]$ are independent with $\lVert Y_i\rVert \le 2\zeta_K M'$. The norm $F := \lVert\sum_i Y_i\rVert$ changes by at most $4\zeta_K M'$ when one observation changes, and $EF \le (nE\lVert bh\rVert^2)^{1/2} \le \sqrt n\,M'\sqrt K$, because $E\lVert b\rVert^2 = \mathrm{tr}\,I_K = K$. McDiarmid's inequality gives $P(F > \sqrt n M'\sqrt K + \zeta_K M'\sqrt{8nu}) \le e^{-u}$.
  3. *All centres.* Take a union bound over the centres, with $u = t + p\log(1 + 2C\Lambda\sqrt n/M')$.
  4. *Between centres.* Within a ball, $\lVert(P_n - P)[b(h(\theta) - h(\theta_k))]\rVert \le 2\zeta_K\Lambda\eta = 2\zeta_K M'/\sqrt n$.
- **(d)** Conditionally on $Z_{1:n}$, $P_V Z = \sigma^{-1}(P_V M)u$ is a linear image of a sub-Gaussian vector. Hsu, Kakade & Zhang's bound applies with $\Sigma := M'P_V M$, for which $\mathrm{tr}\,\Sigma = \mathrm{tr}(P_V\hat\Sigma) \le k\lVert\hat\Sigma\rVert$, $\mathrm{tr}\,\Sigma^2 = \mathrm{tr}\bigl((P_V\hat\Sigma P_V)^2\bigr) \le k\lVert\hat\Sigma\rVert^2$ (a matrix of rank at most $k$ and norm at most $\lVert\hat\Sigma\rVert$) and $\lVert\Sigma\rVert \le \lVert\hat\Sigma\rVert$. On (a), $\lVert\hat\Sigma\rVert \le 1 + \varepsilon_n(t)$. $\blacksquare$

### The theorem

**Theorem 2.** Assume (A0), (A1), (A2$_K$) and (F1)–(F3). Fix $t > 0$, let $t_L := t + \log\lvert\mathcal S_L\rvert$, take $\varepsilon_n(t)$ and $z_t$ from Lemma 3, and define

$$d_t := \frac{M}{\sigma}\Bigl[\sqrt K + 2\zeta_K + \zeta_K\sqrt{8\bigl(t_L + p_{\max}\log(1 + 2C\Lambda\sqrt n/M)\bigr)}\Bigr], \qquad r_t := 2z_t + d_t,$$

where $p_{\max} := \max_{s \in \mathcal S_L}p_s$. For each tree $s$, with the localized set $\Theta_s(r_t)$ and the directions $\mathcal D_s(r_t)$ of Proposition 2.1, let

$$M_s := \sup\{\lvert f_s(x;\theta) - f_0(x)\rvert : x \in \mathcal X,\ \theta \in \Theta_s(r_t)\}, \qquad k_s := \dim\,\mathrm{span}\,\mathcal D_s(r_t) \le K,$$

$$d^{\mathrm{loc}}_{s,t} := \frac{M_s}{\sigma}\Bigl[\sqrt K + 2\zeta_K + \zeta_K\sqrt{8\bigl(t_L + p_s\log(1 + 2C\Lambda\sqrt n/M_s)\bigr)}\Bigr],$$

with $M_s := 0$ when $\Theta_s(r_t)$ is empty, $d^{\mathrm{loc}}_{s,t} := 0$ when $M_s = 0$, and $k_s := 0$ when $\mathcal D_s(r_t)$ is empty. There is an event of probability at least $1 - 5e^{-t}$ on which, for **any** candidate set $\hat{\mathcal S} \subseteq \mathcal S_L$ (possibly data-dependent) that contains some $s^* \in \mathcal S_0^{\min}$, the selected tree is minimal and true ($\hat s \in \mathcal S_0^{\min}$), provided every $s \in \mathcal S_L \setminus \mathcal S_0^{\min}$ satisfies (I) or (II):

- **(I) Separation:** $n\delta_s/\sigma^2 > \bigl(2z_t + d_t + \sqrt{(-\pi_s)_+}\bigr)^2$.
- **(II) Complexity:** $\pi_s > \rho\,(1 + \varepsilon_n(t))\bigl(k_s + 2\sqrt{k_s t_L} + 2t_L\bigr) + 2z_t\,d^{\mathrm{loc}}_{s,t}$.

Consequently

$$P(\hat s \notin \mathcal S_0^{\min}) \ \le\ \underbrace{5e^{-t}}_{\text{statistical failure}} + \underbrace{P(\hat{\mathcal S} \cap \mathcal S_0^{\min} = \emptyset)}_{\text{search failure}}.$$

*Proof.* Intersect five events, all controlled by Lemma 3:
- (a), with probability at least $1 - e^{-t}$;
- (b), at least $1 - e^{-t}$;
- (c) with $h = f_0 - f_s$ on each $\Theta_s$, at level $t_L$, and a union bound over $\mathcal S_L$: $\sup_{s,\theta}\lVert E_s(\theta)\rVert \le d_t$, at least $1 - e^{-t}$;
- (c′): (c) on each deterministic set $\Theta_s(r_t)$ with $M' = M_s$, at level $t_L$, with a union bound over $\mathcal S_L$: $\sup_{\theta \in \Theta_s(r_t)}\lVert E_s(\theta)\rVert \le d^{\mathrm{loc}}_{s,t}$ for every $s$, at least $1 - e^{-t}$;
- (d) on each deterministic subspace $V_s = \mathrm{span}\,\mathcal D_s(r_t)$, at level $t_L$, with a union bound over $\mathcal S_L$: $\lVert P_{V_s}Z\rVert^2 \le \rho(1+\varepsilon_n(t))(k_s + 2\sqrt{k_s t_L} + 2t_L)$ for every $s$, at least $1 - e^{-t}$.

The bounds of Lemma 3(b) and (d) are conditional on $Z_{1:n}$ on the event of (a); their failure events are taken within (a) and integrated, which gives the same $e^{-t}$. On the intersection, Proposition 2.1 applies to every tree with $z = z_t$, $d = d_t$ and $d^{\mathrm{loc}}_s = d^{\mathrm{loc}}_{s,t}$, and with $W_s^2 \le \lVert P_{V_s}Z\rVert^2$. So every $s \notin \mathcal S_0^{\min}$ has $\mathrm{crit}_n(s) > \mathrm{crit}_n(s^*)$. Because the bounds are uniform over $\mathcal S_L$, this holds whichever candidate set the search produced (on the search-failure event $\hat s$ may take any value). The three union bounds may also run at tree-specific levels $t_s$ with $\sum_{s \in \mathcal S_L}e^{-t_s} \le e^{-t}$; then $d_t$, $r_t$ and $d^{\mathrm{loc}}_{s,t}$ become $d_{s,t}$, $r_{s,t} := 2z_t + d_{s,t}$ and $d^{\mathrm{loc}}_{s,t_s}$, which the remark after Proposition 2.1 allows. $\blacksquare$

**A cruder (II) that needs no union bound for the projection term.** Since $\lVert P_{V_s}Z\rVert \le \lVert Z\rVert \le z_t$, condition (II) can be replaced by $\pi_s > z_t^2 + 2z_t d^{\mathrm{loc}}_{s,t}$, which drops event (d) (the union bound of event (c′) remains inside $d^{\mathrm{loc}}_{s,t}$), at the price of comparing the penalty gap with the whole moment-noise bound $z_t^2$ instead of its projection on $k_s$ directions.

### Reading Theorem 2

- **When each condition applies.**
  - A **wrong tree** loses if it is separated from $f_0$ by more than the noise plus the penalty it saves (I).
  - A **longer or more heavily parameterized tree** loses if the penalty it pays exceeds the moment noise it can fit (II).
  - A tree that meets neither condition can win. That happens to wrong trees whose separation $\delta_s$ is small *and* that are no bigger than the minimal true trees: simpler wrong formulas under weak instruments (D5), and same-size near-duplicates when $w = 0$.
- **Orders of magnitude** (with $K$ and $L$ fixed). $z_t = O(1)$ and $d_t = O(\sqrt{\log n})$, the latter from the $\log(1 + 2C\Lambda\sqrt n/M)$ term of the covering bound. Using $(a + b)^2 \le 2a^2 + 2b^2$, (I) holds for a wrong tree as soon as

  $$\frac{n\delta_s}{\sigma^2} > 2(p_0 - p_s)_+\kappa_n + 2w(\bar\ell_0 - \ell_s)_+\log m + 2(2z_t + d_t)^2,$$

  where $\bar\ell_0 := \max_{s^* \in \mathcal S_0^{\min}}\ell_{s^*}$ is the size that enters $\overline{\mathrm{pen}}_0$ (every minimal true tree has $p_0$ constants), and $d_t^2 = O(\log n)$ is of the **same** order as $\kappa_n = \ln n$. So the finite-sample condition is the population comparison $n\delta_s/\sigma^2$ against the penalty saved, plus deviation terms of the same order with explicit constants; it does not reduce to the population comparison alone.
- **Link to the Phase 4 margin.** The population comparison $\lambda_s - (p_0 - p_s)\kappa_n$ with $\lambda_s := n\delta_s/\sigma^2$ is what Phase 4 computed (README §12.3): it is condition (I) with $z_t = d_t = 0$ and $w = 0$, for wrong trees with $p_s \le p_0$. Among runs whose candidates contained the true form, recovery was 76% in the 25 cells with a positive margin and 26% in the other 7 (Spearman 0.57 across 32 cells). The deviation terms explain why a small positive margin is not enough.
- **Over-parameterized true trees.** For $s \in \mathcal S_0$ with $p_s > p_0$, $\delta_s = 0$, so only (II) can exclude it. As $n$ grows, $\Theta_s(r_t) = \{\theta : \lVert g(s,\theta)\rVert \le \sigma r_t/\sqrt n\}$ shrinks to the zero set $\Theta_s^0$. If the moment map is regular there, in the sense that $\lVert g(s,\theta)\rVert \ge c\,\mathrm{dist}(\theta, \Theta_s^0)$ near $\Theta_s^0$, then $M_s \le \Lambda\,\sigma r_t/(c\sqrt n) = O(\sqrt{\log n/n})$ and $d^{\mathrm{loc}}_{s,t} = O(\log n/\sqrt n) \to 0$. The dimension $k_s$ needs care. For a true tree **linear in its constants**, $f_s = \sum_k\theta_k\psi_k$ (so that $g(s,\theta) = \sum_k(\theta_{0k} - \theta_k)E[b\psi_k]$), every direction $g(s,\theta)/\lVert g(s,\theta)\rVert$ lies in the span of the $p_s$ vectors $E[b\,\psi_k(X)]$, so $k_s \le p_s$ exactly. For a tree **nonlinear in $\theta$** the same bound is false at any finite $n$: with $g(\theta) = (\theta, \theta^2)$ and $\Theta_s^0 = \{0\}$, the normalized directions over $\Theta_s(r) \setminus \{0\}$ span $\mathbb R^2$ for every $r > 0$ although $p_s = 1$; the directions approach the Jacobian span $V_J := \mathrm{span}\{\partial_\theta g(s,\theta) : \theta \in \Theta_s^0\}$ only as $r_t/\sqrt n \to 0$. $V_J$ has dimension at most $p_s$ when the Jacobian has the same column span at every zero (a single zero, or a sign-symmetric pair such as $\pm a_0$ in $(ax)^2$), at most $p_s\lvert\Theta_s^0\rvert$ for a finite zero set, and up to $K$ when a constant of $s$ is unidentified at the truth: for $f_0 = x$ and $f_s = x + a\,e^{cx}$, $\Theta_s^0 = \{a = 0\}$ is a segment and $V_J$ is spanned by the vectors $E[b\,e^{cX}]$, $\lvert c\rvert \le C$. What holds is a first-order version: for unit $v \in \mathcal D_s(r_t)$, $\langle -Z, v\rangle \le \lVert P_{V_J}Z\rVert + \lVert Z\rVert\,\mathrm{dist}(v, V_J)$, so $W_s \le \lVert P_{V_J}Z\rVert + z_t\,\eta_s$ with $\eta_s := \sup_{v \in \mathcal D_s(r_t)}\mathrm{dist}(v, V_J)$, and $W_s^2 \le \lVert P_{V_J}Z\rVert^2 + 3z_t^2\eta_s$ when $\eta_s \le 1$. If the moment map is $C^2$ and regular near $\Theta_s^0$, then $\eta_s = O(r_t/\sqrt n)$, and Lemma 3(d) applied to the fixed subspace $V_J$ gives (II) with $k_s$ replaced by $\dim V_J$ plus a remainder $O(z_t^2 r_t/\sqrt n) \to 0$. Then, for a true tree whose moment map is regular at $\Theta_s^0$ and that is either linear in its constants or $C^2$ with $\dim V_J \le p_s$, and with $w = 0$ or $\ell_s \ge \bar\ell_0$, (II) holds if $(p_s - p_0)\kappa_n > \rho(1+\varepsilon)(p_s + 2\sqrt{p_s t_L} + 2t_L) + o(1)$: Theorem 1(ii) again, with explicit sample sizes. The term $2\rho t_L \approx 2\rho(t + L\log 3m)$ is the price of the union bound over all trees; Corollary 2.2 is about it.

**Corollary 2.2 (why a structure term).** Replace the uniform union bounds in Theorem 2 by weights proportional to $(3m)^{-\ell_s}/L$, so that $t_L$ becomes the tree-specific $t_s := t + \log L + \ell_s\log(3m)$ in every bound concerning tree $s$. Then (II) holds if

$$(p_s - p_0)\kappa_n + w(\ell_s - \bar\ell_0)\log m \ >\ \rho(1+\varepsilon_n(t))\bigl(2k_s + 3t + 3\log L\bigr) + 3\rho(1+\varepsilon_n(t))\,\ell_s\log(3m) + 2z_t\,d^{\mathrm{loc}}_{s,t_s},$$

and if $w \ge 3\rho(1 + \varepsilon_n(t))\log(3m)/\log m$ the terms in $\ell_s$ cancel: (II) holds whenever $(p_s - p_0)\kappa_n > w\bar\ell_0\log m + \rho(1+\varepsilon_n(t))(2k_s + 3t + 3\log L) + 2z_t d^{\mathrm{loc}}_{s,t_s}$, a condition that depends on the size of $s$ only through $k_s$ and $d^{\mathrm{loc}}_{s,t_s}$, and on $L$ only through $3\log L$ and the level $t_s$, which enters $d^{\mathrm{loc}}_{s,t_s}$ and the radius $r_{s,t}$ that defines $k_s$ and $M_s$.

*Derivation.*
1. **Weighted union bound.** In the union bounds of Lemma 3(c)–(d), use weights proportional to $(3m)^{-\ell_s}/L$ instead of uniform ones. They sum to at most one, because there are at most $(3m)^{\ell}$ trees of size $\ell$. Then $t_L$ becomes the tree-specific $t_s := t + \log L + \ell_s\log(3m)$ in every bound that concerns tree $s$: in $d_{s,t}$ (the deviation level $d_t$ with $t_s$ in place of $t_L$, which the remark after Proposition 2.1 and the last sentence of Theorem 2's proof allow), in $d^{\mathrm{loc}}_{s,t_s}$ and in (II).
2. **Expand (II).** Using $2\sqrt{k_s t_s} \le k_s + t_s$, (II) holds if

   $$(p_s - p_0)\kappa_n + w(\ell_s - \bar\ell_0)\log m \ >\ \rho(1+\varepsilon_n(t))\bigl(2k_s + 3t + 3\log L\bigr) + 3\rho(1+\varepsilon_n(t))\,\ell_s\log(3m) + 2z_t\,d^{\mathrm{loc}}_{s,t_s}.$$

3. **Cancel the size terms.** If

   $$w \ \ge\ 3\rho\,(1 + \varepsilon_n(t))\,\frac{\log(3m)}{\log m},$$

   the terms in $\ell_s$ cancel, and (II) holds whenever $(p_s - p_0)\kappa_n > w\bar\ell_0\log m + \rho(1+\varepsilon_n(t))(2k_s + 3t + 3\log L) + 2z_t d^{\mathrm{loc}}_{s,t_s}$: a condition that no longer depends on the size of $s$, apart from $k_s$ and the local deviation (which tends to zero for true trees whose moment map is regular at the zero set; see the reading of Theorem 2), and on $L$ only through $3\log L$ and the level $t_s$ (in that deviation and in the radius $r_{s,t}$ of $k_s$).

*Numbers* (one regressor, $m = 10$, $n = 2000$, $K = 13$, $\zeta_K = \sqrt K$, the smallest value (F1) allows (a larger $\zeta_K$ raises $\varepsilon_n(t)$ and every figure below), $\rho = 1$, $t = 3$, so $\varepsilon_n(t) = 0.314$ and $\kappa_n = \ln 2000 \approx 7.6$).
- **What the corollary asks.** $\log(3m)/\log m = 1.477$, so $w \ge 4.43\,\rho(1 + \varepsilon_n(t)) \approx 5.8$.
- **What it then certifies.** Removing the size terms is bought with the leftover term $w\bar\ell_0\log m$ on the right of step 3. For the log law ($a + b\log x$, $\bar\ell_0 = 6$) it is $5.8 \times 6 \times 2.3 \approx 80$, so a tree with one extra constant is certified excluded only if $\kappa_n = 7.6 > 80 + \rho(1+\varepsilon)(2k_s + 3t + 3\log L) + \dots$: nothing is certified at $n = 2000$, for trees of any size, and the condition needs $\kappa_n$ in the hundreds, i.e. astronomically large $n$. **Without the term** ($w = 0$) the picture is the same with the size of the wrong tree in place of $\bar\ell_0$: a 15-node tree has $3\rho(1+\varepsilon)\ell_s\log(3m) \approx 201$ on the right. So the corollary says in which direction the penalty must go to remove the size of the wrong tree from the bound, not that the bound is informative at this $n$; the union bound over all $(3m)^\ell$ trees of each size, together with the explicit constants of Lemma 3, is what makes it vacuous here.
- **The other side of $w$.** The same $w$ enters channel (I): for a wrong tree shorter than the true one, $(-\pi_s)_+ \approx w(\bar\ell_0 - \ell_s)\log m$ is added to the separation required, about $40$ for a tree three nodes shorter at $w = 5.8$, against $3.5$ at $w = 0.5$. A large $w$ manufactures the "simpler wrong formula wins" failure (D5; the kink law), so the theory's $w$ is not a recommendation for practice.
- **In the data** (README §12.3), the structure term raised recovery from 55% (BIC) to 64%, and to 98% at $n = 5000$ in the strong-endogeneity cells (for the power law 83–92% from $n = 10\,000$, where a near-duplicate still wins in one run of twelve), with $w = 0.5$ and $w = 1$ doing equally well. What they fixed were same-size near-duplicates of the law ($\pi_s = 0$ when $w = 0$, $\delta_s \approx 0$), which is the case that falls under **neither** channel in the reading above, not the union-bound mechanism of this corollary. The data support the direction of the structure term, and a weight ten times smaller than the one the bound asks for.

**Corollary 2.3 (candidates generated on a separate sample).** Suppose $\hat{\mathcal S}$ is generated on data independent of the selection sample. Conditionally on $\hat{\mathcal S}$, Theorem 2 holds with every union bound running over $\hat{\mathcal S}$ instead of $\mathcal S_L$: $\log\lvert\mathcal S_L\rvert$ becomes $\log\lvert\hat{\mathcal S}\rvert$ in $t_L$.

*Proof.* Lemma 3 holds conditionally on $\hat{\mathcal S}$, because the selection sample is independent of it, and the union bounds in the proof of Theorem 2 need only cover the trees that can be selected. $\blacksquare$

- **Size of the gain.** If the Phase 4 candidates had come from an independent sample, the union bound would run over the median of 28 pooled candidates per run (`experiments/phase4/summary.md`), $\log\lvert\hat{\mathcal S}\rvert \approx 3.3$, instead of the bound $\log\lvert\mathcal S_{15}\rvert \le 52$, and the structure term of Corollary 2.2 would have nothing left to absorb in channel (II). The corollary does not apply to Phase 4 itself, whose candidates were generated on the selection sample; the empirical effect of $w$ there is the near-duplicate case discussed under Corollary 2.2.
- **Trade-off.** Generating on one half of the sample and selecting on the other halves the selection sample, so $n\delta_s$ in (I) halves too. §7.1 tests this trade-off.

### Perturbed criteria

**Proposition 2.4 (perturbed weights).** Let $\hat W$ be a symmetric matrix, possibly data-dependent, with

$$\lambda_-\,\sigma^{-2} I_K \ \preceq\ \hat W\ \preceq\ \lambda_+\,\sigma^{-2} I_K, \qquad 0 < \lambda_- \le \lambda_+,$$

and let the selection use $\tilde J_n(s) := n\min_\theta\hat g(s,\theta)'\hat W\hat g(s,\theta)$ in place of $J_n(s)$. Under the hypotheses of Proposition 2.1 ($\lVert Z\rVert \le z$, $\sup\lVert E_s\rVert \le d$), with the localization radius

$$r' := z\bigl(1 + \sqrt{\lambda_+/\lambda_-}\bigr) + d$$

in place of $r$ in the definitions of $\Theta_s(\cdot)$, $\mathcal D_s(\cdot)$, $W_s$ and $d^{\mathrm{loc}}_s$, the conclusion of Proposition 2.1 holds for the perturbed criterion if either

- **(I′)** $\sqrt{n\delta_s}/\sigma > z + d + \sqrt{(\lambda_+/\lambda_-)\,z^2 + (-\pi_s)_+/\lambda_-}$, or
- **(II′)** $\pi_s > (\lambda_+ - \lambda_-)\,z^2 + \lambda_-\bigl(W_s^2 + 2z\,d^{\mathrm{loc}}_s\bigr)$.

*Proof.* With $\theta^*$ feasible for $s^*$, $\tilde J_n(s^*) \le n\hat g(s^*,\theta^*)'\hat W\hat g(s^*,\theta^*) \le \lambda_+\lVert Z\rVert^2$, and $\tilde J_n(s) \ge \lambda_- J_n(s)$. So it suffices that

$$J_n(s) \ >\ \frac{\lambda_+}{\lambda_-}\lVert Z\rVert^2 - \frac{\pi_s}{\lambda_-}. \tag{4.2}$$

- Under (I′): as in Proposition 2.1, $J_n(s) \ge (\sqrt{n\delta_s}/\sigma - z - d)^2 > (\lambda_+/\lambda_-)z^2 + (-\pi_s)_+/\lambda_-$, which implies (4.2).
- Under (II′), which forces $\pi_s > 0$: outside $\Theta_s(r')$, $\lVert Z + G + E\rVert > r' - z - d = z\sqrt{\lambda_+/\lambda_-} \ge \lVert Z\rVert\sqrt{\lambda_+/\lambda_-}$, so the squared norm exceeds $(\lambda_+/\lambda_-)\lVert Z\rVert^2$, which implies (4.2). Inside $\Theta_s(r')$, the argument of Proposition 2.1 gives $\lVert Z + G + E\rVert^2 \ge \lVert Z\rVert^2 - W_s^2 - 2z\,d^{\mathrm{loc}}_s$, and (4.2) follows if $\pi_s/\lambda_- > (\lambda_+/\lambda_- - 1)\lVert Z\rVert^2 + W_s^2 + 2z\,d^{\mathrm{loc}}_s$, which (II′) implies because $\lVert Z\rVert^2 \le z^2$. $\blacksquare$

**Corollary 2.5 (sample-orthonormalized instruments, estimated scale).** The first step of the code uses sample-orthonormalized instruments, i.e. $\hat W = \hat\Sigma^{-1}/\sigma^2$. On the event of Lemma 3(a) with $\varepsilon := \varepsilon_n(t) < 1$, $\hat W$ satisfies the sandwich with $\lambda_- = (1+\varepsilon)^{-1}$ and $\lambda_+ = (1-\varepsilon)^{-1}$, so Theorem 2 holds for this criterion, with (I′)–(II′) in place of (I)–(II) and with the localization radius $r'_t := z_t\bigl(1 + \sqrt{\lambda_+/\lambda_-}\bigr) + d_t$ in place of $r_t$ in $M_s$, $k_s$, $d^{\mathrm{loc}}_{s,t}$ and the events (c′) and (d) of its proof, on the resulting event of probability at least $1 - 5e^{-t}$. If the normalization is an estimated scale $\hat\sigma^2$ common to all candidates, assume $P(\lvert\hat\sigma^2/\sigma^2 - 1\rvert > \eta_n(t)) \le e^{-t}$ for some $\eta_n(t) < 1$ with $\eta_n(t) \to 0$ (for instance the residual mean square of a fixed pilot formula $f_p \in \mathcal F_L$, with $\sigma^2 := E[(y - f_p(X))^2]$ as the normalization of (F2), by Bernstein's inequality, since $(y - f_p(X))^2$ is sub-exponential under (F2)–(F3); for $f_p \neq f_0$ this $\sigma^2$ differs from $\mathrm{Var}(u)$ by $E[(f_0 - f_p)(X)^2] + 2E[u\,(f_0 - f_p)(X)]$, whose cross term does not vanish when $X$ is endogenous); on that sixth event $\lambda_\mp$ are multiplied by $(1 \pm \eta)^{-1}$, in $r'_t$ as well, and the probability becomes $1 - 6e^{-t}$. A scale or weight matrix computed from each candidate's own residuals is a candidate-dependent weight, which belongs with the estimated efficient weight below *(beyond the paper)*; the remarks after this corollary say what that means for the two-step statistic, and what Proposition 2.4 gives for the pilot-weight statistic of the code. The perturbation is $\lambda_+ - \lambda_- \approx 2(\varepsilon + \eta)$ in (II′) and a factor $\lambda_+/\lambda_- \approx 1 + 2(\varepsilon + \eta)$ on $z^2$ in (I′); $\varepsilon_n(t)$ is of order $\sqrt{\zeta_K^2\log K/n}$, which is $\sqrt{K\log K/n}$ for a bounded-leverage basis ($\zeta_K^2 \asymp K$).

**Remark (what Theorem 2 gives for the statistic the experiments select with).** Theorem 2 and its corollaries are stated for the common-scale statistic of §0 with a fixed weight. For a fixed positive definite weight $W$, such as the efficient $\Omega^{-1}$ under heteroskedasticity, the theorem goes through with the instruments rotated to $W^{1/2}b$ and the constants changed accordingly (next remark).
- **The pilot-weight statistic** of §0, which the experiments select with, is this case with an estimated weight. Fix constants $0 < \lambda_- \le \lambda_+$ in advance and a positive definite $\Omega_*$, for instance the limit of Remark 5 to Theorem 1. On the event $\lambda_-\Omega_*^{-1} \preceq \hat\Omega^{-1} \preceq \lambda_+\Omega_*^{-1}$, Proposition 2.4, applied with $\sigma^2 = 1$ to the instruments $\Omega_*^{-1/2}b$, gives the conclusion of Proposition 2.1 under (I′)–(II′). Here $\delta_s$, $U$, $E_s$ and the localized sets are those of the rotated instruments, which are not orthonormal and so do not satisfy (F1); $z$ and $d$ are the bounds of the general-weight sketch, equal to those of Theorem 2 only when $\Omega_*$ is proportional to $E[bb']$. The proposition is deterministic, so the dependence of $\hat\Omega$ on the errors does no harm, and because the weight depends on no candidate one sandwich serves all trees. Under the condition of Remark 5 the event has probability tending to one for any $\lambda_- < 1 < \lambda_+$, with no rate. Measured on the 360 runs of the heteroskedastic design of §7.1, the tightest constants are far from one at $n = 1000$ and 2000 (median $\lambda_- = 0.63$ and $\lambda_+ = 5.3$ at $h = 0$; in no run do both lie between $2/3$ and $3/2$), so at these sample sizes the bound certifies nothing for the pilot weight and the two channels are a qualitative reading.
- **Outside the theorem:** (F2) asks for a sub-Gaussian bound on $u$ uniform in $Z$, which fails in the heteroskedastic design of §7.1 (conditional variance unbounded in $Z$), whatever the weight.
- **What is not proved** is a bound with explicit constants on the probability of that event, a concentration result for $\hat\Omega$ that involves the pilot fit; it is left open *(beyond the paper)*, as is the exact (non-Nyström) kernel criterion, a degenerate V-statistic at the truth. For the experiments the two channels of Theorem 2 are therefore a reading of the selection failures whose bound holds on an event of unquantified probability.
- **The two-step statistic** is further from the theorem. The proof of Proposition 2.4 uses the sandwich only for the weights of the two trees it compares, so it holds unchanged for candidate-specific weights that share one sandwich (with an exactly minimized second step, which is sufficient); but the $\hat\Omega_s$ of a wrong tree contains its misfit and does not converge to $\Omega$, so for wrong trees $\lambda_+/\lambda_-$ does not tend to one, and conditions (I′)–(II′) are then loose. For that statistic Proposition 1.2 is the result that applies. §7.1 compares the statistics on the same candidates.

**Remark (general weights; the estimation error of an efficient weight is beyond the paper).** For a fixed positive definite weight $W$, such as the efficient $\Omega^{-1}$ under heteroskedasticity, rotate the instruments: $b_W := W^{1/2}b$ and $\Sigma_W := E[b_Wb_W']$, which is no longer the identity. Lemma 3 goes through with $I_K$ replaced by $\Sigma_W$ in (a) (matrix Bernstein for $\hat\Sigma_W - \Sigma_W$); in (b) and (d) the Hsu–Kakade–Zhang bound is evaluated at $\hat\Sigma_W$ (respectively $P_V\hat\Sigma_WP_V$), $\rho\,[\mathrm{tr}\,\hat\Sigma_W + 2\sqrt{\mathrm{tr}(\hat\Sigma_W^2)\,t'} + 2\lVert\hat\Sigma_W\rVert t']$, and controlled through $\lVert\hat\Sigma_W - \Sigma_W\rVert \le \varepsilon$, so that in (b) the terms $2\sqrt{Kt'}$ and $2t'$ pick up the factor $\lVert\Sigma_W\rVert + \varepsilon$ and $K$ becomes $\mathrm{tr}\,\Sigma_W + K\varepsilon$, and in (d) the factor $1 + \varepsilon_n(t)$ on $k + 2\sqrt{kt'} + 2t'$ becomes $\lVert\Sigma_W\rVert + \varepsilon$; in (c), $\sqrt K$ and $\zeta_K$ become $\sqrt{\mathrm{tr}\,\Sigma_W}$ and $\zeta_K\lVert W^{1/2}\rVert$. The structure of Theorem 2 is unchanged; only the constants change. An estimated weight $\hat W$ then enters through Proposition 2.4 with $\lambda_\pm$ from the eigenvalues of $W^{-1/2}\hat WW^{-1/2}$.

**Remark (kernel criterion; the exact version is beyond the paper).** The code's criterion (c) is the Nyström approximation $Q_n = \lVert\Phi'r\rVert^2/n^2$ with $\Phi$ the $n \times K$ feature matrix of $K$ landmarks. With landmarks fixed in advance, or drawn from a sample independent of the one used for selection and conditioned upon, $\varphi(z) = K_{LL}^{-1/2}k(L, z)$ is a fixed bounded function and $Q_n = \lVert n^{-1}\sum_i\varphi(Z_i)r_i\rVert^2$ is a GMM criterion with $K$ instruments; Theorem 2 applies through the previous remark. The code draws the landmarks, the bandwidth and the standardization of $Z$ from the selection sample itself, which this does not cover. The exact kernel criterion is a degenerate V-statistic at the truth, and a finite-sample analysis of it over $\mathcal F_L$ needs concentration for degenerate U-processes; that is left open.

**Limitations of Theorem 2.**
- The constants are explicit but not optimized (the factors 2 in $(a+b)^2 \le 2a^2 + 2b^2$, the crude cover of the cube).
- With heavy-tailed $u$, the tails become polynomial rather than exponential.
- For *wrong* trees with small $\delta_s$, the localized set $\Theta_s(r_t)$ can contain parameters whose functions are far from $f_0$ but have small moments. These are the ill-posed directions, so $M_s$ stays large and (II) is loose. These are the hard cases, and no general improvement should be expected.

---

## 5. Discrete instruments

Let $Z$ take $J$ values $z_1, \dots, z_J$ with $P(Z = z_j) > 0$, and write $m(h) := (E[h(X) \mid Z = z_j])_{j=1}^J \in \mathbb R^J$. Every function of $Z$ is a step function, so at most $J$ instruments are effective. With the saturated basis, $\Pi_K T h = 0$ if and only if $m(h) = 0$.

**Proposition 4.**

(a) **Linear families.** Let $s$ be a tree with $f_s(x;\theta) = \sum_{k=1}^{p}\theta_k\psi_k(x)$, and $f_0 \notin \mathcal F_s$. Suppose $\Psi\theta = m(f_0)$ has a solution $\theta \in \Theta_s$, where $\Psi = [E(\psi_k(X) \mid Z = z_j)]$ is the $J \times p$ matrix of the family; when $\Psi$ has rank $J$ (so $p \ge J$) the equation is solvable in $\mathbb R^p$ for every $f_0$, and the assumption is that a solution lies in $\Theta_s$. Then (A2$_K$) fails: $f_s(\cdot;\theta) \neq f_0$, yet $m(f_s(\cdot;\theta) - f_0) = 0$.

(b) **General families.** Let $\bar\theta$ be interior to $\Theta_s$ and suppose $\theta \mapsto m(f_s(\cdot;\theta))$ is $C^1$ near $\bar\theta$, with Jacobian of rank $J$ there (so $p_s \ge J$). Then there is $r > 0$, determined by the tree, the design, $\bar\theta$ and $\Theta_s$ and not by $f_0$, such that every law $f_0$ with $\lVert m(f_s(\cdot;\bar\theta) - f_0)\rVert < r$ satisfies $m(f_s(\cdot;\theta) - f_0) = 0$ for some $\theta \in \Theta_s$. In words, whenever $s$ is wrong for such an $f_0$, the criterion is exactly zero at a wrong formula.

*Proof.*
- **(a)** $m(f_s(\cdot;\theta) - f_0) = \Psi\theta - m(f_0) = 0$.
- **(b)** This is the surjective-derivative (Lyusternik–Graves) theorem ([Graves 1950](https://doi.org/10.1215/S0012-7094-50-01713-3)). A $C^1$ map $\Phi$ whose derivative at $\bar\theta$ is onto maps $B(\bar\theta, r_0)$ onto a set containing $B(\Phi(\bar\theta), cr_0)$, for some $r_0, c > 0$ with $B(\bar\theta, r_0) \subseteq \Theta_s$, both determined by $\Phi$ near $\bar\theta$ and by $\Theta_s$. Apply it to $\Phi(\theta) := m(f_s(\cdot;\theta))$ and take $r = cr_0$: if $\lVert\Phi(\bar\theta) - m(f_0)\rVert < r$ then $m(f_0) = \Phi(\theta)$ for some $\theta \in \Theta_s$, by linearity of $m$. $\blacksquare$

**Conjecture 4 (c): fewer constants than support points** *(beyond the paper; stated there as open)*. Let $p_s < J$ and let $\Theta_s$ be a polytope (for instance the cube itself), the union of its interior and finitely many relatively open faces. Suppose the design is indexed by $\xi$ in an open set $\Xi \subseteq \mathbb R^q$, such that $F(\theta, \xi) := m_\xi(f_s(\cdot;\theta) - f_0)$ is $C^1$ on $\mathrm{int}\,\Theta_s \times \Xi$ with $0$ as a regular value, and likewise on each face of $\Theta_s$. Then for Lebesgue-almost every $\xi$, $F(\theta, \xi) \neq 0$ for all $\theta \in \Theta_s$: the wrong tree is identified.

- *Proof under the hypothesis.* By the parametric transversality theorem (Guillemin & Pollack 1974, §2.3; stated there for smooth maps, but its proof applies Sard's theorem to the projection of $F^{-1}(0)$, a manifold of dimension $p_s + q - J < q$, onto $\Xi$, for which $C^1$ suffices), for almost every $\xi$ the map $F(\cdot, \xi)$ is transverse to $\{0\}$ on $\mathrm{int}\,\Theta_s$, so its zero set is a submanifold of dimension $p_s - J < 0$: empty. The same holds on each face, which has lower dimension, and there are finitely many faces and finitely many wrong trees.
- *What is open.* The hypothesis is the whole question. If $F$ has a zero, its derivative there is a $J \times (p_s + q)$ matrix, so $0$ can be a regular value only if $q \ge J - p_s$: the design family must have at least $J - p_s$ parameters that move the conditional moments $m_\xi$ in independent directions at every zero. Families built from the law's own constants (letting $f_0 = f_{0,\xi}$ vary with the design) have $q = p_0$, which is too few when $p_s + p_0 < J$; a family that perturbs each conditional distribution $P_{X \mid Z = z_j}$ separately has $q = J$ and is the natural candidate, but the regular-value condition then has to be checked at the zeros, which is a statement about the tree. No general argument is known to the author.

**What this means.**
- **Only the penalty can exclude such trees.** With a $J$-point instrument, a wrong tree with $J$ or more constants whose moment equations have a solution in its parameter set has $\delta_s = 0$ and cannot be excluded by the moments (Proposition 4; the constant bound can block the solution, as for the log law below). Only the penalty can exclude it, through channel (II) of Theorem 2. A practical rule is to cap formulas at $J - 1$ constants when the instrument is discrete. The code's SVD orthonormalization already reduces $K$ to $J$, so the degrees of freedom of the MMSC are right.
- **Checked in the data** (`experiments/phase5_discrete.py`, output in [experiments/phase5/discrete.md](experiments/phase5/discrete.md)). In D4 ($J = 4$) the criterion has $K = 4$. On 20,000 noise-free draws, the wrong four-term formula $c_0 + c_1\sqrt x + c_2x + c_3x^2$ fitted to the moments sets the criterion to $10^{-33}$–$10^{-32}$ for the power, kink and saturation laws while missing $f_0$ by 0.12, 0.15 and 0.42 standard deviations: this is (a). For the log law the solution of the four moment equations lies outside the constant bound $\lvert c\rvert \le 10$, so the bound, not the moments, keeps the criterion positive ($2 \times 10^{-3}$ at the fit). Under D1's continuous instrument ($K = 27$ at this $n$) the same formula is separated from each law.

---

## 6. Misspecification and growing formula size

**Theorem 3 (a): fixed $L$, misspecified law.** Drop (A0) and (A2). Assume (A3), $f_0 \in L^2(P_X)$, (C2), $Q$ continuous on $\mathcal F_L$, $\kappa_n \ge 0$ with $\kappa_n/n \to 0$, and $\hat\sigma^2 = O_p(1)$. Let $Q^* := \min_{f \in \mathcal F_L}Q(f)$ and $\mathcal F^* := \arg\min_{\mathcal F_L} Q$, which is nonempty and compact. Suppose $\hat{\mathcal S}$ contains, with probability tending to one, a tree of some $f^* \in \mathcal F^*$. Then

$$Q(\hat f) \to_p Q^*, \qquad \inf_{f \in \mathcal F^*}\lVert\hat f - f\rVert \to_p 0.$$

*Proof.*
1. Exactly as in Theorem 1(i), $\hat Q_{\hat s} \le Q_n(f^*) + \hat\sigma^2\max_s\mathrm{pen}_n(s)/n$, and the last term is $o_p(1)$ because there are finitely many trees, $\kappa_n/n \to 0$ and $\hat\sigma^2 = O_p(1)$. Hence $Q(\hat f) \le Q^* + 2R_n + o_p(1)$, and $Q(\hat f) \ge Q^*$ by definition.
2. By compactness and continuity, $\inf\{Q(f) : f \in \mathcal F_L,\ \inf_{g \in \mathcal F^*}\lVert f - g\rVert \ge \varepsilon\} > Q^*$ for every $\varepsilon > 0$. $\blacksquare$

**Remarks.**
- **The pseudo-true set depends on the instruments.** Under misspecification, $\mathcal F^*$ depends on the instrument basis, on $K$ and on the weight ([Hall & Inoue 2003](https://doi.org/10.1016/S0304-4076(03)00089-7)). No formula is best independently of the instruments, which is why README §6.5 asks for the selection to be reported across bases.
- **The penalty cannot break ties.** Among trees with the same $Q^*$ but different pseudo-true functions, the $J$ statistics differ by $O_p(\sqrt n)$, so $\kappa_n$ does not decide between them. This is the non-nested comparison problem ([Vuong 1989](https://doi.org/10.2307/1912557)).

### Theorem 3 (b): consistency as the formula size grows

The class of formulas now grows with $n$: $L_n \to \infty$ and $K_n \to \infty$. The estimator minimizes over a compact set of functions, a **Lipschitz ball** $\mathcal H$, intersected with the formulas; in practice the Lipschitz constraint is checked on the support.

**Assumptions.**
- **(S1) Compact class.** $\mathcal H \subset L^2(P_X)$ is compact and $f_0 \in \mathcal H$. The estimator minimizes over $\mathcal H_n := \mathcal F_{L_n} \cap \mathcal H$.
- **(S2) Identification on $\mathcal H$.** For $f \in \mathcal H$, $T(f - f_0) = 0$ implies $f = f_0$.
- **(S3) Approximation.** $\inf_{f \in \mathcal H_n}\lVert f - f_0\rVert \to 0$.
- **(S4) Instruments.** For each $n$, $b^{(n)}(Z) \in \mathbb R^{K_n}$ with $E[b^{(n)}b^{(n)\prime}] = I_{K_n}$ and $\sup_z\lVert b^{(n)}(z)\rVert \le \zeta_n$; the spans are nested with a dense union in $L^2(P_Z)$, so the projections $\Pi_{K_n}$ converge strongly to the identity. The criterion is $Q_n(f) = \lVert n^{-1}\sum_i b^{(n)}(Z_i)(y_i - f(X_i))\rVert^2$, with population version $Q_{K_n}(f) = \lVert\Pi_{K_n}T(f - f_0)\rVert^2$.
- **(S5) Regularity.** $E[u \mid Z] = 0$ and $E[u^2] < \infty$. Every $f \in \mathcal H_n$ satisfies $\lvert f(x) - f_0(x)\rvert \le M$ for all $x$. For every tree $s \in \mathcal S_{L_n}$, $\theta \mapsto f_s(x;\theta)$ is $\Lambda_n$-Lipschitz in the sup norm on $\{\theta \in \Theta_s : f_s(\cdot;\theta) \in \mathcal H\}$, uniformly in $x$, with $\log\Lambda_n \le a(L_n + \log n)$ for some constant $a$.
- **(S6) Growth.** $\zeta_n^2 L_n(L_n + \log n)/n \to 0$, $\max_{s \in \mathcal S_{L_n}}\mathrm{pen}_n(s)/n \to 0$, and the scale estimate in the penalized criterion satisfies $\hat\sigma^2 = O_p(1)$.

**Theorem 3 (b).** Under (S1)–(S6), let $\hat f \in \mathcal H_n$ satisfy $Q_n(\hat f) \le \inf_{f \in \mathcal H_n}Q_n(f) + \eta_n$ with $\eta_n \to_p 0$. The penalized minimizer qualifies when $\mathrm{pen}_n \ge 0$ ($\kappa_n \ge 0$), with $\eta_n = \hat\sigma^2\max_s\mathrm{pen}_n(s)/n \to_p 0$ by (S6). Then $\lVert\hat f - f_0\rVert \to_p 0$.

*Proof.*

**Step 1 (identification modulus, uniform in $K$).** For $\varepsilon > 0$ let $\omega(\varepsilon) := \inf\{\lVert T(f - f_0)\rVert^2 : f \in \mathcal H,\ \lVert f - f_0\rVert \ge \varepsilon\}$. The set over which the infimum is taken is closed in the compact $\mathcal H$, hence compact; $f \mapsto \lVert T(f - f_0)\rVert^2$ is continuous and, by (S2), positive on it; so $\omega(\varepsilon) > 0$ (with $\inf\emptyset := +\infty$). The set $G := \{T(f - f_0) : f \in \mathcal H\}$ is compact in $L^2(P_Z)$, as the continuous image of a compact set. Strong convergence of the projections is uniform on compact sets: given $\delta > 0$, cover $G$ by finitely many balls of radius $\delta$; for $n$ large, $\lVert(I - \Pi_{K_n})h_j\rVert \le \delta$ at every centre $h_j$, and then $\lVert(I - \Pi_{K_n})h\rVert \le 2\delta$ for every $h \in G$, since $\lVert I - \Pi_{K_n}\rVert \le 1$. Hence there is $n_0(\varepsilon)$ such that for $n \ge n_0(\varepsilon)$ and every $f \in \mathcal H$ with $\lVert f - f_0\rVert \ge \varepsilon$,

$$\lVert\Pi_{K_n}T(f - f_0)\rVert \ \ge\ \lVert T(f - f_0)\rVert - \tfrac12\sqrt{\omega(\varepsilon)} \ \ge\ \tfrac12\sqrt{\omega(\varepsilon)}, \qquad\text{i.e.}\qquad Q_{K_n}(f) \ge \omega(\varepsilon)/4. \tag{6.1}$$

**Step 2 (uniform deviation).** Write $\hat g(f) = \bar u + g_{K_n}(f) + D_n(f)$ with $\bar u := n^{-1}\sum_i b^{(n)}(Z_i)u_i$, $g_{K_n}(f) := E[b^{(n)}(Z)(f_0 - f)(X)]$ and $D_n(f) := (P_n - P)[b^{(n)}(f_0 - f)]$. Then $Q_n(f) = \lVert\hat g(f)\rVert^2$ and $Q_{K_n}(f) = \lVert g_{K_n}(f)\rVert^2$, with $\lVert g_{K_n}(f)\rVert \le \lVert f - f_0\rVert \le M$ on $\mathcal H_n$.
- $E\lVert\bar u\rVert^2 = E[\lVert b^{(n)}\rVert^2u^2]/n \le \zeta_n^2E[u^2]/n \to 0$ by (S6), so $\lVert\bar u\rVert \to_p 0$.
- For the deviation, apply Lemma 3(c), whose proof uses only (S4)'s bound $\zeta_n$, $E[b^{(n)}b^{(n)\prime}] = I$ and the properties of $h$, to each tree $s \in \mathcal S_{L_n}$ with $h = f_0 - f_s$ on $\Theta' = \{\theta \in \Theta_s : f_s(\cdot;\theta) \in \mathcal H\}$, $M' = M$, $p = p_s \le L_n$, $\Lambda = \Lambda_n$, $K = K_n$, at level $t + \log\lvert\mathcal S_{L_n}\rvert$, and take a union bound. With probability at least $1 - e^{-t}$,

  $$\sup_{f \in \mathcal H_n}\lVert D_n(f)\rVert \ \le\ \Delta_n(t) := \frac{M}{\sqrt n}\Bigl[\sqrt{K_n} + 2\zeta_n + \zeta_n\sqrt{8\bigl(t + L_n\log(3m) + \log 2 + L_n\log(1 + 2C\Lambda_n\sqrt n/M)\bigr)}\Bigr].$$

  Since $K_n \le \zeta_n^2$ (because $K_n = E\lVert b^{(n)}\rVert^2 \le \zeta_n^2$), $L_n \ge 1$, $\Lambda_n \ge 1$ without loss of generality and $\log\Lambda_n \le a(L_n + \log n)$, (S6) gives $\Delta_n(t) \to 0$ for every fixed $t$; hence $\sup_{\mathcal H_n}\lVert D_n\rVert \to_p 0$.
- Therefore $R_n := \sup_{f \in \mathcal H_n}\lvert Q_n(f) - Q_{K_n}(f)\rvert \le (\lVert\bar u\rVert + \sup\lVert D_n\rVert)(2M + \lVert\bar u\rVert + \sup\lVert D_n\rVert) \to_p 0$.

**Step 3 (basic inequality).** By (S3), pick $f_n^* \in \mathcal H_n$ with $\lVert f_n^* - f_0\rVert \to 0$; then $Q_{K_n}(f_n^*) \le \lVert f_n^* - f_0\rVert^2 \to 0$. Now

$$Q_{K_n}(\hat f) \ \le\ Q_n(\hat f) + R_n \ \le\ Q_n(f_n^*) + \eta_n + R_n \ \le\ Q_{K_n}(f_n^*) + 2R_n + \eta_n \ \to_p\ 0.$$

**Step 4.** Fix $\varepsilon > 0$. For $n \ge n_0(\varepsilon)$, by (6.1) and $\hat f \in \mathcal H$,

$$P(\lVert\hat f - f_0\rVert \ge \varepsilon) \ \le\ P\bigl(Q_{K_n}(\hat f) \ge \omega(\varepsilon)/4\bigr) \ \to\ 0. \qquad\blacksquare$$

**Lemma 4 (approximation within a Lipschitz ball): (S3) holds in two settings.**

(a) **One regressor, compact support $[x_{\mathrm{lo}}, x_{\mathrm{hi}}]$, operators $+$, $-$, $\times$, $\max$.** Let $\mathcal H := \{f : \lVert f\rVert_\infty \le A,\ \mathrm{Lip}(f) \le \Lambda_0\}$ and $f_0 \in \mathcal H$. For $k \ge 1$, the piecewise-linear interpolant $I_kf_0$ of $f_0$ at $k + 1$ equally spaced knots is

$$I_kf_0(x) = a + bx + \sum_{j=1}^{k-1}c_j\max(x - \kappa_j, 0),$$

a tree with $5 + 8(k-1) \le 8k$ nodes: five for $a + bx$ and eight for each hinge. Its constants satisfy $\lvert b\rvert \le \Lambda_0$, $\lvert c_j\rvert \le 2\Lambda_0$, $\lvert\kappa_j\rvert \le \bar x := \max(\lvert x_{\mathrm{lo}}\rvert, \lvert x_{\mathrm{hi}}\rvert)$ and $\lvert a\rvert \le A + \Lambda_0\bar x$, so $I_kf_0 \in \mathcal F_{8k}$ as soon as $C \ge \max(2\Lambda_0,\ A + \Lambda_0\bar x,\ \bar x)$. It lies in $\mathcal H$: its values are convex combinations of values of $f_0$, and its slopes are difference quotients of $f_0$, so it is $\Lambda_0$-Lipschitz on each subinterval and, being continuous, on the whole support. And $\lVert I_kf_0 - f_0\rVert_\infty \le \Lambda_0(x_{\mathrm{hi}} - x_{\mathrm{lo}})/(2k)$: on a subinterval of width $h := (x_{\mathrm{hi}} - x_{\mathrm{lo}})/k$, at the point $x = \lambda x_j + (1 - \lambda)x_{j+1}$ the error is $\lvert\lambda(f_0(x) - f_0(x_j)) + (1-\lambda)(f_0(x) - f_0(x_{j+1}))\rvert \le 2\lambda(1-\lambda)\Lambda_0h \le \Lambda_0h/2$. With $L \ge 8$ nodes, $k = \lfloor (L+3)/8\rfloor \ge (L-4)/8$ subintervals are allowed, so $\inf_{\mathcal F_L \cap \mathcal H}\lVert f - f_0\rVert \le 4\Lambda_0(x_{\mathrm{hi}} - x_{\mathrm{lo}})/(L-4) \le 8\Lambda_0(x_{\mathrm{hi}} - x_{\mathrm{lo}})/L \to 0$.

(b) **Any number of regressors, support $[0,1]^d$, operators $+$, $-$, $\times$.** Let $\mathcal H := \{f : \lVert f\rVert_\infty \le A,\ f \text{ is } \Lambda_0\text{-Lipschitz in each coordinate}\}$ and $f_0 \in \mathcal H$. The Bernstein polynomial

$$B_kf_0(x) = \sum_{j \in \{0, \dots, k\}^d} f_0(j/k)\prod_{i=1}^d\binom{k}{j_i}x_i^{j_i}(1 - x_i)^{k - j_i}$$

satisfies: (i) $\lVert B_kf_0\rVert_\infty \le \lVert f_0\rVert_\infty$, as $B_k$ is positive and reproduces constants; (ii) $B_kf_0$ is $\Lambda_0$-Lipschitz in each coordinate, because the one-dimensional Bernstein operator preserves Lipschitz constants ([Brown, Elliott & Paget 1987](https://doi.org/10.1016/0021-9045(87)90087-6)), the $d$ one-dimensional operators commute, and each is a positive operator in its own variable that reproduces constants, so it does not increase the Lipschitz constant in any other variable; (iii) $\lVert B_kf_0 - f_0\rVert_\infty \to 0$ as $k \to \infty$ (Lorentz 1953, Ch. 2; a coordinatewise telescoping of the one-dimensional bound $\Lambda_0E\lvert S/k - x\rvert \le \Lambda_0/(2\sqrt k)$, $S \sim \mathrm{Bin}(k, x)$, gives at most $d\Lambda_0/(2\sqrt k)$). So $B_kf_0 \in \mathcal H$. It is a polynomial with $(k+1)^d$ terms, each a product of $d$ factors of degree at most $k$ times a coefficient $f_0(j/k)\prod_i\binom{k}{j_i}$; writing each binomial coefficient, which is at most $2^k$, as a product of $O(k)$ factors in $[1, C]$ and each value $f_0(j/k) \in [-A, A]$ as a constant, which needs $C \ge \max(A, 1)$ with $C > 1$ (the constant $1$ in $1 - x_i$ must also be admissible), $B_kf_0$ is a tree with $O(d\,k^{d+1})$ nodes. Hence $\inf_{\mathcal F_L \cap \mathcal H}\lVert f - f_0\rVert \to 0$ as $L \to \infty$. $\blacksquare$

**Remarks.**
- **Compactness of $\mathcal H$.** In both settings $\mathcal H$ is a bounded equicontinuous family on a compact set, so it is compact in the sup norm (Arzelà–Ascoli), hence in $L^2(P_X)$; (S1) holds. The bounded-difference part of (S5) holds with $M = 2A$.
- **Unbounded support** *(beyond the paper)*. For the lognormal designs, take $\mathcal H := \{f : \lvert f(x)\rvert \le A(1 + \lVert x\rVert)^{\beta},\ \text{coordinatewise } \Lambda_0\text{-Lipschitz}\}$ with $E(1 + \lVert X\rVert)^{2\beta} < \infty$. It is compact in $L^2(P_X)$: a sequence has a subsequence converging uniformly on every ball (Arzelà–Ascoli with a diagonal argument), and the tails contribute at most $4A^2E[(1 + \lVert X\rVert)^{2\beta}\mathbf 1\{\lVert X\rVert > R\}] \to 0$ uniformly. Two things are then not done: the approximants must respect the growth envelope (polynomials do not; clipping with $\max$ and $\min$ does, at the cost of nodes), and the bounded-difference condition in (S5) fails, so Lemma 3(c) needs a version with an unbounded envelope. Both look routine; neither is written out.
- **The operator `max`.** The Phase 4 ablation showed that dropping `max` did not help selection. Lemma 4(a) gives a separate reason to keep it: with bounded constants, `max` is what makes one-regressor formulas a free-knot spline sieve.
- **The Lipschitz constraint.** (S1) restricts the candidates to $\mathcal H$. The code does not enforce it; Theorem 3(b) says what would be needed for consistency when the law is not a short formula: a bound on the slope of candidate formulas over the support, checked on a grid.

**Proposition 3.3 (rates reduce to a modulus on the sieve).** Under (S1)–(S6), with $\hat f$ and $\eta_n$ as in Theorem 3(b), define the sieve modulus

$$\omega_n(\varepsilon) := \inf\{\lVert\Pi_{K_n}T(f - f_0)\rVert^2 : f \in \mathcal H_n,\ \lVert f - f_0\rVert \ge \varepsilon\},$$

nondecreasing in $\varepsilon$ (with $\inf\emptyset := +\infty$), and its generalized inverse $\omega_n^{-1}(q) := \sup\{\varepsilon : \omega_n(\varepsilon) \le q\}$. Then

$$\lVert\hat f - f_0\rVert \ \le\ \omega_n^{-1}\bigl(Q_{K_n}(\hat f)\bigr), \qquad Q_{K_n}(\hat f) \ \le\ \inf_{f \in \mathcal H_n}\lVert f - f_0\rVert^2 + 2R_n + \eta_n,$$

where, with probability at least $1 - e^{-t}$, $R_n \le (\lVert\bar u\rVert + \Delta_n(t))(2M + \lVert\bar u\rVert + \Delta_n(t))$, with $\lVert\bar u\rVert = O_p(\zeta_n/\sqrt n)$ and $\Delta_n(t)$ as in Step 2.

*Proof.* If $\lVert\hat f - f_0\rVert = \varepsilon$, then $\omega_n(\varepsilon) \le Q_{K_n}(\hat f)$ by definition, so $\varepsilon \le \omega_n^{-1}(Q_{K_n}(\hat f))$. The second bound is Step 3. $\blacksquare$

- **What is known.** Let the sieve be linear, $\mathcal H_n \subseteq V_n$ with $V_n$ a linear space, and let $\tau_n := \sup_{h \in V_n,\ h \ne 0}\lVert h\rVert/\lVert\Pi_{K_n}Th\rVert$, the sieve measure of ill-posedness of Chen & Pouzo (2012) with $\Pi_{K_n}T$ in place of $T$. ($\mathcal H_n - f_0$ itself is bounded under (S1), so $\omega_n$ is not exactly quadratic; the argument goes through $V_n$.) For every $f \in \mathcal H_n$, $\hat f - f \in V_n$, so $\lVert\hat f - f_0\rVert \le (1 + \tau_n)\lVert f - f_0\rVert + \tau_n\sqrt{Q_{K_n}(\hat f)}$, and the second bound gives $\lVert\hat f - f_0\rVert \le (1 + 2\tau_n)\inf_{f \in \mathcal H_n}\lVert f - f_0\rVert + \tau_n\sqrt{2R_n + \eta_n}$: their rate except for the square root on the deviation term. The square root comes from bounding $Q_n - Q_{K_n}$ by $R_n$, not from the modulus. Since $\lvert\sqrt{Q_n(f)} - \sqrt{Q_{K_n}(f)}\rvert \le \lVert\bar u + D_n(f)\rVert \le b_n := \lVert\bar u\rVert + \sup_{\mathcal H_n}\lVert D_n\rVert$ on $\mathcal H_n$, the near-minimization gives $\sqrt{Q_{K_n}(\hat f)} \le \inf_{f \in \mathcal H_n}\lVert f - f_0\rVert + 2b_n + \sqrt{\eta_n}$, hence $\lVert\hat f - f_0\rVert \le (1 + 2\tau_n)\inf_{f \in \mathcal H_n}\lVert f - f_0\rVert + \tau_n(2b_n + \sqrt{\eta_n})$, with $b_n \le \lVert\bar u\rVert + \Delta_n(t)$ with probability at least $1 - e^{-t}$.
- **What is open** *(beyond the paper)*. $\mathcal F_{L_n} - f_0$ is not a linear space: for instance $\{x^\theta : \theta \in [-C, C]\}$ spans an infinite-dimensional space. So $\omega_n(\varepsilon)$ can fall below any quadratic $\varepsilon^2/\tau_n^2$, and the ratio $\lVert f - f_0\rVert/\lVert T(f - f_0)\rVert$ is not bounded on the sieve. Bounding $\omega_n$ for formula sieves is the open rate problem. In the well-specified case the rate is parametric (Corollary 1.1).

---

## 7. What the Monte Carlo says about the theory

| Prediction | Result | Evidence (README §12) |
|---|---|---|
| Consistent selection needs $\kappa_n \to \infty$; AIC is not selection-consistent | Theorem 1, Remark 2 | BIC > HQIC > AIC in Phases 2 and 4 (55% / 48% / 30% pooled) |
| Selection works for any generator that covers the truth | Theorem 1, Remark 3 | Plain-PySR front + MMSC recovers the law as often as the IV fronts; recovery given coverage 75–94% across the candidate sets |
| Wrong formulas lose when the margin $n\delta_s/\sigma^2 - (p_0 - p_s)\kappa_n$ is positive, up to deviation terms | Theorem 2 (I) | Spearman 0.57 across 32 cells; 76% vs. 26% recovery given coverage |
| Long contrived formulas need a per-node penalty | Theorem 2 (II) and Corollary 2.2, as a direction only: the weight the bound asks for ($w \approx 5.8$) is about ten times the empirical one, and the same-size near-duplicates that $w$ fixed in the data fall under neither channel (§4, "Reading Theorem 2") | BIC + structure 64% vs. BIC 55%; in the strong-endogeneity cells 98% at $n = 5000$ (50 seeds) vs. 82–92% with BIC, and for the power law 83–92% from $n = 10\,000$ (12 seeds) vs. 75–92% |
| Discrete instruments: formulas with $\ge J$ constants can zero the criterion | Proposition 4 | D4: a wrong four-term formula sets the criterion to $10^{-33}$–$10^{-32}$ for three of the four laws while 0.1–0.4 sd from $f_0$ ([experiments/phase5/discrete.md](experiments/phase5/discrete.md)) |
| Cross-fitting is not selection-consistent for the minimal tree | Theorem 1, Remark 4 | Cross-fitted criterion 28% |
| More candidates bring more wrong formulas that outscore the truth: the pool's size is a cost (the union over candidates in channel (II)) | Theorem 2 (II); Corollary 2.3 | README §12.6: an eight-fold search budget raises coverage from 25% to 55% and the wrong formulas that outscore the truth from 2.1 to 3.8 per run, so that recovery rises only from 11% to 28%; with the templates in the pool (full coverage) the larger pool adds beaters (2.5 to 4.2) and no recovery (35% and 34%) |
| Split-sample intervals and AR sets have nominal coverage | Theorem 1 (iii) | §7.1 |
| Candidates from an independent sample reduce the beaters | Corollary 2.3 | §7.1 |
| The formula confidence set contains the true form with probability $\ge 95\%$, and the diagnostic flags the weak instrument | Proposition 5 | §7.1 |
| A weight estimated from each candidate's residuals scores a badly fitting formula leniently; a weight common to all candidates does not | Proposition 1.2, Remark 3; Theorem 1, Remark 5 | §7.1 |

### 7.1 Simulations written for this phase

The first three reuse the Phase 4 Pareto fronts, so no new searches were needed; the selections are those of the pilot-weight statistic of §0. Scripts: `experiments/phase5_inference.py`, `experiments/phase5_split.py`, `experiments/phase5_identification.py`, `experiments/phase5_report.py`; full tables in [experiments/phase5/summary.md](experiments/phase5/summary.md). The fourth compares the versions of the statistic (`experiments/phase8_commonscale.py`, `experiments/phase8_hetero.py`).

**Theorem 1 (iii): inference after selection.** For each of 629 of the 630 Phase 4 breadth runs ($n = 2000$; one run is excluded because a fresh-sample refit failed numerically), two trees: the law's own form (oracle), and the formula that the pooled candidates with BIC + structure selected on the Phase 4 sample $A$, when it has the true form (selected; 302 runs). Each tree is estimated by two-step efficient GMM, with its own weight, on 10 fresh samples $B$, independent of $A$, and on $A$ itself. Nominal 95% intervals; 10,241 fits: 6,290 oracle fits and 3,020 selected-tree fits on fresh samples, 629 and 302 on $A$.

| | Constants | $f$ at the median | Elasticity | $J$ rejects (5%) | AR covers |
|---|---|---|---|---|---|
| D1–D4, oracle, fresh $B$ | 92–95% | 93–94% | 92–96% | 4–6% | 93–97% |
| D1–D4, selected tree, fresh $B$ | 91–94% | 93–94% | 91–94% | 4–6% | 93–97% |
| D1–D4, selected tree, **same sample $A$** | 87% / 89% / 85% / 93% | 88–93% | 88–96% | 0–3% | 97% |
| D5 (weak $Z$), oracle, fresh $B$ | **71%** | **63%** | **61%** | 9% | **96%** |
| D5 (weak $Z$), selected tree (45 runs), fresh $B$ | **65%** | 78% | 50% | 15% | **96%** |

- On independent samples the intervals, the $J$ test and the AR sets behave as Theorem 1(iii) says, for the selected tree as for the oracle. The standard errors are calibrated: in D1–D4 the standard deviation of $\hat\theta - \theta_0$ across the fresh samples is 0.90–0.99 times the mean reported standard error.
- **Same-sample inference after selection is distorted**: on $A$, the selected tree's intervals cover the constants in 87% (D1), 89% (D2) and 85% (D3) of cases, against 90–95% for the oracle on the same samples. This is the Leeb–Pötscher effect that splitting removes.
- **Weak instruments** (D5): Wald intervals for the oracle tree cover the constants 71% of the time, the function at the median 63%, the elasticity 61%, and the $J$ test over-rejects (9%). The AR set at the true constants covers 96%. The same holds for the 45 D5 runs whose selected formula has the true form (65% and 96%). That is the "without (A5)(c)" clause of Theorem 1(iii): AR inference survives weak identification of the constants, Wald inference does not.
- (A5)(a) held for 295 of the 302 selected trees (98%), which had a unique set of constants reproducing $f_0$; the seven exceptions are log-law formulas built with `max`, in D1 and D3.

**Corollary 2.3: candidates from one sample, selection on another.** D1 strong setting ($\pi = 0.7$, $\rho = 1.2$), the $n$-scaling fronts at $n = 1000$ (plain + one-step + distilled, 12 seeds). Three selections of the same candidates: same-sample at $n = 1000$ (as in Phase 4); split, selecting on 5 fresh samples of $n = 1000$ each; and, as the full-sample reference, same-sample selection at $n = 2000$ on fronts generated at $n = 2000$.

| Law, set | Rule | Same-sample, $n = 1000$ | Split, $1000 + 1000$ | Same-sample, $n = 2000$ | Beaters per run: same 1000 / split / same 2000 |
|---|---|---|---|---|---|
| $2x^{0.7}$, pooled | BIC | 42% | 65% | 50% | 2.25 / 0.80 / 1.00 |
| $2x^{0.7}$, pooled | BIC + structure | 58% | 83% | **92%** | |
| $2x^{0.7}$, distilled | BIC | 58% | 82% | 75% | 0.58 / 0.22 / 0.58 |
| $2x^{0.7}$, distilled | BIC + structure | 83% | 88% | **100%** | |
| $1 + 2\log x$, pooled | BIC | 67% | 72% | 92% | 0.33 / 0.23 / 0.17 |
| $1 + 2\log x$, pooled | BIC + structure | 83% | **93%** | 92% | |
| $1 + 2\log x$, distilled | BIC | 92% | 87% | 83% | 0.00 / 0.03 / 0.08 |
| $1 + 2\log x$, distilled | BIC + structure | 100% | 90% | 83% | |

- **The mechanism is real.** Wrong candidates that beat the true form become rarer when they were not fitted to the selection sample's noise: 2.25 → 0.80 per run for the power law and 0.33 → 0.23 for the log law with the pooled candidates, fewer for the power law even than same-sample selection at $n = 2000$. At equal selection size, recovery changes by $-10$ to $+25$ points across the eight rows (median $+7.5$): it rises by 23–25 points in three of the four power-law rows and falls by 5–10 points for the distilled log-law candidates, which same-sample selection already recovered in 92–100% of runs.
- **But it is not the best use of the data where recovery is hardest.** With the structure term, same-sample selection on the full $n = 2000$ beats split selection for the power law (92% vs. 83% pooled, 100% vs. 88% distilled) and not for the log law (92% vs. 93%, 83% vs. 90%). Halving the selection sample halves $n\delta_s$ in condition (I), and the failures that remain in the power-law cells are separation failures, which splitting makes worse. With BIC alone, split and full-sample selection are mixed (65% vs. 50% and 82% vs. 75% for the power law; 72% vs. 92% and 87% vs. 83% for the log law). Each cell has 12 candidate sets, so the split figures (60 selections) are not 60 independent trials, and differences of this size are within sampling error.

**Proposition 5: the identification diagnostic.** `identification_report` was run on every Phase 4 breadth run, with the pooled candidates and the formula selected from them by BIC + structure with the pilot-weight statistic (630 runs after the 50-seed extension of README §11; $\tau = 0.2$; `experiments/phase5_identification.py`).

| | Runs | Flagged (weakly identified or rejected) | Of which rejected | True form in the confidence set |
|---|---|---|---|---|
| D5 weak instrument, all runs | 250 | **97%** | 11% | 99% (103 of the 104 runs with the true form a candidate) |
| D1–D4, selection recovered the form | 258 | 7% | 1% | 100% (257 of 258) |
| D1–D4, statistical failure (true form a candidate, lost) | 42 | 24% | 5% | 95% (40 of 42) |
| D1–D4, search failure (true form not a candidate) | 80 | 49% | 5% | – |

- **Coverage, Proposition 5(a):** across the 404 runs in which the true form was a candidate, it is in the confidence set in 400 (99%; nominal $\ge 95\%$).
- **The weak instrument is caught in 243 of 250 runs, not in all.** In D5 the median first-stage $F$ is 3, 87% of the candidates are not rejected, and the farthest member of the set differs from the selected formula by 0.9 sd (median). 86% of the runs are "weakly identified", with the formulas the data also allow listed, 11% "rejected" and 3% "identified": in those seven runs every candidate the data do not reject lies within $\tau$ of the selected formula. By outcome: 40 of the 45 D5 runs that recovered the form are flagged, 57 of the 59 statistical failures and all 146 search failures.
- **False alarms:** 7% of the strong-instrument runs whose selection was right (18 of 258; 95% interval 4–11%; 16 weakly identified, 2 rejected), above the 5% of the AR level, which bounds the "rejected" verdicts only. At $\tau = 0.1$ it would be 17%, with 48% of the statistical failures caught instead of 24%; at $\tau = 0.3$, 5% and 14%, with 94% of the D5 runs flagged. The full trade-off is in [experiments/phase5/summary.md](experiments/phase5/summary.md).
- **Statistical failures, Proposition 5(b):** the true form was in the confidence set in 40 of the 42 in D1–D4 (and in 58 of the 59 in D5); the diagnostic reports it as a different formula in 24%. In 31 of the 32 unflagged ones the selected formula is a near-duplicate within $0.2$ sd of the truth, Theorem 2's channel (II): the function is identified, only the tree is not minimal.
- **Search failures:** 49% flagged (5% rejected outright), because the candidates that fit the moments disagree among themselves. The other 41, of which 25 have the kink law and 25 are in D3, pass as "identified": the wrong formula fits the moments and the other candidates agree with it. No diagnostic computed from the candidates can detect that case.
- **Discrete instrument (D4):** 37% of runs are "weakly identified" despite $F \approx 640$. With $K = 4$ moments the S test has little power, and the set contains formulas up to 0.13 sd away (median): Proposition 4 in the data.

**Remark 5 to Theorem 1, Proposition 1.2 and Theorem 2: the versions of the statistic on the same candidates.** The 1,050 saved Phase 4 runs with $n \le 10{,}000$ were rescored, with no new searches ([experiments/phase8/summary.md](experiments/phase8/summary.md), `experiments/phase8_commonscale.py`). The same candidates are ranked under five statistics: the two-step statistic of §0; the common scale with the true error variance, which is the statistic of Setting (F) up to the sample orthonormalization of Corollary 2.5; the common scale with the residual mean square of the sieve-2SLS curve, a feasible scale that depends on no candidate; an own-scale statistic $n\hat Q_s/s_s^2$ with the candidate's own residual mean square; and the pilot-weight statistic of §0, which the code selects with (a single criterion, so Theorem 1 applies under the condition of Remark 5). The pilot-weight column agrees with the selections of `phase4/analysis.jsonl`, computed separately from the same fronts, in all 9,992 comparisons. Recovery with pooled candidates and BIC + structure ($w = 0.5$):

| Runs | Two-step | Common scale, true $\sigma_u^2$ | Common scale, sieve $\hat\sigma^2$ | Own scale | Pilot robust weight (the code) |
|---|---|---|---|---|---|
| Balanced grid, $n \le 5000$ (456) | 60% | 65% | 64% | 56% | 64% |
| wrong formulas that outscore the truth, per run | 3.3 | 2.7 | 2.9 | 3.5 | 3.0 |
| D1–D4, breadth grid (380) | 68% | 69% | 69% | 65% | 68% |
| D1 strong setting, $n \le 10{,}000$ (324) | 85% | 94% | 94% | 89% | 89% |
| power law, $n = 1000$ (50) | 50% | 80% | 80% | 66% | 76% |
| power law, $n = 2000$ (50) | 74% | 96% | 96% | 88% | 88% |
| D5 weak instrument (250) | 0% | 17% | 16% | 0% | 18% |
| D5, log law (50) | 2% | 66% | 64% | 2% | 66% |

- **Where separation is strong the statistics agree** (D1–D4 breadth: 10 runs won, 5 lost by the feasible common scale, $p = 0.30$). **Where it is weak the common scale recovers more**: 31 runs won and 3 lost in the strong-endogeneity cells ($p < 0.001$), 34 won and 14 lost on the balanced grid ($p = 0.006$).
- **Mechanism (remark 3 after Proposition 1.2).** The runs the common scale wins are those where the two-step statistic chose the simpler wrong formula $x + c$. Its residuals are large, they enter its own weight, and its $J$ is divided by roughly its residual variance over the error variance. So part of what §7 files under channel (I), weak separation, is a property of the statistic. The own-scale statistic does no better than the two-step one, so the loss comes from letting each candidate set its own scale, not from the robust form of the weight.
- **Pilot robust weight.** Robust in form but common to all candidates, it recovers what the common scale recovers on the balanced grid (64%; 34 won, 14 lost against the two-step statistic, $p = 0.006$) and under the weak instrument (18%; 44 won, none lost), ties with the two-step statistic in D1–D4 (12 won, 11 lost), and stands between the two in the strong-endogeneity cells (89%; 28 won, 16 lost, $p = 0.10$): a $K \times K$ weight estimated from the data is noisier than one scalar, and with homoskedastic errors nothing is gained in return.
- **Weak instrument.** Under the two-step statistic the D5 pick has one constant in 47 of 50 log-law runs; under the common scale and the pilot weight the log form is selected in 64–66% of runs and the power form in 18–24%. The constants are not identified (README §12.3). A 0–2% recovery under D5 with the two-step statistic therefore mixes the weak instrument with a statistic that has little power against simple wrong formulas.
- **Conditionally heteroskedastic errors.** The designs above have errors whose variance hardly depends on the instrument, the case in which a scalar common scale is efficient. A further design makes it depend on it (`experiments/phase8_hetero.py`, [experiments/phase8/hetero.md](experiments/phase8/hetero.md)): D1 in the strong-endogeneity setting with the error multiplied by $\exp(hZ - h^2)$, so that the error variance at $Z = 1$ is $e^{4h}$ times that at $Z = -1$ (7.4 for $h = 0.5$, 55 for $h = 1$); power and log laws, $n = 1000$ and 2000, 30 seeds, 360 new searches with plain, distilled and library candidates pooled. Recovery with BIC + structure, 120 runs per row:

  | $h$ | Two-step | Common scale, true $\sigma_u^2$ | Common scale, sieve $\hat\sigma^2$ | Own scale | Pilot robust weight (the code) |
  |---|---|---|---|---|---|
  | 0 | 80% | 92% | 92% | 87% | 85% |
  | 0.5 | 87% | 70% | 73% | 61% | 88% |
  | 1 | 89% | 41% | 43% | 28% | 82% |
  | wrong formulas that outscore the truth under BIC, per run, at $h = 1$ | 0.54 | 5.24 | 4.17 | 6.73 | 1.15 |
  | median error of the pick at $h = 1$ (sd) | 0.012 | 0.211 | 0.197 | 0.313 | 0.020 |

  The scalar scales, the true variance included, fail under heteroskedasticity, and the two robust weights do not. Paired, the pilot weight against the two-step statistic wins 26 runs and loses 26 over the 360 (14 / 8 at $h = 0$, 7 / 5 at $h = 0.5$, 5 / 13 at $h = 1$, $p = 0.10$); against the common scale with the sieve variance it wins 2 and loses 11 at $h = 0$ ($p = 0.02$), 19 and 1 at $h = 0.5$, 49 and 2 at $h = 1$.
- **What the comparison supports.** A weight that does not depend on the candidate removes the lenient scoring of remark 3 after Proposition 1.2, and a robust form protects against heteroskedasticity; the pilot weight has both properties and is the only one of the five statistics that fails in neither setting. It is not uniformly best: the common scale is ahead under homoskedastic errors, and the two-step statistic at $h = 1$.
- **What moved against the method with the pilot weight.** The diagnostic above flags 97% of the weak-instrument runs and 7% of the correct strong-instrument selections, against 100% and 4% when the selection used the two-step statistic. In the strong-endogeneity cells at $n = 10{,}000$ the pilot weight with the structure term recovers the power law in 83% of runs and the log law in 92%, against 100% under the two-step and common-scale statistics (table above for $n \le 10{,}000$; README §12.3 for the larger samples, where a near-duplicate of the power law still wins in one run of twelve). On synthetic Engel data with a planted Working–Leser line the pilot weight selects a near-duplicate within 0.10 sd of the line, where the two-step statistic selected the line (README §12.5).
- **The event of the reading of Theorem 2, measured.** The remark after Corollary 2.5 gives the finite-sample bound for the pilot weight on the event $\lambda_-\Omega_*^{-1} \preceq \hat\Omega^{-1} \preceq \lambda_+\Omega_*^{-1}$ with constants fixed in advance, and a useful bound needs them near one. For each of the 360 runs of the heteroskedastic design the tightest constants were computed, the extreme eigenvalues of $\Omega_*^{1/2}\hat\Omega^{-1}\Omega_*^{1/2}$ (`experiments/phase8_sandwich.py`, [experiments/phase8/sandwich.md](experiments/phase8/sandwich.md); the data are regenerated from the seeds, with no search): $\hat\Omega$ from the run's own pilot residuals, $\Omega_*$ the limit of Remark 5 to Theorem 1 computed on a sample of $10^6$ draws with the sieve of the run's dimension, and a fixed bounded spline basis with population knots in place of the code's sample knots. Median of $\lambda_-$ / median of $\lambda_+$ / median of $\lambda_+/\lambda_-$, 120 runs per row:

  | $h$ | Second moment of the instruments against the identity (the sandwich of Corollary 2.5) | Robust weight with the true errors, against $E[bb'u^2]$ | Pilot weight against its limit $\Omega_*$ |
  |---|---|---|---|
  | 0 | 0.78 / 1.85 / 2.4 | 0.73 / 2.62 / 3.7 | 0.63 / 5.34 / 9.7 |
  | 0.5 | 0.78 / 1.85 / 2.4 | 0.71 / 3.19 / 4.7 | 0.27 / 6.21 / 25.1 |
  | 1 | 0.78 / 1.85 / 2.4 | 0.73 / 3.42 / 5.5 | 0.12 / 13.90 / 161.0 |

  In no run do both constants of the pilot weight lie between $2/3$ and $3/2$. The common cause is that spline instruments have boundary columns that few observations populate, so a $K \times K$ weighted second-moment matrix has poorly determined directions at $n = 1000$ and 2000; the pilot's residuals add to it, and for the power law the limit $\Omega_*$ is itself not the efficient weight (its smallest eigenvalue relative to $\Omega$ is between 0.13 and 0.88 at $h = 0$, depending on the sieve dimension chosen). At these sample sizes the bound therefore certifies nothing for the pilot weight, and the two channels of Theorem 2 are a qualitative reading of the failures. Consistency (Theorem 1, Remark 5) needs only that the eigenvalues of $\hat\Omega$ stay bounded and bounded away from zero, and is unaffected.
- **Limits.** The pilot is one choice, a sieve-2SLS curve with a cross-validated number of terms; it was not varied, and the condition of Remark 5 is assumed for it. The heteroskedastic design is one design with two laws and two sample sizes. The sieve scale is 0.57 to 2.26 times the error variance across runs (5%–95%; median 1.02). Runs with $n > 10{,}000$ were not rescored under the five statistics, and the experiments of Phases 2–3 were not rerun: they use the two-step statistic with BIC and no structure term.

The Monte Carlo evidence for the rest of the table is in README §12.3.

## 8. Next steps

**For the paper.**
1. A human reading of the proofs before submission. The third pass (§9) was by fresh-context referees, which is not the same thing; it is no longer a blocker.
2. Done (2026-10-02): the headline cells of the Monte Carlo have 50 seeds (README §12.3), and the search-budget and template experiment is in README §12.6.

**Beyond the paper** (stated there as open problems):
1. **Theorem 2:** an estimated weight with its estimation error (Proposition 2.4 plus a concentration bound for $\hat\Omega$ that involves the pilot fit), which is the case of the pilot-weight statistic the code selects with. The constants measured in §7.1 (median ratio $\lambda_+/\lambda_-$ of 9.7 or more for the pilot weight at $n = 1000$ and 2000, and 2.4 for the second moment of the spline instruments alone) show that such a bound would have to be for larger $n$ or for better-conditioned instruments to certify anything. Also open: the exact kernel criterion (degenerate U-processes). The error condition (F2) also excludes designs with unbounded conditional variance. With it, **Theorem 1, Remark 5:** the fixed-dimension convergence of the sieve pilot with sample-quantile knots, not verified here.
2. **Theorem 3(b):** unbounded supports (envelope-respecting approximants; Lemma 3(c) with an unbounded envelope); then the modulus $\omega_n$ for specific formula sieves (Proposition 3.3).
3. **Conjecture 4(c):** a design family of dimension $\ge J - p_s$ for which the regular-value condition can be verified.
4. **Theorem 1(iii)**, uniformity: the result is pointwise; a uniform version over designs with $\delta_s \ge \underline\delta$ would follow from Theorem 2 with explicit $n$.

## 9. Review log (second pass)

Every statement and proof of the first pass was re-derived. Findings, and what changed:

1. **Parameter sets were not compact where a formula can be undefined** (e.g. $\log(x - c)$ near the support). $\Theta_s$ is now a closed subset of the cube on which the formula is finite and (A3) holds. Lemma 1 and everything after it need this.
2. **The penalty gap $\pi_s$ of Theorem 2 was ambiguous** when several minimal true trees have different sizes, since which one the candidate set contains is data-dependent. It is now defined against the minimal true tree with the largest penalty, the worst case.
3. **The chaining step (old Lemma 3(d)) carried an unspecified absolute constant $C_0$**, and its failure probability was not justified in detail. Replaced by a projection bound: $W_s \le \lVert P_{V_s}Z\rVert$ with $V_s$ the span of the localized directions, controlled by the same quadratic-form inequality as $\lVert Z\rVert^2$. Theorem 2 now has explicit constants and probability $1 - 5e^{-t}$; Corollary 2.2's condition on $w$ is explicit.
4. **"Lower-order terms" in the reading of Theorem 2 was wrong.** The deviation term $d_t^2$ is of order $\log n$, the same as $\kappa_n = \ln n$. The reading now says so, and separates the population margin (what Phase 4 computed) from the finite-sample condition.
5. **The AIC remark stated a limit without hypotheses.** It now gives the nested-$\chi^2$ argument and the regularity it needs.
6. **Theorem 3(b) was a sketch.** It is now proved directly (Steps 1–4), without the Chen–Pouzo machinery, with the compactness, identification, approximation, instrument and growth conditions (S1)–(S6) stated. The approximation condition is verified for one regressor with `max` (hinge splines) and for any number of regressors with $+$, $-$, $\times$ (Bernstein polynomials, which preserve the Lipschitz ball); the first pass only had the one-regressor case.
7. **Rates were listed as open without saying what is and is not known.** Corollary 1.1 (parametric rate in the well-specified case) and Proposition 3.3 (reduction to a sieve modulus) were added; bounding the modulus for formula sieves remains open, and the obstruction is stated.
8. **The code's criterion was not covered**: Theorem 2 assumed population-orthonormal instruments. Proposition 2.4 and Corollary 2.5 extend it to the sample-orthonormalized criterion and an estimated scale, with explicit perturbation terms; a remark gives the substitution rule for general weights and for the Nyström kernel criterion.
9. **(F3) was presented as a mild condition.** It needs a bounded class, which the lognormal designs violate; the text now says it is an idealization that holds after truncation.
10. **Proposition 4(c)** was a sketch with the hypothesis implicit. It is now a conjecture with the transversality hypothesis stated, and with the reason it cannot be made automatic (the design family needs dimension $\ge J - p_s$).
11. **Two claims of Theorem 1(iii) and Corollary 2.3 were untested.** The simulations in §7.1 test them on the saved Phase 4 fronts.

Checked and unchanged: Lemma 1, Lemma 2, Theorem 1(i)–(iii), Proposition 2.1 (algebra re-derived), Lemma 3(a)–(c) (constants re-derived: the matrix Bernstein solution, the quadratic-form bound, the covering count and McDiarmid's constant), Proposition 4(a)–(b), Theorem 3(a), the tree-count bound $\log\lvert\mathcal S_L\rvert \le L\log(3m) + \log 2$.

### Third pass (2026-10-01): two fresh-context referees

Two separate reviewers, model instances with no memory of writing the document, read the proofs cold, one for §0–§3 and one for §4–§7, with instructions to recompute every constant. Their verdict: the theorem statements and proofs stand (Lemmas 1–4, Theorems 1–3, Proposition 2.1, Lemma 3 with all constants, Propositions 2.4, 3.3 and 4, and the §7 figures against README §12 and the experiment summaries); the errors were in Proposition 5 and in informal readings. Findings, most severe first, and what changed:

1. **Proposition 5(a) with the sample envelope** (error). The proof took $\theta_0$ to be feasible, which the data-dependent envelope $\max_i\lvert f_s(X_i;\theta)\rvert \le 3\max_i\lvert y_i\rvert$ does not guarantee under (A1) alone (an error that offsets the law where it is largest violates it). The proposition is now stated for $\Theta_s$; the enveloped version needs condition (E), stated with when it holds.
2. **Proposition 5(b)** (error). It read as a conditional probability; (a) gives a joint bound. Now stated as $P(E \cap \{s_0 \notin \mathcal C_\alpha\}) \le \alpha + o(1)$ with the conditional bound $(\alpha + o(1))/P(E)$ made explicit; the second claim is now asymptotic.
3. **Proposition 5(c), one step** (error). $B_n = O_p(1)$ was justified by the envelope, but $\max_i y_i^2$ is not $O_p(1)$. Now bounded by (A3); the envelope is not needed for (c).
4. **The winsorized weight** (gap). "Holds up to that share" was not a result. Replaced by the limit $\xi'\Omega^{1/2}\Omega_c^{-1}\Omega^{1/2}\xi$, a size bound, the $t_3$ example (10–15% instead of 5%), and a slowly growing cap $c_n = \max(5, \sqrt{2\ln n})$, now implemented, which makes the statistic exact in the limit and changes nothing at the sample sizes used. Why the centred weight of Hansen, Heaton & Yaron does not address the problem is stated.
5. **Theorem 1(iii)** (gap). The split must not depend on the data, and the generator, $\hat\sigma^2$ and refits must run on $A$ only: now stated. The AR clause is rewritten as pointwise, with (A2$_K$) and (A5)(a) kept.
6. **(A5)(a)** (gap). A singleton zero set excluded sign-symmetric trees such as $(ax)^2$. Now a finite set of interior zeros, with $\theta_{0s}$ the nearest one; Corollary 1.1 and Theorem 1(iii) argue consistency to the set and then locally. The unused second derivative in (A5)(b) was dropped, and Lemma 2(a)'s moment setting is cited where $\hat\Omega$'s consistency needs it.
7. **Reading of Theorem 2, over-parameterized true trees** (error). "$k_s \le p_s$" is false for trees nonlinear in $\theta$ at finite $n$ (with $g(\theta) = (\theta, \theta^2)$ the localized directions span $\mathbb R^2$). Replaced by the exact bound for trees linear in their constants and a first-order bound through the Jacobian span with an $O(z_t^2r_t/\sqrt n)$ remainder.
8. **Corollary 2.2, "Numbers"** (gap). Only the $w = 0$ side was shown. The paragraph now computes the corollary's own side: with $w \approx 5.7$ the leftover term $w\bar\ell_0\log m \approx 79$ certifies nothing at $n = 2000$; $w$ also enters channel (I) against shorter wrong trees; the empirical effect of $w$ is the "neither channel" case. The §7 table row credits the direction only.
9. **Corollary 2.2, step 1** (gap). Tree-specific deviation levels were not licensed by Proposition 2.1 and Theorem 2 as stated. A remark after Proposition 2.1 and a sentence at the end of Theorem 2's proof now allow them.
10. **Corollary 2.5** (gap). The scale event carried no probability, and a candidate-dependent scale is a candidate-dependent weight. Now an explicit assumption with probability $1 - e^{-t}$ (total $1 - 6e^{-t}$), with the candidate-dependent case deferred to the estimated-weight item; the order of $\varepsilon_n(t)$ corrected to $\sqrt{\zeta_K^2\log K/n}$.
11. **Corollary 2.3 remark** (unclear). It was applied to Phase 4, whose candidates came from the selection sample. Rewritten as a counterfactual.
12. **Minor.** §7.1: "10–25 points" is "$-2$ to $+25$, median $+12$"; "every cell except the easiest" is "all three BIC + structure cells". The D4 figures of §5 are now produced by `experiments/phase5_discrete.py` and cited. Lemma 4(a): the sharper interpolation error $\Lambda_0h/2$ and the bound stated for $L \ge 8$. Lemma 4(b): $O(d\,k^{d+1})$ nodes, with $C \ge \max(A, 1)$. (S6) now includes $\hat\sigma^2 = O_p(1)$. $\bar\ell_0$ defined as the maximum size over minimal true trees. The $\chi^2$ calibration of $n\hat Q/\hat\sigma^2$ and of the AIC remark now states its homoskedasticity or efficient-weight condition. Lemma 2(b) states separability and shows continuity. The AR half-width factor is $\sqrt{(\chi^2_{K,1-\alpha} - J)/\chi^2_{1,1-\alpha}}$.

### Fourth pass (2026-10-15): machine check in Lean 4

Fourteen Lean 4 files ([lean/SymbolicIV/](lean/SymbolicIV/), Mathlib v4.35.0) formalize the deterministic content of Lemma 1, Theorem 1, Proposition 2.1, the constants of Lemma 3, the assembly of Theorem 2, Corollaries 2.2 and 2.5, Proposition 2.4, Proposition 4, Theorem 3(a), Theorem 3(b) (Steps 1, 3, 4 and the Step 2 algebra), Lemma 4(a), Proposition 3.3, the event logic and part (c) of Proposition 5, the selected-tree step of Theorem 1(iii), and the tree count. The probabilistic tools absent from Mathlib (matrix Bernstein, Hsu–Kakade–Zhang, McDiarmid, the CLT, Slutsky) enter as named hypotheses, so what is checked is the reasoning from those tools onward. Every file compiles without `sorry` and with only the standard axioms; for each file a second, adversarial agent compared the Lean statement with the statement here and recompiled. Findings, most serious first, and what changed:

1. **Theorem 3(a)** (gap). The statement omitted $\hat\sigma^2 = O_p(1)$, which step 1 of the proof uses to make $\hat\sigma^2\max_s\mathrm{pen}_n(s)/n$ vanish; Theorem 3(b) had it in (S6). Added to the statement and the proof.
2. **Proposition 4(b)** (gap). As stated, with $f_0$ fixed before $r$, the conclusion was vacuous: for $m(f_s(\cdot;\bar\theta) - f_0) \neq 0$ any $r$ below its norm satisfies it. The Lyusternik–Graves argument proves the informative statement, with $r$ determined by the tree, $\bar\theta$ and $\Theta_s$ before $f_0$; restated that way. The downstream use (formulas with $J$ or more constants cannot be excluded by the moments) is unchanged.
3. **Proposition 2.1 (II) and Proposition 2.4** (implicit hypothesis). The step "(II) forces $\pi_s > 0$" needs $d_s^{\mathrm{loc}} \ge 0$, which the supremum over a possibly empty localized set did not guarantee; now stated. Theorem 2's explicit $d^{\mathrm{loc}}_{s,t}$ is nonnegative, so nothing downstream changes.
4. **Theorem 1** (implicit hypotheses). The proof uses $Q_n \ge 0$ and $\mathrm{pen}_n \ge 0$, i.e. $\kappa_n \ge 0$; both now in the statement (both criteria of Lemma 2 are nonnegative; BIC is, HQIC from $n \ge 3$).
5. **Theorem 2, proof** (presentation). Lemma 3(b) and (d) are conditional on the event of (a); the sentence that integrates them, and the convention for $\hat s$ on the search-failure event, are now explicit.
6. **Wording.** (A3) says measurable; Lemma 1(b) uses the continuity of $T$, not $\lVert T\rVert \le 1$; Theorem 3(b) Step 1 gives $2\delta$, not $3\delta$, and Step 2 uses $L_n \ge 1$ and $\Lambda_n \ge 1$; Lemma 4(a) states the gluing of the Lipschitz pieces and counts subintervals; Proposition 4(a) says what the rank condition does and does not give; $\mathrm{AR}_s(\theta) := +\infty$ where $\hat\Omega_s(\theta)$ is singular; Proposition 3.3 states $\inf\emptyset = +\infty$; Theorem 1(iii) step 2 fixes a value of $S_B(s)$ off $\mathcal S_0^{\min}$.

Checked and unchanged: everything else in the formalized units, including every explicit constant of Lemma 3, Corollary 2.2 and Lemma 4(a), the sharp sandwich constants of Corollary 2.5, and the five-event count of Theorem 2. Not machine-checked: Lemma 2, Corollary 1.1, the asymptotic parts of Theorem 1(iii) and Proposition 5(a), Lemma 4(b), the two guards of Proposition 5, and the probabilistic tools themselves.

### Fifth pass (2026-10-16): independent re-review of every proof, alignment and citations

In a first round, twenty model instances with no memory of writing the document re-derived every proof (a correctness reader per result, and an alignment-and-citations reader on the results that rest on external theorems or are not machine-checked), compared this file, the paper and the Lean files statement by statement, and checked each cited theorem against its published form. In a second round, nine further instances judged every finding (86 of 88 confirmed, 2 refuted) and every fix made in response, read Lemma 4 afresh, and reviewed the whole revision; their corrections are included below. A fifteenth Lean file (`Thm2Conditioning.lean`) checks the conditioning clause of Theorem 2's proof. Findings, most serious first, and what changed:

1. **Theorem 1(iii)** (error in the multiple-zero case). With several zeros in $\Theta_s^0$, the global GMM estimator chooses among the local minimizers by their $J$ statistics, a data-dependent choice under which the studentized statistic is a mixture whose limit need not be normal; "the asymptotics of the nearest zero" did not cover this. Now stated with a single zero per minimal true tree (a sign symmetry such as $(ax)^2$ is removed by restricting $\Theta_s$), which also fixes the centring. Corollary 1.1, a rate, keeps the finite zero set. The randomization of a search must be independent of all the data $(A, B)$: independence from $B$ alone does not make $\hat s$ independent of $B$.
2. **Reading of Theorem 2, over-parameterized trees nonlinear in $\theta$** (error). The Jacobian span $V_J$ over the zero set was said to have dimension at most $p_s$. For a tree with a constant unidentified at the truth ($f_s = x + a\,e^{cx}$ for $f_0 = x$) the zero set is a segment and $V_J$ can have dimension $K$. The cases are now stated, and the explicit form of (II) is restricted to trees with $\dim V_J \le p_s$.
3. **Remark after Proposition 3.3** (error). It claimed Chen & Pouzo's rate through $\omega_n(\varepsilon) = \varepsilon^2/\tau_n^2$, which fails because $\mathcal H_n - f_0$ is bounded under (S1). The remark now argues through the linear span of the sieve and the triangle inequality, attributes the square root on the deviation term to the step that bounds $Q_n - Q_{K_n}$ by $R_n$, and removes it by comparing $\sqrt{Q_n}$ with $\sqrt{Q_{K_n}}$. The bound on $R_n$ is now stated on an event of probability $1 - e^{-t}$, and the paper defines $R_n$ and $\bar u$ in the statement.
4. **The winsorized weight** (error). "A third of the variance" was, rounded, the share of $E[u^2]$ beyond the cap (29% for $t_3$), and the factor $1.5 = 1/(1 - 1/3)$ came from it; winsorizing removes 19%, a factor $1.24$, and a nominal 5% test rejects 9–16% of the time for $K$ between 2 and 13, for errors independent of $Z$. Also: the cap is a quantile of the absolute residuals, as in the code; the loss is governed by the excess $\Omega - \Omega_c$; $\Omega_c$ is positive definite; the omitted mass is an upper bound; the cap stays at five robust standard deviations only for $n < 268{,}000$; under weak identification the cap may stay random and the size bound holds by monotonicity; the convergence of the two-step fit needs (A2$_K$) with (A5)(a), and in Proposition 5(b) the S-minimizing fit's convergence needs (A2$_K$) with the uniform law of Lemma 2(a); the centred weight is Hall's (2000).
5. **Lemma 2** (gap). The proof of (b) uses the measure form of integral strict positive definiteness, which the cited sources do not state; it is now defined (Sriperumbudur, Fukumizu & Lanckriet 2011), and the Mourier and separable-RKHS references are added. Lemma 2(a) now assumes $\hat W$ positive semidefinite, so that $Q_n \ge 0$, as Theorem 1 requires. In the paper, Zhang et al. (2020) and Muandet et al. (2020) are no longer cited for the positivity step (the paper keeps Zhang et al. for the criterion); this file keeps both as sources of the criterion. The exact kernel criterion is the one that needs only (A2); the Nyström approximation is covered only with landmarks independent of the selection sample, which the code does not use.
6. **Lemma 3** (statement). (b) and (d) were stated at one level $t$ but used at the event level $t$ and the tail level $t_L$; they are now stated for every tail level $t'$. Tropp's Theorem 1.4 is applied to $\pm$ the sum (the factor $2K$); Hsu, Kakade & Zhang's result is their Theorem 2.1, stated for a square matrix (padding); (c) needs $M' > 0$ and uses only (F1), which is how Theorem 3(b) applies it.
7. **Theorem 3(a), Theorem 3(b)** (implicit hypotheses). $\kappa_n \ge 0$ and $f_0 \in L^2(P_X)$ are used and are now stated; Step 1 of 3(b) states the empty-set convention.
8. **Corollary 2.5 and the general-weight remark** (gap). The localization radius becomes $r'_t$, with $\lambda_+/\lambda_-$ including the scale factor, in the localized quantities and in the events (c′) and (d), on the resulting event; $\eta_n(t) < 1$ is needed; a pilot formula other than $f_0$ shifts the scale by its squared bias and a cross term with $u$, so $\sigma^2$ is taken as that pilot's population residual mean square; the substitution rule now treats (b) and (d) separately.
9. **Corollary 2.2** (overstatement). It was said to make the bound uniform in $L$; after the cancellation $L$ still enters through $3\log L$ and the level of $d^{\mathrm{loc}}$, which tends to zero for true trees only under the regularity of the reading of Theorem 2. Corollary 2.2 now has a statement here.
10. **Numbers** (arithmetic). $\zeta_K = \sqrt K$ was unstated; from the exact $\varepsilon_n(3) = 0.314$ the figures are $w \approx 5.8$, $80$, $201$ and $40$ (not $5.7$, $79$, $199$, $39$), and $\log\lvert\mathcal S_{15}\rvert \le 52$ (51 omitted $\log 2$); the 28-candidate median is sourced. HQIC's $\kappa_n \ge 0$ holds from $n = 3$, not $16$.
11. **Lemma 4(b)** (wording; constant). The Lipschitz constant survives in the other variables because each one-dimensional operator is positive and reproduces constants; the uniform error is at most $d\Lambda_0/(2\sqrt k)$, a quarter of the stated $2d\Lambda_0/\sqrt k$.
12. **Wording and alignment.** $f_0 \in L^2(P_X)$ and $\Theta_s \neq \emptyset$ are in §0; Lemma 1(a) needs only (A3), with the empty-set convention; $\omega_L$ and $\omega_n$ are moduli of injectivity, not moduli of continuity of $T^{-1}$; Proposition 5(c)'s last step applies the argument of Lemma 1(c) to $Q$; $S_s$ is an infimum; Setting (F) says that $\mathrm{crit}_n = J_n + \mathrm{pen}_n$ with $\mathrm{pen}(s) := \mathrm{pen}_n(s)$, notes the reuse of the letter $Z$, and Proposition 2.1 lists (A3) and (F1)–(F3); Theorem 2 sets $M_s := 0$ when $\Theta_s(r_t)$ is empty and labels the second application of Lemma 3(c) as (c′); the bound $k_s \le p_s$ is for true linear trees, and the displayed (II) assumes $w = 0$ or $\ell_s \ge \bar\ell_0$; the "cruder (II)" keeps the union bound of (c′); the Phase 4 margin is (I) with $w = 0$ for $p_s \le p_0$; (F1) points to Corollary 2.5 in both documents; Proposition 4(b)'s $r$ depends on the design too, and the revision note is gone from the statement; Conjecture 4(c) assumes a polytope, says why $C^1$ suffices, qualifies the dimension count by "if $F$ has a zero", and lets $f_0$ vary with the design in the families built from the law's own constants; "a $J$-point instrument cannot exclude trees with $J$ or more constants" now carries Proposition 4's hypothesis in every document; Theorem 1 Remark 1 says "may be unidentified", Remark 2's AIC limit is the $w = 0$ case and applies (A5) to $s$ with rank $p_s$; Corollary 1.1 is stated on the event $\hat s \in \mathcal S_0^{\min}$ and its estimator is the refit of §0; the paper's (A5) states Lemma 2(a)'s setting; selection needs $\delta_s$ large relative to $\kappa_n/n$, not $1/n$; the AR clause of Theorem 1(iii) keeps (A5)(d); $\hat\Omega_B$ is defined where it is used; the clause $\lvert E\phi(N)\rvert \le \lVert\phi\rVert_\infty$; the landmark count of the Nyström remark is $K$, as in the paper; the paper's (S5) names its constant $a$.

Lean: `Prop4.lean` now proves the restated 4(b) (`prop4b_restated`, `prop4b_restated_fin`) and takes the paper's $f_0 \notin \mathcal F_s$; `Thm1iiiSelected.lean` takes a statistic valued in any measurable space, as the paper's $\mathbb R^{p_0}$; file headers that misdescribed what is beyond the paper were corrected, and the headers cite this file by section and result instead of line numbers. `lake build` succeeds for the fifteen modules, with 110 `#print axioms` lines, all standard. README.md, REPLICATION.md and the paper's Replication section now say that Lemma 2, Corollary 1.1 and Lemma 4(b), whose proofs apply cited theorems, have no Lean file; lean/README.md and lean/REPORT.md list U15; the comments of `src/symiv/identification.py` carry the corrected cap and size figures. Not machine-checked, as before: Lemma 2, Corollary 1.1, the asymptotic parts of Theorem 1(iii) and Proposition 5(a), Lemma 4(b), the two guards of Proposition 5, and the probabilistic tools themselves.

### Sixth pass (2026-12-03): the criterion in the theory against the criterion in the code

A referee-style reading of the working paper compared the selection statistic in §0 with `symiv.gmm.fit_gmm`.

1. **The statistic the experiments select with was not the one in §0** (gap). §0 defined $\mathrm{crit}_n(s) = n\hat Q_s/\hat\sigma^2 + \mathrm{pen}_n(s)$, one criterion and one scale for all candidates. The code selects with Hansen's $J$ after a two-step refit, with the heteroskedasticity-robust weight of each candidate's own first-step residuals. Theorem 1 as stated did not cover that, and Corollary 2.5, titled "the code's criterion", covered only the code's first step. §0 now states both versions; **Proposition 1.2** (new, §3) proves Theorem 1 (i)–(ii) and the rate of Corollary 1.1 for the two-step version, with a second step that need only lower the weighted criterion, as the code's does; Corollary 2.5 is retitled, and a remark after it says that Theorem 2 does not cover the two-step statistic and why the route through Proposition 2.4 is loose.
2. **Review.** One fresh-context instance refereed Proposition 1.2 against the code. It found no error in the proof. It found that the first draft overclaimed coverage (growing $K$, kernel landmarks, an exact first step, the pseudo-inverse) and that "a misfitting candidate inflates its weight matrix" is not true in general, because of the cross term $E[bb'u(f_0 - f_s)]$; the statement and the remarks after it were corrected accordingly.
3. **Simulation.** The saved fronts were rescored under a common scale (§7.1, last item). The two-step statistic costs recovery where separation is weak (85% against 94% in the strong-endogeneity cells; 2% against 64% for the log law under the weak instrument) and nothing where it is strong.
4. **Not done.** Proposition 1.2 is not formalized in Lean. The diagnostic, the applications and the budget experiment were not redone with a common scale, and no design with conditionally heteroskedastic errors was run, which is what would separate the scalar common scale from the pilot robust weight. A finite-sample bound for the two-step statistic is open. No experiment was rerun: the numbers are those of the two-step statistic throughout, and only its description changed. (Superseded by the seventh pass.)

### Seventh pass (2026-12-04): the selection statistic changed to a pilot robust weight

The sixth pass left the code selecting with a statistic that scores a badly fitting formula leniently. This pass changes the statistic and reruns what depends on it.

1. **The statistic** (change). The code now selects with Hansen's $J$ under one heteroskedasticity-robust weight, computed once per sample from a pilot sieve-2SLS fit and shared by all candidates (`symiv.gmm.pilot_weight`, `fit_gmm(..., weight=W)`; defaults `WEIGHT = "robust"` and `STRUCTURE = 0.5` in `symiv.selection`). §0 defines it as the method's statistic and keeps the common-scale and two-step versions beside it; the two-step refit with the candidate's own weight remains the estimator of the selected formula (Theorem 1(iii)) and of the oracle and fixed-form baselines.
2. **What the results cover** (statements). **Remark 5** to Theorem 1 (new): the pilot-weight statistic is the common-scale statistic of a GMM criterion with weight $\hat\Omega^{-1}$, so Theorem 1 and Corollary 1.1 cover it when $\hat\Omega$ converges to a positive definite limit; a sufficient condition is stated, and it is assumed, not verified, for a sieve dimension chosen by cross-validation. The remark after Corollary 2.5 is rewritten: for the pilot weight Proposition 2.4 gives Theorem 2's conclusions on an event whose probability is not bounded; the two-step statistic is further from the theorem. The procedure of Theorem 1(iii) names the pilot weight among the things computed on $A$. The status table, the scope list and §8 follow.
3. **What was run.** From the saved fronts, with no new searches: the Phase 4 analysis (1,098 fronts), the three Phase 5 simulations (inference, split selection, the diagnostic), the Phase 6 simulated environments and both applications, and the Phase 7 budget experiment. New: the heteroskedastic design of §7.1 (360 searches) and the rescoring of 1,050 saved runs under five statistics. Every Monte Carlo figure quoted in this file was replaced by its recomputed value (§3 remarks, §3.2, §4 readings, §7, §7.1).
4. **What moved for the method.** On the balanced grid recovery with BIC + structure is 64% against 60% under the two-step statistic (34 runs won, 14 lost); under the weak instrument the log form is selected in 66% of runs against 2%; in D1–D4 the two tie (68%).
5. **What moved against it.** The diagnostic flags 97% of the weak-instrument runs, not all, and its false-alarm rate is 7%, not 4%. A near-duplicate of the power law still wins in one run of twelve at $n \ge 10{,}000$ despite the structure term (83–92% recovery, against 100% at $n = 10{,}000$ under the two-step statistic). On synthetic Engel data the selected formula is a near-duplicate of the planted line, within 0.10 sd, and not the line. With strongly heteroskedastic errors ($h = 1$) the pilot weight is behind the two-step statistic (82% against 89%; 5 runs won, 13 lost), and under homoskedastic errors behind a common scalar scale (85% against 92%). The count in Proposition 5(b)'s parenthesis changed from 146 and 145 to 101 and 98, and (A5)(a) holds for 295 of the 302 selected trees, not for all.
6. **Not done.** Phases 2 and 3 were not rerun: they did not save their fronts, and their scripts pin the two-step statistic with BIC and no structure term, so their numbers are those of that rule. The choice of the pilot (a sieve-2SLS curve with a cross-validated dimension) was not varied. Proposition 1.2 and Remark 5 are not machine-checked in Lean. The concentration bound that would turn the remark after Corollary 2.5 into a finite-sample statement for the pilot weight is open, and so is the convergence of the pilot weight under cross-validation.

### Eighth pass (2026-12-04): independent review of Remark 5 and of the reading of Theorem 2

Two fresh-context referees, given the files and not the derivations, reviewed Remark 5 to Theorem 1 and the remarks after Corollary 2.5. Neither found a false step in a proof (Theorem 1, Corollary 1.1, Proposition 1.2, Proposition 2.4, Corollary 2.5 were re-derived).

1. **Wrong condition, corrected.** The remark after Corollary 2.5 said the conclusion holds "whenever the rotated instruments satisfy Setting (F)". Rotated instruments are orthonormal only when $\Omega_*$ is proportional to $E[bb']$, so the condition was empty under heteroskedasticity. It now goes through the general-weight sketch, with $\lambda_\pm$ fixed in advance.
2. **Unstated hypotheses, now stated.** (A2$_K$) and the setting of Lemma 2(a) in Remark 5; the pseudo-inverse for a singular $\hat\Omega$; exact minimization at the true tree in the reading of Theorem 2; the reading of $\hat\theta_s$ as $\tilde\theta_s$.
3. **Weaker condition.** Remark 5 needs eigenvalue bounds on $\hat\Omega$, not convergence; this covers the code's descent and a sieve dimension chosen from a finite grid. What stays unverified is fixed-dimension convergence with sample-quantile knots.
4. **Limits added.** The $\chi^2$ limit of the pilot-weight statistic needs a consistent pilot and a single zero; (F2) fails in the heteroskedastic design; the general-weight extension of Theorem 2 is a sketch, and its $\varepsilon_n(t)$ changes.
5. **Attribution.** The margin behind "76% against 26%" is that of the common-scale comparison, while the runs were selected with the pilot weight; the paper's theory section now says so. "Exactly Setting (F)" is qualified. A stale sentence in the appendix about which experiments use the two-step statistic is corrected.
6. **Code.** The structure term counts nodes of the computer-algebra canonical form (a subtraction or a division by a non-constant counts two more than in the search's tree); the paper now says so. Ties in `select_mmsc` now go to fewer nodes, as in the paper and the experiment scripts.
7. **The sandwich event, measured.** The realized extreme eigenvalues of $\Omega_*^{1/2}\hat\Omega^{-1}\Omega_*^{1/2}$ were computed for the 360 runs of the heteroskedastic design (`experiments/phase8_sandwich.py`, `experiments/phase8/sandwich.md`; §7.1). The constants are far from one at $n = 1000$ and 2000: median ratio $\lambda_+/\lambda_-$ of 2.4 already for the second moment of the instruments, 3.7 to 5.5 for a robust weight with the true errors, and 9.7, 25 and 161 at $h = 0$, 0.5 and 1 for the pilot weight against its limit, with no run inside $[2/3, 3/2]$. The bound therefore certifies nothing at these sample sizes and the two channels of Theorem 2 are a qualitative reading; consistency is unaffected. 8. **Machine check of Remark 5 (Lean unit U16, `lean/SymbolicIV/PilotWeight.lean`).** The deterministic core of the eigenvalue-bound argument is formalized: the bounds on the statistic of a true and of a wrong tree, the two selection comparisons, the descent in place of the exact minimum, the finite grid, and the consistency step; 12 theorems, standard axioms only, and the project builds with sixteen modules. The weight is modelled as a quadratic form with two-sided bounds; the step from eigenvalues to those bounds, and every probabilistic step, are not formalized. The check found one imprecision: with a second step that only descends from the 2SLS first step, the bound on the true tree's statistic carries the condition number of the 2SLS weight as a factor (`descent_bound_weighted`); the remark now says so. It also notes that the bounds do not cover a singular $\hat\Omega$ with a pseudo-inverse, an event the eigenvalue condition excludes with probability tending to one.

## References

- Andrews, D. W. K., & Cheng, X. (2012). Estimation and inference with weak, semi-strong, and strong identification. *Econometrica*, 80(5). https://doi.org/10.3982/ECTA9456
- Andrews, D. W. K., & Lu, B. (2001). Consistent model and moment selection procedures for GMM estimation. *Journal of Econometrics*, 101(1). https://doi.org/10.1016/S0304-4076(00)00077-4
- Brown, B. M., Elliott, D., & Paget, D. F. (1987). Lipschitz constants for the Bernstein polynomials of a Lipschitz continuous function. *Journal of Approximation Theory*, 49(2). https://doi.org/10.1016/0021-9045(87)90087-6
- Chen, X. (2007). Large sample sieve estimation of semi-nonparametric models. *Handbook of Econometrics*, 6B. https://doi.org/10.1016/S1573-4412(07)06076-X
- Chen, X., & Pouzo, D. (2012). Estimation of nonparametric conditional moment models with possibly nonsmooth generalized residuals. *Econometrica*, 80(1). https://doi.org/10.3982/ecta7888
- Graves, L. M. (1950). Some mapping theorems. *Duke Mathematical Journal*, 17(2). https://doi.org/10.1215/S0012-7094-50-01713-3
- Guillemin, V., & Pollack, A. (1974). *Differential Topology*. Prentice-Hall.
- Hall, A. R. (2000). Covariance matrix estimation and the power of the overidentifying restrictions test. *Econometrica*, 68(6). https://doi.org/10.1111/1468-0262.00171
- Hall, A. R., & Inoue, A. (2003). The large sample behaviour of the generalized method of moments estimator in misspecified models. *Journal of Econometrics*, 114(2). https://doi.org/10.1016/S0304-4076(03)00089-7
- Hansen, L. P. (1982). Large sample properties of generalized method of moments estimators. *Econometrica*, 50(4). https://doi.org/10.2307/1912775
- Hsu, D., Kakade, S., & Zhang, T. (2012). A tail inequality for quadratic forms of subgaussian random vectors. *Electronic Communications in Probability*, 17. https://doi.org/10.1214/ECP.v17-2079
- Leeb, H., & Pötscher, B. M. (2005). Model selection and inference: facts and fiction. *Econometric Theory*, 21(1). https://doi.org/10.1017/S0266466605050036
- Lorentz, G. G. (1953). *Bernstein Polynomials*. University of Toronto Press.
- McDiarmid, C. (1989). On the method of bounded differences. *Surveys in Combinatorics*, 141.
- Mourier, E. (1953). Éléments aléatoires dans un espace de Banach. *Annales de l'Institut Henri Poincaré*, 13(3). https://www.numdam.org/item/AIHP_1953__13_3_161_0/
- Muandet, K., Jitkrittum, W., & Kübler, J. (2020). Kernel conditional moment test via maximum moment restriction. *UAI 2020*.
- Newey, W. K., & McFadden, D. (1994). Large sample estimation and hypothesis testing. *Handbook of Econometrics*, 4. https://doi.org/10.1016/S1573-4412(05)80005-4
- Newey, W. K., & Powell, J. L. (2003). Instrumental variable estimation of nonparametric models. *Econometrica*, 71(5). https://doi.org/10.1111/1468-0262.00459
- Sriperumbudur, B. K., Fukumizu, K., & Lanckriet, G. R. G. (2011). Universality, characteristic kernels and RKHS embedding of measures. *Journal of Machine Learning Research*, 12. https://jmlr.org/papers/v12/sriperumbudur11a.html
- Steinwart, I., & Christmann, A. (2008). *Support Vector Machines*. Springer. https://doi.org/10.1007/978-0-387-77242-4
- Stock, J. H., & Wright, J. H. (2000). GMM with weak identification. *Econometrica*, 68(5). https://doi.org/10.1111/1468-0262.00151
- Tropp, J. A. (2012). User-friendly tail bounds for sums of random matrices. *Foundations of Computational Mathematics*, 12(4). https://doi.org/10.1007/s10208-011-9099-z
- Vuong, Q. H. (1989). Likelihood ratio tests for model selection and non-nested hypotheses. *Econometrica*, 57(2). https://doi.org/10.2307/1912557
- Zhang, R., Imaizumi, M., Schölkopf, B., & Muandet, K. (2020). Instrumental variable regression via kernel maximum moment loss (first version: "Maximum moment restriction for instrumental variable regression"). https://arxiv.org/abs/2010.07684
