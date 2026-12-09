# Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23304890.svg)](https://doi.org/10.5281/zenodo.23304890)

Symbolic regression that selects a formula for the **structural** function $f(X)$ rather than for the conditional mean $E[y \mid X]$, by scoring candidate formulas with instrumental-variable moment conditions.

**What the paper claims.** The instruments pin down the function, not the form. With a fixed number of instruments, selection is consistent when a true form is among the candidates (a known result, and an event no result here delivers), and the probability that the forms the data do not reject agree on a function farther than a threshold from the law is then at most the level of the test. In a local model, a wrong form with as many constants as the law whose function is within sampling error of it is selected with a probability that no penalty per constant changes. The evidence is five simulations, each specified in a commit before its searches were run. In the first (§12.11), whose laws are all short formulas, the selected formula is closer to the law than a cross-validated sieve IV estimate in 505 of 688 one-regressor runs; its form is that of the law in 253; of the 371 runs the report calls concordant, 292 are within 0.1 standard deviations of the law, the accuracy fixed in advance, and 19 are farther than 0.2. In the second (§12.13), on eleven laws that no formula of the class represents, the formula and the sieve are at parity (the formula is closer in 254 of 440 runs, for 6 of 11 laws), 39 of the 200 concordant runs are farther than 0.2 from the law, and the form of thirty further random laws is recovered in none of 180 runs. In the third (§12.14), a check of the selected formula against a control-function regression, added to the report after the second, is tested on twelve new laws outside the class: with it 3 of 101 concordant runs are farther than 0.2, where the report alone has 46 of 201, and 57 of the 155 concordant runs that were within 0.2 are withheld. The fourth (§12.15) repeats that test on new samples of the same laws at four times the sample size, under a heteroskedastic error and with an instrument of intermediate strength: with the check 3 of 53 concordant runs are farther than 0.2, where the report alone has 26 of 96, and 20 of the 70 concordant runs that were within 0.2 are withheld, 19 of them under the heteroskedastic error, where the condition behind the check fails. Its first expectation, that at least 95% of the runs concordant with the check would be within 0.2, failed by one run (50 of 53, 94%); over the third and fourth together, a sum made after the results, the share is 148 of 154. On these laws the formula is closer than the sieve in 181 of 384 runs in the third simulation and in 137 of 288 in the fourth. The fifth (§12.16) tests the same check, unchanged, on thirty-two further laws outside the class, of four kinds, in seven settings, against four other estimates. With the check 301 of 347 concordant runs are within 0.2 (87%), where the report alone has 420 of 637 (66%); at least 90% had been expected. By law the share averages 72% over the 29 laws with such a verdict, where at least 85% had been expected. Both primary expectations of the fifth simulation failed. The check withholds 171 of the 217 wrong positive verdicts and 119 of the 420 right ones, and a positive verdict with the check is given in 347 of 1,120 runs (31%); 21 of the 46 wrong ones that remain are on one law, a reading made after the results. On these laws the formula is closer than the cross-validated sieve in 463 of 960 runs at $n = 2000$ and in 46 of 160 at $n = 8000$, and a control-function regression is closer than the formula in 635 of the 640 runs at $n = 2000$ in which its condition holds. The paper presents the procedure as a parsimonious point estimate of the structural function with a heuristic screen, and not as a way to discover the functional form: better than a sieve estimate when the law is a short formula, on a par with it at $n = 2000$ and worse at $n = 8000$ when it is not, with a report whose positive verdict has a measured error rate that depends on the law; it does not present it as a method for discovering structural equations.

**The method in one paragraph.** A symbolic-regression search on squared error proposes formulas, and a list of eleven textbook forms (the templates) is added to them; every candidate is refitted by GMM on sieve instruments, one is selected by a GMM model-selection criterion (§6.3), and the selection is reported with an Anderson–Rubin confidence set over the candidate formulas (§6.4). Which candidates the method uses was decided by a rule written down before the data of a confirmatory evaluation were drawn (§12.11): the Pareto front of the plain search with the templates, and the plain front alone with two or more regressors, for which there are no templates. A larger pool of four sources (the plain front, a front distilled from a nonparametric IV fit, a sparse-IV library path and the templates) is the set the method was developed with; it is reported next to the method as an extension, and it does better on laws that are not textbook forms and worse on those that are. The report states whether the candidate forms that the data do not reject describe the same function as the selected one; it is a statement about the function and not about the form (§6.4). A positive verdict is kept only if a reduced-form check under a control-function condition finds no structure that the selected formula lacks (§12.14, §12.15, §12.16). The experiments of §12.1–§12.10 are the development experiments; §12.11 is the test, and §12.12 adds analyses of its runs. Every law of §12.11 is a short formula that the search can write; §12.13 is a second evaluation, also fixed in advance, on laws that it cannot; §12.14 is a third, which tests the report with that check on new laws of both kinds; §12.15 is a fourth, which tests it again on new samples of those laws, at a larger sample size and with an instrument of intermediate strength; §12.16 is a fifth, which tests it on thirty-two further laws that the search cannot write, in seven settings, with three more baselines, the other candidate sets and a second search per run, and comes with a study of the size of the report's test and of the sensitivity of the output to three tuning constants.

Results: §12. Theory, with proofs and a referee log: [THEORY.md](THEORY.md). Working paper (LaTeX source and compiled PDFs): [paper/](paper/), in two documents, the paper ([paper/main.pdf](paper/main.pdf)) and a supplement ([paper/supplement.pdf](paper/supplement.pdf)) with further theory, the development experiments and the applications in full. The first version was posted on SSRN on 11 October 2026 under the title "Symbolic IV: Discovering Structural Equations under Endogeneity": https://papers.ssrn.com/abstract=7598359. Repository archived on Zenodo at v0.1: https://doi.org/10.5281/zenodo.23304890. Code layout and setup: §13. Replication guide (exact versions, data provenance, measured runtimes, what reproduces exactly, where every table comes from): [REPLICATION.md](REPLICATION.md). Licences: MIT for the code ([LICENSE](LICENSE)), CC BY 4.0 for the paper ([paper/LICENSE.md](paper/LICENSE.md)); citation in [CITATION.cff](CITATION.cff).

---

## 1. The gap

Symbolic regression (SR) searches over mathematical expressions for the formula that best **predicts** $y$ from $X$, so it estimates $E[y \mid X]$.

When $X$ is **endogenous** (chosen by agents, set simultaneously with $y$, confounded, or mismeasured):

$$y = f(X) + u, \qquad E[u \mid X] \neq 0 \;\Rightarrow\; E[y \mid X] = f(X) + E[u \mid X] \neq f(X).$$

SR then returns a formula that fits well but is **not the structural law**.

Econometrics handles endogeneity in several ways, and each loses something:

| Approach | Handles endogeneity | Limitation |
|---|---|---|
| Parametric IV (2SLS / GMM) | Yes | Functional form must be known in advance |
| Sparse IV over a term library (STIV, penalized GMM, IV-Lasso) | Yes | Law must be linear in its parameters over a library fixed in advance |
| Nonparametric IV (Newey–Powell; DeepIV, KIV, DeepGMM) | Yes | Returns a black box; the estimation problem is ill-posed and unstable |
| Symbolic regression (PySR, DSR, AI Feynman, SINDy) | **No** | Interpretable formula, but of $E[y \mid X]$, not $f$ |

**Gap:** no method searches over **free-form** formulas while enforcing

$$E[\,y - f(X) \mid Z\,] = 0.$$

Two neighbours come close and must be beaten, not ignored (§3.2):

- **Sparse IV over a term library** selects terms under endogeneity, but only for laws that are linear in their parameters over a library chosen in advance: $a + b\log x$ yes; $x^{\theta}$ with unknown $\theta$, a kink at an unknown point, or $ax/(b+x)$ no.
- **Nonparametric IV followed by symbolic distillation** (fit $\hat f$ with KIV or DeepIV, then run SR on $(X, \hat f(X))$) does produce a formula, but inherits the instability of the NPIV fit and has no selection theory. The baseline comparison (§12.2) makes this precise:
  - with SR's own choice of formula, distillation rarely recovers the law;
  - with the formula chosen by our moment criterion on the original data, it recovers the law as often as the one-step search, at a fraction of its cost (§12.10).

  The full grid (§12.3) goes further: even plain SR's own list of candidates, scored by the moment criterion, usually contains and selects the law. The missing piece is IV-based *selection* among formulas, and its theory.

## 2. Why it matters

1. **Economics:** almost every regressor of interest is endogenous: prices, schooling, hours, policy take-up. SR is starting to be applied to economic data ([Balla et al. 2025](https://doi.org/10.1057/s41599-025-04405-x); [Rossetti et al. 2026](https://arxiv.org/abs/2610.04439)), and without this fix it produces convincing but non-causal "laws".
2. **The functional form is the policy answer:** elasticities that change with the level, thresholds, diminishing returns. Parametric IV assumes the form; black-box NPIV hides it.
3. **A theoretical hook:** NPIV is an ill-posed inverse problem ([Newey & Powell 2003](https://doi.org/10.1111/1468-0262.00459); [Hall & Horowitz 2005](https://doi.org/10.1214/009053605000000714)). Restricting $f$ to short expressions **with bounded constants** turns it into a selection among finitely many parametric models, much as sieve methods regularize ([Blundell, Chen & Kristensen 2007](https://doi.org/10.1111/j.1468-0262.2007.00808.x); [Chen & Pouzo 2012](https://doi.org/10.3982/ecta7888)). Ill-posedness then enters only through how well the instruments separate the true formula from its competitors (the separation constant $\delta_L$, §7). Expression length alone is not enough: $\sin(c\,x)$ has four nodes, yet for large $c$ it is exactly the kind of high-frequency function that $E[\,\cdot \mid Z]$ barely sees.
4. **Beyond economics:** Mendelian randomization in epidemiology, closed-loop and errors-in-variables settings in engineering, and any system with feedback.

## 3. Related work

### 3.1 Closest work, and why each isn't the gap

| Work | What it does | Why it's not the gap |
|---|---|---|
| DeepIV ([Hartford et al. 2017](https://proceedings.mlr.press/v70/hartford17a.html)), KIV ([Singh et al. 2019](https://arxiv.org/abs/1906.00232)), DeepGMM ([Bennett et al. 2019](https://arxiv.org/abs/1905.12495)), AGMM ([Lewis & Syrgkanis 2018](https://arxiv.org/abs/1803.07164)), minimax conditional moments ([Dikkala et al. 2020](https://arxiv.org/abs/2006.07201)), DFIV ([Xu et al. 2021](https://arxiv.org/abs/2010.07154)), MMR ([Zhang et al. 2020](https://arxiv.org/abs/2010.07684)) | Nonparametric IV with ML | Black box; no formula comes out |
| IV in nonlinear system identification ([Zeiringer et al. 2026](https://doi.org/10.1016/j.jfranklin.2026.108619)) | Instruments against measurement noise | Parametric model classes, not free-form formulas; not choice-driven endogeneity |
| IV system identification with synthesized instruments ([Kuang & Lin 2026, PMLR 331](https://arxiv.org/abs/2511.09024)) | Output-error model: deterministic signal observed with measurement noise; model linear in parameters over a **known, fixed** term library; instruments built from the same data by local polynomial smoothing at off-grid points; finite-sample $L^p$ consistency | **Close neighbour, but different problem.** Only measurement noise (errors-in-variables), no structural endogeneity; explicitly *"focuses on the regression step, rather than (regularized or sequential) sparse model selection"*, so no search over formulas; no external instruments |
| Closed-form ODE discovery for treatment effects, INSITE ([Kacprzyk et al. 2024](https://arxiv.org/abs/2403.10766)) | Symbolic/closed-form causal model in longitudinal data | Assumes ignorability (no unobserved confounding) |
| Causally constrained SR, SRIT ([Yan et al., SSRN 6879831](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6879831); [code](https://github.com/Super-SUM-Plus/SRIT)) | GP-based SR (Eureqa) followed by pruning of candidate **inputs** with HSIC residual-independence tests (causal asymmetry, Markov property); output = direct-driver set + formula | **Different problem.** Selects *which variables* enter, not *how to fit* under endogeneity; guarantees assume **causal sufficiency (no unobserved confounders)**; under latent confounding it only retains variables conservatively. Authors state: *"formal guarantees under causal insufficiency remain limited."* No instruments or moment conditions |
| Causal discovery followed by SR ([Li et al. 2026](https://doi.org/10.1016/j.ejrh.2026.103355)) | Causal discovery (PCMCI) chooses variables, then SR fits | Variable selection does not remove endogeneity bias |
| SR in social science ([Balla et al. 2025](https://doi.org/10.1057/s41599-025-04405-x); [Rossetti et al. 2026](https://arxiv.org/abs/2610.04439), regional health expenditure) | Formulas for economic and sociological data | Predictive formulas; endogeneity not addressed |
| Theory-constrained SR: shape constraints ([Kronberger et al. 2022](https://arxiv.org/abs/2103.15624)), AI-Descartes ([Cornelio et al. 2023](https://www.nature.com/articles/s41467-023-37236-y)), AI Hilbert ([Cory-Wright et al. 2024](https://www.nature.com/articles/s41467-024-50074-w)), multi-view SR ([Russeil et al. 2024](https://arxiv.org/abs/2402.04298)) | Force formulas to agree with prior knowledge or with several datasets | Constrain the *form*, not the *identification*; still target $E[y \mid X]$ |

### 3.2 Literatures added after review (2026-09-30), and what we do about each

| Literature | What it does | Why it matters here | What we do |
|---|---|---|---|
| **Sparse / high-dimensional IV:** STIV ([Gautier & Rose](https://arxiv.org/abs/1105.2454)), penalized FGMM ([Fan & Liao 2014](https://doi.org/10.1214/13-AOS1202)), two-stage regularization ([Lin, Feng & Li 2015](https://doi.org/10.1080/01621459.2014.908125)), Lasso-GMM ([Caner 2009](https://doi.org/10.1017/S0266466608090099)) | Selects a sparse subset of many regressors under endogeneity | This is "SINDy with instruments" in all but name. If the law is linear in its parameters over a known library ($a + b\log x$), it already solves the problem | Main competitor for such laws. Add a **library + sparse IV** baseline (§8.1). Include laws outside any finite library ($x^{\theta}$, kink at unknown $c$, saturation): the contribution rests on these. Report honestly where the library wins |
| **NPIV, then symbolic distillation** (the pattern of [Cranmer et al. 2020](https://arxiv.org/abs/2006.11287), applied to an NPIV fit) | Fit $\hat f$ by sieve IV, KIV or DeepIV; run plain SR on $(X, \hat f(X))$ | The obvious two-step alternative built from existing tools | Main baseline. Hypothesis: one-step wins when the NPIV fit is unstable (weak instruments, small $n$, extrapolation). If it does not, reposition the paper around distillation plus the selection theory of §7. **It did not (§12.2).** With PySR's own pick, distillation recovered the form in 2–52% of runs. Scored by MMSC on the original data, the same candidates recovered it in 74–100%, more often than the one-step search (paired $p < 0.001$). Repositioned accordingly (§4) |
| **Model and moment selection in GMM:** [Andrews 1999](https://doi.org/10.1111/1468-0262.00036); [Andrews & Lu 2001](https://doi.org/10.1016/S0304-4076(00)00077-4); [Hong, Preston & Shum 2003](https://doi.org/10.1017/S0266466603196028) | Consistent, BIC-type criteria for choosing among moment-condition models | Gives a principled complexity penalty in place of an ad hoc $\lambda \cdot C(f)$ | Select from the Pareto front with MMSC (§6.3). Theorem 1 (§7) extends Andrews–Lu to formula classes |
| **Conditional vs. unconditional moments:** [Domínguez & Lobato 2004](https://doi.org/10.1111/j.1468-0262.2004.00545.x) | Shows that finitely many unconditional moments can lose the identification that $E[u \mid Z] = 0$ provides | Explains the finite-$K$ problem of criterion (b) | Let $K$ grow with $n$ or use kernel MMR (§6.2); report sensitivity to $K$ |
| **Parametric specification test under IV:** [Horowitz 2006](https://doi.org/10.1111/j.1468-0262.2006.00670.x) | Tests a given parametric form against the nonparametric alternative | The natural check of a discovered formula | Cited only: the specification-test role is played by Hansen's $J$ and the $S$ tests of Proposition 5 (§6.4) |
| **Identification theory:** completeness is not testable ([Canay, Santos & Shaikh 2013](https://doi.org/10.3982/ECTA10851)); discrete instruments and shape restrictions ([Freyberger & Horowitz 2015](https://doi.org/10.1016/j.jeconom.2015.06.020)) | Limits of what data can say about identification in NPIV | Frames what "identification within the formula class" can claim | State restricted identification as an assumption (§5); design D4 with discrete instruments; conjecture in §7 |
| **Shape-restricted NPIV:** [Chetverikov & Wilhelm 2017](https://doi.org/10.3982/ECTA13639); [Blundell, Horowitz & Parey 2012](https://doi.org/10.3982/QE91) | Regularizes NPIV with monotonicity or Slutsky restrictions instead of a formula class | An alternative way to tame ill-posedness | Cite as the competing regularization; their gasoline estimates would be the benchmark for the gasoline application, which is deferred (§8.3, §11) |
| **Misspecified GMM:** [Hall & Inoue 2003](https://doi.org/10.1016/S0304-4076(03)00089-7) | Pseudo-true values under misspecification depend on the moments and the weight matrix | On real data the "best" formula depends on the instrument basis and $W$ | Report stability across bases and weights (§6.5) |
| **Weak identification:** [Bound, Jaeger & Baker 1995](https://doi.org/10.1080/01621459.1995.10476536); [Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151); [Andrews & Cheng 2012](https://doi.org/10.3982/ECTA9456) | Weak instruments; robust inference; parameters that are unidentified in over-parameterized models | Angrist–Krueger instruments are weak; nested formulas (e.g., $f_0 + a\,g(bx)$ with $a = 0$) leave $b$ unidentified | Demote Angrist–Krueger to a stress test (§8.3); weak-ID-robust confidence sets (§6.4); Andrews–Cheng tools in Theorem 1 |
| **Control functions:** [Newey, Powell & Vella 1999](https://doi.org/10.1111/1468-0262.00037) | Triangular models with a control variable | Exact assumptions behind variant (a); neither weaker nor stronger than the IV condition | Design D2 where the control function fails but IV holds (§8.1) |
| **Sieve theory:** [Ai & Chen 2003](https://doi.org/10.1111/1468-0262.00470); [Chen 2007](https://doi.org/10.1016/S1573-4412(07)06076-X); [Chen & Pouzo 2012](https://doi.org/10.3982/ecta7888) | Consistency and rates for conditional-moment models with unknown functions | Tools for the misspecified case | Route for Theorem 3 (§7) |
| **Post-selection inference:** [Leeb & Pötscher 2005](https://doi.org/10.1017/S0266466605050036) | Shows that inference after data-driven model selection is not uniformly valid | Our estimator selects a formula | Sample splitting (§6.4); no uniform claims |

## 4. Novelty check log

| Check | Coverage | Result |
|---|---|---|
| OpenAlex: papers citing 7 core SR works (Schmidt–Lipson, AI Feynman, SINDy, DSR ×2, SRBench, 2024 review), filtered for IV / endogeneity / confounding / econometric | 7,696 papers | Nothing that enforces instruments or moment conditions |
| OpenAlex: papers citing core IV-estimation works (Newey–Powell, DeepIV, KIV, DeepGMM, AGMM, minimax CM, DFIV), filtered for symbolic / equation discovery / closed-form / genetic programming | 1,042 papers | Only black-box or kernel estimators |
| arXiv API: 14 query combinations | All of arXiv | 0 relevant |
| GitHub repository search | Public repositories | 0 results |
| Web search | General web | Nothing |
| Google Scholar (2026-09-27): `"symbolic regression" "instrumental variables"` (2 pages), `"symbolic regression" endogeneity`, `"symbolic regression" confounding`, `"symbolic regression" "method of moments"`, `"genetic programming" "instrumental variable"`, `"equation discovery" endogeneity OR "instrumental variable"` | Top 10–20 results each | No SR method with IV/GMM fitness. New neighbours: Kuang & Lin 2025, INSITE 2024, SRIT (see §3.1) |
| Full reading (2026-09-27): SRIT (Yan et al.) and Kuang & Lin 2026 | Complete texts | Neither overlaps; see §3.1 |
| Review (2026-09-30): econometrics literatures not covered by the searches above | High-dimensional IV, GMM model selection, NPIV testing and identification, symbolic distillation | No free-form formula search; library-based sparse IV and NPIV → distillation become the main baselines (§3.2) |
| Web search (2026-09-30): `symbolic regression instrumental variables endogeneity moment conditions 2026`; `SINDy instrumental variable sparse regression endogeneity library` | General web | Nothing new |
| Web search (2026-10-01), the queries left open by the first searches: `"symbolic regression" "instrumental variable(s)"`, `... endogeneity OR "unobserved confounders"`, `... "method of moments" OR GMM`; `SINDy "instrumental variables"`; `"sparse instrumental variables" dictionary OR library`; `"equation discovery" "instrumental variables" confounding` | General web | Nothing new. The 2026 references of §3.1 verified against their publishers |
| Check (2026-10-11): web (12 query families: "symbolic regression" / "equation discovery" / "genetic programming" / SINDy / PySR × "instrumental variables" / endogeneity / "moment conditions" / GMM / 2SLS / "control function" / confounding / weak-instrument tests); arXiv API (6 Boolean queries, the 100 newest "symbolic regression" entries, the econ.EM category, and econ.EM/stat × instrumental × symbolic or closed-form); OpenAlex (full-text search, 32 + 27 works, and every "symbolic regression" work since 2026-09-15, 266); Semantic Scholar (50 results; two further queries rate-limited); SSRN, RePEc, NBER, CEPR; OpenReview, PMLR, NeurIPS proceedings; GitHub | All of the above (Google Scholar itself cannot be queried automatically; its content is covered by the general web, OpenAlex and Semantic Scholar) | **Nothing that scores a formula search by instrument moments.** Adjacent 2026 work, none of it a formula search: functional-form contamination in linear IV, a test and a corrected estimator for a *given* linear specification ([Arora 2026](https://arxiv.org/abs/2609.18172)); penalized-GMM debiased inference on functionals of NPIV estimators, applied to demand elasticities ([Bakhitov 2026](https://arxiv.org/abs/2603.29889)); instrument-like representations learned by a neural network from covariates, trained on the relevance and exclusion moment conditions ([Dean et al. 2026](https://arxiv.org/abs/2602.10370)); and symbolic regression applied to regional health expenditure as a predictive tool, endogeneity not addressed ([Rossetti et al. 2026](https://arxiv.org/abs/2610.04439), §3.1). Kuang & Lin (§3.1) revised in May 2026, still a fixed library and measurement noise only |

**Blind spots:** Semantic Scholar was rate-limited; OpenAlex undercounts citations to ML conference papers; very recent preprints may not be indexed yet; the searches used SR vocabulary, so work phrased as "sparse IV over a dictionary" was found only by the review.

**Refined gap.** Neighbouring work covers these pieces separately, never together:

| Piece | Covered by | Missing |
|---|---|---|
| IV correction of coefficients | Kuang & Lin 2026; Zeiringer et al. 2026 | Only measurement noise, fixed library, no formula search |
| Sparse term selection under endogeneity | Gautier & Rose; Fan & Liao 2014; Lin, Feng & Li 2015; Caner 2009 | Law must be linear in its parameters over a library fixed in advance |
| Causal constraints inside SR | SRIT | Variable selection only; assumes no unobserved confounders |
| Endogeneity-robust function estimation | NPIV / DeepIV / KIV / DeepGMM | No explicit formula |
| Formula from an NPIV fit | NPIV + symbolic distillation | Two steps; inherits NPIV instability; no selection theory |

**Target:** a **search over free-form formulas scored by instrument moment conditions** $E[y - f(X) \mid Z] = 0$, for **structural endogeneity** (unobserved confounding, simultaneity, choice) with **external instruments**, with a **consistent selection rule** and a finite-sample account of when recovery succeeds. This is exactly the setting that SRIT's authors leave open ("causal insufficiency"). The contribution must show gains over (i) library-based sparse IV on laws that are nonlinear in their parameters and (ii) NPIV → distillation, in finite samples and under weak instruments.

**Revised after the baseline comparison (§12.2).**
- **The core of the method is the selection rule.** It is MMSC, on the original data, over free-form candidate formulas, together with its theory (§7) and the failure diagnostics. The candidates can come from any generator: the one-step search, or PySR distilling an NPIV fit.
- **Distilling a sieve-2SLS fit gave candidates at least as good as the one-step search.** Scored by the rule of §12.2, they recovered the true form in 74–100% of runs against 66–92%; under the final rule of the method, on a second run of the same units, in 96% against 97% (§12.10).
- **The selection rule is what beats the literature.** Distillation with PySR's own choice (the literature's version) recovered the form in 2–52% of runs; library IV and SRIT-style did no better.
- **The method to present:** pool the candidates from several generators and score all of them by MMSC (tested on the full grid, §12.3).
- **Unchanged:** the theorems of §7 are about the selection rule, so they apply to any generator whose candidates include the true form.

**Revised after the full grid (§12.3).**
- **The instrument does its work when formulas are scored, not when they are generated.** Plain PySR's squared-error front, scored by MMSC, recovered the law as often as the IV-specific generators in designs D1, D2 and D4. In the strong-endogeneity power-law cells, PySR's own pick recovered the form in no run at any $n$, yet its front contained the form in every run and MMSC with the structure term selected it in 90–100% of runs. IV-specific generators matter where endogeneity changes the shape of $E[y \mid X]$ (simultaneity, D3).
- **Pooling did not beat the distilled front alone.** It adds coverage, but also wrong formulas that outscore the truth.
- **The selection rule needs a structure term.** Plain BIC lets near-duplicates of the law win even at $n = 50\,000$. Adding $w \cdot \text{nodes} \cdot \ln m$ (a per-node version of Theorem 2's $\log\lvert\mathcal S_L\rvert$) raised recovery from 55% to 64% and gave 96–100% at $n = 5000$ in the $n$-scaling cells. It does not remove every near-duplicate: from $n = 10\,000$ one still wins in one or two runs of twelve (83–100% recovery).
- **The method to present:** generate candidates cheaply (plain PySR, and PySR distilled from a sieve-2SLS curve), then select by MMSC with the structure term. Contribution: the selection rule, its theory (§7) and diagnostics.

**Revised after the budget experiment (§12.6).**
- **A fixed template library of economic shapes joins the candidate generators.** Scored like any candidate, it gives full coverage of the textbook shapes at no search cost and raises recovery where the moments separate the law (the quadratic labour law 20% → 90%; the saturation law in D1 33% → 58%).
- **A larger free search helps without the templates and adds nothing with them.** Eight times the budget raised coverage from 25% to 55% of runs and recovery from 11% to 28%. With the templates in the pool the same budget changes nothing overall (34% against 35%): the extra candidates bring extra wrong formulas that outscore the truth, Theorem 2's complexity channel and the pooling result of §12.3 again. The size of the candidate pool remains a cost.
- **Two limits are stated, not fixed:** a threshold law whose kink the instruments barely see (the kink law in D1–D3), and a bend that lies at the edge of the data ($\pi = 0.5$ labour supply). The diagnostic of §6.4 flags part of these cases; the rest are honest failures of identification, not of the method.

**Revised after the comparison of selection statistics (§12.7).**
- **The $J$ statistic of the selection rule takes one weight for all candidates.** It is Hansen's $J$ with a heteroskedasticity-robust weight estimated from the residuals of a pilot sieve-2SLS fit (§6.3). The usual two-step $J$, whose weight comes from each candidate's own residuals, scores a badly fitting formula leniently and loses recovery where the instruments separate the law weakly (60% against 64% on the balanced grid; 2% against 66% for the log law under the weak instrument).
- **A scalar common scale is not the answer either.** It is the best statistic under homoskedastic errors and fails under heteroskedastic ones (92% → 73% → 43% recovery as the heteroskedasticity grows, against 85%, 88% and 82% for the pilot weight).
- **The pilot weight is not uniformly better than the two-step statistic.** On the heteroskedastic design the two tie (26 runs won, 26 lost), and three results are less favourable to the method under the pilot weight than under the two-step statistic; §12.7 lists them.
- **The first Monte Carlo and the baseline comparison (§12.1, §12.2) use the two-step statistic and no structure term.** They did not save their candidate fronts, so they could not be rescored.

**Revised after the confirmatory evaluation (§12.11).**
- **The candidates of the method are the plain front and the templates.** The comparison of candidate sets on the development runs (§12.10) suggested that the plain search with the templates recovers the law more often than the four sources pooled. An evaluation specified before its data were drawn (748 runs on new seeds, with twelve laws drawn at random and a new design) tested it, with a rule fixed in advance for which set the paper would call the method. Over the 688 one-regressor runs the plain front with the templates recovers the form in 253 and the pool in 242 (59 runs recovered only by the first, 48 only by the second; exact $p = 0.33$), so by the rule the method is the plain front with the templates; with two regressors it is the plain front (39 runs of 60 against 38).
- **The equality hides two opposite differences.** On the laws that have a template the method recovers 198 of 320 runs and the pool 152; on the laws that have none the pool recovers 90 of 368 and the method 55 (on the laws drawn at random, 60 and 16 of 288). The distilled front brings near-duplicates of the simple laws and reaches forms the plain search does not. The pool is therefore reported as an extension, for a researcher who has reason to think the law is not a textbook form; this second reading was not pre-specified.
- **On textbook laws a menu without a search does better than either** (217 of 320), and off the menu it recovers nothing (0 of 368).
- **A report of agreement is about the function, not the form.** Of the 371 one-regressor runs reported as concordant, the selected function is within 0.2 sd of the law in 352 and has the form of the law in 197.
- **Standard errors of the selected formula are not confidence intervals for the law.** Estimated on an independent sample, nominal 95% intervals cover the law in 46–58% of runs; 76–87% when the form is recovered and 24–43% when it is not.
- **The applications were selected again with the candidates of the method** from the saved searches, and both selections are reported (§12.11). The tests of the fixed forms do not depend on the candidates; the selected formula does.

**Revised after the further analyses of the confirmatory runs (§12.12).**
- **The paper is organized around the difference between the function and the form.** Of the 688 one-regressor runs a candidate has the true form in 391, and it is selected in 253 of those; the selected function is within 0.2 sd of the law in 523. The three outcomes (the form, the function, the report) are tabulated apart.
- **A nonparametric band is the alternative to intervals for a selected formula, and it is wide.** A 95% sup-t band around the sieve-2SLS curve contains the law over the central 90% of the regressor in 60% of runs at the cross-validated sieve dimension, with a median half-width of 0.22 sd, and in 97% of runs with ten terms, with a median half-width of 2.45 sd.
- **The search is stochastic, so its repetition is part of the evidence.** The searches of 152 of the runs are repeated three times on the same data, and the verdict of the report is recomputed with the distance between formulas taken over the whole sample instead of with the 5% largest differences dropped.

## 5. Model and identification

- **Model:** $y = f_0(X) + u$ with $E[u \mid Z] = 0$; the target is $f_0$. The error is **additive**. Non-separable models (random coefficients, e.g. $y = w \cdot h$ with heterogeneous $w$) violate this and are out of scope for the paper; IV quantile regression ([Chernozhukov & Hansen 2005](https://doi.org/10.1111/j.1468-0262.2005.00570.x)) is the route to an extension *(beyond the paper)*.
- **Plain SR is biased:** at best it is consistent for $E[y \mid X] = f_0(X) + E[u \mid X]$. In design D1 (§8.1), $E[u \mid X] = \frac{\rho}{1+\pi^2}\log X$: for the log law the conditional mean has the right form with a biased coefficient; for every other law it has an extra $\log X$ term. Whether plain SR shows that term depends on its size relative to $f_0$. At the D1 defaults ($\pi = 1$, $\rho = 0.8$) it is $0.4\log X$, small next to $2x^{0.7}$, and in the first Monte Carlo plain PySR's own pick had the right power form in every default-setting run, with $a$ biased by 6% (§12.1).
- **Identification within the class.** Let $\mathcal F_L$ be the formula class (§6.1). We need only **restricted identification**:

$$f \in \mathcal F_L,\quad E[f(X) - f_0(X) \mid Z] = 0 \text{ a.s.} \;\Rightarrow\; f = f_0.$$

  Completeness of $X$ given $Z$ ([D'Haultfœuille 2011](https://doi.org/10.1017/s0266466610000368)) is sufficient but not necessary. The restricted condition can hold with discrete instruments, where full nonparametric identification fails ([Freyberger & Horowitz 2015](https://doi.org/10.1016/j.jeconom.2015.06.020)). Completeness is not testable in general ([Canay, Santos & Shaikh 2013](https://doi.org/10.3982/ECTA10851)), so we treat restricted identification as an assumption and measure how close it is to failing through the separation constant $\delta_L$ (§7).

## 6. Method

### 6.1 Formula class

- **Operators:** start with $\{+, -, \times, \div, \text{pow}, \log, \exp, \max\}$; add $\sin$ and $\cos$ only for laws that need them.
- **Size:** at most $L$ nodes.
- **Bounded constants:** $\lvert\theta_j\rvert \le C$. This is required, not cosmetic. Without it, terms like $a\sin(bx)$ with large $b$ can lower the moment criterion by fitting noise in directions the instruments barely see, and the theory (§7) needs a compact class.
- **Nesting constraints:** no $\exp(\exp(\cdot))$, no $\log(\log(\cdot))$, to keep formulas smooth and readable.

### 6.2 Criteria

Residual $r_i = y_i - f(X_i)$. Each criterion is minimized over formulas and their constants.

| Variant | Criterion | Assumptions and notes |
|---|---|---|
| **(a) Control function** | SR with MSE on $y$, template $f(X) + g(\hat v)$, $\hat v$ = first-stage residual | Needs a first stage $X = h(Z, v)$ invertible in $v$ with $E[u \mid v, Z] = E[u \mid v]$ ([Newey, Powell & Vella 1999](https://doi.org/10.1111/1468-0262.00037)), which is neither weaker nor stronger than $E[u \mid Z] = 0$. Fast and a strong baseline when it holds; design D2 breaks it |
| **(b) GMM with sieve instruments** *(the default, used throughout)* | $Q_n(f) = \hat g(f)^\top W \hat g(f)$, $\ \hat g(f) = \frac{1}{n}\sum_i b_K(Z_i)\, r_i$ | With 2SLS weights $W = (B^\top B/n)^{-1}$, $Q_n(f) = \frac{1}{n}\lVert A^\top r\rVert^2$, where $A$ is an orthonormal basis of the columns of $B$ (thin QR, computed once): $O(nK)$ per evaluation. **$K$ must be much larger than the number of constants**, otherwise a formula with $K$ or more constants can make the criterion exactly zero. A fixed set of unconditional moments can also lose identification ([Domínguez & Lobato 2004](https://doi.org/10.1111/j.1468-0262.2004.00545.x)), so $K$ grows with $n$. Optional second step: efficient $W$ from first-step residuals |
| **(c) Kernel MMR** | $Q_n(f) = \frac{1}{n^2}\, r^\top K_Z\, r$ | With an integrally strictly positive definite kernel, $Q = 0$ iff $E[r \mid Z] = 0$: all conditional moments at once ([Zhang et al. 2020](https://arxiv.org/abs/2010.07684)). Exact evaluation is $O(n^2)$, so use a Nyström or random-feature factor $K_Z \approx \Phi\Phi^\top$: then $Q_n = \frac{1}{n^2}\lVert \Phi^\top r\rVert^2$, **the same code path as (b)** |

(b) and (c) share one implementation: precompute an $n \times m$ matrix $A$ from $Z$ and score $\lVert A^\top r\rVert^2$.

### 6.3 Model selection

PySR returns a Pareto front (the best criterion at each complexity). Select from it with a consistent GMM model-selection criterion rather than an ad hoc $\lambda \cdot C(f)$:

- **Candidates.** The method selects among the Pareto front of a plain (squared-error) PySR search and the eleven templates of `symiv.templates`; with two or more regressors, for which there are no templates, among the plain front alone. The instrument is not used to generate candidates, only to refit, select and test them. This set was fixed by a rule written before the data of the confirmatory evaluation (§12.11). The development experiments (§12.6–§12.10) pooled four sources: the plain front, the front of a PySR search distilled from the sieve-2SLS curve, the path of a sparse-IV library and the templates; that pool is kept as an extension and reported next to the method.

- Refit the constants of each candidate by GMM and compute $\mathrm{MMSC}_n(s) = J_n(s) - (K - p_s)\ln n$ ([Andrews & Lu 2001](https://doi.org/10.1016/S0304-4076(00)00077-4)), where $p_s$ is the **number of free constants**, not the node count. With $K$ fixed across candidates this is $J_n(s) + p_s \ln n$ up to a constant. The rule used from the full grid on (§12.3–§12.7) adds a structure term:

  $$\mathrm{crit}_n(s) = J_n(s) + p_s\ln n + w \cdot \text{nodes}_s \cdot \ln m, \qquad w = 0.5,$$

  with $m$ the number of symbols in the alphabet. Ties go to fewer constants, then fewer nodes.
- **The statistic $J_n(s)$ scores every candidate with one weight** (the *pilot robust weight*):

  $$J_n(s) = n\min_{\theta}\ \hat g(s,\theta)^\top \hat\Omega^{-1}\hat g(s,\theta), \qquad \hat\Omega = \frac1n\sum_i b(Z_i)b(Z_i)^\top\bigl(y_i - \tilde f(X_i)\bigr)^2,$$

  where $\hat g(s,\theta) = \frac1n\sum_i b(Z_i)\,(y_i - f_s(X_i;\theta))$ and $\tilde f$ is a pilot estimate that does not depend on the candidates: the sieve-2SLS curve of $y$ on $X$ with the same instruments. This is Hansen's $J$ with a heteroskedasticity-robust weight that is the same for every candidate (`symiv.gmm.pilot_weight`; the default of `symiv.selection.select_mmsc`). Two other versions appear in the results:
  - the **two-step** statistic, Hansen's $J$ of each candidate after its own two-step GMM, with the robust weight of that candidate's first-step residuals. It is the statistic of the first Monte Carlo and of the baseline comparison (§12.1, §12.2), which also have no structure term. A weight that depends on the candidate scores a badly fitting formula leniently: its large residuals enter its own weight;
  - the **common-scale** statistic $n\hat Q_s/\hat\sigma^2$, with the 2SLS weight and one scalar scale for all candidates. The finite-sample theory (§7) is stated for it. It is efficient under homoskedastic errors and the wrong weight otherwise.

  §12.7 compares the three on the same candidates.
- For MMR: $n\,Q_n(s) + c\, p_s \ln n$, with $c$ calibrated by simulation.
- Cross-check: the moment criterion on held-out data (not held-out MSE, which favours $E[y \mid X]$). As a selection rule it did worse than BIC (§12.3).
- First Monte Carlo (§12.1; two-step statistic, no structure term): BIC recovered the true form most often (66–92%), then HQIC (52–68%), then AIC (28–40%). Even BIC lets contrived formulas with one extra constant through, because it does not account for the search over formula structures (§7).
- Full grid (§12.3; pilot robust weight):
  - **Add a structure term.** BIC plus $0.5 \cdot \text{nodes} \cdot \ln m$ is the best rule tested ($w = 1$ did equally well): 64% recovery against 55% for BIC on the pooled candidates (48 runs won, 5 lost; $p < 0.001$). It removes most of the near-duplicates that BIC admits at any $n$, not all of them. It costs recovery on the saturation law, whose true form is long.
  - **What did not help:** the cross-fitted moment criterion (28%), because over-parameterized formulas that contain the truth tie on held-out moments; doubling $K$ (56% against 55%; 17 runs won, 11 lost; $p = 0.35$).
  - **Kernel instruments (criterion (c))** did as well as splines, no better (55% against 55%; 17 runs won, 17 lost).

### 6.4 Inference after selection

Selection and inference use different data:

1. Split the sample: part A for search and selection, part B for everything reported.
2. On B: refit the selected formula's constants by efficient GMM; standard errors; Hansen $J$ test; weak-identification-robust (Anderson–Rubin type, [Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151)) confidence sets for the constants. The specification-test role that a [Horowitz (2006)](https://doi.org/10.1111/j.1468-0262.2006.00670.x) test would play is taken by $J$ and by the $S$ tests of item 4; Horowitz is cited, not run.
3. This is valid conditional on the selected formula. Uniformly valid inference after selection without splitting is not claimed ([Leeb & Pötscher 2005](https://doi.org/10.1017/S0266466605050036); [Berk et al. 2013](https://doi.org/10.1214/12-aos1077)) *(beyond the paper)*.
4. **Identification diagnostic** (`symiv.identification`; simulations in §12.4; [THEORY.md](THEORY.md) Proposition 5). After selection, report the first-stage $F$ of $X$ on the instruments, Anderson–Rubin intervals for the constants, and the **formula confidence set**: the candidate formulas whose Stock–Wright $S$ statistic the data do not reject. It contains the true form with probability at least $1 - \alpha$ whatever the instrument strength, so when a wrong formula is selected while the true form was a candidate, the set shows a second formula with probability at least $1 - \alpha$. The verdict is "identified", "weakly identified" (listing the formulas the data also allow) or "rejected" (no candidate of the selected form fits the moments). The paper calls the same three verdicts "concordant", "discordant" and "rejected": the code and the earlier result files print the first set of names, the paper and the files of §12.11 the second, and "concordant" says what the verdict establishes, agreement among the formulas the data do not reject to within $\tau = 0.2$ sd, which is a statement about the function and not about the form (§12.11). The distance the verdict uses drops the 5% of observations at which two formulas differ most (`distance` in the report; `distance_full` is the same over the whole sample); §12.12 recomputes the verdict with the second. The report compares candidates with one another, so it cannot see a feature of the law that every candidate misses. A **reduced-form check** (`symiv.reduced_form.control_function_deviation`, one regressor) is therefore added to it: the residual of the selected formula is regressed on a spline in $\log X$ after partialling out the first-stage basis, a spline in the first-stage residual and the gradient of the formula in its constants, and the size of what the spline still explains is the deviation, in sd of the fitted function. The amended verdict is concordant when the report is concordant and the deviation is at most 0.10. The check rests on a control-function condition ($E[u \mid X, Z]$ a function of the first-stage residual; Newey, Powell and Vella 1999), which is stronger than the moment restriction that the instruments give, and it can only withhold a verdict; §12.14, §12.15 and §12.16 test it, and in the last, on thirty-two new laws, 301 of the 347 positive verdicts that it keeps are within 0.2 sd of the law. Under the weak instrument (D5) the report flags 97% of the runs as weakly identified or rejected; where the instrument is strong and the selection right it flags 7% (§12.4).

### 6.5 Interpretation on real data

Real laws are rarely exactly in $\mathcal F_L$. Under misspecification, the GMM pseudo-true formula depends on the instrument basis and on $W$ ([Hall & Inoue 2003](https://doi.org/10.1016/S0304-4076(03)00089-7)); unlike least squares, there is no single natural projection. Report the selected formula across several bases (polynomial, spline, kernel) and weights, and treat stability as part of the evidence. As an empirical counterpart of $\delta_L$, report the criterion gap between the selected formula and the runner-up. **Done (§12.5):** the Engel application uses one basis (splines, $K = 9$–$12$) and one weight (the pilot robust weight of §6.3 for selection, the continuously-updated robust weight for the tests), and reports the formula confidence set and the fixed-form $S$ tests in place of a basis comparison; the stability check across bases and weights is left for the paper's robustness appendix *(beyond the paper)*.

### 6.6 Implementation (PySR)

- **PySR** ([Cranmer 2023](https://arxiv.org/abs/2305.01582)): custom criterion via **`loss_function`**, a Julia function `(tree, dataset, options) -> loss` ([docs](https://pysr.ai/api/)). `full_objective` is the deprecated name (see `pysr/deprecated.py`). No new search engine is needed.
- Pass $A$ into Julia as a global (via `juliacall`) before `fit`; use multithreading, not multiprocessing, so every worker sees it.
- `batching=False`: the projection needs all rows in their original order.
- The dataset holds only $X$; $Z$ enters only through $A$, so formulas cannot use the instruments.
- PySR's constant optimizer minimizes the same custom loss, so constants are fitted by the moment criterion with no extra code.
- Enforce $\lvert\theta_j\rvert \le C$ inside the loss (return a large loss otherwise); use `nested_constraints` for §6.1.
- Control function (a): `TemplateExpressionSpec(expressions=["f", "g"], variable_names=["x", "v"], combine="f(x) + g(v)")`.
- **Optional RL version** *(beyond the paper)*: Deep Symbolic Regression ([Petersen et al. 2021](https://arxiv.org/abs/1912.04871)), with reward $= -$ criterion.

## 7. Theory plan

> **What is proved ([THEORY.md](THEORY.md); three passes: the author's two, then two fresh-context referees, with a review log of what each pass found).**
> - **Theorem 1 (i)–(iii) is proved.** It holds for any candidate generator whose candidates contain a minimal true formula. Corollary 1.1 gives the parametric rate when the law is in the class. The split-sample intervals, $J$ test and AR sets of (iii) were simulated (§12.4): close to nominal on fresh samples, distorted on the selection sample, and only the AR sets survive the weak instrument.
> - **Which statistic the theorems cover.** Theorem 1 is stated for one criterion with a scale common to all candidates. The pilot-weight statistic of §6.3 is that case when the eigenvalues of its weight stay bounded and bounded away from zero. For a sieve dimension chosen from a finite grid this holds if the sieve fit of each dimension settles on a limit, which is not verified for the sample-quantile knots of the code (THEORY.md, Remark 5 after Theorem 1). Proposition 1.2 proves the same consistency and rate for the two-step statistic. Theorem 2 extends to a fixed weight by an argument that is sketched, not written out; for the pilot weight its bound holds on an event whose probability is not bounded (measured on 360 runs in §12.7, the event is far from holding with constants near one at $n = 1000$ and 2000, so the bound certifies nothing at those sample sizes), and not in the heteroskedastic design of §12.7, whose errors have unbounded conditional variance; for the two-step statistic its conditions are loose.
> - **Theorem 2 is proved with explicit constants**, for GMM with orthonormal instruments, sub-Gaussian errors and a bounded Lipschitz class, with two failure channels:
>   - a separation margin $n\delta_s/\sigma^2 - (p_0 - p_s)\kappa_n$, plus deviation terms of the same order $\log n$, for wrong formulas;
>   - a complexity condition for longer or more heavily parameterized formulas.
>
>   A per-node structure penalty removes the formula size from the bound up to the local deviation term, leaving $L$ only in $3\log L$ and in the level of that term (Corollary 2.2; the theory's $w \approx 5.8$ is conservative against the empirical $0.5$). Proposition 2.4 extends the bound to the code's sample-orthonormalized criterion and an estimated scale. Corollary 2.3 (candidates from an independent sample) was simulated: the mechanism holds, but for the power law, where recovery is hardest, selection on the full sample with the structure term does better (§12.4).
> - **Proposition 5** (new): an Anderson–Rubin confidence set for the formula, valid whatever the instrument strength, is the identification diagnostic of §6.4. On the full-grid runs it flags 97% of the weak-instrument runs and 7% of the strong-instrument runs whose selection was right, and covers the true form in 99% of the runs where it was a candidate (§12.4).
> - **Discrete instruments** (Proposition 4, parts (a)–(b)): formulas with $J$ or more constants can zero the criterion. Part (c) is a conjecture with its transversality hypothesis stated.
> - **Theorem 3(a)** (fixed $L$, misspecified) and **Theorem 3(b)** (growing $L$, compact support, any number of regressors) are proved; `max` gives a spline sieve for one regressor and Bernstein polynomials give one for several. Proposition 3.3 reduces rates to a modulus of injectivity on the formula sieve; bounding it is open.
> - **Two results were added with the rewrite of the paper around the function and the form** (their statements and proofs are in the paper, Section 3 and Appendix A; the names are the labels of the paper's source, and [REPLICATION.md](REPLICATION.md) §6.2 gives the printed numbers). Proposition 1.3 states (i) and (ii) of Theorem 1 for the pilot-weight statistic as the method computes it: one weight shared by all candidates, whose extreme eigenvalues are bounded in probability, and a second step that descends from the first-step refit and need not reach the minimum. It replaces the remark cited above as the result that covers the statistic of §6.3; the eigenvalue condition is still not verified for the sample-quantile knots of the code. Lemma 5 is a weak triangle inequality for trimmed root mean squares, which carries part (d) of Proposition 5 over to the distance the report computes: under the conditions of (d), agreement within $\tau$ puts the selected function within about $1.03\,\tau$ of the law in the root mean square that leaves out the tenth of the sample where the two differ most.
> - **Machine-checked:** the deterministic content of every result above (except Lemma 2, Corollary 1.1 and Lemma 4(b), whose proofs apply cited theorems, and Proposition 1.2 and Lemma 5, which were added after the formalization and are not machine-checked) is formalized in Lean 4 with Mathlib ([lean/](lean/), [lean/REPORT.md](lean/REPORT.md)); the deterministic steps of Proposition 1.3 are in `lean/SymbolicIV/PilotWeight.lean`; the probabilistic tools Mathlib lacks enter as hypotheses. The check found a missing assumption in Theorem 3(a) ($\hat\sigma^2 = O_p(1)$) and a vacuous quantifier order in Proposition 4(b); both are repaired (THEORY.md §9, fourth pass).
>
> The plan below is kept as written.

**Setting.** $\mathcal S_L$ is the finite set of expression trees with at most $L$ nodes over the operator set. Tree $s$ has $p_s$ constants in $\Theta_s = [-C, C]^{p_s}$, and $\mathcal F_L = \{f_s(\cdot\,;\theta)\}$. The estimator is

$$(\hat s, \hat\theta) \in \arg\min_{s,\,\theta}\; Q_n\big(f_s(\cdot\,;\theta)\big) + \mathrm{pen}_n(s), \qquad \mathrm{pen}_n(s) \propto p_s \ln n / n.$$

Let $T h = E[h(X) \mid Z]$.

**Assumptions.** (A1) $E[u \mid Z] = 0$ with finite second moments. (A2) Restricted identification (§5). (A3) Each $f_s(x;\theta)$ is continuous in $\theta$ with a square-integrable envelope (protected operators, bounded support). (A4) For (c), a bounded ISPD kernel; for (b), $K_n \to \infty$, $K_n/n \to 0$, with a basis whose span is dense.

| Result | Target statement | Tools | Feasibility |
|---|---|---|---|
| **Theorem 1: consistency and selection (well-specified)** | If $f_0 \in \mathcal F_L$ with $L$ fixed, $\mathrm{pen}_n \to 0$ and $n\,\mathrm{pen}_n \to \infty$: (i) $\lVert \hat f - f_0\rVert_{L^2} \to_p 0$; (ii) with probability $\to 1$, the selected tree represents $f_0$ with the fewest constants; (iii) on the split sample, $\sqrt n(\hat\theta - \theta_0)$ is asymptotically normal under the usual rank condition (pointwise, not uniform) | Extremum-estimator consistency ([Newey & McFadden 1994](https://doi.org/10.1016/S1573-4412(05)80005-4)); consistent GMM model selection (Andrews & Lu 2001); degenerate $U$-statistics for MMR at the truth; [Andrews & Cheng (2012)](https://doi.org/10.3982/ECTA9456) for over-parameterized trees whose extra constants are unidentified | **High.** Mostly known tools; the work is careful bookkeeping (trees that represent the same function, nested trees) |
| **Theorem 2: finite-sample selection bound** (the "short formulas regularize" claim, made precise) | Separation $\delta_L = \min_{s:\, f_0 \notin f_s(\cdot;\Theta_s)}\ \min_{\theta}\ \lVert T(f_s(\cdot\,;\theta) - f_0)\rVert^2$. By (A2) and compactness, $\delta_L > 0$ even though $T^{-1}$ is unbounded. Target form: $P(\text{wrong tree}) \le \exp\{\log\lvert\mathcal S_L\rvert + p_{\max}\ln n - c\,n\,\delta_L^2\}$ | Uniform concentration over a finite union of Lipschitz-parameterized classes (bounded kernel or envelope); covering numbers | **Medium-high.** The main new result. It predicts that recovery tracks $n\,\delta_L^2$, and that $\delta_L$ shrinks with weaker instruments, larger $C$ and larger $L$. These predictions are testable in the Monte Carlo, where $\delta_L$ can be computed |
| **Theorem 3: misspecified, growing $L_n$** (consistency proved in THEORY.md on a compact support; rates and unbounded supports *beyond the paper*) | $\bigcup_L \mathcal F_L$ as a nonlinear sieve in penalized sieve minimum distance (Chen & Pouzo 2012; Chen 2007): consistency of $\hat f$ when $f_0 \notin \mathcal F_L$ for every fixed $L$ | Nested classes ($\mathcal F_L \subseteq \mathcal F_{L+1}$); lower-semicompact penalty from bounded constants; approximation inherited from the polynomial sub-sieve contained in $\mathcal F_L$ | **Consistency: medium. Rates: low.** The ill-posedness measure of a nonlinear, non-convex sieve is not standard; possibly a separate paper |
| Proposition (conjecture): discrete instruments | With $Z$ taking $J$ values, restricted identification holds generically in the distribution of $X \mid Z$ when $J > p_{\max}$ | Transversality for analytic families | Parts (a)–(b) proved in THEORY.md (formulas with $\ge J$ constants can zero the criterion); the generic part is Conjecture 4 (c), *beyond the paper* |

**Not claimed:**

- Guarantees for the genetic-programming search itself. The theorems concern the global minimizer, or any near-minimizer within $o_p(\mathrm{pen}_n)$. The Monte Carlo separates **search failures** (the true formula has a lower penalized criterion than the one found) from **statistical failures** (the estimator itself prefers a wrong formula).
- Uniformly valid inference after selection without sample splitting.

**Evidence from the first Monte Carlo (§12.1).** Failures were statistical, not search failures (2 of 200 runs). Both kinds of error that Theorem 2 has to cover appeared:
- a simpler wrong formula winning when separation is small ($x + c$ against $2x^{0.7}$ with $\pi = 0.7$, $n = 2000$); part of this failure is a property of the two-step statistic those runs selected with, not of weak separation alone (§12.7);
- a contrived formula with one extra constant winning because it fits the moments slightly better. The best of many structures beats a per-constant $\ln n$ penalty, which is why the bound carries a $\log\lvert\mathcal S_L\rvert$ term.

**Evidence from the baselines (§12.2).** The theorems are about the selection rule, not the search. The baseline comparison shows that is where the value lies: the same rule applied to candidates from a distilled NPIV fit did better than the one-step search under the rule of that section, and as well as it under the final rule (§12.10). For the theory, the candidate set can come from any generator; what matters is whether it contains the true form and how many competitors it adds (the $\lvert\mathcal S\rvert$ in Theorem 2).

**Evidence from the full grid (§12.3).**
- **The limit of Theorem 1 is approached only with a structure term, and not fully.**
  - With BIC + structure, recovery reached 96–100% at $n = 5000$ (50 seeds) for every generator in the $n$-scaling cells, and 83–100% from $n = 10\,000$ to $50\,000$ (12 seeds per cell).
  - With BIC alone, 1–3 of 12 runs chose a near-duplicate of the power law at every $n$ from $10\,000$. These formulas have the same number of constants as $f_0$ but more nodes. An example is $(x\,e^{x/\max(c,\,x)})^{\theta}$, which equals $e^{\theta}x^{\theta}$ wherever $x > c$. With the structure term one such formula still wins in one or two runs of twelve.
- **The separation that predicts selection is not $\delta_L$ over all wrong trees.** Measured that way it was about 0 in every cell, so it cannot tell apart the cells where selection works, for two reasons:
  - trees with more constants than $f_0$ approximate it arbitrarily well;
  - with a 4-point instrument (D4), a tree with 4 constants can set the criterion to zero (Proposition 4(a)–(b), when its moment equations have a solution within the constant bound).
- **The quantity that matters is a penalty-adjusted margin:** $\min_s\,[\,n\delta_s/\sigma_u^2 - (p_0 - p_s)\ln n\,]$ over wrong trees with $p_s \le p_0$. Across 32 cells it tracked recovery given coverage (Spearman 0.57, $p < 0.001$): 76% when positive, 26% when not.
- **Revised target for Theorem 2.** The bound should have two terms:
  - a separation term over wrong trees with $p_s \le p_0$, using this margin;
  - a complexity term ($\log\lvert\mathcal S_L\rvert$) for the noise-fitting channel of trees with more constants.

  Near-duplicates make $\delta_s$ arbitrarily small at a fixed size, so the structure penalty belongs in the estimator, not only in the bound.

## 8. Experiments

### 8.1 Monte Carlo

The econometrician sees only $(y, X, Z)$.

**Designs**

| Design | Data-generating process | Purpose |
|---|---|---|
| D1 Confounding | $Z, v, \varepsilon \sim N(0,1)$ independent; $X = \exp(\pi Z + v)$; $u = \rho v + \sigma\varepsilon$ | Baseline. $X > 0$, so log and power laws are defined. $E[y \mid X]$ has an extra $\frac{\rho}{1+\pi^2}\log X$ term (§5). Control-function assumptions hold with the first stage on $\log X$ |
| D2 Heteroskedastic first stage | $X = \exp(\pi Z + \sigma(Z)\, v)$, $\sigma(Z) = e^{\gamma Z}$ | IV condition holds; control function fails, because $E[u \mid \hat v, Z] = \rho\,\hat v/\sigma(Z)$ depends on $Z$ |
| D3 Simultaneity | $y = f_0(X) + u$ with $f_0$ increasing (a supply curve), and $y = -\kappa\log X + \gamma Z + e$ (demand, shifted by $Z$); solve for the equilibrium $X$ numerically | Endogeneity from equilibrium, not from an omitted variable. All laws of the table below except the two-regressor one are increasing |
| D4 Discrete instrument | $Z$ uniform on $J$ points | Restricted identification with small $J$ (tests the conjecture in §7) |
| D5 Weak instrument | D1 with $\pi \to 0$ | Degradation ([Staiger & Stock 1997](https://doi.org/10.2307/2171753)); the method should report weak identification rather than a confident formula |
| D7 Held out: other distributions | D1 with $Z$ uniform on $(-\sqrt3, \sqrt3)$ and $v, \varepsilon$ Student-$t(5)$ scaled to unit variance; $\pi = 0.8$, $\rho = 0.6$, $\sigma = 0.7$ | Not used to choose any setting of the method (§12.8): bounded instrument, heavy-tailed shocks |
| D8 Held out: non-monotone first stage | $X = \exp(\pi (Z^2 - 1)/\sqrt2 + v)$; $\pi = 1$, $\rho = 0.8$, $\sigma = 0.5$ | Not used to choose any setting of the method (§12.8): $X$ is uncorrelated with $Z$, and the instrument works only through the nonlinear terms of the sieve |
| D9 Nonlinear confounding (confirmatory) | D1 with $u = \rho\,(v + (v^2 - 1)/\sqrt2)/\sqrt2 + \sigma\varepsilon$ | Used only in the confirmatory evaluation (§12.11) and fixed before any run on it: $E[u \mid X]$ is not linear in $\log X$, so $E[y \mid X]$ is not the law plus a multiple of $\log X$, the case in which a search on squared error has the law on its front |

**Laws**

| Law | Formula | In a finite library? |
|---|---|---|
| Log | $a + b\log x$ | Yes: library IV should succeed |
| Power | $a\,x^{\theta}$, $\theta = 0.7$ | No: nonlinear in $\theta$ |
| Kink | $a x + b\max(x - c, 0)$ | No: unknown $c$ |
| Saturation | $a x/(b + x)$ | No |
| Two regressors | $A\,x_1^{\alpha} x_2^{\beta}$, two instruments | No |
| Held out: shifted log | $2\log(1 + 1.5x)$ | No |
| Held out: inverse | $3 - 1.2/x$ | Yes: $1/x$ is a library term |
| Held out: exponential saturation | $3(1 - e^{-0.8x})$ | No |
| Held out: shifted power | $1 + 2x^{0.4}$ | No |

The four held-out laws are used in §12.8 and, on new seeds, in §12.11. They and designs D7 and D8 were fixed, and committed, before any run on them; no template (`symiv.templates`, §12.6) has the form of any of them. The log, power, kink and saturation laws each have a template ("laws on the menu"); the two-regressor law has none, because the templates are functions of one regressor.

**Laws drawn at random (§12.11 only).** Twelve laws drawn from the grammar of the search itself: trees of depth at most three over $+$, $-$, $\times$, $/$, powers, $\log$ and $\exp$ with $x$ and constants as leaves, from a generator with a fixed seed. A tree is kept if it has two or three free constants and at most twelve nodes, is finite on a reference sample of the D1 regressor with a standard deviation between 0.3 and 6, is not affine, has locally identified constants, and has the form neither of a law used in any earlier experiment nor of one already drawn; the first twelve kept, of 1,715 drawn, are the laws ([`experiments/phase12/laws.json`](experiments/phase12/laws.json); listed in §12.11). None has the form of a template, which was recorded and not selected on.

**Vary** (as planned): instrument strength $\pi$; $n \in \{10^3, 10^4, 10^5\}$; endogeneity $\rho$; noise; $J$ (D4); constant bound $C$; operator set; $K$ for (b) and bandwidth for (c). **Varied (§12.1–§12.3):** $\pi$ and $\rho$ jointly (default, strong and weak settings); $n$ from 1,000 to 50,000; the operator set (without `max`); $K$ (in the first Monte Carlo, and $2K$ at selection); $C$ (first Monte Carlo); spline against kernel instruments; the weight of the selection statistic, on the saved candidates and on a variant of D1 with conditionally heteroskedastic errors (§12.7). **Not varied:** the noise level, $J$ in D4, $\rho$ on its own and $C$ beyond the first Monte Carlo: a robustness appendix if cheap (§9.1).

**Metrics**

- **Form recovery** (primary): the found formula reproduces $f_0$ exactly once its constants are refit to the noise-free $f_0$, and has no more constants than $f_0$. This is robust to rearrangement ($\log(c\,x^k)$ vs. $a + b\log x$) and to noise in the estimated constants. The constants of $f_0$ are counted on its expression tree: $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ have two parameters and three constants on their trees, and three is the bound for them. An earlier version of the check used two for these two laws and so counted an exact formula for them as a failure; §12.8 and §12.10 are computed with the corrected count, and only the rows of these two laws changed. SRBench's SymPy check (difference or ratio simplifies to a constant) is reported alongside, but estimated constants rarely match exactly.
- $\lVert \hat f - f_0\rVert_{L^2}$ in sample and **outside the training support** (extrapolation), and the bias of the constants when the form is right. Form recovery alone misses the case where plain SR finds the right form with biased constants.
- Implied elasticities $x f'(x)/f(x)$ at quantiles of $X$.
- Search failures vs. statistical failures (§7).
- Recovery against the computed $\delta_L$ (checks Theorem 2).
- Runtime.

**Baselines**

| Baseline | Why |
|---|---|
| Plain PySR | Shows the bias |
| SRIT ([code](https://github.com/Super-SUM-Plus/SRIT)) | Closest "causal SR"; assumes no unobserved confounders |
| Oracle 2SLS with the true form | Upper bound |
| 2SLS with a wrong form | Cost of guessing the form |
| Sieve 2SLS (B-splines), KIV, DeepIV (DFIV not run) | Nonparametric IV; no formula |
| **NPIV → PySR distillation** | Main two-step competitor (§3.2) |
| **Library + sparse IV** (PySR-style term library; Lasso on instrument-projected data; STIV cited, not implemented) | Main competitor for laws linear in parameters (§3.2) |
| Control-function SR, variant (a) | Cheap alternative; should win on D1 and lose on D2 |

**Expected results** (stated so that they can fail), with outcomes from §12.1–§12.3:

- Plain SR returns a wrong formula or the right form with biased constants, depending on how large the endogeneity term is relative to $f_0$. **Confirmed.**
  - Its bias matches $\rho/(1+\pi^2)$.
  - On the full grid (§12.3): wherever it finds the log-law form, its slope is 2.38–2.80 against a true value of 2; under simultaneity (D3) it never finds the form.
- Library IV matches symbolic IV on the log law and fails on power, kink and saturation. **Confirmed once the library is scored by MMSC.**
  - Its Lasso path scored by MMSC recovers the log law in 75–94% of runs in D1–D4.
  - Cross-validated Lasso managed only 28–52% (§12.2).
  - It never recovers the other laws.
- One-step symbolic IV beats NPIV → distillation when the NPIV fit is unstable (weak instruments, small $n$, extrapolation). If it does not, the paper is repositioned (§3.2). **Refuted when the distilled candidates are scored by MMSC; repositioned (§4).** On the full grid (§12.3), even plain SR's candidates did as well when scored by MMSC.
- Control-function SR wins on D1 and loses on D2 (§8.1 baselines table). **Confirmed.**
  - It gives the lowest errors on D1; on D2 its form recovery falls to 0% (power law) and 42% (log law).
  - Raising $\gamma$ did not make it fail more, because $\gamma$ also strengthens the first stage (§12.3).
- Recovery tracks $n\,\delta_L^2$. **Supported in a corrected form (§7, §12.3):** recovery tracks a penalty-adjusted margin over wrong formulas with at most $p_0$ constants, not $\delta_L$ over all trees.
- Degradation under weak instruments is documented as part of the contribution. **Documented.** With $\pi = 0.1$ (D5), the selected formula has the true form in 66% of runs for the log law and 24% for the power law (50 seeds each), and in none for the other three laws. A recovered form is not an identified function there: selected formulas err by 0.2–0.6 sd in sample, and the recovered log formulas have a median slope of 2.31 against the true 2. The identification diagnostic (§6.4) flags 97% of the D5 runs as weakly identified or rejected (§12.4).

### 8.2 Simulated economic environments

- **Supply and demand with endogenous prices** (D3): in the simulation the target is the supply curve, identified by a demand shifter. The applications (§12.5) add the mirror image, design **D6**: quantity $= f_0(p) + u$ is a decreasing demand curve, the supply equation $q = \kappa\log p + \gamma Z + e$ is shifted by a cost shifter $Z$, and the price is set by equilibrium. Demand laws: constant elasticity $3p^{-0.5}$, log-linear $6 - 1.5\log p$ (in the library), hyperbolic $6/(1 + p)$. Results in §12.5.
- **Labour supply:** hours $= f_0(w) + u$ with a backward-bending $f_0$. The wage is endogenous because unobserved taste for work is correlated with productivity; the instrument is an exogenous wage shifter (e.g., a simulated tax reform). **Simulated (§12.5):** design D1 with $\pi = 0.5$ and the laws $8w\,e^{-0.5w}$ (a hump) and $5 + 2\log w - 0.6(\log w)^2$ (the textbook quadratic in logs, in the library); neither shape was in the grid of §12.3. Results in §12.5.
- *Dropped:* earnings $=$ wage $\times$ hours with heterogeneous wages. It is not additive: $u = (w - \bar w)\,h$, and $E[u \mid Z] \neq 0$ because hours respond to $w$. In logs it becomes additive, but then the "law" is an identity with coefficient 1. The motivation that earnings risk partly reflects hours choices ([Halvorsen et al. 2024](https://academic.oup.com/jeea/article-abstract/22/2/617/7251473); [Kaplan & Violante 2010](https://www.aeaweb.org/articles?id=10.1257%2Fmac.2.4.53)) belongs to the non-separable extension (§5).

### 8.3 Real applications with known answers

| Application | Data | Instrument | Known answer | Role |
|---|---|---|---|---|
| **Engel curves** ([Blundell, Chen & Kristensen 2007](https://doi.org/10.1111/j.1468-0262.2007.00808.x)) | Public: BCK's own FES 1995 extract, the `Engel95` data frame shipped with the R package [`np`](https://cran.r-project.org/package=np) (1,655 married couples with an employed head aged 25–55; 7 budget shares, log total expenditure, the head's log earnings, a children indicator). No registration or affiliation is needed: extract `np/data/Engel95.rda` from the CRAN tarball and convert it with `pyreadr` into `data/engel95.csv` (git-ignored) | Household head's earnings, for log total expenditure | Budget shares linear in log expenditure (Working–Leser) for food; quadratic in log expenditure for some goods ([Banks, Blundell & Lewbel 1997](https://doi.org/10.1162/003465397557015)) | **Primary:** continuous instrument and a formula-shaped answer |
| **Engel curves on a larger survey** | Public: Mexico's household income and expenditure survey, [ENIGH 2022](https://www.inegi.org.mx/programas/enigh/nc/2022/) (INEGI open microdata; the household summary table `concentradohogar`, 90,102 households). No registration is needed: `fetch_data.py --only enigh` downloads the CSV archive and writes `data/enigh2022.csv` (git-ignored). Sample, fixed before any run: nuclear households with a head aged 25–55, wage income and monetary expenditure, 32,007 households in 9,003 primary sampling units; 8 budget shares | The household's wages and salaries, for log total monetary expenditure | The same forms, on a sample twenty times larger than the FES extract | **A case with a strong instrument and a large sample**, in which the report can say more than "weakly identified"; tests clustered by primary sampling unit |
| **Demand for refrigerated orange juice** ([Montgomery 1997](https://doi.org/10.1287/mksc.16.4.315)) | Public: the `orangeJuice` data of the R package [`bayesm`](https://cran.r-project.org/package=bayesm) (Dominick's Finer Foods: 83 stores, 11 products, 121 weeks, 106,139 store-product-weeks with price, margin, feature and deal). `fetch_data.py --only oj` extracts it from the CRAN tarball into `data/orangejuice_yx.csv` (git-ignored) | Log wholesale cost, price × (1 − margin), for the product's price | Constant-elasticity or semi-log demand, the two forms in common use; they imply different pass-through | **A case in which the rows are not independent:** the cost varies almost only by week, so the tests are clustered by week |
| **Gasoline demand** ([Blundell, Horowitz & Parey 2012](https://doi.org/10.3982/QE91); earlier nonparametric estimates in [Hausman & Newey 1995](https://doi.org/10.2307/2171777)) | US National Household Travel Survey 2001 (public) | Distance from the Gulf of Mexico (price shifter) | Price responsiveness that varies with price and income | **Secondary:** comparison with shape-restricted NPIV. Not run; deferred (§11) |
| Returns to schooling ([Angrist & Krueger 1991](https://doi.org/10.2307/2937954)) | Public: the Mastering 'Metrics extract `ak91.dta` (329,509 men born 1930–39), downloaded by `fetch_data.py` into `data/` (git-ignored) | Quarter of birth | None usable for functional form | **Stress test only.** The instruments are weak ([Bound, Jaeger & Baker 1995](https://doi.org/10.1080/01621459.1995.10476536)), discrete, and shift schooling only near the compulsory-schooling margin, so they cannot identify a functional form over the whole range. Success means the method reports weak identification instead of a confident formula |

## 9. Deliverables and venues

- **Open-source package:** symbolic IV on top of PySR: the criteria (a)–(c), the candidate generators including the template library, MMSC selection with the structure term, split-sample inference and the identification diagnostic (all in `src/symiv`, §13), plus the Monte Carlo benchmark suite (designs D1–D6 × laws). The public API and its documentation remain to be written (§11).
- **Paper:** an ML venue (NeurIPS / ICML causality tracks) needs §8 plus Theorems 1–2. An econometrics journal (*Journal of Econometrics*, *The Econometrics Journal*) needs full proofs of Theorems 1–2, and ideally the consistency part of Theorem 3.
- **Data:** no confidential data and no institutional access. The applications use public files (the `Engel95` data of the R package `np` and INEGI's open ENIGH 2022 microdata for the Engel curves; the `orangeJuice` data of the R package `bayesm`; the Mastering 'Metrics extract for Angrist–Krueger), downloaded by the user into `data/` and not redistributed. The full FES/LCF files at the UK Data Service are not needed.

### 9.1 Scope of the paper

**In the paper** (`paper/main.tex`): the selection rule with the structure term, the template library and the identification report (§6.3–§6.4, §12.6); Theorem 1 with Corollary 1.1, Proposition 1.3 on the pilot-weight statistic, Proposition 5 with Lemma 5 on trimmed distances, and a table of where the procedure as run departs from the one the results are about (names as in §7; [THEORY.md](THEORY.md)); the confirmatory evaluation, which is the paper's first evaluation, with a summary of the analyses added to it (§12.11, §12.12); the second evaluation, on laws outside the formula class (§12.13); the third and the fourth, of the report with a reduced-form check (§12.14, §12.15); the fifth, of the same report on thirty-two new laws against four baselines, with the size of the report's test (§12.16); the Engel curves on two surveys, with the functionals of the food-at-home curve across the forms that the data do not reject (§12.16), and in brief the orange-juice demand and the Angrist–Krueger stress test (§12.5, §12.9, §12.11).

**In the supplement** (`paper/supplement.tex`, numbered with an S): the remarks and discussion that go with the results of the paper; the analyses of the first evaluation made after its results were read, with the two bands for the function (§12.12), and the secondary outcomes of the second evaluation (§12.13); Proposition 1.2 on the two-step statistic, Theorem 2 with its corollaries, Proposition 4 (a)–(b) and Theorem 3 (a) and (b) on a compact support, with their proofs; the development experiments, which are not an evaluation of the method: the evaluation of the four-source pool, the Monte Carlo, the budget experiment, the comparison of selection statistics and the comparison of candidate sets (§12.1–§12.4, §12.6–§12.8, §12.10); the simulated economic environments and the four applications in full, each with the selection of the pool and that of the method (§12.5, §12.9, §12.11); additional tables.

**Beyond the paper**, stated there as open problems or future work and marked *(beyond the paper)* wherever they appear in this file and in THEORY.md:
- rates of convergence for growing formula size (THEORY.md Proposition 3.3 reduces them to a sieve modulus; bounding it is open);
- Theorem 3 (b) on an unbounded support;
- Theorem 2 for the exact kernel criterion, and for the estimation error of an efficient weight under heteroskedasticity, which is the case of the pilot-weight statistic the experiments select with (§6.3);
- the choice of the pilot for that weight (a sieve-2SLS curve with a cross-validated dimension), which was not varied, and the convergence of the fixed-dimension sieve fit behind its weight, which is not verified;
- Conjecture 4 (c), generic identification with fewer constants than instrument support points;
- the reinforcement-learning search variant (§6.6);
- non-separable models and the IV-quantile extension (§5, §10);
- uniformly valid inference after selection without sample splitting (§6.4);
- the remaining Monte Carlo variations ($\rho$ on its own, the noise level, $J$ in D4, the bound $C$): a robustness appendix if cheap, not a requirement.

## 10. Risks

| Risk | Mitigation |
|---|---|
| Weak instruments; identification failure (completeness not holding) | Designs D4–D5; weak-ID-robust confidence sets; report the criterion gap to the runner-up; Angrist–Krueger stress test. **Outcome:** the identification diagnostic of §6.4 flags 97% of the D5 runs and 7% of the strong-instrument runs whose selection was right (§12.4) |
| Oscillatory formulas exploit ill-posedness | Bounded constants, restricted operators, nesting constraints (§6.1) |
| Criterion ties at zero with finite $K$ | $K$ much larger than the number of constants and growing with $n$, or MMR (§6.2) |
| Noisier, non-convex search (the moment criterion is flatter than MSE) | Several restarts; seed with the plain-SR front; report search failures separately (§7). **Outcome (§12.1):** only 2 of 200 failures were search failures at $n = 2000$ |
| Selection, not search, is the bottleneck: a penalty too weak for the size of the search space (contrived formulas win) or too strong for weak separation (simpler wrong formulas win) | **Outcome (§12.3):** a structure term repairs most of the first failure (64% vs. 55% recovery; 96–100% at $n = 5000$, 83–100% beyond, where a near-duplicate still wins in one or two runs of twelve). The cross-fitted criterion, larger $K$ and dropping `max` did not help. The second failure is what the separation margin measures (§12.3); a selection statistic whose weight depends on the candidate makes it worse (§12.7) |
| The search never proposes the law (laws with a threshold or a ratio) | **Realized (§12.3):** no generator produced the kink law in more than 33% of runs, and the saturation law appeared in 25–58% of runs in D1–D4. **Tested (§12.6):** a fixed library of economic-shape templates gives full coverage and recovers the quadratic labour law (20% → 90%) and the saturation law in D1 (33% → 58%) where the moments separate them; an eight-fold search budget raises coverage (25% → 55%) and, without the templates, recovery (11% → 28%), but adds nothing once the templates are in the pool (34% against 35%), because more candidates also bring more wrong formulas that outscore the truth. The kink law is recovered in one run of 24 with its template in the pool and in none without: a limit the paper states |
| The selection statistic favours badly fitting formulas, or depends on homoskedastic errors | **Tested (§12.7):** the two-step $J$, with a weight per candidate, loses recovery where separation is weak; a scalar common scale collapses under heteroskedastic errors (92% → 43%). The method uses one robust weight from a pilot fit. It is not uniformly better than the two-step statistic (a tie on the heteroskedastic design), and the pilot was not varied |
| Library IV or NPIV → distillation match the method | Laws outside any finite library; if the one-step method does not win, reposition (§3.2). **Realized for distillation (§12.2):** distillation + MMSC beat the one-step search under the rule of that section and matches it under the final rule (§12.10), so the contribution was repositioned to IV-scored selection over candidates (§4) |
| Misspecification on real data | Stability across instrument bases and weights (§6.5) |
| Additive-error assumption fails | Out of scope for the paper; IV quantile extension (§5) *(beyond the paper)* |
| Inference after the search has selected the formula ([Berk et al. 2013](https://doi.org/10.1214/12-aos1077); [Belloni et al. 2012](https://doi.org/10.3982/ecta9626); [Chernozhukov et al. 2018](https://doi.org/10.1111/ectj.12097)) | Sample splitting (§6.4) |
| Compute: exact MMR is $O(n^2)$ per evaluation | Low-rank factor (§6.2) |

## 11. Checkpoints

The work was organized in eighteen phases, from the literature check (Phase 0) to the paper and the package (Phase 7), a comparison of selection statistics (Phase 8), an evaluation of the resulting method on the main grid, across instrument strengths and on held-out laws and designs (Phase 9), two further applications to real data (Phase 10), a set of checks of the evaluation and of the applications made after an independent read of the paper (Phase 11), a confirmatory evaluation specified before its data were drawn, which decided the candidate set of the method (Phase 12), further analyses of the runs of that evaluation, made for the rewrite of the paper around the difference between the function and the form and in answer to referee reports (Phase 13), a second evaluation specified before its data were drawn, on laws that no formula of the search can represent, with an intermediate instrument, a heteroskedastic error, a second sample size and new random laws (Phase 14), a third evaluation specified before its data were drawn, which tests the report amended with a reduced-form check on twelve new laws outside the formula class and four textbook laws (Phase 15), and a fourth evaluation specified before its data were drawn, which tests the amended report on new samples of those sixteen laws at four times the sample size, under a heteroskedastic error and with an instrument of intermediate strength (Phase 16), and a fifth evaluation specified before its data were drawn, which tests the amended report on thirty-two new laws outside the formula class, of four kinds, in seven settings and against four other estimates, with a study of the size of the report's test, of the sensitivity of the output to three tuning constants and of the use of the output in an application (Phase 17). Phases 2 to 11 are the experiments on which the method was developed; Phase 12 is the test of it, Phase 13 describes the runs of Phase 12 further without changing the method, Phase 14 tests the same method where Phase 12 did not, Phase 15 tests a check that was added to the report after Phase 14 was read, Phase 16 tests that check where Phase 15 did not, and Phase 17 tests it on laws that neither used. Each list below records what a phase set out to do, what was done and when, and what remains. The results are in §12, whose subsections name the phase that produced them.

The selection rule differs between phases. Phases 2 and 3 select with the two-step $J$ statistic and BIC without a structure term (§6.3); they did not save their candidate fronts, so the numbers of §12.1 and §12.2 are those of that rule, and Phase 11 gives both rules on a second run of the same units. Phases 4 to 7 saved every front, and the figures quoted for them below and in §12.3–§12.6 are computed from those fronts with the pilot robust weight and the structure term. Phase 8 compares the statistics. Phases 9 and 10 use the rule of Phases 4 to 7 with the templates among the candidates; Phase 10 clusters the weights and the tests. Phase 11 changes nothing in the method: it re-analyses the saved searches of Phases 9 and 10 under their rule, simulates from the ENIGH sample with the application's own code, and runs the units of Phases 2 and 3 again with every front saved, so that each candidate list is selected under the rule of those two phases and under the rule of Phases 4 to 10. Phase 12 keeps that rule and compares candidate sets under it; from Phase 12 on, "the method" is the plain front with the templates (the plain front alone with two or more regressors), and the four sources pooled, the method of Phases 9 to 11, is called "the pool". The recovery check counts the constants of a law on its tree from Phase 12 on (§8.1), and Phases 9 and 11 were analysed again with that count. Phase 13 uses the rule and the candidates of the method as Phase 12 fixed them, on the 688 one-regressor runs of Phase 12; only its repetition of the searches runs new ones. Phase 14 uses the same rule and candidates, with one plain search per run, on new laws, settings and seeds. Phase 15 does the same on further new laws and seeds; the selection and the report are unchanged, and the verdict is amended: it is concordant when the report is concordant and the control-function deviation of the selected formula is at most 0.10 (§6.4). Phase 16 uses the method, the check and the amended verdict of Phase 15 unchanged, with one plain search per run, on new samples of the laws of Phase 15. Phase 17 uses the same method, check and amended verdict on new laws, settings and seeds; its second searches, its distilled fronts and its other candidate sets are comparisons, and the verdict that it evaluates is that of the plain front with the templates.

### Phase 0: literature and novelty
- [x] OpenAlex, arXiv, GitHub and web searches (2026-09-26)
- [x] Google Scholar queries (2026-09-27)
- [x] Read SRIT in full: independence-test pruning of inputs; assumes causal sufficiency; no instruments
- [x] Read Kuang & Lin in full: IV for coefficients only (fixed library, measurement noise); no model selection
- [x] Review: add high-dimensional IV, GMM model selection, NPIV testing and identification, distillation (2026-09-30, §3.2)
- [x] Sparse-IV estimator for the library baseline: settled in Phases 3–4 by the instrument-projected Lasso path scored by MMSC (§12.2–§12.3), in the spirit of Lin, Feng & Li (2015); STIV (Gautier & Rose) and Fan & Liao (2014) are cited as the alternatives, not implemented
- [x] Selection criterion and the rule for $K$: settled by Phases 2–4 (MMSC-BIC with the structure term; $K \approx n^{1/3}$, and doubling $K$ at selection changes nothing, §12.3); Andrews & Lu (2001) is the reference for MMSC
- [x] Horowitz (2006): cite only. The specification-test role is played by Hansen's $J$ and the $S$ tests of Proposition 5 (§6.4)
- [x] New searches (web, 2026-10-01): "symbolic regression" with "instrumental variable(s)", endogeneity, "unobserved confounders" or "method of moments"; SINDy with "instrumental variables"; "sparse instrumental variables" with dictionary or library; "equation discovery" with instrumental variables and confounding. Nothing new: no symbolic-regression or equation-discovery method scores formulas by instrument moments; the neighbours of §3.1 stand
- [x] 2026 references verified (2026-10-01): Kuang & Lin (arXiv 2511.09024, to appear at L4DC 2026); Zeiringer, Garnier & Horn (*J. Franklin Institute* 363(7), May 2026); Li, Feng & Cui (*J. Hydrology: Regional Studies* 65, June 2026)
- [ ] Optional: ask one nonparametric-IV researcher whether they know of related work

### Phase 1: infrastructure (done 2026-09-30; §13)
- [x] Repository skeleton: `src/symiv/{dgp, criteria, baselines}`, `experiments/`, `tests/`
- [x] DGPs D1–D5 with seeds, returning $(y, X, Z)$, the true $f_0$, and the hidden errors for checks
- [x] Criterion matrix $A$: B-spline (or polynomial) basis, orthonormalized by SVD so discrete instruments drop collinear columns, for (b); Nyström features for (c). $K$ defaults to about $n^{1/3}$
- [x] Julia `loss_function` computing $\lVert A^\top r\rVert^2/n$, with a soft penalty beyond the constant bound $C$ (the hard bound is enforced in the GMM refit). Verified to match the Python criterion to $10^{-6}$ on every Pareto-front formula
- [x] Unit test: the criterion is over 20× larger at $E[y \mid X]$ (plain SR's target) than at $f_0$, for both criteria; $J$ at the truth averages $K$ over 200 draws
- [x] MMSC selector over the Pareto front (two-step efficient GMM refit, $J_n - (K - p_s)\ln n$); picks the true form over both a wrong form and an over-parameterized form that contains it
- [x] Recovery checks: numerical form recovery (primary) and SRBench's SymPy check
- [x] Search-failure vs. statistical-failure diagnostic (tested on a search failure and on an unidentified design with $\pi = 0$)
- [x] End-to-end smoke run (`experiments/smoke_pysr.py`, D1, power law, $n = 2000$): symbolic IV selected $2.02\,x^{0.693}$ (outcome: success); relative function error 0.014 vs. 0.091 for plain PySR

### Phase 2: first Monte Carlo (done 2026-09-30; results in §12)
- [x] D1 with the power law $2x^{0.7}$ and the log law $1 + 2\log x$, $n = 2000$, 50 seeds, in a default setting ($\pi = 1$, $\rho = 0.8$) and a strong-endogeneity setting ($\pi = 0.7$, $\rho = 1.2$)
- [x] Plain PySR's bias measured as function error, extrapolation error, elasticity and implied constants, not only form recovery. Its slope bias matches $\rho/(1+\pi^2)$ to two decimals
- [x] Plain SR selected with a stated rule: least-squares refit, then $n\log(\mathrm{RSS}/n) + p\,\kappa_n$ with the same $\kappa_n$ as MMSC; PySR's own pick reported alongside
- [x] Symbolic IV recovery rate over 50 seeds: 66–92% with BIC; errors within about 1.5× of the true-form IV fit
- [x] MMSC gap to the runner-up tracked: median 2.2–4.7 under BIC, 0.8–0.9 under AIC
- [x] Sensitivity to $C$ and $K$ (20 seeds, power law, strong setting): $K$ matters (30% at $K = 8$, 70% at $K = 25$); $C$ does not, with this operator set

### Phase 3: baselines (done 2026-10-01; results in §12.2)
- [x] Oracle 2SLS and wrong-form 2SLS (linear, log, power forms)
- [x] Sieve 2SLS (B-splines in log x, J by held-out moment criterion), KIV (Singh et al.'s split-sample tuning), DeepIV (torch; first 20 seeds)
- [x] NPIV → PySR distillation from each NPIV fit, with PySR's own pick and with MMSC on the original data
- [x] Library + sparse IV (9-term library, instrument-projected cross-validated Lasso, GMM refit; in the spirit of Lin, Feng & Li 2015)
- [x] Control-function SR with `TemplateExpressionSpec` f(x) + g(v̂)
- [x] SRIT: the original is not runnable (its code link returned 404 on 2026-09-30; it used the commercial Eureqa engine). Replaced by a simplified SRIT-style reimplementation with PySR and HSIC pruning, clearly labelled
- [x] Run on the Phase 2 D1 cells (same data) and on D2, 50 seeds each: 300 runs, 0 method errors

### Phase 4: full grid (done 2026-10-01; headline cells raised to 50 seeds 2026-10-02; results in §12.3)
- [x] Pooled candidates: pooling raised coverage (79% vs. 74% for the distilled front) but brought about three times as many wrong formulas that beat the truth. Recovery: 55% pooled vs. 58% distilled (BIC); 64% for both with the structure term
- [x] Why distilled candidates select better: their fronts hold fewer formulas that outscore the truth (0.9 vs. 1.3 per run) and contain the true form more often (74% vs. 65%), as hypothesized
- [x] Library + MMSC: the Lasso path scored by MMSC recovers the log law in 75–94% of runs (D1–D4), against 28–52% with cross-validation. The Phase 3 failures were the tuning; the library's limit is coverage
- [x] Control-function SR on D2 with $\gamma \in \{0.45, 0.6\}$: power-law recovery stays at 0%; log-law recovery rises (83%, 100%), because $\gamma$ also strengthens the first stage. Inconclusive by design
- [x] All laws × D1–D5 at $n = 2000$ (5 laws, 24 cells, 12 seeds)
- [x] Recovery as $n$ grows ($1\,000 \to 50\,000$), strong setting: 96–100% at $n = 5000$ with the structure term (50 seeds at $n \le 5000$) and 83–100% beyond (12 seeds); BIC alone plateaus at 75–92% for the power law (near-duplicates), and with the structure term a near-duplicate still wins in one or two runs of twelve from $n = 10\,000$
- [x] Selection rules: structure term (best: +9 points); cross-fitted criterion (worst: −27 points)
- [x] Default $K$: doubling $K$ at the selection stage makes no detectable difference (56% vs. 55%, $p = 0.35$); keep $n^{1/3}$
- [x] Operator ablation without `max`: no gain (all paired differences within 3 runs, $p \ge 0.5$); contrived winners use other operators
- [x] Criterion (c) vs. (b): kernel instruments no better than splines at selection (55% vs. 55%; 17 runs won, 17 lost)
- [x] Separation: $\delta_L$ over all wrong trees is uninformative; a penalty-adjusted margin over wrong trees with $\le p_0$ constants tracks recovery (Spearman 0.57)
- [x] Write up the first results (§12.3)
- [ ] Remaining variations: $\rho$ on its own (it moved only with $\pi$), the noise level, $J$ in D4, the bound $C$ beyond Phase 2, and 20 seeds instead of 12 in the non-headline cells *(beyond the paper: a robustness appendix if cheap, §9.1)*
- [ ] Control function: a design that breaks its assumption without strengthening the instrument (e.g. vary $\gamma$ at a fixed variance of $X$ given $Z$) *(beyond the paper)*
- [x] Search coverage for the kink and saturation laws: templates, a larger budget, more restarts: done 2026-10-02 (§12.6). Templates recover the saturation law in 58% of D1 runs (from 33%); an eight-fold budget raises coverage and, without the templates, recovery (11% → 28%); the kink law is recovered in one run at $n = 2000$, with its template in the pool
- [ ] Structure term: tune $w$ and the per-node cost; check the loss on long true forms (saturation) *(beyond the paper; with the template library the saturation law is recovered in 58% of D1 runs, §12.6)*
- [x] Weak-identification warning: done in Phase 5 (`symiv.identification`, §6.4, §12.4): first-stage strength, AR intervals and the formula confidence set

### Phase 5: theory (three passes done 2026-10-01; [THEORY.md](THEORY.md), simulations in §12.4)
- [x] Formal setup and assumptions: (A0)–(A3), (A2$_K$) and (A5). Trees that represent the same function are handled through the set of minimal true trees $\mathcal S_0^{\min}$; recovering the form means selecting any of them. Second pass: parameter sets made compact where a formula can be undefined
- [x] Theorem 1 (i): consistency, for any generator whose candidates contain a true tree; Corollary 1.1: parametric rate when the law is in the class
- [x] Theorem 1 (ii)–(iii): selection consistency (needs only $nQ_n(f_0) = O_p(1)$ and $\kappa_n \to \infty$); split-sample normality, $J$, and Anderson–Rubin sets
- [x] Theorem 2: finite-sample bound with a separation channel and a complexity channel, **all constants explicit** (second pass: the chaining step with an unknown constant was replaced by a projection bound). Corollary 2.2: a per-node structure penalty makes it free of the formula size, up to $3\log L$ and the local deviation term; the condition on $w$ is explicit
- [x] Theorem 2 extensions: the code's sample-orthonormalized criterion and an estimated scale (Proposition 2.4, Corollary 2.5); general weights and the Nyström kernel criterion by a substitution rule
- [x] Discrete-instrument proposition: parts (a)–(b) proved (formulas with $\ge J$ constants can zero the criterion; checked numerically on D4); part (c) is a conjecture with its transversality hypothesis stated
- [x] Theorem 3 (a): fixed $L$, misspecified law, convergence to the pseudo-true set
- [x] Theorem 3 (b): consistency as $L$ grows, proved directly on a compact support; approximation within a Lipschitz ball by `max` hinges (one regressor) and by Bernstein polynomials (any number of regressors)
- [x] Simulated Theorem 1 (iii) on the Phase 4 fronts: coverage of the constants 91–94% on fresh samples (nominal 95%); 85–89% on the selection sample in D1–D3; under the weak instrument only AR sets keep their coverage
- [x] Tested Corollary 2.3: fewer wrong candidates beat the truth when selection uses an independent sample, but for the power law full-sample selection with the structure term recovers more; for the log law the two are level
- [x] Proposition 5: an identification-robust confidence set for the formula, the diagnostic built on it (`symiv.identification`, §6.4), and its evaluation on all 630 Phase 4 breadth runs (after the 50-seed extension): 97% of the D5 runs flagged, 7% false alarms, 99% coverage of the true form
- [x] Rates: parametric when the law is in the class (Corollary 1.1); for growing $L$, reduced to a modulus of injectivity on the formula sieve (Proposition 3.3)
- [ ] Bound that modulus for formula sieves (the open rate problem; $\mathcal F_L - f_0$ is not a linear space) *(beyond the paper)*
- [ ] Theorem 3 (b) on unbounded supports: envelope-respecting approximants and a deviation bound with an unbounded envelope *(beyond the paper)*
- [ ] Theorem 2 for the exact kernel criterion (degenerate U-processes) and for the estimated efficient weight under heteroskedasticity *(beyond the paper)*
- [ ] Conjecture 4 (c): a design family of dimension $\ge J - p_s$ for which the regular-value condition can be verified *(beyond the paper)*
- [x] Third pass (2026-10-01): two fresh-context referees (separate model instances, one per half of THEORY.md) read the proofs cold. The theorem statements and proofs stood; they found one error in an informal reading of Theorem 2 ($k_s \le p_s$ fails for trees nonlinear in their constants), three errors in Proposition 5 (the sample envelope needs a stated condition, part (b) was a conditional claim, one $O_p(1)$ step), a missing probability in Corollary 2.5, and that Corollary 2.2's constants certify nothing at $n = 2000$. All fixed; THEORY.md §9 lists them. A human reading before submission remains advisable, not a blocker

### Before the paper (required; all done by 2026-10-02)
- [x] Weak-identification diagnostic (2026-10-01): first-stage $F$, AR intervals for the constants and the formula confidence set of THEORY.md Proposition 5, in `symiv.identification`; evaluated on every Phase 4 breadth run (§12.4)
- [x] **More seeds in the headline cells** (done 2026-10-02; §12.3). The 15 cells the paper leans on (D1 default and strong × log and power; D3 × log and power; D5 × all five laws; the $n$-scaling cells at $n \le 5000$) now have 50 seeds: 570 extra searches in 8 hours, no errors. Their intervals are ±7–14 points: D1 98% for both laws; D3 86% (log) and 56% (power, with coverage 84%); D5 66% (log), 24% (power) and 0% for the other three laws; $n$-scaling with the structure term 76% → 88% → 98% for the power law and 86% → 90% → 98% for the log law at $n = 1000, 2000, 5000$ (pooled candidates)
- [x] The simulated economic environments (demand with a cost shifter; labour supply) and the Angrist–Krueger stress test are done (§12.5)
- [x] One real application with a known functional form (2026-10-01): the Engel curves on BCK 2007's public FES 1995 extract (§12.5). The food share is compatible with Working–Leser in all three samples, the motor share needs a quadratic term, and on 628–1,655 households the method reports one of the 21 runs as identified (three verdicts are "rejected", seventeen "weakly identified") rather than a confident formula
- [x] **A search budget that reaches three-constant formulas.** In the labour-supply control, selection chose the true form whenever it was a candidate, but the search proposed the quadratic-in-logs labour law in only 20–45% of runs, the kink law in at most 33% and the saturation law in 25–58% of the D1–D4 runs (§12.3, §12.5): the Phase 2–6 budget (40 iterations, maximum size 15, default operators) is what every result so far was obtained with. Before the paper, rerun the cells with a three-constant or threshold law under a larger budget (more iterations and populations, size up to 25, restarts with different seeds) and with templates for the economic shapes (`a + b log w + c (log w)^2`, `a x + b max(x − c, 0)`); report coverage before and after, since coverage, not selection, is the binding constraint in those cells. **Done 2026-10-02** (`experiments/phase7_budget.py`, §12.6): an eight-fold budget raised coverage from 25% to 55% of runs and recovery from 11% to 28% ($p = 0.004$), with more beaters per run; the template library (`symiv.templates`) gave full coverage and raised recovery to 35% overall and to 90% for the quadratic labour law with the strong shifter, at no extra search cost; with the templates in the pool the larger budget adds nothing (34%). The kink law is recovered in one run (D1, with its template), and the quadratic law at $\pi = 0.5$ is found by the large budget in 90% of runs and selected in 20%: separation, not search, is the limit there, and the paper says so. Templates join the method; a larger search is optional
- [x] Reading of the proofs by fresh-context referees (2026-10-01; Phase 5 list above, THEORY.md §9). A human reading before submission is advisable but not required to finish the paper
- [x] **Machine check in Lean 4** (2026-10-15; [lean/](lean/), report in [lean/REPORT.md](lean/REPORT.md)): the deterministic content of every result except Lemma 2, Corollary 1.1 and Lemma 4(b) is formalized with Mathlib and compiles without `sorry`; the probabilistic tools Mathlib lacks enter as hypotheses. It found a missing assumption in Theorem 3(a) and a vacuous quantifier order in Proposition 4(b), both repaired on the AfterDraft branch (THEORY.md §9, fourth pass)

### Beyond the paper
See §9.1: listed there so they do not read as blockers, and marked *(beyond the paper)* in place.

### Phase 6: applications (done 2026-10-01; the secondary gasoline application deferred)
- [x] Simulated demand and labour-supply environments (2026-10-01; §12.5): design D6 and five new laws; demand curves recovered in 75–100% of runs with near-oracle error and the right elasticity; the backward-bending laws show the limits (the bend must be inside the data and the instrument's reach; 3-constant forms are proposed by the search in only 20–45% of runs)
- [x] Engel curves, pipeline (2026-10-01): `phase6_engel.py` selects the formula, tests the Working–Leser and quadratic forms, and runs the identification report; self-tested on synthetic FES-like data (§12.5)
- [x] Engel curves, data (2026-10-01): BCK 2007's own FES 1995 sample is public (the `Engel95` data of the R package `np`; `fetch_data.py`), so no registration was needed. Seven budget shares × three samples (all couples, without children, with children), 21 runs; results in §12.5. The NPIV curve itself is not replicated (BCK's sieve and ours differ); the Working–Leser and quadratic forms are tested by their S tests and the quadratic term's AR interval
- [ ] Gasoline demand (secondary; deferred, not run): the NHTS 2001 household file is public but the price variable must be merged from an external source and the instrument definition confirmed in BHP 2012 before anything can be run
- [x] Angrist–Krueger stress test (2026-10-01): replicates $F = 4.9$, OLS 0.071, 2SLS 0.089; with the 30 instruments the method reports weak identification instead of a formula, with the 3 it selects a constant and rejects it, and with both the AR interval for the return includes zero (§12.5)

### Phase 7: package and paper
- [x] Replication guide (2026-10-02): [REPLICATION.md](REPLICATION.md), with the frozen Python and Julia environments, data checksums, measured runtimes, the table-to-script map and the rerun scripts in `replication/`
- [ ] Package API and documentation; release the benchmark suite
- [x] Paper revised (2026-12-05): the Monte Carlo is organized by claim, with the evaluation of the method (§12.8) first and the comparisons behind its components (§12.1–§12.7) after; results are numbered by LaTeX, with the correspondence to the names of [THEORY.md](THEORY.md) and the Lean files in [REPLICATION.md](REPLICATION.md) §6.2; 63 pages at that date, 70 with the additions of Phase 11
- [x] Paper revised for Phase 12 (2026-12-06): a section "A confirmatory evaluation" before the Monte Carlo, whose sections are now presented as the experiments on which the method was developed; abstract, introduction and conclusion rewritten around the confirmatory results; the applications report the selection of the pool and that of the method; 86 pages
- [x] Paper rewritten (2026-12-06) under the title "Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity" (the earlier title was "Symbolic IV: Discovering Structural Equations under Endogeneity"), around the claim that the instruments pin down the function and not the form. It is now two documents that refer to each other: the paper ([paper/main.tex](paper/main.tex), 45 pages: introduction, model, theory for an idealized procedure, implementation, evaluation, applications, conclusion, and an appendix of proofs) and a supplement ([paper/supplement.tex](paper/supplement.tex), 49 pages, numbered with an S: further theory, the finite-sample selection bound, proofs, the development experiments, the evidence on the components, the applications in full, additional tables). Two results are new, a proposition on the pilot-weight statistic and a lemma on trimmed distances (§7); the evaluation section has the analyses of Phase 13. [REPLICATION.md](REPLICATION.md) §6 has the new numbers of the tables, figures and results
- [x] Paper draft (2026-10-11): [paper/main.tex](paper/main.tex), compiled to [paper/main.pdf](paper/main.pdf) (40 pages in that first version), proofread twice against the sources (one independent fresh-context read, one by the author's assistant); to be posted as a preprint (SSRN, MPRA, Zenodo; [paper/SUBMISSION.md](paper/SUBMISSION.md)). Venue per §9 after the author's own reading

### Phase 8: the selection statistic (done 2026-12-04; results in §12.7)
- [x] The statistic in the theory compared with the one in the code: the experiments selected with the two-step $J$, a weight per candidate, while the theorems assume one criterion for all candidates. THEORY.md Proposition 1.2 proves consistency for the two-step statistic
- [x] Rescoring of the saved Phase 4 fronts ($n \le 10\,000$; 1,050 runs, no new searches) under five statistics: two-step, common scale with the true and with a sieve-residual variance, own scale, pilot robust weight
- [x] A design with conditionally heteroskedastic errors (D1 strong setting, errors scaled by $\exp(hZ - h^2)$, $h \in \{0, 0.5, 1\}$; 360 new runs), which separates the scalar common scale from the pilot robust weight
- [x] The pilot robust weight adopted as the selection statistic (`symiv.gmm.pilot_weight`; defaults `symiv.selection.WEIGHT = "robust"`, `STRUCTURE = 0.5`), and the analyses of Phases 4 to 7 recomputed with it from the saved fronts
- [x] What moved against the method with the pilot weight, reported in §12.7: the diagnostic's false alarms (7%, against 4% under the two-step statistic) and its detection of the weak instrument (97% of runs, against all of them); a near-duplicate of the power law that wins in one or two runs of twelve at $n \ge 10\,000$ despite the structure term; the synthetic Engel check, which selects a near-duplicate of the planted line
- [x] The event on which the finite-sample bound of Theorem 2 holds for the pilot weight, measured on the 360 runs of the heteroskedastic design (`experiments/phase8_sandwich.py`; §12.7): the constants that sandwich the estimated weight around its limit are far from one at $n = 1000$ and 2000 (median ratio 9.7 at $h = 0$, 161 at $h = 1$; 2.4 already for the second moment of the instruments), so the bound certifies nothing at these sample sizes; consistency is unaffected
- [x] Phases 2 and 3 with the pilot weight and the structure term: their fronts were not saved, so this needed new searches; the same units were run again with the fronts saved and selected under both rules (Phase 11, §12.10). The original scripts pin the rule they were run with (`OLD_RULE`)
- [ ] Other pilots for the weight (the sieve-2SLS curve with a cross-validated dimension is the only one tried), and other forms of heteroskedasticity, designs and laws on the heteroskedastic design
- [x] Machine check of the remark that extends Theorem 1 to the pilot weight: the deterministic core in Lean (`lean/SymbolicIV/PilotWeight.lean`, 12 theorems); the probabilistic steps are not formalized
- [ ] A finite-sample bound for the pilot-weight statistic (a concentration result for its weight; the event it would have to control was measured, §12.7, and is far from holding with constants near one at $n = 1000$ and 2000), and a machine check of Proposition 1.2 *(beyond the paper)*

### Phase 9: the method as presented, instrument strength and held-out designs (done 2026-12-04; results in §12.8)
- [x] The method as presented (plain and distilled PySR, the library path and the templates; pilot-weight $J$, BIC and the structure term; the diagnostic) evaluated on every cell of the main grid, with every cell at 30 seeds or more (270 new searches for the fifteen cells that had 12) and the templates compared with the same candidates without them and with the templates of the true form left out
- [x] Instrument strengths between the weak and the default design: D1 with $\pi \in \{0.2, 0.3, 0.5\}$, log and power laws, 30 seeds (180 new searches)
- [x] Four laws and two designs fixed and committed before any run on them (commit `21805a1`), so that no setting of the method was chosen on them: 480 new searches
- [x] How often the formula is right for each verdict of the diagnostic, and how far the wrong ones are
- [x] A real application in which the instrument is strong and the method returns a formula of its own: Phase 10

### Phase 10: two applications with clustered tests (done 2026-12-04; results in §12.9)
- [x] Cluster-robust moment variance (`symiv.criteria.clustered`): the pilot weight, the two-step weight, the S statistic and the Wald standard errors use the sums of the moment contributions within clusters; `tests/test_clustered.py`
- [x] Orange-juice demand at Dominick's, 11 products × 2 sets of controls (22 runs): the cost instrument varies almost only by week; with the tests clustered by week every run is weakly identified, and with the store-weeks treated as independent the two textbook forms are rejected for 9 to 11 of the 11 products. No formula is delivered, and the report says why
- [x] Engel curves on ENIGH 2022, 8 shares × 3 samples (24 runs), sample and design fixed before any run: 6 identified, 6 weakly identified, 12 rejected; for food at home a formula that passes its test while the Working–Leser and quadratic forms are rejected
- [x] Hold-out check: the method run on half of the primary sampling units and the selected formula, constants fixed, tested on the other half
- [ ] The US Consumer Expenditure Survey was the first choice for the larger Engel sample; its download site refuses automated clients, so it was not used
- [ ] Survey weights; other instruments for expenditure; a model for the shares with many zeros (participation and amount); a comparison across instrument bases *(beyond the paper)*
- [ ] An application with a strong instrument for a price: the orange-juice data have 121 weeks of cost variation, too few for the shape of demand *(beyond the paper)*

### Phase 11: checks after an independent read (done 2026-12-06; results in §12.10)
An independent read of the revised paper listed analyses that would test its claims; the method is not changed by any of them.
- [x] A figure of the food-at-home share on ENIGH: binned means, the sieve 2SLS curve, the Working–Leser and quadratic fits, the formula selected on the full sample and the one selected on half of the sampling units (`paper/figures/enigh_food.pdf`)
- [x] Four checks of the tests and of the selection on the saved searches of Phase 10: the critical value $\chi^2_{K-p}$ in place of $\chi^2_K$; the hold-out statistic with the estimation error of the constants; the BIC term with the logarithm of the number of clusters; the S statistic against the number of optimizer starts
- [x] Candidate sets under the final rule on the 1,560 saved searches of Phase 9: the four sources pooled (the method), the templates alone, the plain search with the templates, everything but the templates, the distilled search with the templates
- [x] 95% Wilson intervals for every rate of the paper's tables of the evaluation
- [x] A simulation calibrated to the ENIGH food-at-home sample: size and power of the clustered S test (500 replications for each of three planted laws) and the whole method, searches included, on 20 replications of each
- [x] Phases 2 and 3 run again with every front saved (200 and 300 units, the same seeds and data), each candidate list selected under both rules: the tables are in [`experiments/phase11/rerun.md`](experiments/phase11/rerun.md)
- [x] A menu of parametric forms with a specification test in place of the criterion, on the same 1,560 saved searches: the 11 templates, each tested by the $J$ test on the sieve instruments, the simplest form not rejected kept (2026-12-06). A kernel-based specification test of the kind of Horowitz (2006) was not run
- [x] The orange-juice application run again with every front and every scored candidate saved (22 runs, 2026-12-06), which makes the check of the BIC term exact for that application: [`experiments/phase11/oj.md`](experiments/phase11/oj.md)
- [x] The plain search with the templates as a method of its own, on runs not used to find it: Phase 12
- [x] Phases 9 and 11 analysed again with the corrected recovery check (2026-12-06; §8.1): the 180 runs of $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ recomputed in `phase9/analysis.jsonl` and `phase11/arms.jsonl`, the two summaries rewritten; no other row changed
- [ ] A finite-sample bound for the pilot-weight statistic itself; a kernel-based specification test as a baseline *(beyond the paper)*

### Phase 12: a confirmatory evaluation, and the candidate set of the method (done 2026-12-06; results in §12.11)
The comparison of candidate sets in Phase 11 was made on the runs the method had been evaluated on, so it was a hypothesis. Phase 12 tests it on new data and decides, by a rule fixed beforehand, which candidate set the paper calls the method.
- [x] Specification committed before the first search (`experiments/phase12.py`, commit `9d98edd`): six candidate sets under the unchanged selection rule; the primary outcome (form recovery) and the secondary ones (the exact form with any number of constants; the error of the selected function in the sample and beyond it, next to the sieve-2SLS curve; the report against the truth); the paired comparisons and the expectations; the grids (748 runs, $n = 2000$, seeds from 100, which no earlier experiment used); twelve laws drawn at random from the grammar of the search; a new design D9. Two trial runs made to test the script were discarded
- [x] Committed while the searches were running, before any result had been read: the report script (`phase12_report.py`, commit `12ce131`), the rule that names the method ([`experiments/phase12/DECISION.md`](experiments/phase12/DECISION.md), commit `4d5e124`) and the script of the inference experiment (`phase12_inference.py`, commit `2e71568`)
- [x] The 748 searches (plain and distilled, every front saved), the scoring of the six candidate sets on each, and the report: no errors
- [x] The decision: over the 688 one-regressor runs the plain front with the templates recovers the form in 253 and the four sources pooled in 242 (exact $p = 0.33$), so the method is the plain front with the templates; with two regressors, the plain front (39 of 60 against 38). The pool is reported as an extension
- [x] Inference without assuming the selected form: the formula selected in each one-regressor run estimated on an independent sample of the same design and size, with nominal 95% intervals for the function and the elasticity compared with the law (686 runs; 2 failed numerically)
- [x] Added after the results were read, and marked as such: the coverage of the same intervals for the law's own form (`phase12_oracle.py`, 150 samples per cell); the share of runs within 0.2 sd of the law by verdict; the comparison of the report with the first-stage $F$
- [x] The food-at-home Engel curve of ENIGH across instrument sets ($K$ = 8, 16, 24, 48) and three groups of household size, on the saved candidates (`phase12_enigh.py`)
- [x] By point 4 of the rule, the applications selected again with the candidates of the method from the saved searches (`phase12_apps.py`: FES, ENIGH and its hold-out check, orange juice, Angrist–Krueger, the calibrated simulation), and the Angrist–Krueger run made again with one new plain search, since its fronts had not been saved (`phase12_ak.py`); the ENIGH figure redrawn with the method's selection
- [ ] The second reading of the result (add the distilled front when the law is thought not to be a textbook form) was not pre-specified and needs runs of its own; coverage short of nominal for recovered forms (81–92% under strong instruments) is not traced to a cause; designs with intermediate instrument strength, other sample sizes and laws with several regressors are not in the confirmatory grid *(beyond the paper)*

### Phase 13: further analyses of the confirmatory runs (2026-12-06 and 2026-12-07; results in §12.12)
Made for the rewrite of the paper, after the results of Phase 12 had been read; none is in the specification of Phase 12, and the paper marks them as descriptive. All are on the 688 one-regressor runs of Phase 12 (the score of the search's own pick also covers the 60 runs with two regressors), with the data of each run drawn again from its seed where data are needed. The method is not changed.
- [x] The three outcomes kept apart (`experiments/phase13_decomp.py`, a count over `phase12/arms.jsonl`, no new computation): by group of runs, how often a candidate of the method has the true form and how often that form is selected, how often the selected function is within 0.2 sd of the law, and how often the report is concordant and right about the function: [`experiments/phase13/decomp.md`](experiments/phase13/decomp.md)
- [x] A uniform confidence band as a nonparametric baseline (`experiments/phase13_band.py`): a 95% sup-t band around the sieve-2SLS curve of each run, in the manner of Chen and Christensen (2018), with the sieve dimension treated as fixed. First at the cross-validated dimension, then, after that result was read (the band covers the law in 60% of runs), in two variants: two terms more, and ten terms in every run. The band is compared with the law and with the selected formulas: [`experiments/phase13/band.md`](experiments/phase13/band.md). The data-driven dimension and bias-corrected critical values of the later literature are not implemented
- [x] The verdict of the report with the untrimmed distance (`experiments/phase13_untrimmed.py`; 51 minutes with 2 workers): the report of the method computed again for every run, reproducing the saved one in 688 of 688, and its verdict formed a second time with the distance between formulas taken over the whole sample. 89 of the 371 concordant verdicts become discordant and no other verdict changes: [`experiments/phase13/untrimmed.md`](experiments/phase13/untrimmed.md)
- [x] The selected form against its own fits (`experiments/phase13_selfcheck.py`): the report compares its reference function, the two-step refit of the selected form, with the S-minimizing fits of the other forms only; here the S-minimizing fit of the selected form itself and the fit that the selection scored are compared with it too: [`experiments/phase13/selfcheck.md`](experiments/phase13/selfcheck.md)
- [x] The report for the pool (`experiments/phase13_poolreport.py`; 1 h 49 min with 2 workers, no searches): Phase 12 computed the identification report for the method's candidates only; here it is computed for the four sources pooled, from the candidates stored in `phase12/arms.jsonl`, to see whether the reliability of the concordant verdict is owed to the smaller candidate set: [`experiments/phase13/poolreport.md`](experiments/phase13/poolreport.md)
- [x] The squared-error search with its own pick (`experiments/phase13_plainsr.py`, about two minutes, no searches): the formula that PySR picks from its front by its default rule, saved by Phase 12 for every run, scored against the law next to the method and the sieve curve: [`experiments/phase13/plainsr.md`](experiments/phase13/plainsr.md)
- [x] A band for the function from the formula confidence set (`experiments/phase13_formulaband.py`; 1 h 1 min with 2 workers, no searches): the pointwise envelope of the candidates and constants that the guarded Anderson–Rubin test does not reject, on the grid of the sieve band, compared with the law. The constants are explored by seeded sampling, so the computed band is an inner approximation: [`experiments/phase13/formulaband.md`](experiments/phase13/formulaband.md)
- [x] Recovery of the form under other weights of the structure term (`experiments/phase13_weight.py`, a recount from the scores stored in `phase12/arms.jsonl`, no refit): weights 0, 0.25, 0.5, 1 and 2, for the method and for the pool: [`experiments/phase13/weight.md`](experiments/phase13/weight.md)
- [x] The search repeated (`experiments/phase13_reruns.py`): a subset of 152 runs, fixed by rule before any result was read (the lowest seeds of each cell: four per cell for the laws of the main grid and the held-out laws, three for the random laws), searched three more times on the same data and scored as the method scores, to measure how much the selected formula and the verdict vary between executions; [`experiments/phase13/reruns.md`](experiments/phase13/reruns.md) (456 searches, 3.2 hours with 2 workers): the selected formula has the same form in all four searches in 78 of 152 runs (51%), the verdict is the same in 121 (80%), and the four selected functions are within 0.1 sd of the outcome of one another in 124 (82%)

Added on 2026-12-07 in answer to a second round of referee reports, also after the results of Phase 12 had been read and also descriptive:
- [x] The verdict over the whole accepted set (`experiments/phase13_fullset.py`; 1 h 38 min with 2 workers, no searches): the report compares one fit per accepted form with the selected function; here every accepted value of the constants of every accepted form is compared, the constants explored by seeded sampling, with a grid of 81 × 81 points as a benchmark for the forms with two constants on the 152 runs of the repeated searches. Of the 371 runs reported as concordant, 237 stay concordant; 248 runs are concordant over the whole set, 241 of them (97%) within 0.2 sd of the law. Also computed: the event that the guarantee of the report bounds (0 of 688 runs), the verdict on a grid of thresholds, and the concordant runs in which the selected form is the only one accepted: [`experiments/phase13/fullset.md`](experiments/phase13/fullset.md)
- [x] The conditions of the theory on the runs (`experiments/phase13_conditions.py`; about 2.5 minutes for the conditions and 1 h 1 min for the unguarded report, 2 workers each, no searches): the rank and the condition number of the pilot weight; poles of the selected formula and departures from the sample envelope between sample points; the criterion of the true form from the standard starts against a start at the true constants; the headline rates by law and with one law left out; and the report computed with the S statistic without its two guards, under which 178 of the 371 concordant verdicts become discordant: [`experiments/phase13/conditions.md`](experiments/phase13/conditions.md)
- [x] Each guard removed alone (`experiments/phase13_guards.py`, about 10 minutes, no searches), on 12 of those 178 runs, every 14th in a fixed order: [`experiments/phase13/guards.md`](experiments/phase13/guards.md)
- [x] The candidates of the four searches pooled (`experiments/phase13_union.py`; about 1 h 10 min with 2 workers, no searches), on the 152 runs of the repeated searches, as a remedy for the variation of the search: the four fronts and the templates scored once as the method scores. The form is recovered in 49 runs against 51 with one search, and 81 runs are concordant against 82: [`experiments/phase13/union.md`](experiments/phase13/union.md)
- [ ] Not done: a band with a data-driven sieve dimension; the exact envelope of the formula band and the exact diameter of the accepted set, of which the sampled ones are inner approximations (the grid benchmark covers the forms with two constants on 152 runs); each guard removed alone on more than 12 runs; the error of the selected function under other weights of the structure term (only the form can be recounted from the stored candidates); repetitions of the search on all 688 runs and for the pool *(beyond the paper)*

### Phase 14: a second evaluation, on laws outside the formula class (specified 2026-12-07; results in §12.13)
Every law of Phase 12 is a short formula of the grammar of the search, so the formula class contains the law in every run; Phase 12 has two instrument strengths, homoskedastic errors, one sample size and random laws with two constants only, and its primary outcome is the form. Three referee reports asked for an evaluation without these limits. Phase 14 is that evaluation; the method is the one Phase 12 fixed, unchanged.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase14.py`, with `experiments/phase14/laws.json`; commit `a5fb469`): eleven laws that no tree of the search can represent, in four settings (strong instruments, an intermediate instrument, a heteroskedastic error, nonlinear confounding) with 10 seeds each at $n = 2000$ (440 runs) and under strong instruments with 8 seeds at $n = 8000$ (88 runs); thirty new random laws from the grammar, fifteen with two constants and fifteen with three, with 6 seeds each (180 runs); 708 runs, seeds from 200, which no earlier experiment used. The primary outcomes, for the laws outside the class, are the error of the selected function against that of the sieve-2SLS curve and the share of concordant verdicts whose function is far from the law; the secondary outcomes, the tables of the report and the expectations are fixed in the same file
- [x] The laws drawn (`--part laws`; seeded, 27 minutes with 4 workers): six of the eleven laws outside the class and the thirty random laws, kept from 31,404 trees
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase14/trial/`) and are not used
- [x] The tables of the laws for the paper written from `laws.json` (`experiments/phase14_tables.py`)
- [x] The 708 searches and their scoring (`--part run`; 5.0 h with 3 workers)
- [x] The analysis: the other estimates, the fresh sample, the derivative and the bands (`--part analyse`)
- [x] The report (`--part report`): `experiments/phase14/summary.md`

### Phase 15: a third evaluation, of the report with a reduced-form check (specified 2026-12-07; run 2026-12-07 and 2026-12-08; results in §12.14)
In Phase 14, 39 of the 200 concordant runs on laws outside the formula class were farther than 0.2 sd from the law: the report compares candidates with one another and cannot see a feature that all of them miss. A check that does not depend on the candidates was added to the report, and Phase 15 tests the amended verdict on new laws and new samples; the selection and the report are those of Phase 12, unchanged.
- [x] The check (`symiv.reduced_form.control_function_deviation`, `src/symiv/reduced_form.py`; `tests/test_reduced_form.py`): the part of the residual of the selected formula that a spline in $\log X$ explains beyond the first stage, a spline in the first-stage residual and the gradient of the formula, in sd of the fitted function, under a control-function condition (Newey, Powell and Vella 1999). The amended verdict is concordant when the report is concordant and the deviation is at most 0.10
- [x] The exploration on which the check, its spline dimensions and the threshold were chosen (`experiments/phase15_exploration.py`; 57 seconds with 3 workers, no searches): the deviation on the saved runs of Phases 12 and 14, 1,396 runs. With the rule, 113 of the 200 concordant runs of Phase 14 on laws outside the class are kept, 111 of them within 0.2 sd, and 348 of the 371 of Phase 12, 343 within 0.2: [`experiments/phase15/exploration.md`](experiments/phase15/exploration.md). These runs had been seen, so the counts are not evidence for the rule
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase15.py`, with `experiments/phase15/laws.json` and `src/symiv/reduced_form.py`; commit `a31acce`): twelve new laws that no tree of the search can represent (four written down, eight drawn from the family of Phase 14, two for each $\lambda$ in 0.25, 0.5, 1.0 and 1.5) and the four one-regressor textbook laws, in four settings (strong instruments, a heteroskedastic error, nonlinear confounding, a heteroskedastic first stage) with 8 seeds each at $n = 2000$; 512 runs, seeds 300 to 307, which no earlier experiment used. The primary outcomes, for the laws outside the class, are the share of concordant runs within 0.2 sd of the law under the amended verdict and under the report alone, and the number of concordant runs within 0.2 that the amendment withholds; the secondary outcomes, the tables of the report and the expectations are fixed in the same file
- [x] The laws written (`--part laws`; seeded, seconds)
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase15/trial/`) and are not used
- [x] The 512 searches and their scoring (`--part run`; 3 h 34 min with 3 workers)
- [x] The analysis: the check, the error of the method and of the sieve curve (`--part analyse`; 14 seconds, no searches)
- [x] The report (`--part report`): `experiments/phase15/summary.md`; records and report in commit `064c39c`
- [x] The tables of the laws and of the results for the paper written from `laws.json` and `analysis.jsonl` (`experiments/phase15_tables.py`)
- [x] After the results were read, not pre-specified: the check on the 24 Engel curves of ENIGH 2022 selected in Phase 12 (`experiments/phase15_enigh.py`; 28 seconds, no searches): [`experiments/phase15/enigh_check.md`](experiments/phase15/enigh_check.md)
- [x] Paper revised (2026-12-08): a section "A third evaluation: the report with a reduced-form check" after the second evaluation ([paper/sections/third.tex](paper/sections/third.tex)), with the table of its results in the paper and the table of its laws in the supplement; a paragraph on the check in the ENIGH application; the abstract, introduction and conclusion state the three evaluations. The subsection "Two bands for the function" of the first evaluation, with its two tables, moved to the supplement ([paper/sections/supp-bands.tex](paper/sections/supp-bands.tex)), and the paper keeps a paragraph that summarizes it. 68 pages, and 53 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; dependent data *(beyond the paper)*. A second sample size and an intermediate instrument were left open here and are the subject of Phase 16

### Phase 16: a fourth evaluation, of the amended verdict at a larger sample and with an intermediate instrument (specified and run 2026-12-08; results in §12.15)
Phase 15 tested the amended verdict at one sample size, $n = 2000$, with strong instruments. It left three questions: whether the rule holds with four times the sample, whether its cost under a heteroskedastic error (26 of 33 right verdicts withheld) falls with the sample, and what the amended verdict does with an instrument of intermediate strength. Phase 16 runs the method, the check and the rule of Phase 15, unchanged, on new samples of the sixteen laws of Phase 15.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase16.py`; commit `50135b9`): the sixteen laws of `experiments/phase15/laws.json`, none added or dropped, in four cells with 6 seeds each: D1 at $n = 8000$ (`strong8`), D1 with the heteroskedastic error at $n = 8000$ (`het8`), and D1 with the first-stage coefficient 0.3, the intermediate instrument of Phase 14, at $n = 2000$ (`medium2`) and at $n = 8000$ (`medium8`); 384 runs, seeds 400 to 405, which no earlier experiment used. The primary outcome, for the laws outside the class and pooled over the four cells, is the share of the runs concordant under the amended verdict that are within 0.2 sd of the law, next to the same share under the report alone; the secondary outcomes, the tables of the report and five expectations are fixed in the same file
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase16/trial/`) and are not used
- [x] The 384 searches and their scoring (`--part run`; 4 h 18 min with 3 workers on a machine in use by another job)
- [x] The analysis: the check, the error of the method and of the sieve curve (`--part analyse`; 47 seconds, no searches)
- [x] The report (`--part report`): `experiments/phase16/summary.md`; records and report in commit `8288f32`. Of the five expectations, four held and the first failed by one run: 50 of the 53 runs concordant under the amended verdict on the laws outside the class are within 0.2 sd, 94% against the 95% expected
- [x] The table of the results for the paper written from `analysis.jsonl` (`experiments/phase16_tables.py`)
- [x] Paper revised (2026-12-08): a subsection "A fourth evaluation: a larger sample and an intermediate instrument" with the table of its results, in the section of the third evaluation, now titled "Third and fourth evaluations: the report with a reduced-form check" ([paper/sections/third.tex](paper/sections/third.tex)), whose last subsection states what the two establish; the abstract, introduction and conclusion state the four evaluations, with the rate of the amended verdict given over the third and fourth together. The paper was also restructured for length, with the statements and the numbering of the results unchanged: the remarks and discussion around the theorems, the analyses of the first evaluation made after its results were read and the secondary outcomes of the second evaluation moved to new sections of the supplement ([supp-theory-main.tex](paper/sections/supp-theory-main.tex), [supp-first.tex](paper/sections/supp-first.tex), [supp-second.tex](paper/sections/supp-second.tex)), and the paper keeps a summary of each; the introduction and the conclusion are shorter. 60 pages, and 67 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; a weak instrument; dependent data *(beyond the paper)*. Laws other than the sixteen of Phase 15 were left open here and are the subject of Phase 17

### Phase 17: a fifth evaluation, of the amended verdict on thirty-two new laws, with four baselines (specified 2026-12-08; run 2026-12-08 and 2026-12-09; results in §12.16)
Phases 15 and 16 tested the amended verdict on the same twelve laws outside the class, eight of them from one family, against one nonparametric baseline, with one candidate set and one search per run. Three referee reports on that version of the paper asked for laws that played no part in any earlier evaluation, in larger number and of other kinds; for confounding mechanisms beyond the four used; for a penalized sieve and a kernel estimator as baselines; for the candidate sets compared outside the formula class; for results by law and not only by run; for the full table of verdicts against errors; and for the effect of a repetition of the search measured prospectively. Phase 17 is that test, with the method, the check and the threshold of Phase 15 unchanged. Three studies accompany it: the size of the test behind the report, the sensitivity of the output to three tuning constants, and the functionals of an Engel curve across the forms that the data do not reject; the first two were specified with it and the third was not pre-specified.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase17.py`, with `experiments/phase17/laws.json`, `experiments/phase17_size.py` and `experiments/phase17_sensitivity.py`; commit `eac0cc4`): thirty-two laws that no tree of the search can represent, drawn once with a seeded generator and no screening, eight from each of four families (waves in $\log x$, the family of Phases 14 and 15 with new draws; smooth steps in $\log x$; a step in $x$; a local oscillation), and the four one-regressor textbook laws, in seven cells with 5 seeds each: at $n = 2000$, D1 (`strong`), D9, D7 and D8, in which the control-function condition holds, and D1 with the heteroskedastic error (`het`) and D2, in which it fails; at $n = 8000$, D1 (`strong8`). D7 and D8 had not been used for the check. 1,260 runs, seeds 500 to 504, which no earlier experiment used, and 160 second searches of the runs of `strong` on the laws outside the class: 1,420 runs. In `strong` and `D9` a second front is searched by distillation for the laws outside the class (320 runs), so that the candidate sets of Phase 12 can be compared. The baselines are the cross-validated sieve, the penalized sieve of Phase 14, kernel IV and a control-function spline regression. The two primary outcomes, for the laws outside the class, are the share of the runs concordant under the amended verdict that are within 0.2 sd of the law, pooled over the seven cells (P1), and the mean over laws of the same share (P2); the secondary outcomes, the tables of the report and seven expectations are fixed in the same file
- [x] The laws drawn (`--part laws`; generator seed 20261220, seconds)
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase17/trial/`) and are not used
- [x] The 1,420 searches and their scoring, with the 320 distilled searches (`--part run`; 15.0 h with 3 workers on a machine that ran the size study and the application at the same time)
- [x] The analysis: the check, the errors of the method, of the four baselines and of the other candidate sets in the sample, on a fresh sample and for the derivative, the smallest error among the candidates, and the verdict over the whole accepted set (`--part analyse`; 8 h 23 min with 3 workers, no searches; most of it is kernel IV at $n = 8000$)
- [x] The report (`--part report`): `experiments/phase17/summary.md`; records and report in commit `1d284eb`. Of the seven expectations, four held, two failed and one failed in one of its three parts. The two that failed are the primary ones: 301 of the 347 runs concordant under the amended verdict on the laws outside the class are within 0.2 sd, 87% against the 90% expected, and the mean over the 29 laws with such a verdict is 71.7% against the 85% expected. In the second search the two selected functions are within 0.1 sd of each other in 103 of 160 pairs, 64% against the 70% expected
- [x] The size of the test behind the report at the true form, with each of its two guards removed (`experiments/phase17_size.py`; specified with the evaluation; 16,000 samples, 8 h 23 min with 1 worker, no searches): [`experiments/phase17/size.md`](experiments/phase17/size.md). The statistic that the report uses leaves the true form out of the confidence set in 0.9% to 3.8% of samples in every design and variant
- [x] The output with one tuning constant changed at a time, on the saved fronts of 320 runs (`experiments/phase17_sensitivity.py`; specified with the evaluation, no expectation written down; 2,560 scorings, 1 h 30 min with 3 workers, no searches): [`experiments/phase17/sensitivity.md`](experiments/phase17/sensitivity.md)
- [x] Not pre-specified: the functionals of the food-at-home Engel curve of ENIGH 2022 (the share and the expenditure elasticity at three percentiles of expenditure) across the forms that the data do not reject, with and without the survey's weights and by household composition (`experiments/phase17_enigh.py`; three new searches, about 40 minutes in all): [`experiments/phase17/enigh_use.md`](experiments/phase17/enigh_use.md)
- [x] The tables for the paper written from the records and the three summaries (`experiments/phase17_tables.py`)
- [x] Paper revised (2026-12-09): a section "Fifth evaluation: new laws, stronger baselines, and the test behind the report" after the third and fourth evaluations ([paper/sections/fifth.tex](paper/sections/fifth.tex)), with the tables of the results, of the verdicts against the errors, of the baselines and of the size of the test; a section of the supplement with the outcomes by law, the candidate sets, the second search and the sensitivity to the tuning constants ([paper/sections/supp-fifth.tex](paper/sections/supp-fifth.tex)), and the table of the thirty-two laws among the additional tables; a subsection "What the output is used for: functionals of the Engel curve" in the applications; the abstract, introduction and conclusion state the five evaluations, with the outcomes named in their specifications, and describe the output as a parsimonious point estimate with a heuristic screen. 69 pages, and 73 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; more than five spline columns in the check, which the law with a local oscillation that it misses calls for; a weak instrument in the evaluation of the verdict (the size study has one); dependent data *(beyond the paper)*

## 12. Results

Every number in this section is produced by the scripts of §13 from the committed run records in `experiments/phase*/`. [REPLICATION.md](REPLICATION.md) §6 maps each table and figure to its script and output file, and its §5 says how to regenerate them. §12.1–§12.10 are the experiments on which the method was developed, in the order in which they were made; the paper reports them in its supplement. §12.11 is the confirmatory evaluation, specified before its data were drawn, which is the evaluation of the paper and from which the figures of its abstract come; §12.12 has the analyses added to it afterwards; §12.13 is a second evaluation specified before its data were drawn, on laws that no formula of the search can represent; §12.14 is a third, also specified before its data were drawn, of the report amended with a reduced-form check; §12.15 is a fourth, specified before its data were drawn, of the amended report at a larger sample size and with an instrument of intermediate strength; §12.16 is a fifth, specified before its data were drawn, of the amended report on thirty-two new laws of four kinds against four other estimates, with the size of the report's test, the sensitivity of the output to three tuning constants and, not pre-specified, the functionals of an Engel curve.

### 12.1 First Monte Carlo (Phase 2)

The tables of this section are those of the first run, under the rule it was run with; §12.10 gives a second run of the same units under that rule and under the final rule.

Design D1, $n = 2000$, 50 seeds per cell; the same PySR budget and operators for both methods; formulas selected by BIC-type rules after refitting constants, with the two-step $J$ statistic and no structure term (§6.3; these runs did not save their fronts, so they keep the rule they were run with, and §12.7 measures what the statistic costs). Full tables, including HQIC and AIC, oracle fits and outcome counts: [`experiments/phase2/summary.md`](experiments/phase2/summary.md). Errors are RMS$(\hat f - f_0)$ in units of the in-sample sd of $f_0$; extrapolation is on $[q_{99}, 3q_{99}]$ of $X$.

| Law, setting | True form recovered: plain PySR (own pick / BIC) | True form recovered: symbolic IV (BIC), 95% CI | In-sample error: plain / symbolic IV / oracle IV | Extrapolation error: plain / symbolic IV | Constant (truth): plain / symbolic IV |
|---|---|---|---|---|---|
| $2x^{0.7}$, default | 100% / 10% | 86% (74–93) | 0.088 / 0.013 / 0.013 | 0.55 / 0.09 | $a$ (2): 2.12 / 2.00 |
| $2x^{0.7}$, strong | 0% / 6% | 66% (52–78) | 0.330 / 0.039 / 0.027 | 0.74 / 0.30 | $a$ (2): 2.15 / 1.98 |
| $1 + 2\log x$, default | 100% / 88% | 92% (81–97) | 0.202 / 0.020 / 0.012 | 0.55 / 0.03 | $b$ (2): 2.40 / 2.00 |
| $1 + 2\log x$, strong | 100% / 88% | 80% (67–89) | 0.406 / 0.033 / 0.023 | 1.12 / 0.06 | $b$ (2): 2.81 / 2.01 |

"Plain" errors and constants are for PySR's own pick; constants are medians of those implied in the true form. Default: $\pi = 1$, $\rho = 0.8$; strong: $\pi = 0.7$, $\rho = 1.2$.

**Findings**

1. **Plain SR estimates the conditional mean, as §5 predicts, and quantitatively so.**
   - Its log-law slope is 2.40 and 2.81, against $2 + \rho/(1+\pi^2) = 2.40$ and $2.81$.
   - For the power law, the BIC pick has the conditional-mean shape (e.g. $2.06\,x^{0.69} + 0.39\log x$ against $E[y \mid X] = 2x^{0.7} + 0.40\log X$). PySR's default pick drops the small term, which is why it "recovers" the form with $a$ biased by 6%.
   - Under strong endogeneity PySR's default pick never finds the form (0/50).
   - Form recovery alone would have hidden this bias.
2. **Symbolic IV is close to the oracle IV fit of the true form.** Its errors are within about 1.5× of that fit and its constants are unbiased. Its errors are 7–12× smaller than plain SR in sample and 2.5–18× smaller in extrapolation.
3. **Symbolic IV recovers the true form in 66–92% of runs. The failures come from selection, not search:** only 2 of 200 were search failures. The rest are of two opposite kinds:
   - a simpler wrong formula when separation is weak (7 of the 17 power-law failures in the strong setting are $x + c$); the two-step statistic contributes to this failure, since it scores a badly fitting formula leniently (§12.7);
   - a contrived formula, often built with `max`, whose extra constant fits the moments slightly better.
4. **The penalty matters.** Recovery was 66–92% with BIC, 52–68% with HQIC and 28–40% with AIC; the median MMSC gap to the runner-up shrinks from 2–5 to below 1. Even BIC ignores the search over structures (§7); Phase 4 added a structure-aware penalty (§12.3).
5. **Sensitivity** (power law, strong setting, 20 seeds):
   - More instruments help: recovery was 30% at $K = 8$, 60% at $K = 13$ and 70% at $K = 25$ (Fisher $p = 0.03$ for 8 vs. 25, one comparison of several).
   - The bound $C \in \{3, 10, 100\}$ made no detectable difference ($p = 0.75$), as expected without oscillatory operators.
6. **Cost:** median 26 s per symbolic-IV search against 4 s for plain PySR ($n = 2000$, 8 threads).

### 12.2 Baselines (Phase 3)

The tables of this section are those of the first run, under the rule it was run with; §12.10 gives a second run of the same units under that rule and under the final rule.

The Phase 2 D1 cells (same data) plus design D2, where the control-function assumption fails but the IV condition holds. There are 50 seeds per cell ($n = 2000$), except DeepIV (20). "MMSC" in this section is the rule of §12.1: the two-step $J$ statistic with the BIC penalty and no structure term. Full tables, including oracle and wrong-form IV, elasticities, extrapolation, runtimes, and each method's paired win rate against symbolic IV: [`experiments/phase3/summary.md`](experiments/phase3/summary.md).

Each formula entry is: true form recovered, then median in-sample error (units of sd of $f_0$). Curves give no formula, so only their error is shown.

| Cell | $f_0$ | Symbolic IV | Sieve 2SLS → PySR, MMSC | KIV / DeepIV → PySR, MMSC | Sieve 2SLS → PySR, PySR's pick | Control-function SR | Library + sparse IV | SRIT-style | Curves: sieve / KIV / DeepIV |
|---|---|---|---|---|---|---|---|---|---|
| D1 default | $2x^{0.7}$ | 86%, 0.013 | 90%, 0.014 | 64% / 90% | 16%, 0.052 | 84%, 0.006 | 0%, 0.037 | 0%, 0.282 | 0.076 / 0.721 / 0.395 |
| D1 default | $1 + 2\log x$ | 92%, 0.020 | 98%, 0.016 | 64% / 95% | 8%, 0.032 | 100%, 0.011 | 36%, 0.024 | 98%, 0.400 | 0.032 / 0.375 / 0.126 |
| D1 strong | $2x^{0.7}$ | 66%, 0.039 | 74%, 0.036 | 62% / 80% | 4%, 0.101 | 72%, 0.015 | 0%, 0.054 | 0%, 0.505 | 0.110 / 0.765 / 0.447 |
| D1 strong | $1 + 2\log x$ | 80%, 0.033 | 86%, 0.030 | 42% / 80% | 2%, 0.072 | 100%, 0.021 | 28%, 0.051 | 86%, 0.599 | 0.076 / 0.436 / 0.201 |
| D2 | $2x^{0.7}$ | 86%, 0.006 | 100%, 0.005 | 56% / 90% | 52%, 0.039 | 0%, 0.014 | 0%, 0.082 | 0%, 0.123 | 0.106 / 0.936 / 0.671 |
| D2 | $1 + 2\log x$ | 88%, 0.020 | 100%, 0.016 | 78% / 100% | 12%, 0.029 | 42%, 0.034 | 52%, 0.017 | 40%, 0.369 | 0.031 / 0.333 / 0.127 |

**Findings**

1. **Selection is what works.**
   - Distilling a sieve-2SLS fit and scoring the resulting formulas by MMSC on the original data recovered the true form in 74–100% of runs. That is more often than the one-step search in every cell: on the same data, 37 runs were recovered only by distillation + MMSC and 12 only by the one-step search (exact McNemar $p = 0.0005$). This is under the rule of this section; under the final rule the two recover equally often (§12.10).
   - The same distilled candidates with PySR's own pick, the version in the literature, recovered the form in 2–52%.
   - Even the poor KIV curve gives 42–78% once its candidates are scored by MMSC.
   - Hypothesis for Phase 4: fronts fitted to a smooth curve contain fewer contrived formulas that fit moment noise. This led to the repositioning in §4.
2. **Control-function SR wins when its assumption holds and fails when it does not, as §8.1 predicted.**
   - On D1 it has the lowest errors of any method (0.006–0.021).
   - On D2 its recovery falls to 0% (power law) and 42% (log law); it gets the curve's shape wrong while staying close in sample. There it beats symbolic IV on error in only 30% of seeds.
   - IV-based selection works in both designs.
3. **Library + sparse IV approximates well but rarely recovers exact laws.** It has competitive in-sample errors (0.017–0.082). It never recovers the power law, which is not in its library. For the log law, which is, cross-validated Lasso usually adds terms (28–52% recovery).
4. **Black-box NPIV curves are less accurate and extrapolate badly.**
   - Sieve 2SLS is the best of them (0.03–0.11).
   - KIV struggles at these instrument strengths (0.33–0.94); with $\pi = 3$ its error is about 0.05, so this is ill-posedness, not a bug.
   - Beyond the data, curves err by 0.1–4.7, against 0.02–0.30 for the selected formulas.
5. **Guessing the form is costly.** IV fits of an assumed linear, log or power form have in-sample errors of 0.3–2.4 and extrapolation errors of 1.9–9.3.
6. **SRIT-style pruning does not fix endogeneity.** It keeps Z in all 300 runs, because Z is informative about $y$ given $X$ when $X$ is confounded. Its implied $f$ carries the confounding term, with errors of 0.12–0.60: usually worse than plain SR.

### 12.3 Full grid (Phase 4)

**Searches:** 1,098: the 528 of the Phase 4 run, 12 seeds per cell (about 12 hours), plus 570 run afterwards to raise the 15 headline cells to 50 seeds (`phase4.py --grid headline`, about 8 hours; §11, "Before the paper"). Every Pareto front was saved, and the selection rules were applied afterwards to the same fronts, with the pilot-robust-weight $J$ statistic of §6.3 in every rule. Comparisons across rules and candidate sets (the second and third tables below, the ablation and the separation analysis) use the balanced grid of 12 seeds; the per-cell tables use every seed. The grids:
- **Breadth:** five laws × designs D1–D5 at $n = 2000$.
- **$n$-scaling:** power and log laws in the D1 strong setting, $n = 1000$ to $50\,000$.
- **Operator ablation:** no `max`.
- **Control function:** D2 with larger $\gamma$.

**Candidate sets:**
- PySR's squared-error front ("plain");
- the one-step IV front;
- PySR distilled from a sieve-2SLS curve;
- the projected-Lasso library path;
- all of these pooled.

**Selection rules:**
- MMSC with BIC, HQIC and AIC penalties;
- BIC plus a structure term $w \cdot \text{nodes} \cdot \ln m$, with $m$ the number of symbols;
- BIC with $2K$ instruments;
- BIC with kernel (Nyström) instruments;
- a two-fold cross-fitted criterion.

Full tables, including per-cell errors, the operator ablation and the separation table: [`experiments/phase4/summary.md`](experiments/phase4/summary.md).

**Breadth: true form recovered by the pooled candidates with BIC + structure ($w = 0.5$); in brackets, the share of runs whose candidates contain the true form** ($n = 2000$; **50 seeds** in the D1 and D3 cells of the log and power laws and in every D5 cell, 12 seeds elsewhere; a 50-seed rate carries a 95% interval of about ±7 points at 90% and ±14 at 60%):

| Law | D1 confounding | D2 heterosk. first stage | D3 simultaneity | D4 discrete $Z$ ($J = 4$) | D5 weak $Z$ ($\pi = 0.1$) |
|---|---|---|---|---|---|
| $1 + 2\log x$ | **98%** (100%) | 100% (100%) | **86%** (100%) | 92% (100%) | **66%** (100%) |
| $2x^{0.7}$ | **98%** (100%) | 100% (100%) | **56%** (84%) | 92% (100%) | **24%** (100%) |
| $x - 0.8\max(x - 1.5, 0)$ | 8% (8%) | 0% (33%) | 0% (0%) | 0% (0%) | **0%** (0%) |
| $3x/(1 + x)$ | 25% (58%) | 25% (33%) | 17% (42%) | 0% (25%) | **0%** (4%) |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 100% (100%) | 92% (100%) | – | 92% (100%) | **0%** (4%) |

**Selection rules × candidate sets** (all 456 runs with $n \le 5000$ of the balanced grid; recovery rate):

| Rule | Plain PySR front | One-step IV front | Distilled front | Library path | All pooled |
|---|---|---|---|---|---|
| MMSC-BIC | 56% | 53% | 58% | 30% | 55% |
| MMSC-HQIC | 52% | 44% | 55% | 27% | 48% |
| MMSC-AIC | 44% | 27% | 43% | 15% | 30% |
| **BIC + structure ($w = 0.5$)** | 57% | 60% | **64%** | 31% | **64%** |
| BIC, $2K$ instruments | 54% | 53% | 58% | 29% | 56% |
| BIC, kernel instruments | 53% | 53% | 56% | 29% | 55% |
| Cross-fitted criterion | 36% | 31% | 41% | 20% | 28% |

The columns cover different runs: the plain front exists only up to $n = 10\,000$, and the one-step front is absent from the control-function grid. Same-run comparisons are in the findings.

<picture><source media="(prefers-color-scheme: dark)" srcset="experiments/phase4/fig_nscale_dark.png"><img alt="Recovery rate against sample size in the D1 strong setting, for the distilled, plain-PySR and one-step candidates scored by MMSC with the structure term, and for plain PySR's own pick. The numbers are in experiments/phase4/summary.md, section 4." src="experiments/phase4/fig_nscale_light.png"></picture>

**Findings**

1. **The instrument does its work when formulas are scored, not when they are generated.**
   - On the same runs (breadth, D1–D4), MMSC-BIC recovered the law from plain PySR's front about as often as from the IV-specific fronts: 51%, against 50% (one-step), 51% (distilled) and 49% (pooled).
   - In the strong-endogeneity $n$-scaling cells, PySR's own pick recovered the power law in no run at any $n$ (50 seeds per cell at $n \le 5000$, 12 beyond). Yet its front contained the true form in every run, and MMSC selected it in 90–100% of runs (BIC + structure; 83–98% with BIC alone).
   - Where PySR's own pick does get the form, its constants are biased: the log-law slope is 2.38–2.41 in D1, D2 and D4 against 2.00–2.01 with MMSC, and its in-sample errors are 5–16× larger.
   - IV-specific generators matter where endogeneity changes the shape of $E[y \mid X]$. Under simultaneity (D3), the plain front contains the true form in 25% of runs, against 44–48% for the one-step and distilled fronts.
   - The cheap generators are also faster: over the full grid, whose samples reach $n = 50\,000$, a median of 9 s per plain or distilled search against 61 s for the one-step search (26 s against 4 s at $n = 2000$ in §12.1).
2. **A structure term is needed, as Theorem 2's $\log\lvert\mathcal S_L\rvert$ suggests.**
   - BIC + $0.5 \cdot \text{nodes} \cdot \ln m$ raised pooled recovery from 55% to 64% (48 runs won, 5 lost; McNemar $p < 0.001$).
   - In the $n$-scaling cells it gave 96–100% recovery at $n = 5000$ (50 seeds) for every generator, and 83–100% from $n = 10\,000$, where each cell has 12 seeds and loses at most two of them.
   - With BIC alone, recovery of $2x^{0.7}$ from the distilled and pooled candidates plateaus: 82–88% of the 50 runs at $n = 5000$ and 75–92% of the 12 runs at each $n$ from $10\,000$ to $50\,000$. The rest chose a near-duplicate, for example $(x\,e^{x/\max(c,\,x)})^{0.7}$ or $x^{0.75}(x e^{-x} + 1.74)$. These have the same number of constants as the truth, differ from it only at small $x$, and are separated by their size, not by the moments.
   - **The term resolves most of this, not all.** With it, recovery of the power law is 98–100% at $n = 5000$ but 83–92% from $n = 10\,000$: a near-duplicate of this kind, $x^{0.75}(x e^{-x} + 1.74)$ at $n = 10\,000$ and $(x(x e^{-x} + c))^{\theta}$ with $\theta \approx 0.73$ at $20\,000$ and $50\,000$, still wins in one run of twelve (two for the pooled candidates at $n = 10\,000$).
   - The term costs recovery on the saturation law, whose true form $ax/(b + x)$ is long: pooled recovery in D1 fell from 42% to 25%. The templates of §12.6 more than repair that.
3. **Other rules:**
   - HQIC (48%), AIC (30%) and the cross-fitted criterion (28%) are worse than BIC (55%). Cross-fitting fails because over-parameterized formulas that contain the truth tie with it on held-out moments.
   - Doubling $K$ at the selection stage made no detectable difference (56% against 55%; 17 runs won, 11 lost; $p = 0.35$).
   - Neither did kernel instruments (criterion (c)) in place of splines (55% against 55%; 17 won, 17 lost).
4. **Why distilled fronts select better** (the Phase 3 hypothesis, confirmed):
   - They contain the true form more often than one-step fronts (74% vs. 65%).
   - They hold fewer wrong formulas that outscore the truth under BIC (0.9 vs. 1.3 per run; at least one in 32% vs. 40% of runs).
   - **Pooling** (a median of 28 candidates per run) raises coverage to 79%, but triples these wrong formulas (2.7 per run). Recovery given coverage falls from 84% to 75%, so the pooled set does not beat the distilled front alone (64% for both with the structure term).
5. **The library baseline's limit is coverage, not the IV logic.**
   - Its Lasso path scored by MMSC recovers the log law in 94/92/92/75% of runs in D1–D4, against 28–52% with cross-validated Lasso (Phase 3, in D1 and D2).
   - Given coverage it recovers 92% of the time.
   - It contains the true form in only 35% of runs, because only the log law is in its library.
6. **Dropping `max` does not help.** In paired comparisons on the same data, no difference exceeded 3 runs ($p \ge 0.5$); without `max`, contrived winners use other operators.
7. **Separation explains the selection failures, in a corrected form (§7).**
   - $\delta_L$ over all wrong trees was about 0 in every cell, so it cannot tell apart the cells where selection works. Restricted to wrong formulas with no more constants than the law, the separation alone is still unrelated to recovery (Spearman −0.07 across the 36 cells of the table below); it is the margin, which sets it against the penalty saved, that tracks recovery.
   - The penalty-adjusted margin $\min_s [n\delta_s/\sigma_u^2 - (p_0 - p_s)\ln n]$, over wrong trees with $p_s \le p_0$, tracked recovery among runs whose candidates contained the true form: Spearman 0.57 ($p < 0.001$) across 32 cells; 76% recovery when the margin is positive, 26% when it is not.
   - **Caveat:** the margin is a worst case over the wrong formulas that any run produced. It is computed with the 2SLS weight and the error variance as the scale (the common-scale comparison of §6.3), while the runs were selected with the pilot robust weight.
8. **Where it fails:**
   - **Search failures:** the kink law was recovered in one pooled run of 98 (in D1); no generator produced it in more than 33% of runs. The saturation law appeared in 25–58% of runs in D1–D4.
   - **Weak instruments (D5):** the selected formula has the true form in 66% of runs for the log law and 24% for the power law (50 seeds each), and in none for the other three laws, which were candidates in at most 4% of runs. A recovered form is not an identified function there. Across the five laws the selected formulas err by 0.2–0.6 sd in sample and 0.6–7.3 out of sample (medians), and the recovered log formulas have a median slope of 2.31 against the true 2. Plain PySR's own pick is less accurate in sample for every law and more accurate out of sample for two of the five. The method should report weak identification here rather than a formula (§6.4); it does in 97% of these runs (§12.4).
9. **The control-function test was inconclusive.**
   - With $\gamma = 0.45$ and $0.6$, control-function SR still never recovered the power law (0%). Its in-sample error fell to 0.003, and its log-law recovery rose to 83% and 100%.
   - In D2, a larger $\gamma$ also increases the variance of $X$ given $Z$, so the design does not isolate the failure of the control-function assumption.
10. **Accuracy** (breadth, D1–D4, balanced grid, pooled + structure):
    - Median in-sample error is 0.036, against 0.129 for the sieve-2SLS curve.
    - Out of sample, the error is 0.090 when the form is recovered, 0.70 when it is not, and 0.76 for the sieve curve.

<picture><source media="(prefers-color-scheme: dark)" srcset="experiments/phase4/fig_separation_dark.png"><img alt="Recovery given coverage against the penalty-adjusted separation margin, one point per cell. Cells with a positive margin mostly recover the law; cells with a negative margin mostly do not. The numbers are in experiments/phase4/summary.md, section 7." src="experiments/phase4/fig_separation_light.png"></picture>

### 12.4 Simulations of the theory (Phase 5)

Three experiments on the saved Phase 4 fronts, no new searches. Full tables: [`experiments/phase5/summary.md`](experiments/phase5/summary.md); details and interpretation: [THEORY.md §7.1](THEORY.md).

**Inference after selection (Theorem 1 (iii)).** For each breadth run, the law's own form and the formula selected by pooled candidates + BIC + structure (when it has the true form) were estimated by two-step GMM on 10 fresh samples and on the selection sample itself: 10,241 fits on 629 runs (one run failed numerically). The selection uses the pilot robust weight; the estimation of the one selected formula uses that formula's own two-step weight.

| | Constants covered (95% nominal) | $f$(median) | Elasticity | $J$ rejects (5%) | AR covers |
|---|---|---|---|---|---|
| D1–D4, true form (oracle), fresh samples | 92–95% | 93–94% | 92–96% | 4–6% | 93–97% |
| D1–D4, selected tree, fresh samples | 91–94% | 93–94% | 91–94% | 4–6% | 93–97% |
| D1–D4, selected tree, same sample | 85–93% | 88–93% | 88–96% | 0–3% | 97% |
| D5 weak $Z$, true form, fresh samples | 71% | 63% | 61% | 9% | 96% |

- On independent samples, intervals, $J$ and AR sets are close to nominal, for the selected tree as for the oracle, and the standard errors are calibrated (in D1–D4 the standard deviation of $\hat\theta - \theta_0$ across fresh samples is 0.90–0.99 times the mean reported standard error).
- On the selection sample, coverage of the constants drops to 85–89% in D1–D3 (93% with the discrete instrument): the post-selection distortion that splitting avoids.
- Under the weak instrument, Wald intervals fail and AR sets do not, as the theorem says. The same holds in the 45 weak-instrument runs whose selected formula has the true form: on fresh samples its Wald intervals cover the constants 65% of the time and the AR set 96%.
- 295 of the 302 selected trees had a unique set of constants reproducing $f_0$, as the theorem's regularity assumption requires; the seven exceptions are log-law formulas built with `max`.

**Candidates from one sample, selection on another (Corollary 2.3).** D1 strong, the $n = 1000$ fronts, 12 seeds. When the same candidates are selected on five fresh samples of $n = 1000$ instead of the sample they were fitted to, the wrong candidates that outscore the truth fall from 2.25 to 0.80 per run (power law) and from 0.33 to 0.23 (log law) in the pooled set. Recovery at equal selection size changes by −10 to +25 points across the eight cells (median +7.5): it rises by 23–25 points in three of the four power-law cells and falls by 5–10 points for the distilled log-law candidates, which same-sample selection already recovered in 92–100% of runs. Same-sample selection on the full $n = 2000$ with the structure term recovers more than split selection for the power law (92% against 83% with the pooled candidates, 100% against 88% with the distilled ones), where halving the sample halves a separation that is already small, but not for the log law (92% against 93%, and 83% against 90%). Splitting is the right tool for inference; for selection it did not improve on the full sample where recovery is hardest, and with 12 candidate sets per cell the differences are within sampling error.

**The identification diagnostic (THEORY.md Proposition 5; `symiv.identification`).** On every breadth run (630 after the 50-seed extension), with the pooled candidates and the BIC + structure selection, on the run's own data ($\tau = 0.2$):

| | Runs | Flagged as weakly identified or rejected | Of which rejected | True form in the confidence set |
|---|---|---|---|---|
| D5 weak instrument, all runs | 250 | **97%** | 11% | 99% |
| D1–D4, form recovered | 258 | 7% | 1% | 100% (257 of 258) |
| D1–D4, statistical failure | 42 | 24% | 5% | 95% (40 of 42) |
| D1–D4, search failure | 80 | 49% | 5% | – |

- **The weak instrument is caught in 243 of the 250 D5 runs (97%), not in all.** The median first-stage $F$ is 3, 87% of the candidates are not rejected, and the data allow formulas 0.9 sd away from the selected one (median of the farthest). 86% of the runs are reported "weakly identified", 11% "rejected" and 3% "identified". In those seven runs, five of which selected the true form, every candidate the data do not reject lies within $\tau$ of the selected formula while that formula is 0.16–0.32 sd from $f_0$: the report understates the uncertainty there. Of the 45 D5 runs whose selected formula has the true form, 40 are flagged.
- **False alarms are 7%.** Where the instrument is strong and the selection right, 18 of 258 runs are flagged (95% interval 4–11%): 16 as weakly identified and 2 as rejected. At $\tau = 0.1$ the rate would be 17%, with 48% of the statistical failures caught instead of 24%.
- The confidence set covers the true form in 400 of the 404 runs where it was a candidate (99%; nominal $\ge 95\%$).
- **Statistical failures:** the true form was in the confidence set in 40 of the 42, and the diagnostic reports it as a different formula in 24%. In 31 of the other 32 the selected formula is within 0.2 sd of the truth: near-duplicates, where the function is right and only the tree is not minimal.
- **It cannot detect a search failure whose wrong formula fits the moments:** 51% of the search failures pass as identified (25 of the 41 with the kink law, 25 of the 41 in D3), because the wrong formula fits the moments and the other candidates agree with it.
- **Discrete instrument (D4):** 37% of runs are "weakly identified" despite $F \approx 640$: with $K = 4$ moments the S test has little power.

### 12.5 Applications (Phase 6)

**Simulated economic environments (§8.2).** 20 seeds per law, $n = 2000$; candidates from plain PySR, PySR distilled from a sieve-2SLS curve and the library path, pooled; selection by BIC + structure. Full table: [`experiments/phase6/summary.md`](experiments/phase6/summary.md).

| Environment | Law | Plain PySR, own pick: recovered / error | Pooled + BIC | **Pooled + BIC + structure** | Error: selected / oracle IV | Elasticity at the median: truth / selected | First-stage $F$ |
|---|---|---|---|---|---|---|---|
| Demand, D6 | $3p^{-0.5}$ | 0% / 0.43 | 95% | **100%** | 0.032 / 0.029 | −0.50 / −0.49 | 332 |
| Demand, D6 | $6 - 1.5\log p$ | 0% / 0.33 | 80% | **100%** | 0.026 / 0.024 | −0.62 / −0.61 | 338 |
| Demand, D6 | $6/(1 + p)$ | 0% / 0.57 | 60% | **75%** | 0.041 / 0.025 | −0.78 / −0.77 | 330 |
| Labour, $\pi = 0.5$ | $8w\,e^{-0.5w}$ | 0% / 0.42 | 75% | **80%** | 0.037 / 0.033 | 0.50 / 0.49 | 40 |
| Labour, $\pi = 0.5$ | $5 + 2\log w - 0.6(\log w)^2$ | 0% / 0.30 | 15% | **10%** | 0.110 / 0.051 | 0.40 / 0.34 | 40 |
| Labour, $\pi = 1$ (control) | $8w\,e^{-0.5w}$ | 60% / 0.21 | 75% | **75%** | 0.026 / 0.025 | 0.50 / 0.50 | 161 |
| Labour, $\pi = 1$ (control) | $5 + 0.5\log w - 0.6(\log w)^2$ | 10% / 0.37 | 20% | **20%** | 0.097 / 0.032 | 0.10 / 0.11 | 161 |

- **Demand curves are recovered.** With a cost shifter, the constant-elasticity and log-linear demand curves are recovered in every run, with close to the oracle's error (0.03 sd) and the right price elasticity; plain PySR never recovers them (its picks carry the simultaneity bias, errors 0.3–0.6 sd). The hyperbolic demand $6/(1 + p)$ is recovered in 75% of runs; the misses are near-duplicates such as $3.2p^{-0.73}$, with the elasticity still right.
- **Backward-bending labour supply exposes a limit.** With $\pi = 0.5$ only 7% of wages lie past the peak of the quadratic-in-logs law, and the law is recovered in 2 runs of 20: in 7 of the 9 runs where it was a candidate, a wrong formula such as $7.0 - 2.3/(w + 0.13)$ beat it (Theorem 2's separation channel). The selected formulas are closer to the truth than plain PySR's (0.11 against 0.30 sd) but twice as far as the oracle's (0.05). The hump law, whose peak sits inside the data, is recovered in 80% of runs with near-oracle error.
- **The control shows what identification needs.** With $\pi = 1$ and the quadratic's peak near the median wage, recovery rises only to 20%, and now every miss is a search failure: the 3-constant form was a candidate in just 20% of runs, and whenever it was, it was selected. The hump is recovered in 75% of runs, again equal to its coverage. So for these shapes the binding constraint is the search's coverage of 3-constant forms, not selection; supplying the quadratic as a template raises recovery to 90%, and an eight-fold search budget to 75% (§12.6).
- **What the identification diagnostic says.** Every demand run is "identified". The hump runs are "weakly identified" in every case at $\pi = 0.5$ and in 95% at $\pi = 1$, even where the form was recovered: candidates 0.3–0.9 sd away at $\pi = 0.5$ (0.3 sd at the median at $\pi = 1$) are not rejected, because a bump is a feature that the smoothing of $E[\cdot \mid Z]$ nearly erases. So the recovered hump is correct but not pinned down by the data, and the method says so. For the quadratic at $\pi = 0.5$, of the 18 wrong selections 11 are flagged as weakly identified and 7 pass as identified; none fails its own S test. At $\pi = 1$, 75% of the quadratic's runs are reported "identified" although the form is recovered in 20%: the diagnostic does not see a search failure. Building this environment also exposed a weakness of the S test, a formula that misfits 2% of the sample badly inflates its own robust weight and escapes rejection, which is now handled by winsorizing the residuals inside the weight (THEORY.md §3.2).

*The Engel and Angrist–Krueger runs below were made with the pooled candidates of the development experiments; §12.11 gives the selections with the candidates of the method (the plain front and the templates). The tests of the fixed forms are the same under both.*

**Engel curves (§8.3): the method reports shapes and tests, not a confident formula.** Blundell, Chen & Kristensen's FES 1995 sample (1,655 married couples; 628 without children, 1,027 with; `experiments/phase6_engel.py`; full output in [experiments/phase6/engel.md](experiments/phase6/engel.md)): budget share on log total expenditure, instrumented by the head's log earnings ($K = 9$–$12$ spline instruments; first-stage $F$ = 31–59). Candidates from plain PySR, distillation, the library path and the template library, pooled; selection by BIC + structure; then the identification report, and the S tests of the Working–Leser (linear in log expenditure) and quadratic forms with an AR interval for the quadratic term. The selection uses the pilot robust weight of §6.3. On synthetic FES-like data with a planted Working–Leser share `0.45 − 0.06 log x` the same pipeline does not return the planted line: it selects the near-duplicate `0.9934^((log x)^2) − 0.696`, which lies within 0.10 sd of the line, reports "identified", and does not reject the Working–Leser form (S = 13.1 against 19.7). Selected with the two-step statistic, the same candidates return the planted line (§12.7).

| Share | Selected, all couples | Shape | Verdict: all / no children / with children | Working–Leser rejected | Quadratic term's AR interval excludes 0 |
|---|---|---|---|---|---|
| food | `0.747^x` (share ∝ expenditure$^{-0.29}$) | decreasing | weak / weak / weak | no / no / no | no / no / no |
| catering | constant 0.080 | flat | weak / weak / weak | no / no / no | no / no / no |
| alcohol | `0.19 − 0.025 log x` (a template) | decreasing | weak / weak / weak | no / no / no | no / no / no |
| fuel | `(log x)^{-5.3}` | decreasing | weak / identified / weak | no / no / at the margin (18.4 vs 18.3) | no / no / at the margin ([0.000, 0.084]) |
| motor | `0.693^x`; within the confidence set: `0.015 / max(0.097, x − 5.87)` | decreasing | **rejected** / weak / **rejected** | **yes** / no / **yes** | **yes** / **yes** / **yes** |
| fares | constant 0.015; within the set: `0.0028 x` | flat | **rejected** / weak / weak | no / no / no | no / no / no |
| leisure | `0.00051 e^x` (share ∝ expenditure) | increasing | weak / weak / weak | no / no / no | no / no / no |

- **The known answers hold.** The food share is compatible with Working–Leser in all three samples: the linear-in-log-expenditure form is never rejected and the quadratic term's AR interval always contains zero. The motor share needs a quadratic term: its AR interval excludes zero in all three samples and the Working–Leser form is rejected in two, the case Banks, Blundell & Lewbel (1997) make for some goods. Fuel sits at the margin in the with-children sample. Leisure is a luxury (increasing), food and fuel necessities (decreasing); catering and fares are flat within the data's power.
- **One of the 21 cases is "identified"** (fuel, couples without children: 31 of the 32 other candidates pass the S test and none is more than 0.18 sd from the selected `(log x)^{-5.5}`); 17 are "weakly identified" and 3 "rejected". With 628–1,655 households and shares whose noise dwarfs their structural variation, 20–40 other candidates per weakly identified share pass the S test, up to 0.25–2.6 sd of the selected curve apart; the report lists them instead of claiming one formula. The selection itself fails its own S test three times (motor twice, fares once); the pick restricted to the confidence set is then reported, a kinked hyperbola for motor and a line through the origin for fares.
- **Plain PySR's own pick coincides with the IV selection** for food, motor and leisure in the full sample (`0.747^x`, `0.693^x`, `0.00051 e^x`; for fuel plain PySR picks `0.60^x`): on these data the conditional-mean and the structural shapes are close in the bulk of the sample, so the instrument's work shows in the tests and the set, not in the pick. The templates changed one pick (alcohol, all couples: the Working–Leser template replaced a quadratic in the level of log expenditure).
- Cost: 21 runs in about 23 minutes: 13 minutes of searches, 10 of selection and tests.

**Angrist–Krueger (1991) stress test (§8.3): the method returns no confident formula, as it should.** 329,509 men born 1930–39; log weekly wage demeaned within birth year; schooling instrumented by quarter of birth (`experiments/phase6_ak.py`; full output in [experiments/phase6/ak.md](experiments/phase6/ak.md)).
- *Replication.* With the 30 within-cohort quarter-of-birth contrasts (AK's Table V), the first-stage $F$ is 4.9 (Bound, Jaeger & Baker report 4.7–4.9), the OLS return 0.071 and the 2SLS return 0.089 (AK: 0.071 and 0.089). With the 3 overall contrasts, $F = 34$ and 2SLS gives 0.103.
- *Selection.* With the 30 instruments the method selects `log(0.075 (s + 1))`, a concave return profile (0.10 per year at 9 years of schooling, 0.07 at 13, 0.06 at 17), which is also plain PySR's own pick: the moments do not move the formula away from the conditional-mean shape. With the 3 instruments BIC alone selects `log(s) − 2.588`, and BIC + structure a constant, 0.00024: no formula in schooling at all.
- *The diagnostic: "weakly identified" with 30 instruments, "rejected" with 3.* With 30 instruments, 21 of the 27 other candidates are not rejected, the farthest 1.17 sd from the selected formula. With 3, the selected constant fails its own S test at the margin (9.6 against 9.5) and 16 of the 21 other candidates are not rejected, the farthest 4.71 sd away and the linear return of 0.103 among them. The identification-robust AR interval for the linear return is $[-0.01, 0.44]$ against the Wald interval $[0.06, 0.16]$ with 30 instruments, and $[-0.01, 0.26]$ against $[0.03, 0.18]$ with 3: 2–5 times wider, and including zero. With 3 instruments ($K = 4$) a formula with four constants can fit the moments exactly (Proposition 4); with 30, the compulsory-schooling variation is too small to tell shapes apart. A confident formula would have been wrong here; the method does not give one.
- The sieve-2SLS curve shows the NPIV instability the plan anticipated: with 3 instruments it moves by $-1.0$ log points between 8 and 12 years and by $+2.5$ between 12 and 16.

### 12.6 Search budget and templates

The cells where the base search of §12.1–12.5 rarely proposed the law (§11, "Before the paper"): D1 and D3 × the kink and saturation laws (seeds 0–11, paired with the Phase 4 runs) and the two quadratic labour-supply laws (seeds 0–19, paired with Phase 6); 88 runs, four arms each, 352 analyses. Arms: the **base** budget (40 iterations, 31 populations, size ≤ 15, from the saved fronts); base **+ templates** (`symiv.templates`: 11 textbook shapes with free constants, scored like any candidate); a **large** budget (200 iterations, 40 populations, size ≤ 25, two restarts pooled: about eight times the compute, 2–2.7 minutes per run instead of 6–19 seconds); and large + templates. Plain PySR and distillation only, plus the library path; the one-step front is left out so the arms compare. Selection by BIC + structure. Script `experiments/phase7_budget.py`; full tables with intervals and paired tests in [experiments/phase7/budget.md](experiments/phase7/budget.md).

**Coverage → recovery** (pooled candidates; coverage = some candidate has the true form):

| Cell | Law | Base | Base + templates | Large | Large + templates |
|---|---|---|---|---|---|
| D1 | $x - 0.8\max(x - 1.5, 0)$ | 0% → 0% | 100% → 8% | 8% → 0% | 100% → 8% |
| D1 | $3x/(1 + x)$ | 50% → 33% | 100% → **58%** | 42% → 17% | 100% → 42% |
| D3 | $x - 0.8\max(x - 1.5, 0)$ | 0% → 0% | 100% → 0% | 0% → 0% | 100% → 0% |
| D3 | $3x/(1 + x)$ | 25% → 0% | 100% → 25% | 42% → 33% | 100% → 25% |
| Labour, $\pi = 0.5$ | $5 + 2\log w - 0.6(\log w)^2$ | 45% → 10% | 100% → 10% | 90% → 20% | 100% → 20% |
| Labour, $\pi = 1$ | $5 + 0.5\log w - 0.6(\log w)^2$ | 20% → 20% | 100% → **90%** | 95% → 75% | 100% → 85% |
| **All 88 runs** | | 25% → 11% | 100% → **35%** | 55% → 28% | 100% → 34% |
| Recovery given coverage | | 45% | 35% | 52% | 34% |
| Candidates per run (median) | | 23–30 | 34–40 | 57–68 | 68–80 |
| Wrong formulas that outscore the truth, per run | | 2.1 | 2.5 | 3.8 | 4.2 |

Paired on the same data: large vs. base, coverage +33 / −7 runs ($p < 0.001$), recovery +20 / −5 ($p = 0.004$); base + templates vs. base, recovery +21 / −0 ($p < 0.001$); large + templates vs. large, +6 / −1 ($p = 0.125$); base + templates vs. large, +11 / −5 ($p = 0.21$).

1. **A larger search budget buys coverage and, without templates, recovery.** Eight times the compute raised coverage from 25% to 55% of runs, and found the three-constant quadratic labour law in 90–95% of runs instead of 20–45%. Recovery rose from 11% to 28% ($p = 0.004$), most of it in one cell: the quadratic labour law at $\pi = 1$, from 20% to 75% (+12 / −1, $p = 0.003$). The extra candidates also bring extra wrong formulas that outscore the truth, 3.8 per run instead of 2.1, and in the D1 saturation cell the large budget lost 3 runs the base budget had recovered and gained 1 (33% → 17%): the size of the candidate pool is a cost (Theorem 2's complexity channel), here smaller than the gain in coverage.
2. **Templates buy the same for free, and with them the larger budget adds nothing.** With the true form always a candidate, the quadratic labour law at $\pi = 1$ went from 20% to 90% ($p < 0.001$; the template or an equivalent rearrangement is the pick in 18 of 20 runs) and the saturation law in D1 from 33% to 58%. Base + templates is the best arm overall (35%), at the base cost; adding the large budget's candidates to the templates gives 34% (+4 / −5 runs).
3. **Where nothing helps, the limit is separation.** The kink law is recovered in one run of 24, and only with its template in the pool: a one-constant formula such as $x^{0.56}$ beats the three-constant kink under BIC + structure, because the moments barely distinguish them (the kink pays about 24 more in penalty and gains less than that in $J$); in D3, where only 6% of the regressor's mass lies past the kink, formulas such as $1.8x/\max(1.8, x)$ win, with an error of 0.13–0.14 sd. The quadratic labour law at $\pi = 0.5$ is found by the large budget in 90% of runs and selected in 20% (10% at the base budget): only 7% of wages lie past its peak (§12.5). The paper states both as limits: a threshold or a bend has to be inside the data and inside the instrument's reach.
4. **The method to present:** cheap generators (plain PySR and distillation at the base budget, and the library path) plus the template library, selection by BIC + structure, then the identification diagnostic. A larger free search is optional: without templates it raised recovery on the laws the base search rarely proposes, and with them it added nothing.

### 12.7 The selection statistic (Phase 8)

Which $J$ should enter the criterion of §6.3? Five versions were scored on identical candidates, with the same constants bound, penalties and recovery check, so that only the weight inside the statistic differs:

- **two-step**: Hansen's $J$ with a robust weight estimated from each candidate's own residuals (the statistic of §12.1–12.2);
- **common scale, true variance**: the 2SLS criterion divided by the true error variance (infeasible; a benchmark);
- **common scale, sieve variance**: the same divided by the residual variance of a sieve-2SLS fit (feasible; over the runs it is 1.02 times the true variance at the median, 0.57–2.26 from the 5th to the 95th percentile);
- **own scale**: the same divided by the candidate's own residual variance;
- **pilot robust weight**: one heteroskedasticity-robust weight from a pilot sieve-2SLS fit, shared by all candidates (the method's statistic, §6.3).

**Rescoring the saved fronts.** 1,050 saved runs of §12.3 with $n \le 10{,}000$, no new searches (`experiments/phase8_commonscale.py`; full tables, by cell and by candidate set, in [experiments/phase8/summary.md](experiments/phase8/summary.md)). Pooled candidates; recovery of the true form:

| Runs | Statistic | BIC | **BIC + structure** | Recovery given coverage | Wrong formulas that outscore the truth, per run | Median error of the pick |
|---|---|---|---|---|---|---|
| Balanced grid, 12 seeds per cell, $n \le 5000$ (456) | Two-step | 51% | 60% | 79% | 3.31 | 0.030 |
| | Common scale, true variance | 56% | 65% | 86% | 2.71 | 0.027 |
| | Common scale, sieve variance | 54% | 64% | 85% | 2.86 | 0.030 |
| | Own scale | 48% | 56% | 75% | 3.46 | 0.039 |
| | **Pilot robust weight** | 55% | **64%** | 85% | 3.04 | 0.031 |
| Strong instruments, D1–D4, all seeds (380) | Two-step | 56% | 68% | 86% | 1.98 | 0.025 |
| | Common scale, true variance | 57% | 69% | 87% | 1.78 | 0.024 |
| | Common scale, sieve variance | 57% | 69% | 87% | 1.91 | 0.024 |
| | Own scale | 53% | 65% | 82% | 2.07 | 0.026 |
| | **Pilot robust weight** | 57% | **68%** | 86% | 2.05 | 0.027 |
| Weak instrument, D5, all seeds (250) | Two-step | 0% | 0% | 1% | 12.30 | 1.000 |
| | Common scale, true variance | 9% | 17% | 41% | 10.11 | 0.527 |
| | Common scale, sieve variance | 9% | 16% | 39% | 10.06 | 0.518 |
| | Own scale | 0% | 0% | 1% | 13.06 | 1.000 |
| | **Pilot robust weight** | 9% | **18%** | 43% | 10.08 | 0.520 |
| $n$-scaling cells, D1 strong setting, all seeds (324) | Two-step | 72% | 85% | 85% | 0.60 | 0.022 |
| | Common scale, true variance | 77% | 94% | 94% | 0.39 | 0.021 |
| | Common scale, sieve variance | 77% | 94% | 94% | 0.38 | 0.021 |
| | Own scale | 72% | 89% | 89% | 0.56 | 0.022 |
| | **Pilot robust weight** | 74% | **89%** | 89% | 0.64 | 0.023 |

Paired on the same runs, BIC + structure, against the two-step statistic (runs won / lost, exact McNemar): pilot weight +34 / −14 on the balanced grid ($p = 0.006$), +12 / −11 in D1–D4 ($p = 1$), +44 / −0 in D5, +28 / −16 in the $n$-scaling cells ($p = 0.10$); common scale with the sieve variance +34 / −14, +10 / −5, +40 / −0 and +31 / −3; own scale −15 on the balanced grid (+15 / −30, $p = 0.04$). As a check of the computation, the pilot-weight column agrees with the selections of §12.3, computed separately from the same fronts, in 9,992 of 9,992 comparisons.

**Conditionally heteroskedastic errors.** The designs above have errors whose variance hardly depends on the instrument, where a common scalar scale is efficient. A new design makes it depend on it: D1 in the strong-endogeneity setting with the error multiplied by $\exp(hZ - h^2)$, so that the error variance at $Z = 1$ is $e^{4h}$ times that at $Z = -1$ (7.4 for $h = 0.5$, 55 for $h = 1$). Power and log laws, $n = 1000$ and 2000, 30 seeds: 360 new searches (plain PySR, distillation and the library path, pooled; `experiments/phase8_hetero.py`; by cell in [experiments/phase8/hetero.md](experiments/phase8/hetero.md)). Recovery with BIC + structure (BIC alone in parentheses), 120 runs per row:

| $h$ | Two-step | Common scale, true variance | Common scale, sieve variance | Own scale | **Pilot robust weight** |
|---|---|---|---|---|---|
| 0 | 80% (71%) | 92% (81%) | 92% (82%) | 87% (71%) | **85%** (74%) |
| 0.5 | 87% (83%) | 70% (57%) | 73% (62%) | 61% (42%) | **88%** (78%) |
| 1 | 89% (74%) | 41% (29%) | 43% (33%) | 28% (22%) | **82%** (78%) |

| $h$ | Wrong formulas that outscore the truth under BIC, per run: two-step / common scale, sieve / pilot | Median error of the pick: two-step / common scale, sieve / pilot |
|---|---|---|
| 0 | 0.53 / 0.27 / 0.62 | 0.031 / 0.027 / 0.030 |
| 0.5 | 0.49 / 1.18 / 0.62 | 0.029 / 0.036 / 0.032 |
| 1 | 0.54 / 4.17 / 1.15 | 0.012 / 0.197 / 0.020 |

Paired, BIC + structure: pilot weight against two-step, +26 / −26 over the 360 runs (+14 / −8 at $h = 0$, +7 / −5 at $h = 0.5$, +5 / −13 at $h = 1$, $p = 0.10$); pilot weight against the common scale with the sieve variance, +2 / −11 at $h = 0$ ($p = 0.02$), +19 / −1 at $h = 0.5$, +49 / −2 at $h = 1$.

1. **A weight estimated from each candidate's own residuals scores a badly fitting formula leniently.** Its weight matrix contains the misfit, so a wrong formula's $J$ is deflated. Where the instruments separate the law well this costs nothing (D1–D4: 68% with either robust weight); where they do not it decides the selection. Under the weak instrument the two-step statistic selects the true form in one run of 250, and in 47 of the 50 log-law runs its pick has one constant; the pilot weight selects the log form in 66% of those runs and the power form in 24%. For the power law at $n = 1000$ in the strong-endogeneity setting, recovery is 50% with the two-step statistic and 76% with the pilot weight (74% and 88% at $n = 2000$). The own-scale statistic has the same defect and is the worst of the five on the balanced grid.
2. **A common scalar scale is the best statistic under homoskedastic errors and fails under heteroskedastic ones.** It leads in the $n$-scaling cells (94% against 89% for the pilot weight and 85% for two-step) and at $h = 0$ (92% against 85% and 80%). With $h = 1$ it recovers 43% against 82–89% for the two robust weights, with four wrong formulas outscoring the truth per run and a median error of 0.20 sd. The true variance does no better than the sieve estimate, so the failure is the scalar weight's and not the estimate's.
3. **The pilot robust weight is the only version that fails in neither setting, and it is not uniformly best.** On the saved fronts it recovers as much as the two-step statistic where the instruments separate the law well and more where they do not, and under heteroskedasticity it stays close to it while the scalar scales collapse; at $h = 1$ it is behind (82% against 89%; 5 runs won, 13 lost, $p = 0.10$), and under homoskedastic errors it is behind the common scale (2 won, 11 lost at $h = 0$). Over the 360 heteroskedastic-design runs the two robust weights tie, 26 runs each.
4. **What the change of statistic cost.** Three results are worse under the pilot weight than under the two-step statistic, on the same candidates:
   - *The identification diagnostic.* With the two-step selection it flagged every weak-instrument run and 4% of the correct strong-instrument selections; with the pilot weight it flags 97% and 7% (§12.4). In the seven weak-instrument runs it does not flag, every candidate the data do not reject lies within $\tau$ of the selected formula.
   - *Large samples.* In the $n$-scaling cells at $n = 10{,}000$ the pilot weight with the structure term recovers the power law in 83% of runs and the log law in 92%, against 100% for the two-step and common-scale statistics, and at $n = 20{,}000$ and 50,000 a near-duplicate of the power law still wins in one run of twelve (§12.3).
   - *Synthetic Engel data.* The pipeline test of §12.5 returns a near-duplicate of the planted Working–Leser line, within 0.10 sd of it, and not the line, which the two-step statistic selected.
5. **The event behind the finite-sample bound is far from holding at these sample sizes.** Theorem 2 covers the pilot-weight statistic on the event that the estimated weight is sandwiched around its limit, $\lambda_-\Omega_*^{-1} \preceq \hat\Omega^{-1} \preceq \lambda_+\Omega_*^{-1}$, and the bound is useful only with constants near one (THEORY.md, the remark after Corollary 2.5). The tightest constants were computed for each of the 360 runs of the heteroskedastic design, with the data regenerated from the seeds and no search (`experiments/phase8_sandwich.py`; by cell in [experiments/phase8/sandwich.md](experiments/phase8/sandwich.md)): $\hat\Omega$ from the run's own pilot residuals, $\Omega_*$ from a sample of $10^6$ draws with the sieve of the run's dimension, and a fixed bounded spline basis with population knots in place of the code's sample knots. Median of $\lambda_-$ / median of $\lambda_+$ / median of the ratio $\lambda_+ / \lambda_-$, 120 runs per row:

   | $h$ | Second moment of the instruments, no residuals (the sandwich of Corollary 2.5) | Robust weight computed from the true errors | **Pilot weight against its limit** |
   |---|---|---|---|
   | 0 | 0.78 / 1.85 / 2.4 | 0.73 / 2.62 / 3.7 | **0.63 / 5.34 / 9.7** |
   | 0.5 | 0.78 / 1.85 / 2.4 | 0.71 / 3.19 / 4.7 | **0.27 / 6.21 / 25.1** |
   | 1 | 0.78 / 1.85 / 2.4 | 0.73 / 3.42 / 5.5 | **0.12 / 13.90 / 161.0** |

   In no run do both constants of the pilot weight lie between 2/3 and 3/2. The common cause is that spline instruments have boundary columns that few observations populate, so a $K \times K$ weighted second-moment matrix has poorly determined directions at $n = 1000$ and 2000; the pilot's residuals add to it, and for the power law the limit $\Omega_*$ is itself not the efficient weight. At these sample sizes the bound therefore certifies nothing for the pilot weight, the two channels of Theorem 2 (§7) are a qualitative reading of the failures, and the result that applies to the experiments is consistency, which needs only that the eigenvalues of $\hat\Omega$ stay bounded and bounded away from zero.
6. **Limits.** The pilot is one choice, a sieve-2SLS curve whose number of terms is chosen by cross-validation on the moment criterion; other pilots were not tried. The heteroskedastic design is one design with two laws and two sample sizes. The experiments of §12.1 and §12.2 use the two-step statistic with BIC and no structure term; §12.10 runs them again under both rules. For what the theory covers, see §7 and THEORY.md (Remark 5 to Theorem 1; the remark after Corollary 2.5): consistency holds for the pilot weight when the eigenvalues of the weight stay bounded and bounded away from zero, which follows from a fixed-dimension convergence of the sieve fit that is not verified, and the finite-sample bound holds for it only on an event whose probability is not bounded and which, by the measurement of point 5, is far from holding with constants near one at $n = 1000$ and 2000.

### 12.8 The method as presented: main grid, instrument strength, held-out laws and designs (Phase 9)

In this section and in §12.9 and §12.10, "the method" is the four-source pool, the candidate set with which the method was developed; §12.11 fixes the method as the plain front with the templates and calls this set "the pool". The recovery rates below use the corrected count of constants of §8.1, which changes the rows of $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ only.

The method of §12.6 (plain and distilled PySR, the library path and the eleven templates; pilot-weight $J$, BIC and the structure term with $w = 0.5$; the diagnostic with $\tau = 0.2$) on 1,560 runs at $n = 2000$ (`experiments/phase9.py`; every table, with Wilson intervals, in [experiments/phase9/summary.md](experiments/phase9/summary.md)). Three parts: the 24 cells of the breadth grid with at least 30 seeds each (the 630 saved runs of §12.3 and 270 new searches); D1 with $\pi \in \{0.2, 0.3, 0.5\}$ for the log and power laws (180 runs); and the four held-out laws and two held-out designs of §8.1 (480 runs), which were committed before any run on them. Each run is scored with the same fitted candidates under three candidate sets: without the templates, with them (the method), and with only the templates that cannot represent the run's law. The one-step IV front is not used, so rates differ slightly from §12.3.

**Main grid** (form recovery of the method; in parentheses, without the templates, where it differs; 30 runs per cell, 50 in the D1 and D3 cells of the log and power laws and in D5):

| Law | D1 | D2 | D3 | D4 | D5 (weak) |
|---|---|---|---|---|---|
| $1 + 2\log x$ | 98% | 97% | 90% | 97% | 68% |
| $2x^{0.7}$ | 98% | 100% | 62% (60%) | 97% | 32% (36%) |
| $x - 0.8\max(x - 1.5, 0)$ | 7% (0%) | 10% (0%) | 0% | 0% | 0% |
| $3x/(1 + x)$ | 53% (13%) | 73% (20%) | 27% (10%) | 0% | 0% |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 87% | 97% | – | 73% | 0% |

- Paired on the 650 strong-instrument runs, the templates raise recovery from 58% to 64% (39 runs gained, none lost; exact McNemar $p < 0.001$): 33 of the gains are the saturation law (38% against 11%) and 5 the kink law. For the log and power laws the gain is one run in 320.
- With the law's own template left out, the other templates neither gain nor lose a run in 560 runs. In the 250 weak-instrument runs the templates lose two runs.
- Two 12-seed figures of §12.3 move with 30 seeds: the two-regressor law is recovered in 87% of runs in D1 and 73% in D4.

**Instrument strength** (D1; 30 runs per cell, 50 at $\pi = 0.1$ and $\pi = 1$):

| $\pi$ | First-stage $F$ (median) | Recovery: log | Recovery: power | Median error: log / power | Reported "identified" | Right form when "identified" |
|---|---|---|---|---|---|---|
| 0.1 | 2.6 | 68% | 32% | 0.18 / 0.25 | 0 of 100 | – |
| 0.2 | 7.1 | 70% | 30% | 0.07 / 0.21 | 0 of 60 | – |
| 0.3 | 15 | 80% | 50% | 0.05 / 0.14 | 1 of 60 | 0 of 1 |
| 0.5 | 40 | 93% | 80% | 0.03 / 0.04 | 29 of 60 | 25 of 29 |
| 1 | 162 | 98% | 98% | 0.02 / 0.01 | 97 of 100 | 95 of 97 |

Recovery rises steadily with the strength of the instrument, with no threshold. The diagnostic is conservative: of the 147 runs with $\pi$ between 0.2 and 0.5 that it reports as weakly identified, 94 (64%) have the true form.

**Held-out laws and designs** (share of runs in which some candidate has the true form → recovery; median error of the selected formula in sd of $f_0$; 30 runs per cell):

| Law | D1 | D7 (held out) | D8 (held out) |
|---|---|---|---|
| $1 + 2\log x$ | 100% → 98%; 0.015 | 100% → 100%; 0.014 | 100% → 100%; 0.017 |
| $2x^{0.7}$ | 100% → 98%; 0.013 | 100% → 100%; 0.014 | 100% → 83%; 0.003 |
| $3 - 1.2/x$ (held out) | 100% → 97%; 0.006 | 100% → 100%; 0.005 | 100% → 100%; 0.018 |
| $1 + 2x^{0.4}$ (held out) | 100% → 27%; 0.11 | 97% → 7%; 0.19 | 90% → 80%; 0.02 |
| $2\log(1 + 1.5x)$ (held out) | 63% → 3%; 0.07 | 17% → 0%; 0.09 | 77% → 40%; 0.08 |
| $3(1 - e^{-0.8x})$ (held out) | 27% → 0%; 0.12 | 3% → 0%; 0.34 | 17% → 0%; 0.16 |

- **The settings were not fitted to the designs.** The log and power laws are recovered in 115 of 120 runs (96%) on the held-out designs, against 98 of 100 on D1.
- **The recovery rates do not describe laws in general.** Of the four held-out laws one is recovered in 89 of 90 runs, one in 34 of 90, one in 13 of 90 (12 of them in D8) and one in none (136 of 360 overall, 38%). For $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ some candidate has the form in 47 and 14 of their 90 runs, it is selected in 13 and in none, and the selected formula otherwise approximates the law (for example $\log((x + 1.07)^{2.42})$, $2.85 - 2.96e^{-x}$). For $1 + 2x^{0.4}$ the form is a candidate in 96% of runs and loses in D1 and D7 to a power law without the intercept, which has one constant fewer: weak separation, as for the kink law.
- One of the 30 recoveries of $3 - 1.2/x$ in D7 is $-1.2/x$ without the intercept: a draw of $x$ near zero dominates the variance of $f_0$ in that sample, and the recovery check, whose tolerance is relative to that variance, passes it.

**What the verdict says about the formula** ("close" is a wrong form within 0.1 sd of $f_0$):

| Runs | Verdict | Runs | Right form | Wrong, close | Wrong, far | Median error | 90th percentile |
|---|---|---|---|---|---|---|---|
| Main grid, D1–D4 (650) | identified | 451 | 76% | 15% | 9% | 0.02 | 0.09 |
| | weakly identified | 174 | 41% | 2% | 57% | 0.15 | 0.29 |
| | rejected | 25 | 16% | 32% | 52% | 0.10 | 0.30 |
| Main grid, D5 (250) | weakly identified | 212 | 24% | 0% | 76% | 0.50 | 0.63 |
| | rejected | 38 | 0% | 0% | 100% | 0.61 | 0.64 |
| Held out (480) | identified | 287 | 79% | 7% | 13% | 0.02 | 0.12 |
| | weakly identified | 173 | 10% | 29% | 61% | 0.13 | 0.35 |
| | rejected | 20 | 30% | 40% | 30% | 0.07 | 0.15 |
| All (1,560) | identified | 768 | 78% | 12% | 11% | 0.02 | 0.11 |
| | weakly identified | 706 | 33% | 8% | 59% | 0.17 | 0.58 |
| | rejected | 86 | 14% | 19% | 67% | 0.29 | 0.63 |

- **"Identified" is a statement about the function more than about the form.** The formula has the true form in 597 of 768 such runs (78%; 95% interval 75–81%), and 90% of them are within 0.11 sd of $f_0$. By law the share with the true form is 96–99% for the log law and $3 - 1.2/x$, 86–89% for the power and two-regressor laws, 49% for $1 + 2x^{0.4}$, 26% for the saturation law, 6% for the kink law (3 of 52) and 24% for $2\log(1 + 1.5x)$ (8 of 34). Of the 173 runs in which no candidate had the true form, 15 (9%) were reported as identified.
- No weak-instrument run is reported as identified (0 of 250), and the confidence set contains the true form in 1,370 of the 1,387 runs in which it is a candidate (98.8%).
- **The report by the outcome of the run.** Under strong instruments (main grid D1–D4 and held-out cells), when the true form is a candidate and another formula is selected (336 runs), the true form is in the confidence set in 331 and the run is flagged in 55%; of the 106 such main-grid runs that are not flagged, 98 have a selected formula within 0.2 sd of the law. When no candidate has the true form (123 held-out runs), 89% are flagged. Along the ladder of instrument strengths ($\pi$ = 0.2–0.5), 79% of the runs whose form is right are flagged. Under the discrete instrument, 82 of 150 runs are weakly identified at a first-stage $F$ of about 640.
- **False alarms are more frequent with the templates.** Among the strong-instrument runs whose selection is right, 18% are flagged (75 of 419), against 7% in §12.4. On the 256 runs common to both analyses the rate rises from 7% to 10%; the rest is composition: 39 of the 46 recoveries of the saturation law are reported as weakly identified, and 22 of the 29 recoveries of the power law under the discrete instrument. For the log, power and two-regressor laws in D1–D3 the rate is 10 of 288 (3%).

**Not done.** One sample size; three intermediate instrument strengths on one design and two laws; four held-out laws and two held-out designs. A real application with a strong instrument is in §12.9.

### 12.9 Two applications with clustered tests (Phase 10)

Both applications use the method of §12.8 (plain and distilled PySR, the library path and the templates; pilot-weight $J$, BIC and the structure term; the identification report); §12.11 gives the selections with the plain front and the templates alone. Their observations are not independent, so the moment variance is the cluster-robust one in the pilot weight, the two-step weight, the S statistic and the Wald standard errors (`symiv.criteria.clustered`). Full tables: [`experiments/phase10/enigh.md`](experiments/phase10/enigh.md), [`enigh_holdout.md`](experiments/phase10/enigh_holdout.md), [`summary.md`](experiments/phase10/summary.md).

**Engel curves on ENIGH 2022 (§8.3).** 32,007 nuclear households with a head aged 25–55 and wage income (14,439 without members under 18, 17,568 with), a sample fixed before any run; share of a category in quarterly monetary expenditure on log expenditure $x$ (hundreds of pesos), instrumented by log household wages; $K = 24$–$32$ spline instruments, first-stage $F$ 342–579; clustered by primary sampling unit (9,003). Survey weights are not used.

| Share | Selected, all households | Zeros | Verdict: all / no minors / with minors | Working–Leser rejected | Quadratic rejected |
|---|---|---|---|---|---|
| food at home | $-0.765 + 6.49/\max(4.95, x)$ | 0% | **identified** / weak / weak | yes / no / yes | yes / no / yes |
| food away | $-0.166 + 0.0376x$ | 55% | **identified** / **identified** / rejected | no / no / yes | no / no / yes |
| clothing | $x\max(0.0069, 0.350^x)$ | 20% | rejected / **identified** / rejected | yes / no / yes | yes / no / yes |
| energy | $0.167 - 0.033(\log x)^2 - 4.34e^{-x}$ | 4% | **identified** / weak / weak | yes / no / yes | yes / no / yes |
| public transport | $0.0024/\max(0.045, x - 6.25)$ | 51% | rejected / rejected / weak | yes / yes / yes | yes / yes / yes |
| vehicle fuel | $\min(0.134, 0.000062e^{1.24x}) - 0.013$ | 39% | rejected / rejected / rejected | yes / yes / yes | yes / yes / yes |
| communications | $-1.66 + 1.88\log x - 0.515(\log x)^2$ | 6% | rejected / weak / **identified** | yes / yes / yes | yes / no / yes |
| leisure | $\max(0.0082, 0.092\log x - 0.149)$ | 59% | rejected / rejected / rejected | yes / yes / yes | yes / no / yes |

- **Verdicts:** 6 identified, 6 weakly identified, 12 rejected, of 24 runs (on the FES extract of §12.5: 1, 17 and 3 of 21). The Working–Leser form is rejected in 19 runs and the quadratic in 17.
- **Food at home: a formula that is neither textbook form.** In the full sample the selection is $-0.765 + 6.49/\max(4.95, x)$: flat at 0.54 for the 7% of households below about 14,200 pesos a quarter, then falling with log expenditure at a decreasing rate (slope −0.25 at the 10th percentile, −0.19 at the median, −0.15 at the 90th). It passes its S test (30.1 against 46.2); Working–Leser (70.5) and the quadratic (54.2) are rejected; 4 of the 33 other candidates pass, none farther than 0.11 sd; the AR intervals of the three constants are bounded ([−0.85, −0.70], [6.1, 7.0], [4.6, 5.2]). It came from the distilled sieve curve. The subsamples give the same shape with other formulas, $\max(0.12,\ 1.52 - 0.198\max(4.93, x))$ with minors and $2.10 - \log\max(4.53, x)$ without, both weakly identified because the AR interval of the kink is unbounded below.
- **Food away from home:** the selection is the Working–Leser line, not rejected and reported as identified in the full sample and without minors.
- **Half of the runs are rejected.** For vehicle fuel (all three samples), communications in the full sample and food away with minors, no candidate satisfies the moment conditions; elsewhere the selection fails and a few longer formulas pass. Shares on which 39–59% of households spend nothing are a mixture of participation and amount, for which one function of log expenditure with an additive error need not exist; zeros are not the whole explanation (food away, 55% zeros, is fitted by a line; communications, 6%, by no candidate in the full sample).

**Hold-out check.** The sampling units are split at random in two halves (16,022 and 15,985 households). The method, search included, is run on the first; each formula, constants fixed, is tested on the second by the AR statistic of its moments ($K = 25$, critical value 37.7; the test ignores the estimation error of the constants and so rejects somewhat too often).

| Share | Selected on the first half | Verdict there | AR on the second half: selected | Working–Leser | Quadratic |
|---|---|---|---|---|---|
| food at home | $1.779^x\exp(-1.289^x)$ | identified | **31.8** | 51.0 | 46.4 |
| food away | $-0.314 + 0.209\log x$ | identified | 49.1 | 46.1 | 51.1 |
| clothing | $0.0068x$ | weak | 66.4 | 66.6 | 67.1 |
| energy | $\max(5.87, x)^{-1.69}$ | rejected | **33.6** | 57.0 | **31.9** |
| public transport | a five-constant formula | weak | 38.5 | 91.6 | 56.8 |
| vehicle fuel | $\max(0.0067,\ 0.585 - \max(2.97, x - 3.81)/x)$ | identified | 70.1 | 119.4 | 95.7 |
| communications | $-1.70 + 1.92\log x - 0.527(\log x)^2$ | identified | **33.5** | 204.5 | 41.9 |
| leisure | $0.00021/(e^{-0.69x} - 0.0018)$ | rejected | 38.6 | 45.6 | 39.7 |

Bold: not rejected at 5%.

- **Food at home holds out of sample as a function, not as a form.** The first half selects a different formula, which passes on the second half where both textbook forms are rejected. It differs from the full-sample formula by 0.09 sd of the curve between the 1st and 99th percentiles of expenditure, but has no flat segment, and its slope is −0.17, −0.19 and −0.17 at the 10th, 50th and 90th percentiles. The two samples agree on the function and on the rejection of the two textbook forms; the kink and the monotone flattening are features of one formula among those the data accept.
- **The check is mixed elsewhere.** The selected formula passes for 3 shares of 8, is rejected at the margin for 2 (public transport, leisure) and clearly for 3 (clothing, vehicle fuel, food away). Of the 4 formulas reported as identified on the first half, 2 pass on the second (food at home, communications) and 2 fail (food away, vehicle fuel): "identified" on 16,000 households is not a guarantee out of sample.

**The shape of demand for orange juice (§8.3).** Dominick's, 83 stores, 121 weeks, 11 products, 9,649 store-weeks each; log units sold = $f_0$(price) + store effect + controls + $u$; instruments: the constant and a spline basis of log wholesale cost, residualized on the store dummies and the controls ($K = 6$); two sets of controls (feature and deal; these and the other products' log prices); clustered by week.

- **The instrument varies by week.** 82–98% of the variance of the residualized log cost is common to all stores in a week (68–93% with the other prices as controls). The first-stage $F$ of the log-log specification is 646–7,138 clustered by store and 7–151 clustered by week.
- **Without clustering every form is rejected.** With the store-weeks treated as independent, the constant-elasticity and semi-log forms are rejected for 11 of 11 products and the selected form for 10 (median S 140–159 against 12.6); with the other prices as controls, for 9, 9 and 10 of 11.
- **With clustering nothing is identified.** All 22 runs are weakly identified. The constant-elasticity form is rejected for 1 product in one specification, the semi-log form for none; 9 to 42 other candidates pass each test; in 6 runs the selection is a constant, a demand that does not depend on the price, which the moments do not reject.
- The 2SLS elasticities of the log-log specification are −0.8 to −2.4 (feature and deal controls). The level of the elasticity is estimated; its variation with the price, in 121 weeks of cost variation, is not.

**Not done.** Survey weights; other instruments for expenditure; a model of the shares with zeros; a hold-out check with several splits. The comparison across numbers of instruments and household sizes for food at home, and the selections with the candidates of the method, are in §12.11. The orange-juice application delivers no formula; an application with a strong instrument for a price is still missing.

### 12.10 Checks after an independent read (Phase 11)

None of these analyses changes the method or its settings. Full tables: [`experiments/phase11/checks.md`](experiments/phase11/checks.md), [`arms.md`](experiments/phase11/arms.md), [`calibrated.md`](experiments/phase11/calibrated.md), [`rerun.md`](experiments/phase11/rerun.md), [`oj.md`](experiments/phase11/oj.md).

**Checks of the tests and of the selection in the applications (§12.9), on the saved searches.**

- **Critical value.** The S test compares an infimum over the $p$ constants of a form with the $\chi^2_K$ critical value, which is conservative when the constants are identified. With $\chi^2_{K-p}$ no decision changes in the 72 ENIGH tests (24 runs × the selected formula and the two textbook forms); 5 of the 66 orange-juice tests change, all to rejection (in the second run of that application, below, 1 of 66 is rejected with $\chi^2_K$ and 6 with $\chi^2_{K-p}$).
- **Hold-out statistic.** With the estimation error of the first-half constants in its variance ($\Omega_B + G_B V_A G_B'$), the selected formula passes on the second half for 5 of the 8 shares (food at home 31.0, energy 30.9, communications 32.9, public transport 32.6, leisure 30.6; critical value 37.7) and is rejected for clothing (64.1), vehicle fuel (56.4) and food away from home (42.5). Without the correction it passes for 3: public transport (38.5) and leisure (38.6) are then rejected at the margin. For food at home the Working–Leser form (50.4) and the quadratic (45.2) are rejected on the second half with or without it.
- **Penalty.** With the logarithm of the number of sampling units in the BIC term in place of $\ln n$, the selection is unchanged in 23 of the 24 ENIGH runs. The one that changes is food at home in the full sample: the criterion then prefers the same formula with a floor, `max(0.081, −0.80 + 6.72/max(5.02, x))`, whose floor has an Anderson–Rubin interval unbounded below, so its verdict is "weakly identified" and the full-sample count of §12.9 becomes five identified, seven weakly identified and twelve rejected. The function, the rejection of the two textbook forms and the confidence set are unchanged. For orange juice the fronts of §12.9 were not saved, and on the candidates that were kept the selection changes in at least 2 of the 22 runs with the logarithm of the number of weeks. The exact count comes from a second run of the 22 searches with every candidate saved (`experiments/phase11_oj.py`): the searches are stochastic, and the second run selects the same form as the first in 18 of 22 runs and reports weak identification in all 22, as the first did; with the logarithm of the number of weeks (4.80 in place of 9.17) the selection changes in 3 of the 22 runs, twice to the semi-log line and once to a hyperbola, each with one constant more, and no verdict changes.
- **Optimizer.** For food at home in the full sample the S statistics of the selected formula (30.121), the Working–Leser form (70.504) and the quadratic (54.193) are the same to three decimals with 1, 3, 16 and 64 starts; of the 12 candidates rejected with S up to 1.25 times the critical value, none enters the confidence set with 16 or 64 starts.

**Candidate sets under the final rule.** The 1,560 saved searches of §12.8, each candidate refitted once and scored with the run's pilot weight, the selection made among subsets of the candidates. The set of the method reproduces §12.8 in 1,560 of 1,560 runs.

| Runs | The method (four sources) | Templates only | Plain search + templates | All but the templates | Distilled search + templates |
|---|---|---|---|---|---|
| Main grid, D1–D4, all laws (650) | 419 (64%) | – | 479 (74%) | 380 (58%) | 420 (65%) |
| Main grid, D1–D4, one-regressor laws (560) | 342 (61%) | 417 (74%) | 396 (71%) | 303 (54%) | 353 (63%) |
| Main grid, D5, one-regressor laws (200) | 50 (25%) | 91 (46%) | 78 (39%) | 52 (26%) | 53 (26%) |
| Instrument strengths π = 0.2–0.5 (180) | 121 (67%) | 164 (91%) | 151 (84%) | 123 (68%) | 125 (69%) |
| Held-out cells, all (480) | 251 (52%) | 121 (25%) | 258 (54%) | 254 (53%) | 245 (51%) |
| Held-out laws only (360) | 136 (38%) | 1 (0%) | 141 (39%) | 139 (39%) | 129 (36%) |
| All runs (1,560; templates only: 1,420) | 841 (54%) | 793 (56%) | 966 (62%) | 809 (52%) | 843 (54%) |

1. *On the laws that are on the menu, the menu alone does better than the method*: 417 against 342 of 560 on the main grid with strong instruments (76 runs gained, 1 lost), 91 against 50 of 200 under the weak instrument, 164 against 121 of 180 across instrument strengths. The searched candidates cost recovery there.
2. *Off the menu the menu alone fails*: 1 of 360 runs on the held-out laws against 136 for the method, and its pick is rejected by the run's own S test in 90% of the runs of the law $3 - 1.2/x$ and 51% of those of $1 + 2x^{0.4}$, but only 7% and 4% for the other two held-out laws.
3. *The plain search with the templates does better than the four sources pooled*: 966 against 841 of 1,560 runs (143 gained, 18 lost; exact McNemar $p < 10^{-24}$). The instrument is then not used to generate candidates, only to refit, select and test them.
4. The method of §12.8 is not replaced by the better set: the comparison was made on the runs of the evaluation, so the rates of a method chosen by it would be optimistic, and it needs runs of its own. Those runs are the confirmatory evaluation of §12.11, where the difference between the two sets over all runs is not confirmed and the differences on and off the menu are.
5. *A menu with a specification test in place of the criterion does no better.* The route without a formula search: the 11 templates, each fitted and tested by the $J$ test on the sieve instruments (pilot-weight $J$ against $\chi^2_{K-p}$ at 5%), the simplest form not rejected kept. On the one-regressor runs:

| Runs | The method | Templates, criterion | Templates, test: simplest not rejected | Every template rejected |
|---|---|---|---|---|
| Main grid, D1–D4 (560) | 342 (61%) | 417 (74%) | 353 (63%) | 26 (5%) |
| Main grid, D5 (200) | 50 (25%) | 91 (46%) | 76 (38%) | 24 (12%) |
| Instrument strengths π = 0.2–0.5 (180) | 121 (67%) | 164 (91%) | 153 (85%) | 4 (2%) |
| Held-out laws (360) | 136 (38%) | 1 (0%) | 1 (0%) | 162 (45%) |
| All one-regressor runs (1,420) | 764 (54%) | 793 (56%) | 700 (49%) | 218 (15%) |

   Against the method over the 1,420 runs it gains 132 and loses 196 (exact McNemar $p < 0.001$). It keeps the simplest form that passes, so it loses the saturation law (30 of 120 against 73 with the criterion), and the test rejects the true form in 8% of the strong-instrument runs and 24% of the weak-instrument ones. On the held-out laws it reports that the menu has failed, by rejecting every form, in 45% of runs, and returns a wrong form that passed in the rest. Keeping the form with the highest p-value does worse (543 of 1,420), and the same test rule on the method's own candidates does worse than the criterion (718 against 764; 42 gained, 88 lost). The test is the one of the method's own framework; a kernel-based specification test was not run.

**A simulation calibrated to the ENIGH food-at-home sample.** Three laws are planted in turn, each with its constants fitted to the data: the Working–Leser line (WL), the quadratic (Q), and the formula selected in §12.9 with its kink (K). The residuals of the planted law are recentred so that its moment conditions hold exactly in the sample; a replication draws the 9,003 sampling units with replacement, keeps the regressor, the instrument and the recentred residual of each household, and sets the outcome to the planted law plus the residual. Rejection rates of the clustered S test at the 5% level, 500 replications per planted law ($\chi^2_K$ critical value; with $\chi^2_{K-p}$ in parentheses):

| Planted law | Rejects WL | Rejects Q | Rejects K |
|---|---|---|---|
| WL | 3.4% (7.6%) | 2.8% (7.2%) | 98.8% (99.4%) |
| Q | 90.0% (93.8%) | 2.8% (6.4%) | 20.6% (32.4%) |
| K | 91.0% (94.4%) | 49.0% (61.8%) | 3.2% (6.2%) |

- **Size and power.** A true form is rejected in 2.8–3.4% of replications. The line is rejected in 90–91% when another law is true; between the quadratic and the kink formula the power is 49% one way and 21% the other.
- **The application's statistics.** The pattern of §12.9 (both textbook forms rejected, the kink formula not) occurs in 229 of 500 replications when the kink formula is true, in 1 of 500 when the quadratic is and in none when the line is.
- **The whole method, 20 replications per planted law.** With the line planted, all 20 runs are reported as identified and 17 select the line. With the quadratic planted, all 20 are reported as identified and all 20 select the one-constant formula $c - \log x$ ($c \approx 2.11$), which is 0.03 sd from the quadratic; on the survey itself that formula is rejected. With the kink formula planted, 1 run selects the planted form and 4 more a formula with a kink; 13 select $c - \log x$, 0.24 sd from the truth, which the S test rejects in 7 of them; 12 of the 20 runs are reported as identified, and in 8 of those 12 the selected formula has no kink.
- **Reading.** The rejection of the two textbook forms in §12.9 is reliable at this sample. The verdict "identified" is not a statement about the form: in a population built from the survey with the kink formula as the truth it was attached to a formula without a kink in 8 runs of 20.

**The first two experiments run again with saved fronts.** The units of §12.1 and §12.2 (same seeds and data; the searches are not seeded, so the fronts are new) with every front saved and every candidate list selected under the rule those experiments were run with (two-step $J$, BIC; the old rule) and under the rule of §12.3–§12.9 (pilot-weight $J$, BIC and the structure term; the final rule). Full tables: [`rerun.md`](experiments/phase11/rerun.md).

| Candidates (form recovered, all cells and both laws) | Runs | Old rule | Final rule |
|---|---|---|---|
| Front of the search on the moment criterion (one-step) | 300 | 260 (87%) | 291 (97%) |
| Front of the plain search, scored by the moments | 300 | 292 (97%) | 293 (98%) |
| Distilled from sieve 2SLS | 300 | 275 (92%) | 288 (96%) |
| Distilled from kernel IV | 300 | 179 (60%) | 187 (62%) |
| Distilled from DeepIV | 120 | 110 (92%) | 109 (91%) |

- **Distillation against the search on the moments.** Under the old rule the distilled sieve candidates recover the form more often than the one-step search, as in §12.2: 26 runs recovered only by distillation and 11 only by the one-step search (exact McNemar $p = 0.02$). Under the final rule the difference is gone: 4 and 7 ($p = 0.55$).
- **What changed is the selection.** On the same one-step fronts the final rule gains 34 runs and loses 3. The one-step front contains the true form in 298 of 300 runs and the plain front in all 300.
- **The penalty matters less under the final rule.** On the D1 cells of §12.1 the one-step search recovers 68–94% with BIC, 56–72% with HQIC and 32–42% with AIC under the old rule, and 92–98%, 92–94% and 84–88% under the final rule.
- **The searches alone move the counts.** Under the old rule the first run (§12.1, §12.2) recovered the form with the one-step search in 249 of 300 units and the second in 260, with 39 seeds differing; with the distilled sieve candidates 274 and 275, with 19 differing.
- **Reading.** Under the final rule the cheap generators recover the law as often as the search on the moment criterion, not more often, at a fraction of its cost: a median of 21 s per plain search and 24 s per distilled search against 183 s per one-step search in the second run, on a machine shared with other jobs. The statement of §12.2 that distillation does better holds under the rule of that section only.

**Not done.** A baseline of nonparametric IV followed by a specification test; a finite-sample bound for the pilot-weight statistic; survey stratification in the calibrated simulation, which also has only 20 full runs per law.

### 12.11 A confirmatory evaluation, and the candidate set of the method (Phase 12)

Every setting of the method was chosen on the designs and laws of §12.1–§12.10, and the comparison of candidate sets in §12.10 was made on the runs the method had been evaluated on. This section is the test: an evaluation whose script, with the runs, the laws, the candidate sets, the outcomes and the comparisons, was committed before its first search (`experiments/phase12.py`); the script of its tables (`phase12_report.py`), the rule that names the method ([`experiments/phase12/DECISION.md`](experiments/phase12/DECISION.md)) and the script of the inference experiment (`phase12_inference.py`) were committed while the searches ran, before any result had been read. Full tables: [`summary.md`](experiments/phase12/summary.md), [`inference.md`](experiments/phase12/inference.md), [`oracle.md`](experiments/phase12/oracle.md), [`enigh_bases.md`](experiments/phase12/enigh_bases.md), [`apps.md`](experiments/phase12/apps.md), [`ak_method.md`](experiments/phase12/ak_method.md). The files of this section print the verdicts of the report as "concordant", "discordant" and "rejected", the names the paper uses for "identified", "weakly identified" and "rejected" (§6.4).

**What was fixed.**

- *The selection rule* is unchanged: refit by GMM with the pilot robust weight, $J$ + BIC + the structure term with $w = 0.5$, ties broken by constants and then nodes (§6.3).
- *Six candidate sets*, compared on every run: (c) the plain front with the templates, declared the primary method; (a) the four sources pooled, the method of §12.8; (b) the templates alone, a menu of eleven forms scored by the criterion, with no search; (f) the library path with the templates, also without a search; (e) the distilled front with the templates; (p) the plain front alone. A seventh procedure replaces the criterion by a specification test: among the templates, the simplest that the $J$ test does not reject at 5%.
- *The runs:* 748 at $n = 2000$, on seeds from 100 (no earlier experiment used a seed above 49). **Laws on the menu:** the five laws of the main grid (§8.1) in D1, D2, D3 and the weak-instrument design D5, 20 seeds per cell (the two-regressor law, which has no template, not in D3): 380 runs. **Held-out laws:** the four held-out laws of §8.1 in D1, 20 seeds: 80 runs. **Random laws:** twelve laws drawn at random from the grammar of the search (§8.1), in D1 and in the new design D9, 12 seeds: 288 runs.
- *The outcomes.* Primary: recovery of the form (§8.1, with the constants of the law counted on its tree). Secondary, which do not depend on counting constants: the exact form with any number of constants; the error of the selected function, RMS$(\hat f - f_0)$ in sd of $f_0$, in the sample and on a grid from the 99th percentile of $X$ to three times it, next to the error of the sieve-2SLS curve of the same run; what the report says against what is true.
- *The expectations:* that (c) recovers at least as often as (a); that on the laws of the menu (b) recovers at least as often as (c); that off the menu (c) recovers more often than (b) and (f). Comparisons are paired over runs, with exact two-sided tests on the discordant pairs.
- *The rule that names the method:* it is (c) unless (a) recovers the form in more of the one-regressor runs and the paired test has $p < 0.05$, in which case it remains (a); the same, separately, for the two-regressor law, where (c) is the plain front and (a) the plain front with the distilled front. If the method changes, the applications are selected again with its candidates and both selections are reported.

**Recovery of the form** (748 runs analysed, no errors; 95% Wilson intervals in `summary.md`):

| Runs | $N$ | (c) plain + templates | (a) four sources | (b) templates only | (f) library + templates | (e) distilled + templates | (p) plain only |
|---|---|---|---|---|---|---|---|
| Laws on the menu | 320 | 198 (62%) | 152 (48%) | 217 (68%) | 204 (64%) | 161 (50%) | 130 (41%) |
| Laws off the menu | 368 | 55 (15%) | 90 (24%) | 0 (0%) | 11 (3%) | 83 (23%) | 58 (16%) |
| – held-out laws | 80 | 39 (49%) | 30 (38%) | 0 (0%) | 11 (14%) | 26 (32%) | 42 (52%) |
| – random laws | 288 | 16 (6%) | 60 (21%) | 0 (0%) | 0 (0%) | 57 (20%) | 16 (6%) |
| All one-regressor runs | 688 | 253 (37%) | 242 (35%) | 217 (32%) | 215 (31%) | 244 (35%) | 188 (27%) |
| Two regressors | 60 | 39 (65%) | 38 (63%) | – | – | 33 (55%) | 39 (65%) |

1. **The decision.** Over the 688 one-regressor runs, (c) recovers the form in 253 and (a) in 242; 59 runs are recovered by (c) only and 48 by (a) only (exact $p = 0.33$). By the rule the method is (c), the plain front with the templates. With two regressors the plain front recovers 39 runs of 60 and the plain front with the distilled front 38 (one run gained, none lost), so the method is the plain front. The four sources pooled are reported as an extension.
2. **The equality of the totals is the sum of two opposite differences.** On the laws of the menu (c) recovers 62% of runs and (a) 48% (47 runs recovered only by (c), 1 only by (a); $p < 0.001$). Off the menu (a) recovers 24% and (c) 15% (47 only by (a), 12 only by (c); $p < 0.001$), and on the random laws 21% against 6% (47 against 3). The first expectation held on the menu and on the held-out laws (9 against 0) and failed on the random laws.
3. **The other two expectations held.** On the laws of the menu the templates alone recover more often than the method, 68% against 62% (19 runs recovered only by the menu, none only by the method). Off the menu the templates recover nothing and the library path 11 runs of 368, all of them the one held-out law that is linear in a library term; the method recovers 55.
4. **A menu with a specification test does no better than the menu with the criterion:** 193 of 320 on the menu (60%, against 68%) and none off it, where it rejects every form in 216 of 368 runs (59%) and returns a wrong one in the rest.
5. **What the distilled front adds and what it costs.** Three random laws account for most of the gain off the menu, $\log(3.5x + 0.6)$, $\log(3.2/(x + 0.7))$ and $0.164(x + \log x)$ (19, 16 and 17 runs of 24 with the pool; 0, 2 and 12 with the method), and in D9 the pool recovers a random law in 31 runs of 144 and the method in 2. Its cost is on the simple laws: for the kink law under strong instruments the method recovers 22 runs of 60 and the pool 5, for the power law 58 and 50. The pool holds a median of 35 candidates per run and the method 19: more candidates bring more wrong formulas that the moments barely separate from the law (the complexity channel of §7).
6. **Two conclusions, kept apart.** The pre-specified one: the method evaluated in the rest of this section and applied to the data is the plain search with the templates. The one that is not pre-specified, a finding to be tested: a researcher who has reason to think the law is not among the textbook forms should add the distilled front, at the price measured here on the laws that are.

**By law** (the method; the pool in parentheses; strong instruments are D1–D3 pooled, 60 runs per law and 40 for the two-regressor law; weak is D5, 20 runs; held-out laws in D1, 20 runs; random laws in D1 and D9 pooled, 24 runs each):

| Law | Strong instruments | Weak instrument |
|---|---|---|
| $1 + 2\log x$ | 59 (57) | 20 (15) |
| $2x^{0.7}$ | 58 (50) | 7 (4) |
| $x - 0.8\max(x - 1.5, 0)$ | 22 (5) | 0 (0) |
| $3x/(1 + x)$ | 32 (21) | 0 (0) |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 39 (38) | 0 (0) |

| Held-out law (D1) | Recovered, of 20 | | Random law | Recovered, of 24 | | Random law | Recovered, of 24 |
|---|---|---|---|---|---|---|---|
| $3 - 1.2/x$ | 20 (19) | | $(\log x - 2.7)/(e^x + 0.833)$ | 0 (0) | | $(e^x - 0.385x)/x^{0.8x}$ | 0 (0) |
| $1 + 2x^{0.4}$ | 18 (11) | | $0.164(x + \log x)$ | 12 (17) | | $\log x - 1.4 + 2.46e^{-x}$ | 1 (3) |
| $2\log(1 + 1.5x)$ | 1 (0) | | $\exp(-0.357x(x - 2.4))$ | 0 (1) | | $\exp((x + 1.6)^{1.8 - x})$ | 0 (0) |
| $3(1 - e^{-0.8x})$ | 0 (0) | | $\log(3.2/(x + 0.7))$ | 2 (16) | | $0.5/(0.4 - x^x)$ | 0 (0) |
| | | | $\log(3.5x + 0.6)$ | 0 (19) | | $\log x/(0.571x + 0.857)$ | 0 (2) |
| | | | $0.8^{e^x} + 0.8x - \log x$ | 0 (0) | | $0.7x - \exp(0.5^x)$ | 1 (2) |

- With strong instruments the method recovers the log, power and two-regressor laws in 97–98% of runs (59 and 58 of 60, 39 of 40), the saturation law in 53% and the kink law in 37%.
- Under the weak instrument it recovers the log law in all 20 runs and the power law in 7, with functions that are 0.18 and 0.24 sd from the law: a recovered form is not an estimated function there.
- Of the held-out laws two are recovered almost always and two almost never; of the twelve random laws the method recovers one in half of its runs and the other eleven in 4 runs of 264, and five are recovered by no candidate set in any run. A law drawn at random from the grammar is, as a rule, not recovered.

**The function, against a nonparametric estimate** (error of the selected function in sd of $f_0$; the sieve column is the sieve-2SLS curve of the same run, with the same instruments):

| Runs | $N$ | Median: (c) | (a) | (b) | Sieve | 90th percentile: (c) | (a) | Sieve | (c) below the sieve |
|---|---|---|---|---|---|---|---|---|---|
| *In the sample* | | | | | | | | | |
| Laws on the menu, strong instruments | 240 | 0.03 | 0.04 | 0.02 | 0.10 | 0.18 | 0.19 | 0.28 | 85% |
| Laws on the menu, weak instrument | 80 | 0.50 | 0.51 | 0.47 | 0.43 | 0.62 | 0.62 | 1.02 | 72% |
| Held-out laws | 80 | 0.07 | 0.07 | 0.13 | 0.11 | 0.13 | 0.13 | 0.19 | 79% |
| Random laws, D1 | 144 | 0.12 | 0.10 | 0.32 | 0.18 | 0.48 | 0.34 | 0.46 | 67% |
| Random laws, D9 | 144 | 0.14 | 0.10 | 0.33 | 0.15 | 0.44 | 0.34 | 0.45 | 57% |
| All one-regressor runs | 688 | 0.09 | 0.08 | 0.14 | 0.15 | 0.49 | 0.38 | 0.45 | 73% |
| *Beyond the sample* | | | | | | | | | |
| Laws on the menu, strong instruments | 240 | 0.07 | 0.11 | 0.07 | 0.46 | 0.90 | 1.00 | 1.42 | 80% |
| Laws on the menu, weak instrument | 80 | 1.79 | 1.79 | 1.86 | 1.53 | 2.59 | 2.59 | 4.79 | 54% |
| Held-out laws | 80 | 0.26 | 0.22 | 0.49 | 0.24 | 0.50 | 0.52 | 0.61 | 68% |
| Random laws, D1 | 144 | 0.11 | 0.06 | 0.29 | 0.44 | 0.75 | 0.51 | 1.50 | 81% |
| Random laws, D9 | 144 | 0.16 | 0.05 | 0.32 | 0.51 | 0.80 | 0.67 | 1.37 | 78% |
| All one-regressor runs | 688 | 0.15 | 0.12 | 0.30 | 0.48 | 1.46 | 1.50 | 1.74 | 75% |

- The formula is closer to the law than the sieve curve in 505 of the 688 one-regressor runs (73%), and in 179 of the 288 random-law runs (62%), of which the method recovers almost none. Beyond the sample the median error is 0.15 against 0.48.
- The upper tail is not better than the sieve's: on the random laws the 90th percentile of the method's error is 0.44–0.48 and the sieve's 0.45–0.46. A wrong formula can be as wrong as a nonparametric estimate.
- The pool has smaller errors than the method on the random laws (a median of 0.10; 0.05–0.06 beyond the sample), the gain of point 5 in another unit. A menu without a search is a poor estimate of a function that is not on it: 0.32–0.33 on the random laws, about twice the sieve's error.

**What the report says and what is true** (the report of the method; counts of runs; "within 0.2 sd" was added after the results were seen, because 0.2 is the threshold $\tau$ of the report; the other columns were specified in advance):

| Runs | Verdict | $N$ | Form recovered | Within 0.1 sd | Within 0.2 sd | Median error | True form among the candidates |
|---|---|---|---|---|---|---|---|
| Laws on the menu (320) | concordant | 184 | 146 (79%) | 157 (85%) | 179 (97%) | 0.02 | 184 |
| | discordant | 115 | 50 (43%) | 26 (23%) | 59 (51%) | 0.20 | 115 |
| | rejected | 21 | 2 (10%) | 7 (33%) | 11 (52%) | 0.19 | 21 |
| Held-out laws (80) | concordant | 50 | 37 (74%) | 50 (100%) | 50 (100%) | 0.03 | 42 |
| | discordant | 28 | 2 (7%) | 10 (36%) | 26 (93%) | 0.12 | 13 |
| | rejected | 2 | 0 | 1 | 2 | 0.09 | 0 |
| Random laws (288) | concordant | 137 | 14 (10%) | 85 (62%) | 123 (90%) | 0.08 | 14 |
| | discordant | 105 | 2 (2%) | 23 (22%) | 57 (54%) | 0.18 | 2 |
| | rejected | 46 | 0 | 11 (24%) | 16 (35%) | 0.33 | 0 |
| All, one regressor (688) | concordant | 371 | 197 (53%) | 292 (79%) | 352 (95%) | 0.04 | 240 |
| | discordant | 248 | 54 (22%) | 59 (24%) | 142 (57%) | 0.18 | 130 |
| | rejected | 69 | 2 (3%) | 19 (28%) | 29 (42%) | 0.32 | 21 |
| Two regressors (60) | concordant | 41 | 39 (95%) | 39 (95%) | 40 (98%) | 0.03 | 39 |
| | discordant | 13 | 0 | 0 | 0 | 0.59 | 0 |
| | rejected | 6 | 0 | 0 | 0 | 0.60 | 0 |

- **"Concordant" is a statement about the function, and as such it is reliable.** Of the 371 one-regressor runs reported as concordant, the selected function is within 0.2 sd of the law in 352 (95%) and within 0.1 in 292 (79%). In the 240 of them in which a candidate has the true form, the case that Proposition 5 covers, it is farther than 0.2 in 5 (2%). In the 131 in which no candidate has the true form, which no result covers, 79 are within 0.1 sd.
- **"Concordant" is not a statement about the form.** The selected formula has the form of the law in 79% of the concordant runs on the laws of the menu, 74% on the held-out laws and 10% on the random laws: 197 of 371 overall. On a law the search does not reach, the candidates that survive the test are approximations that agree with each other.
- **The report separates good estimates from bad ones.** The median error is 0.04 for concordant runs, 0.18 for discordant ones and 0.32 for rejected ones. Under the weak instrument none of the 80 one-regressor runs is reported as concordant (72 discordant, 8 rejected). The verdict is conservative on forms: 54 of the 248 discordant runs have the true form. In D3 the report is concordant in 77 runs of 80.
- When a candidate of the method has the form (391 runs), the confidence set contains a formula with the true form in 388 (99%).
- With two regressors the verdict and the form go together: 39 of the 41 concordant runs have the true form and none of the 19 others.

**Inference without assuming the selected form** (`phase12_inference.py`; share of nominal 95% intervals that contain the value of the law, in percent). Theorem 1 (iii) justifies intervals on a sample not used for selection when the selected form is true, and §12.4 tests it under that condition. Here the formula the method selected in each one-regressor run, right or wrong, is estimated by two-step GMM on an independent sample of the same design and size (seed + 100,000), with delta-method intervals for the function at the quartiles of $X$ and for the elasticity at the median; 686 runs, two of the 688 having failed numerically.

| Runs | $N$ | Independent sample: $f(q_{25})$ | $f(q_{50})$ | $f(q_{75})$ | Elasticity | Selection sample: $f(q_{25})$ | $f(q_{50})$ | $f(q_{75})$ | Elasticity | $J$ rejects |
|---|---|---|---|---|---|---|---|---|---|---|
| All runs | 686 | 46 | 58 | 47 | 44 | 51 | 60 | 49 | 46 | 22 |
| Laws on the menu, strong instruments | 239 | 62 | 74 | 76 | 63 | 75 | 81 | 78 | 70 | 13 |
| Laws on the menu, weak instrument | 80 | 16 | 48 | 16 | 16 | 10 | 42 | 11 | 8 | 18 |
| Laws off the menu | 367 | 42 | 49 | 35 | 38 | 44 | 50 | 38 | 39 | 28 |
| Form recovered | 253 | 76 | 83 | 87 | 79 | 85 | 87 | 87 | 84 | 7 |
| Form recovered, strong instruments | 226 | 81 | 85 | 92 | 84 | 93 | 89 | 94 | 92 | 5 |
| Form not recovered | 433 | 28 | 43 | 24 | 24 | 31 | 45 | 27 | 24 | 31 |
| – of which within 0.1 sd of the law | 142 | 48 | 44 | 35 | 46 | 54 | 43 | 42 | 50 | 24 |
| Reported concordant | 371 | 63 | 64 | 67 | 63 | 70 | 66 | 69 | 64 | 14 |
| Reported discordant | 248 | 30 | 55 | 28 | 25 | 32 | 60 | 29 | 28 | 21 |
| Reported rejected | 67 | 12 | 33 | 7 | 10 | 12 | 30 | 12 | 15 | 66 |

- **The intervals contain the law far less often than 95%:** 46–58% for the function and 44% for the elasticity over all runs. When the form is recovered under strong instruments they cover in 81–92% of runs; when it is not, in 24–43%, including the runs whose formula is within 0.1 sd of the law (35–48%). The interval of a wrong formula is an interval for its own pseudo-true value, and its width is smaller than the distance from that value to the law.
- **Sample splitting removes the effect of the selection and does nothing about the approximation error**, which is the larger: the two halves of the table differ by a few points and both are far from 95%.
- **Even for a recovered form the intervals are short of nominal.** For the law's own form, on 150 fresh samples per cell (log and power laws in D1–D3; `phase12_oracle.py`, written after the results were read), the same intervals cover in 89–96% of cases for the function and 86–95% for the elasticity. The difference is not traced.
- **Reading.** The standard errors are valid for the constants of the selected formula if that formula is the law, which the data cannot establish; they should not be reported as confidence intervals for the structural function. For the function the statement the method can make is the report's: agreement of the surviving candidates to within $\tau$.

**Food at home on ENIGH across instrument sets and household sizes** (`phase12_enigh.py`; the candidates are those of the full-sample run of §12.9 with the pool, nothing is searched again; distance is the RMS difference from the function of the application over the households of the row, in sd of that function; S statistics of the fixed forms with their constants refitted in the row; bold: rejected):

| Variant | Households | $K$ | Selected formula | Verdict | Distance | Critical value | Form of the application | Working–Leser | Quadratic |
|---|---|---|---|---|---|---|---|---|---|
| The application | 32,007 | 32 | $-0.765 + 6.49/\max(4.95, x)$ | concordant | 0 | 46.2 | 30.1 | **70.5** | **54.2** |
| Fewer instruments | 32,007 | 8 | $\max(0.123,\ 0.673 + \log x - 0.357x)$ | concordant | 0.16 | 15.5 | 11.1 | **50.5** | **36.0** |
| | 32,007 | 16 | $\max(0.083,\ -0.805 + 6.72/\max(5.02, x))$ | discordant | 0.05 | 26.3 | 13.8 | **55.0** | **38.4** |
| | 32,007 | 24 | $-0.769 + 6.51/\max(4.96, x)$ | concordant | 0.01 | 36.4 | 19.5 | **59.7** | **43.9** |
| More instruments | 32,007 | 48 | $\max(0.082,\ -0.804 + 6.72/\max(5.02, x))$ | discordant | 0.05 | 65.2 | 42.2 | **83.5** | **66.9** |
| Three members or fewer | 13,462 | 24 | $-0.758 + 6.27/\max(4.67, x)$ | concordant | 0.27 | 36.4 | 21.3 | **52.8** | 32.4 |
| Four members | 10,708 | 22 | $\max(0.105,\ 0.684 + \log x - 0.357x)$ | concordant | 0.19 | 33.9 | 19.2 | **42.3** | 31.4 |
| Five members or more | 7,837 | 20 | $\max(0.133,\ 0.608 + \log x - 0.340x)$ | discordant | 0.33 | 31.4 | 10.2 | 16.7 | 16.4 |

- In every row with all households the Working–Leser line and the quadratic are rejected, the form of the application is not, and the selected function is within 0.16 sd of the application's. The formula is not the same: the application's with 24 instruments, the application's with a floor with 16 and 48 (the variant the choice of penalty produced in §12.10; verdict discordant), and another form with 8.
- By household size the functions differ more (0.19–0.33 sd), so the pooled formula averages curves that depend on the composition of the household. The form of the application passes in every group; the line is not rejected among the households of five or more, and the quadratic in none of the three groups.
- This is the comparison across instrument bases listed as not done in §12.9. What the data support is a set of formulas that describe one function, not one formula.

**The applications selected again with the candidates of the method** (`phase12_apps.py`; point 4 of the rule). Every run reads the fronts its original script saved and is scored as that script does (same data, instruments, $K$, clustering, weight, seeds and tests), with the candidates restricted to the plain front and the templates; nothing is searched. "The pool" is the saved run with the four sources, "the method" the same run with the two. The tests of the fixed forms do not involve the candidates: recomputed, their rejections agree with the saved ones in every run of the four applications of the table.

| Application | Runs | Same selected formula | Verdicts, concordant / discordant / rejected: pool → method |
|---|---|---|---|
| Engel curves, FES (§12.5) | 21 | 14 | 1 / 17 / 3 → 1 / 15 / 5 |
| Engel curves, ENIGH (§12.9) | 24 | 11 | 6 / 6 / 12 → 8 / 3 / 13 |
| Orange juice (the second run, §12.10) | 22 | 17 | 0 / 22 / 0 → 0 / 21 / 1 |
| Simulation calibrated to ENIGH, the whole method (§12.10) | 60 | 48 | 52 / 0 / 8 → 49 / 0 / 11 |

- **Where the selection changes, the pool's selection had come from the distilled front or the library path.** In every application, each run whose pool selection had been proposed by the plain front or a template keeps it (14 of 14, 11 of 11, 14 of 14 and 48 of 48 runs).
- **FES.** The one concordant run is the same, fuel for couples without children, with another formula: the hyperbola template $0.115/(x - 3.37)$ in place of $(\log x)^{-5.5}$. The known answers of §12.5 rest on the tests of the two fixed forms and do not change (Working–Leser rejected in 3 runs, the quadratic in none).
- **ENIGH, food at home in the full sample.** The method selects $\max(0.115,\ 0.663 + \log x - 0.355x)$ from the plain front: concordant; S = 38.9 against 46.2; none of its 17 other candidates passes; Anderson–Rubin intervals of the constants [0.09, 0.14], [0.62, 0.72] and [−0.364, −0.347]. The pool's selection is the formula of §12.9, $-0.765 + 6.49/\max(4.95, x)$, from the distilled front. The two are 0.16 sd apart over the sample, and describe the departure from the Working–Leser line in opposite ways: one has a flat segment at low expenditure and is convex above it, the other is concave with a floor at high expenditure. What the two analyses share is the function between the tails and the rejection of the two textbook forms (70.5 and 54.2 under both); the curvature and the place of the kink are not determined by these data. Working–Leser is rejected in 19 of the 24 runs and the quadratic in 17, whatever the candidates. The figure of §12.10 (`paper/figures/enigh_food.pdf`) draws both selections.

  | Share | Selected by the method, all households | Source | Verdict: all / no minors / with minors | Distance from the pool's selection |
  |---|---|---|---|---|
  | food at home | $\max(0.115,\ 0.663 + \log x - 0.355x)$ | plain | concordant / concordant / concordant | 0.16 / 0.20 / 0.13 |
  | food away | $-0.166 + 0.0376x$ | plain, template | concordant / concordant / rejected | 0 / 0 / 0 |
  | clothing | $0.0069x$ | plain | rejected / concordant / rejected | 0.92 / 0 / 0 |
  | energy | $0.133 - 0.0138\max(5.97, x)$ | plain | rejected / discordant / discordant | 0.85 / 0.11 / 0.81 |
  | public transport | $0.0024/\max(0.045, x - 6.25)$ | plain | rejected / rejected / concordant | 0 / 0.58 / 0.39 |
  | vehicle fuel | $5.9\times10^{-9}/(4.6\times10^{-8} + e^{-2.97x})$ | template | rejected / rejected / rejected | 0.14 / 0 / 0.25 |
  | communications | $-1.66 + 1.88\log x - 0.515(\log x)^2$ | template | rejected / discordant / concordant | 0 / 0 / 0.19 |
  | leisure | $1.4\times10^{-5}/(3.0\times10^{-4} + e^{-1.25x})$ | template | rejected / rejected / rejected | 0.19 / 0 / 0 |

- **ENIGH, the hold-out check.** The fronts of the first-half searches were not saved. In 6 of the 8 shares the first-half selection had been proposed by the plain front or a template, so it is the method's selection too and its test on the second half is that of §12.10; for public transport and vehicle fuel it had come from the distilled front alone and the method's selection is not known.
- **Orange juice.** 21 runs discordant and one rejected: a line in the price replaces a constant that only the distilled front had proposed, and fails its S test.
- **The calibrated simulation.** With the line planted, 19 of 20 runs select the line (17 with the pool); with the quadratic planted, all 20 select the one-constant $c - \log x$ under both; with the kink formula planted, no run selects the planted form (1 with the pool) and one selects a formula with a kink (5 with the pool), 10 runs are concordant and 10 rejected.
- **Angrist–Krueger** (`phase12_ak.py`). The run of §12.5 saved its selection and not its fronts, and had no templates, so it was made again with the candidates of the method: one new plain search, whose front has six members, and the eleven templates. The selections and the verdicts are those of §12.5. With the 30 contrasts the selection is $\log(0.075(s + 1))$, discordant, with 7 of the 14 other candidates not rejected, the farthest 1.15 sd away; with the 3 contrasts it is the constant, which fails its S test at the margin (9.6 against 9.5), with 8 of the 14 others not rejected, the farthest 4.5 sd away.

**Search time and candidates.** Median seconds per run: 10.7 for the plain search and 11.2 for the distilled one; 39.7 for scoring the candidates and 8.9 for the report.

**Not done.** One sample size; two levels of instrument strength (the ladder of §12.8 is the evidence in between, for the pool); one regressor in all but one law; twelve random laws from one grammar and one generator seed. The reading that the distilled front should be added off the menu was not pre-specified. The checks of the applications in §12.10 (critical value, optimizer, penalty, the calibrated tests) were made with the pool's selections and were not repeated for the method's. The evaluation of §12.13 is designed for the first limits of this list: laws outside the formula class, an intermediate instrument, a heteroskedastic error, a second sample size and thirty random laws with two and three constants.

### 12.12 Further analyses of the confirmatory runs (Phase 13)

Thirteen analyses of the 688 one-regressor runs of §12.11, made after its results had been read and not in its specification. They are descriptive and are not tests. Where data are needed, those of each run are drawn again from its seed; the method, its rule and its candidates are those of §12.11. Only the repetition of the search runs new searches. The last four were added in answer to a second round of referee reports. Files, in `experiments/phase13/`: [`decomp.md`](experiments/phase13/decomp.md), [`band.md`](experiments/phase13/band.md), [`untrimmed.md`](experiments/phase13/untrimmed.md), [`selfcheck.md`](experiments/phase13/selfcheck.md), [`poolreport.md`](experiments/phase13/poolreport.md), [`plainsr.md`](experiments/phase13/plainsr.md), [`formulaband.md`](experiments/phase13/formulaband.md), [`weight.md`](experiments/phase13/weight.md), `reruns.md`, [`fullset.md`](experiments/phase13/fullset.md), [`conditions.md`](experiments/phase13/conditions.md), [`guards.md`](experiments/phase13/guards.md) and [`union.md`](experiments/phase13/union.md), each written by its script (by its `--report` where the script has one).

**The three outcomes kept apart** (`phase13_decomp.py`; counts over `phase12/arms.jsonl` for the method; "within 0.2 sd" is an error of the selected function of at most 0.2 sd of the law):

| Runs | $N$ | A candidate has the true form | and it is selected | Function within 0.2 sd | Reported concordant | of which within 0.2 sd |
|---|---|---|---|---|---|---|
| Textbook laws, strong instruments | 240 | 240 (100%) | 171 (71%) | 230 (96%) | 184 | 179 (97%) |
| Textbook laws, weak instrument | 80 | 80 (100%) | 27 (34%) | 19 (24%) | 0 | – |
| Held-out laws | 80 | 55 (69%) | 39 (71%) | 78 (98%) | 50 | 50 (100%) |
| Random laws | 288 | 16 (6%) | 16 (100%) | 196 (68%) | 137 | 123 (90%) |
| All | 688 | 391 (57%) | 253 (65%) | 523 (76%) | 371 | 352 (95%) |

- Recovery of the form needs a candidate with the true form and its selection. On the textbook laws under strong instruments the form is always a candidate, since each has a template, and it is selected in 71% of runs: the losses are statistical. On the random laws the form is a candidate in 16 runs of 288 and is selected in all 16: the losses are search failures.
- In both cases the function is usually close: 96% and 68% of runs within 0.2 sd. Of the 317 runs not reported as concordant, 171 (54%) are within 0.2 sd.

**A nonparametric band as the alternative** (`phase13_band.py`). For every run the sieve-2SLS curve of §12.11 is computed again (cubic B-splines in $\log x$, the instruments of the run's criterion) and a 95% uniform (sup-t) band is built for it on a grid of 100 points between the 5th and 95th percentiles of $X$, in the manner of [Chen & Christensen (2018)](https://doi.org/10.3982/QE722): heteroskedasticity-robust variance of the sieve coefficients and a critical value from 2,000 Gaussian draws of them. The sieve dimension $J$ is treated as fixed: there is no correction for its choice, so the band is centred on the sieve's pseudo-truth. Three choices of $J$: the cross-validated one of §12.11; two terms more, at most ten; ten in every run. The last two were added after the first had been read, and multiply the variance by $n/(n - J)$. Half-widths and errors in sd of the law; "formula inside" is the share of runs in which the method's selected formula lies inside the band at every grid point:

| Sieve dimension | Median $J$ | Band contains the law | Median half-width | Median error of the sieve | Formula inside |
|---|---|---|---|---|---|
| Cross-validated | 5 | 60% | 0.22 | 0.12 | 65% |
| Cross-validated plus two | 7 | 89% | 0.56 | 0.18 | 88% |
| Ten terms | 10 | 97% | 2.45 | 0.53 | 97% |

- At the dimension that minimizes the error of the sieve the band is narrow and contains the law over the whole grid in 60% of runs (413 of 688), the same share under strong and weak instruments and 50% for the random laws. With ten terms it has about its nominal coverage and a median half-width of 2.45 sd, which excludes almost nothing.
- The report's positive verdict locates the function to within 0.2 sd in 95% of the runs in which it is given (§12.11), and it is given in 54% of runs; its guarantee is relative to the candidates and requires a true form among them.
- The data-driven dimension and the bias-corrected critical values of the later literature on sieve bands are not implemented.

**The verdict with the untrimmed distance** (`phase13_untrimmed.py`). The identification report measures how far each formula of the confidence set is from the selected one twice: with the 5% largest squared differences dropped, which is the distance the verdict uses, and over the whole sample. §12.11 saved the verdict only. Here the report of the method is computed again for every run, by the call that §12.11 made and with the candidates read from `phase12/arms.jsonl` in their stored order, and the verdict is formed a second time with the distance over the whole sample ($\tau = 0.2$, everything else unchanged). `--check N` compares the recomputed report of N runs with the saved one. The recomputed report equals the saved one in 688 of 688 runs (verdict, size of the confidence set, S statistic and largest distance).

| Distance | Concordant | Discordant | Rejected | Concordant: form recovered | Concordant: within 0.1 sd | Concordant: within 0.2 sd |
|---|---|---|---|---|---|---|
| Trimmed (§12.11) | 371 | 248 | 69 | 197 (53%) | 292 (79%) | 352 (95%) |
| Untrimmed | 282 | 337 | 69 | 173 (61%) | 250 (89%) | 277 (98%) |

- 89 of the 371 concordant verdicts become discordant and no other verdict changes: only the distance differs, and dropping the trimming can only lengthen it. In the 89 runs the selected function is within 0.2 sd of the law in 75 (84%) and has its form in 24 (27%); 34 of them are in design D3, 18 and 16 in the two designs of the random laws, 12 in D1, 7 on the held-out laws and 2 in D2.
- On the textbook laws the untrimmed verdict is concordant in 136 runs, of which 131 (96%) recover the form and all are within 0.2 sd; with the trimmed distance, 184, 146 (79%) and 179 (97%).
- Among the 619 runs not rejected, a formula of the confidence set is more than 0.2 away in 227 (37%) by the trimmed distance and in 323 (52%) by the untrimmed one; the median of the largest distance is 0.129 and 0.216.

**The selected form against its own fits** (`phase13_selfcheck.py`). The report takes as its reference function the two-step refit of the selected form and compares with it the S-minimizing fit of every candidate of another form that the S test does not reject. Two comparisons that it does not make are made here, with the report's distances (root mean square over the sample, trimmed and untrimmed, in sd of the reference function floored at a tenth of the sd of $y$): the S-minimizing fit of the selected form itself, and the fit that the selection scored, which is the function whose error §12.11 reports, each against the reference function. The S statistic computed here equals the one stored by §12.11 in every run.

| Trimmed distance to the reference function | Runs | $N$ | Median | 95% quantile | Largest | Above 0.2 |
|---|---|---|---|---|---|---|
| S-minimizing fit of the selected form | all | 688 | 0.004 | 0.042 | 0.304 | 3 |
| S-minimizing fit of the selected form | concordant | 371 | 0.003 | 0.015 | 0.066 | 0 |
| Fit that the selection scored | all | 688 | 0.004 | 0.034 | 0.171 | 0 |
| Fit that the selection scored | concordant | 371 | 0.003 | 0.017 | 0.074 | 0 |

- In the 371 concordant runs both fits are within 0.08 of the reference function by the trimmed distance, so no concordant verdict would change if the selected form's own S-minimizing fit were compared as well.
- Untrimmed, the largest distances in the concordant runs are 0.259 and 0.113, with one run above 0.2 for the S-minimizing fit and none for the scored fit.

**The report for the pool** (`phase13_poolreport.py`). §12.11 computed the report for the method's candidates only (a median of 19 per run), and a concordant verdict is easier to reach when fewer candidates can disagree. Here the report is computed for the pool of four sources (a median of 35 candidates) on the same runs, from the candidates stored in `phase12/arms.jsonl`, with the pool's own selection as the reference; no search is run.

| Report of the pool | Concordant | Discordant | Rejected | Concordant: form recovered | Concordant: within 0.1 sd | Concordant: within 0.2 sd |
|---|---|---|---|---|---|---|
| Trimmed distance | 341 | 308 | 39 | 178 (52%) | 275 (81%) | 324 (95%) |
| Untrimmed distance | 209 | 440 | 39 | 136 (65%) | 201 (96%) | 209 (100%) |

- The pool's report is concordant in 341 runs and the method's in 371; both are in 309. The pool selects the same formula as the method in 297 runs (43%).
- The share of concordant runs within 0.2 sd is the method's, 95%. On the random laws 116 runs are concordant, 108 (93%) of them within 0.2 sd, and a candidate has the true form in 44 of them. Under the weak instrument none of the 80 runs is concordant.
- No concordant verdict of the pool rests on a confidence set that holds the selected formula alone: the median number of other candidates in the set is 14.

**The squared-error search with its own pick** (`phase13_plainsr.py`). §12.11 saved, for every run, the formula that PySR picks from its squared-error front by its default rule, with the constants it fitted by least squares. That formula is scored here as §12.11 scores the method, on all 748 runs, next to the method (for two regressors, the front alone under the moment criterion) and the sieve-2SLS curve of the same run. Errors in sd of the law:

| Runs | $N$ | Form recovered, own pick | Form recovered, method | Median error, own pick | Median error, method | Median error, sieve | Method closer than own pick | Own pick within 0.2 sd | Method within 0.2 sd |
|---|---|---|---|---|---|---|---|---|---|
| All runs with one regressor | 688 | 122 (18%) | 253 (37%) | 0.432 | 0.085 | 0.147 | 667 (97%) | 179 (26%) | 523 (76%) |
| Textbook laws, D1 | 80 | 40 (50%) | 62 (78%) | 0.211 | 0.021 | 0.099 | 79 (99%) | 32 (40%) | 77 (96%) |
| Textbook laws, D2 | 80 | 40 (50%) | 62 (78%) | 0.182 | 0.017 | 0.137 | 70 (88%) | 60 (75%) | 74 (92%) |
| Textbook laws, D3 | 80 | 0 (0%) | 47 (59%) | 0.462 | 0.040 | 0.086 | 80 (100%) | 0 (0%) | 79 (99%) |
| Textbook laws, D5 (weak instrument) | 80 | 20 (25%) | 27 (34%) | 0.734 | 0.502 | 0.429 | 76 (95%) | 0 (0%) | 19 (24%) |
| Held-out laws, D1 | 80 | 20 (25%) | 39 (49%) | 0.327 | 0.067 | 0.106 | 80 (100%) | 20 (25%) | 78 (98%) |
| Random laws, D1 | 144 | 2 (1%) | 14 (10%) | 0.651 | 0.116 | 0.183 | 141 (98%) | 31 (22%) | 100 (69%) |
| Random laws, D9 | 144 | 0 (0%) | 2 (1%) | 0.660 | 0.136 | 0.155 | 141 (98%) | 36 (25%) | 96 (67%) |
| Two regressors | 60 | 32 (53%) | 39 (65%) | 0.203 | 0.040 | 0.159 | 58 (97%) | 28 (47%) | 40 (67%) |

- The pick of the squared-error search has a median error of 0.43 sd over the one-regressor runs, against 0.09 for the method and 0.15 for the sieve curve; the method is the closer of the two in 667 runs of 688.
- The pick has the form of the law in half of the textbook runs of D1 and D2 and is still about 0.2 sd from the law at the median; under D3 it has the form in none of 80 runs.

**A band from the formula confidence set** (`phase13_formulaband.py`). The functions that the data do not reject among the candidates, every candidate of the method with every value of its constants at which the guarded Anderson–Rubin statistic of the report is below its 95% critical value, contain the law with limiting probability at least 0.95 when a candidate has the true form, with no identification condition. Their pointwise envelope is computed on the grid of the sieve band (100 points between the 5th and 95th percentiles of $X$) and compared with the law. The constants are explored by sampling and not solved exactly: 1,200 normal proposals around the S-minimizing constants, then two rounds around the accepted points that are extreme on the grid, with a generator seeded by the run's identity. The computed band is therefore an inner approximation, and its coverage and width are lower bounds for those of the exact envelope. Half-widths in sd of the law:

| Runs | $N$ | Set empty | Band contains the law on the whole grid | Mean share of grid points covered | Median mean half-width | Median largest half-width | Median number of forms in the set |
|---|---|---|---|---|---|---|---|
| All | 688 | 17 | 502 (73%) | 0.92 | 0.214 | 0.351 | 6 |
| A candidate has the true form | 391 | 0 | 364 (93%) | 0.98 | 0.176 | 0.279 | 7 |
| No candidate has the true form | 297 | 17 | 138 (46%) | 0.84 | 0.229 | 0.401 | 4 |
| Textbook laws, strong instruments | 240 | 0 | 221 (92%) | 0.98 | 0.120 | 0.193 | 6 |
| Textbook laws, weak instrument | 80 | 0 | 76 (95%) | 0.99 | 1.671 | 3.388 | 15 |
| Held-out laws | 80 | 0 | 72 (90%) | 0.98 | 0.135 | 0.213 | 6 |
| Random laws | 288 | 17 | 133 (46%) | 0.84 | 0.221 | 0.372 | 4 |
| Reported concordant | 371 | 0 | 302 (81%) | 0.95 | 0.112 | 0.176 | 5 |
| Reported discordant | 248 | 0 | 184 (74%) | 0.93 | 0.438 | 0.631 | 7 |
| Reported rejected | 69 | 17 | 16 (23%) | 0.70 | 0.196 | 0.349 | 3 |

- When a candidate has the true form the band contains the law over the whole grid in 93% of runs with a median half-width of 0.18 sd; the sieve band above needs a half-width of 0.56 for a coverage of 89%. Under the weak instrument it covers in 95% of runs and its median half-width is 1.7 sd.
- When no candidate has the true form it contains the law in 46% of runs with about the same width, and in 17 runs, all on the random laws and all reported as rejected, every candidate is rejected and the set is empty. Where the band misses the law, the largest miss on the grid has a median of 0.064 sd.

**Other weights of the structure term** (`phase13_weight.py`). The criterion adds $w \cdot \text{nodes} \cdot \ln m$ to the statistic and the BIC term, with $w = 0.5$ and $m$ the number of operators and symbols (§6.3). `phase12/arms.jsonl` stores the score at $w = 0.5$ and the number of nodes of every candidate, so the selection is made again at other weights without a refit, with the ties broken as in §12.11. At $w = 0.5$ the recount gives the stored selection in 688 of 688 runs, for the method and for the pool. Only the form can be recounted: the error of the selected function was stored for $w = 0.5$ only. Runs in which the selected formula has the form of the law:

| Candidates | Runs | $N$ | $w = 0$ | $w = 0.25$ | $w = 0.5$ | $w = 1$ | $w = 2$ |
|---|---|---|---|---|---|---|---|
| Method | Textbook laws, strong instruments | 240 | 189 (79%) | 176 (73%) | 171 (71%) | 157 (65%) | 139 (58%) |
| Method | Textbook laws, weak instrument | 80 | 26 (32%) | 26 (32%) | 27 (34%) | 32 (40%) | 31 (39%) |
| Method | Held-out laws | 80 | 37 (46%) | 40 (50%) | 39 (49%) | 37 (46%) | 36 (45%) |
| Method | Random laws | 288 | 15 (5%) | 15 (5%) | 16 (6%) | 15 (5%) | 11 (4%) |
| Method | All | 688 | 267 (39%) | 257 (37%) | 253 (37%) | 241 (35%) | 217 (32%) |
| Pool | All | 688 | 216 (31%) | 241 (35%) | 242 (35%) | 247 (36%) | 231 (34%) |

- For the method's candidates the structure term does not raise recovery: without it the textbook laws under strong instruments are recovered in 79% of runs and not 71%. For the pool, recovery is 31% without the term and 34% to 36% with any of the other weights.

**The search repeated on the same data** (`phase13_reruns.py`). The plain search is stochastic and §12.11 ran it once per run. A subset of 152 runs, fixed by rule before any result was read, is searched three more times: the lowest seeds of each cell, four (seeds 100–103) per cell for the laws of the main grid and the held-out laws and three (100–102) for the random laws. Each repetition is the plain search of §12.11 on the run's data, without the distilled search, and its front is scored as the method scores, by the code of §12.11 with the other sources empty: the same refit, criterion and report. `--check` verifies on three runs that, given the front of §12.11, this reproduces the saved selection and report exactly. Each worker process uses 2 Julia threads, where §12.11 ran one process with PySR's default; the number of threads is not a setting of the search. The summary is `experiments/phase13/reruns.md`, in which repetition 0 is the search of §12.11.

| Over the four searches of a run | All 152 | Laws of the main grid (64) | Held-out laws (16) | Random laws (72) |
|---|---|---|---|---|
| Selected formula of the same form in all four | 78 (51%) | 44 (69%) | 11 (69%) | 23 (32%) |
| Recovery of the form the same in all four | 143 (94%) | 59 (92%) | 15 (94%) | 69 (96%) |
| Verdict the same in all four | 121 (80%) | 59 (92%) | 15 (94%) | 47 (65%) |
| The four selected functions within 0.1 sd(y) of one another | 124 (82%) | 60 (94%) | 14 (88%) | 50 (69%) |
| within 0.2 sd(y) | 136 (89%) | 63 (98%) | 16 (100%) | 57 (79%) |

The form is recovered in 51, 53, 52 and 49 of the 152 runs in the four searches. Of the 82 runs whose first search is reported as concordant, 70 are concordant in all four, and 234 of the 246 further searches on them (95%) are concordant; a rejected verdict is repeated in 22 of 39 further searches. In all 16 runs under the weak instrument the verdict is the same in the four searches. Two algebraically equivalent ways of writing a function count as two forms, so the first row understates the agreement.

**The verdict over the whole accepted set** (`phase13_fullset.py`). The report compares one fit per candidate form, its S-minimizing constants, with the reference fit of the selected form. A form can hold accepted constants whose functions are far from the reference fit although its S-minimizer is near, and the selected form is tested through an infimum over its constants and not at the constants that are reported. Here, for the method's candidates in every run, the guarded Anderson–Rubin statistic is computed at the reported constants of the selected form, and the diameter of the accepted set is computed: the largest distance, in the report's trimmed distance, from the reference function to $f_s(\cdot\,; \theta)$ over every candidate $s$, the selected one included, and every $\theta$ that the test accepts. A verdict is formed from these: rejected if the selected form fails its S test; concordant if the reported constants are accepted, no accepted constant is at the bound of the parameter set and the diameter is at most $\tau = 0.2$; discordant otherwise. The accepted constants are explored by seeded sampling, as for the band from the formula confidence set, so the computed diameter is a lower bound of the true one.

| Report \ Whole set | Concordant | Discordant | Rejected | Total |
|---|---|---|---|---|
| Concordant | 237 | 134 | 0 | 371 |
| Discordant | 11 | 237 | 0 | 248 |
| Rejected | 0 | 0 | 69 | 69 |

| Verdict | $N$ | Within 0.1 sd of the law | Within 0.2 sd | Form recovered | A candidate has the true form |
|---|---|---|---|---|---|
| Report: concordant | 371 | 292 (79%) | 352 (95%) | 197 (53%) | 240 (65%) |
| Whole set: concordant | 248 | 221 (89%) | 241 (97%) | 148 (60%) | 165 (67%) |
| Report concordant, whole set not | 134 | 80 (60%) | 121 (90%) | 50 (37%) | 77 (57%) |

- Of the 371 runs that the report calls concordant, 237 are concordant over the whole accepted set and 134 are not: the reported constants are not accepted in 3, an accepted constant is at the bound in 86, and the diameter exceeds 0.2 in 63 (its median is 0.090 and its 90th percentile 0.212). In those 134 runs the selected function is within 0.2 sd of the law in 121 (90%). Eleven runs reported as discordant are concordant over the whole set.
- The whole-set verdict is concordant in 248 runs (36%), of which 221 (89%) are within 0.1 sd of the law and 241 (97%) within 0.2: 124 runs on the textbook laws (122 within 0.2), 34 on the held-out laws (all 34) and 90 on the random laws (85).
- The event that the guarantee of the report bounds by 5% (a candidate has the true form, the report says concordant, and the distance from the law to the reference function, with the tenth of the sample where they differ most left out and in the report's scale, exceeds $1.027\,\tau$) occurs in 0 of 688 runs. With the untrimmed error in sd of the law above 0.2 in its place, which is the error the tables of §12.11 use, it occurs in 5 runs (1%).
- The threshold of the report, 0.2, was fixed in development. The whole-set verdict at other thresholds on the diameter, on a grid that was not tuned:

| Threshold | Positive verdicts | Share of runs | Within the threshold of the law | Within 0.1 sd | Within 0.2 sd |
|---|---|---|---|---|---|
| 0.05 | 90 | 13% | 81 (90%) | 89 (99%) | 90 (100%) |
| 0.1 | 166 | 24% | 161 (97%) | 161 (97%) | 165 (99%) |
| 0.15 | 218 | 32% | 212 (97%) | 203 (93%) | 215 (99%) |
| 0.2 | 248 | 36% | 241 (97%) | 221 (89%) | 241 (97%) |
| 0.3 | 333 | 48% | 331 (99%) | 261 (78%) | 319 (96%) |
| 0.5 | 378 | 55% | 376 (99%) | 276 (73%) | 357 (94%) |
| 1.0 | 393 | 57% | 393 (100%) | 277 (70%) | 360 (92%) |

- In 21 of the 371 runs reported as concordant the selected form is the only form accepted; 19 of them (90%) are within 0.2 sd of the law, against 333 of the 350 (95%) in which other forms are accepted too.
- What the sampling misses is measured on the 152 runs of the repeated searches, for the 283 accepted forms with two constants (in 105 runs), by a grid of 81 × 81 points over ±8 standard errors around the S-minimizer. The sampled diameter over the grid one has a median of 1.01 and a minimum of 0.57, and is at least 0.9 in 274 forms (97%); in no form does the grid diameter exceed 0.2 while the sampled one does not. Forms with three or more constants have no such benchmark.

**The conditions of the theory on the runs** (`phase13_conditions.py`). The results of §7 assume things that the implementation does not enforce; four of them are measured on the 688 runs, and the headline rates are split by law.

- *The pilot weight.* The estimated weight matrix has full numerical rank in 688 of 688 runs. Its condition number has a median of 5.1, a 90th percentile of 23.9, a 99th of 2,100 and a maximum of 32,956; under the weak instrument the maximum is 25.7.
- *The selected formula between and beyond the sample points.* On 5,000 points over the range of the sample, the selected formula has a pole in no run and leaves the envelope of three times the largest $|y|$ in no run. At twice or ten times the largest $x$ it explodes in 8 runs (1%), 3 of them reported as concordant.
- *Optimization of the true form.* In the 391 runs in which a candidate has the true form, the criterion reached from the standard starts is within 0.01 of the one reached from a start at the true constants in 369 (94%), is never above it by more than 0.01, and is below it in 22: a candidate of the true form can have more constants than the law.
- *The report without the guards of the S statistic.* The S statistic of the report has two guards: the constants of a candidate are restricted to those at which its values on the sample stay within an envelope of three times the largest $|y|$, and its residuals are winsorized inside the weight matrix. With both guards removed:

| Guarded \ Unguarded | Concordant | Discordant | Rejected | Total |
|---|---|---|---|---|
| Concordant | 193 | 178 | 0 | 371 |
| Discordant | 1 | 247 | 0 | 248 |
| Rejected | 7 | 4 | 58 | 69 |

  The unguarded report is concordant in 201 runs, of which 156 (78%) are within 0.1 sd of the law and 190 (95%) within 0.2: the shares of the guarded report (79% and 95%), on 201 runs in place of 371. The median number of other candidates in the confidence set is 6, against 4 with the guards. The true form is outside the set in 1 of the 391 runs that have one among the candidates, against 3.
- *By law.* The runs are clustered in 20 laws (4 textbook, 4 held out, 12 random), and [`conditions.md`](experiments/phase13/conditions.md) §5 has the four headline rates for each. With one law left out, the share of runs in which the method is closer than the sieve curve ranges from 71% to 75% (73% with all laws), the share of concordant runs within 0.1 sd from 75% to 83% (79%), within 0.2 sd from 94% to 96% (95%), and recovery of the form from 29% to 38% (37%). The method is closer than the sieve in more than half of the runs of 13 of the 20 laws. Among the 19 laws with a concordant run, the share of concordant runs within 0.2 sd has a median of 100% and a minimum of 0%: the two random laws `r08` and `r10`, with 5 and 2 concordant runs, none within 0.2.

**Each guard removed alone** (`phase13_guards.py`). Of the 178 runs that are concordant with the guards and discordant without them, 12 are computed again, every 14th in the order of grid, design, law and seed, with each guard removed alone. With the envelope removed alone the verdict is concordant in 12 of 12; with the winsorization removed alone, in 8 of 12; with both removed the largest distance between the selected function and a fit in the confidence set ranges from 0.17 to 1,287. The table of the twelve runs is [`guards.md`](experiments/phase13/guards.md).

**The candidates of four searches pooled** (`phase13_union.py`). The repeated searches above show that the selected form varies between executions. On the same 152 runs, the fronts of the four executions are pooled into one candidate set with the templates and scored once as the method scores, with the same refit, criterion and report; nothing is searched. "One search" is the search of §12.11. Errors in sd of the law; the shares of the concordant runs are of the concordant runs:

| Runs | Candidates | $N$ | True form among candidates | Form recovered | Median error | Closer than the sieve | Concordant | within 0.1 sd | within 0.2 sd | Rejected |
|---|---|---|---|---|---|---|---|---|---|---|
| All | one search | 152 | 81 (53%) | 51 (34%) | 0.098 | 107 (70%) | 82 | 61 (74%) | 79 (96%) | 13 |
| All | pooled | 152 | 84 (55%) | 49 (32%) | 0.105 | 111 (73%) | 81 | 60 (74%) | 79 (98%) | 7 |
| Textbook laws | one search | 64 | 64 (100%) | 38 (59%) | 0.047 | 48 (75%) | 36 | 29 (81%) | 35 (97%) | 3 |
| Textbook laws | pooled | 64 | 64 (100%) | 37 (58%) | 0.054 | 49 (77%) | 36 | 28 (78%) | 35 (97%) | 3 |
| Held-out laws | one search | 16 | 12 (75%) | 8 (50%) | 0.060 | 14 (88%) | 11 | 11 (100%) | 11 (100%) | 0 |
| Held-out laws | pooled | 16 | 15 (94%) | 7 (44%) | 0.060 | 14 (88%) | 11 | 10 (91%) | 11 (100%) | 0 |
| Random laws | one search | 72 | 5 (7%) | 5 (7%) | 0.122 | 45 (62%) | 35 | 21 (60%) | 33 (94%) | 10 |
| Random laws | pooled | 72 | 5 (7%) | 5 (7%) | 0.119 | 48 (67%) | 34 | 22 (65%) | 33 (97%) | 4 |

- Pooling the four fronts raises the median number of candidates from 19 to 42 and leaves the outcomes about where they were: the form is recovered in 49 runs against 51, the median error is 0.105 against 0.098, and 81 runs are concordant against 82. The pooled selection is the selection of one of the four executions in all 152 runs. Its error is lower than that of the one search by more than 0.02 in 15 runs and higher in 8.
- What changes is the number of rejected runs, 7 against 13: of the 13 runs rejected with one search, 2 are concordant and 5 discordant with the pooled candidates. The verdict is the same in 140 of the 152 runs.
- Scoring the pooled set takes a median of 55 s per run, after four searches in place of one.

### 12.13 A second evaluation: laws outside the formula class (Phase 14)

Every law of §12.11 is a short formula of the grammar of the search, so the formula class contains the law in every run. §12.11 also has two instrument strengths, homoskedastic errors, one sample size and twelve random laws that all have two constants; its primary outcome is recovery of the form, while the claim of the paper is about the function; and its only nonparametric comparison is the cross-validated sieve curve. This evaluation is designed without those limits. Its specification is the docstring of `experiments/phase14.py`, committed with the laws (`experiments/phase14/laws.json`) before the first search was run; nothing in it was changed afterwards. Trial runs made to test the code use seeds that are not in the design and are not used.

**The method** is that of §12.11, unchanged: the front of one plain search (40 iterations, maximal size 15, not seeded) with the eleven templates, each candidate refitted by GMM with the pilot robust weight, selection by $J$ + BIC + the structure term with $w = 0.5$, and the identification report with $\tau = 0.2$ and the trimmed distance.

**The laws.**

- *Outside the class*: eleven laws that no tree of the search can represent. Five are written down in the specification. Four use functions that are not operators of the search: `arctan`, $2\arctan(x - 1) + 1$; `wave`, $\log x + 0.5 \sin(2 \log x)$; `cosroot`, $\sqrt{x} + 0.4 \cos(3\sqrt{x})$; `localwave`, $\log x + 0.6 \sin(3 \log x) / (1 + \log^2 x)$. The fifth, `threeknots`, is piecewise linear with three knots, $0.5 \log x + 0.5 \max(x - 0.5, 0) - 0.4 \max(x - 2, 0) - 0.3 \max(x - 4, 0)$, which needs more nodes than the maximal size. Six are drawn from a seeded generator: $a\,t + \lambda \sum_{k=1}^{3} b_k \sin(0.8\,k\,t + \varphi_k)$ with $t = \log x$, $a \sim U(0.5, 1.5)$, $b_k \sim N(0, 1)/k$ and $\varphi_k \sim U(0, 2\pi)$, two laws for each $\lambda$ in 0.25, 0.5 and 1.0 (`smooth_025a` to `smooth_100b`); $\lambda$ measures how far the law is from a line in $\log x$.
- *New random laws*: thirty laws drawn from the grammar of the search by the generator and the filter of §12.11 (depth 3; two or three constants; at most 12 nodes; finite on a reference sample, with a standard deviation between 0.3 and 6; not affine; constants identified; not the form of an earlier law, of a random law of §12.11 or of a law already kept), from another seed: the first fifteen kept with two constants and the first fifteen with three, out of 31,404 trees drawn (`q01` to `q30`).

**The runs.** Seeds start at 200; no earlier experiment used a seed above 119.

| Laws | $n$ | Setting | Laws × seeds | Runs |
|---|---|---|---|---|
| Outside the class | 2,000 | strong: design D1 as in §12.11 ($\pi = 1$) | 11 × 10 | 110 |
| Outside the class | 2,000 | medium: D1 with $\pi = 0.3$, an intermediate instrument (first-stage $F$ of the 13 instruments of about 10 to 20) | 11 × 10 | 110 |
| Outside the class | 2,000 | het: D1 with a heteroskedastic structural error, $\mathrm{Var}(u \mid Z)$ proportional to $e^{Z}$ | 11 × 10 | 110 |
| Outside the class | 2,000 | D9: the nonlinear confounding of §12.11 | 11 × 10 | 110 |
| Outside the class | 8,000 | strong | 11 × 8 | 88 |
| New random laws | 2,000 | strong | 30 × 6 | 180 |
| All | | | | 708 |

**Primary outcomes**, for the laws outside the class, where the form cannot be recovered and recovery is therefore not an outcome:

1. The error of the selected function, the root mean square of $\hat f - f_0$ over the sample in sd of $f_0$, against that of the cross-validated sieve-2SLS curve of the same sample: the share of runs in which the method's is the smaller, with an exact two-sided sign test over runs and the same count by law, since the runs are clustered in laws; and the medians.
2. False concordance: among the runs that the report calls concordant, the share whose selected function is farther than 0.1 sd and farther than 0.2 sd from the law; and the share of runs called concordant.

**Secondary outcomes**, in all cells:

3. The same errors on a fresh sample of the design, and the error of the derivative with respect to $\log x$ on 200 points between the 5th and 95th percentiles of $x$, relative to the root mean square of the derivative of the law.
4. The error of three other estimates: the formula that the search picks by its own rule (symbolic regression without instruments); the templates alone; and a penalized sieve, a second nonparametric IV estimate: cubic B-splines in $\log x$ with $\min(K, 12)$ columns and the instruments of the run, with a penalty on the second differences of the coefficients whose weight is chosen on a grid of eight values by the held-out moment loss in 5 folds. It was written for this evaluation and tuned on no run.
5. Coverage of the law on the grid of §12.12, and mean half-width, of the sup-t sieve band at the cross-validated dimension and with two more terms, and of the band of the formula confidence set (a sampled inner approximation).
6. For the new random laws: whether a candidate has the true form, recovery of the form, and outcomes 1 to 5, by number of constants.

**Expectations written down beforehand.** On the laws outside the class the method should lose its advantage over the sieve as the law moves away from short formulas: it is expected to be the closer of the two in fewer than half of the runs for $\lambda = 1.0$, `cosroot` and `localwave`, and in more than half for $\lambda = 0.25$ and `arctan`. The share of concordant runs within 0.2 sd is expected to be below the 95% of §12.11, by an amount not predicted. For the new random laws, a recovery rate near the 6% of §12.11 is expected, lower with three constants than with two.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase14/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase14.py --part run`; `analysis.jsonl`, by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase14/summary.md`](experiments/phase14/summary.md); all 708 runs finished, none excluded). They are less favourable to the method than those of §12.11. Outside the formula class the selected formula and the cross-validated sieve are at parity (the formula is closer in 58% of runs but for 6 of 11 laws; median errors 0.17 and 0.18 sd), and the sieve is the better estimate of the derivative. Of the 200 runs reported as concordant, 80% are within 0.2 sd of the law (95% in §12.11) and 41% within 0.1: candidates that all miss the same feature of the law agree with one another. The failures are on four laws to which no candidate is close (two with a wave, the piecewise linear one and one with lam = 1: 14 of 52 concordant runs within 0.2; for the other seven laws, 147 of 148), a split read after the results. At n = 8,000, 46 of 48 concordant runs are within 0.2. For the thirty new random laws the form is recovered in none of 180 runs, the formula is closer than the sieve in 66% of runs (21 of 30 laws) and 51 of 57 concordant runs are within 0.2. Of the expectations written beforehand, one failed (`localwave`, where the formula is closer in 90% of runs), and recovery of the new laws is zero where about 6% was expected.

**Primary outcomes.**

n = 2,000, the four settings pooled: the method's error is below the sieve's in 254/440 (58%) of runs (exact two-sided sign test over runs, p = 0.00138); in a majority of the runs of 6 of 11 laws (sign test over laws, p = 1).

| Runs | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| All, n = 2,000 | 440 | 254/440 (58%) | 0.174 | 0.183 | 0.200 | 0.399 | 0.240 | 258/440 (59%) | 200/440 (45%) | 82/200 (41%) | 161/200 (80%) |
| Setting strong | 110 | 53/110 (48%) | 0.155 | 0.161 | 0.166 | 0.379 | 0.235 | 74/110 (67%) | 62/110 (56%) | 28/62 (45%) | 53/62 (85%) |
| Setting medium | 110 | 78/110 (71%) | 0.284 | 0.347 | 0.231 | 0.628 | 0.287 | 39/110 (35%) | 4/110 (4%) | 1/4 (25%) | 3/4 (75%) |
| Setting het | 110 | 72/110 (65%) | 0.169 | 0.181 | 0.229 | 0.356 | 0.240 | 71/110 (65%) | 61/110 (55%) | 21/61 (34%) | 44/61 (72%) |
| Setting D9 | 110 | 51/110 (46%) | 0.165 | 0.146 | 0.162 | 0.281 | 0.233 | 74/110 (67%) | 73/110 (66%) | 32/73 (44%) | 61/73 (84%) |
| Strong, n = 8,000 | 88 | 41/88 (47%) | 0.121 | 0.129 | 0.128 | 0.376 | 0.234 | 70/88 (80%) | 48/88 (55%) | 29/48 (60%) | 46/48 (96%) |

By law (n = 2,000, four settings pooled; `lam` is the size of the part of a drawn law that is not a line in log x):

| Law | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| arctan | 40 | 29/40 (72%) | 0.150 | 0.186 | 0.093 | 0.465 | 0.333 | 26/40 (65%) | 11/40 (28%) | 4/11 (36%) | 11/11 (100%) |
| wave | 40 | 26/40 (65%) | 0.240 | 0.249 | 0.221 | 0.432 | 0.240 | 1/40 (2%) | 16/40 (40%) | 0/16 (0%) | 1/16 (6%) |
| cosroot | 40 | 16/40 (40%) | 0.250 | 0.233 | 0.310 | 0.491 | 0.326 | 1/40 (2%) | 8/40 (20%) | 0/8 (0%) | 1/8 (12%) |
| localwave | 40 | 36/40 (90%) | 0.181 | 0.200 | 0.237 | 0.405 | 0.183 | 30/40 (75%) | 26/40 (65%) | 0/26 (0%) | 26/26 (100%) |
| threeknots | 40 | 17/40 (42%) | 0.253 | 0.191 | 0.546 | 0.490 | 0.755 | 11/40 (28%) | 17/40 (42%) | 0/17 (0%) | 9/17 (53%) |
| smooth_025a (lam = 0.25) | 40 | 37/40 (92%) | 0.037 | 0.091 | 0.165 | 0.287 | 0.041 | 40/40 (100%) | 28/40 (70%) | 28/28 (100%) | 28/28 (100%) |
| smooth_025b (lam = 0.25) | 40 | 22/40 (55%) | 0.094 | 0.113 | 0.197 | 0.379 | 0.093 | 40/40 (100%) | 20/40 (50%) | 20/20 (100%) | 20/20 (100%) |
| smooth_050a (lam = 0.5) | 40 | 18/40 (45%) | 0.078 | 0.078 | 0.125 | 0.266 | 0.079 | 40/40 (100%) | 24/40 (60%) | 22/24 (92%) | 24/24 (100%) |
| smooth_050b (lam = 0.5) | 40 | 25/40 (62%) | 0.104 | 0.116 | 0.149 | 0.335 | 0.108 | 39/40 (98%) | 25/40 (62%) | 8/25 (32%) | 25/25 (100%) |
| smooth_100a (lam = 1.0) | 40 | 11/40 (28%) | 0.262 | 0.219 | 0.209 | 0.363 | 0.549 | 5/40 (12%) | 11/40 (28%) | 0/11 (0%) | 3/11 (27%) |
| smooth_100b (lam = 1.0) | 40 | 17/40 (42%) | 0.176 | 0.168 | 0.152 | 0.303 | 0.294 | 25/40 (62%) | 14/40 (35%) | 0/14 (0%) | 13/14 (93%) |

**Secondary outcomes.** Laws outside the class: secondary outcomes

| Runs | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| All, n = 2,000 | 440 | 0.177 | 0.187 | 0.205 | 0.431 | 0.334 | 0.546 | 202/440 (46%); 0.280 | 371/440 (84%); 0.897 | 134/440 (30%); 0.177 |
| Setting strong | 110 | 0.170 | 0.167 | 0.169 | 0.387 | 0.291 | 0.611 | 38/110 (35%); 0.170 | 90/110 (82%); 0.557 | 27/110 (25%); 0.145 |
| Setting medium | 110 | 0.268 | 0.325 | 0.230 | 0.524 | 0.437 | 0.471 | 93/110 (85%); 0.726 | 108/110 (98%); 1.356 | 81/110 (74%); 0.760 |
| Setting het | 110 | 0.169 | 0.189 | 0.223 | 0.422 | 0.335 | 0.636 | 31/110 (28%); 0.243 | 83/110 (75%); 0.892 | 10/110 (9%); 0.153 |
| Setting D9 | 110 | 0.174 | 0.147 | 0.168 | 0.396 | 0.268 | 0.537 | 40/110 (36%); 0.169 | 90/110 (82%); 0.608 | 16/110 (15%); 0.132 |
| Strong, n = 8,000 | 88 | 0.120 | 0.135 | 0.130 | 0.334 | 0.249 | 0.483 | 12/88 (14%); 0.105 | 54/88 (61%); 0.326 | 4/88 (5%); 0.071 |

| Law | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| arctan | 40 | 0.150 | 0.192 | 0.093 | 0.447 | 0.385 | 0.191 | 22/40 (55%); 0.321 | 32/40 (80%); 1.028 | 19/40 (48%); 0.243 |
| wave | 40 | 0.242 | 0.254 | 0.221 | 0.683 | 0.669 | 0.652 | 14/40 (35%); 0.337 | 35/40 (88%); 1.058 | 5/40 (12%); 0.176 |
| cosroot | 40 | 0.256 | 0.232 | 0.321 | 0.769 | 0.716 | 0.780 | 13/40 (32%); 0.451 | 31/40 (78%); 1.419 | 11/40 (28%); 0.490 |
| localwave | 40 | 0.181 | 0.203 | 0.239 | 0.590 | 0.597 | 0.717 | 9/40 (22%); 0.224 | 22/40 (55%); 0.833 | 11/40 (28%); 0.181 |
| threeknots | 40 | 0.256 | 0.184 | 0.543 | 0.513 | 0.302 | 1.459 | 29/40 (72%); 0.310 | 37/40 (92%); 1.193 | 9/40 (22%); 0.218 |
| smooth_025a | 40 | 0.039 | 0.086 | 0.170 | 0.081 | 0.125 | 0.511 | 26/40 (65%); 0.184 | 37/40 (92%); 0.768 | 28/40 (70%); 0.115 |
| smooth_025b | 40 | 0.093 | 0.110 | 0.202 | 0.223 | 0.218 | 0.453 | 20/40 (50%); 0.231 | 36/40 (90%); 0.946 | 12/40 (30%); 0.149 |
| smooth_050a | 40 | 0.078 | 0.075 | 0.127 | 0.134 | 0.129 | 0.443 | 16/40 (40%); 0.110 | 36/40 (90%); 0.590 | 12/40 (30%); 0.108 |
| smooth_050b | 40 | 0.104 | 0.111 | 0.150 | 0.202 | 0.214 | 0.397 | 14/40 (35%); 0.178 | 35/40 (88%); 0.851 | 13/40 (32%); 0.130 |
| smooth_100a | 40 | 0.263 | 0.218 | 0.215 | 0.627 | 0.299 | 0.511 | 24/40 (60%); 0.460 | 37/40 (92%); 0.976 | 4/40 (10%); 0.211 |
| smooth_100b | 40 | 0.176 | 0.175 | 0.148 | 0.386 | 0.307 | 0.412 | 15/40 (38%); 0.246 | 33/40 (82%); 0.810 | 10/40 (25%); 0.152 |

Verdict against the error of the selected function (n = 2,000):

| Verdict | N | Median error | Within 0.1 | Within 0.2 |
|---|---|---|---|---|
| concordant | 200 | 0.112 | 82/200 (41%) | 161/200 (80%) |
| discordant | 170 | 0.242 | 28/170 (16%) | 69/170 (41%) |
| rejected | 70 | 0.241 | 12/70 (17%) | 28/70 (40%) |

**The thirty new random laws.** Thirty new random laws of the grammar

| Laws | N | A candidate has the true form | Form recovered | Laws recovered in at least one run |
|---|---|---|---|---|
| All | 180 | 8/180 (4%) | 0/180 (0%) | 0 of 30 |
| Two constants | 90 | 6/90 (7%) | 0/90 (0%) | 0 of 15 |
| Three constants | 90 | 2/90 (2%) | 0/90 (0%) | 0 of 15 |

| Laws | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 180 | 119/180 (66%) | 0.176 | 0.217 | 0.251 | 0.833 | 0.244 | 100/180 (56%) | 57/180 (32%) | 33/57 (58%) | 51/57 (89%) |
| Two constants | 90 | 49/90 (54%) | 0.131 | 0.144 | 0.200 | 0.655 | 0.194 | 57/90 (63%) | 36/90 (40%) | 21/36 (58%) | 32/36 (89%) |
| Three constants | 90 | 70/90 (78%) | 0.208 | 0.275 | 0.299 | 1.031 | 0.334 | 43/90 (48%) | 21/90 (23%) | 12/21 (57%) | 19/21 (90%) |

| Laws | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| All | 180 | 0.177 | 0.221 | 0.261 | 0.316 | 0.392 | 0.526 | 90/180 (50%); 0.348 | 164/180 (91%); 0.923 | 129/180 (72%); 0.421 |
| Two constants | 90 | 0.124 | 0.159 | 0.204 | 0.222 | 0.282 | 0.472 | 51/90 (57%); 0.308 | 85/90 (94%); 0.818 | 74/90 (82%); 0.394 |
| Three constants | 90 | 0.204 | 0.286 | 0.297 | 0.338 | 0.484 | 0.631 | 39/90 (43%); 0.374 | 79/90 (88%); 1.005 | 55/90 (61%); 0.519 |

### 12.14 A third evaluation: the report with a reduced-form check (Phase 15)

In §12.13, 39 of the 200 concordant runs on laws outside the formula class have a selected function farther than 0.2 sd from the law. The report compares candidates with one another, so when every short formula misses the same feature of the law it reports their agreement on a function that is not the law. This evaluation tests the report with a check that does not depend on the candidates. Its specification is the docstring of `experiments/phase15.py`, committed and pushed with the laws (`experiments/phase15/laws.json`) and the check (`src/symiv/reduced_form.py`) before the first search was run (commit `a31acce`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used.

**The check** (`symiv.reduced_form.control_function_deviation`; `tests/test_reduced_form.py`). Let $V$ be the residual of a first-stage regression of $\log X$ on a spline in $Z$. Under the control-function condition $E[u \mid X, Z] = h(V)$ (Newey, Powell and Vella 1999), the residual of the true structural function satisfies $E[y - f_0(X) \mid X, Z] = h(V)$: given $V$, nothing in $X$ is left. The check regresses the residual of the selected formula, at its selected constants, on a cubic spline in $\log X$ (6 columns) after partialling out the first-stage basis (8 spline columns in the instrument, with a constant), a spline in $V$ (6 columns) and the gradient of the formula in its constants, which absorbs the estimation error of the constants. The **deviation** is the root mean square of what the spline in $\log X$ still explains, corrected for the noise of its own coefficients, in sd of the fitted function; the function also returns a heteroskedasticity-robust Wald statistic that it is zero. The conditional mean that the check uses is estimated at the rate of a regression and not at that of an ill-posed inverse problem. The condition is stronger than the conditional moment restriction that the instruments give: where it fails the check can find a deviation that is not there. It is a diagnostic that can only withhold a verdict, no estimate is built on it, and it is defined for one regressor.

**The amended verdict** is concordant if the report of the method says concordant and the deviation is at most 0.10, half the report's threshold $\tau = 0.2$; otherwise the run is not concordant.

**How the rule was chosen.** The check, its spline dimensions and the threshold were chosen on the saved runs of §12.11 and §12.13, after §12.13 was read. `experiments/phase15_exploration.py` computes the deviation again for the selected formula of every one-regressor run of the two evaluations (1,396 runs: 688 and 708), from the stored candidates and the regenerated samples ([`experiments/phase15/exploration.md`](experiments/phase15/exploration.md), records in `exploration.jsonl`). These counts are exploratory and are not evidence for the rule, which this evaluation tests on new laws and new samples:

| Runs | N | Concordant, report alone | of which within 0.2 | Kept with deviation ≤ 0.10 | of which within 0.2 |
|---|---|---|---|---|---|
| §12.11, one regressor | 688 | 371 | 352 | 348 | 343 |
| §12.13, laws outside the class, n = 2,000 | 440 | 200 | 161 | 113 | 111 |
| §12.13, laws outside the class, n = 8,000 | 88 | 48 | 46 | 42 | 42 |
| §12.13, new random laws | 180 | 57 | 51 | 51 | 48 |

The same file has the thresholds 0.05, 0.15 and 0.20 and the Wald test at the 5% level, which keeps 171 of the 371 concordant runs of §12.11 and 1 of the 200 of §12.13 and was judged too strict.

**The method** is that of §12.11 and §12.13, unchanged: the front of one plain search per run with the eleven templates, the same selection and the same report.

**The laws**, none used in an earlier experiment.

- *Outside the class*: twelve laws that no tree of the search can represent. Four are written down in the specification: `atanlog`, $1.5 \arctan(2 \log x)$; `fastwave`, $\log x + 0.3 \sin(4 \log x)$; `ratiowave`, $2x/(1 + x) + 0.3 \cos(2 \log x)$; `twokinks`, $0.8 \log x + 0.6 \max(\log x - 0.5, 0) - 0.9 \max(\log x + 1, 0)$. Eight are drawn from the family of §12.13, $a\,t + \lambda \sum_{k=1}^{3} b_k \sin(0.8\,k\,t + \varphi_k)$ with $t = \log x$, two for each $\lambda$ in 0.25, 0.5, 1.0 and 1.5 (`wave_025a` to `wave_150b`), with generator seed 20261215.
- *Textbook laws*: the four one-regressor laws of the main grid (`log`, `power`, `kink`, `saturation`), to measure what the check costs where the form of the law is among the candidates.

**The runs.** All at $n = 2000$, seeds 300 to 307; no earlier experiment used a seed between 210 and 899.

| Setting | Design | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|
| strong | D1 | holds | 16 × 8 | 128 |
| het | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | fails: $E[u \mid X, Z]$ depends on $Z$ beyond $V$ | 16 × 8 | 128 |
| D9 | nonlinear confounding | holds, with a nonlinear $h$ | 16 × 8 | 128 |
| D2 | heteroskedastic first stage | fails by design | 16 × 8 | 128 |
| All | | | | 512 (384 on laws outside the class, 128 on textbook laws) |

**Primary outcomes**, for the laws outside the class:

1. Among the runs concordant under the amended verdict, the share whose selected function is within 0.2 sd of the law, and within 0.1, next to the same share among the runs concordant under the report alone.
2. The cost: the number of runs concordant under the report alone and within 0.2 sd that the amended verdict does not call concordant.

**Secondary outcomes**: 1 and 2 by setting, by law and for the textbook laws; for the textbook laws, the runs in which the form is recovered and the amended verdict is withheld; the error of the selected function against that of the cross-validated sieve curve (share of runs and of laws in which the method is the closer), as a replication of the primary outcome of §12.13; and the amended verdict with the Wald test at the 5% level ($p \ge 0.05$) in place of the threshold on the deviation.

**Expectations written down beforehand.** For the laws outside the class, at least 95% of the runs concordant under the amended verdict within 0.2 sd, against 85% or less under the report alone, and the amended verdict keeping between half and three quarters of the report's concordant runs that are within 0.2. For the textbook laws, the amended verdict keeping at least 90% of the report's concordant runs in the settings strong and D9, and fewer in het and D2, where the condition behind the check fails, by an amount not predicted. No clear advantage of the formula or of the sieve for the laws outside the class, as in §12.13.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase15/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase15.py --part run`; `analysis.jsonl` (per run: the verdict of the report, the first-stage $F$, the errors of the method and of the sieve curve, and the deviation with its Wald statistic), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification; `exploration.jsonl` and `exploration.md`, by `phase15_exploration.py`; `enigh_check.json` and `enigh_check.md`, by `phase15_enigh.py`.

**Results** ([`experiments/phase15/summary.md`](experiments/phase15/summary.md); all 512 runs finished, none excluded). On the laws outside the class the report alone calls 201 of 384 runs concordant, and 155 of them (77%) are within 0.2 sd of the law. The amended verdict calls 101 concordant, and 98 of them (97%) are within 0.2. The check withholds 43 of the 46 wrong positive verdicts and 57 of the 155 right ones. Its cost is concentrated where its condition fails: it withholds 26 of the 33 right verdicts under the heteroskedastic error and 24 of 40 in D2, against 3 of 41 under strong instruments and 4 of 41 in D9. Of the expectations written beforehand, one failed: on the textbook laws the check was expected to keep fewer verdicts in D2 and kept all 21.

**Primary outcomes.** Laws outside the class:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 101 | 35/101 (35%) | 98/101 (97%) | 57 | 43 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 38 | 15/38 (39%) | 38/38 (100%) | 3 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 7 | 6/7 (86%) | 7/7 (100%) | 26 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 38 | 13/38 (34%) | 37/38 (97%) | 4 | 9 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 18 | 1/18 (6%) | 16/18 (89%) | 24 | 16 |

By law (four settings pooled; `lam` is the size of the part of a drawn law that is not a line in log x):

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 32 | 17 | 0/17 (0%) | 16/17 (94%) | 10 | 0/10 (0%) | 10/10 (100%) | 6 | 1 |
| fastwave | 32 | 31 | 0/31 (0%) | 31/31 (100%) | 15 | 0/15 (0%) | 15/15 (100%) | 16 | 0 |
| ratiowave | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| twokinks | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| wave_025a (lam = 0.25) | 32 | 26 | 18/26 (69%) | 26/26 (100%) | 24 | 18/24 (75%) | 24/24 (100%) | 2 | 0 |
| wave_025b (lam = 0.25) | 32 | 28 | 28/28 (100%) | 28/28 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 12 | 0 |
| wave_050a (lam = 0.5) | 32 | 24 | 1/24 (4%) | 24/24 (100%) | 20 | 1/20 (5%) | 20/20 (100%) | 4 | 0 |
| wave_050b (lam = 0.5) | 32 | 29 | 0/29 (0%) | 29/29 (100%) | 13 | 0/13 (0%) | 13/13 (100%) | 16 | 0 |
| wave_100a (lam = 1.0) | 32 | 7 | 0/7 (0%) | 1/7 (14%) | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 4 |
| wave_100b (lam = 1.0) | 32 | 24 | 0/24 (0%) | 0/24 (0%) | 0 | – | – | 0 | 24 |
| wave_150a (lam = 1.5) | 32 | 9 | 0/9 (0%) | 0/9 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 8 |
| wave_150b (lam = 1.5) | 32 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

- The 3 wrong verdicts that the amendment leaves are on `wave_100a` (two, in D2) and `wave_150a` (one, in D9).
- The wrong positive verdicts of the report alone are on the four laws with $\lambda \ge 1$, with one on `atanlog`. For those four laws the selected formula is within 0.2 sd of the law in 4 of 128 runs, the report alone calls 46 runs concordant, and 1 of the 46 is within 0.2.
- The 101 runs concordant under the amended verdict come from 8 of the 12 laws; no run on `ratiowave` or `twokinks` is concordant under either verdict.
- Where the control-function condition fails the amended verdict is rarely given on these laws: 7 of 96 runs under the heteroskedastic error and 18 of 96 in D2, against 38 of 96 in each of the other two settings.

**Secondary outcomes.** The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 67 | 65/67 (97%) | 67/67 (100%) | 10 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 19 | 18/19 (95%) | 19/19 (100%) | 1 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 10 | 9/10 (90%) | 10/10 (100%) | 9 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 0 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 21 | 21/21 (100%) | 21/21 (100%) | 0 | 0 |

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| log | 32 | 31 | 31/31 (100%) | 31/31 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 7 | 0 |
| power | 32 | 29 | 29/29 (100%) | 29/29 (100%) | 29 | 29/29 (100%) | 29/29 (100%) | 0 | 0 |
| kink | 32 | 18 | 13/18 (72%) | 17/18 (94%) | 14 | 12/14 (86%) | 14/14 (100%) | 3 | 1 |
| saturation | 32 | 0 | – | – | 0 | – | – | 0 | 0 |

Runs in which the form is recovered, and how many of them the amendment withholds among those the report calls concordant:

| Setting | Form recovered | of which concordant, report alone | of which withheld by the amendment |
|---|---|---|---|
| Setting strong | 26 | 18 | 0 |
| Setting het | 24 | 17 | 8 |
| Setting D9 | 27 | 17 | 0 |
| Setting D2 | 28 | 20 | 0 |

- On the textbook laws the report alone calls 78 runs concordant, 77 of them within 0.2; the amended verdict calls 67 concordant, all within 0.2 and 65 within 0.1. It keeps 19 of 20 under strong instruments, 10 of 20 under the heteroskedastic error, 17 of 17 in D9 and 21 of 21 in D2.
- Among the runs in which the form is recovered and the report is concordant, the check withholds 8 of 17 under the heteroskedastic error and none of 55 in the other three settings.

The method against the cross-validated sieve curve:

| Runs | N | Method closer than sieve | Laws with a majority of runs | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 181/384 (47%) | 4 of 12 | 0.284 | 0.242 | 0.235 |
| Textbook laws | 128 | 120/128 (94%) | 4 of 4 | 8.99e-27 | 0.021 | 0.107 |

The amendment with the Wald test at 5% in place of the threshold:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 14 | 0/14 (0%) | 14/14 (100%) | 141 | 46 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 8 | 0/8 (0%) | 8/8 (100%) | 33 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 0 | – | – | 33 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 6 | 0/6 (0%) | 6/6 (100%) | 35 | 10 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 0 | – | – | 40 | 18 |
| Textbook laws | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 33 | 33/33 (100%) | 33/33 (100%) | 44 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 3 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 2 | 2/2 (100%) | 2/2 (100%) | 17 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 14 | 14/14 (100%) | 14/14 (100%) | 3 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 0 | – | – | 21 | 0 |

- With the test in place of the threshold, 14 runs on the laws outside the class are concordant, all within 0.2, and 33 of the 78 on the textbook laws: the test is too strict to serve as the rule, as the exploration had found.

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| Laws outside the class: at least 95% of the runs concordant under the amended verdict within 0.2 sd | 98 of 101 (97%) | held |
| 85% or less under the report alone | 155 of 201 (77%) | held |
| The amended verdict keeps between half and three quarters of the report's concordant runs within 0.2 | 98 of 155 (63%) | held |
| Textbook laws: at least 90% of the report's concordant runs kept in strong and D9 | 19 of 20 (95%) and 17 of 17 (100%) | held |
| Fewer kept in het | 10 of 20 | held |
| Fewer kept in D2 | 21 of 21 | failed |
| No clear advantage of the formula or of the sieve outside the class | closer in 181 of 384 runs (47%), 4 of 12 laws, p = 0.28; medians 0.242 and 0.235 | held |

**What this evaluation does not show.** The threshold is one value, chosen on the earlier runs and tested once. There is one sample size and one regressor. The runs are clustered in 12 laws, and the 101 runs concordant under the amended verdict come from 8 of them. The amended verdict was not tried with an intermediate-strength instrument or with dependent data (§12.15 adds a second sample size and an intermediate instrument, and §12.16 thirty-two new laws). Where the control-function condition fails the amended verdict is rarely given (7 of 96 runs under the heteroskedastic error on the laws outside the class), so its reliability there rests on few runs, and its cost is high: the check cannot tell a formula that misses structure from a failure of its own condition.

**The check on the Engel curves of ENIGH 2022** (`experiments/phase15_enigh.py`, [`experiments/phase15/enigh_check.md`](experiments/phase15/enigh_check.md); computed after the results above were read, not pre-specified). The deviation is computed for the 24 selections of the method of §12.11 (eight shares, three samples) and for those of the larger candidate set, with log expenditure as the regressor and log household wages as the instrument; it is not clustered by sampling unit, which the point value does not depend on. Of the method's 8 concordant verdicts, 5 have a deviation of at most 0.10: food at home in all three samples, and communications and public transport for households with children. Three do not: food away from home on all households and on households without children, and clothing on households without children, with deviations of 0.12 to 0.17. For food at home on all households the deviation is 0.026 for the method's formula and 0.031 for the formula of opposite curvature that the larger candidate set selects: both pass, and the check, which is about the function, does not choose between the two forms.

### 12.15 A fourth evaluation: the amended verdict at a larger sample and with an intermediate instrument (Phase 16)

§12.14 tests the amended verdict at one sample size, $n = 2000$, with strong instruments. It leaves three questions: whether the rule holds with four times the sample, whether its cost under a heteroskedastic error (26 of 33 right verdicts withheld in §12.14) falls with the sample, and what the amended verdict does with an instrument of intermediate strength. This evaluation answers them on new samples. Its specification is the docstring of `experiments/phase16.py`, committed and pushed before the first search was run (commit `50135b9`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used.

**The method, the check and the rule** are those of §12.14, unchanged, the threshold 0.10 included: the front of one plain search per run with the eleven templates, the same selection and the same report, and the amended verdict, concordant if the report says concordant and the control-function deviation of the selected formula is at most 0.10.

**The laws** are the sixteen of §12.14 (`experiments/phase15/laws.json`): the twelve outside the class and the four textbook laws. They are not new; the samples are. No law is added or dropped.

**The runs.** Seeds 400 to 405, which no earlier experiment used.

| Cell | Design | $n$ | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|---|
| `strong8` | D1 | 8,000 | holds | 16 × 6 | 96 |
| `het8` | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | 8,000 | fails | 16 × 6 | 96 |
| `medium2` | D1 with the first-stage coefficient 0.3 (`pi = 0.3`), the intermediate instrument of §12.13 | 2,000 | holds | 16 × 6 | 96 |
| `medium8` | the same | 8,000 | holds | 16 × 6 | 96 |
| All | | | | | 384 (288 on laws outside the class, 96 on textbook laws) |

**Primary outcome**, for the laws outside the class: among the runs concordant under the amended verdict, the share whose selected function is within 0.2 sd of the law, pooled over the four cells, next to the same share under the report alone.

**Secondary outcomes**: the same by cell and for the textbook laws; the cost (runs concordant under the report alone and within 0.2 that the amended verdict withholds) by cell; the number of runs in which the amended verdict is given, by cell; the method against the cross-validated sieve.

**Expectations written down beforehand.**

1. Pooled over the four cells, at least 95% of the runs concordant under the amended verdict are within 0.2 sd.
2. `strong8`: the amended verdict keeps at least 80% of the report's concordant runs that are within 0.2 (in §12.14, at $n = 2000$, 38 of 41).
3. `het8`: the cost does not go away with the sample, since the deviation that the failed condition produces is not sampling noise: the amended verdict keeps fewer than half of the report's concordant runs within 0.2.
4. `medium2`: the report is seldom concordant (in §12.13, 4 of 110 runs), so the amended verdict is given in fewer than 10% of runs. `medium8`: it is given more often than in `medium2`. Its accuracy in these two cells is not predicted beyond expectation 1.
5. Textbook laws: the amended verdict keeps at least 90% of the report's concordant runs in `strong8` and fewer in `het8`.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase16/`: `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase16.py --part run`; `analysis.jsonl` (per run, with the fields of `phase15/analysis.jsonl`: the verdict of the report, the first-stage $F$, the errors of the method and of the sieve curve, and the deviation with its Wald statistic), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase16/summary.md`](experiments/phase16/summary.md); all 384 runs finished, none excluded). On the laws outside the class the report alone calls 96 of 288 runs concordant, and 70 of them (73%) are within 0.2 sd of the law. The amended verdict calls 53 concordant, and 50 of them (94%) are within 0.2. The check withholds 23 of the 26 wrong positive verdicts and 20 of the 70 right ones, 19 of the 20 under the heteroskedastic error. **The first expectation failed, by one run**: 50 of 53 is 94%, and 95% needed 51. The other four held.

**Primary outcome.** Laws outside the class:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 288 | 96 | 22/96 (23%) | 70/96 (73%) | 53 | 20/53 (38%) | 50/53 (94%) | 20 | 23 |
| Cell strong8 | 72 | 46 | 13/46 (28%) | 32/46 (70%) | 33 | 13/33 (39%) | 31/33 (94%) | 1 | 12 |
| Cell het8 | 72 | 36 | 9/36 (25%) | 26/36 (72%) | 7 | 7/7 (100%) | 7/7 (100%) | 19 | 10 |
| Cell medium2 | 72 | 2 | 0/2 (0%) | 2/2 (100%) | 2 | 0/2 (0%) | 2/2 (100%) | 0 | 0 |
| Cell medium8 | 72 | 12 | 0/12 (0%) | 10/12 (83%) | 11 | 0/11 (0%) | 10/11 (91%) | 0 | 1 |

By law (four cells pooled):

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 24 | 9 | 1/9 (11%) | 7/9 (78%) | 4 | 1/4 (25%) | 4/4 (100%) | 3 | 2 |
| fastwave | 24 | 14 | 0/14 (0%) | 13/14 (93%) | 8 | 0/8 (0%) | 7/8 (88%) | 6 | 0 |
| ratiowave | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| twokinks | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 1 |
| wave_025a | 24 | 12 | 11/12 (92%) | 12/12 (100%) | 12 | 11/12 (92%) | 12/12 (100%) | 0 | 0 |
| wave_025b | 24 | 13 | 7/13 (54%) | 13/13 (100%) | 11 | 5/11 (45%) | 11/11 (100%) | 2 | 0 |
| wave_050a | 24 | 11 | 3/11 (27%) | 11/11 (100%) | 10 | 3/10 (30%) | 10/10 (100%) | 1 | 0 |
| wave_050b | 24 | 11 | 0/11 (0%) | 11/11 (100%) | 5 | 0/5 (0%) | 5/5 (100%) | 6 | 0 |
| wave_100a | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| wave_100b | 24 | 9 | 0/9 (0%) | 1/9 (11%) | 0 | – | – | 1 | 8 |
| wave_150a | 24 | 5 | 0/5 (0%) | 2/5 (40%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 2 |
| wave_150b | 24 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

- The 3 wrong verdicts that the amendment leaves are on three laws: `twokinks` and `wave_150a` in `strong8` (errors of 0.21 and 0.23 sd) and `fastwave` in `medium8` (0.20). Their deviations are 0.04 to 0.08 (computed from `analysis.jsonl`; the summary does not list the runs).
- Four times the sample does not make the report alone reliable on these laws: in `strong8` 14 of its 46 positive verdicts are farther than 0.2 sd from the law. The check withholds 12 of the 14 and 1 of the 32 right ones.
- Under the heteroskedastic error the cost does not fall with the sample: the check withholds 19 of the 26 right verdicts of `het8` (26 of 33 in §12.14 at $n = 2000$), and all 10 wrong ones.
- With the intermediate instrument the report is seldom concordant, in 2 of 72 runs at $n = 2000$ and 12 of 72 at $n = 8000$, and the check changes one of those 14 verdicts, a wrong one that it withholds. None of the 12 right verdicts of these two cells is within 0.1 sd of the law.
- The 53 runs concordant under the amended verdict come from 8 of the 12 laws.

**Secondary outcomes.** The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 96 | 50 | 50/50 (100%) | 50/50 (100%) | 36 | 36/36 (100%) | 36/36 (100%) | 14 | 0 |
| Cell strong8 | 24 | 20 | 20/20 (100%) | 20/20 (100%) | 20 | 20/20 (100%) | 20/20 (100%) | 0 | 0 |
| Cell het8 | 24 | 21 | 21/21 (100%) | 21/21 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 14 | 0 |
| Cell medium2 | 24 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) | 0 | 0 |
| Cell medium8 | 24 | 8 | 8/8 (100%) | 8/8 (100%) | 8 | 8/8 (100%) | 8/8 (100%) | 0 | 0 |

- On the textbook laws every concordant run, under either verdict, is within 0.1 sd of the law. Outside `het8` the check withholds none of 29 concordant runs. In `het8` it withholds 14 of 21, and in all 21 the selected formula has the form of the law; 6 of the 7 that it keeps are on the power law (the last two counts are computed from `analysis.jsonl`).

First-stage $F$ and the method against the cross-validated sieve curve, laws outside the class:

| Cell | N | Median first-stage F | Method closer than sieve | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| All | 288 | 222 | 137/288 (48%) | 0.444 | 0.265 | 0.270 |
| Cell strong8 | 72 | 413 | 23/72 (32%) | 0.00294 | 0.157 | 0.152 |
| Cell het8 | 72 | 413 | 35/72 (49%) | 0.906 | 0.193 | 0.238 |
| Cell medium2 | 72 | 16 | 45/72 (62%) | 0.0444 | 0.338 | 0.461 |
| Cell medium8 | 72 | 36 | 34/72 (47%) | 0.724 | 0.316 | 0.320 |

- Pooled, neither is ahead: the method is the closer in 137 of 288 runs (48%, p = 0.44). The cells differ: in `strong8` the sieve is the closer in 49 of 72 runs (p = 0.003), and in `medium2` the method is, in 45 of 72 (p = 0.04). On the textbook laws the method is the closer in 85 of 96 runs (computed from `analysis.jsonl`; the summary has this comparison for the laws outside the class only).

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| 1. Laws outside the class, four cells pooled: at least 95% of the runs concordant under the amended verdict within 0.2 sd | 50 of 53 (94%) | failed, by one run |
| 2. `strong8`: at least 80% of the report's concordant runs within 0.2 kept | 31 of 32 (97%) | held |
| 3. `het8`: fewer than half of the report's concordant runs within 0.2 kept | 7 of 26 (27%) | held |
| 4. `medium2`: the amended verdict given in fewer than 10% of runs; more often in `medium8` | 2 of 72 (3%); 11 of 72 (15%) | held |
| 5. Textbook laws: at least 90% of the report's concordant runs kept in `strong8`, fewer in `het8` | 20 of 20 (100%); 7 of 21 (33%) | held |

**The two evaluations of the amended verdict together.** The sum is made after both results were read and is not a pre-specified outcome. On the laws outside the class, over §12.14 and this section, the amended verdict is concordant in 154 runs (101 and 53), of which 148 (98 and 50) are within 0.2 sd of the law, where the report alone is concordant in 297 runs with 225 within 0.2. The check withholds 66 of the 72 wrong positive verdicts and 77 of the 225 right ones, 69 of the 77 in the three cells in which its condition fails (26 and 24 in §12.14, 19 here). The rate that the two evaluations support for the amended verdict is the pooled one, about 19 in 20, and not the 97% of §12.14 alone. Both are rates on the same twelve laws; on the thirty-two new laws of §12.16 the share is 301 of 347 (87%).

**Other thresholds**, read after the results and not pre-specified (computed from `analysis.jsonl`): at 0.05, 0.15 and 0.20 the amended verdict would be given in 13, 61 and 71 of the 288 runs on the laws outside the class, of which 12, 54 and 56 are within 0.2 sd.

**What this evaluation does not show.** The laws are those of §12.14, so the two evaluations of the amended verdict share their twelve laws outside the class, and the runs are clustered in them. The threshold is the one value chosen on the earlier runs. There is one regressor, and the check is defined for one regressor only. With the intermediate instrument the amended verdict is given in 13 of 144 runs on the laws outside the class, so its accuracy there rests on few runs; a weak instrument and dependent data were not tried. §12.16 tests the rule on laws that neither evaluation used.

### 12.16 A fifth evaluation: the amended verdict on thirty-two new laws, against four baselines (Phase 17)

§12.14 and §12.15 test the amended verdict on the same twelve laws outside the class, eight of them from one family, against one nonparametric baseline, with one candidate set and one search per run. This evaluation asks what they leave open: whether the rate at which the amended verdict is right holds on laws of other kinds that played no part in any earlier evaluation, by law and not only by run; how the selected formula compares with a penalized sieve, a kernel estimator and a control-function regression; what the other candidate sets and a repetition of the search change outside the formula class; and how often the selected formula comes with no positive verdict. Its specification is the docstring of `experiments/phase17.py`, committed and pushed with the laws before the first search was run (commit `eac0cc4`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used. Two studies specified in the same commit follow the results: the size of the test behind the report, and the sensitivity of the output to three tuning constants. A third, on the use of the output in the ENIGH application, was not pre-specified and is at the end.

**The method, the check and the rule** are those of §12.14, unchanged, the threshold 0.10 included: the front of one plain search per run with the eleven templates, the same selection and the same report, and the amended verdict, concordant if the report says concordant and the control-function deviation of the selected formula is at most 0.10.

**The laws.** Thirty-two laws that no tree of the search can represent, drawn once by `phase17.py --part laws` with the generator seed 20261220 and no screening (`experiments/phase17/laws.json`), eight from each of four families, each built on an operator that the search does not have. With $t = \log x$:

| Family | Form | Laws |
|---|---|---|
| `wave` | $a\,t + \sum_{k=1}^{3} \lambda\, b_k \sin(0.8\,k\,t + \varphi_k)$ | two for each $\lambda$ in 0.25, 0.5, 1 and 1.5; the family of §12.13 and §12.14, with new draws |
| `step` | $a\,t + b_1 \arctan(s_1 (t - c_1)) + b_2 \arctan(s_2 (t - c_2))$ | eight; smooth steps in $\log x$ |
| `level` | $a \sqrt{x} + b \arctan(s\,(x - c))$ | eight; a step in $x$, not in $\log x$ |
| `bump` | $a\,t + b \cos(\omega t + \varphi) / (1 + (t - c)^2)$ | eight; a local oscillation |

The four textbook laws (log, power, kink, saturation) are run as well, to measure what the check costs where the form of the law is among the candidates. In the records the drawn laws carry the prefix `p17_`.

**The runs.** Seeds 500 to 504, which no earlier experiment used.

| Cell | Design | $n$ | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|---|
| `strong` | D1 | 2,000 | holds | 36 × 5 | 180 |
| `D9` | D9, nonlinear confounding | 2,000 | holds, with a nonlinear control function | 36 × 5 | 180 |
| `D7` | D7, a uniform instrument and Student-$t(5)$ shocks | 2,000 | holds; not used for the check before | 36 × 5 | 180 |
| `D8` | D8, the first stage in $Z^2$ and not in $Z$ | 2,000 | holds; not used for the check before | 36 × 5 | 180 |
| `het` | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | 2,000 | fails | 36 × 5 | 180 |
| `D2` | D2, a heteroskedastic first stage | 2,000 | fails | 36 × 5 | 180 |
| `strong8` | D1 | 8,000 | holds; not used for these laws before | 36 × 5 | 180 |
| All | | | | | 1,260 (1,120 on laws outside the class, 140 on textbook laws) |

Every run of `strong` on a law outside the class is searched and scored a second time on the same sample (160 runs, `grid = rep` in the records), which makes 1,420 runs. In `strong` and `D9`, for the laws outside the class, a second front is searched by distilling the cross-validated sieve curve, as in §12.11 (320 runs), so that four candidate sets can be compared: (c) the plain front with the templates, which is the method; (b) the templates alone; (e) the distilled front with the templates; (a) the four sources pooled. The report and the amended verdict stay those of (c).

**The baselines**, computed on the sample of each run: the cross-validated sieve 2SLS curve of every earlier evaluation; the penalized sieve of §12.13; kernel IV (Singh, Sahani and Gretton 2019), with its sample split and tuning grid as coded; and a control-function spline regression, the outcome on a spline with eight columns in $\log x$ and a spline with five columns in the first-stage residual. The last assumes the control-function condition, which the method does not, and is consistent only under it.

**Primary outcomes**, for the laws outside the class. P1: among the runs concordant under the amended verdict, pooled over the seven cells, the share whose selected function is within 0.2 sd of the law, next to the same share under the report alone. P2: the same by law, the mean over the laws that have at least one amended positive verdict of each law's share within 0.2, every law counting once.

**Secondary outcomes**: the table of verdicts against errors, with the share of runs in which an amended verdict is given; P1 by cell, by family and by law, and within 0.1; the cost (runs concordant under the report alone and within 0.2 that the check withholds) by cell; the same for the textbook laws; the stricter verdict over the whole accepted set (§12.12) with the check; the method against each baseline in the sample, on a fresh sample and for the derivative, by run and by law; the candidate sets against one another and the smallest error among the candidates of (c); and what the second search changes.

**Expectations written down beforehand.**

1. P1: at least 90% of the amended positive verdicts are within 0.2 sd, against 85% or less under the report alone.
2. P2: the mean over laws is at least 85%.
3. Where the condition holds (`strong`, `D9`, `D7`, `D8`, `strong8`) the check keeps at least 80% of the report's positive verdicts that are within 0.2; in `het` and `D2` it keeps fewer than 60%.
4. An amended positive verdict is given in fewer than half of the runs.
5. Against the cross-validated sieve at $n = 2000$ neither estimate has a clear advantage (the method is the closer in between 40% and 60% of the runs pooled over the six cells); at $n = 8000$ the sieve is the closer in a majority of runs. The penalized sieve is closer than the method in at least half of the runs at $n = 2000$. No prediction for kernel IV or for the control-function spline.
6. Textbook laws: the check keeps at least 90% of the report's positive verdicts where the condition holds.
7. Second search: the two selected functions are within 0.1 sd of each other in at least 70% of the runs, although the two formulas have the same form in fewer than half; the amended verdict is the same in at least 80%.

No prediction was made for the candidate sets or for the whole-set verdict. Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase17/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase17.py --part run`; `analysis.jsonl` (per run: the verdict of the report, the first-stage $F$, the deviation with its Wald statistic, and the errors of the method, of the four baselines, of the other candidate sets and of the best candidate, in the sample, on a fresh sample and for the derivative), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase17/summary.md`](experiments/phase17/summary.md); all 1,420 runs finished, none excluded). On the laws outside the class the report alone calls 637 of 1,120 runs concordant, and 420 of them (66%) are within 0.2 sd of the law. The amended verdict calls 347 concordant, and 301 of them (87%) are within 0.2. The check withholds 171 of the 217 wrong positive verdicts and 119 of the 420 right ones. **Both primary expectations failed**: 301 of 347 is 87%, where at least 90% was expected, and the mean over laws is 71.7%, where at least 85% was expected. The first part of the seventh expectation failed as well; the other four expectations and the other two parts of the seventh held.

**Primary outcomes.** Laws outside the class, P1 and by cell:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All (P1) | 1120 | 637 | 178/637 (28%) | 420/637 (66%) | 347 | 147/347 (42%) | 301/347 (87%) | 119 | 171 |
| Cell strong | 160 | 95 | 27/95 (28%) | 68/95 (72%) | 64 | 27/64 (42%) | 58/64 (91%) | 10 | 21 |
| Cell D9 | 160 | 87 | 24/87 (28%) | 53/87 (61%) | 48 | 23/48 (48%) | 42/48 (88%) | 11 | 28 |
| Cell D7 | 160 | 57 | 13/57 (23%) | 34/57 (60%) | 39 | 13/39 (33%) | 30/39 (77%) | 4 | 14 |
| Cell D8 | 160 | 96 | 26/96 (27%) | 64/96 (67%) | 74 | 26/74 (35%) | 60/74 (81%) | 4 | 18 |
| Cell het | 160 | 94 | 20/94 (21%) | 57/94 (61%) | 13 | 6/13 (46%) | 12/13 (92%) | 45 | 36 |
| Cell D2 | 160 | 107 | 31/107 (29%) | 69/107 (64%) | 34 | 15/34 (44%) | 33/34 (97%) | 36 | 37 |
| Cell strong8 | 160 | 101 | 37/101 (37%) | 75/101 (74%) | 75 | 37/75 (49%) | 66/75 (88%) | 9 | 17 |

P2: 29 of the 32 laws have at least one amended positive verdict, and the mean over these laws of the share within 0.2 is 71.7%. For 15 of them every amended positive verdict is within 0.2; 14 have at least one that is farther, and for 5 of those none is within 0.2 (the last two counts of laws, 15 and 5, are computed from `analysis.jsonl`; the summary prints 29 and 14).

By family:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Family wave | 280 | 180 | 88/180 (49%) | 150/180 (83%) | 100 | 66/100 (66%) | 97/100 (97%) | 53 | 27 |
| Family step | 280 | 118 | 43/118 (36%) | 71/118 (60%) | 58 | 36/58 (62%) | 55/58 (95%) | 16 | 44 |
| Family level | 280 | 123 | 23/123 (19%) | 83/123 (67%) | 64 | 22/64 (34%) | 55/64 (86%) | 28 | 31 |
| Family bump | 280 | 216 | 24/216 (11%) | 116/216 (54%) | 125 | 23/125 (18%) | 94/125 (75%) | 22 | 69 |

By law (seven cells pooled, 35 runs each):

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| p17_wave_025a | 35 | 29 | 0/29 (0%) | 29/29 (100%) | 14 | 0/14 (0%) | 14/14 (100%) | 15 | 0 |
| p17_wave_025b | 35 | 29 | 28/29 (97%) | 29/29 (100%) | 25 | 25/25 (100%) | 25/25 (100%) | 4 | 0 |
| p17_wave_050a | 35 | 31 | 26/31 (84%) | 31/31 (100%) | 21 | 17/21 (81%) | 21/21 (100%) | 10 | 0 |
| p17_wave_050b | 35 | 34 | 34/34 (100%) | 34/34 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 10 | 0 |
| p17_wave_100a | 35 | 10 | 0/10 (0%) | 5/10 (50%) | 3 | 0/3 (0%) | 1/3 (33%) | 4 | 3 |
| p17_wave_100b | 35 | 13 | 0/13 (0%) | 2/13 (15%) | 1 | 0/1 (0%) | 0/1 (0%) | 2 | 10 |
| p17_wave_150a | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 0 | – | – | 1 | 10 |
| p17_wave_150b | 35 | 23 | 0/23 (0%) | 19/23 (83%) | 12 | 0/12 (0%) | 12/12 (100%) | 7 | 4 |
| p17_step_1 | 35 | 18 | 0/18 (0%) | 7/18 (39%) | 6 | 0/6 (0%) | 5/6 (83%) | 2 | 10 |
| p17_step_2 | 35 | 17 | 0/17 (0%) | 0/17 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 16 |
| p17_step_3 | 35 | 6 | 0/6 (0%) | 0/6 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 5 |
| p17_step_4 | 35 | 35 | 27/35 (77%) | 35/35 (100%) | 25 | 20/25 (80%) | 25/25 (100%) | 10 | 0 |
| p17_step_5 | 35 | 6 | 0/6 (0%) | 1/6 (17%) | 0 | – | – | 1 | 5 |
| p17_step_6 | 35 | 10 | 0/10 (0%) | 2/10 (20%) | 0 | – | – | 2 | 8 |
| p17_step_7 | 35 | 24 | 16/24 (67%) | 24/24 (100%) | 24 | 16/24 (67%) | 24/24 (100%) | 0 | 0 |
| p17_step_8 | 35 | 2 | 0/2 (0%) | 2/2 (100%) | 1 | 0/1 (0%) | 1/1 (100%) | 1 | 0 |
| p17_level_1 | 35 | 22 | 14/22 (64%) | 20/22 (91%) | 22 | 14/22 (64%) | 20/22 (91%) | 0 | 0 |
| p17_level_2 | 35 | 20 | 6/20 (30%) | 19/20 (95%) | 11 | 6/11 (55%) | 11/11 (100%) | 8 | 1 |
| p17_level_3 | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 2 | 0/2 (0%) | 1/2 (50%) | 0 | 9 |
| p17_level_4 | 35 | 26 | 1/26 (4%) | 22/26 (85%) | 20 | 1/20 (5%) | 18/20 (90%) | 4 | 2 |
| p17_level_5 | 35 | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 0/1 (0%) | 1/1 (100%) | 0 | 3 |
| p17_level_6 | 35 | 11 | 0/11 (0%) | 2/11 (18%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 8 |
| p17_level_7 | 35 | 8 | 0/8 (0%) | 2/8 (25%) | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 3 |
| p17_level_8 | 35 | 21 | 2/21 (10%) | 16/21 (76%) | 2 | 1/2 (50%) | 2/2 (100%) | 14 | 5 |
| p17_bump_1 | 35 | 22 | 1/22 (5%) | 2/22 (9%) | 2 | 1/2 (50%) | 2/2 (100%) | 0 | 20 |
| p17_bump_2 | 35 | 25 | 0/25 (0%) | 0/25 (0%) | 6 | 0/6 (0%) | 0/6 (0%) | 0 | 19 |
| p17_bump_3 | 35 | 29 | 8/29 (28%) | 28/29 (97%) | 23 | 8/23 (35%) | 23/23 (100%) | 5 | 1 |
| p17_bump_4 | 35 | 20 | 8/20 (40%) | 17/20 (85%) | 14 | 8/14 (57%) | 13/14 (93%) | 4 | 2 |
| p17_bump_5 | 35 | 27 | 7/27 (26%) | 27/27 (100%) | 22 | 6/22 (27%) | 22/22 (100%) | 5 | 0 |
| p17_bump_6 | 35 | 34 | 0/34 (0%) | 34/34 (100%) | 29 | 0/29 (0%) | 29/29 (100%) | 5 | 0 |
| p17_bump_7 | 35 | 31 | 0/31 (0%) | 0/31 (0%) | 21 | 0/21 (0%) | 0/21 (0%) | 0 | 10 |
| p17_bump_8 | 35 | 28 | 0/28 (0%) | 8/28 (29%) | 8 | 0/8 (0%) | 5/8 (62%) | 3 | 17 |

- Read after the results: 21 of the 46 wrong amended verdicts are on one law, `p17_bump_7`, a multiple of $\log x$ plus a local oscillation, on which all 21 amended positive verdicts are farther than 0.2 sd. `p17_bump_2` has 6 more, and no other law more than 3 (counted over the rows of `analysis.jsonl`). The errors of the 46 are between 0.2003 and 0.48 sd. Without `p17_bump_7` the count would be 301 of 326; it is not an outcome, since a user does not know whether the law at hand is of that kind.
- 44 of the 46 wrong amended verdicts are in the five cells where the control-function condition holds (6, 6, 9, 14 and 9 in `strong`, `D9`, `D7`, `D8` and `strong8`), where the amended verdict is right in 256 of 300 runs (85%). The two designs that were new for the check have the lowest shares: 30 of 39 in `D7` and 60 of 74 in `D8`.
- The families differ: 97 of 100 for the waves and 55 of 58 for the smooth steps, 55 of 64 for the step in $x$ and 94 of 125 for the local oscillation.
- The report alone is right in 420 of 637 positive verdicts (66%), fewer than in any earlier evaluation (161 of 200, 155 of 201 and 70 of 96 in §12.13 to §12.15).

**Secondary outcomes.** Verdicts against errors, laws outside the class, seven cells pooled (the summary has the same table for each cell):

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 347/1120 (31%) | 147 | 154 | 46 |
| Positive, withheld by the check | 290/1120 (26%) | 31 | 88 | 171 |
| Discordant | 334/1120 (30%) | 18 | 88 | 228 |
| Rejected | 149/1120 (13%) | 13 | 27 | 109 |
| All | 1120/1120 (100%) | 209 | 357 | 554 |

- An amended positive verdict is given in 347 of 1,120 runs (31%). The selected function is within 0.2 sd of the law in 566 runs (51%): in 301 of the 347 with an amended positive verdict and in 265 of the 773 without one (34%). The verdict separates the runs, and its absence is not a sign of failure.
- The cost: where the condition holds the check keeps 256 of the 294 positive verdicts of the report that are within 0.2 (87%), and where it fails 45 of 126 (36%).
- The stricter verdict over the whole accepted set is positive in 291 of the 637 concordant runs, 208 of them within 0.2 (71%); with the check, in 174, of which 156 within 0.2 (90%).

The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 140 | 88 | 82/88 (93%) | 83/88 (94%) | 81 | 78/81 (96%) | 78/81 (96%) | 5 | 2 |
| Cell strong | 20 | 14 | 12/14 (86%) | 12/14 (86%) | 14 | 12/14 (86%) | 12/14 (86%) | 0 | 0 |
| Cell D9 | 20 | 14 | 13/14 (93%) | 13/14 (93%) | 14 | 13/14 (93%) | 13/14 (93%) | 0 | 0 |
| Cell D7 | 20 | 10 | 10/10 (100%) | 10/10 (100%) | 10 | 10/10 (100%) | 10/10 (100%) | 0 | 0 |
| Cell D8 | 20 | 9 | 9/9 (100%) | 9/9 (100%) | 9 | 9/9 (100%) | 9/9 (100%) | 0 | 0 |
| Cell het | 20 | 13 | 10/13 (77%) | 11/13 (85%) | 6 | 6/6 (100%) | 6/6 (100%) | 5 | 2 |
| Cell D2 | 20 | 12 | 12/12 (100%) | 12/12 (100%) | 12 | 12/12 (100%) | 12/12 (100%) | 0 | 0 |
| Cell strong8 | 20 | 16 | 16/16 (100%) | 16/16 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 0 | 0 |

- In the five cells where the condition holds the check keeps all 63 positive verdicts of the report. It withholds 7 of 88, all under the heteroskedastic error. Three of the 81 amended positive verdicts are farther than 0.2 sd: the kink law in `strong` (two runs) and `D9`, with errors of 0.200, 0.202 and 0.209 (computed from `analysis.jsonl`).

The method against the four baselines, laws outside the class, error in the sample (the summary has every cell, the errors on a fresh sample and those of the derivative):

| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | Median: method | baseline | 90th percentile: method | baseline |
|---|---|---|---|---|---|---|---|---|---|
| n = 2,000, six cells | 960 | cross-validated sieve | 463/960 (48%) | 0.287 | 14 of 32 | 0.204 | 0.212 | 0.629 | 0.541 |
| n = 2,000, six cells | 960 | penalized sieve | 442/960 (46%) | 0.0155 | 11 of 32 | 0.204 | 0.210 | 0.629 | 0.557 |
| n = 2,000, six cells | 960 | kernel IV | 797/960 (83%) | 7.55e-101 | 29 of 32 | 0.204 | 0.403 | 0.629 | 1.358 |
| n = 2,000, six cells | 960 | control-function spline (assumes the condition) | 185/960 (19%) | 1.94e-86 | 0 of 32 | 0.204 | 0.122 | 0.629 | 0.285 |
| n = 8,000, cell strong8 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 7 of 32 | 0.164 | 0.141 | 0.615 | 0.380 |
| n = 8,000, cell strong8 | 160 | penalized sieve | 53/160 (33%) | 2.36e-05 | 10 of 32 | 0.164 | 0.131 | 0.615 | 0.287 |
| n = 8,000, cell strong8 | 160 | kernel IV | 122/160 (76%) | 1.8e-11 | 25 of 32 | 0.164 | 0.283 | 0.615 | 0.891 |
| n = 8,000, cell strong8 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.164 | 0.053 | 0.615 | 0.240 |

- Against the cross-validated sieve at $n = 2000$ neither is ahead: the method is the closer in 463 of 960 runs (48%) and for 14 of the 32 laws. The penalized sieve is closer than the method in 518 of 960 runs (54%). The cells differ: the method is the closer in 121 of 160 runs against the cross-validated sieve in `D7` and in 112 of 160 against the penalized sieve in `D8`, and the cross-validated sieve is the closer in 92 of 160 runs in `strong` and in 116 in `D9`. The upper tail is the method's weakness: its 90th percentile is 0.63, against 0.54 and 0.56 for the two sieves.
- At $n = 8000$ both sieves are closer than the method, in 114 and 107 of 160 runs.
- Kernel IV, with its default tuning, is farther from the law than the method in 797 of 960 runs at $n = 2000$. This describes that estimator at these sample sizes; the comparison with nonparametric IV is the one with the sieves.
- Where its condition holds, the control-function spline is far closer than everything else: the method is the closer in 5 of 640 runs at $n = 2000$ (`strong`, `D9`, `D7`, `D8`) and in 2 of 160 at $n = 8000$. Where the condition fails the method is the closer in 180 of 320 runs (107 in `het`, 73 in `D2`).
- For the derivative the cross-validated sieve is the closer in 635 of 960 runs at $n = 2000$, and the method is closer than the penalized sieve in 547 of 960.
- The sign tests treat the runs of a law as independent and are not corrected for their number.

The candidate sets, laws outside the class, cells `strong` and `D9`:

| Set | N | Method (c) closer | Set closer | Same error | Median error: (c) | set | Median on a fresh sample: (c) | set |
|---|---|---|---|---|---|---|---|---|
| (b) templates alone | 320 | 162 | 67 | 91 | 0.191 | 0.242 | 0.195 | 0.247 |
| (e) distilled + templates | 320 | 105 | 120 | 95 | 0.191 | 0.184 | 0.195 | 0.194 |
| (a) four sources | 320 | 57 | 110 | 153 | 0.191 | 0.175 | 0.195 | 0.186 |

- The method's set gives a smaller error than the templates alone and a slightly larger one than the distilled front with the templates and than the four sources pooled, which selects a closer function in 110 runs and a farther one in 57. Outside the class, on these laws, the pool that §12.11 set aside is slightly the better set. No prediction had been made.
- Over all cells the smallest error among the candidates of (c) has a median of 0.163, against 0.197 for the selected formula; the best candidate is within 0.2 in 673 of 1,120 runs and the selected formula in 566.

The second search, laws outside the class, cell `strong`: in the 160 pairs of searches on the same sample the two selected formulas have the same form in 59 (37%); the two selected functions are within 0.1 sd of each other in 103 (64%) and within 0.2 in 124 (78%); the verdict of the report is the same in 123 (77%) and the amended verdict in 148 (92%), positive in both in 56, in one in 12 and in neither in 92. In 16 pairs one of the two selected functions is within 0.2 sd of the law and the other is not.

First-stage $F$ by cell:

| Cell | N | Median first-stage F |
|---|---|---|
| Cell strong | 160 | 165 |
| Cell D9 | 160 | 165 |
| Cell D7 | 160 | 101 |
| Cell D8 | 160 | 160 |
| Cell het | 160 | 165 |
| Cell D2 | 160 | 146 |
| Cell strong8 | 160 | 425 |

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| 1. P1: at least 90% of the amended positive verdicts within 0.2 sd; 85% or less under the report alone | 301 of 347 (87%); 420 of 637 (66%) | failed in its first part; the ceiling for the report alone held |
| 2. P2: the mean over laws at least 85% | 71.7% over 29 laws | failed |
| 3. The check keeps at least 80% of the report's positive verdicts within 0.2 where the condition holds, fewer than 60% where it fails | 256 of 294 (87%); 45 of 126 (36%) | held |
| 4. An amended positive verdict in fewer than half of the runs | 347 of 1,120 (31%) | held |
| 5. Against the cross-validated sieve at $n = 2000$, the method closer in 40% to 60% of runs; at $n = 8000$ the sieve closer in a majority; the penalized sieve closer in at least half at $n = 2000$ | 463 of 960 (48%); 114 of 160; 518 of 960 (54%) | held |
| 6. Textbook laws: at least 90% of the report's positive verdicts kept where the condition holds | 63 of 63 | held |
| 7. Second search: the two functions within 0.1 sd in at least 70% of pairs; the same form in fewer than half; the same amended verdict in at least 80% | 103 of 160 (64%); 59 of 160 (37%); 148 of 160 (92%) | failed in its first part; the other two held |

**Other thresholds**, read after the results and not pre-specified (computed from `analysis.jsonl`): at 0.05, 0.15 and 0.20 the amended verdict would be given in 117, 471 and 553 of the 1,120 runs on the laws outside the class, of which 111, 368 and 394 are within 0.2 sd (95%, 78% and 71%).

**The size of the test behind the report** (`experiments/phase17_size.py`, [`experiments/phase17/size.md`](experiments/phase17/size.md); its design is the docstring of the script, committed with the specification of the evaluation). The formula confidence set keeps a form when its $S$ statistic, the minimum over the constants of an Anderson–Rubin statistic, is below the 95% point of a chi-square with $K$ degrees of freedom. The statistic as run has two guards that the theory does not have: an envelope on the values of the formula and a winsorization of the residuals inside the weight (the cap); §12.12 shows that the verdicts depend on them. This study measures the rejection rate of the true form, apart from any search: the form is that of the law, the constants are fitted as in the report, on 500 samples for each of the four textbook laws in each of eight designs (16,000 samples, seeds 700000 and above), with both guards, each alone and neither. The table is in percent of 2,000 samples per design; a rate of 5% has a standard error of 0.5 points.

| Samples | N | K | AR: both | cap | envelope | neither | S: both | cap | envelope | neither |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.9 | 1.9 | 1.9 | 1.9 |
| het | 2000 | 13 | 7.4 | 7.4 | 3.6 | 3.6 | 3.0 | 3.0 | 1.8 | 1.8 |
| D2 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 1.9 | 1.9 |
| D5 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.3 | 1.3 | 1.1 | 1.1 |
| D7 | 2000 | 13 | 4.5 | 4.5 | 4.2 | 4.2 | 1.1 | 1.1 | 0.9 | 0.9 |
| D9 | 2000 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 2.9 | 2.9 | 2.2 | 2.2 |
| D1, n = 8,000 | 2000 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 2.5 | 2.5 | 2.5 | 2.4 |
| D7, n = 8,000 | 2000 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 3.8 | 3.8 | 2.8 | 2.7 |

- At the true constants (AR, nominal 5%) the statistic as run rejects in 4.4% to 5.0% of samples in D1 at both sample sizes, in D2 and under the weak instrument of D5, with or without the guards.
- The envelope changes no rate by more than 0.1 points. The cap raises the rate where the residuals are heteroskedastic or heavy-tailed: to 7.4% from 3.6% under the heteroskedastic error, to 6.0% from 5.6% in D9, and to 6.6% from 5.2% in D7 at $n = 8000$.
- The statistic that the report uses ($S$) leaves the true form out of the confidence set in 0.9% to 3.8% of samples in every design and variant, below the nominal 5%.
- This is a statement about the true form of four laws in eight designs. It says nothing about the forms that are not the law, which is where the guards change the verdicts.

**Three tuning constants** (`experiments/phase17_sensitivity.py`, [`experiments/phase17/sensitivity.md`](experiments/phase17/sensitivity.md); its design is the docstring of the script, committed with the specification; no expectation was written down, and it is a description and not a test). The saved plain fronts of the 320 runs of `strong` and `D9` on the laws outside the class are scored again, with no search, with one constant changed at a time: the number of instruments $K$ (7 and 26 in place of 13), the weight $w$ of the structure term (0, 0.25 and 1 in place of 0.5) and the bound $C$ on the constants (5 and 20 in place of 10). The default is computed again by the same script.

| Variant | Runs | K | Median error | Within 0.2 | Within 0.1 | Report positive | of which within 0.2 | Amended positive | of which within 0.2 | Selected function within 0.1 of the default's |
|---|---|---|---|---|---|---|---|---|---|---|
| default | 320 | 13 | 0.191 | 171 | 58 | 182 | 121 | 112 | 100 | 320 |
| K = 7 | 320 | 7 | 0.198 | 163 | 60 | 186 | 125 | 112 | 100 | 282 |
| K = 26 | 320 | 26 | 0.186 | 172 | 62 | 163 | 108 | 102 | 90 | 268 |
| w = 0 | 320 | 13 | 0.188 | 176 | 65 | 181 | 121 | 112 | 99 | 280 |
| w = 0.25 | 320 | 13 | 0.188 | 174 | 61 | 182 | 122 | 111 | 99 | 300 |
| w = 1 | 320 | 13 | 0.195 | 167 | 55 | 174 | 113 | 103 | 91 | 300 |
| C = 5 | 320 | 13 | 0.203 | 159 | 60 | 180 | 116 | 108 | 96 | 285 |
| C = 20 | 320 | 13 | 0.188 | 170 | 58 | 190 | 128 | 114 | 101 | 312 |

- The default row reproduces the counts of the evaluation in those two cells (182 positive verdicts of the report, 112 amended, 100 of them within 0.2).
- The aggregates move little: over the seven variants the median error is between 0.186 and 0.203, the selected function is within 0.2 sd of the law in 159 to 176 runs, the amended verdict is given in 102 to 114 runs, and 88% to 89% of the amended verdicts are within 0.2.
- The selection in a given run moves more: the selected function is within 0.1 sd of the one selected at the default in 268 to 312 of the 320 runs, and the number of instruments changes it most often (in 38 runs at $K = 7$ and in 52 at $K = 26$).

**What this evaluation does not show.** The threshold is the one value chosen on the earlier runs. There is one regressor, and the check is defined for one regressor only. The runs are clustered in 32 laws, and the rate depends on which laws are drawn: for one law the amended verdict is wrong in all 21 runs in which it is given. The evaluation of the verdict has no weak or intermediate instrument (the median first-stage $F$ is at least 101 in every cell) and no dependent data. The candidate sets are compared in two cells, and the second search is made in one.

**What the output is used for: functionals of the Engel curve of food at home, ENIGH 2022** (`experiments/phase17_enigh.py`, [`experiments/phase17/enigh_use.md`](experiments/phase17/enigh_use.md); specified in the docstring of the script after the earlier results of the application had been seen, so it is not pre-specified). In §12.11 two candidate sets select formulas of opposite curvature for this curve, and the form is not pinned down. An Engel curve is estimated for other things: the budget share at given levels of expenditure, how it differs between poorer and richer households, and the expenditure elasticity of the category. This study computes those functionals and asks how far they depend on the form. There are four samples: all 32,007 households of the application, and three compositions among them, households of two members without minors (4,774), of three with one minor (3,834) and of four with two (3,724); those of five with three minors are 1,185, fewer than the 1,500 that the design requires, and are not used. Each is run without weights (U) and with the survey's expansion factors (W) in the moments, in the quantiles of expenditure and in the bootstrap; the search and the reduced-form check are not weighted. The candidates are those of the method: for all households the saved plain front of §12.9, and for each composition one new plain search. The unweighted run on all households reproduces the saved selection of §12.11 exactly (the same formula, verdict and $S$ statistic).

| Sample | Weighting | n | K | Selected formula (source) | S (critical) | Verdict | Forms in the set | Check deviation (unweighted) | Verdict after the check | Working–Leser S | Quadratic S | Sieve J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | U | 32007 | 32 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` (plain) | 38.9 (46.2) | concordant | 1 of 18 | 0.026 | concordant | 70.5 (rejected) | 54.2 (rejected) | 7 |
| S0 | W | 32007 | 32 | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` (plain) | 41.3 (46.2) | concordant | 2 of 18 | 0.029 | concordant | 62.1 (rejected) | 60.0 (rejected) | 8 |
| c2k0 | U | 4774 | 17 | `2.068 - log(x0)` (plain) | 33.4 (27.6) | rejected | 2 of 18 | 0.042 | rejected | 38.8 (rejected) | 21.3 | 6 |
| c2k0 | W | 4774 | 17 | `2.07 - log(x0)` (plain) | 37.2 (27.6) | rejected | 1 of 18 | 0.042 | rejected | 37.6 (rejected) | 24.5 | 4 |
| c3k1 | U | 3834 | 16 | `(0.6064*0.7793**x0*x0)**x0` (plain) | 11.9 (26.3) | concordant | 8 of 18 | 0.059 | concordant | 23.0 | 18.1 | 4 |
| c3k1 | W | 3834 | 16 | `(0.6148*0.7779**x0*x0)**x0` (plain) | 20.3 (26.3) | concordant | 8 of 18 | 0.058 | concordant | 24.1 | 23.9 | 10 |
| c4k2 | U | 3724 | 16 | `Max(0.1212, -0.5778*x0 + 2.116*log(x0))` (plain) | 10.4 (26.3) | concordant | 5 of 17 | 0.000 | concordant | 27.7 (rejected) | 20.6 | 4 |
| c4k2 | W | 3724 | 16 | `1.476 - 0.1903*x0` (plain+templates) | 24.1 (26.3) | discordant | 8 of 17 | 0.000 | discordant | 24.1 | 24.0 | 8 |

- The functionals are the share at the 25th, 50th and 75th percentiles of expenditure, the difference between the last and the first, the elasticity $1 + f'(t)/f(t)$ at the same percentiles, with $t$ log expenditure and $f$ the share, and the sign of $f''$ at the median. They are computed for the selected formula, with the 2.5th and 97.5th percentiles of a bootstrap over sampling units (200 replications) that refits its constants and is conditional on the selected form; for every form of the formula confidence set at the constants that minimize its $S$ statistic, as a range; and for the Working–Leser line, the quadratic and the sieve curve.
- On all households, unweighted, the selected formula gives a share of 0.361 at median expenditure (interval 0.359 to 0.364) and an elasticity of 0.495 (0.478 to 0.514). The confidence set holds that form alone, so the range over the accepted forms carries no information about agreement across forms there. With the weights the set has two forms, and the range is 0.363 to 0.366 for the share and 0.469 to 0.490 for the elasticity.
- The set has more than one form in 6 of the 8 cells. Among those, the widest range of the elasticity at the median over the accepted forms is 0.277 to 0.459 (three members and one minor, weighted), and the widest of the share at the median is 0.364 to 0.387 (four members and two minors, weighted). Accepted forms with both signs of $f''$ at the median occur in 3 cells: the share and the elasticity at the median are determined more closely than the curvature.
- The sign of $f''$ at the median differs among the point estimators whose $f''$ is not zero in 4 of the 8 cells. Across the point estimators (the selected formula, Working–Leser, the quadratic, the sieve and, on all households, the formula of the larger candidate set) the share at the median differs by at most 0.086 and the elasticity at the median by up to 3.9; both extremes come from the weighted sieve curve in the two smaller samples, whose elasticity is $-3.46$ and $1.50$.
- With the weights the selected form is the same in 3 of the 4 samples and the verdict in 3. The $S$ test rejects the Working–Leser form in 5 of the 8 cells and the quadratic in 2.
- For the households of two the selected formula is rejected by its own $S$ test under both weightings, and the verdict is "rejected". The amended verdict is concordant in 5 of the 8 cells; the deviation of the check is at most 0.059 in all 8, so the check withholds none.


## 13. Code

For referees and replicators, [REPLICATION.md](REPLICATION.md) has the exact software versions (`replication/requirements-frozen.txt`, the Julia manifest), the data provenance with checksums, the measured runtime of every step, the seeds and what reproduces exactly, a table-to-script map for every result in §12, and the scripts that rerun the whole chain.

```
src/symiv/
  dgp/            laws and designs D1-D6 and D9 (§8.1, §8.2)
  criteria/       instrument bases, Nystrom features, the criterion ||A'r||^2 / n (§6.2)
  gmm.py          GMM refit with bounded constants; Hansen's J with the pilot robust weight (pilot_weight) or the
                  candidate's own two-step weight (§6.3)
  selection.py    MMSC selection over the Pareto front (defaults: pilot robust weight, structure term 0.5);
                  least-squares selection for plain SR (§6.3)
  recovery.py     form recovery, with the constants of a law counted on its tree, and SRBench's SymPy check (§8.1)
  metrics.py      function, extrapolation and elasticity errors; implied constants (§8.1)
  diagnostics.py  success / search failure / statistical failure (§7)
  identification.py  after selection: first-stage F, AR intervals, the formula confidence set and a verdict (§6.4)
  reduced_form.py    a reduced-form check of the selected formula under a control-function condition: the deviation and
                  its Wald statistic; one regressor (§6.4, §12.14)
  templates.py    a fixed library of 11 economic shapes, scored as candidates like any formula (§11, §12.6)
  search.py       PySR wrappers; the loss is julia/moment_loss.jl (§6.6)
  baselines/      Phase 3: fixed_form (oracle and wrong-form IV), npiv (sieve 2SLS, KIV), deepiv (torch),
                  library_iv, distill (NPIV -> PySR), control_function (template SR), srit (SRIT-style)
experiments/
  smoke_pysr.py   one end-to-end run, plain PySR vs. symbolic IV
  phase2.py       Phase 2 Monte Carlo (resumable); phase2_report.py writes phase2/summary.md
  phase3.py       Phase 3 baselines (resumable, shardable); phase3_report.py writes phase3/summary.md
  phase4.py       Phase 4 searches: saves every Pareto front (grids breadth, nscale, nomax, cf, headline; resumable, shardable)
  phase4_analysis.py  selection rules and metrics on the saved fronts (pure Python, parallel); --separation for §7
  phase4_report.py    phase4/summary.md and figures (matplotlib, light and dark)
  phase5_inference.py Phase 5: inference after selection on fresh samples (Theorem 1 (iii)); reuses the Phase 4 fronts
  phase5_split.py     Phase 5: candidates from one sample, selection on another (Corollary 2.3)
  phase5_identification.py  Phase 5: the identification diagnostic on every Phase 4 breadth run (Proposition 5)
  phase5_discrete.py  Phase 5: a four-constant formula against four moments in D4 (Proposition 4); writes phase5/discrete.md
  phase5_report.py    phase5/summary.md
  phase6_simulated.py Phase 6: demand with a cost shifter (D6) and backward-bending labour supply (§8.2): search, analysis, report
  phase6_ak.py        Phase 6: the Angrist–Krueger stress test on the 1980 census extract (§8.3)
  phase6_engel.py     Phase 6: Engel curves on the FES 1995 extract, 7 shares x 3 subsamples; --synthetic runs a self-test (§8.3)
  phase7_budget.py    Before the paper: a larger search budget and the template library on the 3-constant and threshold laws (§12.6)
  phase8_commonscale.py  Phase 8: five versions of the selection statistic on the saved Phase 4 fronts (§12.7)
  phase8_hetero.py    Phase 8: the same comparison under conditionally heteroskedastic errors: search, analysis, report (§12.7)
  phase8_sandwich.py  Phase 8: the estimated weight against its limit on the 360 runs of the heteroskedastic design, no searches (§12.7)
  phase9.py           Phase 9: the method as presented on the main grid, across instrument strengths and on held-out laws and designs: search, analysis, report (§12.8)
  phase10_enigh.py    Phase 10: Engel curves on ENIGH 2022, 8 shares x 3 subsamples, clustered by primary sampling unit; --holdout runs the half-sample check (§12.9)
  phase10_oj.py       Phase 10: the shape of demand for orange juice at Dominick's, 11 products x 2 sets of controls, clustered by week (§12.9)
  phase11_checks.py   Phase 11: the ENIGH figure and the checks of the tests and of the selection on the saved searches of Phase 10 (§12.10)
  phase11_arms.py     Phase 11: five candidate sets under the final rule on the saved searches of Phase 9; Wilson intervals (§12.10)
  phase11_calibrated.py  Phase 11: a simulation calibrated to the ENIGH food-at-home sample: the S tests (part A) and the whole method (part B) (§12.10)
  phase11_rerun.py    Phase 11: Phases 2 and 3 again with every front saved and both selection rules; phase11_rerun_report.py writes phase11/rerun.md (§12.10)
  phase11_oj.py       Phase 11: the orange-juice application again with every front and scored candidate saved; both BIC terms (§12.10)
  phase12.py          Phase 12: the confirmatory evaluation, specified before its data: --part laws (the random laws), search, compute (six candidate sets on each saved search), report (§12.11)
  phase12_report.py   Phase 12: the tables of phase12/summary.md (called by phase12.py --part report)
  phase12_inference.py  Phase 12: the selected formula estimated on an independent sample, right or wrong; --report writes phase12/inference.md (§12.11)
  phase12_oracle.py   Phase 12: coverage of the same intervals for the law's own form; writes phase12/oracle.md (§12.11)
  phase12_tables.py   Phase 12: writes the rows of the paper's confirmatory tables into paper/sections/confirmatory.tex, and phase12/facts.json
  phase12_enigh.py    Phase 12: ENIGH food at home across numbers of instruments and household sizes, on the saved candidates (§12.11)
  phase12_apps.py     Phase 12: the applications selected again with the plain front and the templates from the saved searches: --part run, report (§12.11)
  phase12_ak.py       Phase 12: the Angrist–Krueger stress test again with one new plain search and the templates (§12.11)
  phase13_decomp.py   Phase 13: the three outcomes of the confirmatory evaluation kept apart, counted from phase12/arms.jsonl; writes phase13/decomp.md (§12.12)
  phase13_band.py     Phase 13: a uniform band around the sieve-2SLS curve of every one-regressor run of Phase 12: --variant cv, Jplus2 or J10; --report writes phase13/band.md (§12.12)
  phase13_untrimmed.py  Phase 13: the report of Phase 12 with the distance between formulas computed without trimming; --report writes phase13/untrimmed.md (§12.12)
  phase13_selfcheck.py  Phase 13: the S-minimizing fit of the selected form and the fit the selection scored, against the report's reference function; --report writes phase13/selfcheck.md (§12.12)
  phase13_poolreport.py  Phase 13: the identification report computed for the pool on the one-regressor runs of Phase 12; --report writes phase13/poolreport.md (§12.12)
  phase13_plainsr.py  Phase 13: the formula PySR itself picks from its squared-error front, scored against the law on the 748 runs of Phase 12; writes phase13/plainsr.md (§12.12)
  phase13_formulaband.py  Phase 13: the envelope of the formula confidence set as a band for the function; --report writes phase13/formulaband.md (§12.12)
  phase13_weight.py   Phase 13: recovery of the form at other weights of the structure term, recounted from phase12/arms.jsonl; writes phase13/weight.md (§12.12)
  phase13_reruns.py   Phase 13: the plain search of 152 runs of Phase 12 repeated three times and scored as the method; --report writes phase13/reruns.md (§12.12)
  phase13_fullset.py  Phase 13: the verdict of the report over the whole accepted set (every accepted constant of every accepted form, sampled; a grid benchmark for two constants); --report writes phase13/fullset.md (§12.12)
  phase13_conditions.py  Phase 13: conditions of the theory on the runs (--part conditions), the report with the unguarded S statistic (--part unguarded), the rates by law; --report writes phase13/conditions.md (§12.12)
  phase13_guards.py   Phase 13: each guard of the S statistic removed alone on 12 runs; writes phase13/guards.md (§12.12)
  phase13_union.py    Phase 13: the fronts of the four searches of the 152 runs pooled and scored once as the method; --report writes phase13/union.md (§12.12)
  phase14.py          Phase 14: the second evaluation, specified in its docstring before its data: --part laws (the laws), run (708 searches and their scoring), analyse, report; --part count prints the design (§12.13)
  phase14_tables.py   Phase 14: writes the tables of the laws, paper/sections/second-laws.tex and second-newlaws.tex, from phase14/laws.json, and the three tables of the results from phase14/analysis.jsonl
  phase15.py          Phase 15: the third evaluation, specified in its docstring before its data: --part laws (the laws), run (512 searches and their scoring), analyse (the reduced-form check and the errors), report; --part count prints the design (§12.14)
  phase15_tables.py   Phase 15: writes the table of the laws and the table of the results, paper/sections/third-laws.tex and third-results.tex, from phase15/laws.json and phase15/analysis.jsonl
  phase15_exploration.py  Phase 15: the reduced-form check on the saved one-regressor runs of Phases 12 and 14, on which the rule was chosen; exploratory; writes phase15/exploration.jsonl and exploration.md (§12.14)
  phase15_enigh.py    Phase 15: the reduced-form check on the 24 ENIGH selections of phase12/apps_enigh.jsonl; not pre-specified; writes phase15/enigh_check.json and enigh_check.md (§12.14)
  phase16.py          Phase 16: the fourth evaluation, specified in its docstring before its data: --part run (384 searches and their scoring, on the laws of phase15/laws.json), analyse (the reduced-form check and the errors), report; --part count prints the design (§12.15)
  phase16_tables.py   Phase 16: writes the table of the results, paper/sections/fourth-results.tex, from phase16/analysis.jsonl
  phase17.py          Phase 17: the fifth evaluation, specified in its docstring before its data: --part laws (the 32 laws), run (1,420 searches and their scoring, 320 of them with a distilled front), analyse (the reduced-form check, four baselines, the other candidate sets, the whole-set verdict), report; --part count prints the design (§12.16)
  phase17_size.py     Phase 17: the rejection rate of the true form by the statistic of the report, with each guard removed, on 16,000 samples; --part run, report; writes phase17/size.jsonl and size.md (§12.16)
  phase17_sensitivity.py  Phase 17: the saved fronts of 320 runs scored again with K, w or C changed; --part run, report; writes phase17/sensitivity.jsonl and sensitivity.md (§12.16)
  phase17_enigh.py    Phase 17: functionals of the food-at-home Engel curve on ENIGH 2022 across the accepted forms, with survey weights and by household composition; not pre-specified; --part search, analyse, report; writes phase17/enigh_use.json and enigh_use.md (§12.16)
  phase17_tables.py   Phase 17: writes the tables of the laws and of the results, paper/sections/fifth-*.tex, from phase17/laws.json, analysis.jsonl, size.md, sensitivity.md and enigh_use.md
  fetch_data.py       downloads the four public application files into data/ (§8.3)
  phase2/ ... phase17/  one JSON record per run, and summary.md; phase12/DECISION.md is the rule that names the method
tests/            pytest; `pytest -m julia` runs the PySR tests, `pytest -m slow` the DeepIV test
THEORY.md         Phase 5: assumptions, theorems and proofs (§7)
lean/             Lean 4 + Mathlib formalization of the deterministic content of the theory: one file per result (except Lemma 2, Corollary 1.1 and Lemma 4(b), and Proposition 1.2 and Lemma 5, which are not machine-checked; §7) under SymbolicIV/, FORMALIZATION_PLAN.md, REPORT.md (the 7 GB build cache under lean/.lake is git-ignored)
data/             third-party application data, downloaded by fetch_data.py and git-ignored: ak91.dta, engel95.csv, enigh2022.csv, orangejuice_yx.csv (§8.3)
paper/            the working paper in two documents that refer to each other: main.tex (the paper) and supplement.tex
                  (numbered with an S), with preamble.tex, sections/*.tex, references.bib; build.cmd / build.sh build
                  main.pdf and supplement.pdf; SUBMISSION.md has the SSRN, MPRA and Zenodo steps; LICENSE.md (CC BY 4.0)
replication/      frozen Python and Julia environments, checksums of every result file, clear_results.py, run_all.cmd / .sh
REPLICATION.md    the replication guide; LICENSE (MIT), CITATION.cff and .zenodo.json at the root
```

**Setup** (tested with Python 3.12, PySR 2.6.0, SymbolicRegression.jl 2.5.1, Julia 1.11.9, Windows 11):

```
python -m venv .venv
.venv\Scripts\activate            # Windows; elsewhere: source .venv/bin/activate
pip install -e ".[search,dev]"   # add "deep" for DeepIV (torch; CPU wheel: --index-url https://download.pytorch.org/whl/cpu)
python -c "import pysr"           # first run installs Julia and SymbolicRegression.jl (several minutes)
pytest                            # pure-Python tests, seconds
pytest -m julia                   # PySR integration, about a minute
python experiments/smoke_pysr.py --design D1 --law power --n 2000
python experiments/phase2.py --part main          # about 2 hours; then --part sensitivity (about 45 min)
python experiments/phase2_report.py
python experiments/phase3.py --shard 0 --of 2     # and --shard 1 --of 2 in parallel, each with
                                                  # PYTHON_JULIACALL_THREADS=4; about 4 hours of wall time
python experiments/phase3_report.py
python experiments/phase4.py --grid breadth nscale nomax cf --shard 0 --of 2   # and --shard 1 --of 2 in parallel,
                                                  # each with PYTHON_JULIACALL_THREADS=4; about 6 hours of wall time
python experiments/phase4_analysis.py --workers 8               # about 3 h 20 min for all 1,098 fronts
python experiments/phase4_analysis.py --separation --workers 8  # about 25 minutes
python experiments/phase4_report.py
python experiments/phase5_inference.py --workers 8  # about 5 minutes; then phase5_split.py (4 minutes) and phase5_report.py
python experiments/phase5_identification.py --workers 8; python experiments/phase5_report.py           # about 40 minutes
python experiments/phase6_simulated.py --part search; then --part analyze --workers 8; --part report   # about 1.5 hours
python experiments/fetch_data.py                  # ak91.dta and engel95.csv into data/ (needs ".[apps]")
python experiments/phase6_ak.py; python experiments/phase6_engel.py --data data/engel95.csv            # about 45 minutes
python experiments/phase4.py --grid headline      # the paper's cells to 50 seeds: about 8 hours; then phase4_analysis.py,
                                                  # phase4_report.py, phase5_identification.py, phase5_report.py
python experiments/phase7_budget.py --part search; then --part analyze --workers 8; --part report      # about 6.5 hours
python experiments/phase8_commonscale.py --workers 8; then --report                                    # about 1 h 45 min
python experiments/phase8_hetero.py --part search; then --part analyze --workers 8; --part report      # about 3 h 40 min
python experiments/phase8_sandwich.py             # about 1 minute; no searches, regenerates the data of the 360 runs from their seeds
python experiments/phase9.py --part search; then --part analyze --workers 8; --part report             # about 9 hours
python experiments/phase12.py --part laws; then --part search                                          # 748 searches, about 4 h 40 min
python experiments/phase12.py --part compute --workers 6; then --part report                           # about 14 hours summed over the runs
python experiments/phase12_inference.py --workers 6; then --report; python experiments/phase12_oracle.py   # minutes
python experiments/phase12_enigh.py                                                                    # about 1 h 20 min; no searches
python experiments/phase12_apps.py --part run --workers 5; then --part report                          # about 1 h 40 min; no searches
python experiments/phase12_ak.py                                                                       # about 12 minutes; one search
python experiments/phase12_tables.py                                                                   # seconds; rewrites the table rows of the paper
python experiments/phase13_decomp.py                                                                   # seconds; a count over phase12/arms.jsonl
python experiments/phase13_band.py --workers 3; then --variant Jplus2 --workers 2; --variant J10 --workers 2; --report   # about a minute each; no searches
python experiments/phase13_untrimmed.py --workers 2; then --report                                     # 51 minutes; no searches
python experiments/phase13_selfcheck.py --workers 2; then --report                                     # minutes; no searches
python experiments/phase13_poolreport.py --workers 2; then --report                                    # about 1 h 50 min; no searches
python experiments/phase13_plainsr.py                                                                  # about 2 minutes; no searches
python experiments/phase13_formulaband.py --workers 2; then --report                                   # about 1 hour; no searches
python experiments/phase13_weight.py                                                                   # seconds; a recount from phase12/arms.jsonl
python experiments/phase13_reruns.py --workers 2; then --report                                        # 456 searches, 3.2 hours
python experiments/phase13_fullset.py --workers 2; then --report                                       # 1 h 38 min; no searches
python experiments/phase13_conditions.py --part conditions --workers 2; then --part unguarded --workers 2; --report   # 2.5 minutes and 1 hour; no searches
python experiments/phase13_guards.py                                                                   # about 10 minutes; no searches; after --part unguarded
python experiments/phase13_union.py --workers 2; then --report                                         # about 1 h 10 min; no searches; after phase13_reruns.py
python experiments/phase14.py --part laws                                                              # 27 minutes with 4 workers; seeded, gives the committed laws.json
python experiments/phase14.py --part run --workers 3; then --part analyse --workers 3; --part report   # 708 searches; times in REPLICATION.md §3.3
python experiments/phase14_tables.py                                                                   # seconds; writes the two tables of the laws of the paper
python experiments/phase15.py --part laws                                                              # seconds; seeded, gives the committed laws.json
python experiments/phase15.py --part run --workers 3                                                   # 512 searches, 3 h 34 min
python experiments/phase15.py --part analyse --workers 3; then --part report                           # 14 seconds; no searches
python experiments/phase15_tables.py                                                                   # seconds; writes the tables of the laws and of the results of the paper
python experiments/phase15_exploration.py --workers 3                                                  # 57 seconds; no searches; reads the records of phase12/ and phase14/
python experiments/phase15_enigh.py                                                                    # 28 seconds; no searches; needs data/enigh2022.csv and phase12/apps_enigh.jsonl
python experiments/phase16.py --part run --workers 3                                                   # 384 searches, 4 h 18 min; needs phase15/laws.json
python experiments/phase16.py --part analyse --workers 3; then --part report                           # 47 seconds; no searches
python experiments/phase16_tables.py                                                                   # seconds; writes the table of the results of the paper
python experiments/phase17.py --part laws                                                              # seconds; seeded, gives the committed laws.json
python experiments/phase17.py --part run --workers 3                                                   # 1,420 runs (1,740 searches), 15.0 h
python experiments/phase17.py --part analyse --workers 3; then --part report                           # 8 h 23 min; no searches
python experiments/phase17_size.py --part run --workers 1; then --part report                          # 8 h 23 min; no searches; reads no record
python experiments/phase17_sensitivity.py --part run --workers 3; then --part report                   # 1 h 30 min; no searches; reads phase17/runs.jsonl
python experiments/phase17_enigh.py --part search; then --part analyse; --part report                  # 4 min (three searches) and 33 min; needs data/enigh2022.csv, phase10/enigh.json and phase12/apps_enigh.jsonl
python experiments/phase17_tables.py                                                                   # seconds; writes the tables of the fifth evaluation of the paper
```

The times are measured with 8 workers on the machine described in REPLICATION.md §3 (those of `phase12*.py`, `phase13*.py`, `phase14*.py`, `phase15*.py`, `phase16*.py` and `phase17*.py` with the workers shown), which has every step's time, including the applications and checks of §12.9 and §12.10, which are not listed here. The scripts of §12.1 and §12.2 (`phase2.py`, `phase3.py`) pin the selection rule those experiments were run with, the two-step statistic with BIC and no structure term, so that rerunning them reproduces their tables; every later script uses the defaults of `symiv.selection`.

Phase 4 runs for longer than a terminal session should be trusted with. On Windows, start each search as a detached process with logs, e.g. `Start-Process .venv\Scripts\python.exe -ArgumentList "-u","experiments\phase4.py",... -WindowStyle Hidden -RedirectStandardOutput experiments\phase4\logs\search-0.out.log -RedirectStandardError experiments\phase4\logs\search-0.err.log`; elsewhere use `nohup ... &`. Every script skips finished runs, so an interrupted job resumes where it stopped. `logs/` is git-ignored.

If the Julia install fails with `GitError ... could not find repository at ...\.julia\registries\General`, the user-wide Julia registry is corrupt. Move that folder **outside** `registries/` (Julia reads every folder in it) and rerun; a fresh registry is downloaded.

**Usage:**

```python
from symiv import diagnose, gmm_criterion, select_mmsc, simulate
from symiv.search import fit_symbolic_iv, pareto_front

s = simulate("D1", "power", n=2000, seed=0)       # y, X, Z; s.law is the truth
crit = gmm_criterion(s.Z)                          # or mmr_criterion(s.Z)
model = fit_symbolic_iv(s.X, s.y, crit, niterations=40, maxsize=15)
exprs, complexities = pareto_front(model)
best = select_mmsc(exprs, s.X, s.y, crit, complexities=complexities).best
print(best.fitted_expr, diagnose(best, s.law, s.X, s.y, crit).outcome)
```

---

## References

**Nonparametric IV and conditional moments**
- Newey, W. & Powell, J. (2003). Instrumental variable estimation of nonparametric models. *Econometrica*. https://doi.org/10.1111/1468-0262.00459
- Hall, P. & Horowitz, J. (2005). Nonparametric methods for inference in the presence of instrumental variables. *Annals of Statistics*. https://doi.org/10.1214/009053605000000714
- Blundell, R., Chen, X. & Kristensen, D. (2007). Semi-nonparametric IV estimation of shape-invariant Engel curves. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2007.00808.x
- Chen, X. & Pouzo, D. (2012). Estimation of nonparametric conditional moment models with possibly nonsmooth generalized residuals. *Econometrica*. https://doi.org/10.3982/ecta7888
- Ai, C. & Chen, X. (2003). Efficient estimation of models with conditional moment restrictions containing unknown functions. *Econometrica*. https://doi.org/10.1111/1468-0262.00470
- Chen, X. & Christensen, T. (2018). Optimal sup-norm rates and uniform inference on nonlinear functionals of nonparametric IV regression. *Quantitative Economics* 9(1). https://doi.org/10.3982/QE722
- Chen, X. (2007). Large sample sieve estimation of semi-nonparametric models. *Handbook of Econometrics* 6B. https://doi.org/10.1016/S1573-4412(07)06076-X
- Domínguez, M. & Lobato, I. (2004). Consistent estimation of models defined by conditional moment restrictions. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2004.00545.x
- Newey, W., Powell, J. & Vella, F. (1999). Nonparametric estimation of triangular simultaneous equations models. *Econometrica*. https://doi.org/10.1111/1468-0262.00037
- Horowitz, J. (2006). Testing a parametric model against a nonparametric alternative with identification through instrumental variables. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2006.00670.x
- Chetverikov, D. & Wilhelm, D. (2017). Nonparametric instrumental variable estimation under monotonicity. *Econometrica*. https://doi.org/10.3982/ECTA13639
- Chernozhukov, V. & Hansen, C. (2005). An IV model of quantile treatment effects. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2005.00570.x

**Identification and weak identification**
- D'Haultfœuille, X. (2011). On the completeness condition in nonparametric instrumental problems. *Econometric Theory*. https://doi.org/10.1017/s0266466610000368
- Canay, I., Santos, A. & Shaikh, A. (2013). On the testability of identification in some nonparametric models with endogeneity. *Econometrica*. https://doi.org/10.3982/ECTA10851
- Freyberger, J. & Horowitz, J. (2015). Identification and shape restrictions in nonparametric instrumental variables estimation. *Journal of Econometrics*. https://doi.org/10.1016/j.jeconom.2015.06.020
- Staiger, D. & Stock, J. (1997). Instrumental variables regression with weak instruments. *Econometrica*. https://doi.org/10.2307/2171753
- Bound, J., Jaeger, D. & Baker, R. (1995). Problems with instrumental variables estimation when the correlation between the instruments and the endogenous explanatory variable is weak. *JASA*. https://doi.org/10.1080/01621459.1995.10476536
- Stock, J. & Wright, J. (2000). GMM with weak identification. *Econometrica*. https://doi.org/10.1111/1468-0262.00151
- Andrews, D. W. K. & Cheng, X. (2012). Estimation and inference with weak, semi-strong, and strong identification. *Econometrica*. https://doi.org/10.3982/ECTA9456

**GMM: model selection, misspecification, extremum estimation**
- Newey, W. & McFadden, D. (1994). Large sample estimation and hypothesis testing. *Handbook of Econometrics* 4. https://doi.org/10.1016/S1573-4412(05)80005-4
- Andrews, D. W. K. (1999). Consistent moment selection procedures for generalized method of moments estimation. *Econometrica*. https://doi.org/10.1111/1468-0262.00036
- Andrews, D. W. K. & Lu, B. (2001). Consistent model and moment selection procedures for GMM estimation with application to dynamic panel data models. *Journal of Econometrics*. https://doi.org/10.1016/S0304-4076(00)00077-4
- Hong, H., Preston, B. & Shum, M. (2003). Generalized empirical likelihood-based model selection criteria for moment condition models. *Econometric Theory*. https://doi.org/10.1017/S0266466603196028
- Hall, A. & Inoue, A. (2003). The large sample behaviour of the generalized method of moments estimator in misspecified models. *Journal of Econometrics*. https://doi.org/10.1016/S0304-4076(03)00089-7

**High-dimensional and sparse IV**
- Gautier, E. & Rose, C. High-dimensional instrumental variables regression and confidence sets. https://arxiv.org/abs/1105.2454
- Fan, J. & Liao, Y. (2014). Endogeneity in high dimensions. *Annals of Statistics*. https://doi.org/10.1214/13-AOS1202
- Lin, W., Feng, R. & Li, H. (2015). Regularization methods for high-dimensional instrumental variables regression with an application to genetical genomics. *JASA*. https://doi.org/10.1080/01621459.2014.908125
- Caner, M. (2009). Lasso-type GMM estimator. *Econometric Theory*. https://doi.org/10.1017/S0266466608090099

**ML for IV**
- Hartford, J. et al. (2017). Deep IV. *ICML*. https://proceedings.mlr.press/v70/hartford17a.html
- Lewis, G. & Syrgkanis, V. (2018). Adversarial generalized method of moments. https://arxiv.org/abs/1803.07164
- Singh, R., Sahani, M. & Gretton, A. (2019). Kernel instrumental variable regression. *NeurIPS*. https://arxiv.org/abs/1906.00232
- Bennett, A., Kallus, N. & Schnabel, T. (2019). Deep generalized method of moments for IV analysis. *NeurIPS*. https://arxiv.org/abs/1905.12495
- Dikkala, N. et al. (2020). Minimax estimation of conditional moment models. *NeurIPS*. https://arxiv.org/abs/2006.07201
- Zhang, R. et al. (2020). Instrumental variable regression via kernel maximum moment loss. https://arxiv.org/abs/2010.07684
- Xu, L. et al. (2021). Learning deep features in instrumental variable regression. *ICLR*. https://arxiv.org/abs/2010.07154

**Symbolic regression**
- Schmidt, M. & Lipson, H. (2009). Distilling free-form natural laws from experimental data. *Science*. https://doi.org/10.1126/science.1165893
- Brunton, S., Proctor, J. & Kutz, J. N. (2016). Sparse identification of nonlinear dynamical systems (SINDy). *PNAS*. https://doi.org/10.1073/pnas.1517384113
- Udrescu, S.-M. & Tegmark, M. (2020). AI Feynman. *Science Advances*. https://doi.org/10.1126/sciadv.aay2631
- Cranmer, M. et al. (2020). Discovering symbolic models from deep learning with inductive biases. *NeurIPS*. https://arxiv.org/abs/2006.11287
- Petersen, B. et al. (2021). Deep symbolic regression. *ICLR*. https://arxiv.org/abs/1912.04871
- La Cava, W. et al. (2021). Contemporary symbolic regression methods and their relative performance (SRBench). https://arxiv.org/abs/2107.14351
- Cranmer, M. (2023). Interpretable machine learning for science with PySR and SymbolicRegression.jl. https://arxiv.org/abs/2305.01582
- Kronberger, G. et al. (2022). Shape-constrained symbolic regression. *Evolutionary Computation*. https://arxiv.org/abs/2103.15624
- Cornelio, C. et al. (2023). AI-Descartes. *Nature Communications*. https://www.nature.com/articles/s41467-023-37236-y
- Cory-Wright, R. et al. (2024). AI Hilbert. *Nature Communications*. https://www.nature.com/articles/s41467-024-50074-w
- Russeil, E. et al. (2024). Multi-view symbolic regression. https://arxiv.org/abs/2402.04298
- Balla, J. et al. (2025). AI-assisted discovery of quantitative and formal models in social science. *Humanities and Social Sciences Communications*. https://doi.org/10.1057/s41599-025-04405-x
- Camps-Valls, G. et al. (2023). Discovering causal relations and equations from data. *Physics Reports*. https://doi.org/10.1016/j.physrep.2023.10.005

**Inference after selection**
- Leeb, H. & Pötscher, B. (2005). Model selection and inference: facts and fiction. *Econometric Theory*. https://doi.org/10.1017/S0266466605050036
- Berk, R. et al. (2013). Valid post-selection inference. *Annals of Statistics*. https://doi.org/10.1214/12-aos1077
- Belloni, A., Chen, D., Chernozhukov, V. & Hansen, C. (2012). Sparse models and methods for optimal instruments. *Econometrica*. https://doi.org/10.3982/ecta9626
- Chernozhukov, V. et al. (2018). Double/debiased machine learning. *Econometrics Journal*. https://doi.org/10.1111/ectj.12097

**Applications and test environments**
- Angrist, J. & Krueger, A. (1991). Does compulsory school attendance affect schooling and earnings? *QJE*. https://doi.org/10.2307/2937954
- Banks, J., Blundell, R. & Lewbel, A. (1997). Quadratic Engel curves and consumer demand. *Review of Economics and Statistics*. https://doi.org/10.1162/003465397557015
- Blundell, R., Horowitz, J. & Parey, M. (2012). Measuring the price responsiveness of gasoline demand: economic shape restrictions and nonparametric demand estimation. *Quantitative Economics*. https://doi.org/10.3982/QE91
- Hausman, J. & Newey, W. (1995). Nonparametric estimation of exact consumers surplus and deadweight loss. *Econometrica*. https://doi.org/10.2307/2171777
- Kaplan, G. & Violante, G. (2010). How much consumption insurance beyond self-insurance? *AEJ: Macroeconomics*. https://www.aeaweb.org/articles?id=10.1257%2Fmac.2.4.53
- Halvorsen, E., Holter, H., Ozkan, S. & Storesletten, K. (2024). Dissecting idiosyncratic earnings risk. *JEEA*. https://academic.oup.com/jeea/article-abstract/22/2/617/7251473

**Neighbouring IV, causal SR and system identification**
- Kuang, S. & Lin, X. (2026). Instrumental variables system identification with $L^p$ consistency. *Proceedings of Machine Learning Research*, 331. https://arxiv.org/abs/2511.09024
- Kacprzyk, K. et al. (2024). ODE discovery for longitudinal heterogeneous treatment effects inference. *ICLR*. https://arxiv.org/abs/2403.10766
- Yan, B., Yang, G., Wang, J. & Lu, D. Causally constrained symbolic regression for mining interpretable functions from observational data. SSRN 6879831. https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6879831
- Zeiringer, T., Garnier, H. & Horn, M. (2026). Instrumental variable framework for nonlinear continuous-time system identification. *J. Franklin Institute*, 363(7), 108619. https://doi.org/10.1016/j.jfranklin.2026.108619
- Li, R., Feng, Q. & Cui, Y. (2026). Causally guided symbolic regression for basin-scale water balance change in the China–Mongolia arid region. *J. Hydrology: Regional Studies*, 65, 103355. https://doi.org/10.1016/j.ejrh.2026.103355
