# Referee report: Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity

## 1. Summary of the claims

- The paper combines squared-error symbolic regression and textbook templates with instrumental-variable GMM refitting and penalized model selection.
- It establishes pointwise consistency in a finite, compact formula class under restricted identification, candidate coverage and sufficiently accurate optimization.
- An Anderson–Rubin (AR) inversion yields a candidate-relative confidence set; agreement between representative fits is used to classify the selected formula as concordant, discordant or rejected.
- Simulations suggest improvements in structural-function estimation over one sieve IV baseline, but frequent failure to recover the true functional form and substantial dependence on candidate generation.
- Household expenditure, demand and schooling applications illustrate the limitations of form discovery; the principal empirical claim is rejection of two pooled Engel-curve specifications.

## 2. Major concerns

### M1. The central inference claim does not have the same object as the operational diagnostic

**Location:** Abstract; §3.4, Proposition 2(d), equation (9); §5.3, Table 6; §7. Phrase: “the candidates agree”.

**Must fix.** The theorem concerns a fixed true tree, a joint event, within-tree identification, and an asymptotically accurate S-minimizer. The implemented verdict compares representative S-minimizers with a two-step reference fit, after trimming 5% of pairwise discrepancies and scaling by the reference function's standard deviation (with a floor). Equation (9) controls an error trimmed by approximately 10%, with threshold about 1.027τ, not the untrimmed structural RMSE normalized by the standard deviation of the truth used in Table 6. The reported 5/688 joint failures at 0.2 therefore are not observations of the event in equation (9). Nor does 95% empirical accuracy conditional on concordance constitute 95% confidence. The paper acknowledges most of these distinctions, but the abstract and conclusion compress them enough to obscure the actual claim.

**Required change:** Put the exact theorem event, including the reference fit, scale, trimming, fixed true tree and slack ε, beside the empirical event. Compute both on the same replications, and give their separate frequencies. Report conditional error rates and denominators without a nominal confidence interpretation. Rewrite the abstract and conclusion accordingly.

### M2. Concordance is not a measure of the diameter of the accepted function set

**Location:** §3.4, Proposition 2(d), “one fit per tree”; §4.3; §5.6, Table 12.

**Must fix.** A tree may contain widely separated accepted functions even though its S-minimizing representative lies near the selected function. Checking whether parameter intervals reach ±10 cannot rule this out. A wide interval strictly inside the artificial cube, a disconnected region or jointly varying constants can generate very different functions. A singleton candidate set can be concordant by construction. Moreover, the selected formula is tested through an infimum over its constants, not necessarily through the AR statistic at the reported constants. These are weaknesses of the output, not counterexamples to the carefully limited Proposition 2(d).

Table 12 makes the practical issue apparent: only 81% of concordant runs have a computed envelope containing the law, and 131 of 371 have no true candidate. The paper recognizes candidate relativity, but the interpretation that the instruments pin down the function is still stronger than the operational check.

**Required change:** Compute or conservatively bound the maximum function distance from the reported fit over *all* accepted parameter values and trees, including the selected tree. Report AR at the actual reported constants. Distinguish singleton acceptance from affirmative agreement across independently generated competitors. Compare the representative-fit verdict and the diameter-based verdict on accuracy, abstention and coverage. If a global bound is computationally impossible, label the diagnostic explicitly as an exploratory comparison of representative fits.

### M3. The numerical confidence envelope is an inner approximation, not the confidence band justified by the theorem

**Location:** §5.6, Table 12, “1,200 proposals and two rounds of refinement per form”.

**Must fix.** Random proposals around a local S-minimum cannot establish the extrema of a nonlinear acceptance region. They can miss disconnected components, flat directions, boundaries and small feasible pockets. The computed width is downward biased relative to the exact envelope; 93% coverage conditional on candidate coverage and 3.9% joint failure do not validate the numerical implementation as a confidence procedure. The authors explicitly acknowledge the inner approximation. That is sufficient to describe the calculation but not to present its narrowness as an inferential achievement relative to a sieve band.

**Required change:** Use constrained extrema at each grid point, multiple dispersed starts, feasibility checks, and, for low-dimensional trees, deterministic subdivision or verified global bounds. Report convergence against budget and benchmark against exact low-dimensional inversions. If certification remains unavailable, call the result a sampled inner envelope and avoid claiming nominal coverage for it. Separate true-function inclusion from inclusion in the pointwise envelope; the latter does not require the entire truth to be one accepted function.

### M4. The implemented model class violates the compact-envelope conditions in a consequential way

**Location:** §2.2, §3.1, Table 1, §4.1, “non-finite residuals”; Appendix A.1–A.3.

**Must fix.** A bounded vector of constants does not by itself give a compact class in L2. For instance, 1/(x-c) with c in the interior of a continuous support has a pole while remaining finite at almost every observed sample point. Near-poles also destroy uniform integrability. Positive exponential growth in a lognormal regressor can have infinite moments even for very small positive coefficients. The sample-based rejection rule therefore does not implement the parameter sets of the theory. This is acknowledged explicitly in Table 1, but the discrepancy affects the central estimator, not a peripheral extension. The guards in the AR calculation are not a population-envelope restriction.

**Required change:** Specify implementable admissibility rules for domains, denominator margins, exponentials and derivative bounds on a stated support. Enforce them before refitting and at inference. Either change the estimand to a clearly defined compact-support structural problem (and justify the corresponding moments) or establish integrability over the original support. Re-run the evaluation, documenting exclusions, boundary solutions and sensitivity to C and L.

### M5. Restricted identification is assumed where it needs to be investigated

**Location:** §2.1, equation (2); §3.2, Lemma 2 and (A2K); supplement §S1.3, Proposition S2.

**Must fix.** Identification under the conditional expectation operator is not identification under its projection onto thirteen spline instruments. The latter is needed for selection consistency. Even a low-dimensional nonlinear formula family may have multiple intersections in projected moment space; counting constants is not a proof of injectivity. Proposition S2 demonstrates failures for discrete instruments but the paper has no corresponding quantitative evidence for the entire continuous-instrument candidate class. A large first-stage F is not a bound on separation of nonlinear moment models.

**Required change:** For each simulation law, calculate population or high-precision approximations to the minimum moment discrepancy of serious competitors, their structural discrepancy, and local singular values of moment Jacobians. Include deliberately weak nonlinear directions with a strong linear first stage. Distinguish exact observational equivalence, near equivalence and search failure. A global identification theorem for the implemented grammar is desirable but not indispensable if the claims are explicitly conditional and the numerical identification evidence is convincing.

### M6. The theoretical selection result is a standard finite-model argument, and its assumptions do not establish discovery by the search

**Location:** §3.3, Theorem 1 and Proposition 1; Appendix A.3; §4.2, “the best formula at each size”; §5.4, Tables 7–9.

**Must fix for a top econometrics journal.** The consistency argument is essentially separation of finitely many compact moment models plus an increasing penalty. It is not a theorem about symbolic search. The key coverage assumption is particularly implausible for a squared-error Pareto front: even an ideal population squared-error optimizer can discard the structural expression at every relevant size because the conditional mean contains a confounding term. More search iterations need not help. Templates supply coverage for much of the favorable evidence, and the random-law coverage is only 16/288 for the smaller set. The paper acknowledges this limitation; the remaining issue is the econometric contribution beyond familiar GMM selection and AR inversion.

**Required change:** Establish a new substantive result, such as a coverage-aware inference method with verifiable approximation error, a search algorithm that systematically expands moment-relevant candidates, or rates for an implementable constrained formula sieve. At minimum, demonstrate a population counterexample to squared-error-front coverage and systematically compare search objectives as the search budget and sample size grow. Do not equate exact minimization within a candidate with adequate exploration across candidates.

### M7. Optimization error and weight estimation are not innocuous implementation details

**Location:** Table 1; §4.1, “four seeded starts”, “pseudo-inverse”; §3.4, numerical infimum; supplement §S5.4.

**Must fix.** Proposition 1 requires a near-optimal first step for the true form and stochastically bounded eigenvalues of the pilot covariance and its inverse. Neither is verified. Pseudoinversion of a nearly singular matrix changes the effective moment geometry and potentially the relevant rank. A local S search can create false rejections. Conversely, model-specific residual covariance can make poor fits appear acceptable. The supplement's comparison of alternative weights is useful but does not establish that the main implementation satisfies these conditions.

**Required change:** Release per-run optimization traces, objective gaps across starts, failures at the true parameters, covariance spectra, numerical ranks and regularization thresholds. Use known true constants as an oracle start in simulations to isolate the optimization contribution; this is a diagnostic, not a feasible competing estimator. Compare against higher-budget or certified optimization on a representative subset. Give a predetermined policy for singularity and matching critical values.

### M8. The near-duplicate proposition has a narrower scope than the headline interpretation

**Location:** §3.5, Proposition 3; Appendix A.5; abstract and §7, “no penalty per constant changes”.

**Must fix the statement, not necessarily the proof.** The local projection calculation concerns two candidate families sharing a limiting function, regular interior parameters, distinct whitened tangent spaces for the nondegenerate equal-dimension comparison, and a common efficient limiting weight. It establishes a pairwise comparison; a positive probability that a wrong candidate beats a particular true candidate is not automatically a positive probability that it is the global winner in a larger menu with other true and wrong models. Equal tangent spaces can instead leave higher-order terms or the node penalty decisive. The proposition is not a general impossibility result for functional-form identification.

**Required change:** State the pairwise and tangent-space qualifications in the summary statements. If the intended result concerns the full search, prove it with the joint collection of true and false local tangent sets or give explicit additional conditions. Use near-duplicate simulation examples with observed population separation and tangent angles rather than inferring the mechanism from low recovery rates alone.

### M9. The Monte Carlo does not establish robustness to model-class misspecification

**Location:** §5.1 and §7, “Every law of the evaluation is a short formula”; supplement §S1.4.

**Must fix.** All evaluation laws favor the structural prior imposed by the procedure. Twelve random short laws generated from the search grammar do not supply a test of approximation outside the bounded grammar. The only growing-class consistency result concerns a Lipschitz-constrained estimator that is not implemented. This is acknowledged, but it is not sufficient for a general claim about structural-function estimation or for applied use where candidate coverage is unobservable.

**Required change:** Add a frozen evaluation with smooth non-template laws, mixtures of household-specific curves, functions with changing curvature, localized features in weakly identified directions, and functions requiring substantially larger trees than allowed. Include a continuum of approximation difficulties. Report function error, false concordance, band coverage and derivative error without defining success through exact recovery. Evaluate independent test draws as well as the training distribution. The design should include heteroskedasticity, intermediate and local-to-zero instrument strength, discrete instruments, additional sample sizes, and exogenous controls.

### M10. The main baseline is insufficiently competitive, especially for inference

**Location:** §5.2, Table 4; §5.6, Tables 11–12; supplement §S5.2; “was not tuned further”.

**Must fix.** The comparison is against the same cross-validated low-dimensional sieve used to construct the pilot weight. Development comparisons with kernel IV and DeepIV on limited designs do not replace a frozen evaluation. The formula estimator benefits from a strong prior about short expressions; the sieve does not. Extrapolation beyond the 99th percentile is particularly dependent on the spline extension rule. The paper acknowledges the asymmetry. The nominal sieve bands are computed with fixed-dimension critical values after data-driven selection and show 60%, 89%, or 97% grid coverage. This is not a comparison with a modern honest adaptive band.

**Required change:** Include a well-tuned penalized spline or series NPIV estimator (varying both instrument and regressor dimensions), an appropriate regularized kernel or minimum-distance estimator, and a valid data-driven NPIV band. Compare coverage-width trade-offs on the same grid at comparable achieved coverage, with matched tuning budgets. Add a spline with sensible extrapolation restrictions and a parametric/template oracle. Report paired risks, not only win counts and marginal medians. The random-law pool already improves on the proposed method; it is an especially important comparator.

### M11. The evaluation is confirmatory only relative to a narrow set of previously explored designs

**Location:** §1, §5.1 and §5.4; supplement §§S4–S5; “the script of the tables and the rule above were fixed while the searches ran”.

**Must fix.** New samples do not imply new design-level evidence. Four held-out laws were subsequently used in development, several designs are reused, and the method-versus-pool choice was frozen after searches began. The primary endpoint used for that choice is form recovery, despite the final scientific emphasis on estimating the function. The smaller method has 6% random-law recovery against 21% for the pool, and worse median function errors there (Table 4). Failure to reject an overall difference (p = 0.33) is not evidence of equivalence or that the smaller set is optimal. The paper discloses these choices; the disclosure is good practice but cannot make the final headline analyses confirmatory.

**Required change:** Provide a versioned manifest of the frozen specification, table code, random-law draws, acceptance filters, and time of first access to outcomes. Run a genuinely new design-level evaluation with function risk and calibrated abstention as primary outcomes. Compare the method, pool, and their union across independent search repetitions using prespecified computational budgets. If retaining the current choice, give a substantive decision-theoretic reason rather than relying on a nonsignificant superiority test.

### M12. The numerical summaries require a denominator and estimand audit

**Location:** Abstract; §1; §5.2–5.6, Tables 4–6 and 9–12; §7.

**Must fix.** Several statements are correct only for the 688 one-regressor runs, not the 748 total runs. Table 6 has 253 one-regressor recoveries (36.8%) and 39 two-regressor recoveries, so pooled recovery is 292/748 = 39.0%, not 37%. There are 371 one-regressor concordant runs and 41 two-regressor concordant runs: combined accuracy within 0.1 is 331/412 = 80.3%, and within 0.2 is 392/412 = 95.1%. Combined true-form recovery among concordant runs is 236/412 = 57.3%, not 53%. The abstract's 80 weak runs refers to one-regressor runs; §1 also records one concordant two-regressor weak run. These figures are not necessarily arithmetic mistakes in the tables, but the unqualified headline denominators are misleading.

The 73% comparison against sieve IV is verified by 505/688; 97% against plain SR is 667/688; 292/371 = 78.7%, 352/371 = 94.9%, and 364/391 = 93.1% agree with the reported rounded values. The joint band miss is 27/688 = 3.92%. Table 6 implies 171/317 = 53.9% within 0.2 among nonconcordant runs. These checks do not reveal a discrepancy in those entries. Table 1 describes a 0.07 fit difference, whereas §3.4 gives 0.08 for distances to the reference fit; clarify whether these are genuinely different pairwise comparisons or rounding.

**Required change:** Give denominators in every headline claim, state precisely how two-regressor runs are treated, and automatically generate the abstract/conclusion statistics from the same run-level records. Keep the two-regressor analysis separate if its setup differs materially. Provide a reconciliation table with the accuracy scales, reference fits, evaluation samples and candidate coverage definitions.

### M13. Uncertainty across laws and the calibration of the verdict are not adequately measured

**Location:** §5.1, “the intervals and paired tests below ... overstate it”; §5.3, Table 6; supplement Table S22.

**Must fix.** Independent seeds estimate performance conditional on the chosen laws. They cannot establish precision for a population of laws. Twelve random laws, all with two constants, offer little information about heterogeneity across expression classes, and a handful account for much of the pool's improvement. Wilson intervals and paired tests can be meaningful conditional on the chosen design mix, but cannot support generalization over laws. Likewise, 95% empirical accuracy among concordant runs depends on the prevalence of easy designs and the threshold calibrated during development.

**Required change:** Separate conditional Monte Carlo error from across-law variation. Report law-level results, leave-one-law-out sensitivity, paired law-level contrasts, and risk–coverage curves over a frozen threshold grid. Generate substantially more independent laws for any claim about grammar-wide performance. Compare the diagnostic with simple abstention rules based on moment separation, pilot uncertainty, and agreement across repeated independent searches. The paper acknowledges the precision problem; it should fix the inference rather than merely note it.

### M14. The main empirical rejection is a joint test of the Engel curve and exclusion restrictions

**Location:** §6.2, “conditional on the exclusion restriction”; supplement §§S6.2–S6.3, Tables S17–S20.

**Must fix.** Earnings as an instrument for total expenditure require a substantive exclusion argument. Earnings may directly affect food-at-home shares through time costs, labor supply, household composition, location, permanent income and preferences. Omitting these variables can violate the moment restriction even for a correctly specified conditional Engel curve. The paper itself finds that the quadratic is rejected in none of the household-size groups and that the full-sample result can reflect composition. The calibrated simulation recenters residuals against the instruments, mechanically imposing the finite moment null; it measures size and power under imposed validity, not whether the instrument is valid in the survey. It also omits stratification and weights.

**Required change:** Define the structural estimand, incorporate household composition and relevant covariates in the moment model, and use the survey design for inference where population claims are made. Report sensitivity to alternative credible instruments or bounded violations of exclusion, and show how large a direct earnings effect would overturn the rejection. Compare with standard partially linear or semiparametric Engel models. If these steps are infeasible, recast the application as a conditional moment-specification illustration, not evidence against structural Engel forms. The existing caveats are necessary but not sufficient for the latter interpretation.

### M15. Dependence, growing moment dimension and weak discrete instruments remain outside the justified method

**Location:** Table 1; §4.1, K ≈ n^(1/3); §6.3; supplement §§S5.9, S6.4–S6.5.

**Must fix.** The fixed-K theory does not establish validity for a dimension rule that grows with n, sample-quantile knots, clustered moment covariance or the finite-cluster situations in the demand application. Orthonormalization invariance addresses an invertible linear change of basis, not stochastic knot placement or rank truncation. For orange juice, common weekly variation means serial correlation may substantially reduce effective information even after week clustering. For schooling, quarter-of-birth support and cohort heterogeneity limit identification; a common additive schooling function is a strong assumption. The sentence that any candidate with four or more constants can fit the four moments exactly is too broad: Proposition S2 requires rank and feasibility conditions.

**Required change:** Establish an inference result for fixed K with estimated basis functions (or learn the basis on a separate sample), and either justify a growing-K rule or define a fixed-K estimator. For clustered applications use an appropriate cluster-level asymptotic argument and dependence-robust or block-bootstrap sensitivity checks. Impose and explain the discrete-instrument rank policy; show that conclusions survive it. Present schooling as a stress test of a maintained homogeneous structural model, not verification of the correct economic outcome.

### M16. Winsorization and data-dependent feasibility change the null distribution

**Location:** §3.4; Appendix A.4, conditions (E) and (R), “9–16%”; §4.3.

**Must fix.** The paper explicitly derives overrejection with fixed residual caps and heavy tails. At all evaluation sample sizes the multiplier is effectively five rather than the diverging asymptotic sequence. The covariance cap is itself computed from fitted residuals, not necessarily true errors. Feasibility also depends on the maximum observed outcome. These are consequential for the claim of weak-identification-robust testing. In particular, bounded parameters or bounded outcomes do not by themselves guarantee (E) and (R). The asymptotic qualification does not resolve finite-sample size.

**Required change:** Offer an unmodified AR inversion as the primary inferential output, with robustified variants explicitly exploratory unless calibrated. Alternatively, derive a valid robust moment statistic or a conservative correction for the cap and establish feasibility under stated conditions. Simulate size under heavy tails, conditional heteroskedasticity and weak within-tree identification, reporting point-null rejection separately from composite-form rejection and optimization failure.

## 3. Minor concerns

- **m1 (must correct), §3.4 and §4.3:** “bounded” parameter intervals should mean that the accepted set does not touch the imposed parameter boundary; compactness makes all intervals mechanically bounded. Use terminology that does not confuse numerical bounds with identification.
- **m2 (must correct), §4.1:** A common pilot-weight quadratic statistic is not automatically a Hansen J specification test with its usual null distribution. Reserve that interpretation for conditions supporting the efficient covariance and correct degrees of freedom.
- **m3 (must clarify), §2.2 and §4.1:** State the canonicalization algorithm, what algebraic identities are allowed, and whether constants introduced by simplification are counted as adjustable. Distinguish syntactic placeholders, effective parameter dimension and mathematically equivalent functions. The representation sensitivity is acknowledged but needs operational documentation.
- **m4 (must clarify), §3.1:** The claim that the analogous modulus over a ball is zero requires a sufficiently ill-posed operator and an appropriate infinite-dimensional ball. It is not true for every conditional expectation operator. Qualify the statement.
- **m5 (must clarify), §5.6:** The text calls half-width a sup-norm quantity, whereas Table 12 defines half-widths as means over the grid. Distinguish simultaneous coverage in sup norm from the scalar width summary actually computed. Also distinguish grid coverage from uniform coverage on a continuum.
- **m6 (would be useful), §5.2:** Report derivative and elasticity errors in addition to level RMSE. The empirical example itself demonstrates that close curves can imply opposite curvature.
- **m7 (must clarify), §4.2 and §5.7:** Unseeded search limits exact replication. Save complete candidates, constants, seeds or random-state records where possible, package versions, and all optimizer options. Make the distinction between reproducible scores on archived fronts and reproducible fresh searches explicit.
- **m8 (would be useful), §5.7:** Report stability of the union of repeated candidate sets, rather than only stability of selected formulas and verdicts. Include the cost in computation and abstention.
- **m9 (must clarify), §5.1:** Document random-law sampling and rejection filters, effective operator frequencies, expression equivalences and the distribution of true parameter values relative to the bound C. Report whether canonicalization changes grammar depth or constant counts.
- **m10 (would be useful), §6:** Display formulas and their confidence envelopes on economically meaningful axes, with rug plots or support density, and check plausible budget-share bounds. Report extrapolation violations separately from fit over observed support.
- **m11 (must clarify), Appendix A.3:** In the Theorem 2 mixture argument, use absolute values on the expectation differences in the displayed bound to make the triangle inequality explicit. This appears to be a presentation issue, not a substantive failure of the finite-mixture argument.
- **m12 (must clarify), §5.5:** In sample-split inference tables distinguish numerical failures, nonregular true models, and regular misspecified models. Coverage of the law and coverage of the pseudo-true parameter are different experiments.

## 4. Missing literature and positioning

The existing literature review already covers Andrews–Lu, Stock–Wright, weak identification, sparse IV, kernel IV, NPIV, sample splitting, nonnested comparisons, and several symbolic-regression papers. Repeating those references would not establish novelty. The following additional lines of work are particularly relevant (bibliographic details should be checked against the final reference list):

- **Regularization and inverse problems:** Carrasco, Florens and Renault (2007), *Linear Inverse Problems in Structural Econometrics: Estimation Based on Spectral Decomposition and Regularization*. Connect formula restrictions to regularization and distinguish finite-class injectivity from stable identification.
- **Inference over moment-defined sets:** Chernozhukov, Hong and Tamer (2007), *Estimation and Confidence Regions for Parameter Sets in Econometric Models*; Romano and Shaikh (2010), *Inference for the Identified Set in Partially Identified Econometric Models*. These are relevant to projecting accepted parameter sets into functions, rather than comparing one minimizer per tree.
- **Nonparametric conditional moment inference:** Ai and Chen (2003), *Efficient Estimation of Models with Conditional Moment Restrictions Containing Unknown Functions*. Discuss how flexible structural functions and finite-dimensional targets coexist with conditional moments.
- **Engel curves and household heterogeneity:** Banks, Blundell and Lewbel (1997), *Quadratic Engel Curves and Consumer Demand*; Lewbel and Pendakur (2009), *Tricks with Hicks: The EASI Demand System*. Position the textbook-form rejection against economically structured alternatives involving composition and demand-system restrictions.
- **Instrument validity sensitivity:** Conley, Hansen and Rossi (2012), *Plausibly Exogenous*. Useful for quantifying sensitivity of the empirical moment rejections rather than maintaining exclusion without evidence.
- **Inference with dependent moment processes:** Hansen and Hodrick (1980) and Newey and West (1987), for the serial dependence issue in the weekly demand illustration; the appropriate modern cluster/time-series treatment should be discussed explicitly.

These are suggested connections rather than a claim that every reference is absent; the substantive requirement is engagement with their implications for identification, inference, and the economic application.

## 5. Recommendation

**Reject in its current form.** A substantially redesigned paper could merit reconsideration, but the necessary changes exceed a routine major revision. The finite-model theory is largely an application of established econometric machinery, the actual search has no coverage guarantee, and the most appealing inferential output depends on unverified numerical approximations and an unobservable candidate-coverage event. The simulation demonstrates the benefits and limitations of a particular structural prior, not a generally reliable discovery or inference procedure. The empirical application does not currently resolve the economic identification problem.

The three changes with the highest value are:

1. **Make the function-level inference operationally defensible:** enforce admissible formula domains, use valid moment tests, and replace representative-fit agreement with an exact or conservatively bounded function-set diameter and envelope.
2. **Conduct a genuinely new, misspecification-inclusive evaluation:** use competitive tuned NPIV baselines and valid bands, prespecified function-risk and abstention endpoints, many independently drawn laws, and explicit decomposition of candidate coverage, optimization and statistical separation.
3. **Establish a substantive econometric contribution and credible application:** develop theory for a feasible candidate-generation or approximation-aware inference procedure, and rework the Engel-curve example to address covariates, survey design and exclusion sensitivity.

---

**Scope of this review:** Based on the supplied 7 December 2026 manuscript and supplement. The report checks selected proofs and reported aggregate counts, but does not constitute a line-by-line verification of every supplementary proof or a replication of the simulations. Repository history, source code and run-level records were not supplied or independently audited. The literature suggestions are based on established references rather than an exhaustive external bibliographic search.
