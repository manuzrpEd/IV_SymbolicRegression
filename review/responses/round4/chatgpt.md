# Referee Report

**Manuscript:** *Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity*  
**Version:** 9 December 2026  
**Journal category:** Applied or computational econometrics  
**Recommendation:** Major revision

## 1. Summary of the claims

- The paper combines symbolic regression and instrumental-variable estimation by generating candidate formulas, refitting their constants through GMM and selecting a formula using a penalized moment criterion.
- It establishes conditional consistency and model-selection results for an idealized procedure, provided that the candidate generator supplies a true form.
- It proposes an Anderson–Rubin-based agreement diagnostic, supplemented by a control-function-based specification check.
- Five sequentially specified Monte Carlo evaluations indicate advantages for estimating short structural functions, but substantially weaker performance under misspecification and limited success in recovering functional forms.
- Empirical applications illustrate how competing formulas can produce similar estimated levels and elasticities despite disagreement about functional form and curvature.

## 2. Major concerns

The central publication question is no longer whether symbolic IV can discover structural equations. The manuscript explicitly retreats from that claim. The question is whether the resulting procedure provides a sufficiently reliable and practically useful alternative to existing IV estimators and specification-search methods.

The principal unresolved issues concern the reliability of the computed confidence set, the interpretation of concordance, the incremental contribution of symbolic search and the credibility of the empirical functional estimates.

### M1. The theoretical confidence set is not the confidence set produced by the algorithm

**Location:** Section 3.4, Proposition 3; Appendix A.4; Supplement S1.6.

> “The infimum over the constants is computed by a local search from two or three starts.”

Proposition 3 establishes a coverage result for a set obtained by taking the infimum of the Anderson–Rubin statistic over the admissible parameter space. The implemented procedure replaces that infimum with a local numerical optimization.

This is consequential rather than cosmetic. If the numerical minimum exceeds the global minimum, a candidate may be incorrectly excluded. Excluding candidates can then make the remaining set appear artificially concordant.

The problem operates in precisely the direction that makes the proposed diagnostic look more reassuring than it should.

The paper acknowledges this issue, and the reported exclusion of three true candidates among 391 runs provides some empirical reassurance. However, that calculation does not establish that other economically relevant alternatives have been retained, especially under misspecification, weak identification or multimodal objective functions.

**Required revision:**

- Conduct an optimization audit on a substantial, prespecified subset of simulation runs, using significantly more starts and global or near-global optimization where feasible.
- Report how often the computed confidence set changes, how often the selected formula changes and how often a concordant verdict becomes discordant.
- Introduce an explicit numerical-uncertainty status for cases in which minimization cannot be considered reliable.
- Distinguish the theoretical confidence set from its numerical approximation throughout the paper.

A new global optimization theorem is not necessary for this type of journal. Credible numerical validation is necessary.

### M2. Winsorizing the covariance estimator invalidates the nominal finite-sample interpretation of the test

**Location:** Section 3.4; Appendix A.4; Supplement S1.6; Section 8.5.

> “The capped set under-covers.”

The implemented statistic uses unmodified residuals in its sample moments but winsorized residuals in its covariance estimator.

Consequently, the covariance estimator does not generally estimate the variance of the sample moments. At a fixed cap, the statistic has a weighted chi-squared limit rather than the stated standard chi-squared reference distribution.

The appendix correctly recognizes this problem. Its discussion of Student-\(t_3\) errors is particularly important: a nominal 5% test can have rejection probabilities materially above 5%, with the reported bound reaching approximately 9–16% for the relevant instrument dimensions.

The asymptotic argument that the cap eventually diverges is not a satisfactory practical resolution. As the authors note, the cap remains effectively fixed at the sample sizes used in the paper.

The additional size simulations in Section 8.5 are relevant but do not validate the procedure for the broader collection of candidate forms, error distributions and instrument designs encountered in applications.

**Required revision:** Either use a correctly calibrated test for inclusion in the confidence set or report guarded and unguarded confidence sets separately.

At a minimum, compare:

- The conventional Anderson–Rubin statistic.
- The guarded statistic with the current critical value.
- A suitably calibrated guarded statistic.

Evaluate both false exclusion and power against structurally important alternatives, including heavy-tailed and heteroskedastic designs.

The guarded statistic may be useful as an additional specification diagnostic. It should not inherit the nominal confidence interpretation of the conventional statistic without qualification.

**Assessment of the existing acknowledgement:** Technically substantive, but insufficient to resolve the problem in the recommended applied procedure.

### M3. Agreement among representative fits is not agreement among admissible structural functions

**Location:** Section 3.4; Proposition 3(d); Supplement S1.6 and S5.5.

> “Agreement among representative fits, one per accepted form.”

This distinction undermines the practical interpretation of the diagnostic.

For each accepted tree, the procedure selects one parameter vector minimizing its S statistic and compares the resulting function with the selected formula. However, the same tree may contain many substantially different functions that are also compatible with the moment restrictions.

The procedure can therefore report concordance even when considerable uncertainty remains within the accepted functional forms.

Checking whether projected parameter intervals reach the boundary of the parameter cube does not resolve this problem. An interval can remain strictly within \([-10,10]\) and still imply economically substantial uncertainty about the function. Furthermore, the boundary check depends on the parameterization of the expression.

A particularly problematic case is when only the selected form survives. Agreement across forms then holds vacuously.

The authors recognize these issues and investigate a stricter verdict in Supplement S5.5. Nevertheless, the weaker procedure remains the recommended default.

**Required revision:** Make the distinction between the following objects operational:

1. Agreement across representative fits.
2. Agreement across all accepted parameterizations of the candidate forms.
3. Uncertainty about the function beyond the searched candidate set.

For the second object, compute approximate extrema of economically relevant functionals over the full accepted parameter sets. At minimum, consider fitted values, slopes and elasticities at specified points.

Report singleton confidence sets separately rather than treating them as ordinary positive agreement outcomes.

The stronger diagnostic need not be computationally feasible for every complicated expression. If so, report where the approximation fails and retain the weaker statistic explicitly as a computational shortcut.

---

### M4. The theoretical guarantee and the main simulation accuracy criterion concern different objects

**Location:** Section 3.4, equation (9); Appendix A.4; Section 5.3.

> “Leaves out the tenth of the sample where the two differ most.”

The theoretical treatment of trimming is considerably more careful than the usual informal justification for discarding extreme observations. However, the resulting guarantee concerns a different loss from the one used to characterize empirical success.

The report compares functions using a root mean squared distance that excludes the largest 5% of discrepancies. Its theoretical implication concerns a distance excluding approximately 10% of discrepancies, with an additional multiplicative adjustment.

The simulations, by contrast, emphasize untrimmed structural-function error.

Moreover, the report normalizes discrepancies by the standard deviation of its estimated reference function, subject to a floor, rather than necessarily by the standard deviation of the true function used in the simulation accuracy measure.

Consequently, a threshold of 0.2 in the diagnostic and a structural-function error of 0.2 are not mathematically interchangeable.

This matters particularly for Engel curves, demand curves, threshold effects and localized nonlinearities. The observations removed by discrepancy-based trimming may contain exactly the economic feature the researcher is trying to estimate.

**Required revision:** Report diagnostic performance under both the theoretical trimmed metric and the economically relevant untrimmed metric, with their respective normalizations explicitly stated.

Additionally, report accuracy within fixed expenditure or regressor quantile intervals. Discrepancy-based trimming should not substitute for an economically defined region of interest.

The paper acknowledges the mathematical limitation. What remains insufficient is the translation of that limitation into guidance for applied users.

---

### M5. Candidate-generation failure is the central methodological bottleneck, not a secondary limitation

**Location:** Section 3.3, Theorem 1; Section 4.2; Sections 5.4 and 6.2; Supplement S1.2.

> “Nothing guarantees that it covers, in the sample or in the population.”

The method first searches for formulas that predict the conditional mean and only subsequently introduces the instrumental-variable restrictions.

This is fundamentally problematic because the population conditional mean is not the structural function under endogeneity. The paper itself supplies a counterexample in which even the population squared-error Pareto front excludes the true structural form.

The simulation results demonstrate that this is not merely a theoretical curiosity:

| Evaluation | Functional-form recovery |
|---|---:|
| First evaluation, one regressor | 253/688 (36.8%) |
| Twelve random laws | 16/288 (5.6%) |
| Thirty additional random laws | 0/180 (0%) |

A true form appears among the candidates in only approximately 57% of the first evaluation's runs.

The consistency theorem is conditional on precisely the event that the implemented search frequently fails to deliver.

The authors adequately acknowledge that they have not proved structural-form discovery. However, the acknowledgement does not settle whether the proposed candidate generator is a defensible default for structural estimation.

**Required revision:** Provide a systematic comparison between candidate-generation strategies, using the same final GMM refit and selection rule:

- Textbook templates alone.
- Squared-error symbolic search alone.
- Textbook templates plus squared-error search.
- Symbolic distillation of a nonparametric IV estimate.
- Search directly targeting an IV moment criterion, under a reasonable computational budget.

Several of these comparisons already appear in the development experiments or in the larger candidate pool. They should be consolidated into a targeted, independently specified evaluation rather than treated as scattered auxiliary results.

Separate candidate-generation failure from GMM estimation failure and penalized-selection failure using an oracle experiment in which the true form is deliberately inserted into the candidate set.

The paper does not need to solve symbolic structural discovery. It does need to establish why its recommended search strategy is preferable to the available alternatives.

---

### M6. The incremental value of symbolic regression over conventional GMM specification search remains inadequately established

**Location:** Sections 2.3, 4.2 and 5.4; Supplement S10.3, S10.6 and S10.10.

> “Eleven textbook shapes with free constants.”

The proposed estimator combines an established GMM model-selection criterion with candidates drawn from a textbook library and a symbolic-regression search.

This creates an attribution problem.

If most of the useful performance comes from the textbook candidates, the paper may primarily establish that selecting among a modest collection of familiar parametric IV models works well when the true law belongs to that collection.

That would be a much more limited contribution than establishing the practical benefits of symbolic IV.

The extremely low recovery rates for randomly generated laws strengthen this concern. They suggest that much of the apparent functional-form advantage may be driven by prior inclusion of familiar functional forms.

**Required revision:** Make the eleven-template GMM estimator an explicit standalone baseline in the main results.

For each principal design, report:

- Structural-function and derivative error.
- Frequency with which a symbolic-search candidate is selected.
- Improvement relative to the template-only estimator.
- Diagnostic reliability and frequency.
- Computational cost.

Existing candidate-source analyses are useful but do not substitute for a direct, controlled comparison of the complete applied procedures.

If the symbolic component adds little beyond the templates, that should become an explicit conclusion of the paper.

---

### M7. The reduced-form check is a useful heuristic, but its economic meaning is considerably narrower than its description suggests

**Location:** Section 7.1; Supplement S1.9.

> “It is the size of one component of the error and not the error.”

The supplementary discussion makes clear that the additional check measures a low-dimensional projection of the residual after partialling out instruments, an estimated control function and the selected formula's parameter gradient.

Schematically, under the maintained control-function structure, the residual contains

\[
y-\hat f(X)
=
[f_0(X)-\hat f(X)]+h(V)+e.
\]

The check detects only components of the structural approximation error that survive the nuisance projection and are represented by the chosen spline basis.

There are several distinct problems:

- Structural errors orthogonal to the residualized spline basis are invisible.
- Misspecification of the nuisance control function can create apparent structural errors.
- Partialling out the gradient removes some directions in which the selected function may differ from the true function.
- Local features or oscillations can escape detection.
- The threshold does not have a conventional statistical size interpretation.

The check therefore cannot be interpreted as an estimate or upper bound for structural-function error, even when the control-function condition is satisfied.

The paper acknowledges this in the supplement. That is sufficient to avoid accusing the authors of claiming a nonexistent theorem, but not sufficient to make the applied interpretation clear.

**Required revision:** Present the check as a residual-projection screen rather than as an independent validation of structural accuracy.

Introduce an explicit population expression for the object being measured in the main text. Report sensitivity to the spline dimension, nuisance specification and residualization of the parameter gradient.

At least one additional simulation should deliberately construct a structural discrepancy that lies largely outside the detectable directions.

---

### M8. The proposed screen fails its own principal validation criteria in the largest evaluation

**Location:** Sections 8.1, 8.2 and 8.6; Tables 11–12; Supplement S8.1.

The fifth evaluation is particularly informative because it introduces new laws, new designs and stronger comparison estimators.

The results should be treated as a failed validation of the anticipated reliability, not simply as a moderate decline in performance.

| Outcome | Prespecified expectation | Observed |
|---|---:|---:|
| Pooled accuracy of amended positive verdicts | At least 90% | 301/347 = 86.7% |
| Mean accuracy across laws | At least 85% | 72% |
| Frequency of amended positive verdicts | — | 347/1,120 = 31.0% |

The difference between pooled and law-level performance is substantial. The pooled figure gives greater weight to laws for which the procedure produces positive verdicts more frequently.

A researcher does not know in advance whether their structural function belongs to an easy or difficult class. Consequently, the law-level heterogeneity is central to external validity.

The 72% law-level result is more concerning than the pooled 87% result suggests.

The screen's operating characteristics also need to be presented in terms of abstention. The fifth evaluation gives the following decomposition:

| Outcome | Runs |
|---|---:|
| Original positive verdicts | 637 |
| Original positive verdicts with error within 0.2 | 420 |
| Amended positive verdicts | 347 |
| Amended positive verdicts with error within 0.2 | 301 |
| Correct positive verdicts withheld by the check | 119 |
| Incorrect positive verdicts retained by the check | 46 |

The check removes 171 incorrect positive verdicts, but also removes 119 correct ones. It retains only 71.7% of the correct positive verdicts supplied by the original report.

The amended procedure gives a correct positive verdict in just 301 of 1,120 total runs, or 26.9%.

These are not contradictory statistics. They characterize different aspects of a selective prediction procedure and should be displayed together.

**Required revision:** Reframe the evaluation using selective risk and coverage:

- Frequency of issuing a positive verdict.
- Error probability conditional on issuing it.
- Fraction of accurate estimates for which reassurance is withheld.
- Performance averaged across structural laws.
- Performance by DGP and instrument-strength category.

Report uncertainty at the law level, not only intervals that treat all simulation runs as independent realizations of one homogeneous design.

The authors transparently report that their expectations failed. This is appropriate. The remaining problem is that the recommended protocol is not sufficiently adjusted to reflect those failures.

### M9. The baseline comparisons do not yet establish a convincing comparative advantage

**Location:** Sections 5.2, 6.2 and 8.3; Table 13.

The fifth evaluation materially narrows the case for the proposed estimator.

The following results are particularly important:

| Comparison | Formula wins |
|---|---:|
| Cross-validated sieve, n = 2,000 | 463/960 (48.2%) |
| Cross-validated sieve, n = 8,000 | 46/160 (28.8%) |
| Control-function regression where its assumptions hold, n = 2,000 | 5/640 (0.8%) |
| Control-function regression where its assumptions hold, n = 8,000 | 2/160 (1.3%) |

At the larger sample size, the median structural-function errors are 0.164 for the selected formula, 0.141 for the cross-validated sieve and 0.131 for the penalized sieve.

The upper tail of the formula's error distribution is also worse than that of the sieves at the smaller sample size.

These results suggest that the estimator's distinctive advantage is interpretability or compression, rather than superior estimation accuracy across broadly specified structural functions.

There are three remaining issues.

**First**, the cross-validated sieve is also used to construct the pilot covariance estimator for the symbolic procedure. This is not inherently unfair, but the proposed method should be understood partly as a procedure that builds upon an existing nonparametric IV estimator.

**Second**, the very poor performance of kernel IV is attributed to its default tuning. The paper appropriately qualifies this result, but it does not constitute a meaningful comparison against a competitively tuned kernel IV estimator.

**Third**, the paper itself recommends reporting the control-function regression as the primary estimate whenever its identifying assumptions are credible. This raises an obvious alternative: directly distill that regression into a short symbolic expression.

**Required revision:** Compare symbolic IV against a simple two-stage compression strategy:

1. Estimate the structural function using a suitable regularized IV or control-function estimator.
2. Approximate the estimated function using symbolic regression.

Evaluate estimation accuracy, approximation error, formula complexity and computational cost.

The supplement already investigates distillation as a candidate generator. What is additionally needed is a standalone distillation estimator that does not necessarily refit and reselect the formulas using the original moment criterion.

An exhaustive comparison against every modern machine-learning IV method is not required. These particular alternatives are necessary because they directly compete with the contribution claimed.

---

### M10. The instrument-dimension rule used in practice is outside the theory

**Location:** Section 3.6; Section 4.1; Table 1; Supplement S1.8.

> “No result of Section 3 is a result for this rule as n grows.”

The implementation uses an instrument basis whose dimension is approximately proportional to \(n^{1/3}\), resulting in 13 instruments at \(n=2,000\) and 20 at \(n=8,000\).

The theory assumes fixed \(K\). The spline knots are additionally selected from sample quantiles.

These differences affect several parts of the procedure simultaneously:

- The scale of the GMM selection statistic.
- The relationship between the moment criterion and the parameter-count penalty.
- The chi-squared approximation used to construct the formula confidence set.
- The numerical conditioning of the covariance matrix.
- The power of the test against competing functional forms.

For a correctly specified model, an increasing number of moments generally changes the stochastic order of the criterion. The fixed-\(K\) consistency argument cannot simply be transferred to this setting.

The paper explicitly recognizes this limitation and provides sensitivity analyses. That acknowledgement is sufficient for the idealized theoretical claims, but it leaves uncertainty about the recommended implementation.

**Required revision:** Provide a dedicated calibration study that varies \(K\) independently of sample size, reporting true-form rejection rates, incorrect-form retention, selected-form accuracy and diagnostic reliability.

Include a fixed-\(K\) implementation corresponding more closely to the theory.

A new many-instrument limit theory would be welcome but is not a publication requirement for the proposed journal category.

---

### M11. Restricted identification is doing more work than the empirical diagnostics can establish

**Location:** Sections 2.1, 3.2 and 3.4; Supplement S1.1.

The distinction between restricted identification using the conditional moment restriction and identification using its finite-dimensional projection is correctly introduced through assumptions (A2) and (A2K).

However, an applied researcher cannot infer (A2K) from a large first-stage F statistic.

A strong linear or log-linear relationship between the endogenous regressor and the instruments does not establish that the instruments distinguish nonlinear structural alternatives.

The relevant quantity depends on how the conditional-expectation operator acts on differences between candidate functions.

A candidate with substantial oscillation, curvature or localized variation can have nearly identical projected moments to another candidate despite a strong conventional first stage.

There is also a more specific overstatement in Section 3.4:

> “The first-stage F reported beside it separates the first of these from the others.”

It does not generally separate weak nonlinear identification from inadequate moment-basis dimension or weak specification-test power.

**Required revision:** Replace this interpretation of the first-stage F statistic with a narrower statement.

For each selected formula, report additional measures such as:

- Singular values of the estimated, appropriately standardized moment Jacobian.
- Conditioning of the local nonlinear GMM problem.
- Sensitivity of the selected function to perturbations in the moments.
- Estimated moment distances between substantively different candidate functions.

These quantities would still be diagnostics rather than proof of identification, but would be more relevant to the stated nonlinear problem.

---

### M12. The formula class and complexity penalty depend materially on representation and measurement units

**Location:** Section 2.2; Section 4.1; Supplement S10.3.

> “The penalty therefore depends on the representation of a formula.”

The estimator counts floating-point occurrences as free constants, treats certain integers as fixed and imposes bounds of \([-10,10]\) on the free constants.

This creates several difficulties.

Algebraically equivalent functions may receive different complexity penalties or have different admissible parameter spaces. For instance, rescaling the regressor can change whether a slope satisfies the constant bound. Different symbolic representations can also require different numbers of individually bounded constants.

The sample-based canonicalization described in Section 4.1 reduces some duplication, but it does not establish invariance to economically irrelevant changes of units or parameterizations.

The theoretical notion of a minimal true tree is consequently specific to the grammar, representation and admissible parameter sets. It is not necessarily a meaningful notion of structural simplicity independent of those choices.

The paper acknowledges representation dependence and examines alternative values of the constant bound. However, changing the numerical bound is not equivalent to testing invariance under changes of measurement units.

**Required revision:** Establish explicit preprocessing and parameterization conventions.

Conduct a sensitivity analysis in which the same DGPs are expressed using different regressor and outcome scales, with results transformed back into common economic units.

Report the effects on candidate coverage, function accuracy, selected complexity and concordance.

The authors should not be required to solve algebraic equivalence in general. They should demonstrate that innocuous choices such as measuring expenditure in pesos rather than hundreds of pesos do not materially undermine the procedure.

---

### M13. The implemented parameter domain is not the compact, regular formula class used in the theoretical arguments

**Location:** Section 2.2, Assumption (A3); Section 3.1; Section 4.1.

> “The implementation’s cube does not impose.”

The theoretical compactness argument relies on more than bounded constants and bounded expression size. It also requires a suitably restricted parameter set on which the functions are continuous in their parameters and possess a square-integrable envelope.

Those properties need not hold for formulas involving division, logarithms, variable powers and exponentials.

The implemented procedure discards candidates when their refitted residuals are non-finite at observed sample points. This does not exclude:

- Poles between observed regressor values.
- Invalid logarithms outside the realized sample.
- Extreme extrapolation near support boundaries.
- Functions that are finite in the sample but do not possess the required population envelope.

For a procedure that returns explicit mathematical expressions, these are substantive usability problems.

The paper correctly distinguishes the theoretical parameter space from its implementation. The gap nevertheless needs to be addressed for applied use.

**Required revision:** Define a domain on which every reported formula is intended to be valid. Include checks for poles, discontinuities, invalid operations and extreme values over that domain.

For important economic applications, report whether the fitted function obeys basic restrictions appropriate to the outcome, such as a budget share remaining between zero and one.

This need not involve imposing a complete demand system. It requires ensuring that the reported formulas are mathematically and economically interpretable on their stated domain.

### M14. The main empirical application does not establish that the economically relevant functionals are identified with the reported precision

**Location:** Sections 9.2, 9.3 and 10; Table 16.

> “The level is determined.”

> “The elasticity is determined within a range.”

These statements are too strong relative to the empirical procedure.

The reported ranges are obtained by evaluating one representative parameterization of each accepted candidate form. They do not account fully for:

- Parameter uncertainty within each form.
- Functional forms absent from the candidate set.
- Search randomness.
- Alternative identifying assumptions.
- Instrument invalidity.
- Unobserved household heterogeneity.

For all households, the selected formula gives an expenditure elasticity of approximately 0.50, the quadratic 0.49, the Working–Leser line 0.52 and the sieve 0.37.

The difference between 0.37 and 0.50 is economically meaningful. It is not sufficient to conclude that elasticity is tightly determined merely because the accepted symbolic candidates agree more closely with one another.

Moreover, the selected-form bootstrap interval of approximately 0.48–0.51 does not reflect the uncertainty introduced by model selection.

The authors correctly label these intervals as conditional on the selected form. Nevertheless, the stronger language about economic determination persists in the subsection headings and conclusion.

**Required revision:** Replace statements that functionals are determined by the data with statements that they are relatively stable across the examined candidate fits.

Provide three distinct uncertainty summaries:

1. Sampling uncertainty within the selected specification.
2. Variation across accepted forms and parameterizations.
3. Sensitivity to alternative nonparametric IV estimates and identifying assumptions.

The paper's central empirical conclusion should be that levels appear more stable than derivatives and curvature across the examined specifications. That conclusion is supported more directly than the claim that the structural level or elasticity is determined.

---

### M15. The exclusion restriction in the Engel-curve application requires more than a literature citation

**Location:** Sections 9.1–9.3; Supplement S11.1–S11.3.

> “We do not measure how the results move under a bounded violation of it.”

Household earnings are used to instrument total expenditure. This identification strategy depends on earnings affecting expenditure composition only through total expenditure, within the maintained model.

The paper recognizes plausible violations arising from labour supply, work-related expenditure and nonseparability of preferences.

The problem is particularly consequential here because the proposed estimator uses functional-form flexibility to satisfy conditional moment restrictions. If those restrictions are invalid, a more flexible formula can absorb the violation.

Consequently, a selected nonlinear expression may describe the shape needed to reconcile an invalid instrument with the data, rather than a genuine structural Engel curve.

The paper cannot distinguish these possibilities through its diagnostic.

The acknowledgement that the applications are illustrations rather than substantive demand-system estimates is appropriate. However, the Mexican expenditure application occupies a central position in the abstract, introduction and conclusion. Its credibility therefore matters to the methodological contribution.

**Required revision:** Implement an exclusion-restriction sensitivity exercise.

For example, allow the conditional mean of the structural error to contain a small, smooth function of earnings, and examine how the following outputs change:

- Selected formula.
- Median budget share.
- Expenditure elasticity.
- Curvature.
- Composition of the accepted candidate set.

The analysis could follow the spirit of Conley, Hansen and Rossi (2012), already cited in the paper.

The authors are not required to prove that earnings are valid instruments. They should demonstrate whether their principal illustrative conclusions survive modest departures from exact exclusion.

---

### M16. The survey-weighted application remains only partially survey-weighted

**Location:** Section 9.3.

> “The search and the reduced-form check are not weighted.”

The weighted analysis incorporates survey expansion factors into the moment conditions, expenditure quantiles and bootstrap. However, the candidate search and additional specification check remain unweighted.

This creates a mismatch between the population targeted by the weighted moment estimator and the population emphasized by the candidate generator and diagnostic.

If the weighted and unweighted conditional means differ, the candidate-generation problem discussed in M5 becomes more complicated. A formula suitable for the unweighted sample need not be suitable for the weighted population.

Similarly, the unweighted reduced-form check may not detect structural discrepancies that matter disproportionately for households receiving larger sampling weights.

There is also a need for greater clarity about the survey bootstrap. Clustering by primary sampling unit is important, but complex survey designs may additionally require accounting for stratification and the construction of sampling weights.

**Required revision:** Either implement a consistently survey-weighted procedure or describe the exercise explicitly as weighted GMM rescoring of an unweighted candidate set.

For at least the principal application, compare weighted and unweighted candidate generation and diagnostic computation.

Document whether the bootstrap respects the relevant stratification and primary sampling-unit structure.

---

### M17. The treatment of discrete instruments should be enforced by the algorithm

**Location:** Supplement S1.1 and S2.3; Section 9.4.

> “The code does not impose it.”

The manuscript correctly explains that an instrument with finite support generates only a finite number of linearly independent moment restrictions.

When a candidate contains enough effectively unrestricted parameters, fitting those moments can become mechanically possible without providing meaningful evidence for its structural form.

The paper proposes a natural parameter-count restriction for discrete instruments but does not implement it.

The authors note that imposing this restriction would not alter the reported schooling application because none of its candidates exceeds the relevant parameter count. That observation resolves the immediate concern for this particular run, but not for the general-purpose estimator.

**Required revision:** Implement a safeguard based on effective instrument rank and effective parameter dimension.

At minimum, flag candidates that have no remaining overidentifying restrictions and prevent such candidates from generating an ordinary positive specification verdict.

The authors should also clarify that having fewer parameters than moments is not sufficient for nonlinear identification. It is a useful safeguard, not a proof of identification.

---

### M18. The clustered applications require stronger treatment of dependence

**Location:** Sections 4.5 and 9.4; Supplement S11.4.

> “Clustering by week does not allow for serial dependence across weeks.”

The orange-juice application demonstrates that conclusions are highly sensitive to the assumed dependence structure.

Treating store-weeks as independent leads to widespread rejection, whereas clustering by week yields substantially different results.

This is an important illustration of why covariance estimation matters. However, the move to week-level clustering does not address potential serial correlation across weeks.

The effective independent variation may be materially less than suggested by the number of store-week observations.

The paper also retains a BIC penalty based on the number of observations while estimating uncertainty from clusters, with a cluster-count penalty reported as a sensitivity check.

**Required revision:** For the orange-juice application, include a time-series-robust covariance estimator or a suitable block-resampling procedure.

Compare selection and specification-test outcomes under:

- Independent observations.
- Week-level clustering.
- A covariance estimator allowing dependence across weeks.

A complete asymptotic theory for clustered symbolic IV is not necessary. However, the empirical dependence structure should be addressed before using this application to demonstrate the reliability of the diagnostic.

---

### M19. Search randomness is too substantial to leave outside the default estimation procedure

**Location:** Sections 4.2, 5.5 and 8.4; Supplement S5.13 and S8.2.

> “The search is stochastic and is not seeded.”

The reproducibility exercises reveal considerable algorithmic uncertainty.

In the first evaluation, across four executions on the same simulated sample:

- The selected form is unchanged in only 78 of 152 cases.
- The verdict is unchanged in 121 of 152 cases.
- The selected functions remain within the stated tolerance in 124 of 152 cases.

The fifth evaluation is more concerning:

| Outcome across two searches | Agreement |
|---|---:|
| Selected functional form | 59/160 (36.9%) |
| Selected functions within 0.1 standard deviations | 103/160 (64.4%) |
| Amended verdict | 148/160 (92.5%) |

The function-level agreement fails the prespecified 70% expectation.

A procedure whose estimated structural function changes materially in roughly one-third of repeated searches on the same sample has substantial algorithmic uncertainty in addition to statistical uncertainty.

The high agreement rate of the amended verdict should also be interpreted carefully. A conservative procedure that frequently abstains can display high overall verdict agreement without reliably reproducing its positive conclusions.

The conclusion recommends repeating the search. However, repetition alone is not a complete decision rule.

**Required revision:** Specify a reproducible multi-search protocol, including the number of searches, computational budget, seed policy, candidate aggregation rule and treatment of disagreement.

Report the frequency with which a positive verdict remains positive across all repeated searches, not merely overall verdict agreement.

Pooling candidate sets, requiring cross-search functional agreement and withholding reassurance under material search instability are reasonable alternatives. Their operating characteristics should be evaluated.

---

### M20. The Monte Carlo design remains insufficiently representative of applied multivariate econometrics

**Location:** Sections 1, 4.2 and 5–8.

The five evaluations provide substantial evidence for one endogenous regressor under the particular simulated environments. However, the general presentation of the estimator is multivariate, while almost all the evaluation is univariate.

Only one two-regressor law receives substantial attention, and the eleven textbook templates are specific to the univariate case.

This matters because the candidate space, instrument-design problem, numerical optimization difficulty and identification requirements change substantially when multiple regressors are introduced.

The method also excludes exogenous controls from the functional specification. In practical demand, labour and production applications, this is a serious restriction.

**Required revision:** Choose one of two approaches.

The preferred approach is to add a modest but credible multivariate simulation involving one endogenous variable, relevant exogenous controls and an instrument structure that permits meaningful structural identification.

Alternatively, explicitly restrict the proposed applied method to univariate structural equations and present the multivariate formulation as an unvalidated extension.

The authors acknowledge the limitation. This is sufficient if the scope of the contribution is narrowed accordingly, but not if the paper is presented as a general solution for symbolic structural estimation.

---

### M21. The paper does not yet provide a satisfactory uncertainty measure for its primary applied outputs

**Location:** Theorem 2; Sections 4.4, 5.5, 6.2 and 9.3; Supplement S6.

The independent-sample inference experiment demonstrates that sample splitting does not solve functional-form misspecification.

Nominal 95% intervals computed for selected formulas cover the true structural function in only 46–58% of runs, depending on the evaluation point. Coverage is particularly poor when the selected functional form is wrong.

The authors appropriately refuse to present these intervals as valid structural-function confidence intervals.

The alternative band experiments also identify a serious difficulty:

- The cross-validated sieve band is too narrow to achieve nominal coverage.
- Increasing the sieve dimension substantially improves coverage but produces extremely wide bands.
- Bands constructed from accepted symbolic forms depend critically on true-form inclusion.

This is an important negative result. Nevertheless, it leaves the applied researcher without a reliable uncertainty summary for the functional quantities that motivate the method.

A computational econometrics paper can legitimately propose a point estimator without establishing uniformly valid post-selection inference. I would not require the authors to solve that broader problem.

However, the distinction between a point-estimation method and an inferential method must be reflected consistently throughout the paper.

**Required revision:** Either integrate an existing, appropriately calibrated nonparametric IV confidence-band method or develop a clearly labelled sensitivity envelope over accepted symbolic specifications and their parameter sets.

The latter need not be advertised as an unconditional confidence band.

At minimum, the recommended applied output should contain:

- The selected formula.
- A conventional comparison estimator.
- A measure of within-form uncertainty.
- A measure of across-form uncertainty.
- A warning that candidate-generation uncertainty remains unaccounted for.

---

### M22. The distinction between fixed-design Monte Carlo evidence and generalizable validation needs strengthening

**Location:** Sections 5.1, 6.1, 7.2 and 8.1.

The sequential commitment of simulation specifications is a useful safeguard against selecting favorable reported outcomes.

However, the five evaluations are not five independent replications of a fixed methodological proposal.

The second evaluation was designed after observing the first; the additional diagnostic was developed after observing the second; and the later evaluations were motivated by earlier findings.

This is a defensible iterative research process, and the authors describe it transparently. The concern is not that adaptation occurred, but how the resulting evidence is aggregated and interpreted.

In particular, the strong performance on the twelve laws examined in the third and fourth evaluations should not be treated as two independent validations across structural-law populations, because the fourth evaluation reuses those laws in new environments.

The fifth evaluation is therefore especially important, and its failure to meet both primary reliability expectations should receive greater weight in the overall recommendation.

**Required revision:** Present a concise evaluation chronology identifying:

- Which methodological components were fixed.
- Which were subsequently modified.
- Which structural laws were new.
- Which designs reused previous laws.
- Which outcomes were prespecified and which were descriptive.

Provide one consolidated summary of the final procedure, distinguishing developmental results, initial validation and external validation.

I would not insist on a sixth large simulation study unless the authors change the algorithm materially. Better synthesis and reporting of the existing evidence may be sufficient for this concern.

---

### M23. Replication material must be available to the referee, not merely described

**Location:** Replication statement, pp. 45–46.

> “[URL withheld in this review copy].”

The manuscript describes a substantial replication package, including simulation records, prespecification scripts, software versions, checksums, runtime information and machine-checked components of some proofs.

However, the repository itself is not available in the materials provided for this review.

It is therefore not possible to independently verify:

- Whether commitments preceded the relevant simulation searches.
- Whether every reported table is reproduced by the stated scripts.
- Whether failed searches or numerical errors are handled consistently.
- Whether the software implements the procedure described in the manuscript.
- Whether the formal proof files establish precisely the stated deterministic results.

There is no basis to allege that these materials are deficient. Equally, their existence and correctness should not be treated as independently established.

**Required revision:** Supply an anonymized replication package or anonymous repository access.

Provide a lightweight end-to-end example that can be run without reproducing the entire simulation project.

The manuscript reports approximately 185 hours of computation for the original experiments, with substantial additional computation for subsequent evaluations. A small runnable example is particularly important for a computational methodology paper.

The stochastic searches should also be reproducible under a documented seed policy wherever the software permits it.

## 3. Specific theoretical and internal-consistency audit

The manuscript makes a substantial effort to separate its theoretical results from its implemented procedure. I would not reject the theoretical contribution merely because it relies on standard GMM arguments or because it is conditional on candidate inclusion.

Nevertheless, the following specific points require clarification or correction.

### T1. Proposition 3 does not provide conditional 95% reliability of a positive verdict

The probability bound in Proposition 3(d) concerns a joint event involving true-form inclusion, agreement and structural-function error.

It is not a bound of the form

\[
P\bigl(
d_n(\hat f,f_0)>\tau
\mid
\text{concordance}
\bigr)\leq\alpha.
\]

The paper explicitly recognizes this in Section 3.4.

That qualification is correct and should be retained. However, the introductory description of the result in Section 3, which suggests that the selected function is close to the law “with that probability,” is less precise than the formal statement.

The conclusion also compresses the conditions of the proposition.

**Correction:** State the joint-event bound whenever summarizing the theoretical guarantee. Avoid translating it into a conditional reliability statement.

### T2. Proposition 4 is a result about local discrimination between particular forms

The local asymptotic comparison in Section 3.5 explains why a penalized GMM criterion may not consistently distinguish two competing forms under local alternatives.

It does not establish that the function will generally be identified before the functional form.

The function-level proximity of the competing forms is partly built into the local construction. It does not follow solely from their moment criteria being close.

Supplement S1.7 acknowledges this explicitly.

**Correction:** Describe Proposition 4 as an illustration of one mechanism producing functional-form ambiguity, not as a general explanation of all the empirical failures of form recovery.

### T3. The compactness argument requires the regularity assumptions, not merely bounded expression complexity

Lemma 1 relies on continuity into \(L^2(P_X)\), which follows from the envelope condition in (A3).

The proof strategy is appropriate under those assumptions.

However, summaries that attribute the identification modulus solely to bounded formula length and bounded constants should also mention the regularity and restricted-identification requirements.

The finite grammar does not establish identification by itself.

### T4. Distinguish true-tree inclusion from minimal-true-tree inclusion

Theorem 1 correctly distinguishes:

- Consistency of the estimated function when the candidate set contains a true tree with probability approaching one.
- Selection of a minimal true tree when the candidate set contains such a minimal tree with probability approaching one.

These are different conditions.

The abstract's formulation is not completely precise:

> “Selection is consistent only when a true form is among the candidates.”

The theorem provides sufficient conditions, not a complete characterization of necessity for every possible definition of consistency.

A sequence of selected functions may approximate the structural function without recovering an exact true form, particularly under a growing formula class.

**Correction:** State the exact conditional consistency result and distinguish function consistency from form-selection consistency.

### T5. Numerical consistency of principal results

The principal numerical claims I checked agree with the corresponding reported counts.

| Claim | Recalculation |
|---|---:|
| First evaluation: formula closer than sieve | 505/688 = 73.40% |
| First evaluation: form recovery | 253/688 = 36.77% |
| Random-law recovery | 16/288 = 5.56% |
| Original concordance accuracy at 0.1 | 292/371 = 78.71% |
| Original concordance accuracy at 0.2 | 352/371 = 94.88% |
| Second evaluation: accuracy at 0.2 | 161/200 = 80.50% |
| Third evaluation: amended accuracy | 98/101 = 97.03% |
| Fourth evaluation: amended accuracy | 50/53 = 94.34% |
| Fifth evaluation: original accuracy | 420/637 = 65.93% |
| Fifth evaluation: amended accuracy | 301/347 = 86.74% |
| Fifth evaluation: amended verdict frequency | 347/1,120 = 30.98% |

I did not identify a material contradiction between the headline counts examined and the corresponding sections and tables.

There are, however, minor presentation inconsistencies. For example, 161/200 is reported as 80%, although its exact value is 80.5%. A consistent rounding convention should be adopted.

The more important issue is not arithmetic but the interpretation of pooled accuracy, law-level accuracy, threshold normalization and conditional versus joint probabilities.

## 4. Minor concerns

### m1. Terminology for the reduced-form check

The name “reduced-form check” is potentially misleading because the statistic is constructed using an outcome residual, a control-function approximation, an instrument basis and residualized structural-regressor basis functions.

“Residual-projection check” or “control-function specification screen” would describe its construction more directly.

### m2. Terminology for the confidence set

“Formula confidence set” risks suggesting a set covering the unknown structural formula unconditionally.

“Candidate-form nonrejection set” would be more transparent for the implemented object, particularly given numerical minimization, guarding and the possibility that no true form is among the candidates.

### m3. Threshold justification

The thresholds 0.2 and 0.10 are methodological tuning parameters rather than universally meaningful economic tolerances.

Their selection is documented, but the paper should explain more clearly how an applied researcher should choose a tolerance when an economically relevant discrepancy is expressed in budget-share points, elasticity units or another substantive scale.

### m4. Formula complexity

The parameter-count penalty and node-count penalty should be illustrated using several pairs of algebraically related expressions.

This would help readers understand why the same mathematical relationship can receive different complexity scores depending on its representation.

### m5. Effective versus nominal parameter count

Repeated constants, redundant expressions and weakly active branches can make the effective parameter dimension smaller than the number of floating-point placeholders.

The distinction should be acknowledged when interpreting the complexity penalty as a BIC-type penalty.

### m6. Fixed integers

Clarify how numerical integers generated during symbolic simplification are distinguished from free numerical constants.

In particular, explain how this convention affects the operational classification of recovered functional forms.

### m7. Reporting unsuccessful runs

Provide a standardized table of numerical failures, non-finite formula evaluations, rejected candidate fits and singular weight matrices.

These events may be documented in the replication files, but aggregate reporting would make the computational performance easier to evaluate.

### m8. Runtime comparisons

Total project runtime is useful for replication planning but less informative for applied users than runtime per dataset.

Report median and upper-quantile runtimes for candidate generation, GMM refitting, confidence-set construction, the additional check and the complete procedure.

### m9. Formula visualization

The primary applications would benefit from plots showing the selected formula, alternative candidate fits, the sieve estimate and the empirical support of the regressor on a common scale.

Differences in slopes and curvature should be visible rather than communicated exclusively through expression strings.

### m10. Derivatives at kinks

For formulas involving minimum and maximum operators, explicitly define how derivatives and elasticities are evaluated at or near switching points.

The existence of a derivative almost everywhere does not resolve every practical issue concerning the reporting of economically relevant derivatives.

### m11. Weak-instrument terminology

Avoid interpreting strong conventional first-stage F statistics as evidence that nonlinear structural features are identified.

This distinction is important enough to be reiterated in the simulation table notes.

### m12. Descriptive p-values

Section 8.3 correctly notes that the multiple sign tests are descriptive and that failure to reject equality is not evidence of equivalence.

The use of language such as “parity” should therefore be moderated or supported by an explicitly defined practical equivalence margin.

### m13. Missing denominator details

For accuracy averaged across structural laws, state how laws with no positive verdicts are handled.

The denominator and weighting convention are essential to interpreting the 72% figure.

### m14. Rejected selected formulas

When the selected formula fails its own specification test, the presentation should prominently identify it as a rejected point estimate.

An applied user should not inadvertently report the selected formula as the preferred structural specification while overlooking its rejection.

### m15. Length and organization

The main paper is 69 pages and the supplement is 73 pages.

The methodological contribution is difficult to identify within the extensive sequence of development exercises, validation studies, qualifications and supplementary sensitivity analyses.

A revised main paper should concentrate on:

- The final estimator.
- The final diagnostic.
- The main theoretical results.
- The decisive baseline comparisons.
- One principal empirical application.
- A practical implementation protocol.

Much of the development history can be condensed without sacrificing transparency.

### m16. Abstract

The abstract contains too many numerical outcomes from successive evaluations.

It should emphasize the contribution, the principal positive result, the principal negative result and the limits of the diagnostic.

The failed law-level validation in the fifth evaluation should remain, as it is essential to understanding the reliability of the proposed screen.

## 5. Missing literature and insufficient engagement with existing work

The manuscript already cites much of the relevant literature on GMM model selection, weak identification, nonparametric IV, symbolic regression and post-selection inference. A generic demand for additional references would therefore be unhelpful.

The following areas deserve more focused engagement. Some concern genuinely additional references; others concern work already cited but not adequately incorporated into the methodology.

### 5.1 Nonlinear structural-equation search and automatic specification discovery

The literature on automatic econometric model selection is particularly relevant because the proposed method is an automated search over structural specifications.

The existing discussion of Hoover and Perez, Hendry and Krolzig, Leamer and White is useful but brief.

Additional relevant work includes:

- Hendry, D. F. and Doornik, J. A. (2014), *Empirical Model Discovery and Theory Evaluation: Automatic Selection Methods in Econometrics*.

The important comparison is not merely historical. Automatic model selection has developed concepts of search reliability, encompassing, model-selection mistakes and the distinction between discovering specifications and selecting among candidate models.

These concepts would strengthen the interpretation of symbolic IV's candidate-generation failures.

### 5.2 Weak identification in nonlinear GMM

The paper cites several foundational weak-identification results, including Stock and Wright, Dufour and Kleibergen.

Additional engagement with the following is relevant:

- Andrews, D. W. K. and Cheng, X. (2012), “Estimation and Inference with Weak, Semi-Strong, and Strong Identification,” *Econometrica*.
- Stock, J. H., Wright, J. H. and Yogo, M. (2002), “A Survey of Weak Instruments and Weak Identification in Generalized Method of Moments,” *Journal of Business & Economic Statistics*.

Andrews and Cheng already appear in the supplementary discussion. Their framework is relevant not only to overparameterized true trees but also to nonlinear candidate models with weakly identified constants and nearly inactive branches.

The paper would benefit from explicitly distinguishing weak identification of constants within a candidate family from weak discrimination between functional families.

### 5.3 Misspecified moment-condition models

The empirical setting in which every candidate is misspecified is central to the paper's eventual conclusions.

Relevant work includes:

- Hall, A. R. and Inoue, A. (2003), “The Large Sample Behaviour of the Generalized Method of Moments Estimator in Misspecified Models,” *Journal of Econometrics*.

Under misspecification, the population minimizer generally depends on the weighting matrix. Consequently, the common pilot weight is not merely a computational device: it helps define the pseudo-true target.

The manuscript should explain more clearly what structural approximation is being estimated when no candidate satisfies the moments exactly.

This discussion is particularly important because a formula that best approximates the law in \(L^2(P_X)\) need not minimize the population GMM criterion.

### 5.4 Identification-robust inference for functionals and confidence regions

The paper discusses confidence regions for moment-model zero sets, identification-robust inference and nonparametric IV confidence bands.

The relevant literature is already substantially represented through Chernozhukov and coauthors, Romano and Shaikh, Chen and Pouzo, and Chen, Christensen and Kankanala.

The missing element is methodological integration rather than another reference.

Specifically, the authors should engage with projection-based inference for functionals over admissible parameter sets as an alternative to comparing a single fitted parameter vector per form.

This is directly relevant to the proposed empirical reporting of elasticities.

### 5.5 Selective prediction, abstention and risk–coverage evaluation

The amended verdict is effectively a selective prediction mechanism. It issues a positive assessment for only a subset of estimated functions.

Relevant conceptual work includes:

- Chow, C. K. (1970), “On Optimum Recognition Error and Reject Tradeoff,” *IEEE Transactions on Information Theory*.
- El-Yaniv, R. and Wiener, Y. (2010), “On the Foundations of Noise-Free Selective Classification,” *Journal of Machine Learning Research*.

The paper is not a classification paper, but the distinction between conditional risk and the frequency of issuing a prediction is directly transferable.

This literature offers a useful framework for presenting the amended diagnostic without confusing empirical reliability with statistical confidence.

### 5.6 Instrument validity and sensitivity analysis

The paper cites Conley, Hansen and Rossi (2012), which is the appropriate starting point for examining modest violations of instrument exclusion.

Other relevant work includes:

- Nevo, A. and Rosen, A. M. (2012), “Identification with Imperfect Instruments,” *Review of Economics and Statistics*.

The primary revision should be empirical sensitivity analysis rather than additional literature review alone.

### 5.7 Symbolic regression benchmarking

A computational-methods paper involving symbolic regression should engage more directly with the literature on algorithmic benchmarking, search randomness, expression complexity and reproducibility.

For example:

- La Cava, W. et al. (2021), “Contemporary Symbolic Regression Methods and their Relative Performance,” *Proceedings of the Neural Information Processing Systems Track on Datasets and Benchmarks*.

This literature is relevant to the construction of random-law benchmarks, the use of multiple search seeds and the comparison of symbolic accuracy with exact functional-form recovery.

### 5.8 Economic heterogeneity and interpretation of IV estimands

The schooling application appropriately avoids a causal interpretation of the estimated profile over the entire schooling range.

Nevertheless, the underlying distinction between an additive homogeneous structural function and heterogeneous causal responses deserves greater emphasis.

Relevant foundational references include:

- Imbens, G. W. and Angrist, J. D. (1994), “Identification and Estimation of Local Average Treatment Effects,” *Econometrica*.
- Heckman, J. J. and Vytlacil, E. (2005), “Structural Equations, Treatment Effects, and Econometric Policy Evaluation,” *Econometrica*.

The purpose of this discussion would be to clarify the limits of applying symbolic structural estimation to economically heterogeneous populations, rather than to require an extension to nonseparable models.

## 6. Recommendation

**Major revision.**

I would not recommend acceptance in the current form at the *Journal of Applied Econometrics*, the *Econometrics Journal* or a comparable computational econometrics journal.

The problem is not an absence of novel asymptotic theory. The proposed journal category does not require that every methodological contribution introduce a fundamentally new statistical theorem.

Nor would I reject the manuscript simply because the algorithm fails to recover exact structural functional forms. The authors have appropriately abandoned that stronger claim.

The decisive issues are:

- The reliability of the implemented specification screen remains uncertain.
- The incremental value of symbolic search over simpler alternatives has not been established sufficiently clearly.
- The proposed empirical reporting protocol does not adequately capture the uncertainty surrounding its economically relevant outputs.

The manuscript establishes that symbolic expressions can be selected using IV moments and can sometimes provide useful low-dimensional approximations to structural functions. It does not yet establish that the complete proposed procedure is a sufficiently dependable default for applied structural estimation.

### The three changes that would most improve the paper

1. **Make the diagnostic computationally and statistically credible.**

   Audit the numerical minimization, calibrate the guarded statistic, distinguish representative-fit agreement from full accepted-set uncertainty, and report selective risk alongside the frequency of positive verdicts.

2. **Establish the incremental contribution of symbolic search.**

   Compare the complete method against template-only GMM, standalone IV distillation, direct moment-based search and oracle candidate inclusion under clearly documented computational budgets.

3. **Deliver a defensible applied reporting protocol.**

   Use the Mexican Engel-curve application to demonstrate full parameter-set sensitivity, instrument-exclusion sensitivity, search stability, coherent survey weighting and comparisons with conventional structural-function estimates.

### What is essential, and what is merely desirable?

| Essential before publication | Desirable but not essential |
|---|---|
| Numerical optimization audit | Global optimization theorem |
| Calibration or relabelling of the guarded test | General many-instrument asymptotic theory |
| Stronger template and distillation comparisons | Comparison with every modern IV algorithm |
| Functional uncertainty over accepted parameter sets | Uniformly valid unrestricted post-selection inference |
| Explicit search-stability protocol | Complete solution to symbolic-form discovery |
| Credible empirical sensitivity analysis | Full structural demand system |
| Accessible replication package | Extensive new high-dimensional applications, provided the scope is narrowed |

### Is this a finished, standalone piece of work?

**Not yet, although it is substantially beyond the stage of a preliminary methodological proposal.**

The paper contains a defined estimator, formal theoretical results, extensive simulation evidence, empirical illustrations and a described replication framework.

What remains unfinished is the integration of these components into a reliable applied method.

The existing simulations repeatedly identify limitations of the procedure, but the final recommended workflow does not yet resolve enough of those limitations. The paper has moved from claiming structural discovery to offering a parsimonious point estimate with a heuristic screen. That narrower contribution is potentially publishable, but it requires a correspondingly rigorous demonstration of when and why an applied researcher should use it.

If the revisions establish that symbolic search provides useful compression or improved structural estimation in clearly defined settings, and that its diagnostic can be interpreted without overstating reliability, the manuscript could become a worthwhile standalone contribution to computational econometrics.

If the stronger comparisons instead show that template-based GMM or straightforward nonparametric-IV distillation delivers essentially the same benefits with lower computational cost and less algorithmic uncertainty, the contribution would need to be reconsidered.

The appropriate publication standard is not whether symbolic IV recovers a visually appealing formula. It is whether the procedure provides economically useful information beyond simpler existing methods, with limitations and uncertainty that an applied researcher can understand and assess.

---

**Scope of this review:** The report is based on the supplied 9 December 2026 manuscript and supplementary material. I checked the principal reported numerical outcomes, relevant theoretical statements and selected appendix arguments. I have not independently reproduced the simulations, executed the implementation, verified the repository commitments or compiled the Lean proof files. Nor should this report be interpreted as an exhaustive line-by-line verification of every supplementary proof or a comprehensive external literature search. Those limitations should be addressed before a final publication decision.
