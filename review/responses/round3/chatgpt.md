# Referee report

**Manuscript:** Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity  
**Version:** 8 December 2026  
**Recommendation:** Major revision

## 1. Summary of the claims

- The paper proposes generating symbolic formulas by squared-error search and textbook templates, refitting their constants by IV/GMM, and selecting a penalized common-weight moment criterion.
- Under fixed-dimensional moments, restricted identification and candidate coverage, the idealized selector consistently recovers a minimal true representation; local alternatives explain why form selection can remain difficult.
- An Anderson–Rubin-type confidence set and a candidate-agreement diagnostic are intended to distinguish informative from uninformative formula estimates, with an additional control-function check.
- Four sequential simulation exercises find advantages over sieve IV primarily for short-form structural laws, very poor recovery of randomly generated forms, and improved empirical precision of positive verdicts after the additional check.
- Applications illustrate sensitivity to candidate generation, specification, instrument variation and dependence rather than establishing a unique economic formula.

## 2. Major concerns

### M1. The principal theoretical guarantee is not a guarantee for the implemented diagnostic

**Location:** Sections 3.4, 4.3, Appendix A.4, Table 1 and Supplement S1.6; “the first two are covered.”

The implemented statistic uses a sample-dependent feasibility envelope, a winsorized covariance matrix with unwinsorized moments, and local minimization. These choices do not merely improve numerical stability: they change which models are accepted. Appendix A.4 expressly shows that the fixed-cap statistic has an inflated null distribution. The stated nominal 5% test can reject at roughly 9–16% for t3 errors, depending on K. The asymptotic repair requires the cap to diverge and conditions (E) and (R); the cap is five throughout the relevant simulations. Furthermore, a missed numerical minimum removes a potentially true candidate from the set. The simulation count of three exclusions among 391 covered runs is not a size study, especially because candidate inclusion is selective.

The effect is economically material: Section 5.3 reports 371 positive verdicts with the guards and 201 without them. The similar fraction of accurate positives does not establish that the guards preserve coverage or that either procedure is calibrated in other designs.

**Required revision:** Separate a nominally valid unguarded confidence set from a guarded heuristic, or calibrate the actual guarded statistic with a justified method. Report fixed-true-form rejection probabilities independently of candidate generation, including heavy tails, leverage, heteroskedasticity, weak identification and near-singular covariance. Vary the two guards separately, not only jointly. Quantify optimization failures using oracle starts and substantially more exhaustive searches. For uncertain optimization outcomes do not assert rejection from an upper bound on the infimum. The existing acknowledgement is candid but insufficient for a recommended diagnostic.

### M2. The operational definition of concordance is stronger in wording than in mathematics

**Location:** Proposition 3(d), equation (9), Sections 3.4 and 5.3; “every form that the data do not reject describes, to within τ, the same function.”

The code compares one minimizing fit per accepted form, not every accepted parameterization. An accepted tree can contain functions far from its minimizing fit. Interior projected AR intervals need not be narrow; checking that they do not touch ±10 is not a check of function identification. A singleton accepted tree satisfies cross-tree agreement vacuously. The paper acknowledges this in the Mexican application and reports a useful retrospective whole-set exercise (248 positives, 241 accurate, versus 371 and 352 under the default). These are different diagnostics, not interchangeable descriptions of one.

Proposition 3(d) requires within-tree identification at fixed K, approximate global minimization, a true candidate, and vanishing selected-tree moments. Its result is a joint-event bound, not conditional 95% reliability. Equation (9) is weaker still: it uses the best 90% of observations and a reference-function scale, rather than untrimmed structural error divided by the standard deviation of the truth. Those qualifications are stated in the body but not consistently reflected in the interpretation. Also, the event in Section 5.3 evaluated using the untrimmed simulation error is not literally the event in Proposition 3(d) or (9).

**Required revision:** Define a positive default verdict using function-space diameter or maximal distance over the entire accepted parameter set (including the selected tree), or explicitly call the present rule agreement of representative fits. Distinguish singleton, multi-form and parameter-ambiguous positives. Use identical distance, scale and trimming when empirically evaluating a theorem's event; show untrimmed loss separately. Validate the stricter procedure prospectively. I do not require a conditional-coverage theorem that the assumptions cannot support, but the report must not imply one.

### M3. The reduced-form check has a potentially substantial blind space even when its control-function assumption holds

**Location:** Section 7.1, equation (10); “the residual of a formula that misses a feature of the law has that feature.”

Let B denote the five-column spline in log X and H the span of the first-stage terms, control-function spline and selected-form gradients. The check measures a component of f0 − fhat in the residualized spline space, not its norm. Even with the exact control function and population projection, structural approximation errors orthogonal to that space are invisible. Errors lying in H are removed as well. Removing the gradient is particularly consequential for a misspecified selected form: deviations in tangent directions can be substantive structural errors, not just estimation noise. The paper acknowledges the invisible linear direction, but argues that IV moments detect it; weak or insufficient moments need not do so reliably at the sample sizes under consideration. Nothing establishes a lower bound relating the deviation to structural approximation error.

Moreover, if h is not represented by the finite control spline, its approximation error can induce spurious curvature. Estimated residuals, data-dependent selection and spline knots complicate the sampling-noise correction; a heteroskedasticity-robust coefficient covariance alone is not a general post-selection or generated-regressor correction. D1 and D9 are particularly favorable control-function designs. Failure of (10) can mask errors as well as generate false alarms, not just reduce positive verdicts.

**Required revision:** State precisely the population projection targeted by the check, including the nuisance approximation and its null space. Add simulations with (10) valid but nonlinear control functions poorly approximated by five splines, localized/high-frequency errors, and errors aligned with removed gradient directions. Include invalid-control-function designs that produce cancellation, not only the two existing alternatives. Compare cross-fitting or independent validation and sensitivity to nuisance dimensions. Treat the 0.10 rule as an empirically assessed screening device, not a certificate. No new limit theory is essential if the empirical assessment is convincing.

### M4. The 96% headline is a selected-subset frequency with limited independent validation

**Location:** Sections 7.3–7.5 and 9; “right about 19 times in 20 on these laws”; abstract, “6 such verdicts in 154.”

The arithmetic is consistent: 98/101 plus 50/53 gives 148/154 accurate positives; 225 correct original positives become 148, so 77 are withheld. The 72 original false positives become six. But only 154 of 672 runs on out-of-class laws receive the amended positive verdict (22.9%). Of the 154, 111 come from four laws with small λ. The fourth evaluation uses the same laws as the third and misses its 95% target. The two exercises therefore establish new-sample robustness for a fixed set of functions, not independent generalization across laws. The reported exact interval treating runs as independent cannot quantify uncertainty about a new structural law; the authors explicitly acknowledge this.

The relevant applied trade-off is not just positive predictive value: it is the probability of receiving a useful positive verdict, the probability of retaining a good estimate, and the false-positive probability across settings. At intermediate strength only 13 of 144 runs are positive. Under heteroskedasticity the rule also removes many truly accurate estimates, including correctly specified textbook formulas.

**Required revision:** Prospectively freeze the full pipeline and test it on a substantially larger independent set of laws and confounding mechanisms, with law-level summaries and an explicit target distribution over laws/designs if population inference is desired. Report the full accuracy-by-verdict contingency table, coverage/abstention, and performance at both 0.1 and 0.2. Report macro-averaged law-level results and uncertainty appropriate to the design, distinguishing fixed-law sampling uncertainty from generalization uncertainty. Do not interpret pooled conditional frequencies as broadly calibrated reliability. This is the central empirical claim and needs more than an acknowledgement.

### M5. Candidate generation is the main bottleneck, and the proposed search has no established advantage over simpler alternatives

**Location:** Sections 3.3, 4.2, 5.4 and 6.2; “nothing guarantees that it covers”; Supplement S1.2 and S9.10.

The squared-error generator is deliberately searching for the wrong population target under endogeneity. The paper's own example proves that it can omit all true forms even with unlimited data. Theorem 1 is conditional on a true candidate, and for minimal-form recovery specifically on a minimal true candidate. This is not a defect in the theorem, but is a serious practical limitation. The first evaluation finds recovery in 253/688 runs, only 16/288 for random laws. The second finds eight covered runs and zero recovered forms among 180 new random-law runs. Much of the apparent recovery advantage is supplied by the textbook menu.

The paper does compare six candidate sets in its first evaluation, so it would be incorrect to claim that templates or distillation were never tested. However, the subsequent misspecification and diagnostic evaluations focus on the chosen method. The method-selection rule defaults to the cheaper candidate set unless the pool wins significantly, which is not evidence of equivalence or optimality. Selection for form recovery is also not aligned with the eventual practical goal of accurate structural function estimation and honest abstention.

**Required revision:** On independent laws compare templates alone, distilled SR plus templates, plain SR plus templates, and a feasible IV-targeted or IV-screened search under matched computational budgets. Evaluate function error, derivative error, coverage of good candidates, diagnostic quality and runtime. Include an oracle best-in-generated-set function loss and a best-in-grammar approximation benchmark where feasible, to distinguish search failure, class approximation and selection error. Consider a diversity-preserving candidate rule rather than a single predictive winner per complexity. A search-consistency theorem would be welcome but is not a condition of publication in an applied methods journal.

### M6. The Monte Carlo classification of in-class laws is not consistent with the stated mathematical class

**Location:** Sections 2.2, 5.1 and 6.1; “finite on the support of X”; “q30, has a pole inside the support of the regressor.”

The formula class requires finite functions on the support and a square-integrable envelope. A pole in the interior of a continuously distributed regressor is generally incompatible with these assumptions; a nonremovable simple pole at positive density is not even square-integrable. Checking finiteness on a reference sample does not establish finiteness on support. Lognormal X also raises envelope problems for rapidly growing exponentials. The paper explicitly acknowledges some of these departures but still calls q30 an inside-class law and characterizes the first evaluation as well specified. A finite sample loss can exist when the population loss does not.

The recovery criterion also uses approximate numerical equality and a supplied constant budget rather than proving that the budget is p0, the minimum across all trees. The number of constants in one representation is an upper bound on p0. Simplification and literal fixed constants must be accounted for consistently. Thus empirical “minimal form recovery” is an operational proxy, not an exact measurement of the theorem's event.

**Required revision:** Audit every law for support, square integrability, admissible constants and canonical node count. Retain q30 in the registered results but label it outside the theoretical class and provide a sensitivity analysis excluding it from the in-class stratum. Separate empirical grammar compatibility from satisfaction of A0–A3. Explain how constant bounds and minimality were established; report recovery under several tolerances and verify alleged equivalences symbolically where possible. Do not silently drop difficult laws.

### M7. Some theoretical exposition is incorrect or materially incomplete, although the core finite-class consistency argument is plausible

**Location:** Sections 3.1, 3.3, 3.5 and Appendix A; “the analogous modulus is zero”; “consistency for the form arrives when n times the separation ... is large.”

(a) Lemma 1's compactness and separation proof is straightforward under A2–A3. The subsequent assertion about an L2 ball needs the infinite-dimensional compact-operator setting, a nonempty separated subset of the ball and suitable positioning of the center/truth. Section 2.1 gives relevant qualifications that are lost in the later general statement.

(b) Theorem 1(ii) requires availability of a *minimal* true tree, not simply any true tree. Section 3's opening summary and introductory/concluding wording should preserve this distinction. A nonminimal true tree may be the only available correct form.

(c) Proposition 4 is a pairwise local comparison, not a limit for selection from a stochastic multi-form candidate set. Its text says a near-duplicate is functionally close “by definition,” whereas small projected moments alone do not ensure small L2 error. The particular smooth local construction does ensure closeness to the common limit; that reasoning cannot be generalized to arbitrary empirically near-zero moment separations. Also, a wrong, simpler model must overcome a diverging BIC advantage: nδ merely large in an absolute sense is insufficient in local sequences, and comparison to κn matters. The appendix establishes the local comparison for a common efficient limiting weight, not for the actual finite-sample weight.

(d) The fixed-K qualification is made prominently but the implementation sets K approximately proportional to n^(1/3). Table 1 acknowledges the mismatch. Likewise, data-dependent quantile knots and sample-based domain restrictions are not covered. The consistency argument for the ideal procedure should not be described as a result for the implemented tuning rule.

**Required revision:** Correct these statements, explicitly distinguish projected-moment closeness from functional closeness, and give the relevant penalty-versus-separation condition when discussing local model selection. Present a genuinely fixed-K implementation option with fixed or independently determined basis functions, along with a sensitivity comparison to the practical K rule. A many-instrument theorem is optional; accurate delineation of what has been proved is mandatory.

### M8. The nonparametric comparison is too narrow for the claimed practical niche

**Location:** Sections 5.2, 6.2, 7.4 and 9; “the same curve is the nonparametric IV estimate”; Supplement S6, S7 and S9.2.

The main baseline is a sieve 2SLS pilot with four to ten spline terms selected by held-out moment loss. This is a legitimate baseline, not a straw man by definition. However, it is also a component of the method and may be too restricted for some oscillatory laws. Moment-based cross-validation does not directly target L2 structural risk. A second penalized sieve appears in evaluation two and beats the formula under intermediate instruments; kernel IV and DeepIV occur only in development. Later evaluations revert to the primary sieve comparison. The paper acknowledges this, but the advantage of regularization through formulas is central to the contribution. The claim of “parity” outside the class should mean absence of detected advantage, not equivalence: no equivalence margin or adequately powered test is supplied.

**Required revision:** Carry the penalized sieve and at least one well-implemented modern NPIV regularization method (e.g. data-driven sieve dimension/regularization or kernel IV) through the independent evaluation. Match validation information, report tuning grids and computational costs, and present paired structural loss distributions with law-level aggregation. Include a straightforward control-function spline comparator in designs where equation (10) is valid, clearly marking its extra assumption. Measure performance on fresh evaluation draws and derivatives. It is not necessary to implement every deep-IV or adversarial estimator.

### M9. The economic application does not yet demonstrate a defensible substantive use of the method

**Location:** Sections 8.1–8.3, especially 8.2; “conditional on the exclusion restriction”; “No formula for this Engel curve, and no statement about its curvature, is a finding.”

The Mexican illustration is informative about instability, but it does not show that the method can recover an economically meaningful structural curve. Earnings may affect food shares through labor supply, time allocation, household composition or other channels not represented by total expenditure alone. The paper itself finds substantial heterogeneity across household sizes and disappearance of the quadratic rejection within size groups. This makes omitted composition an actual explanation of the headline rejection, not merely a generic caveat. The application ignores survey weights and includes no covariates in the formula. Its estimand is not clearly a population Engel curve, and conditioning on positive wage income/expenditure also changes the target population.

The two selected food-at-home formulas have opposite curvature, and the difference reaches about 0.047 in budget-share units on the central 98% of expenditure. Close average fit does not settle marginal effects. The calibrated simulation in S10.3 assesses power under planted laws and the chosen residual mechanism; it cannot establish exclusion validity, survey representativeness or robustness to omitted heterogeneity. Clustering by PSU is not a complete treatment of a complex survey design. Also, the reduced-form check has not been validated on dependent samples and equation (10) is not defended for the application.

**Required revision:** Either give a credible conditional estimand with household covariates/stratification and survey design treatment, or explicitly recast this as an algorithmic stress test and add a more defensible empirical demonstration. Report combined candidate-set agreement, out-of-sample moment performance and uncertainty for economically relevant functionals, not only curves. Assess sensitivity to household composition, survey weighting and instrument assumptions. The existing restraint about curvature is appropriate and should be retained; it does not substitute for a substantive application.

### M10. Dependence and discrete-instrument implementations need additional safeguards

**Location:** Sections 4.5 and 8.3; “would weaken the tests further”; Supplement S2.3 and S10.4–S10.5.

The orange-juice illustration shows that the answer changes drastically with the clustering unit. Weekly common cost shocks imply that clustering by store alone is inappropriate, but week clustering is not automatically sufficient with serial dependence, store-specific shocks or cross-sectional dependence. The claim that HAC would necessarily weaken the tests is not justified: serial covariances can have either sign and the selection ranking may also change. The schooling illustration permits candidates with as many or more constants than independent moment conditions; this defeats the intended discriminatory role of the S statistic. Full rank alone does not ensure a solution to an arbitrary moment vector in a bounded parameter domain; local surjectivity requires a feasible interior neighborhood and appropriate proximity.

The paper acknowledges both problems. Negative stress tests are valuable, but cannot validate the dependent-data or discrete-instrument procedure in their present form.

**Required revision:** For orange juice report appropriate serial-dependence-robust moment covariance sensitivity and justify the dependence structure. For discrete instruments enforce an effective moment-rank versus parameter-count cap (or explicitly classify underdetermined models), and examine Jacobian rank. Recompute the schooling illustration under that rule. Explain whether the relevant BIC scale is observations or independent clusters rather than merely showing a sensitivity calculation. Avoid causal interpretation of a global schooling profile from local variation without additional assumptions.

### M11. Function uncertainty remains unresolved; the distinction between a formula estimate and an inferential deliverable must be operational

**Location:** Sections 4.4, 5.5, 6.2 and Supplement S5.12 and S6; “reports no interval for the structural function.”

Sample splitting addresses reuse of data for estimation, not model misspecification. The manuscript correctly reports poor coverage (46–58%) for selected-form intervals and does not present them as structural confidence intervals. The supplement's sieve bands also treat selected dimensions as fixed and do not implement modern bias-aware/data-driven methods; the sampled formula-set band cannot be assumed to enclose the entire accepted set and depends on true candidate availability. For out-of-class laws, the formula band covers in only 134/440 runs. The paper acknowledges this limitation accurately.

The problem for an applied journal is that the recommended output has no reliable measure of uncertainty in levels or derivatives. A positive diagnostic cannot replace such inference, particularly in the application where opposite curvature is compatible with the instruments.

**Required revision:** Provide a usable uncertainty protocol: implement a defensible NPIV band or clearly separate the formula as a descriptive approximation to an IV estimate with independent inference, giving simultaneous bands or intervals for relevant functionals where assumptions justify them. If this is not feasible, narrow the contribution to point-estimation and screening, remove any suggestion of inferential assurance from the operational report, and make the lack of valid uncertainty prominent in the application. A new theory of formula confidence bands is desirable, not mandatory.

### M12. Replication and optimization must be auditable at the level of the final method

**Location:** Sections 4.1–4.2, 5.1 and 9; “the search is stochastic and is not seeded”; Supplement S5.13 and S9.8–S9.10.

The distinction between development, commitments before searches, commitments during searches, and retrospective analyses is important and largely clear. The paper's first method-naming rule was committed while searches were running; the fourth evaluation also had trial runs before commitment. These are not evidence of misconduct, but they require exact provenance to support the claimed separation. More importantly, unseeded stochastic searches make exact reproduction of candidate-level results difficult. The report depends on candidate membership and optimization, so merely reproducing the DGP seed is insufficient. Repeated-search sensitivity is measured retrospectively, not as part of the final prospective protocol.

**Required revision:** Supply a frozen versioned archive with environment lockfile, candidate fronts, optimizer starts/statuses, ranks, every accepted fit and relevant rejected fit, random seeds or documented nondeterminism, and scripts rebuilding all tables from raw records. Record which decisions were frozen at each commit and which trials were excluded. Include a deterministic or statistically reproducible mode and assess repeated searches prospectively. The existing repository claim is not independently verified in this review; the revision should make verification possible without relying on mutable repository state.

## 3. Minor concerns

**m1. Numerical reconciliation.** The key headline arithmetic I checked is consistent: 505/688 = 73.4%; 253/688 = 36.8%; 16/288 = 5.6%; 292/371 = 78.7%; 352/371 = 94.9%; 161/200 = 80.5%; 148/154 = 96.1%. The fourth evaluation's 50/53 = 94.3% is below 95%, as disclosed. The 69 withheld accurate positives in invalid-control-function designs are 50 from evaluation three plus 19 from evaluation four. No discrepancy in these counts is alleged. Use consistent rounding (e.g. report 80.5% or explain the 80% rounding convention).

**m2. Abstract denominators.** Label 688 as one-regressor runs, and 440, 384 and 288 as the relevant out-of-class subsets, not the complete evaluation sizes. The abstract is unusually dense; report the number of laws as well as runs and state that evaluations three and four share laws.

**m3. Formula units.** In equation (9), the normalizer is the reference fit's standard deviation with a floor; the simulation errors use the truth's standard deviation. Replace generic references to “the threshold” with the exact scale and loss. A relative threshold is particularly unstable for nearly constant structural laws.

**m4. Terminology.** Reserve “Hansen's J test” for a statistic with the appropriate reference distribution; the common-pilot-weight selection score need not have that distribution. The distinction is stated in Section 2.3 but should be maintained in table headings and code output.

**m5. Search grammar.** Provide a single reproducible definition of node counts, free versus fixed literal constants, and allowed powers, including canonicalization of subtraction/division and min/max. Clarify whether templates are always admissible under the search's size and constant bounds.

**m6. Instruments.** Report effective K after rank reduction and numerical singularity tolerance for each design. State the exact rounding convention in the n^(1/3) rule. First-stage F for log X is not a sufficient measure of the strength of all nonlinear moment directions; Supplement S5.7 is helpful but the practical report should not imply otherwise.

**m7. Model rejection versus discordance.** The three-category reporting scheme is useful, but a rejected selected model can coexist with acceptable alternatives because selection and testing use different objectives. Explicitly specify what the practitioner does in that case, and avoid silently replacing the selected estimate after observing the test.

**m8. Formula support.** In the Mexican example the pool's formula tends to a negative share at sufficiently large x, despite being close to other curves in the displayed interval. Label the valid empirical support and avoid extrapolating Engel curves or interpreting derivatives outside it. The same applies to formulas with poles and switches.

**m9. Loss reporting.** Report median and upper-quantile paired losses, not only win counts. A method can win frequently by tiny margins while losing badly in a few runs. The local-wave example in Section 6.3 illustrates this directly.

**m10. Multiple comparisons.** The numerous paired tests and retrospective sensitivity analyses should be labeled exploratory where appropriate. Avoid interpreting a non-significant difference as equivalence. Distinguish tests conditional on the fixed design grid from inference over laws.

**m11. Presentation.** The main text, appendix and supplement are long relative to the empirical method. Consolidate the actual algorithm, a schematic of its output and the main limitations in the main paper. Move secondary theoretical results that do not support the implemented procedure to a clearly optional supplement. This is an editorial suggestion, not a publication condition.

## 4. Missing literature and comparisons

The paper already cites the standard GMM model-selection, weak-identification, NPIV, post-selection and symbolic-regression literatures extensively. In particular Andrews and Lu (2001), Stock and Wright (2000), Chen and Christensen (2018), Chen et al. (2025), Newey et al. (1999), and the main modern IV learning methods are not missing citations. The issue is often failure to operationalize the relevant comparison rather than failure to cite it.

The following are targeted additions or connections to check against the final bibliography; bibliographic details have not been independently verified online:

- **Imbens and Newey (2009), “Identification and Estimation of Triangular Simultaneous Equations Models Without Additivity,” Econometrica.** Clarify the conditions under which a first-stage residual is an adequate control, rather than a more general conditional-rank control. Especially relevant to the heteroskedastic first stage.
- **Blundell and Powell (2003), “Endogeneity in Nonparametric and Semiparametric Regression Models.”** Connect the reduced-form check to control-function identification and feasible semiparametric estimation, including a direct control-function benchmark in appropriate designs.
- **Chernozhukov et al. (2018), “Double/Debiased Machine Learning for Treatment and Structural Parameters,” The Econometrics Journal.** Relevant to nuisance estimation and cross-fitting. It does not by itself validate a post-selection nonparametric diagnostic; explain which orthogonality properties would actually be needed.
- **Gourieroux, Monfort and Trognon (1984), “Pseudo Maximum Likelihood Methods: Theory,” Econometrica.** Useful conceptual connection for pseudo-true targets under misspecification. Here the target depends on the projected moment criterion and common weighting, not necessarily best L2 approximation.
- **Andrews and Soares (2010), “Inference for Parameters Defined by Moment Inequalities Using Generalized Moment Selection,” Econometrica.** A useful comparison in discussing set-valued inference and the dangers of replacing confidence regions by representative points; not a direct substitute for the paper's equality-moment test.
- **Deaton and Muellbauer (1980), “An Almost Ideal Demand System,” American Economic Review; Banks, Blundell and Lewbel (1997), “Quadratic Engel Curves and Consumer Demand,” Review of Economics and Statistics.** Put the empirical curvature question in a demand-system context, including composition, adding-up and economically interpretable restrictions. Check whether these are already cited in the application or supplement before adding duplicates.
- **Existing cited literature that warrants stronger engagement:** bias-aware and data-driven NPIV inference; conditional weak-IV specification tests; consistent conditional-moment tests; and distillation of learned structural functions. The paper discusses many of these but does not benchmark them in its final evaluation. At least one concrete alternative diagnostic and one stronger regularized IV comparator matter more than additional citations.

## 5. Recommendation

**Major revision.** For an applied/computational econometrics journal I would not demand a new asymptotic theory for symbolic search. The core finite-model GMM argument is not itself a major contribution, as the authors acknowledge. The publication case must therefore rest on a reproducible procedure with a clearly delimited empirical advantage and a diagnostic that an applied researcher can interpret correctly. At present the main proposed diagnostic depends heavily on uncalibrated guards, comparison of representative fits, and a screening projection whose generalization is tested on too few independent laws. The economic application offers a useful warning but not a compelling positive demonstration.

The three changes most likely to improve the paper are:

1. **Repair the diagnostic and its interpretation.** Separate valid inference from guarded heuristics, compare all accepted functions rather than only representative fits (or label the weaker rule exactly), and document the reduced-form check's blind directions and false-positive behavior.
2. **Conduct a genuinely independent final evaluation.** Freeze all choices, generate a broader collection of new laws, compare the simple template and distilled/IV-aware candidate generators with strong regularized IV baselines, and report law-level uncertainty, abstention and structural errors. Audit theoretical admissibility of every simulated law.
3. **Deliver a defensible applied workflow.** Provide a substantively justified application with a clearly defined estimand, appropriate covariates and dependence treatment, function/functional uncertainty where possible, and a frozen reproducible implementation.

**Is it a finished standalone piece of work?** Not yet as a recommended general-purpose applied methodology. It is a substantial experimental study of a restricted formula-selection procedure, and several negative findings are already clearly stated. Those findings should remain. A publishable narrower paper could present the method as a parsimonious IV point estimator with explicitly heuristic screening, supported by independent comparisons and one credible illustration. A broader paper promising reliable structural-function diagnostics requires the additional validation described above.

**Scope of review:** This report is based on the supplied manuscript and supplement, including the relevant theoretical statements and proof passages, simulation descriptions and reported application checks. I have not independently executed the replication code, authenticated the repository commits, verified every table cell, or completed an exhaustive line-by-line proof and bibliography audit. The numerical reconciliation in m1 is a check of the specified headline counts, not a certification of all reported results. The literature suggestions are candidates for verification rather than a claim that every reference is absent.
