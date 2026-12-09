# Referee Report

**Paper:** Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity  
**Journal type:** Applied / computational econometrics (e.g., Journal of Applied Econometrics, Econometrics Journal, Computational Economics)

## 1. Summary of the claims

The paper proposes a procedure that generates candidate formulas by squared-error symbolic regression plus a fixed menu of textbook shapes, refits their constants by GMM on sieve instruments, selects one by an Andrews–Lu GMM criterion augmented by a per-node penalty, and issues an Anderson–Rubin-based “concordant / discordant / rejected” report on whether the non-rejected candidates describe essentially the same function. Theory for an idealized version shows consistency of selection when a true form is among the candidates and a local-result explanation of why the function is easier to pin down than the form. Four pre-registered Monte Carlo evaluations (laws inside and outside the formula class, with and without a later-added control-function check) and illustrative applications to Engel curves claim that the selected formula is often competitive with or better than sieve IV as a point estimate of the structural function when the law is short, that the positive report verdict is informative about function accuracy under additional conditions, and that the method yields transparent formulas rather than black-box curves.

## 2. MAJOR concerns

**M1.** The central theoretical guarantee (Theorem 1 / Proposition 1) is conditional on coverage—an event the paper itself shows occurs with low probability for non-textbook laws (57 % overall in Evaluation 1, 4–6 % for random draws from the grammar, zero in Evaluation 2’s thirty new laws). Section 3 and the abstract repeatedly state “selection is consistent when a true form is among the candidates, an event that no result here delivers.” The claim that the procedure “delivers a short formula that estimates the structural function” therefore rests almost entirely on the Monte Carlo, not on the theory. The theory does not deliver a usable guarantee for the cases the abstract and introduction present as the interesting ones.  
*Change required:* Either restrict all claims of consistency/recovery to the event of coverage (and report coverage rates as primary outcomes in every table), or drop the consistency language from the abstract/introduction and treat the method purely as a pragmatic search + diagnostic.

**M2.** The “concordant” verdict of the report is unreliable outside the formula class. In Evaluation 2, 39 of 200 positive verdicts (20 %) have selected functions farther than the report’s own threshold τ = 0.2 from the law; the same pattern reappears in Evaluations 3–4 (46 of 201 and 26 of 96). The paper acknowledges this and adds a control-function check after seeing Evaluation 2. The check improves the conditional error rate to ~3–6 % on the later samples, but (a) the threshold 0.10 and the spline dimensions were chosen on data already seen, (b) the check rests on a stronger assumption (equation (10)) that fails by design in two of the four cells, and (c) when the assumption fails the check withholds a large fraction of the correct positive verdicts (57 of 155 and 19 of 26). Section 7.1 and the abstract present the amended verdict as the solution; it is a post-hoc patch whose operating characteristics are only partially pre-registered.  
*Change required:* Either relegate the control-function check to an exploratory appendix and report only the original AR-based verdict, or re-run the third and fourth evaluations with the check rule frozen before any of those samples are drawn, and report power/size under both correct and incorrect CF assumptions as primary outcomes.

**M3.** Many of the numbers that appear in the abstract, introduction and conclusion are post-hoc counts or re-analyses performed after the results were seen (explicitly marked in Sections 5.3, 5.4, S5.*). Examples: the 95 % figure at τ = 0.2, the by-law breakdowns that reveal concentration of failures, the comparison of candidate generators that overturns the development-experiment ranking, the trimmed-distance versus untrimmed recomputations, and the pooled 148/154 figure across Evaluations 3–4. Pre-registration is valuable, but the abstract and the “what the instruments pin down” framing treat these numbers as confirmatory.  
*Change required:* Move every post-hoc count into a clearly labelled “exploratory” subsection or the supplement; restrict the abstract and the main claims to the exact pre-specified primary outcomes and denominators.

**M4.** The Monte Carlo design never includes modern machine-learning IV estimators (DeepIV, DeepGMM, adversarial GMM, kernel IV with data-driven regularisation, etc.) as baselines, only a cross-validated spline 2SLS and a simple penalised sieve. For a computational-econometrics journal that is the natural comparison class. The claim of “no detectable advantage overall” outside the formula class is therefore relative to a relatively weak nonparametric competitor.  
*Change required:* Add at least one state-of-the-art NPIV / ML-IV estimator (even if only on a subset of the designs) and report relative RMSE and derivative RMSE.

**M5.** The applications do not demonstrate usefulness to applied researchers. On the Mexican expenditure survey the two candidate sets return formulas of opposite curvature; each is declared concordant within its own set, the functions differ by at most 0.05 over the bulk of the sample, and the paper correctly refuses to call either “the” formula. The other illustrations (orange-juice demand, Angrist–Krueger) are summarised in one sentence each. No substantive economic conclusion is reached, no out-of-sample prediction exercise is performed, and no comparison with existing Engel-curve estimates is given beyond the observation that the functions are close.  
*Change required:* Either drop the applications or expand them into a genuine empirical exercise that shows how an applied researcher would use the selected formula and the report (e.g., elasticity calculations with the AR sets, comparison with published parametric and nonparametric estimates, sensitivity to instrument choice and to K).

**M6.** Implementation choices that matter for finite-sample behaviour (K ≈ n^{1/3}, constant bound C = 10, structure weight w = 0.5, trimming at 5 %, residual winsorisation cn = 5, pilot-sieve dimension grid) were tuned on the development experiments (Sections S8–S9). Those experiments used the pooled candidate set and earlier variants of the report; the evaluation supersedes them only partially. The gap between the idealized procedure of Section 3 and the procedure that is actually run (Table 1) is therefore larger than the paper acknowledges, and the reader cannot know how sensitive the reported frequencies are to these tuning constants.  
*Change required:* Provide a sensitivity table (or at least a short subsection) that varies K, C, w and the pilot dimension on the pre-registered evaluation designs and shows that the main qualitative conclusions survive.

## 3. MINOR concerns

**m1.** The writing is extremely dense; long sentences that pack three or four claims make the paper hard to read even for specialists. Several passages in Sections 3 and 5–7 would benefit from being broken into shorter paragraphs or bullet lists of the pre-specified outcomes.

**m2.** The report’s three verdicts are useful, but the paper never shows the actual formulas that are selected in the Monte Carlo (except by type). A short table of the most frequent near-duplicates would help the reader understand what “another form within 0.2” looks like in practice.

**m3.** Coverage and recovery are reported separately in the supplement (Table S3 etc.), yet the main text repeatedly collapses them. A single summary table in the main text that keeps the three events (coverage, recovery given coverage, function error) distinct would reduce confusion.

**m4.** The Lean formalisation of the deterministic steps of Proposition 1 is a nice touch, but it is mentioned only in passing; either expand the claim or move it to a footnote.

**m5.** The paper correctly notes that standard errors computed as if the selected form were known are not confidence intervals for the structural function (Section 5.5). The same caveat should appear in the applications section when any numerical values are quoted.

## 4. Missing literature

- Recent work on causal symbolic regression / theory-constrained SR that already incorporates instruments or invariance (the paper cites a few 2024–2026 pieces but does not discuss how its scoring of candidates differs from the constraint-based approaches).
- The growing literature on post-selection inference for GMM and for model confidence sets (Hansen–Lunde–Nason, Andrews–Guggenberger, etc.) beyond the brief mention of sample splitting.
- Practical guidance literature on nonparametric IV implementation (Horowitz, Chen–Pouzo, Chetverikov–Wilhelm) that discusses exactly the same tension between flexibility and stability that the formula-size bound is meant to resolve.
- Any systematic comparison with “distil a nonparametric IV fit into a formula” pipelines (Cranmer et al. style), which the paper mentions only as “the nearest existing route.”

## 5. Recommendation

**Major revision.**

The paper is not yet a finished, standalone piece of work suitable for a field journal in applied or computational econometrics. The pre-registration of four evaluations is a genuine strength, the distinction between function and form is valuable, and the report diagnostic is an interesting idea. However, the theoretical guarantees do not cover the empirically relevant regime, the original report has a high false-positive rate outside the formula class, the control-function patch is post-hoc, modern ML-IV baselines are missing, and the applications do not demonstrate practical usefulness.  

The three changes that would most improve the paper are:

1. Restrict all claims of consistency and of reliable positive verdicts to the settings and events for which the evidence is actually pre-registered and supportive; move post-hoc numbers out of the abstract and introduction.  
2. Either freeze the control-function check and re-evaluate it on fresh samples, or present it only as an exploratory diagnostic whose operating characteristics under CF failure are fully documented.  
3. Add at least one competitive modern NPIV/ML-IV baseline and expand (or drop) the applications so that an applied reader can see how the selected formula and the report would be used in practice.

Without these revisions the paper over-claims relative to the evidence it presents.
