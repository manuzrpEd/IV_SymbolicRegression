# Referee report for Empirical Economics

**Manuscript:** "Symbolic IV: Selecting Economic Functional Forms under Endogeneity" (anonymous review copy dated 21 December 2026, 46 pages, with a 29-page supplement)

I read the whole paper, including Appendix A, and the supplement sections the paper refers to (S1, S2, S6, and Tables S9 to S12 and S27 to S32). I recomputed the counts and ratios quoted in the abstract, introduction and conclusion from Tables 1 to 11 and the supplement tables. I did not check the code or rerun anything.

---

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, candidate formulas (a library of economic forms, textbook templates, symbolic-regression output) are fitted by NLS beside a spline in first-stage residuals and selected by BIC. Two tests (lack of fit against a CF spline, and a J test on the instrument moments) decide whether the formula or the spline is reported.
2. With a fixed finite candidate list that contains a true form, and a correctly specified fixed-dimension control function, selection is consistent, the constants are root-n normal with a first-stage-corrected variance, and both tests are asymptotically chi-squared (Proposition 1, Theorem 1, Corollary 1).
3. In a first pre-specified Monte Carlo (54 laws, 971 samples) all ten expectations are met. Elasticity errors are a half to a third of the CF spline's, and selection-repeating bootstrap intervals cover in 92% and 85% of cases.
4. In a second pre-specified Monte Carlo (72 laws, harder designs) seven of fourteen expectations fail. The gain shrinks with noise and vanishes with a weak first stage, coverage falls to 82% and 76% (66% and 64% with a weak first stage), and formulas far from the truth pass the tests.
5. In a pre-specified application to food Engel curves on three samples, a two-constant formula is reported on each with intervals about half the length of the spline's. The form is not stable across half samples, and on the British samples Working–Leser passes the same tests. An earlier post hoc Mexican application reports a formula for one share of eight.

---

## 2. MAJOR concerns

### M1. The paper's object, a selected functional form, is not what the procedure delivers; the title and framing overclaim. — rewrite (plus the computation in M2)

**Where.** Title ("Selecting Economic Functional Forms"); abstract ("We propose a procedure that chooses it"); Section 1 ("This paper lets the data choose the form"). Against these: Section 6.1 ("The reported formula is usually not the true form", selected in 32% and 31% of samples); Table S12 (the same form in three reruns of the search in 10 of 54 samples); Section 7 (the form of the whole sample is selected on 4, 2 and 0 of 10 halves); Section 8 (the one reported formula appears in one run of three); and the Conclusion ("It is not a method for finding the law").

**Why it is a problem.** The evidence in the paper shows that the form is not identified by samples of applied size, and is not even reproducible on the same sample because the search is stochastic. What survives is a low-dimensional smoother whose elasticities are stable. The selling point of a formula over a spline (a readable expression, comparable across studies) is exactly the part that does not replicate. The paper says this honestly in the body and the Limitations, but the title, abstract opening and introduction still sell form selection. The acknowledgement is not enough, because the framing contradicts it.

**Change required.** Reframe as "parsimonious parametric approximation of a structural function under a control function, with a fallback". Or report a set of forms not distinguished by the data (the paper already cites the model confidence set) together with the range of the elasticity over that set. State in the abstract that the written form is not reproducible across runs of the search on the same data.

### M2. The paper's own results show model averaging beats the selected formula, and the natural simple competitors are missing or computed only post hoc. — computation

**Where.** Section 6.1, "The average by BIC is more accurate than the selected formula" (338 samples closer against 189; elasticity errors 0.038 and 0.049 against 0.040 and 0.062). Table 5, E14 (124 against 60). Section 6.3 (0.095 and 0.110 against 0.209 and 0.253 when the condition fails). Table S9 is labelled "computed after its results had been read".

**Why it is a problem.** If the form is unstable (M1) and the BIC average is more accurate in both evaluations, and far more accurate when the CF condition fails, the case for reporting one selected formula rests only on readability, which M1 undermines. The average is dismissed because "it is not a formula with a few constants" and is worse outside the class. But a pretested average (the average if the tests pass, otherwise the spline) is never evaluated.

Three baselines an applied reader would actually use are also absent:

- **(a) A BIC-chosen low-order polynomial or fractional polynomial in log x with the same control function.** In the application the quadratic in logs passes in 15 of 21 units and Working–Leser in 10 of 21 (Table S30). This is the real alternative to the procedure, not the translog 2SLS.
- **(b) The pretested BIC average**, with coverage for its bootstrap interval.
- **(c) A procedure without the symbolic search, with full inference.** Table 3 shows that for listed laws the searches add nothing (0.050, 0.093, 0.054 without them against 0.054, 0.092, 0.065 with them). The whole reproducibility problem comes from them.

**Change required.** Add (a), (b) and (c) to both evaluations, with accuracy, verdict rates and coverage, and to the Engel application. If (b) dominates, it should be the recommended output, with the selected formula as a description.

### M3. Reported 95% intervals do not have 95% coverage, have no theory, and are sold in the abstract of the application as a gain. — computation

**Where.** Section 2.3: "a device ... not one for which we have a theorem". Table 4: 85% for laws on no list, and 84% and 70% with weaker instruments. Table 8: 82% and 76% pooled, 66% and 64% with a weak first stage, 30% outside the class, 64% near it. Interior-average coverage is as low as 53% and 50% (Table 8, weak first stage).

**Why it is a problem.** The headline benefit in the application, "an interval for the expenditure elasticity about half as long as the spline's", is only a benefit if the short interval is valid. The simulations say it under-covers whenever the design departs from the base one, and by a wide margin near and outside the class, which is the situation one cannot rule out with real data. The bootstrap does not repeat the first step's tuning, the library ranking, the searches or the two pretests, and coverage is computed conditional on a formula being reported. Seven of the fourteen second-evaluation expectations failed, and the intervals are among them (E11). The paper acknowledges all of this in Limitations. The acknowledgement is honest, but it is not enough for a method whose product is "a formula with intervals".

**Change required.** One of the following:

- a bootstrap that repeats the whole pipeline, including the tests and the library ranking, with the searches replaced by a deterministic candidate set (see M2c), shown to cover at least 90% in all condition-holds designs;
- intervals that are the union over all candidates within a BIC band or passing both tests, with their coverage reported;
- drop the label "95% interval" in favour of an explicitly calibrated statement, and remove "shorter interval" as a claimed gain in the abstract and conclusion.

Table S11 (ten forms instead of five gives two more points of coverage) shows the present choice of five was not tuned for coverage.

### M4. The Engel-curve application teaches nothing economically, and several of its "met expectations" are mechanical. — computation and rewrite

**Where.** Section 7, Tables 9 and 10, Tables S27 to S32.

**Why it is a problem.**

- **(i) The lack-of-fit test is vacuous on the British samples.** The cross-validated first step has one column in log x: "the nonparametric first step is itself the Working–Leser form" (Section 7), so "the lack-of-fit test has nothing to detect" (p = 1.000 in Table 10). This happens in 9 of 21 units (Table S30). There, "passes both tests" means "passes the J test", and the "check of the control-function condition" is numerically the J test of Working–Leser (Table 10: check p = 0.530 and 0.870, identical to the Working–Leser J p-values). A1 ("a formula is reported") and the statement that the check does not reject on any of the three samples are therefore close to automatic on those samples. The paper says the first part in "What the formula adds"; it does not say that the check is the same statistic.
- **(ii) The interval comparison in A5 is against a spline the data did not choose.** The comparison is with "the spline with less smoothing" (six columns), while cross-validation chose one column. The honest comparator on the UK samples is Working–Leser with the control function, whose delta-method interval ([0.57, 0.70] for 1980–82, Table S28) is the same as the reported one ([0.56, 0.69]). "0.53 to 0.57 times as long as those of the spline" is thus a comparison of a two-parameter fit with a deliberately undersmoothed one. That a parametric interval is shorter is not a finding.
- **(iii) No covariates and questionable exclusion.** "No covariate is used ... the regional dummies of the Italian file are left out", while the Italian instrument is "the log of the average male wage of the region and population area". Regional wages are correlated with regional food prices and tastes, so without regional controls the exclusion restriction is not credible. The Italian elasticity of 0.14 (interval −0.06 to 0.29), with −0.02 at the upper quartile (Table S29), is implausibly low for food and is not compared with any published estimate for this sample. Pooling households with different numbers of children ignores the shape-invariant specification of the paper the first sample is taken from.
- **(iv) Measurement error.** The Italian data come from a paper whose point is that expenditure is both endogenous and mismeasured. A control function does not correct classical measurement error in a nonlinear Engel curve (the paper cites Hausman, Newey and Powell 1995 but does not discuss this). The 1980–82 file has expenditure and income "rounded to ten pounds", taking 33 and 43 values. That is coarsening error in both regressor and instrument, and a discrete support for which Lemma 1 does not apply; this is not discussed.
- **(v) Hard-wired elasticities.** Several selected forms fix the elasticity at x = 1 by form: a·e^(−x) gives exactly 0 (two Italian child groups, four Italian halves, reported as "0.00 [0.00, 0.42]"), and 0.0143x gives exactly 2 (fares). The estimate is then decided by the discrete choice of form, the bootstrap distribution is a mixture with atoms, and the point estimate sits at the endpoint of its own interval. This is acknowledged for kinks (averages should be reported) but not as a general defect.
- **(vi) Nothing is learned.** The paper states "it does not show a discovery", and A3, the only expectation about the form, failed. In the only fresh, strongly instrumented sample (UK 1980–82) the answer is Working–Leser. The Italian finding (Working–Leser rejected) rests on the weakest instrument (F = 109 with 83 clusters; F = 15 in one group) and the least credible exclusion.
- **(vii) Dimension.** The relevant simulation result for d = 1 listed laws is unfavourable: Section 6.4, "With one regressor the median error is 0.101 against 0.094 for the spline". The application is exactly d = 1.

**Change required.**

- (a) Run the lack-of-fit test against a fixed richer basis (the paper already uses one for the intervals), so that it has degrees of freedom in every unit.
- (b) Compare intervals with Working–Leser and quadratic-in-logs with the control function, and with the cross-validated spline.
- (c) Add demographic controls and, for Italy, regional dummies or a defence of the exclusion without them; show the first stage.
- (d) Compare the elasticities with the published estimates on the same three files.
- (e) Discuss measurement error and rounding.
- (f) Choose an application where functional form matters economically and d ≥ 2 (gasoline demand with price and income, on which the program "was tested", would be the obvious one), or one with a known nonlinearity (leisure, alcohol and clothing in these same files, where Working–Leser is rejected in Table S30, are more informative than food and are relegated to the supplement).

### M5. The second application (Mexico) undermines the method and is not evidence for it; in its current form it should not be in the main text. — rewrite

**Where.** Section 8. "This application is post hoc"; "One share of eight has a formula"; the check "rejects the condition for six of the eight shares"; "The formula of (8) is reported in one run of three".

**Why it is a problem.** The maintained assumption is rejected for six of eight outcomes. The one reported formula, 0.139/max{max(2.734, e + log h)/e, log h}, has no economic interpretation: it adds pesos to the log of household size and is not invariant to the unit of e. It is not reproduced when the search is rerun. Its "95% interval" for the average elasticity (1.85 to 1.91) excludes the spline's 1.93, while the pointwise interval has length zero. The food-at-home interval for the fifth member "does not contain the estimate of the spline". Three shares have 39 to 59% zeros, for which an additive-error conditional-mean model is not appropriate. Three of sixteen half-sample formulas pass while only one of eight full-sample formulas does, which simply shows that passing the tests is a matter of power. The paper acknowledges each of these, but the section then amounts to twelve paragraphs of caveats around no result.

**Change required.** Move the section to the supplement as a documented stress test, or cut it to one paragraph ("at n = 32,000 the tests reject nearly everything and the CF condition is rejected"). Remove it from the abstract-level narrative and the introduction.

### M6. The procedure is not invariant to the units of the regressors, and BIC parsimony depends on that arbitrary choice. — computation

**Where.** Section 7, "x is total expenditure divided by its sample median"; Section 8, "e, in tens of thousands of pesos"; selected forms such as 0.824e^(−x), (0.296x^0.357)^x, x + 3.98e^(−x), max(2.734, e + log h)/e.

**Why it is a problem.** The search class treats the regressors as pure numbers. A form such as a·e^(−x) has one constant only because the scale of x happens to be 1 at the median; with x in pounds the same curve needs two constants and a different BIC penalty. The selected form, the count of "two constants", the pass/fail verdict and the elasticity (see M4 (v)) therefore depend on the normalisation. Nothing in the paper shows invariance or reports sensitivity to it. In the simulations the regressors are log-normal around 1 by construction, and the laws are drawn in those units, which flatters the procedure.

**Change required.** Either give every regressor a free scale constant in every candidate (counted in BIC), or rerun the Engel application and a subset of the simulations with x rescaled (by the mean, by ×10, in raw currency) and report how often the form, verdict and elasticity change.

### M7. The domain in which the method works is narrower than applied practice, and the applications sit outside what the simulations validate. — computation (small) and rewrite

**Where.** Section 5.2 (first-stage R² of one half; "weaker" instruments have F of about 160, 55 jointly at d = 3). Section 6.4 (weak first stage "π = 0.2 and an F statistic of about 40/d", where 42% of reported formulas are within 0.2 and coverage is 66% and 64%). Section 6.1, signal-to-noise thirds (lowest third: 48 of 84 reported formulas within 0.2). "When to use it" in the Conclusion.

**Why it is a problem.** F between 13 and 40 is ordinary, and by conventional standards comfortable, in applied IV. The paper shows that there most formulas that pass both tests are far from the truth, with intervals covering two thirds of the time. Budget-share regressions have very low signal-to-noise (the share of variance of w explained by expenditure is typically a few per cent), which is at or below the lowest third of the simulated laws; the paper does not report this ratio for the applications. The Mexican sample is 16 times larger than any simulated sample of the main evaluations. All simulated designs are just-identified with one continuous instrument per regressor, i.i.d. data, d ≤ 3 and no exogenous covariates. Every real application needs covariates, and both applications needed clustering. The paper acknowledges this ("The designs are ours"; "One should also look at the first stage and at the noise"). The acknowledgement is adequate as far as it goes, but there is no usable guidance.

**Change required.** Report for each application the first-stage F and the signal-to-noise ratio (sd of the fitted spline over the residual sd) on the scale of Table S8. Add a simulation calibrated to the Engel data (n, F, signal-to-noise, a Working–Leser or quadratic truth, covariates), reporting verdicts, errors and coverage. State an operational rule in terms of those two diagnostics for when the formula should not be reported.

### M8. The theory covers a procedure that is not the one used, and the abstract's statement of it is easy to misread. — rewrite

**Where.** Abstract: "the selection is consistent and its elasticities converge at the parametric rate". Section 2.4: "The results take the list of candidates as fixed and the control function as a spline of fixed size that is correct"; (B5) and (B7) are high-level; "three further gaps".

**Why it is a problem.** Theorem 1 is a standard two-step M-estimation result with a parametric (fixed-dimension) generated regressor, plus BIC consistency over a finite list. It is pointwise, so it says nothing in the neighbourhood where forms are nearly observationally equivalent, which the simulations show is the typical case (the true form is selected a third of the time). It assumes:

- g is exactly in the span of four spline columns;
- K and B are fixed, although they are data-driven in practice;
- a true minimal form is in the candidate set with probability tending to one, which nothing guarantees for the search;
- (B5), which is the result one would want proved for over-parameterised nonlinear forms with unidentified constants.

The reported estimator is a pretest estimator (formula or spline), for which no distribution is given. The split-sample version that the theory does cover performs worse in most samples (57 and 51 of 72 farther). The paper lists these gaps candidly, so this is acknowledged. For Empirical Economics that is acceptable, provided the abstract and introduction do not present the theorem as a property of "the procedure".

Smaller points on the theory:

- The J test's null uses E[a(Z)u] = 0, which under (2) also requires E[a(Z)g(v)] = 0. With v a linear-projection residual, this is an additional restriction beyond E[g(v)] = 0 and should be stated as part of (B2).
- The Acknowledgements say the proofs were "derived and checked" by an AI assistant, and Replication says they "are not machine-checked". The editor should require the author to state that they have verified them personally. Step 2 and Step 3 of A.4 are sketched ("by the argument of Step 2") and should be written out.

**Change required.** In the abstract write "for a fixed list of candidates containing a true form and a correctly specified parametric control function, ..." and add "the theory does not cover the data-driven candidates, the pretest, or the reported intervals". Label (B5) as an assumption that is not verified for the library.

### M9. The "specified in public before it was run" claims carry less weight than the presentation gives them. — rewrite

**Where.** Abstract ("Two simulation studies and an application were specified in public before they were run"); the "ten of ten", "seven of fourteen" and "six of seven" scorecards throughout.

**Why it is a problem.**

- **(i) Scope of pre-specification.** Pre-specifying a simulation that the author designs, on laws drawn from the procedure's own library (group A is by construction inside the candidate list) and its own search grammar (group B), with thresholds "set with the development results in view", is good practice, but it is not a confirmatory test in the sense the scorecards suggest. The paper's own bootstrap over laws shows that 7 of 24 parts would not survive another draw of laws.
- **(ii) Monte Carlo precision.** Each law is run on only two or three samples per cell, with 18 laws per group. Many table cells have 36 or 54 samples, and several coverage figures rest on fewer than 20 intervals.
- **(iii) Share of post hoc material.** Much of what the argument relies on is "computed after the results had been read": Tables S4 to S12, the CF baselines, the averaging result, the relative-error figures and the spline intervals.
- **(iv) The application's expectations.** They are mostly about what the procedure returns (A1, A5, A7), not about its being right, and one sample was not fresh. The paper says both.
- **(v) Verifiability.** The referee cannot verify the public time-stamps in an anonymised copy.

All of this is disclosed, so nothing is hidden. But the pass/fail scorecards take up a great deal of the abstract and introduction and crowd out the substantive findings.

**Change required.** Demote the scorecards to one sentence and a table. Lead with effect sizes and their over-laws intervals (Table S4 and Table S26 belong in the main text). Mark every post hoc number in the tables themselves. Raise the replications per law, or state Monte Carlo standard errors.

### M10. The claim that the procedure has no tuning constants is false, and several rule constants were chosen on evaluation samples. — rewrite (and a sensitivity table)

**Where.** Section 2.2: "the rule has no constant to tune beyond the level of the tests".

**Why it is a problem.** The procedure fixes:

- 40 library forms and 3 searches of 40 iterations with at most 15 nodes;
- 4 control-spline columns per regressor and the cross-validation grid {1, 4, 6, 8, 10, 12};
- 5 forms and 199 resamples in the bootstrap;
- the 25% level for the GMM selection's J test;
- "two steps of its grid" of undersmoothing for the spline interval;
- the growth rule for K.

Some were "chosen on these samples" (Section 6.3). Table S11 varies three of them on a subset.

**Change required.** Delete the sentence. List the constants in one table with their provenance (fixed a priori, or tuned on which samples) and the sensitivity that is available.

### M11. The fallback is not a safe harbour: when the tests reject, the reported spline rests on the same rejected assumption. — rewrite

**Where.** Section 2.3: "In both cases the procedure reports the first step, which is itself valid only under (2)". Section 6.3 (spline 0.209 and 0.253 against GMM selection 0.152 and 0.100). Section 7: "the rule reports the spline, although the check has rejected the condition that the spline needs too" (three shares). Section 8 (six of eight shares).

**Why it is a problem.** "A formula or a spline" is presented as a complete decision rule. In the cases where the data reject the control function, the rule returns an estimator known to be biased, with an interval. The added check-and-switch rule recovers only part of the loss (the switch happens in 36% and 27% of samples), has power of 32 to 72% against three of the four failures tried, and its thresholds are ad hoc. This is acknowledged at length in Limitations, and the advice there ("should report an estimator that uses the moments of the instruments only") is correct. But the applications do not follow that advice: they report the spline for motoring, fuel and transport, and for the Mexican shares.

**Change required.** Make the reported output three-way and explicit (formula; CF spline; "CF condition rejected — moments-only estimate with its wider interval"). Apply it consistently in the applications. Give the moments-only estimator an interval.

---

## 3. MINOR concerns

**m1. Length and form.** The paper is 46 pages plus a 29-page supplement. Section 4 (the history of abandoned procedures), the two scorecards, and the repeated restatement of the same numbers in the abstract, introduction, Section 6, conclusion and limitations make it read as a laboratory record. For this journal it should be about 30 pages, with Section 4 as a paragraph and Section 8 in the supplement.

**m2. Vocabulary.** "Laws", "listed", "on no list", "the class", "expectations", "the check", "the rule" and "units" are private terms. Use "data-generating functions", "in-library", "in-grammar", "out-of-grammar" and "pre-specified hypotheses".

**m3. Conclusion, sieve ratio.** "a fifth to a seventh of a sieve's": 0.040/0.181 = 0.22 and 0.062/0.420 = 0.15, which is closer to "a quarter to a seventh".

**m4. Conclusion, accuracy factor.** "the procedure was two to ten times more accurate" than translog, Cobb–Douglas or templates with the control function. From Table S9 the ratios run from 1.7 (templates with tests, listed: 0.120/0.072) to 11.6 (Cobb–Douglas, on no list: 0.757/0.065). State the range as it is, and say whether "templates alone" means with or without the tests.

**m5. Section 6.1, translog ratio.** "with a median error a sixth of its" for the translog with the control function. Table S9 gives 0.072/0.261 = 0.28 and 0.065/0.493 = 0.13 by group. Give the pooled figure or the two ratios.

**m6. Abstract, elasticity ratio.** "the errors of the elasticities are a half to a third of those of the spline" is the pooled figure. By number of regressors the ratio reaches 0.91 (on no list, d = 3; Section 6.1). The introduction says so, but the abstract should not round this away.

**m7. "Within 0.2 standard deviations".** As the criterion of a formula being "close", 0.2 is lenient: an RMS error of a fifth of the function's entire variation. Report 0.1 as well, as the earlier distance rule did.

**m8. Elasticity errors in absolute units.** They pool level elasticities and semi-elasticities ("laws that are not positive are read as the logarithm of a quantity") across laws with very different scales. Put the relative-error figures given in the text in a table.

**m9. Conditional coverage.** Coverage is reported "over the samples with a reported formula". Unconditional coverage of what is reported appears only in Table S10 and should be in the main inference table.

**m10. Overflow sample.** One sample is dropped because the law "overflows in double precision" at x = 49,065, and maxima of regressors are up to 2.0 × 10⁶. The design generates absurd regressor ranges; consider truncating the designs. This also shows the fitting is not numerically guarded.

**m11. Non-finite intervals.** "Seven bootstrap intervals ... are not finite and are left out". A reported interval that is infinite is a failure of the procedure and should count as one in the headline figure (91%, not 92%).

**m12. BIC detail.** The BIC uses RSS with control columns "not counted", with clustering in the Italian sample. Say how the "criterion" is "clustered" (Section S6); BIC has no cluster version in the text.

**m13. Multiple testing.** The application runs 36 units, each with two tests at 5%, a check at 5% and a 25% test. No multiplicity adjustment is made or discussed.

**m14. Anderson–Rubin on half samples.** It is used as a replication criterion (A4), yet Section 8 shows this test "rejects more often than its level when that estimate is imprecise", and conversely it has little power on halves of about 800 observations. A4 is uninformative; say so.

**m15. Tables.** Table 11 prints formulas as code strings. Table 10 and Table S27 are hard to read. The overflow caption is repeated under four tables.

**m16. Shares.** Shares are bounded in [0, 1] and sum to one; the candidate forms respect neither (0.0143x is unbounded). At minimum, note it.

**m17. Zero shares.** Fares has 58% zeros and is "reported" with elasticity exactly 2 and interval [0.73, 2.23]. It should be excluded by rule, as the paper itself argues for the Mexican shares.

**m18. Computation.** 4.4 minutes per sample is fine, but the search is "not reproducible from a seed". A journal with a replication policy will want a deterministic (single-thread) option and the cost of using it.

**m19. Lemma 1.** The remark that identification "by its form" suffices with a binary instrument is asserted, not shown. Either drop it or give an example.

**m20. Data sources.** Section 7 uses the 1995 FES data frame from the R package np without citing the package.

**m21. AI disclosure.** The disclosure in the Acknowledgements is appropriate. The editor will need to check that it meets the publisher's policy, given that the AI "drafted the text" and "derived and checked the proofs".

---

## 4. Missing literature

I give these from memory; the author should verify the exact references.

- **Parametric functional-form selection and testing in econometrics.** Box–Cox and its IV versions; Ramsey's RESET; Davidson and MacKinnon's J and PE tests and Pesaran and Deaton on non-nested nonlinear models; Royston and Altman's fractional polynomials (the closest established "small library of forms chosen by fit").
- **Engel-curve functional form.** Deaton and Muellbauer (AIDS); Lewbel (1991) on the rank of demand systems; Gozalo (1997) on nonparametric specification tests of Engel curves; Lewbel (1996) on expenditure measurement error on both sides of share equations; Blundell, Browning and Crawford (2003). The measurement-error argument of Battistin and De Nadai (2015), from whom the Italian data are taken, should be engaged with and not only cited as a data source.
- **Control functions.** Newey and Stouli on control variables with discrete instruments (relevant to the remark after Lemma 1 and to the rounded 1980–82 data); tests of additive separability or of the control-function restriction (Su, Tu and Ullah; Lu and White); Kim and Petrin; weak instruments in nonparametric triangular models (Han) and nonlinear GMM (Stock and Wright); the effective F of Montiel Olea and Pflueger for the clustered first stages.
- **Post-selection inference and data snooping.** White's reality check; sample-splitting inference (Wasserman and Roeder; Rinaldo, Wasserman and G'Sell); Belloni, Chernozhukov and Hansen; Tibshirani, Taylor, Lockhart and Tibshirani; Charkhi and Claeskens on post-AIC inference; Leamer on specification searches.
- **Model selection and averaging with instruments.** DiTraglia's focused moment selection; Kuersteiner and Okui; Liao's shrinkage GMM.
- **Symbolic regression and genetic programming in economics.** Koza's own econometric example, and later uses in economics and finance (for example, symbolic-regression work on the gravity equation), so that the claim of novelty for economic data is placed properly; also work on the instability and identifiability of symbolic-regression output.

---

## 5. Recommendation

**Major revision.**

The paper is unusually candid, the size correction for the generated regressor is useful and appears right, and the simulation record is extensive. But as a methods paper for applied researchers it does not yet deliver three things the journal requires.

- **Evidence shown.** It supports "a parsimonious CF smoother that helps in strong-instrument, high-signal designs with d ≥ 2", not "selecting functional forms", and not valid intervals.
- **A credible empirical application.** The pre-specified one has no covariates, a doubtful exclusion restriction in the one sample where anything happens, a vacuous lack-of-fit test in the other two, and by the paper's own statement no finding. The other is post hoc with the maintained assumption rejected.
- **Usefulness.** A researcher is told that the form is not reproducible, that averaging is better, that at F of about 40 or less most passed formulas are wrong, and that the intervals under-cover.

**The three changes that would most improve it:**

1. **Change the deliverable (M1, M2, M3).** Evaluate and recommend a deterministic version: library and templates, or those plus a fixed-seed single-thread search, with either the pretested BIC average or a set of undistinguished forms. Give it a full-pipeline bootstrap, compare it with a BIC-chosen polynomial in logs with the control function, and show coverage of at least 90% in all condition-holds designs or stop calling the intervals 95%.
2. **Replace or rebuild the application (M4, M5, M6).** Use covariates, a lack-of-fit test that has power in every unit, unit-invariance checks, comparison with published estimates on the same data, and an outcome where the form matters economically and d ≥ 2. Move Mexico to the supplement.
3. **Calibrate the simulations to the application and give an operational rule (M7).** Run a design with the n, F, signal-to-noise and covariates of the Engel data, and state in terms of observable diagnostics when the formula should not be reported.

**Is it a finished, standalone piece of work?** It is complete as a record of what was done, and it is self-contained, with a replication package described. It is not finished as a paper. It lacks:

- (a) a deliverable that survives its own evidence (the selected form does not);
- (b) valid, or at least calibrated, inference;
- (c) an application that learns something;
- (d) the editing that turns a chronological research log (four procedures, two evaluations, two applications, each with caveats) into an argument of about 30 pages.

---

## 6. Fit

**Best suited as it stands: Computational Economics.** The paper's real content is an algorithmic pipeline (symbolic regression plus a library plus a control function), a large, carefully documented simulation study with honest negative results, and a replication package. That journal's readers value the computational design and the benchmark and are less insistent on limit theory for the procedure actually used, or on an application with an economic finding.

**Expected verdicts from a typical referee:**

- **Computational Economics: major revision, leaning favourable.** Requests would be to shorten, make the search reproducible, add the averaging and polynomial baselines, check unit invariance (M6), and tone down "selecting forms". The weak application would be tolerated as an illustration.
- **Empirical Economics: major revision, with a real risk of rejection.** The application is the weak point (M4, M5), and the practical message is at present largely negative (M7). A referee who weighs the empirical contribution heavily would reject, because nothing is learned about Engel curves.
- **Journal of Econometric Methods: major revision or reject.** A referee there would focus on the gap between Theorem 1 and the procedure (M8), on the absence of any result for the pretest estimator and the bootstrap intervals with documented under-coverage (M3), and on the length. The first-stage-corrected lack-of-fit and J tests (the 19% against 3% size result) are the part best suited to that journal and could stand as a short separate note.
