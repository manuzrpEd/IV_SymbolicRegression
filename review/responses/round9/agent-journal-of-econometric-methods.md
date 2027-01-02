# Referee report

**Submission:** "Do Searched Closed Forms Help under Endogeneity? Specification Tests and a Benchmark with a Control Function"
**Journal:** Journal of Econometric Methods

Basis of this report: I read the whole paper and consulted the supplement where the paper points to it (Sections S1, S3, S15, S16 and Tables S1–S4, S14–S16, S21, S23–S27, S90–S91). I did not read the proofs in S18 line by line or the literature review in S19. I recomputed the headline counts and pooled figures in the abstract, introduction and conclusion from Tables 2–5; they match except where noted in M1 and the minor points.

## 1. Summary of the claims

1. Under an additive control-function condition, candidate closed forms (a library, textbook templates, symbolic-regression searches) are ranked by BIC; the top five face a lack-of-fit test against a richer spline and a J test, both with a generated-regressor variance. The report is the BIC-weighted average of the survivors, or the first-step spline if none survives, with a percentile bootstrap that repeats the tests.
2. In a pre-specified Monte Carlo calibrated to a Mexican survey (15 truths, n = 2,000; 5 truths, n = 8,000), the procedure's median error is 0.39–0.93 of an AIC polynomial's under eleven truths, tied under two, and 1.10–1.38 under the two simplest. It is never significantly above a post-lasso. At n = 8,000 it is 1.40 times the polynomial's under a translog.
3. Its interval for the elasticity at the median household covers 95% under listed truths and 87% under eight new ones (polynomial 97% and 69%, post-lasso 97% and 80%). It fails under a truth far from every closed form (69%, then 21%). The tests matter for the interval more than for the point estimate.
4. The lack-of-fit test holds its level at n ≤ 8,000 (4–6%) and rejects true forms in 12–15% of samples at n = 32,000. The theory is the standard two-step result for a fixed list and does not cover the reported estimator or its interval.
5. In the applications (eight Mexican budget shares, a price-index bias exercise, three Engel samples) the procedure mostly returns the spline or confirms the textbook form. It changes no conclusion.

## 2. Major concerns

### M1. The conclusion misstates the rivals' coverage, and "the more reliable interval" is not supported against the post-lasso. Must fix.

- **Where:** Section 9, "in 87 to 89% under the others, where the rivals' intervals cover in 69% and 80%"; Section 1, "has the more reliable interval".
- **Problem, conclusion sentence:** "The others" is two groups. Under the three earlier truths on no list the procedure covers 88.5% and the rivals 96.0% and 95.8% (Table 4). The 69% and 80% apply only to the eight new truths. The sentence attributes the rivals' worst group to both groups. The abstract states it correctly but omits that the procedure undercovers in the middle group while the rivals do not.
- **Problem, "more reliable":** From Table 4, the post-lasso's coverage is higher than the procedure's in 12 of the 15 truths at n = 2,000.
  - Pooled over all truths the figures are 89.5% against 87.6%. That 1.9-point advantage is produced by one truth (logistic term, 12%).
  - Without that truth the post-lasso is at about 93.0% and the procedure at 89.5%.
  - Against the AIC polynomial, the gap under the new truths comes from two truths (logistic 0%, clothing formula 9.5%). Over the other six new truths the polynomial covers about 90.8% and the procedure about 87.2%.
  - At n = 8,000 the procedure is last (75.5% against 80.8% and 83.3%).
  - For the mean elasticity over interior households the ordering reverses (92.1%, 95.3%, 93.2%).
- **Acknowledgement:** The paper says "the differences under the new truths come from a few of them". That is not enough while the claim stands in "What is claimed" and the conclusion.
- **Change required:**
  - Correct the Section 9 sentence.
  - Replace "more reliable interval" with what the tables show: the procedure's interval avoids the two catastrophic failures of polynomial-type rivals at one point functional, at the price of 84–91% coverage under seven truths where the rivals are at level, and it is worst at n = 8,000.
  - Report per-truth win/loss counts for coverage next to the pooled rates.

### M2. The coverage contrast rests on one point functional that appears to coincide with the local feature of the truths chosen. Must fix.

- **Where:** Section 5, Intervals; Table 4; supplement Tables S17–S20.
- **Problem:** Under the logistic truth every polynomial variant, the cubic and the 2SLS translog cover in exactly 0% at the median household, yet the AIC polynomial covers in about 91–96% at the quartiles and for the mean elasticity (S17, S20). The 0% is therefore a fixed local bias at one evaluation point, and the step and the kink appear to be centred at or near it.
- **Truth formulas not printed:** I could not find the explicit formulas of the fifteen truths (location and scale of the logistic term, the kink and the bumps) in the paper or in Section S1. Table S1 gives only distances.
- **Change required:**
  - Print the formula and constants of every truth.
  - State where each local feature lies relative to the evaluation points.
  - Make the headline interval comparison over a pre-declared set of functionals (quartiles, mean elasticity, median), or add truths whose features are placed away from the evaluation point.
  - Say in the abstract that the contrast is for the elasticity at the median household.

### M3. The title question is answered "no on average" by the paper's own tables, but the abstract and the claim attribute the gains to the searches. Overclaim of framing; must fix.

- **Where:** Section 1, "testing and averaging searched closed forms is more accurate than a well-tuned polynomial"; Tables 2 and 3.
- **Problem:** Table 3 gives the ratio of median errors with over without the searches.
  - All truths pooled: 1.01 [0.99, 1.03].
  - "Closed forms on no list" pooled: 0.98 [0.95, 1.03], a tie.
  - Truths the authors wrote down (kink, logistic, ratio, product): 1.03–1.15, a loss.
  - Listed truths: 1.12.
  - The only material gains (0.45, 0.67, 0.86) are under the three formulas the engine itself produced.
- **The 68% figure:** The "closer in 539 of 793 (68.0%)" is carried by those engine-made truths. Without the two searched formulas it is 181 of 411 (44%).
- **Without the searches:** The procedure is at or below the AIC polynomial under 14 of 15 truths at n = 2,000 (at most 1.04, Table 2). What beats the polynomial is the library plus templates plus tests plus spline fallback. The searches add cost (49 of 118 seconds) and a 12–46% penalty under simple truths.
- **Acknowledgement:** The paper says the searched truths "favour the searches". The headline range "0.39 to 0.93" still uses those truths for its lower end, and the stated claim still credits "searched closed forms".
- **Change required:**
  - Lead with the without-searches procedure as the recommended default.
  - Report the headline range with and without the three engine-made truths (roughly 0.65–0.93 without them).
  - State plainly in the abstract that, on truths not produced by the engine, the searches do not improve accuracy at n = 2,000.
  - Add truths from an independent source of non-polynomial forms, for example published parametric Engel or demand forms not in the library, or forms found by a different symbolic-regression engine.

### M4. The over-rejection of the lack-of-fit test at n = 32,000 is undiagnosed, and the paper's own table suggests the simulated null may not be a clean null. Must fix.

- **Where:** Section 5, "we have not established why the level is lost"; Table 5; Table S25.
- **Problem:** The first listed contribution is "two specification tests … with variances that allow for the estimated first stage". In the central design:
  - The correction changes the rejection rate by 0–3 points. The paper says "the correction for the first stage is not what keeps the level".
  - The corrected test rejects true forms in 12.5–15.1% of samples at n = 32,000.
  - The "residual check" rejects in 76–80% at n = 32,000 and 20–23% at n = 8,000 "when nothing is wrong".
- **Why that matters:** A rejection rate that climbs with n like a power curve points to one of two things. Either the simulated data are not exactly in the fitted null model at large n (for example, control-spline knots at sample quantiles against the design's control function, or the centring), or the variance is invalid. The residual check "ignores the estimated first stage" (Table S23 caption).
- **Other candidates not examined:**
  - Degrees of freedom set by a numerical rank of an estimated matrix while K grows from 19 to 36.
  - The uncentred variance.
  - The chi-squared approximation with a growing number of restrictions.
- **Consequence:** A test whose size is lost for unknown reasons cannot be offered as a "usable tool".
- **Inconsistent limit:** The introduction says usable "up to about 8,000" and the conclusion says "above about 10,000". There is no evidence between 8,000 and 32,000. At 8,000 the two-test gate already rejects a true form in 8.7–9.5% (Table 5) and the true translog in 11.7% inside the procedure (S23).
- **Acknowledgement:** Stated as a limit and an open problem. Not enough for a paper whose first contribution is the tests.
- **Change required:** A size experiment at n = 8,000, 16,000 and 32,000 that separates the candidate causes.
  - A data-generating process in which the first stage and the control function lie exactly in the spans used in the sample.
  - K and the richer basis held fixed against growing by rule.
  - Centred against uncentred variance.
  - Analytic rank against numerical rank.
  - A bootstrap or multiplier critical value as a comparator.
  - Then fix the test, or restrict the claim to n ≤ 4,000, where Table 1 supports it.

### M5. The bootstrap interval is an unexplained device, and the repetition of the tests is not shown to be what delivers coverage. Must fix.

- **Where:** Section 2.3; Section 4, "the reason why the procedure reports an interval that repeats the tests"; Section 5, "The tests are what makes the interval usable".
- **Problems:**
  - **(a) Tests held does as well.** In Table S14 the interval that holds the sample's test outcomes fixed ("tests held", without searches) covers 90.3% over all truths, against 87.5% for the interval that repeats the tests on the same arm. Section 6 reports the same (93.8%, where less than 92% was expected). Repeating the tests is therefore not necessary for the coverage obtained.
  - **(b) The plain spline is close.** The first-step spline's interval with tuning held covers 83.7% over all truths and 83.9% under the new ones (S16), and a translog-or-spline pretest covers 86.1%. The procedure's 89.5% is a few points above its own fallback. None of these is in the main-text Table 4.
  - **(c) Over-rejection in resamples is degenerate at large n.** The stated mechanism is that non-recentred tests over-reject in resamples, so that one half to three quarters of draws are the spline. In the Mexican application a form passes in the sample and in none of the 399 or 999 resamples, and the point estimate sits at the end of its interval (2.000 in [1.588, 2.033]). That is an internally inconsistent estimate and interval pair. Recentring "changed nothing", which leaves the mechanism unexplained.
  - **(d) Too few resamples.** All headline coverages use 99 resamples, which the paper shows to be flattering (89.0% against 87.2% with 399, length ratio 0.92). In Table S21 the procedure covers only 88–90% under the true translog on 250 other samples, against 94.0–94.5% in Table 4, so the "95% for listed forms" figure is itself noisy.
  - **(e) Length depends on unstable tuning.** Interval length is governed by the first-step tuning, which is not repeated, is unstable across folds (Section 7.3), and when repeated gives 98% coverage at 2.6 times the length.
- **Acknowledgement:** "There is no theorem" and "a device that we evaluate by simulation". Honest, but the abstract reports its coverage as a result without these qualifiers.
- **Change required:**
  - Put the spline (tuning held), the tests-held interval and the simple pretest in Table 4.
  - Drop or qualify "the tests are what makes the interval usable". What S14 shows is that the fallback to the spline matters, not the repetition of the tests.
  - Rerun the headline coverage with at least 399 resamples for the procedure and the two main rivals.
  - Either fix the resample test (proper recentring, or multiplier or m-out-of-n resampling) or present the interval as a bagged mixture and stop describing it as allowing "for the tests".

### M6. BIC ranking followed by tests of only five forms fails under a true listed form once the tests have power. Design flaw; must address.

- **Where:** Section 2.2, steps 4–5; Table S23; Table 2 (translog, n = 8,000, ratio 1.40).
- **Problem:** Under a true translog at n = 8,000, a template that is always a candidate:
  - the first-ranked form is rejected by the lack-of-fit test in 45% of samples;
  - no form passes in 15–22.5%;
  - the procedure has 1.40 times the polynomial's error (1.50 without the searches).
- **Mechanism:** BIC at this noise prefers smaller wrong forms (the BIC polynomial is of degree one in 83% of these samples, S24). The five that are tested are then parsimonious forms that the tests reject, while the true form is never tested. Selection consistency (Proposition S1) is irrelevant at the sample sizes the paper studies.
- **Change required:** Evaluate and report at least one of these variants on the existing samples, or show why the five-by-BIC rule is preferable.
  - Test candidates in BIC order until k pass.
  - Always include the templates among the tested forms.
  - Rank by AIC or a Mallows criterion.

### M7. The design imposes a condition that the motivating survey rejects. In the only block that does not impose it, the procedure loses at n = 8,000. The abstract omits this. Must fix (reporting).

- **Where:** Section 5, "The survey as it is"; Table S26; Section 7.1.
- **Problem:**
  - The check rejects the control-function condition on the full survey for six of eight shares (p = 0.000), in 75% of survey subsamples of 8,000 and in every unit of Section 7.2.
  - The estimator that does not need the condition gives a different elasticity for food at home (0.372 [0.316, 0.429], against 0.453).
  - On survey samples at n = 8,000 the procedure has 1.06–1.49 times the AIC polynomial's error and coverage as low as 75%.
  - That block was run without the searches, 100 replications, with benchmarks that are not truths.
- **Acknowledgement:** In the introduction and conclusion, but not in the abstract, which presents only the design in which the condition holds by construction.
- **Change required:**
  - State in the abstract that the maintained condition is rejected on the survey to which the study is calibrated, and that on samples of the survey itself the advantage is absent at 8,000.
  - Run the survey-as-is block with the searches.
  - Add a design in which the condition fails by the amount estimated on the survey (heteroskedastic first stage calibrated to the data) with known truths, so that errors are measured against a truth.

### M8. Sample-size evidence is thin and lopsided. Must fix.

- **Where:** Section 5, Design: "All fifteen truths are run at n = 2,000 … and five at n = 8,000 with 120"; Section 9, "a few thousand observations".
- **Problem:**
  - The advice on when to use the procedure rests on a single sample size.
  - At 8,000 the procedure already loses or ties against the AIC polynomial under three of five truths.
  - The five truths at 8,000 exclude every truth under which it gained most at 2,000 (public transport, clothing, logistic, kink).
  - There is no evidence at 500, 1,000 or 4,000 in the central design.
  - The rival polynomial is capped at degree three, which binds at 8,000 (degree three is chosen in 69–100% of samples under four of the five truths, S24).
- **Change required:**
  - Run all fifteen truths at n = 1,000, 4,000 and 8,000.
  - Raise the polynomial's maximum degree with n, or add a sieve whose dimension is chosen by AIC or Mallows from a fine grid.
  - Locate the crossover sample size.

### M9. The price-index application is knife-edge on a tuning seed and is not informative about the method. Overclaimed as "both predictions held".

- **Where:** Section 7.2; Table 8; Tables S90–S91.
- **Problems:**
  - **(a) The verdict flips.** The rule was a paired difference whose interval excludes zero and whose size exceeds 0.25. It gives "no change" for the pre-specified arm (−0.15 [−0.35, −0.01]) and "change" with the searches (−0.27 [−0.46, −0.07]). In both arms no form passes and the report is the first-step spline.
  - **(b) The flip comes from cross-validated tuning.** The only difference is "the cross-validated tuning of that spline", and the first step precedes the candidates. The paper does not explain why its tuning differs between arms; it looks like a fold or seed effect. In S90 the with-searches "procedure" equals the BIC polynomial's numbers, and the "richer spline" of one arm equals the "procedure" of the other.
  - **(c) Resampling noise is as large as the effect.** The same 2SLS point estimate has interval [−3.36, −0.96] in one unit and [−3.59, −1.27] in the other (199 resamples). That noise is of the same size as the threshold and as the upper endpoint −0.01.
  - **(d) The placebo is not reassuring.** It returns −1.5 points a year where the truth is zero, with a price coefficient of −0.17 against +0.03 to +0.05 in the real data. It "contains zero" only because its interval is ±2.4.
  - **(e) Over-rejection at 150,000.** The claim that p < 0.0001 is beyond what the over-rejection "cannot account for" is unsupported for the lack-of-fit test, whose null distribution at n ≈ 150,000 is unknown (S15 says so). The J test supports the rejection; say that.
- **Acknowledgement:** The with-searches number is reported "beside the rule", and weak identification of the price coefficient is stated.
- **Change required:**
  - Fix the cross-validation folds across arms, or average over fold draws.
  - Report the sensitivity of the rule's verdict to the fold seed and to the number of resamples (at least 999).
  - Describe the result as: all estimators agree to within about 0.3 against a sampling standard error of about 0.6, and the rule's verdict is not robust.
  - Alternatively, drop the application. As it stands it shows only that the procedure equals a spline at this sample size.

### M10. Usefulness: in every application the procedure returns a spline or confirms the textbook form. Central weakness; partly fixable.

- **Where:** Section 7.1, "the procedure adds nothing to a spline"; Section 9, "in none of them does the procedure change a conclusion".
- **Problem:**
  - At n ≥ 8,000 the procedure is "mostly a spline" with intervals two to three times the polynomial's.
  - At n ≈ 1,500–2,300 with one regressor it has "no advantage" over a BIC polynomial (Section 6), and its interval covers 39–40% off the class.
  - The zone of demonstrated benefit is n ≈ 2,000, two regressors, truths selected by the authors, and a condition imposed by construction.
- **Acknowledgement:** Candid and sufficient as disclosure. It undermines "useful to researchers".
- **Change required:** Either an application in the claimed zone (a few thousand observations, a continuous instrument, a relation plausibly not a low-order polynomial) where the procedure reports a tested form that differs materially from the polynomial and the post-lasso, with a hold-out or external validation. Or reposition the paper as a benchmark with a largely negative finding on symbolic search and a positive finding on the library, the tests and the spline fallback.

### M11. Pre-specification is weaker than its prominence suggests.

- **Where:** Section 5, "Ten of the thirteen expectations were met"; Section 5.1; Section 8.
- **Problem:**
  - The benchmark is at least the second study on the same design. Its truths ("eight new"), rivals and sample sizes were chosen after the earlier study's results were seen (9 of 18 expectations met, BIC polynomial found weak).
  - The expectations are low-bar directional statements, for example "closer in more than half". The supplement itself says of the earlier study that the count "is not a measure of how good the procedure is".
  - The samples of Section 8 were used to choose among variants.
  - The anonymous copy offers no independent timestamp.
- **Acknowledgement:** Partly (Section 8; S3).
- **Change required:**
  - State in Section 5 that the truths and rivals were chosen with knowledge of the earlier study.
  - Remove the "10 of 13" count from the narrative, or move it to the supplement.
  - Give a third-party timestamp (registry or archived release) at publication.
  - Keep Section 8 clearly labelled as exploratory. Its coverage figures should not appear in Section 2.3 as evidence.

### M12. The theorem is standard, covers nothing that is reported, and its proofs are unverified.

- **Where:** Section 2.5; Replication, "no third party has checked them".
- **Problem:** Theorem 1 assumes a fixed list containing the truth, an exact control spline, fixed K, a global minimiser and independent observations. None of these holds for the procedure as run. The paper says so, at length. The formula for the summand (4) is consistent with my own derivation of the generated-regressor and centring terms. I did not check S18.
- **For this journal:** A long in-house proof of a textbook result that the authors state no independent person has checked is a liability.
- **Change required:** Reduce Section 2.5 to a remark that derives (4)–(6) as an application of Newey and McFadden (1994, Theorem 6.1) with the moment stacking shown. Keep the list of what is not covered. Either have the supplement's proofs independently checked or remove Proposition S1 and the corollary.

### Would be nice (not required)

- A sample-split version of the procedure (propose on one half, test on the other) in the benchmark, since this is the only variant the theory covers.
- A search-budget sensitivity in the benchmark. Section 8 reports that nine searches are worse than three on 18 samples, so results depend on an arbitrary budget (3 runs × 40 iterations, at most 15 nodes).
- A design with two endogenous regressors and with heteroskedastic errors. Drawing (v, e) jointly and independently of Z removes heteroskedasticity in Z.
- Measured sensitivities for the constants of Table S93, "which for most of them has not been measured".

## 3. Minor concerns

- **m1.** Section 5 says the searches cost "1.12 times" under listed truths (ratio of medians). The pre-specified expectation H1 in Table S2 scores "median ratio 1.075". These are two different statistics for the same statement; report both or explain.
- **m2.** Section 7.1: "the five estimators … lie between 0.44 and 0.50" includes the post-lasso at 0.439.
- **m3.** Abstract: "4 to 6%" at 2,000 for the lack-of-fit test is 4.5–5.9% in Table 5. The introduction pools 2,000 and 8,000 as "4.5 to 6.4%". Use one convention.
- **m4.** Section 7.2: "a drift of two points a year" next to cumulative figures of 20–22% by 2020, 14–15% by 2022 and 18–19% by 2024. The drift is not a steady annual rate (about 5 points a year to 2020, then reversing). "Annual bias" is a misleading summary; report the wave-by-wave path in the main text.
- **m5.** "Ties" are declared from unadjusted 95% intervals across 15 × 7 comparisons; "never significantly above the post-lasso" is a claim across 20 cells. Note the multiplicity or use a simultaneous band.
- **m6.** Medians of the function error are the headline. Put the mean or RMS table in the main text or cite specific numbers, since a procedure that switches between formulas and a spline may have heavier tails.
- **m7.** "Theorem 1. Let (B1)–(B7) and (B5) …" lists (B5) twice in my copy (possibly a lost prime). Distinguish the two conditions typographically.
- **m8.** Section 2.3: the degrees of freedom are "a numerical rank". State the tolerance and show that the test's size is insensitive to it (relates to M4).
- **m9.** BIC counts observations, not clusters, and the paper admits this "favours larger forms". Show the effect on the Mexican application, or use a cluster-adjusted criterion.
- **m10.** Table 7: two "averages" whose interval is the spline's. The paper says they "should be read as the spline's". Then the table should report them as such, with a flag, and not as a tested form.
- **m11.** The "check" has no derived null distribution (acknowledged), rejects in up to 9% of samples with a weak first stage, and cannot separate a failed condition from a small basis. The warning of step 6(iii) should say so in its text.
- **m12.** Unit non-invariance: elasticities at the first percentile of −0.04 to 0.66 across units (Section 7.3). State in Section 2.4 that results away from the median are unit-dependent.
- **m13.** Vocabulary ("listed", "on no list", "earlier truths", "new truths", "in the class", "off the class", "the earlier study") is heavy and project-internal. A reader needs one table defining each group once. The many references to what "we had expected" can go to the supplement.
- **m14.** Percentile intervals from 99 resamples: state exactly which order statistics are used, since (B+1)·0.025 is not an integer.
- **m15.** Simulated shares are the truth plus additive errors and can leave [0, 1]. The real shares have mass at zero for several categories. Say what fraction of simulated shares is out of range.
- **m16.** Main text 35 pages, supplement 113, five simulation studies. Sections 5.1, 6 and 8 could each be cut to a paragraph with a table in the supplement.
- **m17.** The AI-assistance statement is clear. The journal's policy on AI-drafted text and AI-derived proofs needs to be checked by the editor, and the author must be able to vouch for the proofs personally.

## 4. Missing literature

The supplement's review (S19) already cites much of the testing, averaging and symbolic-regression literature. The main text should carry the key items, and the following appear to be absent from both files (by name search):

- **De Jong and Bierens (1994)**, on chi-squared tests with a growing number of restrictions. Together with Hong and White (1995) and Donald, Imbens and Newey (2003), which the supplement cites, this is directly relevant to the size loss when the bases grow (M4) and belongs in the main text.
- **Bühlmann and Yu (2002)**, "Analyzing bagging". The reported interval is a percentile interval of a bagged pretest estimator; the smoothing effect of bagging on hard-threshold rules is the natural frame for M5.
- **Nakamura, Steinsson and Liu (2016)** on Engel-curve estimates of price-index bias and their pitfalls. Also Almås (2012) and Almås, Beatty and Crossley (2018), on what functional form does to Engel-curve cost-of-living estimates, if not already cited.
- **Brunton, Proctor and Kutz (2016)**, sparse identification (SINDy), as the sparse-dictionary alternative to evolutionary search.
- **Hartford, Lewis, Leyton-Brown and Taddy (2017)**, Deep IV, and related machine-learning IV estimators as flexible rivals that do not need the control-function condition (the supplement cites the kernel IV line only).
- **Gallant (1981)**, Fourier flexible form, and White (1980) on least-squares approximation of unknown functions, for the tradition of flexible parametric forms that the library continues.
- In the main text, not only the supplement: Imbens and Newey (2009) for the control-variable condition; Mammen, Rothe and Schienle (2012) for generated covariates in nonparametric regression; Hjort and Claeskens (2003) for inference after averaging; Chen, Christensen and Kankanala for adaptive sieve NPIV as the stronger nonparametric benchmark that Section 8 admits is not run.

## 5. Recommendation

**Major revision.**

**Is it a finished, standalone piece of work?** No.

- It is an honest, very thoroughly documented record of a project, and the reporting of failures is better than usual.
- As a paper it lacks a settled contribution.
  - The tests (first contribution) lose their level for an undiagnosed reason, and the first-stage correction is shown to be immaterial in the central design.
  - The searches (the title) do not help on average, outside truths of the engine's own making.
  - The interval is an unexplained device whose key ingredient, repeating the tests, is not shown to matter.
  - No application shows the procedure doing something a spline or a polynomial does not.
- What is missing:
  - a diagnosis of the test's size;
  - a coherent account of the interval with the right comparators;
  - evidence across sample sizes;
  - one application in the zone where the method is claimed to help.

**The three changes that would most improve it:**

1. **Diagnose and repair the lack-of-fit test at large n (M4) and the rank-then-test-five rule (M6).** Restate the first contribution accordingly, with a verified range of validity.
2. **Rebuild the interval evidence (M1, M2, M5).** Correct the conclusion; add the spline, tests-held and pretest intervals to the main table; use at least 399 resamples; use several functionals; print the truth formulas. Then claim only what survives.
3. **Reframe around what the tables show (M3, M7, M8, M10).** The library-plus-tests procedure without the searches is the default; the searches are an option that pays only for engine-type truths. Support this with all truths at several sample sizes, the survey-as-is block with the searches, and one application in the claimed zone.

## 6. Fit

Journal of Econometric Methods is a reasonable venue in scope: a method, simulation evidence, applications and replication material, with no requirement of new limit theory.

As it stands the paper does not meet the journal's bar that every claim be correct and supported (M1, M3, M5, M9), or that the method be useful (M10). After the revision above it would fit, most naturally as a shorter paper on specification tests and a tested library average for closed forms under a control function, with a benchmark.

If the author prefers to keep the symbolic-regression benchmark, with its largely negative finding, as the centre, *Computational Economics* or *Computational Statistics & Data Analysis* would suit better. Those journals take calibrated benchmark studies of computational procedures, and a negative or mixed result on a search method is a contribution there without a working inferential tool attached.

I would not send it to a theory-oriented outlet (*Econometric Theory*, *Journal of Econometrics*): there is no new theory and the reported estimator has none.
