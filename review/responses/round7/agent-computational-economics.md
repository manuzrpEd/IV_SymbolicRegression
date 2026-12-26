# Referee report — "Tested Closed Forms for Structural Functions under Endogeneity: A Control-Function Procedure with Symbolic Search"

Journal: Computational Economics. I read the paper in full and consulted the supplement where the paper refers to it: Sections S1, S3, S17 and Tables S1–S6, S8, S9 and S63. I did not read the rest of the supplement.

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, the procedure fits closed forms from a library, templates and symbolic searches by NLS with a control spline. It tests the five best by BIC with a lack-of-fit test and a J test corrected for the estimated first stage. It reports the BIC-weighted average of the passing forms, or a spline if none passes, with a bootstrap interval that repeats the tests.
2. Theory covers only BIC consistency over a fixed finite list containing a true form, and the limits of the estimator and the two tests at that form. The pretest, the average and the bootstrap interval are supported by simulation only.
3. In a pre-specified Monte Carlo calibrated to three Engel-curve samples (one regressor), the interval covers 95% for in-class truths at about half the length of a richer spline's interval in the two British calibrations. Accuracy is no better than a BIC polynomial in logs, and coverage off the class is 58% and 84%.
4. In two earlier simulation studies with one to three regressors, also used to choose among variants, elasticity errors are about a half to a third of the CF spline's. A fixed-form study shows the tests hold size for first-stage R² ≥ 0.18 and have little power against small departures.
5. On food Engel curves the procedure agrees with Working–Leser (WL) in the two British samples, rejects it in the Italian one, and returns no stable form.

## 2. Major concerns

**M1. In the only confirmatory study, the procedure is matched on every reported dimension by a one-line baseline, and the abstract's positive claim is not specific to the procedure.** (Must fix.)
- Where: abstract, "the interval covers in 95% of replications at about half the length of the interval of a form-free spline"; conclusion, "First, …".
- Evidence in Table 2 and Table S5: the BIC polynomial in logs with a bootstrap that repeats the degree choice covers 95.2% at relative length 1.02. Off the class it covers 48% and 84%, against 58% and 83% for the procedure. Its accuracy is the same (the procedure is closer in 47% of replications).
- Table S5 also shows the same for "tests of the sample held" (0.97 length, 92–95%) and "first-ranked formula, selection repeated" (0.98 length).
- So the "half the length" result belongs to any low-dimensional parametric family with a selection-repeating bootstrap. The library, the searches, the two tests and the test-repeating bootstrap add nothing measurable here.
- The paper concedes this for accuracy in the abstract, but for intervals only in Section 4 ("Two qualifications").
- Change: state in the abstract and conclusion that the BIC polynomial in logs attains the same coverage and length in this study. The first conclusion item should be framed as "no loss relative to simple rivals", not as support for the procedure.

**M2. The abstract and conclusion contradict Section 6 on three regressors and laws on no list.** (Must fix.)
- Abstract: "Accuracy gains appear in simulations with two and three regressors…: elasticity errors are a half to a third of the spline's, also for laws on no list."
- Conclusion: "with two and three regressors… a half to a third of the error of the control-function spline… for laws on the lists and for laws of the search class on none".
- Section 6 says that for laws on no list the gain "is mostly lost at three, where an average is reported in 38 of 90 samples and the median error is 0.190 against 0.247" (ratio 0.77). The introduction says the same.
- "A half to a third" (0.040/0.088 = 0.45; 0.052/0.176 = 0.30) is the ratio pooled over d = 1, 2, 3, not at d = 2, 3.
- By d, the ratios for listed laws are 0.59, 0.44 and 0.26. For unlisted laws they are about 0.51, 0.26 and 0.77.
- Change: rewrite both sentences with the by-d ratios and say that for unlisted laws the gain is at one and two regressors.

**M3. The evidence for where the procedure gains is not confirmatory for its inferential claims, and the interval comparison that matters there is absent.** (Must fix; the disclosure is adequate, the consequence is not drawn.)
- The paper discloses that the Section 6 samples "were also used to choose among variants". I credit that, and it does little damage to the accuracy numbers: the pre-specified first-ranked variant has the same medians (Table S8: 0.072 vs 0.072, 0.065 vs 0.064).
- It does damage the coverage numbers of Section 6 (95%, 92%). The test-repeating bootstrap was chosen on those very samples because the alternatives covered 80–85% (Table S9).
- In the one fresh study (Section 4), repeating the tests was not needed: 93.8% vs 95.0%, expectation 8 failed. So the design of the interval is justified only on its own development data.
- Section S3 admits that how the interval's length compares "with that of the spline alone… was not computed here". With the spline drawn in a median 75% of resamples, the interval may be no shorter than the CF spline's own in the designs with d ≥ 2.
- So in the one region where the point estimate gains, the paper shows no gain in inference.
- Change (a): run the frozen procedure on a fresh draw of laws with d = 2, 3. This is feasible; the first study took 31 hours on a laptop.
- Change (b): on those samples, report coverage and length beside the CF spline's bootstrap interval and beside a translog/CES form with a pairs bootstrap.

**M4. The benchmark designs in Section 6 are drawn from the procedure's own library and search grammar, and the rivals are weak for d ≥ 2.** (Partly acknowledged; not enough.)
- "Listed laws" are library forms with random constants. "Laws on no list" are drawn from the search grammar. The paper acknowledges this ("The designs are ours"; "a search recovers formulas of its own class").
- The baselines are an additive polynomial in logs and additive fractional polynomials, which by construction "miss the products". The CF spline has only low-order polynomial interactions (r ≤ 2).
- Missing baselines I would insist on, all with the same control columns:
  - a BIC choice among the textbook templates alone (Cobb–Douglas, CES, translog, quadratic in logs);
  - a polynomial in logs with interactions (translog of degree 2–3) chosen by BIC;
  - a tensor-product or otherwise interaction-capable spline or GAM chosen by cross-validation.
- The supplement mentions 2SLS on Cobb–Douglas and translog, but the main-text Table 5 omits it.
- Without these, "simpler rivals with the same control function are less accurate beyond one regressor" is shown only against rivals that cannot represent interactions.
- At least some laws should come from an external source, for example published production or demand specifications outside the library, or DGPs from an existing NPIV simulation paper.

**M5. The off-class comparison is built in favour of the recommended fallback, and the fallback itself under-covers in one cell.** (Must fix or re-word.)
- The "spline" truth is "the richer spline of the sample" (Table 1 caption). It lies inside the model of the "Spline, richer" estimator, so "only the interval of the richer spline holds" is partly by construction.
- Even so, the richer spline covers only 82% in the UK 1980–82 cell (Table 2).
- The conclusion's remedy, "report the interval of the richer spline beside that of the procedure", is therefore not validated as a safe interval.
- Change: add an off-class truth outside both families, such as a smooth bump or a kernel fit. Report the richer spline's 82% in the text.

**M6. The headline off-class number hides the relevant cells, and the application's intervals cannot be interpreted with the paper's own evidence.** (Acknowledged; acknowledgement insufficient for Section 5.)
- "58%" is the mean of 39%, 40% and 93%. For the two British calibrations it is 39–40%, and the abstract and conclusion should say so.
- The off-class truth is the richer-spline fit to those same British samples, with "a dip near the median" and elasticities of 0.51 and 0.54.
- The tests cannot tell the regimes apart: an average is reported in 86–99% of off-class replications.
- So the British intervals in Table 3 ([0.56, 0.79], [0.59, 0.77]) have actual coverage somewhere between about 40% and 96% by the paper's own evidence. The Limits paragraph says this in general terms, but Table 3 presents them as 95% intervals.
- Change: in Table 3 and its text, label the procedure's intervals as valid conditional on the curve being in the class. Give the richer-spline interval equal standing. State the 39–40% figure beside the British results.

**M7. The application does not show the procedure where it is claimed to be useful, and it violates the paper's own conditions of use.** (Must fix for a finished paper.)
- The conclusion says the procedure is for "one continuous instrument per endogenous regressor" and gains with "two or three regressors, a strong first stage".
- The application has one regressor. Two of the three instruments are discrete (33/43 and 83 values), so Lemma 1 fails by the paper's admission. The paper states the procedure "finds nothing new".
- The only multi-regressor application (Mexican households) is "earlier and exploratory" and sits in the supplement.
- The Italian result is economically implausible: an elasticity of 0.11 at the median and negative for 22% of households. It is passed off as a common feature of all estimators.
- A regional average wage plausibly moves food shares directly through regional prices. The exclusion restriction and the CF condition deserve discussion as the likely cause.
- The check has no demonstrated power at these conditions. It rejects 0.7–5% under the null and 1.3–3.7% with heteroskedasticity kept (Section 4; Table S4 shows about 1% in the Italian cells). So "the check does not reject (p = 0.67, 0.80, 0.33)" is not reassurance and should not be in the introduction as such.
- With a single instrument, the J test's over-identifying restrictions are nonlinear functions of the same instrument. It tests functional form in the Z-direction, not instrument validity; say so.
- Change: add a main-text application with at least two endogenous regressors and continuous instruments (a production function or a demand with price and expenditure), run with the frozen procedure. Alternatively, retitle and reposition the paper as a methods and simulation paper with a negative-result illustration.

**M8. The claim that elasticities are stable across forms holds only at the median.** (Overclaim.)
- Abstract: "the selected forms change across runs and half samples, and their elasticities do not". Conclusion: "the forms that remain agree on elasticities".
- Section 5 reports that at the first percentile of the 1980–82 sample the four unit choices give −0.04, 0.06, 0.20 and 0.66.
- The share of Italian households with a negative elasticity ranges from 15% to 28% across units.
- The UK 1995 interval changes from [0.56, 0.79] to [0.06, 0.74] when a covariate changes the cross-validated first step.
- Change: restrict the claim to "the elasticity at the median household", and report tail instability in the abstract or introduction.

**M9. The bootstrap interval is an ad hoc mixture, and its Monte Carlo precision is inadequate in the application.** (First part acknowledged; second part must be fixed.)
- In half to three quarters of resamples the draw is the first-step spline, not the reported estimator. The interval's length is governed by a cross-validation choice the paper shows to be unstable (one column in an earlier run, four and six in this one, eight with the covariate). The paper is candid that this is "a device".
- Ninety-nine resamples is defensible inside a Monte Carlo but not for the published intervals of Tables 3–4.
- The WL pairs interval for Italy "does not depend on the units but for the resamples drawn", yet its lower end moves from 0.04 to 0.11 across rows of Table 4.
- Whether the procedure's Italian interval "includes zero" flips across units ([−0.04, 0.28] vs [0.02, 0.33]), within that noise.
- Change: use at least 999 resamples in the application.
- Change: report the share of resamples that fall back to the spline for every interval in Tables 3–4.
- Change: fix the first-step tuning by a rule that does not depend on fold seeds, or average over fold seeds.

**M10. Coverage "near its level for laws in the class with a first stage that is not weak" is not what Section 6 shows.**
- Where: Section 2.3, Section 6 and the Limitations paragraph.
- In the second study's base design (R² of one half), coverage for laws on no list is 86%, the same as in the weak design. The cells have about 30–36 intervals, so the standard error is roughly 6 points.
- The fixed-form study has delta-method coverage of 83% (70–95) at R² = 0.04.
- Change: give Monte Carlo standard errors for every coverage figure in Section 6. Drop the generalisation or qualify it ("95% in the first study; 86–100% by cell in the second, cells of about 35").

**M11. The theory is not vouched for, and what is proved is narrower than "we derive the limiting distributions" suggests.** (Must fix.)
- The Replication section says the proofs were derived by an AI assistant, "read by separate instances of it… no third party has checked them".
- A journal cannot publish theorems the author does not personally certify. The author must verify them and say so, or the results must be presented as heuristic.
- I checked Lemma 1 and the skeleton of Theorem 1 and found no error. Steps 2–3 are sketches: the replacement of θ̂ by θ₀ inside G̃ and Û is argued "by the argument of Step 2", with no explicit uniform law or stochastic-equicontinuity statement.
- Substantively, (B2) assumes g lies exactly in the span of four fixed spline columns. (B5′) assumes a true form is among the candidates. (B5) is assumed, not proved, in the unidentified case. K, the knots and the basis are fixed.
- The result is then a standard two-step M-estimation result with generated regressors (Newey 1984; Murphy–Topel) plus BIC consistency. That is acceptable for this journal, but the introduction should describe it as such.
- Change: write out Steps 2–3 in full, add the author's certification, and tone down "We derive the limiting distributions" to state the parametric-CF and fixed-list setting in the same sentence.

**M12. Sensitivity to the procedure's own constants is unmeasured.** (Acknowledged; not enough for a computational journal.)
- Table S63 lists "not measured" for the control spline (four columns, knots at min/median/max), K, the single-start optimiser with 100 evaluations and |θ| ≤ 10, the test level, and the bootstrap.
- Several plausibly matter. The control spline's adequacy is never stressed: the calibrated design generates g from the fitted four-column spline, so (B2) holds by construction.
- The single start with an evaluation cap determines which forms "exist" for the BIC.
- Change: one-at-a-time sensitivity for the control-spline dimension, multi-start vs single start, number of forms tested (3/5/10), and test level, on the calibrated design and a d = 2 design.
- Change: add one calibrated cell in which the true g lies outside the four-column span.

## 3. Minor concerns

- m1. Abstract, "its interval covers in 82% and ours in 91%": these are coverages at the quartiles (80.6/82.5 vs 90.0/91.7), while the preceding sentence is about the median. At the median, Table 2 gives 88%/82% vs 91%/92%. Say "at the quartiles".
- m2. Abstract, "about half the length": true for the British calibrations only (0.49–0.52); 0.64–0.86 for Italy. The introduction qualifies this and the abstract does not.
- m3. Section 2.4, "about half of the reported averages were not close": 19 of 32 (59%) were not within 0.2.
- m4. Section 6, "0.049 against 0.093… 0.074 against 0.210" and "0.055 to 0.085": state which error (function or elasticity) and which subset (d = 1?). Section 2.4 says gains "held" at R² = 0.14, but no numbers for that design appear in the main text.
- m5. Table 6, Panel A: coverage at R² = 0.04 is better with three times the noise (91%) than at base noise (83%). Explain.
- m6. Table 6, Panel C: the strong-heteroskedastic Cobb–Douglas row plateaus at 93, 94, 95 while the others reach 99–100. Explain.
- m7. Table 2: for the kinked truth, coverage is at the quartiles and length at the first quartile, mixed into a table otherwise about the median. Split it out. Table S5 reports 93% "at the median" for the kinked truth, where the elasticity is not defined; clarify.
- m8. The J test is markedly conservative in the calibrated cells (1.0% in Italy, Table S4), and the check likewise. Explain; the growing K with 83 clusters is a likely cause. Report the effective number of clusters against K.
- m9. Italian sample: BIC uses n = 2,311 households while variances are clustered on 83 groups. The BIC weights are then too sharp (weight 0.79 on one form). Acknowledged in Section 2.5; try a cluster-adjusted effective n.
- m10. The lack-of-fit and J tests are applied to five forms at 5% each with no multiplicity discussion. The pass/fail rule is a design choice, but "rejected (p = 0.027)" for WL in Italy should not be read as a finding without it.
- m11. "Nine of the fourteen expectations were met in full" is of little use to a reader. The counts of expectations met are process, not evidence; move them to the supplement.
- m12. The paper reads in places as a laboratory record: "a variant that reports the first-ranked formula", "the earlier run", "procedures that preceded this one", "the procedure now prints a warning in place of switching", the Lean remark. A standalone paper should describe one procedure and its evidence; the history belongs in the supplement.
- m13. An 85-page supplement in which "the procedure" means a different estimator in Sections S2–S8 and S10–S13 is a trap for readers. Rename it throughout.
- m14. Searches not reproducible from a seed: acceptable given the committed Pareto fronts, but report the run-to-run spread of the application's intervals, not only of the elasticity.
- m15. Zero shares are kept and the outcome is bounded in [0, 1]; mention the implication for the additive error model.
- m16. The withheld repository URL prevents a check of the public pre-specification claims. The editor will need access.
- m17. Disclosure of AI assistance must follow Springer policy (Methods section, author responsibility). The present acknowledgement is clear, but see M11.

## 4. Missing literature

- Control-function Engel and demand estimation with tests of the CF restriction: Blundell, Kristensen and Matzkin (2014, J. Econometrics) on bounding quantile demand; Hoderlein and others on triangular models. On Engel curves with measurement error: Schennach (2007), Hu and Schennach (2008).
- Model averaging and selection under endogeneity beyond those cited: Liao (2013) on shrinkage GMM; Cheng and Liao (2015); Cheng, Liao and Shi (2019, QE) on averaging GMM estimators under misspecification, directly relevant to averaging over forms that may be wrong; Lu and Su (2015) on jackknife model averaging; Zhang, Yu, Zou and Liang (2016) on optimal averaging for nonlinear models.
- Post-selection and "honest" inference alternatives: Armstrong and Kolesár (2018, 2021) on bias-aware intervals under bounded misspecification, the natural formal answer to "near the class"; Andrews, Gentzkow and Shapiro (2017) on sensitivity to misspecification; Bonhomme and Weidner (2022) on minimising sensitivity to model misspecification; Tibshirani et al. (2016) and Lee et al. (2016) on conditional post-selection inference; Rinaldo, Wasserman and G'Sell (2019) on sample-splitting bootstrap.
- Specification tests with generated or control regressors: Lee and others on nonparametric tests in triangular systems; Stinchcombe and White (1998); Bierens and Ploberger (1997); Escanciano (2006) on ICM/projection tests.
- Weak instruments in control-function and nonlinear settings: Stock and Wright (2000); Andrews and Mikusheva (2016) on conditional inference for nonlinear GMM.
- Symbolic regression and equation discovery in economics and statistics: Balla et al. and others on symbolic regression in econometrics and finance; Bayesian and MDL variants (Bartlett et al. 2023, "Priors for symbolic regression"); post-selection inference for sparse dictionary regression (SINDy with uncertainty, e.g. Fasel et al. 2022, Ensemble-SINDy), which is close in spirit to the average. Also sure-independence and "feature-engineering" approaches (SISSO, Ouyang et al. 2018).
- Flexible functional forms in production and demand: Diewert and Wales (1987); Gallant's Fourier flexible form (1981); Barnett's work on flexible-form regularity. Relevant to the missing shape restrictions and as baselines for d ≥ 2.
- Equivalence testing and "close enough" specification: Romano (2005) alongside the cited Lavergne (2014).

## 5. Recommendation

**Major revision.**

The paper is unusually candid. That candour cuts against it: the pre-specified evidence shows no measurable advantage over a BIC polynomial in logs in the setting of the application, and the favourable evidence is non-confirmatory for inference, self-referential in design, and measured against rivals that cannot represent interactions. The abstract and conclusion also contain a claim Section 6 contradicts (M2). None of this is fatal for Computational Economics, which accepts simulation-based method papers with honest scope, but the positive case must be made on fresh evidence and against proper baselines.

The three changes that would most improve it:

1. **A fresh, frozen-procedure study with two and three regressors** (M3, M4). It should include externally sourced laws; interaction-capable baselines (templates only, translog by BIC, tensor spline); and interval coverage and length beside the CF spline's and a textbook form's.
2. **A main-text application in the regime where the method is claimed to gain** (M7). That means at least two endogenous regressors and continuous instruments, with at least 999 resamples and a stabilised first-step tuning (M9). Otherwise reposition the paper explicitly as a method with a null result for Engel curves.
3. **Correct and narrow the headline claims** (M1, M2, M6, M8, M10): by-d ratios; the baseline that ties in the calibrated study; 39–40% British off-class coverage; "at the median" stability only. In addition, author-certified, fully written proofs (M11).

**Is it a finished, standalone piece?** No. Missing are:
- confirmatory evidence in the gains region;
- an application that exercises it;
- the interval-length comparison for d ≥ 2;
- sensitivity to the procedure's own constants;
- proofs the author vouches for.

The exposition also depends on the history of earlier variants and on an 85-page supplement in which "the procedure" denotes a different estimator.

## 6. Fit

Computational Economics is an appropriate venue. The contribution is a computational procedure with extensive simulation and replication material and modest theory, which is this journal's remit. It would not pass at an econometric theory outlet (no result for the pretest, the average or the interval), nor at Journal of Applied Econometrics (the application finds nothing new).

If the authors prefer to keep the paper as a careful negative or mixed simulation finding with a replication package, without the new application, two alternatives are worth considering:
- *Computational Statistics & Data Analysis*, for the tests with generated controls and the bootstrap device.
- *Journal of Econometric Methods*, for a shorter methods-plus-Monte-Carlo note.

Both are more tolerant of a one-regressor illustration. With the revisions above, I would keep it at Computational Economics.
