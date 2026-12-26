# Referee report

**Manuscript:** "Tested Closed Forms for Structural Functions under Endogeneity: A Control-Function Procedure with Symbolic Search" (34 pp. + 85 pp. supplement)
**Journal:** Empirical Economics

I read the paper in full and the supplement where the paper points to it (S1–S3, S10, S12, S14–S17, Tables S1–S6, S8, S9, S63). I ran no code. I did not open the PDFs: the text extracts were legible for every table I used, and I checked the quoted numbers against the extracted tables by hand.

---

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, the procedure fits many closed forms (library, textbook templates, symbolic-regression fronts) by NLS with a spline in the first-stage residual. It keeps the five best by BIC, applies a lack-of-fit test and a J test corrected for the estimated first stage, and reports the BIC-weighted average of the forms that pass, or a CF spline if none passes.
2. A percentile bootstrap that repeats the tests gives the interval. The theory (Prop. 1, Thm. 1, Cor. 1) covers BIC selection from a fixed list containing a true form and the two tests at that form; it does not cover the average, the pretest or the bootstrap.
3. A Monte Carlo calibrated to three household-budget samples (one regressor) gives 95% coverage at the median for truths "in the class", at about half the length of a "richer spline" interval. It shows no accuracy gain over a polynomial in logs, and 58%/84% coverage for two truths off the class.
4. Two synthetic studies (126 laws, 1–3 regressors) show elasticity errors of roughly a half to a third of the CF spline's with first-stage R² = 0.5. A fixed-form study gives the size and power of the tests.
5. On food Engel curves (UK 1995, UK 1980–82, Italy 2010) the procedure agrees with Working–Leser in the two British samples and gives 0.11 in the Italian one. The paper explicitly claims neither a more accurate Engel-curve estimator nor discovery of a form.

---

## 2. Major concerns

### M1. In the lead study the procedure is tied or dominated by a trivial rival, and the paper does not draw the consequence. *(Must fix; acknowledged, but the acknowledgement is not enough.)*

- **Where:** Section 4, "Against a polynomial in log x chosen by BIC it has no advantage"; "The interval is not better than simpler ones in this design"; Table S5.
- **Problem:** A polynomial in log x with degree 1–4 chosen by BIC, with the same control columns and a bootstrap that repeats the degree choice, matches the procedure on every dimension measured in the calibrated study.
  - Accuracy: the procedure is closer in 47% of 3,549 replications.
  - Coverage at the median (Table S5, truths WL / Q / Lib / Spline): polynomial 97/93/96/48%, procedure 96/92/97/58%.
  - Coverage at the quartiles (WL / Q / Lib / Spline / Kinked): polynomial 96/93/94/82/84%, procedure 95/92/94/82/83%.
  - Length: 1.02 relative to the procedure.
- The only edge is 58% against 48% for one off-class truth at one point, and both are failures. The procedure needs a 73-form library, eleven templates, three stochastic searches and a nested-test bootstrap to get there.
- For an applied journal, a reader's rational conclusion from Sections 4–5 is "use a quadratic or cubic in logs with a control function". The abstract's selling line ("covers in 95% ... at about half the length of the interval of a form-free spline") is equally true of the polynomial and so is not evidence for this procedure.
- **Change required:** Put the polynomial-in-logs interval beside the procedure's in the abstract and introduction wherever the 95%/half-length claim is made. Then either (a) show a realistic design in which the procedure beats it (see M2), or (b) reposition the paper as a set of corrected specification tests plus an honest negative result on symbolic search.

### M2. The gains are shown only on the authors' own synthetic laws, on samples used for tuning; the only multi-regressor real data are negative and are hidden in the supplement. *(Must fix.)*

- **Where:** Section 6; abstract, "Accuracy gains appear in simulations with two and three regressors"; introduction, "An earlier and exploratory application to Mexican households, with two regressors, is in the supplement (Section S12)."
- **Problems:**
  - (i) The laws in Section 6 are drawn from the procedure's own library ("listed") or the search grammar ("on no list"). The designs have R² = 0.5, Gaussian errors, and a CF that is exactly correct. This shows the method recovers members of its own dictionary; the paper says so itself.
  - (ii) Table S63 shows that the number of forms averaged, the lack-of-fit basis and the bootstrap were set "after", on these samples. The paper says this, but then Section 6 is in-sample evidence for the reported procedure, and it is the *only* evidence of an accuracy gain.
  - (iii) The one real-data case with two regressors (ENIGH, n = 32,007, S12) goes against the claim. The formula is rejected for seven of eight shares. The CF check rejects the condition for six of eight. The one reported formula is reproduced in one of three search runs. That run used the single-formula variant; the procedure of the paper was never run on it.
  - The introduction mentions the Mexican application without saying what it found. That is selective.
- **Change required:**
  - Run the paper's procedure on at least one real multi-regressor problem (the ENIGH data, or a production function or price-and-income demand) and report it in the main text, whatever the outcome.
  - Add a multi-regressor Monte Carlo calibrated to real data, as Section 4 is, with truths not drawn from the library or grammar (for example translog/CES fits and a nonparametric fit of real data), on fresh samples with all constants frozen.
  - Without these, the "where it gains" claim should leave the abstract.

### M3. Abstract and conclusion misstate the Section 6 result. *(Must fix; internal inconsistency.)*

- **Where:** Abstract, "Accuracy gains appear in simulations with two and three regressors and a strong first stage: elasticity errors are a half to a third of the spline's, also for laws on no list." Conclusion, "Fourth, with two and three regressors ... a half to a third ... for laws on the lists and for laws of the search class on none."
- **Problem:** Section 6 gives the ratios by number of regressors.
  - Listed laws: 0.59, 0.44, 0.26 at d = 1, 2, 3.
  - Laws on no list: the gain "is mostly lost at three, where an average is reported in 38 of 90 samples and the median error is 0.190 against 0.247" (ratio 0.77).
  - "A half to a third" corresponds to the figures pooled over d = 1–3 (0.040/0.088 = 0.45; 0.052/0.176 = 0.30), not to "two and three regressors".
  - The second study's base design gives 86% coverage for laws on no list with a strong first stage, which contradicts "the coverage holds for laws in the class with a first stage that is not weak".
- **Change required:** State the ratios by d. Say in the abstract and conclusion that for unlisted laws the gain is at one and two regressors only. Report the 86%.

### M4. The "form-free spline" benchmark is a strawman and the natural benchmark is missing. *(Must fix.)*

- **Where:** Table 2 and Table S5, "Spline, richer"; abstract, "about half the length of the interval of a form-free spline".
- **Problems:**
  - The only spline interval reported is for a spline deliberately two sizes above what cross-validation chose (six or eight columns where CV picks one or four). No interval is reported for the CV-tuned first-step spline with CV repeated in the bootstrap. That is the fallback of the procedure itself and the obvious form-free comparator.
  - In the British calibrations CV gives the first step a single column in log x in about 74% of replications. The first-step "spline" is then the Working–Leser form, and the procedure's interval falls back on it in half the resamples. The "half the length" claim is therefore largely "WL-like interval against an undersmoothed spline".
  - The "spline truth" off the class is the richer spline fitted to the sample. The richer-spline estimator is correctly specified for it by construction, so "only the interval of the richer spline holds" is close to a tautology. Even so it covers only 82% in UK 1980–82 (Table 2).
  - "About half" holds in the British calibrations only; the Italian ratios are 0.64–0.86. The abstract drops that qualifier, though the introduction keeps it.
- **Change required:**
  - Add the CV-spline interval with tuning repeated, and a standard undersmoothed or bias-corrected sieve band (for example Chen–Christensen–Kankanala, already used in Section 6), to Tables 2 and S5.
  - Add an off-class truth that is not a member of any competitor's family.
  - Restore the British-only qualifier in the abstract.

### M5. The reported interval is an ad hoc mixture whose length and coverage are driven by an unstable tuning choice. *(Must fix or demote; acknowledged, not resolved.)*

- **Where:** Section 2.3, "The statistics of a resample are not recentred ... no form passes in a median of one half ... to three quarters ... of the resamples"; Section 5, "cross-validation does not choose it stably".
- **Problems:**
  - The interval is centred on formulas but is in good part the distribution of the first-step spline, because uncentred bootstrap tests over-reject.
  - Its length depends on the CV choice of the first step, which changes with the folds: one column in an earlier run, four and six in this one.
  - On UK 1995 with a covariate the interval is [0.06, 0.74], against [0.56, 0.79] without, because CV picked eight columns.
  - When the procedure correctly falls back to the spline (laws outside the class, Section 6), its interval covers 57% and 69%. The "safe" fallback is itself unreliable, which undercuts the phrase "says when none should be reported".
  - Table S5 shows the simpler interval ("tests of the sample held") covers 95/92/95% at 0.97 of the length in the calibrated study. The nested bootstrap is not shown to be needed where the paper leads.
- A procedure whose headline interval triples with the fold seed is not usable by applied researchers.
- **Change required:**
  - Implement the recentred bootstrap the paper itself names (Hall and Horowitz 1996), or a simpler defensible interval.
  - Stabilise the first step (repeated CV, a fixed rule, or averaging over folds), and repeat the tuning inside the bootstrap.
  - Report coverage with Monte Carlo standard errors.
  - Do not present the fallback spline interval as valid without undersmoothing.

### M6. The CF condition, the check, and the missing moment-based baselines. *(Must fix.)*

- **Where:** Abstract and introduction, "the check does not reject the control-function condition"; Section 4, estimators list.
- **Problems:**
  - (i) The check has almost no power at these sample sizes by the paper's own numbers. It rejects in 0.7–5.0% under the null and in 1.3–3.7% with the sample's heteroskedasticity kept. In the large Mexican sample it rejects for six of eight shares. Non-rejection with p = 0.67, 0.80, 0.33 in Section 5 is therefore uninformative, yet it is cited as support in the introduction.
  - (ii) In the calibrated study endogeneity is nearly absent in two of three samples: the sd of the control function is 0.021 and 0.005 against an error sd of 0.084–0.096. The control spline in the DGP is exactly the four-column spline the procedure fits. The lead study is thus close to an exogenous-regressor design with a correctly specified CF. It tests little about "under endogeneity".
  - (iii) No estimator in Section 4 uses the instrument moments alone. A practitioner with a WL or quadratic form uses 2SLS/GMM, which is linear in the parameters and valid without the CF condition. That is the real "textbook" baseline, not "least squares with the control columns of the procedure". Neither OLS (to show how much endogeneity matters) nor an NPIV sieve appears in the calibrated study, although the introduction motivates the paper against NPIV.
- **Change required:**
  - Add OLS, 2SLS-WL, 2SLS-quadratic and one NPIV sieve to Tables 1–3.
  - Add calibrated cells with endogeneity scaled up, and with a CF misspecified beyond the one heteroskedastic variant.
  - Remove the check's non-rejection from the abstract and introduction as reassurance, or state its power next to it.

### M7. The application is neither informative nor credible as it stands. *(Must fix.)*

- **Where:** Section 5.
- **Problems:**
  - (i) The British samples: "the procedure confirms the textbook form and finds nothing new". The interval is 1.13–1.65 times as long.
  - (ii) The Italian sample gives a food expenditure elasticity of 0.11 with an interval including zero, negative for 22% of households, and a WL share falling to 0.02 at the 99th percentile. That is economically implausible and points to the instrument (a regional average wage, 83 values, correlated with regional prices and tastes) or to measurement error in recall expenditure. This is the very subject of Battistin and De Nadai, whose data these are. The paper declines to compare with published estimates ("would not be like with like"). A referee cannot accept an elasticity of 0.1 for food without that comparison.
  - (iii) In UK 1980–82 the five averaged forms are all kinked formulas from the searches, on a regressor with 33 distinct values. These are forms excluded by (B3), for which Section 7 "says nothing on intervals", and "what a formula says between the 33 values ... comes from its form".
  - (iv) The conclusion's "When to use it" asks for "one continuous instrument per endogenous regressor", yet two of the three samples have discrete instruments and Lemma 1 fails there.
  - (v) Tail elasticities are unit-dependent: −0.04, 0.06, 0.20 and 0.66 at the first percentile across units. Only the median is validated.
- **Change required:**
  - Compare with the published elasticities on the same samples, with the same demographic controls.
  - Report 2SLS and NPIV estimates beside the procedure's.
  - Either explain the Italian result or drop the sample.
  - Report the elasticity curve with a band over the range, and coverage away from the median in Section 4. The quartiles appear only in Table S5.
  - Reconcile the "continuous instrument" requirement with the data used.

### M8. Title and positioning promise what the paper disclaims. *(Must fix; overclaim by framing.)*

- **Where:** Title, "Tested Closed Forms ... with Symbolic Search"; abstract, "It makes no claim to the form"; Section 4, "The searches change nothing here"; Section 2.4, "For a law that is on the lists the searches add nothing".
- **Problems:**
  - The output is a model average of forms that change from run to run, so the interpretability that motivates closed forms is gone.
  - Symbolic search contributes only on laws drawn from its own grammar.
  - Pooling nine searches instead of three worsens the error (0.055 to 0.085), which signals search-induced overfitting. It also means the number of runs is an unvalidated tuning constant ("not measured" in Table S63).
  - The method is non-reproducible only because the searches are run multithreaded. The package can be run serially and deterministically, so this is the authors' choice, not a property of the method.
- **Change required:**
  - Retitle around what is delivered: specification tests with generated regressors, and averaging over non-rejected parametric forms.
  - Run the searches deterministically.
  - Report sensitivity to the number of runs and iterations.

### M9. The theory does not cover the procedure, and its proofs have had no independent check. *(Acknowledged with unusual candour; the acknowledgement suffices for scope but not for space or reliability.)*

- **Where:** Section 2.5; Replication, "The proofs ... are not machine-checked ... no third party has checked them."
- **Problems:**
  - Proposition 1, Theorem 1 and Corollary 1 concern the first-ranked formula from a fixed list with a fixed basis, an exactly correct control spline (B2), a high-level (B5) that is assumed and not proved in the unidentified case, and smooth forms. The reported object (a pretested average with a bootstrap interval, CV bases, searched candidates, kinked forms) is covered by none of it.
  - I read S17 and found no error in the arguments for (S4), Theorem 1(a)–(c) or Corollary 1. They are standard two-step expansions. I did not verify every remainder bound.
  - The 19% against 2.6% rejection on the same 540 samples (S5.2) does confirm that the correction matters, which is the theory's one practical payoff.
  - Minor confusion: Section 7 reports that the *corrected* test against the first-step basis also rejects a true form in 21%, there because the basis was CV-chosen. The two near-identical figures with different causes should be separated explicitly.
- **Change required:** Cut Section 2.5 to a page stating the theorem for the tests, which is what is used. Move the rest to the supplement. Say plainly in the abstract that inference for the reported estimator is simulation-based only.

### M10. Monte Carlo precision and the bootstrap size. *(Must fix.)*

- **Where:** Tables 2, S5, S9.
- **Problems:**
  - Coverage per cell uses 120 replications, a standard error of about 2 points at 95%. Section 6 uses 34–72 cases per design, a standard error of 3–6 points.
  - Comparisons such as 93.8% against 95.0% against 95.2%, the "90.8% to 99.2%" range, or 86% against 97% are within noise. Several pre-specified "expectations" hinge on such differences.
  - No standard errors appear in the main tables.
  - B = 99 with the 2.5/97.5% order statistics is not a pivotal choice, since (B+1)α is not an integer, and it is small for a percentile interval built on a mixture distribution.
- **Change required:** Report Monte Carlo standard errors throughout. Use B ≥ 399 on at least a subset, to show the results do not depend on B. Raise the number of replications with intervals.

---

## 3. Minor concerns

- **m1.** Section 4 says where WL is false the procedure "is the more accurate in the Italian calibration ... and in the British sample of 1995 under the quadratic truth". Table 1 shows the false WL form still beats the procedure in UK 1980–82 under both non-WL truths (0.080 vs 0.105; 0.099 vs 0.106) and in UK 1995 under the library truth it is a tie (0.156 vs 0.151). Say so.
- **m2.** "In the class" in Section 4 means "literally a template or library form". No truth is in the search class but off the lists. Rename it, or add such a truth.
- **m3.** Units: "moves by at most 0.04" is relative to the baseline. The range across units in UK 1995 is 0.65–0.70. In Table 4 (UK 1995, file units) the point estimate 0.70 sits near the top of [0.56, 0.74]; comment on the asymmetry.
- **m4.** Abstract, "82% ... 91%": the underlying figures are 80.6/82.5% and 90.0/91.7% at the quartiles. The abstract quotes the upper values without saying "quartiles". The procedure's 90% is itself below nominal in a cell that is in the class.
- **m5.** BIC weights across near-duplicate forms (five kinked variants with weights 0.13–0.29) double-count one shape. Consider de-duplication by fitted values at a coarser tolerance.
- **m6.** Italian sample: the BIC uses n = households while inference is clustered on 83 groups. K = 13 instrument functions of an 83-valued instrument should be justified.
- **m7.** The two tests run at 5% each on five forms with no multiplicity control. A true form is discarded "about one time in fourteen". State the implied size of the set-level decision.
- **m8.** NLS from a single start with at most 100 function evaluations and a |θ| ≤ 10 cube. Report how often the bound binds or the budget is exhausted, and sensitivity to multistart ("not measured").
- **m9.** Zero shares are kept and covariates are only partialled out. In S12 the shares are 39–59% zeros. State the estimand.
- **m10.** The paper reads as a project log: "expectations met", "earlier run", "variant", "single-formula version", "samples not fresh", fourteen-item scorecards. Readers want the estimator, the designs and the results. Keep one sentence on pre-specification and move the scorecards entirely to the supplement. The pre-commitment cannot be verified in an anonymous copy in any case.
- **m11.** The supplement uses "the procedure" for a different estimator in S2–S8 and S10–S13. This is confusing and should be relabelled throughout.
- **m12.** Table S63 lists "not measured" for most constants. At minimum vary the number of control-spline columns, K, and the number of forms tested.
- **m13.** Section 7 measures delta-method intervals, which the procedure does not report. Either connect them to the reported interval or shorten the section.
- **m14.** The acknowledgement says an AI system "derived and checked the proofs, and drafted the text". Check the journal's policy on AI-generated content; responsibility for the proofs must rest on a human check (see M9).

---

## 4. Missing literature

- **Model averaging and post-averaging inference:**
  - Hansen and Racine (2012), jackknife model averaging.
  - Zhang and Liu (2019, *Econometric Theory*), inference after model averaging.
  - Liu (2015, *Journal of Econometrics*), distribution theory of least-squares averaging.
  - Charkhi and Claeskens (2018), post-AIC inference.
  - Hjort–Claeskens-type FIC intervals for the reported functional.
- **Pretest and bootstrap after selection:**
  - Andrews and Guggenberger (2009), hybrid and size-corrected inference after pretests.
  - Chatterjee and Lahiri (2011) and related work on bootstrap failure after selection.
  - Rinaldo, Wasserman and G'Sell (2019), sample splitting.
- **Specification testing with generated regressors and control functions:**
  - Stinchcombe and White (1998), Stute (1997), Escanciano (2006), for omnibus alternatives to a fixed-basis test.
  - Lee (2007, *Journal of Econometrics*) and Hoderlein-type tests of CF restrictions.
  - Tests of the control-function assumption itself.
- **Engel curves, endogeneity and measurement error:**
  - Blundell and Robin (1999) and Lewbel and Pendakur (2009), both cited only in the supplement.
  - Hausman, Newey, Ichimura and Powell (1991).
  - Deaton and Muellbauer (1980).
  - Gorman's rank results (Lewbel 1991), which bear directly on which closed forms are admissible.
  - Shape and adding-up restrictions.
- **Flexible parametric functional forms in economics:**
  - Diewert and Wales (1987) and Gallant's (1981) Fourier flexible form, as the classical "form between parametric and nonparametric".
  - Ramsey's RESET as the applied baseline specification test.
- **Symbolic regression in economics and causal settings:**
  - Applications in macroeconomics and finance beyond Verstyuk–Douglas.
  - Equation discovery with instruments or under confounding.
  - Sparse regression with IV (for example SINDy-type methods with instruments), which is the nearest ML analogue.
- **Weak instruments in CF and NPIV:** beyond Han (2020), Freyberger (2017) on completeness tests and Andrews–Stock-type guidance for first-stage diagnostics in nonlinear models.

---

## 5. Recommendation

**Major revision, with a real risk of rejection after it.**

The work is careful, unusually honest and replicable. The corrected tests (Theorem 1(b)–(c), with the 19% against 2.6% demonstration) are a correct and useful small contribution. But by the paper's own evidence the proposed procedure has no demonstrated advantage in any realistic design. It ties a polynomial in logs in the calibrated study. It "finds nothing new" in the application. Its gains are confined to synthetic laws drawn from its own dictionary, on samples used to tune it. Its only multi-regressor real-data run is negative.

**The three changes that would most improve it:**

1. **A realistic multi-regressor test on fresh ground (M2).** A calibrated Monte Carlo and a real application with two or three regressors, all constants frozen, truths not drawn from the library or grammar, reported in the main text. If the procedure wins there, the paper has a result. If not, reposition it (M1, M8).
2. **Honest baselines and a defensible interval (M4, M5, M6, M10).** Add OLS, 2SLS for the textbook forms, the CV-spline interval with tuning repeated, and an NPIV band to the calibrated study and the application. Stabilise the first step and fix or replace the uncentred nested bootstrap. Report Monte Carlo standard errors.
3. **Align abstract, title and conclusion with the tables (M1, M3, M8).** Correct the "two and three regressors ... also for laws on no list" statement. Put the polynomial-in-logs tie next to every 95%/half-length claim. Retitle away from "closed forms" and "symbolic search". Repair or drop the Italian application (M7).

**Is it a finished, standalone piece of work?** It is complete as a document: every claim is traceable and limitations are stated. It is not finished as a contribution. What is missing is (a) a positive result on realistic data in the region where gains are claimed, (b) the practitioner's baselines, and (c) an interval that does not depend on the fold seed. It also carries too much of its own development history to read as a standalone paper. A reader needs the supplement's S3 and S14 to understand why the procedure is what it is.

---

## 6. Fit

Empirical Economics is a defensible venue for a methods paper with simulation and application, but only if the application delivers an empirical finding or the method is shown to help applied researchers. At present it does neither.

- As it stands, with its emphasis on a computational pipeline, large simulation studies, symbolic regression and a replication package, the paper fits ***Computational Economics*** better, or ***Journal of Econometric Methods*** if cut down to the tests with generated regressors plus the calibrated evidence. Both accept procedure-and-simulation papers without a new empirical finding and are more receptive to carefully documented negative or mixed results.
- ***Computational Statistics & Data Analysis*** is a further option for the simulation-heavy version.
- If M2 produces a real multi-regressor application with a substantive result, Empirical Economics becomes the right venue, or the replication/methods track of *Journal of Applied Econometrics* at a stretch.
