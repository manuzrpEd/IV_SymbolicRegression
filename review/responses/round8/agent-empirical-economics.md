# Referee report

**Manuscript:** "Do Searched Closed Forms Help under Endogeneity? Tested Functional Forms with a Control Function in Two Pre-specified Studies"
**Journal:** Empirical Economics

**What I read.** All of the paper. In the supplement: S1, S2, the start of S3, S10, S12, S13, S14, and Tables S1–S7 and S48. I did not check the proofs in S15 line by line; I only re-derived the influence term (4) heuristically, and it comes out as stated.

---

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, candidate closed forms (a library, textbook templates, three symbolic-regression searches) are estimated by NLS with a control spline. The five best by BIC face a lack-of-fit test and a J test whose variances allow for the estimated first stage. The report is the BIC-weighted average of the forms that pass, or the first-step spline if none does, with a bootstrap interval that repeats the tests.
2. At fixed forms the two tests hold their level for a first-stage R² of 0.18 or more and have power; a version that ignores the generated regressors rejects true forms in 19–24% of samples.
3. In a Monte Carlo calibrated to a Mexican survey (two regressors), the procedure ties a BIC-chosen polynomial in logs at n = 2,000 and beats the first-step spline. At 8,000 it beats the polynomial and not the spline. Its interval covers in 92% (listed truths) and 85% (others), against 86% and 66% for the polynomial and 97% and 94% for a post-lasso.
4. The symbolic search adds nothing or costs a little for listed truths, and helps when the truth is a compact formula of the search's own class. The procedure fails without warning when the control function lies outside the control spline, and when the truth is off-class at high noise.
5. On the full Mexican survey the procedure returns a spline with a warning for six of eight shares. On three Engel samples it confirms Working–Leser or returns what every estimator returns. Nine of eighteen pre-specified expectations were met.

---

## 2. Major concerns

### M1. The headline results are for the procedure *without* the searches; the procedure of Section 2, and the one applied in Section 7, has them. (Must fix.)

- **Where.** Table 2 caption ("without the searches"), Table 4 ("without the searches"), and the abstract ("the procedure ties a polynomial in logs chosen by BIC (0.85 to 1.16 of its median error)").
- **Problem.** Section 2.2 step 2 defines the procedure with three searches, and Section 7.1 runs it with "the searches … among the candidates". The 0.85–1.16 range and, as far as I can tell, every coverage figure in Table 3 belong to a different estimator (library and templates only).
  - With the searches, Table S3 gives a median error of 0.094 under the additive truth (against 0.071 without). That is about 1.65 times the polynomial's 0.057 in Table 2, and above the first-step spline's 0.083. The 40-replication subset differs from the 250 of Table 2, but the gap is large.
  - Under the quadratic truth it is 0.096 with against 0.079 without.
  - No coverage of the interval with the searches in the central study is reported anywhere I could find.
- **Consequence.** The abstract's "ties" does not describe the procedure as defined, and the title's question is answered from 40 replications per cell.
- **Change required.** Either (a) redefine the procedure as library plus templates and treat the searches as an optional add-on throughout, including Section 7; or (b) rerun the central tables, with intervals, for the procedure with the searches at the full 250/200 replications, and quote those numbers in the abstract. Either way, state in the abstract which version each number belongs to.

### M2. The abstract and conclusion misstate several table results. (Must fix.)

- **(a) "with 8,000 it beats the polynomial and ties the spline" (abstract).** Table 4 and Section 5 give ratios to the spline of 1.00, 1.27, 1.03 and 0.95. Under the cubic the procedure is 27% worse than its own first step and worse than the post-lasso (0.078 against 0.061 and 0.063). That is a loss, not a tie. "Beats the polynomial" also includes 0.97 under the bumps (closer in 62%).
- **(b) "It loses to the right textbook form by a factor of 1.2 to 1.4" (conclusion).** At n = 8,000 under the translog truth, Table 4 gives 0.067 for the procedure against 0.040 for the fixed translog, a factor of 1.68. At this point the procedure is no better than the spline (0.067) although the true form is among its templates. This is not discussed. Explain why a listed true form yields no gain at 8,000: is the translog outside the top five by BIC, or rejected?
- **(c) "Under truths outside its lists the interval … covers in 80 to 90%" (conclusion and Section 5 summary).** Table 4 gives 78.3% under the bumps at 8,000 and Table 3 gives 79.5% under the searched formula. Table S2 gives 71–74% with the CF outside the spline.
- **(d) "at least as accurate as a translog imposed where it is false (0.77 to 0.98)" (Section 5).** The 0.77 is the additive truth and the 0.98/0.99 the quadratic truth. Both are nested in the translog, so the translog is not false there. Where it is false the range is about 0.87–0.97.
- **(e) "in a median of 64 to 74% of the resamples no form passes" (Section 5), against "64–69%" in Table S1, E11.**
- **(f) "The constants of the procedure do not drive these results" (Section 5, Sensitivity), against Section 2.2: "For most of them the sensitivity has not been measured."** Table S4 covers one truth, n = 2,000, no searches, no intervals, in a cell where an average is reported in 97% of samples. It cannot support the general sentence. Restrict the claim to what S4 shows, or extend S4 to coverage and to a listed truth and the 8,000 cell.
- **(g) Third contribution, "the procedure as software, in one call", against the Replication section: the package "takes endogenous regressors only, and the study with an exogenous regressor of Section 5 uses the programs of that study."** The one-call software cannot run the central study or the Mexican application. Either extend the package or drop the contribution.

### M3. The main rival is handicapped by BIC, and the natural simple rivals are missing from the headline tables. (Must fix.)

- **Where.** Section 5, "the likely reason is that BIC chooses a low degree", and "which suggests that BIC still chooses the first degree" at n = 8,000.
- **Problem.** The comparison that carries the abstract (coverage of 86%/66% for "the polynomial's" interval; "beats the polynomial" at 8,000) is against a polynomial whose degree is under-selected by BIC at a signal-to-noise ratio of 0.8. At 8,000 with a translog truth, the degree-2 polynomial with products *is* the true form, yet "the polynomial" has error 0.087 against 0.040 for the fixed translog. So the win at 8,000 is a win against BIC, not against polynomials. The paper offers this as a "likely reason" and never shows the distribution of selected degrees.
- **Changes required.**
  1. Report the selected degree by cell.
  2. Add a polynomial chosen by AIC or cross-validation, and a Mallows or BIC-weighted average over degrees 1–3. The latter is the like-for-like rival of an average of forms.
  3. Put "the choice by BIC among the textbook templates" into Tables 2–4 with its interval. It is listed as an estimator in Section 5 but appears only in Table S2, where it has errors of 0.105 and 0.102 against the procedure's 0.102 and 0.103. That is the same accuracy from eight templates with no library, no tests and no search. If that holds across truths, the library and the tests add nothing to accuracy at these conditions, and readers need to see it.
  4. Report fractional polynomials and stepwise selection, both named in the estimator list and absent from Tables 2–3.
  5. Add a two-line pretest rival: Working–Leser or translog tested with the paper's own lack-of-fit test, else the spline. This isolates what the library adds over "test the textbook form".

### M4. The central design imposes the maintained condition that the same data reject, and builds the control function inside the procedure's own basis. (Must fix; partly acknowledged, not enough.)

- **Where.** Section 5 Design and S1: "v is independent of the instruments", "g the control function estimated … in the four columns of the procedure". Section 7.1: the check rejects the CF condition for food at home (p = 0.000), the share the design is calibrated to.
- **Problem.** The Limitations paragraph says "the control function of their base designs is the spline that the procedure fits", but does not draw the consequence. The headline numbers hold under exact CF validity and an exactly specified control spline, on a survey where the paper's own diagnostic says the condition fails. The only departure studied (a sine) is either catastrophic at three times the scale or harmless at the survey's scale. No design reproduces the kind of failure the survey actually shows, such as a heteroskedastic first stage or residuals not independent of Z.
- **Change required.** Add a cell that resamples (v, e) *conditionally* on the instruments (within cells of the fitted first stage, or in a pairs-type design that keeps the survey's dependence of (v, e) on Z). Report error and coverage for the procedure, the polynomial, the post-lasso and 2SLS there. Without it, "calibrated to a household survey" overstates what the design inherits from the survey.
- **Related fragility.** In the CF-outside ×3 cells of Table S2, the OLS translog (0.148, 0.146) beats the procedure (0.236, 0.222), and the polynomial with the same four control columns is unaffected (0.110). The fallback spline is thus far more fragile to CF misspecification than a parametric fit with the same controls. The paper reports the loss but does not explain the mechanism or offer a diagnostic, such as comparing fits with 4 and 6–8 control columns. Section 5 says a 6-column control spline was tried only under the correctly specified design.

### M5. The reported coverage belongs to a B = 99 interval that is systematically longer than the converged one. (Must fix.)

- **Where.** Section 5: "More resamples do not help: … 399 resamples covers in 83.3% and that with 99 in 86.7%, at 0.91 of the length"; Table S5.
- **Problem.** A 9% systematic shortening when B goes from 99 to 399 means the B = 99 percentile interval is biased outward, and its coverage overstates that of the procedure a user would run. Section 7 uses 999, and S2 says "Published intervals should use more resamples than these." All headline coverages (92.4%, 85.3%, and the rivals') are B = 99 numbers. "More resamples do not help" frames this backwards: more resamples reveal lower coverage. The same applies to the rivals, so rankings may survive, but levels will not.
- **Change required.** State exactly which order statistics are used. Recompute coverage with B of at least 399 for all intervals on a subset large enough to estimate it; 60 samples with a standard error of 4.8 points is not enough. Report converged coverage in the abstract.

### M6. "The tests hold" is not established at the sample sizes and instrument dimensions where the tests are used. (Must fix.)

- **Where.** Conclusion ("The tests hold"); Section 4 covers n ≤ 4,000 with a log-linear first stage and one instrument per regressor.
- **Problem.** In the calibrated design K grows (19, 26, 36 instrument functions), and the true translog is rejected by the lack-of-fit test in 10.0% of 120 samples at 8,000 (standard error about 2.7). At 32,000 an average is reported in only 87% of translog-truth samples, so in at least 13% all five forms fail, including the true one if it is among the five. The rejection rate at 32,000 is not reported. The application's central finding ("the tests reject every form for six of eight shares") is at n = 32,007, K = 36, with cluster-robust variances that were never simulated. It cannot be separated from size distortion.
- **Changes required.**
  1. Report rejection rates of the true form at 32,000.
  2. Run the fixed-form size study at n = 8,000 and 32,000 with the calibrated design's a(Z), and with clustered sampling of the survey's sampling units.
  3. Until then, qualify "hold their level" in the abstract with the range of n and K.

### M7. The check is over-interpreted in the application. (Must fix.)

- **Where.** Section 7.1: "the check rejects the control-function condition for the same six".
- **Problem.** Section 2.3 says a rejection means the condition fails *or* the basis is too small, and that Hansen's sieve J is needed to tell them apart. That statistic is not reported for the Mexican shares. With one excluded continuous instrument (plus household-size dummies, and size is also a regressor), the 36 "moments" are functional-form and separability moments, not over-identifying exclusion restrictions. The paper says so for the J test in Section 6 but not here. With 32,007 observations any approximation error rejects.
- **Change required.** Report the sieve-J beside the check for each share and word the conclusion accordingly, or soften it to "the check rejects; it cannot distinguish a failure of the condition from an insufficient basis".
- **Related.** S12 finds weighted and unweighted fits differ significantly for five shares and notes they should agree "under a correctly specified conditional mean". That is further evidence of misspecification, and it belongs in the paper, not only in the supplement.

### M8. The positive half of the conclusion rests on a truth manufactured by the search and on a study the paper itself calls exploratory. (Overclaim; partly acknowledged.)

- **Where.** Conclusion: "where the relation is a compact formula outside the usual families and the data are informative, yes."
- **Problem.** The supporting evidence has two parts.
  - Section 8: laws drawn from the search grammar, samples reused to choose variants, six laws per ratio, a weak spline benchmark, and additive-only rivals. All of this is acknowledged, which leaves the section as illustration, not evidence.
  - One calibrated truth, "a formula that symbolic searches had found on the survey". That truth is by construction reachable by the same search with the same settings. It is 0.034 standard deviations from a listed form, and the gain is 0.91 (27 of 38) at 2,000 and 0.72 at 8,000, on 40 replications.
  
  No economic relation of this kind is exhibited. In the only real-data case where the search mattered (two Mexican shares) the paper says the report "should be read as the spline's".
- **Change required.**
  - Tone the conclusion down to "can help in a constructed case", or add truths that are compact, off-list and *not* generated by the search (for example a known structural form such as an AIDS/QUAIDS share with a price index, or a Stone–Geary or CES form with constants outside the cube), at 250 replications.
  - Rerun Section 8 on fresh laws and samples for the final procedure with interaction-capable rivals (polynomial with products, post-lasso). At present these appear only in Section 5.

### M9. Coverage is assessed at the one point where the procedure is most stable. (Must fix.)

- **Where.** Tables 3, 4 and 5: "elasticity at the median household".
- **Problem.** Regressors are divided by the sample median, so the median household sits at log x = 0, where all candidate forms are pinned down best. The paper itself shows elasticities in the tails moving from −0.04 to 0.66 with units (Section 7.2). S1 says elasticities at the quartiles and means over interior households were computed, but their coverage is not in the paper.
- **Change required.** Report coverage at the quartiles and for the average elasticity over interior households, for the procedure and all rivals. If it is materially worse, the abstract must say "at the median household".

### M10. The bootstrap interval is a hybrid whose defining feature the paper shows to be unnecessary. (Acknowledged; acknowledgement insufficient for a methods paper.)

- **Where.** Section 2.3: "no form passes in a median of one half … two thirds … three quarters of the resamples"; Section 5: "repeating the tests is not shown to be needed here".
- **Problem.**
  - Because the tests are not recentred, the interval is mostly the first-step spline's interval, with the sample's tuning held, placed around a point estimate from the formulas. Its coverage is an unprincipled mixture.
  - Its length depends on a cross-validation tuning that is unstable. S2: "An interval whose length triples with the folds is a weakness of the procedure as it stands."
  - Holding the tests gives the same coverage in both calibrated studies, while S10 says it costs ten points on the Section 8 samples. So the paper has contradictory evidence on its own design choice.
  - No theorem applies. The paper cites Andrews and Guggenberger on why such bootstraps can fail.
- **Change required.** At a minimum, implement the two remedies the paper names (recentred tests; tuning repeated or averaged over folds) and compare them. Alternatively, drop the bespoke interval and recommend the richer-spline or post-lasso interval, which the paper already concedes is more reliable. A device evaluated only at B = 99 at one point (M5, M9) is not yet a usable product.

### M11. Pre-specification: the expectation count is uninformative and unverifiable in the review copy. (Must fix the presentation.)

- **Where.** Abstract: "Nine of eighteen pre-specified expectations were met"; Table S1.
- **Problem.**
  - The bands were "written from a few trial replications outside the design". They are pilot-informed forecasts of the same data-generating process, not hypotheses.
  - Several are compound (E12, E13). Several "failures" favour the procedure (E2, part of E12), and S3 concedes that "several thresholds were wide … so that meeting them is weak evidence".
  - A raw count mixes these and tells the reader nothing about the method. It has no place as the last sentence of the abstract.
  - The title says "Two Pre-specified Studies", but the paper has four simulation studies. The Section 8 studies were specified for a *different* rule and reused for tuning. Seven Mexican shares were rerun after a code correction (S1).
  - The referee cannot verify commit times ("URL withheld").
- **Change required.** Supply an anonymised, time-stamped archive. Replace the count by the list of unfavourable failures. State in the title or abstract only what was pre-specified for the procedure as reported.

### M12. Theory: provenance and scope. (Must fix before acceptance.)

- **Where.** Replication section: "The proofs … were derived with the assistant … no third party has checked them"; Acknowledgements: the assistant "derived and checked the proofs".
- **Problem.** The paper does not say that the author verified the proofs. A theorem stated in a journal article must be vouched for by an author. Otherwise Theorem 1 should be presented as a heuristic derivation and the claim "the two tests are valid tools" should rest on Section 4 alone. The journal's AI-use policy should also be consulted: the assistant is described as having drafted the text and run the experiments.
- **Substantive gaps.** These are acknowledged, which is to the paper's credit, but they leave the theorem covering almost nothing the procedure does:
  - a fixed finite list containing the truth;
  - a control spline that is exact;
  - K fixed;
  - the global minimiser;
  - no kinks (yet kinked forms are what is averaged in the UK 1980–82 sample);
  - (B5) assumed, not proved;
  - a numerical-rank rule for the degrees of freedom;
  - the check has "no null distribution derived here".
- **Change required.** An explicit author statement of verification, or independent verification. Also a result for the check (even under a fixed basis) or its removal from the list of "tests".

### M13. The applications deliver no empirical finding. (Acknowledged; weakens fit for this journal.)

- **Where.** Section 7.1: "the procedure adds nothing to a spline"; Section 7.2: "confirms the textbook form and finds nothing that it lacks"; Italy: "not … an estimate of the food elasticity in Italy".
- **Problem.**
  - Mexican survey: a spline with a warning for six shares, and two single-form reports "to be read as the spline's". The shares have many zeros, which are not modelled. Wages per head instrument expenditure per head with a shared denominator, and the instrument's validity is not discussed. The sample is selected (wage-earning nuclear households). The estimates are unweighted.
  - UK samples: the procedure reproduces Working–Leser.
  - Italy: uninterpretable.
- **Assessment.** The honesty is appropriate, but an applied reader gets no case in which the method changed a conclusion.
- **Change required (must, for this journal).** Add at least one application in which the tests or the average matter. Examples: a production function or demand curve with a strong continuous instrument, or the Mexican data restricted to shares without mass at zero and with demographic controls. Otherwise recast Section 7 as a negative illustration and shorten it.

---

## 3. Minor concerns

- **m1.** Table 3 caption: "effect of household size on the share, ∂w/∂ log x1". Expenditure is the first regressor; this should be x2.
- **m2.** Table 3: under the bumps, the size-effect coverage of the procedure (57.5%) and the post-lasso (57.5%, in the text) are identical. Confirm this is not a transcription error. The post-lasso's size-effect column is not in the table.
- **m3.** Table 3: the richer spline's interval length jumps to 0.399 and 0.420 under the cubic and searched truths, against 0.22–0.28 elsewhere. Explain.
- **m4.** S12 and Table S7 note that the derivative with respect to log household size is not identified from integer sizes. Yet "size effect" coverage is a headline column of Table 3. Move the caveat to the paper or use a finite difference.
- **m5.** Coverage at 8,000 rests on 60 replications (standard errors of 3–5 points), and the 32,000 cells have no intervals. Statements such as "covers more often" at 8,000 are within noise for several truths.
- **m6.** Section 4, "discards a true form … about one time in fourteen". With five forms each tested twice at 5% and no multiplicity adjustment, give the probability that all five true or near-true forms fail and its growth with n. It is the mechanism behind the 77%/87% "average reported" rates under a true translog.
- **m7.** BIC omits the control columns and uses n = households under clustering. The latter matters at 9,003 sampling units and 32,007 households.
- **m8.** One start, 100 function evaluations, and a cube |θ| ≤ 10: give the share of candidates hitting the bound or the evaluation cap.
- **m9.** Units non-invariance (Section 2.4) is a real defect for a published method. At least report results under log-scale re-centring for the Monte Carlo, not only the Engel samples.
- **m10.** The paper has no figure. Plots of the seven truths against the survey spline, of error ratios by n, and of coverage by truth would replace pages of in-text numbers. The prose is a sequence of ratios that is very hard to audit.
- **m11.** Table 7 caption refers to "the interval from 99 resamples of Section 7.2" from inside Section 7.2.
- **m12.** Table 6: for food away from home the estimate (2.000) sits at the edge of its interval [1.588, 2.033]. The text says so, but then the "interval of the procedure" is not an interval for the reported estimator. Flag this in the software output.
- **m13.** "Safe middle" and "never far from the better of a parametric fit and a spline" (Introduction) are contradicted by the factor of 1.27 against the spline (cubic, 8,000), 1.68 against the true translog (8,000) and 2.1 against the polynomial (CF outside). Qualify.
- **m14.** The half-sample evidence ("6 of 30") is used three times as the motivation for averaging, yet S10 says "the gain of the average is modest". The motivation should carry that qualifier.
- **m15.** The main paper depends on a 74-page supplement and cites about 110 references in a three-page related-work paragraph. Cut the survey to what is used.
- **m16.** 2SLS and OLS intervals in Table 6 are delta-method while the others are bootstrap. Say so in the text when comparing lengths.

---

## 4. Missing literature

**Would insist on:**
- Chen, Christensen and Kankanala (2025) is cited but not run. A data-driven sieve NPIV, or at least a sieve 2SLS with a data-driven dimension, is the natural "no control function" baseline when the check rejects.
- Chernozhukov, Newey and Santos (2023, *Econometrica*), "Constrained conditional moment restriction models", and Zhu (2020) or Freyberger and Reeves on shape-restricted inference: alternatives to closed forms for regularising.
- Hansen (2014) and Cheng, Liao and Shi are partly cited. Add Hansen and Racine-type jackknife averaging over *sieve* dimensions as the averaging rival called for in M3.
- Symbolic regression in economics and econometrics: Balla et al. and other recent applications. Also equation discovery with instruments or causal structure, such as work on "instrumental" or "causal" symbolic regression, and Bayesian symbolic-regression priors in economics. At present Verstyuk and Douglas is the only economic citation.
- Bootstrap after model selection and post-selection inference by sample splitting: Rinaldo, Wasserman and G'Sell (2019); Fithian, Sun and Taylor (2014).
- Engel curves with the same data: Blundell, Duncan and Pendakur (1998), Lewbel (1991), and Blundell, Horowitz and Parey for shape-restricted demand.
- Specification tests with generated regressors and a CF: Lee (2013?) and Hahn, Liao and Ridder (2018, "Nonparametric two-step sieve M estimation and inference").

**Would be nice:**
- Equivalence testing beyond Lavergne (2014): Dette et al. on relevant hypotheses.
- Weak-instrument-robust CF inference.

---

## 5. Recommendation

**Major revision**, near the reject boundary for this journal as the paper stands.

**Is it a finished, standalone piece of work?** No.

- It is an unusually candid record of a method that did not beat simple rivals. But the procedure evaluated in the headline tables is not the procedure defined (M1).
- The abstract contradicts the tables in several places (M2).
- The key rival is a straw man by construction of BIC (M3).
- Reported coverage is not converged and is taken at a single favourable point (M5, M9).
- The interval is a self-described unfinished device (M10).
- The software does not cover the central case (M2g).
- The proofs are unverified by a human (M12).
- No application yields a finding (M13).
- It is not standalone: essential comparisons (templates by BIC, sensitivity, the 399-resample check, the expectations) live in a 74-page supplement.

**The three changes that would most improve it:**

1. **One procedure, evaluated as defined.** Decide whether the searches are in or out. Rerun Tables 2–4 with intervals for that version at converged B. Report coverage beyond the median household. Correct the abstract and conclusion to match (M1, M2, M5, M9).
2. **Fair and complete rivals.** Polynomial by AIC/CV and averaged over degrees; BIC over templates; a "test the textbook form, else spline" pretest, all in the headline tables with selected degrees shown. Add a design in which the CF condition fails the way the survey suggests (M3, M4).
3. **Narrow the paper to what the evidence supports.** That is the two generated-regressor-corrected specification tests, with size verified at the n, K and clustering of the application, a human-verified Theorem 1, and one application in which testing a textbook form changes a conclusion. Present the average, the bespoke interval and the search as a documented negative or conditional result, not as "the procedure" (M6, M8, M10, M12, M13).

---

## 6. Fit

**As it stands, Empirical Economics is not the right venue.** The journal wants a method useful to applied researchers with an application that shows it. Here the paper's own bottom line is that a post-lasso or polynomial with the same control function does as well at less cost, and the applications return a spline or the textbook form.

**It could fit after revision** in one of two ways:
- as a shorter paper on the two tests (see change 3), with a real application;
- as a pre-registered negative-results simulation paper, if the editor is open to that.

**Better-suited alternatives for the current content:**
- **Computational Economics** or **Journal of Economic Dynamics and Control (computational section).** The contribution is a computational procedure and a simulation benchmark for symbolic regression under endogeneity, and negative or mixed results from a benchmark are acceptable there.
- **Computational Statistics & Data Analysis** or **Econometrics (MDPI).** For the specification tests with generated regressors plus the simulation evidence, without the need for an economically informative application.
- **Journal of Applied Econometrics (replication/data section)** or **Journal of Comments and Replications in Economics.** Only if the paper is recast around the Engel-curve data and the pre-specified design.
