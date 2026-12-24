# Referee report — Journal of Econometric Methods

**Manuscript:** "Symbolic IV: Selecting Economic Functional Forms under Endogeneity" (anonymous review copy, 46 pp. + supplement)

**Recommendation:** major revision (the paper is not acceptable as a methods paper in its present form; see Part 5).

What I read: the whole paper including Appendix A (theory section and proofs from the PDF), and the supplement where the paper points to it (S1, Tables S9, S10, S18, S4, S5, S6). I checked the numbers of the abstract, introduction and conclusion against Tables 1–10 by recomputing sums and ratios.

---

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, candidate formulas (a library of 73/245/1,715 forms, textbook templates, symbolic-regression searches) are fitted by NLS beside a spline in the first-stage residuals and the smallest BIC is selected; a lack-of-fit (LF) test against the first-step spline and a J test of the instrument moments decide whether the formula or the spline is reported.
2. Theory (fixed finite candidate list, fixed bases, correct control spline, a true form among the candidates): BIC selection is consistent, the constants are root-n normal with a variance that accounts for the estimated first stage, and LF and J are asymptotically chi-squared.
3. First simulation study (54 laws, 972 samples): ten pre-specified "expectations" met; elasticity errors a half to a third of the CF spline's; bootstrap-with-reselection intervals cover in 92% / 85%.
4. Second study (72 laws, 792 samples, noisier / weaker designs, CF failures): seven of fourteen expectations met; gains vanish for listed laws with a weak first stage, the tests let through formulas that are not close, coverage 82% / 76% (66% / 64% with a weak first stage).
5. Applications: food Engel curves on three samples (six of seven expectations; a two-constant formula each; form not reproduced on half samples; Working–Leser passes the same tests on the two British samples) and an exploratory Mexican application (one formula of eight, reported in one search run of three).

---

## 2. MAJOR concerns

### M1. The interval that the procedure reports is not a valid confidence interval, and the paper offers no route to one
*Where:* Section 2.3 ("a device ... not one for which we have a theorem"); Tables 4 and 8; abstract ("cover in 92% and 85%", "82% and 76%").

*Problem.* The deliverable is "a formula with intervals for its elasticities". The nominal 95% interval covers in 85% for laws on no list in the *most favourable* design, 84% / 70% with R² = 0.14, 81% / 80% with more noise, 66% / 64% with F ≈ 40/d, 30% outside the class and 64% near it. The delta-method interval that the theorem justifies covers in 74% / 60%. So neither the interval with a theorem nor the interval without one works in finite samples, except for listed laws in the base design. The bootstrap resamples only among five forms fixed on the original sample, does not repeat the first-step tuning, the library ranking or the searches, uses 199 draws and a percentile rule; none of this is justified. In the first study non-finite intervals are dropped from the count.

*Acknowledged?* Yes, repeatedly and honestly (Limitations, "Intervals"). The acknowledgement is not enough for this journal: a methods paper cannot recommend a 95% interval whose documented coverage is 64–85% outside one design.

*Change required.* Either (a) supply an interval with a guarantee — e.g. the union of the delta-method intervals over a model confidence set of candidates not rejected against the best (Hansen, Lunde and Nason), or the split version with the interval of Theorem 1 on the second half plus a union over the forms within a BIC band, or a PoSI-type simultaneous interval over the candidate list — and show its coverage in all designs; or (b) withdraw the word "interval" for the present device and present it as a dispersion measure with its measured coverage. *Needs new computation* (option (b) is rewriting, but leaves the paper without inference).

### M2. Corollary 1 states the wrong coverage; the report rule is a pretest and its conditional and uniform properties are not addressed
*Where:* Corollary 1 ("the delta-method interval ... has its nominal coverage in the limit"); Section 2.2 step 6; Tables 4 and 8 ("over the samples with a reported formula").

*Problem.* The interval is reported only when LF and J do not reject. The corollary gives unconditional coverage for the selected formula; what the user sees, and what the tables measure, is coverage conditional on passing both tests. The J score has the summand a·u − E[aG′]H⁻¹q(G̃), which is correlated with the influence function of θ̂ by construction, and under heteroskedasticity and with the first-stage terms q(Ũ) and q(G̃) are correlated too, so conditional coverage is not nominal even asymptotically; all that follows from the paper's results is the bound (non-coverage given reported) ≤ α/(1 − 2α) + o(1). Second, "formula if two tests pass, otherwise spline" is a Hausman-type pretest estimator. Such estimators are known to have poor uniform behaviour under local misspecification (Guggenberger 2010; Leeb and Pötscher 2005). The paper cites Leeb–Pötscher only for the BIC step. The near-class design (a wave of 0.10 sd: a formula farther than 0.2 reported in 36%, coverage 64%) is exactly this local-alternative failure, and it is presented as a surprise rather than as the predicted behaviour.

*Acknowledged?* Not for the pretest; only for the selection among forms.

*Change required.* Restate Corollary 1 as unconditional and add the conditional bound (or prove asymptotic independence under stated conditions); add a paragraph and a local-alternative result or simulation for the pretest (sequence f0 = f_s(·;θ0) + n^(-1/2)·δ(x)) showing the risk and coverage of the reported object. *Rewriting plus a short proof; a local-alternative simulation would be new computation.*

### M3. The assumptions of the theory exclude a good part of what the procedure does, and two hypotheses that carry the result are neither verified nor verifiable as stated
*Where:* Section 2.4, (B2), (B3), (B5), Proposition 1; Appendix A.3–A.4; Section 2.3 "A check of the condition".

I checked the proofs step by step. Lemma 1 is correct. The expansion (10), Step 1 (11), the first-order condition and expansion of Step 2, the LF and J scores of Step 3 and the range/Cauchy–Schwarz argument of A.5 are correct at the level of rigor of a fixed-dimension two-step argument (Step 4 is a sketch; it should be written out). The problems are in what is assumed:

1. **(B3) "twice continuously differentiable in θ"** excludes every form with max/min: two of the five library aggregators, the kink template, the search operator "maximum", the listed laws a4–a6 (d = 2, 3) and a5 (d = 1) of the first study, the maximum/minimum strata of the second, the reported Mexican formula (8) and the kinked formulas selected on half samples in Section 7. For these the theorem does not apply and the paper itself reports intervals of length zero. The text nowhere says that the theory excludes them.
2. **(B2) "b is differentiable with bounded and Lipschitz derivatives"** excludes a cubic spline in v on an unbounded support unless it is continued linearly; the simulations draw normal and heavy-tailed v. State the linear continuation or change the assumption.
3. **(B5)** is high-level, and the sentence "which holds when the larger form is regular at f0 in the sense of (B6)" covers only the easy case. In a list of "all formulas of bounded size" the typical over-parameterized true form has unidentified constants (a·x^b + c·x^d at c = 0), where RSS_{s0} − RSS_s is the supremum of a chi-squared process; Op(1) is plausible but needs a proof or a reference (Andrews 2001-type arguments), and it is the case that matters for a symbolic class.
4. **"let the candidate set contain a minimal true form with probability tending to one"** is unverified for the library and the searches and is in tension with the rest of the theory: the library is ranked, and the searches run, on ĥ; the theorem holds B fixed; with B fixed ĥ converges to a projection of f0 on span(B), not to f0, and nothing places a true form among the forty best fits to that projection. Only the templates are candidates by construction. The same holds for the split ("if the first half proposes a minimal true form").
5. **The check of the condition and the report rule have no theorem.** "Under (2) its part in t ... satisfies the moments ... up to its error of approximation": with B fixed that error does not vanish, so the chi-squared reference of the check is justified only when f0 ∈ span(B). The rule (check at 5%, the GMM selection's own J at 25%, after a GMM selection whose distribution is not derived) is purely empirical; its "level" of 4–11% is measured on 108 samples per design.
6. Fixed K, fixed knots and i.i.d. data, against a K that "grows slowly with n", knots at sample quantiles, and clustered variances in both applications.

*Acknowledged?* Items 4 (partly: "The theory needs a true form among the candidates"), and 6 and the fixed B / correct g (yes, "three further gaps"). Items 1, 2, 3 and 5 are not.

*Change required.* A table "assumption — what the procedure does — covered or not"; restrict the theorem's scope explicitly to smooth forms (or add a result for directionally differentiable forms away from the kink); prove or cite (B5) for the non-identified case or restrict the list; state the candidate-set hypothesis as an assumption on the *proposal mechanism* and say plainly that no result delivers it; either give the check a null distribution under a growing basis or label it a heuristic. *Rewriting, with some additional proof.*

### M4. The Monte Carlo design does not document finite-sample behaviour with the precision the journal asks for
*Where:* Sections 5.2 and 6.4 ("three samples in each of the six cells", "two samples per law and design"); Tables 4, 7, 8, S18.

*Problem.* Each data-generating process is replicated two or three times. Size, power and coverage are therefore pooled over heterogeneous laws and rest on 36–108 samples per design (e.g. the "level" of the check: 5, 4 and 12 rejections of 108; LF and J at the true form: 0%–7% per cell on 54 samples; coverage per cell on 53–108 intervals). Intervals are counted "one per regressor", so a sample with three regressors enters three times with dependent outcomes, and the bracketed counts overstate the information. The law-level bootstrap (Table S4) is the right idea and shows that 7 of 24 parts do not clear their thresholds — which says that the design is underpowered for its own claims. There is no conventional size/power study of the two tests, although at a *given* form these need no search and cost seconds: rejection frequencies of LF and J at the true form and at fixed local and global alternatives, by n, first-stage strength and d, with ≥ 1,000 replications per DGP, and the same for the check. The outcome measure (RMS error / sd(f0), with noise variance fixed and signal-to-noise from 0.37 to 6.33 across laws) mixes laws of very different difficulty; the 0.2 threshold is arbitrary.

The framing by "expectations met" (abstract: "all ten expectations were met", "seven of fourteen") is not a statistical result. The thresholds were set "with the development results in view"; a count of thresholds cleared tells a reader of a methods journal nothing about the estimator. Pre-specification is a merit; the score is not a finding.

*Acknowledged?* The law uncertainty is; the lack of replications per DGP and the absence of a size/power study are not.

*Change required.* (i) A size/power/coverage study at fixed forms with ≥ 1,000 replications per DGP for LF, J, the check, the delta-method interval and the CF-spline interval; (ii) for the full procedure, more replications on a subset of laws (say 6 laws × 200 replications; at 4.4 minutes per sample this is feasible on a cluster) so that per-DGP coverage and report rates have standard errors; (iii) count one interval per sample or cluster the count; (iv) move the expectation scores to a table and lead the abstract with the quantities. *Needs new computation.*

### M5. A formula that "passes both tests" has been tested much less than the wording says
*Where:* Section 2.3; Section 7 ("passes both tests", "a tested form of two constants"); Table 10 note ("The lack-of-fit test of a form that the first step nests has no degrees of freedom, and its p-value is then given as 1"); Table 5, E4 and E10.

*Problem.* The alternative of the LF test is the basis that cross-validation chose for *prediction*. When CV chooses a small basis the test has little or no power: in both British samples the first step is a single column in log x, so LF has zero degrees of freedom for Working–Leser and one for the hyperbola. In Table 10 the "check" p-value equals the Working–Leser J p-value in both British samples (0.530 = 0.530; 0.870 = 0.870): the check, the J test and, for 1980–82, the whole verdict are one statistic. "Passes both tests; the check does not reject" is thus one test with K − 1 degrees of freedom, and expectations A1, A2, A5 are close to automatic. In the simulations the consequence is measured: 42% of reported formulas within 0.2 with a weak first stage, 68% with more noise, a formula farther than 0.2 for 36% of near-class samples at δ = 0.10, formulas for 19% of laws outside the class (33% in the noisy design). A p-value "given as 1" for a test that was not performed is not acceptable reporting.

*Acknowledged?* Largely ("The two tests do not ensure that a reported formula is close to the law"; "has nothing to detect"). Enough as a statement of fact; not enough as a method — the fix is available.

*Change required.* Decouple the alternative of the LF test from the CV-chosen basis: test against a basis richer than the first step, or use an adaptive test over a sequence of bases (Horowitz and Spokoiny 2001; Guerre and Lavergne 2005; Hart 1997), and report its size and power (see M4). Report "not testable" rather than p = 1. Report the number of degrees of freedom of every test in Table 10. *Needs new computation.*

### M6. The method is not stated precisely enough to be reimplemented, and there is not one method but three
*Where:* Section 2.2 ("the rule has no constant to tune beyond the level of the tests"); Sections 2.3, 2.4, 6.4, 7.

*Problem.*
- The procedure of Section 2.2 (evaluated in Section 6.1–6.3), the "procedure with the check" and GMM fallback (Section 6.4 and Section 7), and the split version are three estimators. The conclusion's "When to use it" does not say which one the authors propose. The "GMM selection" that the second one reports is never defined in the paper (only as "the first procedure" of Section 4).
- a(Z) is never specified: what functions of the instrument, how many (K), and by what rule K "grows slowly with n". K determines the degrees of freedom of J and of the check.
- The control spline has "four columns in v̂j" in Section 2.2 and "five columns for each first-stage residual" in supplement S1; the CV grid is {1,4,6,8}×{0,1,2} in S1 and {1,4,6,8,10,12} in Table S10.
- Not stated in the paper: the rank rule for the generalized inverses in (5) (tolerance), the NLS optimizer, starting values and bounds (the theory assumes a global minimum on a compact set), how a "distinct form" is defined, the settings of the searches (iterations, populations, complexity penalties).
- "No constant to tune" is not true: 40 library forms, 15 nodes, three searches, the operator set, 4 (or 5) control columns, five forms and 199 draws in the bootstrap, 5% and 25% levels, "two steps less smoothing". Table S11-type sensitivity exists for three of them; the claim should go.
- The output is not a function of the data: "run on several threads, not reproducible from a seed". The selected form agrees across three runs in 10 of 54 samples. A procedure in a methods journal must be reproducible; the search library has a deterministic serial mode.

*Acknowledged?* The non-reproducibility is; the rest is not.

*Change required.* One algorithm box with every constant, one named recommended procedure, the others as variants; define a(Z), K, the GMM selection; reconcile four/five columns; rerun (at least the applications and a subset of the simulations) in deterministic mode. *Rewriting; determinism needs new computation.*

### M7. The title and framing claim the selection of a functional form; the paper's own evidence is that the form is not identified by the procedure and that not selecting is more accurate
*Where:* title; abstract ("We propose a procedure that chooses it"); Section 6.1 ("The true form is selected in 32% ... and 31%"); S1 ("the three runs select the same form in 10 of the 54 samples"); Section 7 (4, 2, 0 of 10 halves); Section 6.1 and Table S9 (BIC average closer in 338, farther in 189; in the second study 124 against 60).

*Problem.* The paper concludes "It is not a method for finding the law" and "its written form is one of several that say nearly the same". Then what is proposed is a parsimonious parametric approximation used as a variance-reduction device for elasticities, with a pretest fallback. For that purpose the BIC-weighted average of the candidates dominates the selected formula in both studies (median errors 0.065 / 0.055 against 0.072 / 0.065; elasticities 0.038 / 0.049 against 0.040 / 0.062; and 0.095 / 0.110 against 0.209 / 0.253 when the condition fails). The only argument for selection is that it yields "a formula that can be read" — and the readable form is precisely what is not reproducible across runs, halves or search seeds, and is often not interpretable ((0.296 x^0.357)^x for an Engel curve; equation (8)). "Economic functional forms" in the title fits the library, not the output.

*Acknowledged?* Each fact is; the consequence for the framing and for the choice of estimator is listed as an "open problem".

*Change required.* Retitle and reframe around elasticities from parsimonious approximations; make the averaged estimator (with the same two tests applied to it, or with the fallback) a full competitor in every table including coverage, and either adopt it or show what is lost; report the *set* of forms not distinguishable from the selected one (BIC band or model confidence set) in place of a single formula. *Rewriting plus new computation (intervals and coverage of the average).*

### M8. The Engel-curve application compares with the wrong benchmark, lies outside the designs where the simulations support the method, and its identification condition fails as stated
*Where:* Section 7; Table 10; abstract ("an interval for the expenditure elasticity about half as long as the spline's").

*Problem.*
1. *Benchmark.* The interval of the formula is compared with "the spline with less smoothing" — a six-column spline — in samples where cross-validation chose one column, i.e. where the first step *is* Working–Leser. The paper's stated user "would otherwise choose a textbook form". The relevant comparison — the interval of the Working–Leser (and quadratic) form estimated by 2SLS/CF, the standard practice in this literature — is not reported. In UK 1980–82 the selected formula is Working–Leser itself, so there the "gain" is the difference between a two-parameter model and a six-column spline and nothing else. The headline "0.53 to 0.57 times as long" is an artefact of the benchmark.
2. *Regime.* With one instrument, F = 363, 326 and 109 at n = 1,655, 1,519 and 2,311 imply first-stage R² of roughly 0.18, 0.18 and 0.05. The paper's own guidance ("the accuracy and the coverage reported here were found with a first-stage R² of one half") places all three samples outside the supported regime, between the "weaker" design (R² = 0.14: coverage 84% / 70%) and the "weak" one (R² = 0.04: 66% / 64%, 42% of formulas within 0.2). No simulation is calibrated to the application (d = 1, n ≈ 2,000, these first stages, share-type outcomes, discrete instruments).
3. *Identification.* Lemma 1 needs the support of (t, v) to be the closure of an open set. In the Italian sample the instrument takes 83 values; in UK 1980–82 income takes 43 values and expenditure 33. The support of (t, v) is then a finite union of lines, the lemma does not apply, and (B4) rests on functional form. The paper raises this for household size in Section 8 but not here, where the application was "specified in advance".
4. *Substance.* An expenditure elasticity of food of 0.14 with an interval containing zero is reported without comparison with the estimates of the paper whose data are used; the theory is i.i.d. while the Italian inference is clustered on 83 groups; no covariates.
5. *Section 8.* The CF condition is rejected for six of eight shares, the one reported formula appears in one search run of three, shares with 39–59% zeros are modelled with an additive error, and the section "tests nothing". It weakens the paper and takes four pages.

*Acknowledged?* Items 2 (partly, in "Limits"), 5 (fully). Items 1, 3, 4 are not.

*Change required.* Add the Working–Leser and quadratic 2SLS/CF intervals to Table 10 and rewrite the abstract's claim accordingly; add a simulation calibrated to the three samples; state the failure of the support condition; compare with published elasticities; move Section 8 to the supplement. *Rewriting plus modest new computation.*

### M9. Baselines I would insist on
*Where:* Section 5.3; Section 6.1 "Baselines that use the control function"; Table S9.

The fair competitors are estimators that use the CF condition. The paper has the CV spline, translog, Cobb–Douglas, "templates only" and the BIC average, all computed "after the results had been read" and reported in the supplement. Missing:
1. A **BIC-selected flexible parametric family with the same control function** that needs no search: polynomials in logs of order 1–3, and fractional polynomials (Royston and Altman 1994), which are exactly "a small library of univariate shapes combined additively, selected by fit" and take milliseconds.
2. **Sparse regression over a dictionary** of the library's shapes and their products with the control function (lasso / post-lasso or SINDy-type thresholding), the obvious cheap alternative to a genetic search.
3. A **CF spline tuned for the derivative** (the paper shows that CV tuning under-covers and that "less smoothing" repairs coverage; the accuracy comparison for elasticities uses only the CV tuning) and a shape-restricted or additive spline for d = 3.
4. For the tests: a specification test of the selected formula that does not use the CF condition against a nonparametric alternative (Horowitz 2006; Breunig 2015 are cited but not used) — this would separate "form wrong" from "condition fails" directly.
5. "Templates only, with the two tests" has a median error of 0.120 against 0.124 for the spline (Table S9): the whole gain comes from the library and the searches. That decomposition (library only / searches only) belongs in the main text for both studies.

*Acknowledged?* No. *Needs new computation* (all cheap except possibly 2 in d = 3).

### M10. The domain in which the method works is narrow, and the paper's summary statements are wider than it
*Where:* abstract, first half; Conclusion "What the first evaluation shows"; Section 6.4 "What the two evaluations support".

*Problem.* Put together: for **listed** laws the gain over the CF spline in function error is established only at first-stage R² = 0.5 and the base noise (ratio interval 0.72–1.11 otherwise; with d = 1 the procedure is worse than the spline, 0.101 against 0.094); for laws **on no list** it holds for d ≤ 2 and is "mostly lost at three"; coverage is adequate only for listed laws in the base design. A first stage with F ≈ 40 (d = 1) is not weak by any applied standard, yet there the gain disappears and "more than half of the formulas that pass the two tests are farther than 0.2". The motivating promise — "at the parametric rate whatever the number of regressors" — is the case (d = 3, unknown form) in which the procedure falls back on the spline in 57 of 90 samples. The abstract reports this fairly in its second half, but the first sentence of the theory claim and the "When to use it" paragraph ("has one continuous instrument per endogenous regressor, would otherwise choose a textbook form") do not state the operating conditions (R², signal-to-noise, d) under which the paper's evidence supports use.

*Acknowledged?* Yes, in pieces. *Change required:* a single explicit statement of the operating region with a diagnostic the user can compute (first-stage R²/F and residual signal-to-noise), and a simulation grid over R² × noise × n fine enough to draw its boundary (currently three points). *Rewriting plus new computation.*

### Numbers checked
I recomputed from the tables every figure of the abstract, introduction and conclusion that the tables allow: 971/972; 257/270 = 95% and 201/270 = 74%; 399/458 and 420/482 = 87%; 0.040 / 0.062 against 0.088 / 0.176 and 0.181 / 0.420; 509 and 349 intervals, 469/516 = 91%; 24/270; 3/161; the 24 parts of Table 1; 52/64, 52/76, 29/69; 20/72 = 28%; 20/108 = 19%; 156/190 and 132/173; 99/107, 78/108, 56/108, 23/72; 70 / 13 and 83; 200/235 and 146/235 = 62%; 792 = 648 + 72 + 72; 36 units; 7 of 11 shares; 6 of 30 halves; interval-length ratios 0.57, 0.53, 0.57. **All agree.** Discrepancies found are minor and listed under m1–m4.

---

## 3. MINOR concerns

- **m1.** Control spline: "four columns" (Section 2.2) against "five columns for each first-stage residual" (supplement S1). One of them is wrong.
- **m2.** Conclusion: "two to ten times more accurate" than CF baselines; Table S9 gives ratios from 1.7 (templates with tests, listed) to 11.6 (Cobb–Douglas, no list). Section 6.1 "a median error a sixth of its" for the translog is not derivable from Table S9 (0.072/0.261 = 0.28; 0.065/0.493 = 0.13); say which pooling gives a sixth.
- **m3.** Table 10: UK 1995 spline interval [0.44, 0.74] has length 0.30, printed 0.31 (rounding; print one more digit). Table 2 "true form" for n = 2,000 is 27 while the text says 28 of 54 *selections* — say in the text that one selected true form was rejected.
- **m4.** Section 6.4 says "seven designs ... two samples per law and design ... 792 samples"; the count requires that near-class laws run in two designs only and interacting shocks only for d ≥ 2. Say so in the text, not only in the table.
- **m5.** Table 6: for listed laws under the mild heteroskedastic design the rule with the check is *worse* than the procedure (0.159 against 0.138), and for listed laws pooled over failing designs the gain is 0.179 against 0.187. The text's "the rule ... improves on the procedure where the condition fails" should be qualified by group; the E7 result is driven by laws on no list and the strong design.
- **m6.** "Outside the class a formula is reported in 9%"/"19%" is described as rare; 21 of those 24 and 15 of 20 are "within 0.2 of the law" while their intervals cover in 50% and 30%. The 0.2 criterion evidently does not measure what matters for elasticities; use an elasticity-error criterion throughout.
- **m7.** The LF variance in (5) is an uncentred second moment, so LF ≤ n and power is lower than with a centred variance under the alternative; say so or centre it.
- **m8.** (B7) assumes away rank determination. State the numerical rule and what happens when a form is nearly nested in B (the statistic is discontinuous in the rank).
- **m9.** "Minimal" is defined relative to "true candidate[s]" (a random set) but used relative to the list; define it on the list. If two non-equivalent minimal forms exist, Theorem 1 fails; (B6) assumes this away — say that it is generic, not general.
- **m10.** Step 4 of A.4 (consistency of the variance estimators with estimated ĝ′, v̂, δ̂) is three sentences; write it out. Step 2 uses a uniform law for second derivatives under (B3) — fine — but compactness and a global minimizer are assumed while the implementation runs local NLS from proposed constants.
- **m11.** The elasticity error is "in absolute units" pooled over regressors and laws whose elasticities differ by orders of magnitude; the relative version (5.7% / 10.8%) is more informative and should be primary.
- **m12.** Section 4 (history of earlier procedures) and the recurring "computed after the results had been read" are a laboratory record, not exposition; one paragraph and a supplement section suffice. Review-copy residue: script names (experiments/phase39.py etc.) and "an earlier procedure of this project" in the main text.
- **m13.** "Weaker but not weak in the sense of Stock and Yogo": their critical values concern linear IV bias/size and are not the relevant standard for a nonparametric CF estimator; see Han (2020).
- **m14.** Zero shares (fares 58%, Mexican shares 39–59%) with an additive-error model; the reported "formula ... proportional to expenditure, so its elasticity is 2 by its form" for fares is an artefact. Drop such units or model the zeros.
- **m15.** The acknowledgement states that an AI system "derived and checked the proofs" and that they "are not machine-checked". The editor will need an author statement that the proofs have been verified by the author; check the journal's policy.
- **m16.** Length: 46 pages with ten large tables. The journal's readers need about half of that.

---

## 4. Missing literature

- **Pretest estimators and uniform validity:** Guggenberger (2010, *Econometric Theory*; and *J. Econometrics*) on Hausman pretests; Andrews and Guggenberger on uniform size; Kabaila and Leeb on post-model-selection intervals.
- **Adaptive / data-driven specification tests:** Horowitz and Spokoiny (2001); Guerre and Lavergne (2005); Hart (1997); Stute (1997); Escanciano (2006).
- **Parameters not identified under the null / over-parameterized nonlinear models** (for (B5)): Andrews (2001), Andrews and Ploberger (1994), Davies (1977, 1987).
- **Selection among non-nested, possibly misspecified models:** Rivers and Vuong (2002); Shi (2015); Liao and Shi (2020); Davidson and MacKinnon (1981).
- **Curated libraries of shapes selected by fit:** fractional polynomials (Royston and Altman 1994; Royston and Sauerbrei 2008); Box–Cox and flexible-form traditions (Diewert; Gallant's Fourier form); MARS (Friedman 1991).
- **Inference after selection:** Charkhi and Claeskens (2018) on post-AIC inference; Rinaldo, Wasserman and G'Sell (2019) on sample splitting; Tibshirani et al. on selective inference; Belloni, Chernozhukov and Hansen (2014).
- **Averaging with endogeneity:** Kuersteiner and Okui (2010); DiTraglia (2016); Buckland, Burnham and Augustin (1997) for information-criterion weights.
- **Control functions beyond additivity and weak first stages:** Kim and Petrin (control function with interactions of residuals and instruments — this is the paper's "extended control function" row of Table S9, uncited); Han (2020) on triangular models under weak identification; Escanciano, Jacho-Chávez and Lewbel (2016) on generated regressors.
- **Engel curves:** Lewbel (1991) on rank; Blundell, Browning and Crawford (2003); the elasticities in Battistin and De Nadai (2015) and Blundell, Chen and Kristensen (2007) should be quoted beside the paper's.
- **Symbolic regression in economics:** the genetic-programming literature on economic relations after Koza (e.g. Duffy and Engle-Warnick 2002) and recent "machine economist"-type work; the authors should search for symbolic regression with instruments or causal structure and position against whatever exists — I am not certain that nothing does.

---

## 5. Recommendation

**Major revision.** A less patient referee at this journal would reject: the journal asks for a precisely stated method, correct theory and carefully documented finite-sample behaviour, and at present (i) the method exists in three versions with unstated components (M6), (ii) the theory is correct in its steps but covers a stylized object and misses the pretest (M2, M3), and (iii) the simulations show that the reported inference does not have its nominal level outside one design (M1) and are not designed to estimate size, power and coverage per DGP (M4). What argues for revision rather than rejection: the first-stage correction of the LF and J statistics is a real and validated contribution (19% → 3% rejection of true forms), the comparison set of moment-only estimators is broad, and the reporting of negative results is unusually candid, so the revisions are well defined.

**The three changes that would most improve it**
1. **Valid inference or none claimed** (M1, M2): an interval with a stated guarantee (model-confidence-set union, or split-sample with Theorem 1), with coverage shown per DGP over a grid of first-stage strength and noise; the pretest treated explicitly.
2. **A conventional Monte Carlo for the tests and intervals** (M4, M5): ≥ 1,000 replications per DGP at fixed forms for LF, J and the check; an LF test whose alternative is not the CV-chosen basis; power against local alternatives.
3. **One precisely stated, deterministic procedure, reframed as what it is** (M6, M7): a parsimonious-approximation estimator of elasticities under a CF condition, compared head-to-head with the BIC average and with a BIC-selected flexible parametric CF regression; halve the length; move Sections 4 and 8 to the supplement.

**Is it a finished, standalone piece of work?** No. It is a complete and honest *record* of a research programme — two pre-specified studies and an application, with their failures — but not a finished methods paper. Missing: a single recommended procedure; inference that holds its level; a size/power study; a theory whose scope matches the forms actually used; an application benchmarked against standard practice. The paper's own "open problems" (a test of closeness, a theory of the intervals, keeping the accuracy of the average) are the things a methods journal would expect to be solved, or at least one of them, before publication.

---

## 6. Fit

**Best suited as it stands: Computational Economics.** The paper's substance is a computational pipeline (library enumeration, symbolic search, NLS refits, bootstrap with reselection), a large pre-specified simulation benchmark against eight or more estimators, full replication material and a candid account of where it fails. That journal weighs algorithmic novelty and computational evidence more than asymptotic guarantees and tolerates theory that is supportive rather than complete. The paper would still need M6 (one deterministic, fully specified algorithm), M7 (framing), M9 (cheap baselines) and a shorter text there.

Expected verdicts from a typical referee:

| Journal | Expected verdict | Why |
|---|---|---|
| **Computational Economics** | Major revision, with a realistic path to acceptance | Novel use of symbolic regression under endogeneity, extensive benchmark and replication. Will ask for a single deterministic algorithm, computational cost and scaling beyond d = 3, sparse-regression and averaging baselines, and a shorter paper. The invalid intervals will be criticised but need not be fatal if claimed modestly. |
| **Journal of Econometric Methods** | Major revision at best; reject is a live possibility | Theory covers a stylized object (fixed list, smooth forms, correct control spline) and omits the pretest; the reported interval has no theorem and covers in 64–85%; two or three replications per DGP; method stated in three versions. The first-stage-corrected LF and J tests alone could make a short JEM paper if given a proper size/power study. |
| **Empirical Economics** | Reject or major revision with low odds | The journal wants an empirical finding. The paper's own conclusion on the pre-specified application is that it "does not show a discovery" and that Working–Leser passes the same tests; the Mexican application rejects its own maintained condition for six of eight shares; no covariates, no comparison with published elasticities. The 30 pages of simulation and theory are the wrong balance for that journal. |
