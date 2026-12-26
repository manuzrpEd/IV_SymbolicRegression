# Referee report

**Submission:** "Tested Closed Forms for Structural Functions under Endogeneity: A Control-Function Procedure with Symbolic Search" (paper, 34 pp., and supplement, 85 pp.)
**Journal:** Journal of Econometric Methods

I read the paper in full and the supplement where the paper points to it: S1 (Tables S1–S6), S2.1, S3 (Tables S8–S9), S4, S14–S17 with the proofs, and Table S63. I checked the paper's Tables 1, 2 and 5 against the PDF. I did not run code and could not see the repository, whose URL is withheld.

## 1. Summary of the claims

1. Under an additive control-function (CF) condition, the procedure fits closed forms from a library, templates and symbolic-regression searches by NLS with a spline in the first-stage residuals. It tests the five best by BIC (a lack-of-fit test and a J test, both corrected for the estimated first stage) and reports the BIC-weighted average of those that pass, or else the CF spline. The interval is a bootstrap that repeats the tests.
2. Theory covers a fixed finite list containing a true form: BIC consistency, asymptotic normality, and chi-squared limits for the two tests. It does not cover the search, the pretest, the average or the bootstrap.
3. In a pre-specified Monte Carlo calibrated to three Engel-curve samples (one regressor), the interval covers 95% for in-class truths at about half the richer spline's length. Accuracy is no better than a BIC polynomial in logs, and coverage is 58% and 84% for two off-class truths.
4. In two earlier simulation studies (1–3 regressors, 126 laws), elasticity errors are "a half to a third" of the CF spline's with a strong first stage. These samples were also used to choose the variant.
5. On three food Engel curves the procedure agrees with Working–Leser (WL) in two samples. The forms are unstable and the median elasticity is stable.

## 2. Major concerns

### M1. The abstract and conclusion overstate the multi-regressor gain relative to Section 6 (must fix)

- **Where:** Abstract, "Accuracy gains appear in simulations with two and three regressors … elasticity errors are a half to a third of the spline's, also for laws on no list". Conclusion, "Fourth, with two and three regressors … for laws on the lists and for laws of the search class on none".
- **Problem:** Section 6 says that for laws on no list the gain "is mostly lost at three", with an average reported in only 38 of 90 samples and a median error of 0.190 against 0.247 (ratio 0.77). The "half to a third" figures (0.040/0.088 and 0.052/0.176) pool d = 1, 2, 3. The by-d ratios for listed laws are 0.59, 0.44 and 0.26. For no-list laws they are 0.51, 0.26 and 0.77.
- **Fix:** State the by-d ratios in the abstract and conclusion, and drop "three regressors" for no-list laws.

### M2. The Section 6 evidence rests on 18 laws per group (six per d), with no uncertainty shown (must fix)

- **Where:** Table 5 and the text, "closer … in 234 samples and farther in 27".
- **Problem:** The 270 samples are 18 laws × 5 designs × 3 seeds, so they are heavily clustered. The supplement's own Figure S2 caption gives a standard error of the log ratio of procedure to spline of 0.18 to 0.51 per point. With that, "0.26 at three regressors" is compatible with a much smaller gain. Table 5 and the abstract report no standard errors.
- **Fix:** Put law-clustered intervals on every ratio in Section 6 and Table 5, and state the number of laws behind each number. Better, add many more laws per cell.

### M3. The region where the procedure is claimed to be useful has no confirmatory evidence and no application (must fix)

- **Where:** Section 6, "for the procedure they are not a test in the sense in which Section 4 is". Conclusion, "weaker in kind".
- **Problem:** The only pre-specified study of the procedure as proposed (Section 4) finds no accuracy gain. Its interval is matched by a BIC polynomial in logs: 95.2% coverage in class at 1.02 of the length, and 48%/84% off class against 58%/83% (Table S5). The claimed advantage for d ≥ 2 comes from samples on which the number of forms, the test basis and the bootstrap were tuned (Table S63, "after"). The laws were drawn by the authors from the library and from the search grammar. The only multi-regressor application is an "exploratory" one in the supplement. The acknowledgement is honest, but it does not supply the missing evidence. A practitioner is asked to adopt a heavy procedure on post hoc evidence.
- **Fix:** Add a fresh, pre-specified study of the final procedure with d = 2, 3, calibrated to a real multi-regressor dataset (a production function, or demand with price and expenditure). Include laws not generated from the authors' own library or grammar. Add a multi-regressor application in the main text.

### M4. The benchmarks in Section 6 are handicapped (must fix)

- **Where:** Section 2.2 step 1 and Section 6.
- **Problem (spline):** The first-step grid is capped at J ≤ 8 and product powers r ≤ 2, so the spline is not a full tensor sieve. Section 6 reports that its error "falls from 0.127 to 0.100" for listed laws and "hardly moves" for no-list laws as n goes from 500 to 2,000. That is the signature of a bias-limited benchmark. The regressors are log-normal over several orders of magnitude (S4.2: 1st and 99th percentiles 0.04 and 27, maxima up to 2×10⁶), which penalises a low-dimensional spline in logs.
- **Problem (rivals):** The "polynomial in logs" and the fractional polynomials are additive (S3). For d ≥ 2 that is a strawman, as the paper nearly says ("additive families miss the products").
- **Fix:** Add a CF sieve whose dimension grows with n, with full tensor or interaction terms. Add a polynomial in logs with interactions (translog and higher order, CF, degree by BIC), and a lasso or post-lasso over a tensor dictionary with CF. Add a Mallows or jackknife model-averaged CF sieve. Report intervals and coverage for these rivals in Section 6, which currently reports none.

### M5. The bootstrap interval is an ad hoc device, and its good coverage is a by-product of a known defect (must fix or re-scope)

- **Where:** Section 2.3, "The statistics of a resample are not recentred … no form passes in a median of one half … to three quarters of the resamples".
- **Problem:** The interval is largely the first-step spline's bootstrap distribution placed around an estimate that comes from the formulas. Its length is driven by the cross-validation tuning, which is held fixed in the resamples and which the paper shows to be unstable (one column in an earlier run, four and six in this one). On UK 1995 with a covariate it gives [0.06, 0.74] against WL's [0.53, 0.68]. In the only confirmatory study, repeating the tests was not needed (E8 failed: 93.8% at 0.97 of the length). The paper has no theorem, no recentring and no propagation of the tuning. The acknowledgement is complete but not sufficient for a methods journal, since the standard remedy (Hall–Horowitz recentring) is named and "not built".
- **Missing comparison:** Neither Table 2 nor Table S5 has the bootstrap interval of the first-step spline itself. That is the natural comparator, because the procedure's interval is that spline's in half of the draws. The "richer spline", deliberately two sizes above cross-validation, inflates the "half the length" headline.
- **Fix:** Implement the recentred bootstrap, or drop the claim to a new interval and recommend the simpler one. Add the first-step spline's interval to Tables 2, 3 and S5. Re-tune the first step inside the resamples, or show that it does not matter.

### M6. Monte Carlo and bootstrap noise is ignored, and several headline comparisons are within it (must fix)

- **Bootstrap noise:** B = 99. In Table 4 the WL estimator is unit-invariant, yet its Italian interval is [0.04, 0.34] in one row and [0.10, 0.37], [0.10, 0.36], [0.11, 0.38] in the others. Its UK 1995 lengths range from 0.17 to 0.20. Resampling noise in length is therefore about ±10%, the same size as the reported length ratios of 1.09 and 1.13.
- **Coverage noise:** Coverage cells have 120 replications, a standard error of about 2 points at 95%. No standard errors appear in Tables 1, 2, 5 or 6.
- **The pooled 95.0% hides heterogeneity:** By truth it is 96.1%, 91.9% and 96.9%. For the quadratic truth (n = 360, standard error about 1.15 points) 91.9% is significantly below nominal. Cells range from 91% to 99%.
- **The abstract's "ours in 91%":** This is presented as a success. It is undercoverage of a 95% interval, at the quartiles, in one calibration. It is a different functional from the 95% at the median quoted in the same sentence.
- **Fix:** Use B ≥ 999 in the application. Use more replications with intervals. Add standard errors to every table. Report coverage by truth in the abstract and introduction, not the pooled figure alone.

### M7. Selective reading of Table 1 (must fix)

- **Where:** Section 4, "where that form is false it is the more accurate in the Italian calibration (0.69 and 0.90 of its error) and in the British sample of 1995 under the quadratic truth (0.84)".
- **Problem:** The same table shows that in UK 1980–82 under the quadratic truth, where WL is also false, the procedure is 31% worse than WL (0.105 against 0.080). It is 7% worse under the library truth (0.106 against 0.099). Off class, simple rivals beat it by 15–30% for the kinked truth (UK 1995: 0.322 against 0.271; UK 1980–82: 0.248 against 0.191). The text compares only with the first-step spline ("0.86 to 1.05 of it").
- **Fix:** Report all cells where WL is false, and the off-class comparison with the rivals.

### M8. "Symbolic search" is in the title, but the evidence is that it helps only on laws drawn from its own grammar and otherwise does nothing or harm

- **Where:** Section 2.4, Section 6 and S3.
- **Problem:** The searches change nothing in Section 4 (ratio 1.000). They make listed laws worse (0.068 to 0.072 in the first study; 0.119 to 0.138 in the second, per Table 5). Nine searches instead of three raise the error from 0.055 to 0.085. Earlier versions were also made "worse on listed laws" by them (S14). The mechanism is admitted: "A larger pool gives the BIC more formulas that fit the noise". The BIC counts constants only, and the search over structures is unpenalised.
- **Application symptom:** In UK 1980–82, where expenditure takes 33 values, all five averaged forms are "kinked formulas from the searches". They crowd out WL, which passes both tests. This looks like overfitting to the discrete support. The five may be near-duplicates, since the distinctness rule is 10⁻⁶ in RSS.
- **Reproducibility:** The searches are run multi-threaded and so are "not reproducible from a seed". That is a choice. PySR, I believe, has a deterministic serial mode.
- **Fix:** Make search-free the default, or penalise structure complexity and search effort (or use the split-sample version as the default). Show a search-effort curve. Run the searches deterministically. Report functional distances between the averaged forms. Retitle if the searches stay optional.

### M9. The "pre-specified expectations" carry less weight than the text gives them

- **Where:** Abstract and Section 4, "specified publicly in advance … Nine of the fourteen expectations were met".
- **Problems:**
  - Many thresholds are near-unfalsifiable: E6 "35 to 65%", E7 "at least 90%" for a 95% interval, E5a "at most 1.75 times".
  - "Four of the five misses are not against the procedure" is generous. E8 says the central design element of the interval is unsupported. E13 says the check is conservative and so has lower power.
  - The pre-commitment is a commit in the authors' own repository, which is not visible in the review copy and not a third-party registry.
  - The application samples "are not fresh". The calibrated truths and the application expectations were written after an earlier run on the same data.
- **Fix:** Report the outcomes plainly, without the scorecard as an argument. Give a verifiable timestamp. Call the Section 5 expectations informed predictions.

### M10. The application yields an economically implausible Italian result that the procedure does not flag

- **Where:** Section 5, elasticity "0.11 … [−0.04, 0.28]", "negative elasticity for 22% of the households".
- **Problem:** A food expenditure elasticity near zero or negative is implausible. The instrument is a regional mean wage with 83 values, which is correlated with regional prices and tastes, and there are no demographic controls. The CF check passes (p = 0.33) but is shown in Section 4 to be conservative (0.7–5.0%) and unable to detect the failure of the size present in these samples. So "the check does not reject" (introduction and Section 5) is no reassurance. The paper declines to compare with published estimates ("would not be like with like"). The cure is to make the specification comparable. In UK 1995 the richer spline (0.51, with a dip) is exactly the off-class shape at which the procedure covers 39%. This is acknowledged, but it means the reported British intervals have unknown reliability.
- **Fix:** Add demographic controls and household types as in the source studies. Compare with their estimates. Discuss instrument validity. Present the richer-spline interval beside the procedure's in the abstract-level summary. Make the shape diagnostic part of the procedure.

### M11. The theory is that of a fully parametric two-step model and should be described as such; the proofs have not been independently checked

- **Where:** Section 2.5 and S17. Replication section, "no third party has checked them".
- **Problem:** (B2) assumes that g is exactly the four-column spline. K and the basis are fixed. (B5) is assumed without proof in the non-identified case, which is generic in this library (x^b against (x+c)^b, and log x against log(x+c)). (B5′) assumes that the sources propose a true form. Theorem 1 is then Murphy–Topel/Newey two-step asymptotics plus BIC consistency. The introduction's "We derive the limiting distributions" should say so.
- **What I checked:** I read S17 and found no error in Lemma 1, (S2)–(S4) or the variance step. There are gaps. Step 2 assumes a global interior minimiser, while the code does one local start with at most 100 evaluations. Step 3's replacement of (θ̂, Π̂) by their limits is asserted "by the argument of Step 2".
- **Fix:** State the theorem as parametric. Prove (B5) or restrict the library to remove nested non-identified pairs. Use multi-start NLS and report convergence rates. Have the proofs checked.

### M12. Dozens of hard-coded constants, most with "not measured" sensitivity, several tuned on the evaluation samples

- **Where:** Table S63 and Section 2.2, "The user sets nothing".
- **Problem:** One start, the |θ| ≤ 10 cube, 100 evaluations, 40 library forms, five forms, the control-spline knots, K, the richer basis "two sizes above", 3 × 40 search iterations. The cube makes the result depend on units. This is acknowledged, and at the tails the elasticities across units are −0.04, 0.06, 0.20 and 0.66.
- **Fix:** Add a sensitivity table for the final procedure on the Section 4 design, at least for the number of forms, the test level, the richer-basis offset, the control-spline size, K and the optimiser budget.

### M13. Remaining abstract overclaims

- "at about half the length of the interval of a form-free spline" holds in the British calibrations only. The Italian figure is 0.64–0.86.
- "the selected forms change … and their elasticities do not" holds at the median only. Tail elasticities change across units, the covariate moves 0.68 to 0.57, and the half samples have "one exception".
- **Fix:** Qualify both.

## 3. Minor concerns

- **m1.** Table 5: for no-list laws the spline's function error and elasticity error are both 0.176. Please verify.
- **m2.** Section 4 gives the ratio to WL in Italy as 1.18. Table 1 gives 0.137/0.117 = 1.17. The introduction says "8 to 18% longer" than WL, while Section 4 says 8 to 15% where WL is true and 1.08–1.18 overall. Make these consistent.
- **m3.** Broken cross-references in the supplement: S16 cites "Section S2.3 of the paper"; S15 cites "Section S14 of the main paper"; S2.1 cites "(supplement, Section S5)" from inside the supplement.
- **m4.** The Italian sample has 83 clusters and up to about 12 degrees of freedom in cluster-robust quadratic forms. The BIC uses n = households. Discuss few-cluster behaviour.
- **m5.** Coverage is reported at one point (the median). Report coverage of the elasticity function over a grid, or an average elasticity.
- **m6.** BIC weights exp(−ΔBIC/2) under heteroskedastic or clustered NLS are a pseudo-posterior. Say so, and show that results are robust to equal weights.
- **m7.** Two 5% tests on five forms have no multiplicity adjustment. A true form is discarded 7–10% of the time. State the implied family-wise behaviour.
- **m8.** Section 7's kinked form is evaluated where the kink is inactive, so it supports no interval claim for kinked forms. Yet kinked forms are averaged in Section 5. This is acknowledged. Add a cell where the kink is active.
- **m9.** Zero shares are kept and UK 1980–82 expenditure is rounded to 33 values. A 10–12-column "richer spline" on 33 support points needs comment.
- **m10.** The paper reads as a project log ("earlier run", "single-formula version", "variant", the expectation ledger). In S2–S13 "the procedure" means a different estimator from the paper's. That is a trap for readers. Rename it throughout.
- **m11.** The supplement, at 85 pages and with a separate "record" of earlier procedures, is too large to referee. Cut it to what supports the final procedure.
- **m12.** The software versions and dates cited (PySR 2.6.0, Julia 1.11) are fine. Give the default B and the run time per sample for a user.
- **m13.** The AI-assistance disclosure is clear. Check the journal's policy on proofs "derived" by an assistant. Responsibility for them lies with the author.

## 4. Missing literature

- **Non-nested testing of functional forms:** Cox (1961); Davidson and MacKinnon (1981) J test; MacKinnon, White and Davidson (1983) PE test; Ramsey (1969) RESET; Shi (2015) and Schennach and Wilhelm (2017) on Vuong-type tests; Rivers and Vuong (2002).
- **Series and order-selection lack-of-fit tests:** Eubank and Spiegelman (1990); de Jong and Bierens (1994); Wooldridge (1992); Stute (1997); Aerts, Claeskens and Hart (1999).
- **Inference after averaging or selection:** Liu (2015), distribution theory of averaging estimators; Zhang and Liu (2019); Charkhi and Claeskens (2018); Andrews and Guggenberger (2009); Cheng, Liao and Shi (2019), averaging GMM; Hansen (2017), combining OLS and 2SLS; Hansen and Racine (2012) and Hansen (2014), sieve averaging. These are also the natural rivals for M4.
- **Bootstrap after selection:** Shao (1996); Wager, Hastie and Efron (2014); Andrews (2000) on bootstrap failure.
- **Sparse dictionary selection:** Belloni, Chen, Chernozhukov and Hansen (2012); post-lasso.
- **Engel curves and demand under endogeneity:** Deaton and Muellbauer (1980); Lewbel (1991); Bierens and Pott-Buter (1990); Blundell, Horowitz and Parey (2012, 2017); Lewbel and Pendakur (2009).
- **Few clusters:** Cameron, Gelbach and Miller (2008).
- **Symbolic regression:** Biggio et al. (2021) and Kamienny et al. (2022) for context; and any prior use of symbolic regression or genetic programming in econometrics beyond Verstyuk and Douglas.

## 5. Recommendation

**Major revision.** The outcome is uncertain. As it stands the paper does not show that the procedure is useful to applied researchers.

The paper is unusually candid, and most body-text claims match the tables. But the confirmatory study shows a tie with a BIC polynomial in logs. The claimed advantage for d ≥ 2 rests on post hoc tuning, 18 self-drawn laws per group and handicapped benchmarks. The interval is an unproved device whose behaviour depends on an admitted defect.

The three changes that would most improve it:

1. A fresh, pre-specified, calibrated multi-regressor Monte Carlo and a main-text application for the final procedure, with strong rivals (interaction polynomials, a growing tensor CF sieve, an averaged sieve, post-lasso), law-clustered uncertainty and rival intervals (M2–M4).
2. Repair or replace the interval: a recentred bootstrap, B ≥ 999, the first-step spline's interval as comparator, tuning propagated, Monte Carlo standard errors everywhere (M5–M6).
3. Align the abstract and conclusion with the tables (M1, M7, M13), and resolve the role of the searches: default off, or penalised or split-sample, and deterministic (M8).

**Is it a finished, standalone piece?** No. It is a careful record of a project whose final procedure was chosen late. What is missing is confirmatory evidence in the regime where the procedure is said to pay, a defensible interval, sensitivity of the hard-coded constants, a credible application (controls, comparison with published estimates), and a supplement cut to the final method.

## 6. Fit

The Journal of Econometric Methods is a reasonable target in principle: a practitioner method, simulation, an application and replication material, with no need for new limit theory. Without the M3 evidence the paper would not meet the journal's "useful to applied researchers" bar, and its length and log-like structure work against it.

If the authors prefer to keep the contribution as a computational procedure with extensive simulation and honest negative results, **Computational Economics** or **Computational Statistics & Data Analysis** (its computational econometrics section) would suit it better. They are more receptive to algorithmic pipelines evaluated mainly by simulation. It is not suited to a theory outlet, and not yet to the Journal of Applied Econometrics, because the application finds "nothing new".
