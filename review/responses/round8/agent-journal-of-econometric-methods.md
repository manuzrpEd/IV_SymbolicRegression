# Referee report

**Manuscript:** "Do Searched Closed Forms Help under Endogeneity? Tested Functional Forms with a Control Function in Two Pre-specified Studies"
**Journal:** Journal of Econometric Methods

Basis of this report: I read the whole paper and, in the supplement, Sections S1, S3 (expectations), S12, S13, S14, S15 (proofs) and Tables S1–S5, S8–S9, S52. I recomputed the ratios and pooled coverages quoted in the abstract, introduction and conclusion from Tables 2–8. Most reproduce; the ones that do not are listed in M2. I did not read the rest of the supplement (S4–S11) in full.

---

## 1. Summary of the claims

1. Under an additive control-function condition, a lack-of-fit test against a richer spline and a J test of the instrument moments, both with a variance corrected for the estimated first stage, hold their level at fixed forms (first-stage R² ≥ 0.18) and have power (Theorem 1; Section 4).
2. A procedure that ranks library, template and symbolic-regression candidates by BIC, tests the top five, averages those that pass (or falls back to the spline) and bootstraps with the tests repeated is "a safe middle and not a winner".
3. In a pre-specified Monte Carlo calibrated to a Mexican survey (two regressors) it ties a BIC polynomial in logs at n = 2,000 (0.85–1.16), beats it at 8,000, and covers in 92% (listed truths) and 85% (others) against 86% and 66% for the polynomial; a post-lasso covers best. With one regressor it has no advantage over a polynomial in logs.
4. Symbolic search adds nothing for listed truths, costs a little for the simplest, and helps for a compact formula on no list; the large gains are in low-noise designs whose laws were drawn from the search grammar.
5. The procedure fails silently when the control function is outside its spline or the truth is off-class; on the full survey it returns the spline with a warning for six of eight shares. Nine of eighteen pre-specified expectations were met.

---

## 2. MAJOR concerns

### M1. The headline results are for a procedure without symbolic regression, so the title question is answered on 40 replications per cell
**Where.** Table 2 caption: "over 250 replications of each truth, without the searches"; Table 4: "without the searches"; Section 5: "320 in which the three searches are run; elsewhere the candidates are the library and the templates". Against this, the abstract: "a procedure estimates forms from a library of economic forms and symbolic regression … Its interval covers in 92%".

**Why it is a problem.** Every accuracy ratio and every coverage rate in the abstract is for a library of 245 forms plus eight templates. The procedure of Section 2.2, with the searches, is evaluated on 40 replications per cell, for accuracy only. I could not find its interval coverage with the searches at household noise and two regressors anywhere in the paper. The bootstrap does not repeat the searches, so that coverage is likely lower. The answer to the title therefore rests on:
- Table S3: ratios of 1.27, 1.14, 0.91 and 0.72 with no standard errors, on 36 to 40 informative replications each;
- one favourable truth, a formula that the same search engine found on the same survey;
- Section 8, whose samples were also used to choose the variant and whose laws were drawn from the search grammar.

**Must fix.**
- Say in the abstract and in the captions that the central numbers are without the searches.
- Run the full procedure, with intervals, on the same replications as Tables 2–4, at least 200 per cell.
- Use several "searched" truths not produced by the engine under test on the outcome under test. The other seven budget shares are an obvious source; a different search engine is another.
- Give paired intervals for every with/without ratio.

### M2. Numbers and statements in the abstract, introduction and conclusion that the tables do not support
- **Abstract, "with 8,000 it beats the polynomial and ties the spline".** Table 4 and the text give ratios to the first-step spline of 1.00, 1.27, 1.03 and 0.95. Under the cubic the procedure has 0.078 against 0.061, a 27% loss, and it loses to the post-lasso (0.063) too. "Beats the polynomial" also includes 0.97 under the bumps (0.085 against 0.087, closer in 62%), which is a tie by the paper's own usage elsewhere.
- **Introduction and Section 5 summary, "never far from the better of a parametric fit and a spline".** Contradicted by 1.27 under the cubic at 8,000, by 0.046 against 0.039 (1.18) under the searched formula at 32,000, by 1.16 under the additive truth, and by 2.05–2.15 in the sine design. "Never" has to go.
- **Introduction, the polynomial's interval is "5 to 19% shorter"; Section 5, the procedure's is "5 to 19% longer".** These are not the same statement. From Table 3 the procedure is 5–19% longer, so the polynomial is about 5–16% shorter.
- **Section 5, "in a median of 64 to 74% of the resamples no form passes".** Table S1, E11, says "64–69%"; Section 2.3 says "two thirds". Reconcile.
- **Conclusion, "A post-lasso has the better interval throughout … covers in 92 to 97% under every truth".** True for the elasticity at 2,000 only. For the size effect under the bumps it covers in 57.5%, the same as the procedure, and at 8,000 under the bumps in 86.7%.
- **Section 5 summary, "the procedure's own interval falls to 80 to 90% under truths outside its lists".** It is 89.0% under the library form, which is a listed truth, and 78.3% under the bumps at 8,000.
- **Section 2.4 and conclusion, the searches help "by more than half for the laws of Section 8".** In the second study the function error goes from 0.200 to 0.136, a cut of 32%.
- **Introduction, "without the searches the procedure is little better than the spline there".** The elasticity error is 0.128 against 0.176, 27% better.
- **Abstract, "At fixed forms the tests hold their level".** This holds only for R² ≥ 0.18. At R² = 0.04 the J test and the check reach 10%, and inside the procedure at 8,000 the true translog is rejected in 10.0% and 6.7%. The abstract needs the qualifier.
- **Table 8, "Closer" plus "Farther" do not add to the sample counts** for estimators that "always return their fit". The polynomial has 55 + 196 = 251 of 270 and 25 + 53 = 78 of 108; the first-formula rule has 77 + 25 = 102 against 103 reported. Explain (ties, failures) or correct.
- **The figure 57.5% appears for three unrelated quantities:** the procedure's size-effect coverage under the bumps, the post-lasso's coverage of the same, and the pooled off-class spline-truth coverage in Section 6. It may be coincidence. Please verify against the records.

**Must fix.** All of the above. The paper is otherwise scrupulous, which makes these stand out.

### M3. The bootstrap interval is not a well-defined object, and its headline coverage depends on B = 99
**Where.** Section 2.3: "99 in the studies of this paper"; Section 5: "More resamples do not help: … 399 resamples covers in 83.3% and that with 99 in 86.7%, at 0.91 of the length"; Table 7 uses 999.

**Why it is a problem.**
- The interval is 9% shorter at B = 399 and covers less. The 92.4% and 85.3% of the abstract are therefore partly an artefact of a coarse percentile estimate. The interval used in the applications (B = 399 or 999) is not the one whose coverage was simulated.
- There is no theory (acknowledged). The tests are not recentred, so they over-reject in the resamples (acknowledged). In two thirds of resamples the draw is the first-step spline with its tuning held fixed. Coverage is thus borrowed from an under-tuned spline bootstrap mixed with a point estimate from the formulas.
- The paper itself finds that repeating the tests changes nothing (92.0% against 92.4%; 93.8% against 95.0%). The defining feature of the interval is not shown to do anything.

The acknowledgement in the Limitations is candid. It is not enough, because the abstract still sells the coverage comparison with the polynomial.

**Must fix.**
- Report coverage at a B for which length has converged (at least 399 everywhere, or show convergence).
- Report coverage at points other than the median household. The paper says tail elasticities are unstable, and the records hold the quartiles and interior means, but the paper shows none of them for the central study.
- Give a comparison at equal coverage, for example each rival's length when calibrated to 95%, so that "shorter" and "covers less" are not traded off by eye.

**Would be nice.** The recentred bootstrap (Hall and Horowitz, 1996) that the authors name and have not built.

### M4. The comparison that flatters the procedure is against a weak rival, and simple strong rivals are missing or hidden
**Where.** Section 5: "a polynomial in the two logs with all products, of total degree one to three by BIC"; "The likely reason is that BIC chooses a low degree".

**Why it is a problem.** The polynomial's low coverage (66%) is a property of BIC under-selection at 21% signal. It is not a property of polynomials. The post-lasso over the same dictionary already shows that a standard alternative beats the procedure on coverage. Specific gaps:
- "The choice by BIC among the textbook templates", "fractional polynomials and a stepwise selection" are listed as estimators in Section 5 and are absent from Tables 2–4. In Table S2 the textbook-by-BIC choice has errors of 0.105 and 0.102 against the procedure's 0.102 and 0.103. A trivial selection among eight templates appears to match the procedure. This belongs in the main tables, with its coverage.
- No ablation in the central study isolates the tests: the first-ranked form without tests, and the BIC average of five without tests, each with coverage. Table S4 shows that function error is 0.102–0.104 whether 3 or 10 forms are tested, at 1% or 10%. That suggests testing is irrelevant in this design. The paper reads the same table as robustness ("The constants of the procedure do not drive these results").
- The post-lasso is absent from the one-regressor study and from both applications (Tables 6 and 7), although the conclusion recommends it.
- Not run: a polynomial with degree chosen by AIC or cross-validation, or fixed at three; Mallows or jackknife averaging over polynomial degrees (Hansen, 2007; Hansen and Racine, 2012, both cited); a control-function sieve that grows faster (acknowledged in Section 8); data-driven sieve NPIV (Chen, Christensen and Kankanala, 2025, cited). The "sieve 2SLS" of Table 2 is not described well enough to judge.

**Must fix.** The first three bullets, and a polynomial with AIC or cross-validated degree.

**Would be nice.** Data-driven NPIV and Mallows averaging.

### M5. The central Monte Carlo is calibrated to a survey on which the authors' own check rejects the maintained condition, and the design removes that feature
**Where.** Table 6: check p = 0.000 for food at home. Section S1: "Rows are independent by construction and v is independent of the instruments"; "g the control function estimated … in the four columns of the procedure".

**Why it is a problem.** The headline design imposes exactly what the calibration data reject: an additive control function in the procedure's own four-column span, residuals independent of Z, and i.i.d. rows. The survey has 9,003 clusters, and its weighted and unweighted fits differ significantly for five shares (Section S12, not mentioned in the paper). The seven truths are all fits to one outcome of one survey, all within 0.03–0.06 standard deviations of a listed form. The paper acknowledges the control-spline point and the closeness of the truths. It does not acknowledge that the survey rejects the condition that the calibration imposes. "Calibrated to a household survey" therefore overstates the realism.

**Must fix.**
- Add cells that keep the dependence of (v, e) on the instruments, as the one-regressor study does in its heteroskedastic variants, and that keep the clustering.
- Add at least one other outcome.
- State in the abstract or introduction that the base design imposes the condition and the procedure's own control spline.

### M6. The "control function outside the spline" failure is misdiagnosed
**Where.** Section 5: "the procedure fails: its median error is 2.15 and 2.05 times that of the polynomial … against 0.110 and 0.108 for the polynomial with the four control columns"; Table S2.

**Why it is a problem.**
- The polynomial uses the same four control columns and is unharmed (0.110 against 0.100 in the base design). The failure is therefore not that "the control function lies outside its spline", as the abstract says. It is specific to the flexible first step and the lack-of-fit test: presumably the cross-validated basis in t absorbs the unmodelled sin(v) through t = m + v, and the test then rejects the forms.
- In the same cells OLS has an error of 0.148 against the procedure's 0.236. At survey scale it is 0.079 against 0.102. A sine of v is nearly uncorrelated with x, so these cells have little endogeneity. They are a weak test of "control function misspecified".
- The fix listed under open problems ("a check that sees a control function outside the control spline") is a direct extension of the paper's own test: a lack-of-fit test against a richer basis in v̂, or cross-validation of the control dimension.

**Must fix.**
- Diagnose the mechanism and correct the attribution.
- Add a misspecified control function that actually confounds, for example one that is non-additive in (v, Z) or a smooth nonlinearity outside the span.
- Implement the richer-control lack-of-fit test, or explain why it fails.

### M7. Theorem 1 is a textbook two-step result under assumptions the procedure violates at every step, and its proofs are unverified
**Where.** Section 2.5; S13–S15; Replication: "They were derived with the assistant … no third party has checked them."

**Why it is a problem.**
- **Novelty.** With a fixed K, a fixed and exact control spline, a fixed B and a fixed list containing the truth, this is Newey (1984) and Murphy–Topel applied to a series score. "Contribution 1" should be described as an implementation, not as new tests.
- **Scope.** The theorem is "for the selected formula", the minimal true form. The procedure tests five forms. Forms two to five are, under the theorem's own assumptions, either wrong or true with redundant constants, and for the latter (B6) fails and the null distribution of LF and J is unknown. No result covers the tests that decide the composition of the average. This is not among the listed gaps.
- **Assumed, not proved.** (B5), (B5′) and (B7). Kinked forms are excluded although the library has max/min aggregators and the searches return kinked formulas. The paper acknowledges all of this, and the acknowledgement is adequate provided the abstract and introduction do not present the tests as theoretically "valid tools" for the procedure as run.
- **The condition itself.** (2) is stated for v defined as the residual of a linear projection on a(Z), with K fixed. That is the Newey–Powell–Vella condition only if E[t | Z] = a(Z)′π exactly. Otherwise v contains a function of Z and (2) is not the condition the cited literature motivates. State this.
- **Verification.** I read S15.1–S15.5 and found no error in Steps 1–4 or in Corollary S1. This journal requires the claims to be correct, and the authors state that no human has checked the proofs. That statement is honest, and it means the theorem cannot be accepted on the authors' authority.
- **Evidence that "the correction matters".** The 19–24% in the introduction comes from development samples and from the earlier first-formula rule (103 of 540, Section S6). The pre-specified Section 4 study shows that the corrected test against the first-step basis also rejects in 21%, so basis selection alone produces the same over-rejection. The study never runs the uncorrected variance against the richer basis.

**Must fix.**
- Add the uncorrected variance with the richer basis to the Section 4 design.
- Add the gap about forms two to five to the list of what the theorem does not cover.
- State the projection-residual point.
- Have the proofs independently checked.

### M8. Pre-specification is unverifiable, and the "nine of eighteen" count carries no information
**Where.** Abstract: "Nine of eighteen pre-specified expectations were met"; Section 5: "committed to the public repository before any replication of the design was run".

**Why it is a problem.**
- The repository URL is withheld, so a referee cannot check the timestamps.
- The bands were "written from a few trial replications", several are compound, and some "not met" outcomes are favourable (E2, E12) while others are unfavourable (E8, E9, E13). A count of met and unmet expectations is not a result.
- The Section 8 studies were pre-specified for a different rule, and their samples were used to choose the procedure. The Section 4 design is "that of Section 8". Both points are acknowledged.
- The paper's tables were "written with the results known".
- The sensitivity analyses, the weights and the check-against-Hansen comparison are not pre-specified.

**Must fix.**
- Provide an anonymised, timestamped registration.
- Drop the count from the abstract, or replace it with the substantive failures.
- Mark every table as pre-specified or not, in the paper and not only in Table S53.

### M9. The applications show no use for the procedure and do not follow the paper's own advice
**Where.** Section 7.1: "On a survey of this size the procedure adds nothing to a spline"; Section 2.3: "a user whose data reject the condition should turn to an estimator that uses the moments of the instruments alone".

**Why it is a problem.**
- For six shares the report is a spline computed under a condition that the check rejects. The interval [0.398, 0.501] is therefore conditional on a rejected assumption, yet the abstract quotes "0.45".
- No nonparametric moments-only estimate is shown for the survey: no sieve 2SLS, and no Hansen sieve J to separate "condition fails" from "basis too small", which Section 2.3 says is how to tell them apart.
- The check has no derived null distribution (acknowledged). Its level has never been simulated with clustering, K = 36 and n = 32,007, so six rejections at p = 0.000 cannot be interpreted.
- The significant weighted/unweighted differences, and the non-identification of the size derivative with integer household size (Section S12), are not in the paper, although Table 3 reports coverage for the "size effect".
- The two "averages" are single formulas whose intervals are the spline's. The Engel samples confirm Working–Leser, and the Italian sample is declared uninformative.

The candour is complete. The result is still that the paper has no application in which the method tells a researcher something.

**Must fix.**
- Add Hansen's sieve J and a moments-only nonparametric estimate with its interval to Table 6.
- Add the post-lasso to Tables 6 and 7.
- Move the weights and integer-size caveats into the paper.
- Either find an application of moderate n with a continuous instrument in which a non-textbook form passes, or state plainly that there is none.

### M10. The procedure of the central study is not the procedure described or packaged
**Where.** Replication: the package "takes endogenous regressors only, and the study with an exogenous regressor of Section 5 uses the programs of that study."

**Why it is a problem.** Section 2 never says how an exogenous regressor enters: its own instrument, no control column, how K is counted, how the library treats a discrete regressor. The third contribution ("the procedure as software, in one call") does not cover the paper's central case. The "expenditure elasticity" of a budget share is also never defined in the paper (presumably 1 + (∂w/∂ log x)/w), although every coverage claim is about it.

**Must fix.** Describe the exogenous-regressor procedure in Section 2, ship it in the package, and define the functional.

### M11. Only medians of error are reported, and there is no Monte Carlo uncertainty on the ratios
**Where.** All tables: "median function error"; text: "ties under the quadratic, the translog and the bumps (1.05, 1.02 and 1.04)".

**Why it is a problem.** The estimator switches on pretests, has a stochastic component, uses one start and a 100-evaluation cap, and averages forms such as (0.108 eˆx)ˆ(x^0.33). Its risk is in the tails, and medians hide exactly that. "Ties" and "gains" of ±5% on 250 replications (120 or 60 at larger n) are stated without intervals. With 60 replications the coverage standard errors are 4–5 points, so the 8,000-household coverage comparisons are barely informative.

**Must fix.**
- Report mean or RMSE and the 90th percentile alongside the median.
- Give paired bootstrap intervals for every ratio of medians.
- Raise the 8,000-household cells to at least 200 intervals, and compute intervals at 32,000 or drop the claims about that size.

---

## 3. MINOR concerns

- **m1.** Table 3 caption: the size effect is written "∂w/∂ log x1"; x1 is expenditure.
- **m2.** Table 7 caption refers to "the interval from 99 resamples of Section 7.2" from inside Section 7.2. Section 2.5 ends "Sections 6 and 8 measure the coverage" and omits Section 5. Section S13 says the same.
- **m3.** Section 4: a true form fails one of the two tests in 7–10% of samples, and each of five forms is tested. Say what the family-wise behaviour implies for how often the average loses the true form at larger n (10% and 6.7% at 8,000).
- **m4.** The lack-of-fit test uses uncentred second moments ("LF ≤ n") and is conservative (3.2–3.8%). Either centre or show the power cost.
- **m5.** K grows to 36 instrument functions. Give size results for J and the check for K of that order in the Section 4 design, which stops at n = 4,000.
- **m6.** BIC counts only the formula's constants and treats clustered data as i.i.d. The weights exp(−ΔBIC/2) are then not interpretable under clustering. Say so in the paper, not only in S13.
- **m7.** Units: the estimator is not equivariant to rescaling x (acknowledged). The |θ| ≤ 10 cube with one start is the cause. A scale-free parametrisation, or multi-start as the default, would remove a defect that an applied user will meet at once.
- **m8.** Stochastic searches "are not reproducible from a seed" on several threads. Make the deterministic mode the default and report the cost.
- **m9.** Section 7.1 sample: "nuclear households with a head aged 25 to 55, wage income" (S12) selects on the instrument. Mention in the paper.
- **m10.** Table 5: explain why the richer spline covers only 82% under a truth in its own family.
- **m11.** Section 2.2: "Table S52 … For most of them the sensitivity has not been measured" sits oddly with Section 5: "The constants of the procedure do not drive these results". The latter rests on one truth, one n, error only, without the searches and without intervals. Soften it.
- **m12.** Section 8: nine pooled searches worsen the error from 0.055 to 0.085 on 18 samples. That is a warning about overfitting by search and deserves more than a sentence.
- **m13.** The paper is 35 pages with a 74-page supplement, and essential facts (textbook-by-BIC, weights, the exogenous regressor, what is pre-specified) are only in the supplement.
- **m14.** The acknowledgements state that an AI system implemented the code, ran the experiments, derived the proofs and drafted the text. The editor should check this against the journal's policy. For a referee the consequence is in M7.
- **m15.** Introduction: "the check rejects in 51 to 98% of samples of 1,000" is described as failure "through the first stage", but the 51% is the cell "shocks interact in the confounder".

---

## 4. Missing literature

- **Combining a parametric fit with a nonparametric one**, without pretesting: Hjort and Glad (1995); Fan and Ullah (1999); Fessler and Kasy (2019) on shrinking towards theoretical restrictions. These are the natural competitors to "average of forms or spline".
- **Averaging or shrinking between OLS and IV-type estimators:** Hansen (2017), a Stein-like 2SLS estimator.
- **Reliability of calibrated or "empirical" Monte Carlo for choosing estimators:** Huber, Lechner and Wunsch (2013); Advani, Kitagawa and Słoczyński (2019); Athey, Imbens, Metzger and Munro (2021). On reporting standards for simulation studies: Morris, White and Crowther (2019).
- **Choosing the number of instrument functions:** Donald and Newey (2001).
- **Generated regressors:** Pagan (1984).
- **Non-smooth criteria:** Pakes and Pollard (1989) and Newey and McFadden (1994), cited in the supplement only; they belong in the paper where kinked forms are discussed.
- **Bootstrap failure at non-regular points:** Andrews (2000).
- **Consistent specification tests:** Stinchcombe and White (1998).
- **Control variables with discrete instruments:** Newey and Stouli (2021), cited in the supplement only.
- **Survey weights:** Solon, Haider and Wooldridge (2015), cited in the supplement only.
- **Earlier genetic programming and symbolic regression in economics**, for example Duffy and Engle-Warnick (2002). The claim to be first to treat endogeneity in symbolic regression should be checked against the recent machine-learning literature on symbolic regression for causal and structural models. I have not verified that no such paper exists, and the authors should.

---

## 5. Recommendation

**Major revision.** The work is honest to an unusual degree and the negative findings are useful. As submitted, though, the central evidence is for a procedure without the component the title is about, several headline statements contradict the tables, the interval is not a stable object, and the strongest simple rivals are missing or left in the supplement.

**The three changes that would most improve it:**
1. Evaluate the full procedure, with the searches, in the central study with adequate replications, intervals at a converged B, mean and tail risk, and paired uncertainty on every ratio. Correct every statement listed in M2.
2. Put the ablations and the strong simple rivals in the main tables: textbook-by-BIC, first-ranked form without tests, the average without tests, a polynomial with AIC or cross-validated degree, and the post-lasso everywhere including the applications. Then state the conclusion those tables support. On the present evidence, that conclusion is that a post-lasso or a BIC choice among templates with the same control function does as well.
3. Recentre the paper on what survives: the two corrected tests as a stand-alone tool, with the missing uncorrected-variance comparison, forms two to five, clustering and large K, and independently checked proofs; and the benchmark as a documented negative result with designs that do not impose the procedure's own control spline and the condition the survey rejects.

**Is it a finished, standalone piece of work? No.** Missing are:
- a description of the procedure actually used in the central study (the exogenous regressor) and a definition of the target functional;
- coverage of the procedure as defined, with the searches;
- an application in which the method is informative;
- verified proofs;
- a main text that can be read without a 74-page supplement.

---

## 6. Fit

The journal is a reasonable venue for the components: a careful simulation study of specification tests with generated regressors, and a replicable benchmark with a negative result. It is not the right venue for the paper as it stands, because the journal asks that a method be useful to researchers, and the paper's own conclusion is that the full procedure is matched or beaten by a polynomial in logs, a post-lasso or a spline in every setting resembling applied data.

Two routes fit better:
- A shorter paper for this journal on the two tests as a practitioner's tool, with the benchmark as supporting evidence.
- If the authors want to keep the symbolic-regression question as the centre, Computational Economics or Empirical Economics, where a documented "mostly no" on a computational method under endogeneity, with full replication material, is a more natural contribution and a new limit theory is not expected.
