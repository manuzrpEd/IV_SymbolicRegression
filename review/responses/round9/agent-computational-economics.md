# Referee report

**Manuscript:** "Do Searched Closed Forms Help under Endogeneity? Specification Tests and a Benchmark with a Control Function" (main text 35 pp., supplement 113 pp.)

I read the whole paper and consulted the supplement where the paper points to it (Tables S1–S5, S14–S16, S21–S24, Section S15). I recomputed the numbers in the abstract, introduction and conclusion against Tables 2–6 and 9. Almost all match; the exceptions are listed under M and m below. Table rows in the text extract are misaligned, so where I cite supplement cells I matched them by row order.

## 1. Summary of the claims

1. Under a control-function condition, closed forms from a library, templates and symbolic-regression searches are ranked by BIC; the five best face a lack-of-fit test and a J test; the passing forms are averaged (spline fallback), with a bootstrap interval that repeats the tests.
2. In a pre-specified Monte Carlo calibrated to Mexican household data (15 truths, n = 2,000; 5 truths, n = 8,000), the procedure has 0.39–0.93 of the median error of an AIC polynomial under 11 truths, ties under 2, loses under the 2 simplest (1.10, 1.38), and is never significantly worse than a post-lasso.
3. Its interval covers 95% (listed truths) and 87% (new truths) against 97%/69% (polynomial) and 97%/80% (post-lasso); it fails under a truth far from every closed form (69%, then 21%).
4. The tests hold size at n = 2,000–8,000 but the lack-of-fit test rejects true forms in 12–15% of samples at n = 32,000; the tests matter for the interval, not the point estimate.
5. On the full surveys the procedure returns a spline; in no application does it change a conclusion. Theory is an instance of standard two-step results and does not cover the reported estimator or its interval.

## 2. MAJOR concerns

**M1. The headline rival is the weaker of the pre-specified polynomial rivals, and its degree cap binds exactly where the headline gains arise. (Flaw, must fix.)**
- Where: Abstract and Section 5, "The polynomial by AIC is therefore the rival of this section"; Introduction, "the rivals are fair ones".
- (a) Table S5 has the Mallows-weighted average over the same three degrees. Against it the procedure is significantly above one under five truths: additive 1.38, translog 1.14 [1.07, 1.20], quadratic 1.28, small bumps 1.05 [1.02, 1.09], library form 1.10 [1.02, 1.16]. It ties under two and is below under eight. Against AIC the count is 2 above, 2 tied, 11 below. The abstract's "eleven truths" depends on which pre-specified rival is called "the" rival.
- (b) The polynomial is capped at total degree three. Table S24 shows AIC at the cap in 96–100% of samples under clothing, bumps 0.25, bumps 0.50, logistic and public transport, and in 81–92% of samples at n = 8,000 under the cubic and the searched formula. The polynomial's 0.0% (logistic) and 9.5% (clothing) coverage come from these boundary cells, and they produce the "69%" of the abstract. Without those two truths the polynomial covers 90.8% over the other six new truths and the procedure 87.2% (my computation from Table 4).
- Fix: allow degree four and five (15 and 21 terms are trivial at n = 2,000), and state the maximal degree of the post-lasso dictionary. Put the Mallows average in Table 2 and in the abstract's count. Report coverage with and without the two truths that drive it.

**M2. The answer to the title question is "no, on net", and the abstract credits the searches' variant with gains that belong to the library, tests and fallback. (Overclaim, must fix.)**
- Where: title; "What is claimed": "testing and averaging searched closed forms is more accurate than a well-tuned polynomial".
- Table 3: with/without the searches is 1.01 [0.99, 1.03] over all truths. It is significantly above one under six truths and below under five, three of which are formulas the engine itself produced.
- Pre-specified expectation H2 is "met" on "closer in 539 of 793", but 358 of those 539 come from the two engine-made truths. For the three forms the authors wrote down it is 181 of 411 (44%), and the pooled ratio of medians is 0.98 [0.95, 1.03], a tie.
- Table 2, last columns: without the searches the procedure is at most 1.04 times the AIC polynomial under all fifteen truths and below the post-lasso under all fifteen. The better default is the variant without searches.
- The paper acknowledges that the gains are "formulas of the engine's own making". The acknowledgement is not enough, because the abstract, the title and the claim sentence do not carry it.
- Fix: state in the abstract that the pooled effect of the searches is nil at n = 2,000 and confined to engine-class truths. Make the no-search variant the main estimator or a co-headline. Add truths from a different symbolic-regression engine or from published non-polynomial Engel or demand forms, so that "engine-class" is not self-referential.

**M3. The natural baseline, the procedure's own first-step spline, is not in the abstract. (Must fix.)**
- Where: Section 5, "Against the spline of its own first step…".
- The cross-validated control-function series estimator is what the Newey–Powell–Vella literature would use. Against it (Table 2) the procedure is below under 7 truths (3 engine-made), tied under 6, above under 2.
- Table S16: the spline interval with tuning held covers 83.7% pooled against 89.5%. With tuning repeated it covers 98%, at 2.6 times the length.
- Fix: report this comparison in the abstract and introduction. Add an interval-score comparison (coverage and length jointly) across procedure, spline, post-lasso and polynomial.

**M4. The interval claims are selective. (Overclaim, must fix.)**
- Where: "has the more reliable interval"; Introduction, "at about the same length".
- (a) At n = 8,000 the procedure's pooled coverage is the lowest of the three (75.5 against 80.8 and 83.3, Table 4). This appears only in Section 7.1, not in the abstract or conclusion.
- (b) "About the same length" is true only pooled (0.155 against 0.157). Under the new truths, where coverage is better, the procedure's interval is 36% longer (0.218 against 0.160); under the other truths the rivals' are 11–14% longer. Section 5 says this; the introduction contradicts it.
- (c) The procedure is more than two standard errors below 95% under about eight of fifteen truths, the AIC polynomial under four, the post-lasso under five. "More reliable" holds for the worst case and the pooled mean, not truth by truth.
- (d) All coverages use B = 99. Table S21 shows every estimator's interval about 8–10% shorter at 199 and 399 resamples, and the procedure's coverage falling from 89.0 to 87.2. A systematic shortening with B points to the order-statistic rule at B = 99 (0.025 × 100 is not an integer), not to noise. The paper calls the numbers "slightly flattering"; that is not enough for headline figures.
- (e) Table S14 shows a median length of 0.000 with 81% coverage for the first-ranked formula under the public-transport truth. Is the elasticity at the median household fixed by the form there, as for the kinked form in Section 4? If so, coverage under the truth with the largest gain is partly uninformative.
- Fix: state the order-statistic rule and rerun the headline cells with B of at least 399 (or B with α(B+1) an integer). Report n = 8,000 coverage in the abstract. Print the formulas of all fifteen truths and explain the zero-length cell.

**M5. The first contribution, the two tests, is undermined by the paper's own evidence. (Must fix or narrow.)**
- Where: "the two tests are usable tools … at sample sizes up to about 8,000"; "we have not established why the level is lost".
- (a) The lack-of-fit test rejects true forms in 12.5–15.1% of samples at n = 32,000, with no diagnosis. A test whose size failure is unexplained cannot be offered as a tool.
- (b) At n = 8,000 "either test" already rejects in 8.7–9.5% (Table 5) and the true translog inside the procedure in 11.7%. "Up to about 8,000" is generous; the evidence supports roughly 2,000–4,000.
- (c) The first-stage correction, the stated technical content, changes rejection rates by zero to three points in the central design (failed expectation H13). The 19–24% that motivates it comes from development samples.
- Fix: run a diagnostic size study that (i) fixes the richer basis by a rule in n instead of from the cross-validated first step (the paper itself shows a basis chosen on the same sample rejects in 21%), (ii) holds K fixed while n grows and the reverse, and (iii) tries a centred variance and a many-restrictions correction. Either restore size or restrict the claim to n ≤ 4,000 and drop "usable" above that.

**M6. Section 7.2: the rule is passed by the variant without searches; the procedure as defined crosses the threshold. (Inconsistent reporting, must fix.)**
- Where: Section 7.2 and the conclusion, "the rejected linear form gave the same answer within the threshold".
- Section 5 defines "the procedure" as the one with the searches. With the searches the difference is −0.27 [−0.46, −0.07]: it excludes zero and exceeds the 0.25 threshold. The rule was written for the no-search variant (−0.15).
- No form passes in either case, so the whole 0.12 shift is "the cross-validated tuning of the spline", which precedes the candidates and should not depend on them. That is fold or seed noise of nearly half the decision threshold.
- The placebo point estimates are −1.5 to −1.6 where the truth is zero, with intervals of about ±2.4. The placebo has no power, and the authors themselves attribute the drift to the pandemic.
- Fix: report in the conclusion that the defined procedure crosses the threshold. Explain and remove the tuning dependence (fixed folds, or averaging over folds). Either strengthen the application (a period without 2020, a better-identified price term) or present it as an illustration only.

**M7. No application shows the procedure doing what the benchmark says it does. (Standalone-ness; acknowledged, not resolved.)**
- Where: Section 7.1, "the procedure adds nothing to a spline"; conclusion, "in none of them does the procedure change a conclusion".
- The regime of the claimed advantage (n of 2,000–4,000, two regressors, non-polynomial truth) has no real data set in the paper. The Mexican surveys are in the regime where it degenerates to a spline. The three Engel samples have one regressor, where Section 6 finds no advantage. The Italian result is disowned by the authors.
- On the calibrating survey the moments-only sieve gives 0.372 [0.316, 0.429] for food at home, against 0.44–0.50 for every control-function estimator. Hansen's test does not reject that sieve and the check rejects the condition. Reading this as "a caution and not a finding that the condition fails" is generous to the design, which imposes the condition.
- Fix: add one application in the claimed regime (for example a production or demand data set with a few thousand observations, two continuous regressors and continuous instruments) where the tested average differs from the polynomial or spline, and show which is supported. Otherwise retitle and reframe as a benchmark paper with a largely negative finding.

**M8. Unexplained non-monotone behaviour under a listed truth. (Must explain.)**
- Where: Section 5, "1.40 times its error under the translog" at n = 8,000.
- The translog is always a candidate. The ratio is 1.04 at 2,000, 1.40 at 8,000 (1.50 without searches), and 1.09 against the true translog at 32,000 (Section 5.1). The theory invoked (BIC consistency over a fixed list) predicts improvement.
- Fix: decompose the n = 8,000 cells by what is reported (translog in the average, its weight, displaced by library forms, rejected, spline).

**M9. The interval is a mixture whose mechanism is not the one described. (Acknowledged; partly enough.)**
- Where: Section 2.3, "a test repeated in a resample rejects more often than its level".
- In one half to three quarters of resamples the draw is the spline's, around a point estimate from formulas (food away from home: estimate 2.000, interval [1.588, 2.033]). The text attributes this to missing recentring, yet recentring "changes nothing". Table S16 shows a spline-only interval already at 84%. The statement "the tests are what makes the interval usable" conflates the tests with the spline fallback.
- Fix: report the fallback share with and without recentring, and a variant with the fallback but tests held, in the main text. Stop attributing coverage to the tests unless that variant shows it.

## 3. MINOR concerns

- m1. Reproducibility statements conflict. Section 3 and Table S22 say the searches of Section 5 are serial and deterministic; the Replication section says this of "the study of Section 5.1" and that "the other studies" ran on several threads. It also says the Section 5.1 programs, not the packaged call, "produced the results of that study".
- m2. Section 4: "96 cells with a wrong form and an R² of 0.18 or more". From 160,400 replications and the cell sizes I get 148 cells of 500; with 28 in Panel C that leaves 120 wrong-form cells, 80 with R² ≥ 0.18. Give the cell count.
- m3. Section 7.3: "within 7%" for the 99-resample lengths; UK 1995 is 0.229 against 0.213 (7.5%).
- m4. Tables 7 and 8 use the polynomial by BIC, or an unstated degree rule, after Section 5 calls BIC "a weak rival".
- m5. Section 2.4 gives a signal-to-noise ratio of 0.8 for the Mexican design; Section 5 gives sd(f0) of 0.08–0.13 against 0.14 (0.57–0.93).
- m6. The introduction's "closed forms on no list … 0.93 to 1.15 under the truths that we constructed" includes bump truths and the product (a translog); Section 5 gives 1.03–1.06 for the pooled three.
- m7. No multiplicity adjustment across 15 truths and many rivals for the "tie / above / below" counts.
- m8. Sensitivity to the procedure's constants is "not measured" for most (Table S93) and was varied in one cell. Acknowledged; not enough for a software contribution.
- m9. Computing cost (118 s a replication at n = 2,000, 49 s of it the searches) deserves a table by n, including n = 32,000.
- m10. The proofs were "derived with the assistant … no third party has checked them". Since the theorem is said to be standard, either reduce it to a remark with exact citations or have it independently verified.
- m11. The second "regressor" is an exogenous integer (household size 2–12). The title's "under endogeneity" covers one endogenous regressor only. Acknowledged.
- m12. The two names "J test" and "check" for the same statistic on different objects are easy to confuse; a short table of tests, nulls and references would help.
- m13. The paper is too long and carries its own history (an earlier study with 9 of 18 expectations met, development samples in Section 8). Sections 5.1, 6 and 8 could go to the supplement.

## 4. Missing literature

- Series and conditional-moment specification tests with growing dimension, relevant to M5: Hong and White (1995); de Jong and Bierens (1994); Bierens (1982, 1990); Zheng (1996); Donald, Imbens and Newey (2003); Breunig (2015) for the instrumental case; Ramsey (1969).
- Inference with many restrictions or moments: Koenker and Machado (1999); Newey and Windmeijer (2009); Cattaneo, Jansson and Newey (2018).
- Choice among non-nested forms, also under GMM: Davidson and MacKinnon (1981); MacKinnon, White and Davidson (1983); Vuong (1989); Rivers and Vuong (2002); Andrews (1999) and Andrews and Lu (2001); Box and Cox (1964).
- Control functions and generated regressors: Imbens and Newey (2009); Su and Ullah (2008); Mammen, Rothe and Schienle (2012).
- Post-selection and averaging inference: Hjort and Claeskens (2003); Berk et al. (2013); Belloni, Chernozhukov and Hansen (2014); Chernozhukov et al. (2018).
- Number of bootstrap resamples: Davidson and MacKinnon (2000); Andrews and Buchinsky (2000).
- Symbolic regression benchmarks and alternatives: La Cava et al. (2021, SRBench); Udrescu and Tegmark (2020); Brunton, Proctor and Kutz (2016); Koza (1992).
- Empirical Monte Carlo: Huber, Lechner and Wunsch (2013); Busso, DiNardo and McCrary (2014); Morris, White and Crowther (2019).
- Engel-curve CPI bias: Almås (2012); Beatty and Larsen (2005); Nakamura, Steinsson and Liu (2016); Logan (2009).

## 5. Recommendation

**Major revision.** The evidence is unusually candid and the pre-specification is a real asset, but the headline framing is more favourable than the paper's own tables.

The three changes that would most improve it:
1. Rerun the benchmark against uncapped, stronger rivals (degree above three, Mallows average, first-step spline in the headline), with B of at least 399, and rewrite the abstract to the counts that survive (M1, M3, M4).
2. Reframe around what the evidence supports: library plus tests plus spline fallback without the searches, with the searches as an option that pays only for engine-class truths (M2). Diagnose or bound the size failure of the lack-of-fit test (M5).
3. Add one application in the claimed regime where the procedure changes or sharpens a result, and correct the Section 7.2 reporting (M6, M7).

**Is it finished and standalone?** No. Missing are: a diagnosed size property for the main test; any support, even by a cleaner simulation, for the interval beyond "a device"; an application where the method matters; and a main text that stands without a 113-page supplement and the history of earlier studies.

## 6. Fit

Computational Economics is an appropriate venue in kind: simulation-based evidence, software, replication material, no new limit theory. As it stands, though, the paper is a benchmark with a mostly negative answer wrapped around a method paper. Reframed as that benchmark, with M1–M6 fixed, it fits Computational Economics. If the authors prefer to keep the tests as the contribution, they would first need the size diagnosis; then an econometric-methods outlet such as the Journal of Econometric Methods or Econometric Reviews would suit better. The software alone would suit the Journal of Statistical Software. It is not a fit for a top applied-econometrics journal without an application that changes a conclusion.
