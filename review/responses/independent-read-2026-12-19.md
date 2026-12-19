<!-- Internal. An independent read of the review copies of 19 December 2026 (review/paper-anonymous.pdf, review/supplement-anonymous.pdf) by a fresh agent given only review/referee-prompt.txt and the text of the two PDFs. Not a referee of any journal; not answered to anyone. -->

# Referee report

**Submission:** "Symbolic IV: Selecting Economic Functional Forms under Endogeneity" (anonymous working paper and supplement)

I read the paper in full, including Appendix A, and consulted the supplement where cited (S1.3, S1.7, S1.8, S1.11–S1.14, S5, S7.13, S12.4, S20.3, S20.7, Table S100). Symbols were garbled in the extraction, so I write κ for the instrument-strength parameter of Section 5.6. I recomputed the headline counts from the tables. Most agree: 469/609, 305/316, 119/136 and 45/157 from Table 3; 171/360 and the n-by-n split from Table 1; 168/171, 157/158 and 101/70 from Tables 6–7; the hold-out counts of Table 12. The exceptions are listed in M12.

## 1. Summary of the claims

1. Candidate formulas (a compositional library of economic forms, symbolic-regression searches on a control-function fit, textbook templates) are refitted by GMM with a common pilot weight. One is selected by the Andrews–Lu MMSC-BIC plus a per-node term, and an Anderson–Rubin-type "screened set" yields a verdict (concordant, discordant, rejected).
2. Theory, for an idealized fixed-K procedure: if a (minimal) true form is among the candidates, selection is consistent and functionals converge at rate n^(-1/2). An AR set covers a true candidate without identification.
3. Two pre-specified simulations (1,944 and 432 samples) fail 11 of 14 expectations. On listed laws the procedure P beats sieve, kernel and minimax IV but not its own control-function first step below n ≈ 1,000–2,000. It fails outside the formula class and with weaker instruments, and its verdict is right in 77% of positives (29% outside the class).
4. A post hoc "distance rule" (penalize and gate on distance from the control-function spline) met 7/7 and 4/5 expectations on new draws. An "extended first step" behind a test met 13/13.
5. In a two-regressor Engel-curve application on ENIGH 2022, a three-constant formula passes its test for food at home (elasticity range 0.39–0.46 over the non-rejected forms). For six of eight shares the selection fails its own test.

## 2. Major concerns

**M1. The paper does not present one procedure, and the theory, the procedure tested and the procedure recommended are three different objects. Must fix.**
- **Where:** Sections 3, 4.3, 5.4, 7.1 and 10. Section 7.1: "The verdict … does not use the screened set of the report." Section 10, "The use case": "reports the forms that are not rejected, each quantity of interest as a range over them".
- **Problem:** Section 3 proves results for an AR confidence set that is not computed. Sections 4–6 evaluate P with the screened-set verdict, which fails. Section 7 replaces the selection criterion and the verdict with a rule that has no theory, no entry in the table of tuning constants (Table S4) and no section in the supplement. Section 7.4 adds a third reporting rule. The conclusion's use case then recommends the original report, whose agreement-among-candidates verdict Section 6.3 showed to be wrong in 23% of positives and 71% outside the class. A reader cannot tell what "Symbolic IV" is.
- **Change:** Define one procedure, state every constant, and evaluate that. Move the six one-regressor evaluations, the "method", "pool" and "O" variants and the amended verdict to a supplement or a history appendix. Rewrite the use case to match the rule actually supported.
- **Acknowledged?** Partly (Sections 3.6, 7.6). Not enough: the acknowledgements are scattered, and the recommendation contradicts them.

**M2. On listed laws the symbolic search makes the procedure worse, and the main text does not show it. Must fix.**
- **Where:** Table 1 (only P, oracle, best NP), Table 2 (arms shown only for groups B and C), against Tables S8, S11 and S14.
- **Problem:** On the listed laws at d ≥ 2, the arm without searches (LT) has a lower median function error than P in 9 of 10 cells. Examples: d = 2, n = 1,000: 0.058 against 0.102 (templates alone 0.069); d = 2, n = 4,000: 0.023 against 0.037; d = 3, n = 1,000: 0.090 against 0.124. For elasticities the gap is a factor of 3–5: d = 2, n = 2,000: T 0.023 against P 0.084; d = 2, n = 4,000: T 0.012 (the oracle value) against P 0.062; d = 3, n = 2,000: T 0.020 against P 0.074. LT also beats the control-function spline from n = 1,000 at d = 2, which P does not. So the result on which the paper's positive case rests is obtained more accurately by MMSC-BIC over eight textbook templates, which is Andrews and Lu (2001) on a short list. Conversely, in group B the library adds nothing (LT is far above ST), and in group C nothing works. The only main-text hints are one sentence in Section 6.1 ("The library and the first step do not improve on the earlier procedure where the templates already contain the law") and one in Section 6.4.
- **Change:** Put the arms T, LT and ST for group A in Table 1. State plainly that pooling search candidates degrades selection on listed laws. Either justify the pooled procedure by a stated risk trade-off across groups or propose a rule that protects the list (for example, searches enter only if every listed form is rejected). State what is new relative to Andrews–Lu on a fixed list.
- **Acknowledged?** No.

**M3. The control-function first step dominates in function, the design is the one in which it is correctly specified, and the natural hybrid baseline is missing. Must fix.**
- **Where:** Sections 5.5, 6.1, 6.5, 7.2. Abstract: "a control-function spline … is closer in function below about 1,000 observations".
- **Problem:** The DGP is log X = κZ + v with u linear in v and everything Gaussian: the textbook case for Newey–Powell–Vella. P is closer than the spline in 171/360 samples. Under the distance rule "the estimate it reports is no closer to the law than the spline" (median 0.105 against 0.101). With weaker instruments even the oracle form by GMM only matches the spline (0.108 against 0.098). The paper ends by leaning on the control-function condition for selection and verdict, but never estimates the candidate forms under that condition.
- **Changes I insist on:**
  - (a) A parametric control-function arm: fit y = f_s(X; θ) + h(V) + e for each candidate and select by BIC in that regression, with its oracle.
  - (b) Designs where the control-function condition fails in ways not built by the authors for their own remedy: a nonlinear or heteroskedastic first stage, non-additive first-stage errors, measurement error in X (the Engel-curve motivation).
  - (c) The adaptive NPIV estimator of Chen, Christensen and Kankanala (2025), cited but not run, as the benchmark for elasticities, with its bands.
- **Acknowledged?** The home advantage is ("holds … by construction"). The missing arm is not.

**M4. The tests of Section 7 are weaker than the abstract and introduction present them. Must fix.**
- **Where:** Abstract ("all were met"; "met its thirteen expectations"), Sections 7.1–7.4, 7.6.
- **Problems:**
  - (i) Same laws, same DGP. "The laws, the data-generating process, the candidate sources and the baselines are those of Section 5.5; the samples are new." The constants 50 and 0.1 were tuned on these 27 laws. The test measures over-fitting to draws, not generalization. "None of 144 samples outside the class" is a statement about four specific laws (wave and product of steps at d = 2, 3, plus the steps) on which the rule was tuned.
  - (ii) Near-tautology. A formula within 0.1 of the spline is within 0.2 of the law whenever the spline is within about 0.1, and the spline's median error in these cells is 0.06–0.10. The 98% is mainly evidence about the spline in a design that satisfies its condition.
  - (iii) No base rates. The share of all selected formulas, and of splines, within 0.2 is not reported by group, nor is the share within 0.2 among samples with no verdict. Positives are concentrated on listed laws (114 of 171), where nearly everything is within 0.2.
  - (iv) C7 is met by construction. In 477 of 648 samples the reported estimate is the spline, and ties count as "no farther". Among the 171 positives the formula is farther in 70 (41%).
  - (v) The "J test … at the 5% level" is not defined: which weight, which degrees of freedom, and what rejection rate at the oracle form after selection over about 80 candidates with K growing in n.
  - (vi) For Section 7.4, the thresholds were "set with exploratory draws of the same forms and sizes in view" and the extension "has the form by which our design breaks the condition". The LM test is not heteroskedasticity-robust, and no design has heteroskedastic idiosyncratic noise with the control-function condition holding. The authors' own toy design shows 40/40 false rejections when the structural noise is small.
  - (vii) The rule was not run on the saved one-regressor evaluations (Section 7.6: "the distance rule was not run on them"). Those have 20–32 laws outside the class, and d = 1 outside the class is exactly where the rule looked weakest (13/72 positive, 2 wrong).
  - (viii) The supplement has no design section, no quoted expectations and no by-cell tables for any of the three tests.
- **Change:** Test on new laws and at least two new DGP families. Report base rates, negative predictive value and by-law tables. Define and size the J test. Run the rule on the existing one-regressor records. Add a supplement section. Either drop Sections 7.4–7.5 or relabel them exploratory. Put the qualifiers ("same laws", "built for that design") in the abstract.
- **Acknowledged?** In Sections 7.4 and 7.6, candidly. Not in the abstract, where the claims are made.

**M5. Instrument strength is reported in a non-standard unit that understates how strong the instruments must be. Must fix.**
- **Where:** Introduction, Sections 6.4, 6.5 and 10: "at a first-stage F of about 25 or less".
- **Problem:** Section S1.3 of the supplement says the F is "the homoskedastic F of log X on the instrument basis", a joint F over K ≈ 16 spline columns. The level with median F = 25 has first-stage R² = 0.265 and concentration nκ² = 360 per regressor (Section 5.6), which is a conventional single-instrument F of about 360. So the procedure fails at strengths that applied researchers would call very strong: the true form is selected in 5 of 36 samples and the verdict is positive in 3 of 36. It was shown to work only at R² = 0.5. A reader comparing "25" with the usual rule of thumb is misled. Strength and n are never varied jointly, so nothing portable is learned.
- **Change:** Report the concentration parameter, the conventional or effective F, and a multivariate measure for d ≥ 2 (Cragg–Donald or Sanderson–Windmeijer). Add cells varying n at fixed R². State the requirement as roughly R² ≈ 0.5 at n = 1,000.
- **Acknowledged?** The need for strong instruments is. The unit problem is not.

**M6. The Monte Carlo design cannot support the quantitative statements. Must fix.**
- **Where:** Sections 5.5, 6, 7.
- **Problems:**
  - Three laws per group and d, with 12 (later 8) samples per law and cell. Each "36 samples" is three laws; counts are clustered by law but read as independent.
  - There is no Monte Carlo standard error or interval on any count or median in Sections 6–7.
  - Expectations are decided on margins such as 311/540 (58%) against 60%, 99/144 (69%) against 70%, and 43/56 against 80%.
  - Curves "over d" compare different laws at each d.
  - Medians pool laws of different kinds, and the "elasticity error" mixes ∂f/∂log x for some laws with ∂log f/∂log x for others.
  - Regressors, instruments and errors are all Gaussian and equicorrelated, and the signal-to-noise ratio is not reported.
  - Recoveries in group B are concentrated on two random laws (105 of 138).
- **Change:** Give by-law tables with intervals (cluster by law or resample laws). Run many more replications at least for the cheap arms (T, LT, control function, baselines), which need no search. Use more laws per group, drawn by a stated mechanism. Add non-Gaussian designs.
- **Acknowledged?** "The designs are ours" and the group-B caveat, yes. Not enough for a paper whose evidence is entirely simulation.

**M7. The report of Sections 3.4 and 4.3 is not the object the theory covers, and the valid object gives no verdicts. Must fix.**
- **Where:** Sections 3.4, 4.3; supplement S1.7, S1.8.
- **Problem:**
  - The guarded statistic rejects a true form at its constants in 7.2–14.0% of samples (17.5% at n = 8,000) at nominal 5%.
  - With the conventional AR statistic the verdict is concordant in 6 of 215 audited runs, against 125 with the guards. The positive verdicts exist only because of ad hoc guards.
  - In the audit, 22% of S minima are not reached and "92 of 215 runs (43%) contain a minimum that matters and that the search of the report did not reach".
  - A calibrated critical value exists and is deliberately not used in P.
  - Proposition 2(d) bounds a joint event, not the error rate given a positive verdict.
- **Change:** Either drop the AR-set narrative and present the report as a heuristic screen with measured operating characteristics, or use a statistic with correct level and a global optimizer, and report what remains.
- **Acknowledged?** Yes ("a screen, not a confidence set"). That is enough for the label, but not for keeping Proposition 2 and the "use case" built on it.

**M8. No inference is provided for any reported quantity. Must fix for an applied journal.**
- **Where:** Sections 4.4, 9.3, 9.4: "No interval is reported for a structural function"; the range over forms "is not a confidence interval".
- **Problem:** The paper's selling point is elasticities, and none has a standard error. The 0.39–0.46 range is over candidate forms at single fits, bounded by |c| ≤ 10 (12 of the 38 forms have a constant at the bound).
- **Change:** With 32,007 households, give split-sample intervals (select on one half, estimate on the other) with misspecification-robust GMM variances, interpreted for the pseudo-true functional, and/or a cluster bootstrap of the whole procedure including selection. Report the coverage of both in the simulations.
- **Acknowledged?** Yes, as an open problem. Not enough.

**M9. The application does not show that the method delivers something an applied researcher could use. Must fix.**
- **Where:** Sections 9.2–9.4, 7.5, Tables 12, S87–S89.
- **Problems:**
  - (i) "Pre-specified" is overstated. The same survey and sample had been analysed at length with one regressor (Section 9.2, including splits by household size that motivate Section 9.4). Smoke tests ran on 3,000 households of the same outcome. The units of expenditure were chosen after a smoke test showed 26 of 75 candidates at the bound in other units (Section S20.7).
  - (ii) By the pre-specified verdict, food at home is discordant and the only concordant share is food away from home, which the authors then disown ("too alike"). The headline is a post hoc reading.
  - (iii) Instability. One search and five further searches give six different forms (Section 9.2). The formula and verdict change with K. The halves select a different, two-constant form, which the J test rejects on both halves (p = 0.047, 0.004). The distance verdict "does not hold on the halves".
  - (iv) The hold-out AR test uses the χ²(31) critical value (45.0) for a function estimated on the other half. That ignores the estimation error of the fitted constants, so the test over-rejects under the null, and it penalizes high-variance nonparametric fits mechanically. "Narrowly fails" (45.5) and "closer … than every nonparametric estimator" are not interpretable.
  - (v) The selected elasticity (0.45) equals what the sieves, RKHS and the control function give (0.43–0.45) and is 0.03 from the rejected Working–Leser 2SLS (0.48), with no standard errors. Nothing is shown to have been learned.
  - (vi) The household-size effect is −10.4 by the formula, −6.4 by the spline and +1.0 by the paper's own extended first step. The spline's sign flips between halves for five of eight shares.
  - (vii) The selected formulas are not economic forms: max(0.476, h^(−0.395))/(e + h^(−0.207)) adds expenditure to a power of household size, and others contain x0^x0. The library supplies the selection for one share only (leisure, rejected). The title's claim is not what the application does.
  - (viii) Shares with 39–59% zeros, no demographics, unweighted data, household size assumed exogenous, and wage earners only.
- **Change:** Redo with inference, a corrected hold-out test, repeated-search and unit-change stability, and an honest label. Show a functional on which the formula is measurably more precise than NPIV.
- **Acknowledged?** Six of eight failures, the fragility of the halves and the exclusion restriction are. Items (i), (ii), (iv), (v) and (vii) are not.

**M10. The output is not reproducible on given data and depends on units. Must fix.**
- **Where:** Sections 2.2, 5.4, "Replication"; supplement S7.13, S12.4, S1.12.
- **Problem:** The searches are "not reproducible from that seed". A second search gives another form in 49–63% of runs, and the selected function moves by more than 0.1 in about a third. This variability is not measured for P at d ≥ 2. Also, "The paper does not measure the sensitivity of its results to a change of units", while the bound C = 10 demonstrably matters.
- **Change:** Use a deterministic search mode, or report the run-to-run dispersion of P's function and elasticities. Run a unit-rescaling experiment, or standardize the variables internally.
- **Acknowledged?** Yes. Not enough.

**M11. The theory is correct as far as I can check, but it is conditional, standard, and contradicted in relevance by the paper's own evidence. Presentation must change.**
- **Where:** Abstract ("selection is consistent and elasticities converge at the parametric rate for any number of regressors"), Section 3.
- **Problem:** I found no error in Appendix A. Theorem 1, Proposition 1 and Proposition 2 are Andrews–Lu and Stock–Wright on a finite set of parametric models, pointwise, with K fixed, exact minimization and a true form among the candidates. None of these holds for the procedure. Empirically, the true form is among the candidates in 144/144 weak-instrument samples and selected in 5. With the true form inserted it is selected in 64/128. On listed laws at d = 2, 3 it is selected in 75 and 89 of 216. The selection rate by n, which is what Theorem 1(ii) is about, is not shown.
- **Change:** Shrink Section 3 to about a page. Remove the theory sentence from the lead of the abstract or qualify it as an oracle property. Report the selection frequency of the true form by n.
- **Acknowledged?** Yes, repeatedly, which makes its prominence harder to justify.

**M12. Statements in the abstract, introduction and conclusion that the tables do not support. Must fix.**
- (a) Introduction: "the formula is closer than every nonparametric estimate in all 36 samples at n = 4,000" (group B, d = 3). Table 2 gives 36/36 against the best-by-median baseline (RKHS) but 24/36 against the control function, which the paper counts as a nonparametric baseline.
- (b) Abstract and conclusion: the spline is closer "below about 1,000 observations". By medians (Table 1) the spline is ahead at n = 1,000 for d = 2 and 3 (0.064 against 0.102; 0.084 against 0.124) and at n = 2,000 for d = 2 (0.057 against 0.072). The introduction itself says "only from about n = 2,000".
- (c) Abstract: "Six earlier one-regressor evaluations found … 116 of 144 … 159 of 240 … 43 of 56". These are counts of the sixth evaluation alone.
- (d) Abstract: "its elasticities are the most accurate throughout". This is true only against the nonparametric baselines with strong instruments. The arms T and LT are more accurate (M2), and at κ = 0.15 the control function is (0.460 against 0.653).
- (e) Section 6.1 and Table 4 (E5): O "has the lower median (0.067 against 0.091, pooled over d)". The cell medians are 0.023/0.099/0.216 for O against 0.023/0.102/0.124 for P. The conclusion drawn rests on a pooled median over heterogeneous cells.
- (f) Conclusion: "The evidence is two evaluations …, six evaluations with one regressor and an application, each specified before its data were analysed". This omits the three tests of Section 7 that carry the abstract's positive claims. The roadmap at the end of Section 1 also skips Section 7.
- (g) "First-stage F of about 25" (see M5).

## 3. Minor concerns

- m1. "Eleven of fourteen expectations were not met" mixes failures against P with failures in its favour (E6 is "an expected failure"; H3 likewise). Report direction.
- m2. Limitations: "audit of 216 saved runs … verdict changes in 6 of 215". Say that one run did not reproduce.
- m3. Table 4's "parts that fail" text is machine-generated and reads as the opposite of what is meant ("median derivative error of P 0.182 below half the best NP (cf, 0.157)").
- m4. Terminology overload: concordant, discordant, rejected, amended, positive, distance verdict; method, pool, O, P, T, LT, ST. Add a glossary or cut.
- m5. There are many tuning constants (w = 0.5, C = 10, tolerance 0.2, 0.10, 50, 0.1, 10^(-4), envelope 3 max|y|, cap 5, 40 library forms, 5% trimming). Give one table including the Section 7 constants, with sensitivity for 50 and 0.1.
- m6. The nonparametric derivative baselines are central differences of fits tuned for the level. Tune for derivatives, or say so.
- m7. Fresh-sample errors are computed but never reported in the paper.
- m8. Sixth evaluation: four of twelve secondary expectations "cannot be decided because their wording admits readings that disagree". This weakens the pre-registration claim; say so in Section 8.
- m9. Pre-registration cannot be verified in the review copy. Provide an anonymized, time-stamped archive.
- m10. K = 36 on the full sample against 31 on the halves. BIC uses ln n with n households although inference is by 9,003 clusters; the check with ln(groups) should be in Table 12.
- m11. Section 7.5: "p = 0.0003, near the threshold" of 10^(-4). The threshold is arbitrary and the outcome hinges on it.
- m12. Fitted shares are not constrained to [0, 1] (13 of 48 selections go negative) and there is no adding-up.
- m13. The first-stage F in the clustered applications is homoskedastic. Report the effective F.
- m14. Section 9.5 (orange juice, schooling) ends in "no formula" twice. Move it to the supplement.
- m15. Cost: about 2 hours per outcome at n = 32,007, and 185+ hours overall. Give a runtime table by n and d in the main text.
- m16. "Machine-checked in Lean" covers only the deterministic algebra; the probabilistic steps enter as hypotheses. Do not let the Replication section suggest the theorems are verified. Given the AI disclosure, the author should state which proofs they verified personally.
- m17. A 65-page paper with a 174-page supplement and about 100 supplementary tables is not refereeable as submitted.

## 4. Missing literature

- **Selection and shrinkage under endogeneity with a dictionary of terms:** Caner (2009); Fan and Liao (2014); Belloni, Chen, Chernozhukov and Hansen (2012); Liao (2013); Cheng and Liao (2015); Caner, Han and Lee (2018).
- **GMM and IV model averaging:** Kuersteiner and Okui (2010); Cheng, Liao and Shi (2019).
- **Conditional-moment estimation and testing:** Ai and Chen (2003); Domínguez and Lobato (2004); Tripathi and Kitamura (2003); Antoine and Lavergne (2014, 2023).
- **NPIV practice and adaptivity:** Horowitz (2011, 2014).
- **Control functions:** Blundell and Powell (2003, 2004), Imbens and Newey (2009) (these are in the supplement only); Wooldridge (2015).
- **Weak instruments with several endogenous regressors or many instruments:** Stock and Yogo (2005); Sanderson and Windmeijer (2016); Mikusheva and Sun (2022) (supplement only).
- **Misspecification-robust GMM inference:** Hansen and Lee (2021).
- **Flexible functional forms:** Diewert (1971); Gallant (1981).
- **Classical non-nested and specification tests:** Davidson and MacKinnon (1981); Sargan (1958); Hausman (1978).
- **Sparse equation discovery and benchmarks:** Brunton, Proctor and Kutz (2016); La Cava et al. (2021).
- **Reporting of simulation studies (Monte Carlo standard errors):** Morris, White and Crowther (2019).
- **Sample-splitting inference after selection:** Rinaldo, Wasserman and G'Sell (2019).

## 5. Recommendation

**Major revision**, at the reject-and-resubmit end. The paper is unusually candid and its arithmetic is largely consistent. But it is **not a finished, standalone piece of work**. It is a chronological record of a procedure that failed most of its pre-specified tests, followed by post hoc repairs tested only on the designs that produced them. It has no settled method, no inference, and an application whose headline is a post hoc reading.

**What is missing:**
- one defined procedure;
- an evaluation on new laws and designs, with uncertainty;
- valid intervals for the functionals;
- a statement of what is gained over (i) MMSC-BIC on a short list and (ii) a control-function spline.

**The three changes that would most improve it:**
1. **One procedure, one paper.** Fix the method (given M2, probably list-first with searches as a fallback, and a parametric control-function arm). Cut the history. Bring the arms into the main tables. Evaluate once, pre-specified, on new laws and new DGP families, with by-law results and Monte Carlo intervals, and with instrument strength in conventional units.
2. **Inference and an honest verdict.** Provide split-sample or bootstrap intervals for elasticities, with simulated coverage. Replace the screened-set and distance verdicts by a rule with a defined test, reported base rates and negative predictive value. Check it on the existing one-regressor records and on laws it was not tuned on.
3. **Redo the application.** Give standard errors, a correct hold-out test, stability across repeated searches, units and K, and an accurate description of what was fixed before the data were seen. Demonstrate one economic quantity that the formula estimates more precisely than NPIV or the textbook form.

**Would be nice, not required:** shape-constrained NPIV and Fourier-form baselines; a consistent specification test in place of the AR screen; theory for K growing with n.
