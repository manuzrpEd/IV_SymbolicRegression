<!-- Referee report by Claude Fable 5.2 (subagent; role: applied econometrics referee), 2026-12-06, on the paper before the confirmatory evaluation and the restructuring that followed these reports. -->

# Referee report: "Symbolic IV: Discovering Structural Equations under Endogeneity"

I read `main.tex`, all of `sections/*.tex` except the proofs appendix (only the Proposition 5 guards, `appendix-proofs.tex` lines 118-135, were read), the three included figures, and the key list of `references.bib`. No file was modified.

## 1. Summary of the claims

- Candidate formulas from cheap generators (squared-error PySR, PySR distilled from a sieve-2SLS curve, a Lasso library path, eleven templates) are refitted by GMM on spline instruments with one pilot robust weight and selected by Andrews-Lu MMSC-BIC plus a per-node penalty (w = 0.5).
- An Anderson-Rubin/S "formula confidence set" gives a verdict of identified, weakly identified or rejected.
- Theory: selection is consistent if the candidates contain the truth; the set covers without a rank condition; a finite-sample bound for a simplified statistic is admitted to be vacuous at the sample sizes used.
- Monte Carlo (1,560 runs, n = 2000): 87-100% recovery of log, power and two-regressor laws under strong instruments, 38% saturation, 4% kink; of four held-out laws, 99%, 38%, 0%, 0%.
- Applications: FES 1995 Engel curves, ENIGH 2022 (food at home rejects Working-Leser and the quadratic), Dominick's orange juice (not identified once clustered by week), Angrist-Krueger (no confident formula).

## 2. Major concerns

### Must fix

**M1. The paper's own evidence says the proposed method is dominated, but the title, abstract lead and "protocol" still sell it.**
- `components.tex`, Table `tab:arms`: "Templates only" 417/560 (74%) against the method's 342/560 (61%); "Plain + templates" 950/1,560 against 828/1,560.
- The same section concedes "a simpler method ... would probably have done better, and that claim needs runs of its own".
- The advantage of search over a menu rests on one law. Of the 123 held-out recoveries, 89 are `3 - 1.2/x`, which is linear in the library term 1/x. The other 34 are `1 + 2x^{0.4}` at 38%.
- A referee will read this as "Andrews-Lu on a slightly longer menu does as well".
- Fix: either make plain + templates the method and evaluate it on fresh seeds and fresh laws, or reframe the paper as an evaluation of moment-based selection among parametric forms. Report a "library path + templates, no search" arm. Hold out more than four laws.
- The acknowledgement in the text is honest but not sufficient: the headline numbers and `limits.tex` ("For applied work the results suggest a simple protocol ...") still recommend the dominated pool.

**M2. The "separation, not search" explanation of the kink and saturation failures is contradicted by Table `tab:arms`.**
- `introduction.tex`: "they are limits of what the instruments separate, not of the search, since the true form is among the candidates".
- `limits.tex`: "Both are failures of separation ... another formula fits the moments equally well".
- On the same data and rule, removing the searched candidates raises kink recovery from 5/120 to 30/120 and saturation from 46/120 to 73/120.
- So most of the failure is candidate multiplicity (searched near-duplicates outscoring the truth), not instrument reach.
- The stated remedy ("instruments that move the regressor through the kink ... or far larger samples") is therefore incomplete.
- Fix: rewrite both passages and decompose the failures into pool-induced and separation-induced using the arms table.

**M3. Stale and contradictory statements about which experiments were rerun.**
- `components.tex` §6.4, "Two limits apply": "the two experiments of Sections 6.1 and 6.2 were not rerun: they select with the two-step statistic and without the structure term".
- `components.tex` §6.1 says the opposite: "They were run again on the same data with the fronts saved, and every list of candidates was given to both rules". `limits.tex` agrees with §6.1 ("are reported under both").
- `implementation.tex` still says these experiments "selected with that statistic and without the structure term".
- `introduction.tex` keeps "Distilling a sieve-2SLS curve ... gives candidates that select even better". §6.2 finds 288 against 291 against 293 for the plain front under the final rule (p = 0.55), and §6.10 says the distilled front "lower[s] recovery as members of the pool".
- Fix: delete the stale paragraph in §6.4, correct `implementation.tex`, and remove "select even better" from the introduction.

**M4. The Monte Carlo is far more favourable than the applications, and the one calibrated design reverses the conclusions.**
- In D1 with the log law, sd(f0) is about 2.83 against sd(u) of about 0.94, with a first-stage F of 162 at n = 2000.
- On ENIGH (`applications.tex`): "the standard deviation of each [law] over the sample is about 0.11, that of the error 0.15".
- In the calibrated simulation the method selects a kink in 5 of 20 runs when the kink is true. When the quadratic is true it reports "identified" in 20 of 20 runs while selecting `c - log x` every time.
- The abstract reports the 8-of-20 kink result but omits the 20-of-20 wrong-form "identified" result for the quadratic.
- Other design weaknesses:
  - All main-grid errors are homoskedastic Gaussian and X is lognormal. The authors' own footnote on `-1.2/x` shows the recovery tolerance breaks under heavy tails.
  - Only n = 2000 is used outside one cell.
  - Many component conclusions rest on 12-seed cells.
  - 630 of the 900 main-grid runs reuse the searches on which w, tau, the statistic and the templates were tuned, yet the abstract leads with those in-sample rates.
  - Searches are "stochastic and unseeded"; two runs of the same 300 cells differ in 39 seeds.
- Fix: make designs calibrated to realistic signal-to-noise the main grid, add 20 or more held-out laws, and lead the abstract with held-out rates.

**M5. The primary metric is the wrong estimand, and the comparison a referee will insist on is missing.**
- The paper concludes the verdict "speaks to the function more than to its form", yet form recovery is the headline.
- The function-error comparison against NPIV appears once (`components.tex`: "0.036 against 0.129 for the sieve-2SLS curve"), on the tuning grid, against a sieve that is not a modern tuned estimator.
- Required: RMSE of f, the elasticity at quantiles, and extrapolation error, in every cell including held-out and calibrated designs, against:
  - a data-driven NPIV estimator (Chen-Christensen style);
  - MMSC over a nested parametric family (polynomials in log x, Box-Cox, fractional polynomials);
  - the menu with a consistent specification test (Bierens or Horowitz 2006), which the paper admits "was not run".
- The Lasso library baseline (nine terms, cross-validated) is a weak stand-in for sparse IV. The SRIT baseline, which is given Z as a regressor, is a straw man.

**M6. The inference evaluation does not test what a user would do.**
- `components.tex` §6.7 uses "ten fresh samples" of full size, not the split of Theorem 1(iii), which halves the selection sample.
- It conditions on correct selection ("when it has the true form"). Under strong instruments the form is wrong in 36% of runs.
- Coverage of form-invariant targets (f at the median, the elasticity) is needed for all selections, under the actual A/B split.
- Every interval quoted in the applications is same-sample, where the paper's own table gives 85-89% coverage. This is acknowledged, but ENIGH has 32,007 households and the split could simply be done.

**M7. ENIGH application: the rejections are joint tests, and the specification is not credible for an Engel curve.**
- (a) Over-identification comes only from K = 24-32 spline functions of one instrument (log wages). The S test therefore jointly tests functional form, exclusion, and additive mean-independence. Earnings plausibly shift food at home directly through time use and non-separability with labour supply. The paper allows this reading for zero-heavy shares but treats the food-at-home rejections as being about form.
- (b) There are no covariates: household size, region, urban/rural, prices. Household size is a first-order determinant of the food share and is correlated with both wages and expenditure. Splitting on "members under 18" does not control for it.
- (c) The sample is selected on reporting wage income (32,007 of 90,102), which drops the self-employed and informal. "Monetary expenditure" excludes own production.
- (d) "The survey weights are not used", and stratification is ignored. With twelve of 24 runs rejected the model is misspecified, so the unweighted pseudo-truth depends on the design. Acknowledged in `limits.tex` ("no covariates and no survey weights"), but this is not sufficient for a result that sits in the abstract.
- (e) The kink lies in the bottom 7% of the sample. `components.tex` §6.4 itself says "spline instruments have boundary columns that few observations populate". The half-sample formula has no kink, and the subsample AR intervals for the kink are unbounded. The flat segment should not be described as a finding.
- (f) The winsorized weight over-rejects under heavy tails. `appendix-proofs.tex` says "a nominal 5% test rejects the truth about 9-16%" for t3 errors. Size was checked only for food at home (0% zeros). The twelve "rejected" verdicts and 19 Working-Leser rejections on shares with 39-59% zeros have no size check.
- (g) Theorem 3(a) and `implementation.tex` say the formula "should then be reported across bases and weights", and then "a comparison across bases is not reported". Stability across search restarts is not reported for the headline formula either; the orange-juice rerun changed the form in 4 of 22 runs.
- Fix: partial out demographics and region, use the weights, vary K and the basis, run 10 or more restarts, simulate size for zero-heavy shares, and state the joint null.

**M8. FES: "the known answers hold" is non-rejection by a test with no power.**
- 17 of 21 runs are weakly identified with "20-40 other candidates pass[ing]". Working-Leser is also not rejected for catering, alcohol, fares and leisure. A constant is selected for catering.
- As I recall, Banks-Blundell-Lewbel (1997) single out alcohol and clothing as needing quadratic terms. Here the alcohol row reads "no / no / no". The agreement is selective.
- On the synthetic planted Working-Leser line the pipeline does not select the line (`0.9934^{x^2} - 0.696`), from a single draw.
- Fuel is reported "at the margin" at 18.4 against a critical value of 18.3, which is a rejection by the paper's own rule.
- Fix: drop "agree with the known shapes" from the abstract, or show power by simulation on FES-calibrated data.

**M9. Orange juice: instrument validity and dependence.**
- Wholesale cost "recovered from the price and the retailer's margin" is Dominick's average acquisition cost. It is mechanically linked to price and moves with trade promotions that are timed to demand.
- There are no week or seasonal controls, although the instrument varies only by week.
- Clustering by week ignores serial correlation in a slow-moving cost series. This needs HAC or Driscoll-Kraay, or two-way clustering.
- With 121 effective observations the null result is unsurprising. The application supports "cluster correctly" and nothing about the method.

### Would be nice

- **Circular margin.** The separation margin (`components.tex` §6.3) is computed "over the wrong formulas any run produced", so it is partly defined by the outcome it predicts. The figure title says "all candidates + MMSC-BIC", not the final rule, and visually the relation is weak around zero.
- **Unreconciled rates.** `components.tex`: "raises coverage to 79% ... recovery given coverage falls from 84% to 75%" implies about 62% (distilled) and 59% (pooled). Table `tab:rules` gives 58/55 under BIC or 64/64 with the structure term. State the rule and the run set.
- **Verdict has no error-rate guarantee.** "Identified" depends on tau (tuned) and on the pool. It is wrong on form in 23% of runs overall and in 49 of 52 kink runs. Rename it (for example "candidates agree") rather than keep an identification label.
- **K growing with n.** The implementation uses K of about n^{1/3}; all selection and inference theory fixes K. Acknowledged; adequate if the applications show sensitivity to K.
- **Angrist-Krueger.** With three instruments the structure term selects a constant (zero return), which the S test rejects. That is a failure of the selection rule, not a success of the report. Templates are omitted only here. The Wald interval [0.06, 0.16] is not centred on the reported 2SLS estimate of 0.089; say which estimator it belongs to.

### Arithmetic checked

All of the following reconcile:
- Table `tab:final-main` cell counts sum to 419/650; saturation 46/120; kink 5/120.
- Tables `tab:ident` and `tab:final-verdict`: 1,310/1,326; 498 and 490; 284/288; 589/768; 234 and 41.
- Ladder counts: 121; 25/30; 94/147.
- Held-out: 115/120; 89 + 34 = 123; 34%.
- Table `tab:arms` column totals: 828, 950, 793, 828.
- Table `tab:budget`: all percentages and paired counts.
- Tables `tab:phase2` and `tab:phase3`: 171, 192, 197, 260, 291, 275, 288.
- 10,241 = 629 x 11 + 302 x 11.
- McNemar p-values; ENIGH verdict counts 6/6/12, 19 and 17; chi-square critical values; ln n values.
- Compute total of about 157 hours.

Small discrepancies:
- The rows of Table `tab:arms` cover 1,410 runs although the last row says 1,560 (150 D5 runs are missing).
- "flat at 0.54": the printed constants give 0.546.
- Orange juice, "5 of the 66 tests change ... two ... three ... one": this sums to six unless one constant-elasticity rejection is not a change.
- `applications.tex` quotes S = 54.2 and 70.5 and later "J statistic" 53.2 and 70.4 for the same forms. Say which statistic was simulated.
- Abstract "right size": with chi-square(K-p) the Working-Leser size is 7.6% (5.6-10.3).

## 3. Minor concerns

- **Length.** The abstract is about 500 words; journals allow 100-150. The paper is roughly 45,000 words. Cut by half.
- **Organisation.** The evaluation (§5) precedes the experiments that designed the method (§6). Old rule and final rule, "first run" and "second run" are development history. Report only the final rule and move the history to an appendix.
- **Timings.** They were taken "on a machine shared with other jobs" (183 against 21 seconds, elsewhere 26 against 4), which weakens the cost comparisons.
- **Figures.** No uncertainty bands in the ENIGH figure. `fig_nscale` shows the plain front and its own pick only to n = 10,000 while the text says "at any n". An unused `enigh_food_subsamples.pdf` sits in `figures/`.
- **Structure penalty.** The node count is taken on a computer-algebra canonical form ("2 - x counts five"), so the penalty depends on representation. w = 0.5 is about a twelfth of what Corollary 2.2 asks for; the motivation is empirical only.
- **Theory.** Theorem 1 is Andrews-Lu on a finite set plus an unverifiable coverage assumption on a stochastic search. Proposition 5(b) is a union bound. Say so more plainly.
- **Bibliography.** Uncited entries include `staigerstock1997`, `hansenheatonyaron1996` (the continuously-updated estimator is used without citation), `chetverikovwilhelm2017`, `bhp2012` and `belloni2012`.
- **Authorship.** Single author with "we". The acknowledgement states that an AI system implemented the code, ran the experiments, derived the proofs and drafted the text. This is for the editor to check against journal policy.

## 4. Missing literature

- **Automated specification search:** Hendry-Krolzig and Hoover-Perez (general-to-specific); White (2000) reality check; Leamer.
- **NPIV practice and adaptivity:** Horowitz (2011); Chen-Christensen-Kankanala; Breunig-Chen; Santos (2012); Blundell-Horowitz (2007).
- **Weak and many instruments:** Montiel Olea-Pflueger effective F; Andrews-Stock-Sun (2019); Anatolyev-Gospodinov; Mikusheva-Sun; Hansen-Hausman-Newey (2008); Donald-Newey (2001); Cheng-Liao (2015).
- **Engel curves:** Working (1943) and Leser (1963); Hausman-Newey-Powell (1995); Lewbel (1991, 1996); Lewbel-Pendakur EASI; Deaton-Paxson; Browning-Meghir (1991); Meghir-Robin and Keen on zeros; Attanasio-Di Maro-Lechene-Phillips on Mexico.
- **Dominick's and pass-through:** Hoch et al. (1995); Chevalier-Kashyap-Rossi (2003); Peltzman (2000) on the cost series; Weyl-Fabinger (2013).
- **Post-selection inference:** Fithian-Sun-Taylor; Rinaldo-Wasserman-G'Sell; McCloskey.
- **Parametric families:** Royston-Altman fractional polynomials.

## 5. Recommendation

**Major revision**; at REStat or JBES I would expect a rejection as framed. The paper is unusually candid, but its candid results undercut its stated contribution, and the empirical application is not at applied-journal standard.

The three changes that would most raise it:

1. **Resolve M1 and M2.** Fix the method that the evidence supports (menu, or plain + templates). Evaluate it on fresh runs with many held-out laws in designs calibrated to realistic signal-to-noise. Compare function and elasticity error against tuned NPIV, nested parametric MMSC, and a menu with a consistent specification test.
2. **Rebuild one application properly.** For ENIGH: covariates and household size, prices or region, survey weights, a statement of the joint null, size simulations for zero-heavy shares, stability across bases, K and search restarts, and split-sample intervals. Demote FES, orange juice and Angrist-Krueger to short illustrations, with FES no longer described as confirming known shapes.
3. **Halve the length and remove the development history and the stale contradictions (M3).** Shorten the abstract to 150 words and report the split-sample inference as actually implemented, unconditional on correct selection (M6).
