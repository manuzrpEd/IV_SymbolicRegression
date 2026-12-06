<!-- Referee report by Claude Fable 5.2 (subagent; role: machine learning referee), 2026-12-06, on the paper before the confirmatory evaluation and the restructuring that followed these reports. -->

REFEREE REPORT — "Symbolic IV: Discovering Structural Equations under Endogeneity"

Scope: I read main.tex and all of sections/introduction, model, theory, implementation, montecarlo, components, applications, limits and appendix-tables, plus the Proposition 5 part of appendix-proofs (the other proofs were only skimmed by heading; I did not check them). I listed references.bib keys and checked which are cited. No file was modified and nothing outside paper/ was read. I recomputed the counts across Tables final-main, final-ladder, final-heldout, ident, final-verdict, arms, phase2, phase3, the chi-square critical values and the 157 h compute total: they are mutually consistent. The problems below are therefore about design and interpretation, plus a few stale sentences, not arithmetic.

---

## 1. Summary of claims

1. Symbolic regression under endogeneity recovers E[y|X], not the structural f0. The paper generates candidates cheaply (plain PySR, PySR distilled from a sieve-2SLS curve, a Lasso library path, eleven templates) and uses the instrument only when scoring them.
2. Scoring is a GMM refit on K≈n^{1/3} spline instruments with one pilot robust weight shared by all candidates. Selection is Andrews–Lu MMSC-BIC plus a per-node "structure" penalty (w=0.5).
3. An Anderson–Rubin/S-statistic "formula confidence set" gives a verdict of identified, weakly identified or rejected.
4. Theory: selection consistency for any generator whose candidates contain a minimal true tree (Thm 1), a finite-sample bound for a simplified statistic (Thm 2), coverage of the confidence set without a rank condition (Prop 5), and a discrete-instrument non-identification result (Prop 4).
5. Evidence: 1,560 Monte Carlo runs at n=2000 (87–100% recovery for log/power/two-regressor laws, 38% saturation, 4% kink; held-out laws 99%, 38%, 0%, 0%), component ablations and nine baselines, and four applications (FES and ENIGH Engel curves, orange juice, Angrist–Krueger).

---

## 2. MAJOR concerns

### M1. The evaluated method is dominated by two simpler procedures on the paper's own evaluation runs (must fix)

Where: components.tex, sec:mc-arms: "A menu alone does better than the method on the laws of the menu", "The plain front with the templates does better than the four sources pooled", and "a simpler method ... would probably have done better, and that claim needs runs of its own". Abstract: "the menu alone, with no search, recovers more often than the method (74% against 61%)".

Why: This is acknowledged candidly, but acknowledgement is not sufficient for publication.
- On every law for which a template exists, parametric model selection among 11 forms beats the symbolic-regression method: 74% vs 61% under strong instruments, 91% vs 50% in D5, 91% vs 67% on the ladder.
- The search costs recovery exactly where the paper's headline numbers come from.
- The distilled front and the library path are net-negative members of the pool: plain + templates recovers 950 runs against 828 for the method.
- The paper therefore proposes and evaluates a method it then shows should not be used, and the method it implicitly recommends was selected on the test runs.

Fix: Freeze "plain + templates" (and "templates only") as named methods and evaluate them on fresh data seeds and on new held-out laws. Either make that the proposed method or justify the four-source pool. Add a "library path + templates, no SR search" arm to Table arms; it is missing and is the natural no-search competitor off the menu.

### M2. The evidence that free-form search adds anything is two laws (must fix)

Where: introduction.tex: "The search is what the method adds for laws the researcher did not think of"; Table arms, held-out block.

Why: The 123 of 360 held-out recoveries decompose as follows.
- 89 are from 3 − 1.2/x. The paper itself notes this is the one held-out law in the nine-term library ("only 3 − 1.2/x is in the term library"), so a sparse-IV dictionary method, the incumbent, can represent it.
- 34 are from 1 + 2x^{0.4}.
- 0 of 180 are from the other two laws.
- Add the two-regressor power law (77 of 90), a Cobb–Douglas form that any applied economist would put on a menu.

So the incremental contribution of symbolic search over (templates ∪ dictionary) rests on 1 + 2x^{0.4} at 38%. That does not support the title's "discovering structural equations".

Fix:
- Evaluate on a larger, externally defined law set with endogeneity injected: Feynman/SRBench ground-truth problems or the Strogatz set, d>1, at least 20–30 laws not chosen by the author.
- Report dictionary-IV and menu baselines on exactly those laws.
- Report the function error of the sieve-2SLS pilot curve on all 1,560 runs. It is computed in every run anyway, and on the unreachable laws (formula error 0.07–0.34 sd) the curve may simply be better than the formula.

### M3. The "central finding" is supported mainly by designs in which it holds by construction (must fix or restrict the claim)

Where: introduction.tex: "the formula search need not be run on the moment criterion"; components.tex: "The instrument is not needed to generate candidates ... This is the statement of Section mc-grid in a stronger form."

Why:
- In D1, D2, D4, D5 and D7, X = exp(πZ + v) and u = ρv + σε, so E[u|X] is exactly c·log X (model.tex states this). The conditional mean is f0 plus one short additive term, so f0 is a sub-expression lying on the low-complexity end of a squared-error Pareto front. The plain front "contains the true form" because of this design feature.
- In the one main-grid design where endogeneity changes the shape (D3), the paper reports "the plain front contains the true form in 25% of runs, against 44–48% for the one-step and distilled fronts".
- In the final evaluation the templates supply coverage in D3 for all one-regressor laws, and no held-out law was run on D3. The strengthened claim was therefore never tested where it would fail.
- DeepIV curves with error 0.40–0.67 sd distil to "100%" recovery (Table phase3). This shows that a + b log x and a·x^b are part of what PySR proposes on any monotone curve, not that the candidates carry information.

Fix: Add designs where E[u|X] is not a short additive term in the operator set (non-Gaussian or multiplicative confounding, simultaneity with non-menu laws, d>1 with a confounder interacting with a second regressor). Report plain-front coverage with templates excluded. Otherwise restrict the claim to "in designs where the confounding bias is additively simple".

### M4. Leakage between method development and evaluation; headline rates are in-sample (partly acknowledged, not sufficient)

Where: montecarlo.tex: "every setting of the method (the structure weight, the threshold τ, the selection statistic, the templates) was chosen on designs D1–D5 and the first five laws", and "Of the 900 main-grid runs, 630 reuse searches made for the comparisons".

Why:
- The abstract's lead numbers (87–100%, and "still selects the log form in two thirds of the runs" under a weak instrument) come from the tuning grid, 70% of it literally the tuning runs.
- The D5 log cell is the cell that motivated replacing the two-step statistic (2% → 66%, Table statistic).
- Four of the five main-grid laws are templates (Table laws), so "recovery" there is menu selection.
- The pilot sieve and the distillation use "B-splines in log x" and the report uses the first-stage F of log X. That is knowledge of the lognormal design; the paper notes the pilot spans the log law exactly.
- The held-out block mitigates this, but it has four laws chosen by the author after seeing which shapes fail, D1-type designs only, a self-attested pre-commitment, and a headline of 34%.

Fix: Lead the abstract and introduction with held-out numbers. Report main-grid rates only on the 270 new searches, separately. Give the commit hash and date of the pre-registration in the paper. Add held-out laws under D3 and under a non-lognormal regressor. Make the sieve basis design-agnostic or report both.

### M5. The definition of "recovery" is under-specified, has an admitted false positive, and may mechanically produce two of the headline zeros (must fix)

Where: model.tex: "refit the constants of the selected formula to the noise-free f0, then require an exact fit and p ≤ p0"; Table laws; footnote in montecarlo.tex: "the recovery check, whose tolerance is relative to that variance, passes it" (−1.2/x counted as recovering 3 − 1.2/x).

Why:
- (a) The numerical tolerance is never stated, and the footnote shows it admits a formula of a different form.
- (b) Table laws gives the kink law x − 0.8max(x − 1.5, 0) "3" constants. By the paper's own definition of p0 (fewest constants representing f0) it has 2, so the 3-constant template is non-minimal and is counted leniently.
- (c) Table laws gives 2log(1 + 1.5x) and 3(1 − e^{−0.8x}) "2" constants. An expression tree with independent placeholders needs 3 for each (b·log(1 + c·x) contains the literal 1; a − a·e^{−bx} needs a tied constant). If p0=2 is what the checker uses, any tree containing the truth, such as a + b·log(x + c) or a − c·e^{−bx}, fails "p ≤ p0", and "0% → 0%" coverage follows from the metric, not from the search. I cannot determine from the manuscript how integer literals and tied constants are counted. The two example "approximations" given, log((x + 1.07)^{2.42}) and 2.85 − 2.96e^{−x}, are precisely 2-constant sub-families of the 3-constant true families, which is what one would see if 3-constant versions were proposed but not counted or not selected.
- (d) The criterion p ≤ p0 rewards BIC-type selectors by construction and penalises baselines without parsimony pressure (PySR's pick on distilled curves, CV-Lasso library, the cross-fitted criterion at 28%). Recovery comparisons across methods are therefore not neutral.

Fix: State the tolerance and the constant-counting rule (literals, tied constants). Fix or justify p0 for the three laws. Report a second, selector-neutral metric for every method and baseline: function error in and out of sample, plus "true form up to ≤1 extra constant". Re-examine the two zero rows under the corrected rule.

### M6. Baselines: the ML-IV baselines are weak, incomplete and run only on the two easiest laws (must fix for an ML venue)

Where: components.tex, sec:mc-baselines and Table phase3; introduction.tex cites bennett2019, dikkala2020, xu2021.

Why:
- DeepGMM, AGMM and DFIV are cited as the ML state of the art and not run. Only DeepIV (2017, 20 seeds instead of 50) and KIV are run.
- Their tuning protocol and budget are not described beyond "split-sample tuning".
- KIV errors of 0.33–0.94 sd on a one-dimensional problem with first-stage F≈160 are explained as "ill-posedness, not a bug". They more plausibly reflect a Gaussian kernel on a raw lognormal regressor while the author's sieve works in log x. The baseline was not given the same transformation.
- Baselines are run only on log and power laws in D1/D2, where the method is at 96–100%, never on kink, saturation or held-out laws, where a nonparametric curve may beat a wrong formula.
- Only one SR engine is used (PySR, 40 iterations). "The search does not propose the form" is a statement about that engine and budget. bib entries lacava2021 (SRBench) and petersen2021 (DSR) exist but are not cited or used.
- The SRIT baseline is a reimplementation of a 2026 SSRN preprint whose code "is not available". It should be labelled as the author's approximation in the tables, not only in the text.
- Control-function SR has lower function error than the method in D1 (0.008 vs 0.013, 0.011 vs 0.017). The text says so, but the abstract and introduction do not.
- A missing naive baseline: plain SR followed by GMM refit of its own pick (form from least squares, constants from IV). This isolates what moment-based selection adds over moment-based refitting.

Fix:
- Run KIV, DeepIV, DFIV and DeepGMM/AGMM in log x with documented tuning grids and equal seeds, on all laws including held-out ones.
- Report function error for every method on every cell.
- Add at least one other SR engine (Operon or DSR) as a generator.
- Add the refit-only baseline.

### M7. The verdict "identified" does not mean identified (acknowledged; the acknowledgement is honest but the output still needs to change)

Where: montecarlo.tex: "the selected formula has the true form in 77% of runs"; "6% for the kink law (3 of 52) and zero for 2log(1 + 1.5x) (0 of 34)"; applications.tex: "it held in two cases of four", "8 runs of 20", and "rests on a difference of half a point in the criterion and on the choice of ln n".

Why: A positive verdict that is wrong about the form 23% of the time overall, 94–100% of the time for specific laws, and in 8 of 12 calibrated-simulation runs is not a usable certificate. τ=0.2 was chosen on the same runs (Table tau). The paper's evidence supports the report only as a negative device (D5: 250 of 250 flagged). The cost is 18% false alarms under strong instruments and 64% of correct formulas withheld at F≈7–40.

Fix: Rename the verdict (for example "candidates agree") and present the diagnostic as a one-sided weak-identification screen. Report ROC-type curves over τ and α on held-out runs. Compare against the trivial screen "first-stage F below threshold"; from Table final-ladder a simple F cut-off appears to do about as well, and that baseline is absent.

### M8. The theory does not cover the implemented method and its non-standard part is vacuous (acknowledged; scale the claims accordingly)

Where: main.tex abstract: "The selection rule is consistent for any generator whose candidates contain the true form"; theory.tex: "nothing is certified at n = 2000 for trees of any size", "It asks for w ≳ 5.8", "We do not verify the fixed-dimension condition", "an event of unquantified probability".

Why:
- With bounded constants and size the problem is a finite set of parametric GMM models. Theorem 1 is Andrews–Lu, as theory.tex concedes.
- "Any generator whose candidates contain the truth" moves the entire difficulty (coverage) into an assumption about which nothing is proved.
- The theorems hold K fixed with exact minimisation. The implementation uses K≈n^{1/3}, sample-quantile knots, a cross-validated pilot dimension, a two-start local search, and a penalty computed on a SymPy canonical form "not exactly the ℓ_s of the theory".
- Theorem 2 covers neither the pilot-weight statistic nor heteroskedastic errors. Its prescription for w is ten times the value used, and the structure term's measured benefit is for a case "that falls under neither channel".
- The Proposition 5 coverage statement applies to a statistic without the envelope and winsorisation guards. The appendix computes 9–16% rejection of the truth for t3 errors with the guard.

Fix: In the abstract and introduction, state the theory as "standard finite-model GMM selection consistency under fixed K; the implemented statistic is covered only under unverified conditions". Move Theorem 2 and its corollaries to an appendix as heuristic motivation. Give an empirical sensitivity curve for w (0, 0.1, 0.25, 0.5, 1, 2, 5.8) on held-out runs instead of only {0.5, 1}.

### M9. Selection among same-size candidates is uncalibrated and misfires on real-data-like samples (partly acknowledged)

Where: applications.tex: on planted Working–Leser data "it selects 0.9934^{x^2} − 0.696" with J 14.7 against 18.3; ENIGH: a 0.5-point criterion gap decides the headline formula; calibrated simulation: "none selects a quadratic", "One run of 20 selects the planted form".

Why: Between candidates with equal p, the rule is argmin J plus 1.15 per node. Differences of a few J points are sampling noise (the paper cites Vuong and the O_p(√n) non-nested problem and then does not use it). The applications' "formulas" are therefore largely arbitrary representatives of a set. In the only experiments with realistic noise (the ENIGH-calibrated simulation) the method recovers the planted form in 17/20, 0/20 and 1/20 runs.

Fix: Report the set of formulas within a calibrated criterion band (Vuong/Rivers–Vuong or a bootstrap of the criterion gap) instead of a single formula. Make the calibrated simulation, not the stylised σ=0.5 designs, the main evidence on what to expect in applications.

### M10. The applications demonstrate standard specification tests, not equation discovery

Where: abstract: "its tests agree with the known shapes"; Table engel; applications.tex, AK: "pools the plain, distilled and library candidates without the templates".

Why:
- On FES the verified facts (Working–Leser not rejected for food, quadratic needed for motoring) come from S tests of two pre-specified forms. The method's own selections are 0.747^x, (log x)^{−5.3} and constants, with 1 of 21 "identified".
- On ENIGH, 12 of 24 selections are rejected by their own test, and there are no uncertainty bands, no survey weights and no split-sample inference, although the conclusion's protocol says inference "should use a split sample, which the intervals quoted in Section apps do not".
- Orange juice and Angrist–Krueger are negative results.
- The AK run uses a different candidate pool (no templates) from the other three, without a reason. The linear Mincer form is the obvious template.

Fix: Present the applications as tests of forms plus a weak-identification screen. Apply one protocol throughout, including split-sample intervals and bands. Add one application with a credible external benchmark for the functional form, or drop the "returns a formula of its own" framing from the abstract.

### M11. Internal inconsistencies between sections (must fix; these are stale text)

- components.tex, sec:mc-statistic, last paragraph: "the two experiments of Sections mc-first and mc-baselines were not rerun: they select with the two-step statistic and without the structure term". This contradicts sec:mc-first ("They were run again on the same data with the fronts saved"), Table experiments and Table compute. The same stale wording is in implementation.tex ("which selected with that statistic and without the structure term") and appendix-proofs.tex ("the two-step statistic that the experiments of Sections ... use").
- introduction.tex, third paragraph: "Distilling a sieve-2SLS curve ... gives candidates that select even better". This is contradicted by sec:mc-arms ("The distilled front and the library path therefore lower recovery as members of the pool") and by the final-rule baselines (distilled 288, one-step 291, plain 293 of 300). The sub-heading "Distilled fronts select better than one-step fronts, and pooling does not help" and implementation.tex "the templates cost nothing on the main grid" are also pre-revision readings.
- introduction.tex uses "61%" for two different quantities in one sentence: plain + templates over all runs, and the method on one-regressor menu laws.
- montecarlo.tex, sec:mc-final: "the median error of the selected formula in D5 is half a standard deviation" appears in a paragraph about the log and power laws, whose D5 medians in Table final-ladder are 0.18 and 0.25. The 0.50 pools all five laws.
- applications.tex gives the Working–Leser and quadratic statistics as 70.5 and 54.2 in sec:enigh and 70.4 and 53.2 in sec:enigh-sim. Say whether these are S and J, or fix.
- "Nine baselines" (introduction) does not obviously match the list in sec:mc-baselines. Enumerate them.

### M12. Reproducibility of the stochastic component (must fix)

Where: components.tex: "The searches are stochastic and unseeded ... with 39 seeds differing" (13% of runs flip between identical reruns).

Why: Search variance is confounded with data variance in every Wilson interval, and paired McNemar tests across separately searched arms mix the two. "Seeds" in the paper means data seeds only.

Fix: Seed PySR (deterministic mode) for at least a subset, or run R≥3 searches per data set and report the between-search variance component. State that the many McNemar p-values are uncorrected and exploratory.

---

## 3. MINOR concerns

- Abstract is roughly 600 words and reads as a results list; a venue needs ≤200. The paper is far too long and organised chronologically ("old rule/final rule", "first run/second run", "was first run with"). Sections 5–6 should be reorganised as: one frozen method, one evaluation, an ablation appendix.
- Only n=2000 on the main grid, one noise level (σ=0.5), d=1 in all but one law, and at most 3 constants. n-scaling is shown only for log and power in D1 with 12 seeds beyond n=5000, where the structure term still loses 1–2 of 12.
- Notation collisions: J (Hansen statistic, number of support points), K and K_Z, π (first-stage coefficient, penalty gap π_s), κ (κ_n penalty, D3 demand slope), δ (separation, D3 shifter), m.
- The S test uses χ²_K for an infimum over p constants. It is conservative, with low power as K grows (admitted). Subvector AR methods would be less conservative. The infimum is approximated by local search; the multi-start check is reported for a single share.
- Table breadth mixes 12- and 50-seed cells; Table rules columns "cover different runs". The 12-seed tables (budget, split) cannot support most of the directional statements made from them; the text sometimes says so and sometimes does not.
- The BIC term uses household or store-week n while inference is clustered. The OJ and ENIGH checks show selections change with the choice. Pick the cluster count a priori.
- "Wald/AR intervals ... not corrected for the selection" appear in the ENIGH text with numbers. Either split or remove them.
- The compute table and Replication paragraph are fine, but the timing claim "a fraction of its cost" uses timings "on a machine shared with other jobs".
- The Acknowledgements state that an LLM implemented, derived, checked and drafted. Venue policies differ; the claim "machine-checked in Lean" must be clearly scoped in the abstract-level text, since the probabilistic steps are hypotheses (the main text does say this).
- Several load-bearing references are 2026 preprints or regional journals I could not verify from the manuscript (yan_srit as SSRN, rossetti2026, li2026, kuanglin2026, zeiringer2026). The novelty sentence "which Yan et al. state as open" rests on one of them. Give DOIs and quote the passage.
- Twelve bib entries are never cited (for example lacava2021, petersen2021, campsvalls2023, muandet2020, lewissyrgkanis2018, belloni2012, chernozhukov2018, staigerstock1997). Either use them or remove them.

---

## 4. Missing related work

- SR benchmarking and engines: SRBench (La Cava et al. 2021; in the bib, uncited), Deep Symbolic Regression (Petersen et al. 2021; in the bib, uncited), Operon, transformer-based SR (Biggio et al. 2021; Kamienny et al. 2022), Bayesian SR (Jin et al. 2019). Relevant because coverage claims are engine-specific.
- Causal and invariance-based equation discovery: CausalKinetiX (Pfister, Bauer, Peters 2019), invariant causal prediction and anchor regression (Rothenhäusler et al. 2021), Camps-Valls et al. 2023 (in the bib, uncited), Saengkyongam et al. 2022 (independence-based IV). These are the nearest ML routes to structural rather than predictive formulas, and the novelty sentence "no method searches over free-form formulas while enforcing the conditional moment restriction" should be positioned against them.
- ML-IV: DualIV (Muandet et al. 2020; in the bib, uncited), Lewis and Syrgkanis 2018 (in the bib, uncited), Bennett and Kallus's variational method of moments, Liao et al. 2020, Mastouri et al. 2021. Also the known difficulty of model selection and hyper-parameter validation for IV learners, to which the paper's criterion is a direct contribution if framed that way.
- Econometrics:
  - Adaptive NPIV and specification testing: Horowitz 2014; Breunig and Chen; Chen, Christensen and Kankanala.
  - GMM moment and model selection beyond Andrews–Lu: Cheng and Liao 2015; DiTraglia 2016; Hong, Preston and Shum 2003 (in the bib, uncited).
  - Subvector AR tests: Guggenberger, Kleibergen, Mavroeidis and Chen 2012; Guggenberger, Kleibergen and Mavroeidis 2019.
  - Weak-IV practice: Andrews, Stock and Sun 2019; Staiger and Stock 1997 (in the bib, uncited).

---

## 5. Recommendation

Reject at NeurIPS/ICML; reject-and-resubmit (major revision) at JMLR. As a working paper it is unusually candid, but candour about negative results is not a contribution by itself.

Reasons, in order:
1. The proposed method is beaten by a menu of eleven parametric forms wherever a menu applies, and by a simpler variant everywhere (M1).
2. Off the menu it recovers 34%, with the search's genuine increment resting on one law (M2).
3. The central "score, don't search" finding is tied to an additively simple confounding structure chosen by the author (M3).
4. The theory is standard or vacuous for the implemented procedure (M8).
5. The ML-IV baselines are thin (M6).

What is real: the observation that moment-based selection over a squared-error Pareto front can undo endogeneity bias in simple designs, the common-weight versus own-weight comparison (Table statistic), and the weak-identification screen.

The three changes that would most raise the score:
1. Freeze the simpler method (plain search + templates, moment-scored) and evaluate it, against "templates only", "dictionary IV + templates" and properly tuned DFIV/DeepGMM/KIV with distillation, on an external law set with at least 20–30 laws and d>1, with designs whose confounding bias is not an additive log X term. Use fresh data seeds, seeded or replicated searches, and a selector-neutral metric alongside form recovery (M1, M2, M3, M5, M6, M12).
2. Fix and document the recovery criterion (tolerance, constant counting, p0 for the kink, shifted-log and exponential-saturation laws) and re-derive the held-out results. Lead the abstract with held-out numbers only (M4, M5).
3. Recast the contribution and cut the paper by half: a selection-and-screening layer for SR under endogeneity, with the diagnostic presented as a one-sided weak-identification screen (verdict renamed, compared with a plain first-stage-F rule), the theory stated as standard finite-model GMM selection, Theorem 2 moved to an appendix, the stale and contradictory passages of M11 removed, and the applications reduced to what the tests actually establish (M7, M8, M10, M11).

Must-fix versus nice-to-have:
- Must fix: M1, M2, M3 (or restrict the claim), M5, M6, M11, M12, and the abstract-level qualifications in M4 and M8.
- Would be nice: additional SR engines beyond one, the Vuong-type band of M9, subvector AR critical values, an application with an external benchmark, notation clean-up, and pruning uncited references.

Files reviewed (all under C:\Users\manuz\Desktop\Adm\Projects\IV_SymbolicRegression\paper\): main.tex; sections\introduction.tex, model.tex, theory.tex, implementation.tex, montecarlo.tex, components.tex, applications.tex, limits.tex, appendix-tables.tex; sections\appendix-proofs.tex (Proposition 5 part read, rest skimmed); references.bib (keys and recent entries only).
