<!-- Referee report by Claude Fable 5.2 (subagent; role: econometric theory referee), 2026-12-06, on the paper before the confirmatory evaluation and the restructuring that followed these reports. -->

# Referee report: "Symbolic IV: Discovering Structural Equations under Endogeneity"

I read main.tex and all ten section files, including every proof in appendix-proofs.tex. I did not modify any file or open any other folder. references.bib was checked for its keys only. The table counts I recomputed are consistent with the text: the 1,560-run totals, the verdict table, Table arms, the 1,310/1,326 coverage and the 498/490 figure in theory.tex.

## 1. Summary of claims

1. Under endogeneity, symbolic regression should score candidate formulas by IV moments. Candidates come from any cheap generator, are refitted by GMM on K sieve instruments with one pilot robust weight, and are selected by Andrews–Lu MMSC-BIC plus a per-node "structure" penalty.
2. Theory: selection is consistent for any generator whose candidates contain a true tree, with root-n constants and split-sample inference (Theorem 1, Corollary 1.1, Proposition 1.2, Theorem 1(iii)).
3. An Anderson–Rubin/S "formula confidence set" covers the true form without a rank condition (Proposition 5) and drives an identified / weakly identified / rejected verdict.
4. A finite-sample bound (Theorem 2) names two failure channels; Proposition 4 covers discrete instruments; Theorems 3(a)/(b) cover misspecification and growing size.
5. Evidence: a 1,560-run Monte Carlo (high recovery for log, power and two-regressor laws, poor for kink and saturation, zero for two held-out laws) and four applications (FES and ENIGH Engel curves, orange juice, Angrist–Krueger).

The proofs, as stated, are essentially correct; I found no false lemma. The problems are what the theorems are about, how much they add, and what the paper's own evidence says about the method.

## 2. Major concerns

### M1. No theorem applies to the procedure that is run (must fix)

Each gap is acknowledged somewhere, but they accumulate, and the abstract states the results without conditions ("The selection rule is consistent for any generator…", "covers the true form… without any rank condition").

- **K fixed versus K growing.** theory.tex: "The selection and inference results hold the number of instruments K fixed, while the implementation lets it grow". implementation.tex adds that "a fixed set of unconditional moments can lose identification… so K grows with n". So the paper itself doubts (A2_K) at fixed K, the assumption Theorem 1 rests on.
- **The proof does not extend to K_n.** The step for over-parameterized true trees (appendix-proofs.tex, "≥ κ_n − wL log m − O_p(1)") uses J_n(s*) = O_p(1). With K ≈ n^{1/3}, J_n(s*) is of order K_n, far above ln n. One then needs a bound on J(s*) − J(s) for non-nested true trees with constants unidentified at the truth, which the appendix itself says can involve "up to K" directions. That is a Davies / Andrews–Ploberger sup-statistic problem, and it is open here.
- **Exact global minimisation** over Θ_s is assumed; the implementation uses local search from two starts.
- **(A3) is not imposed.** model.tex: "a restriction that the implementation's cube does not impose". With lognormal X, exp(bx) has no L² envelope; selected formulas have poles (applications.tex: "the leisure formula has a pole just above the range of the data").
- **i.i.d. versus clustered data.** Two applications use clustered weights; orange juice has 121 clusters with K = 6. No result covers this.
- **Pilot weight.** Its convergence is "a condition we do not verify". Section 6.4 measures it as far from its limit: a median λ₊/λ₋ of 9.7 to 161.
- **The S statistic in use is not the one in Proposition 5.** It has a data-dependent envelope, a winsorized weight, a numerical infimum and growing K.
- **The penalty's ℓ_s** is "not exactly the ℓ_s of the theory".

Fix: either prove Theorem 1 and Proposition 5 for K_n → ∞ with the estimated pilot weight (at minimum under strong identification of the constants and cluster sampling), or run the implementation the theorems cover and show it performs the same. The abstract and introduction must carry the conditions: fixed K, exact optimisation, pointwise, i.i.d.

### M2. Theorem 1 is Andrews–Lu on a finite list, and its two premises carry all the difficulty (must fix the framing; a real result would be nice)

- Coverage of the true tree by the generator is assumed. No generator is shown to satisfy it, and it is 0% for two of the four held-out laws.
- Separation δ_L > 0 is obtained by compactness only. components.tex reports that "δ_L over all wrong trees was about zero in every cell".
- Recovery does not approach one in the range studied: with the structure term the power law is at "83–92% from n = 10,000" up to 50,000.

So the consistency result has no visible bite, and the phenomenon that matters (near-duplicates with the same p and δ_s ≈ 0) lies outside the theory. The paper says so, but it still sells the result as "gives the selection rule a theory".

Fix: a local-asymptotic analysis with δ_{s,n} of order κ_n/n, in the Leeb–Pötscher drifting-sequence style, giving limiting selection probabilities for near-duplicates. That would match the "margin" evidence in Section 6.3 and would be a contribution. Note also that p_s is a poor complexity count: operators synthesise constants for free. In (x·e^{x/max(c,x)})^{0.7} the factor e^{0.7} ≈ 2.01 imitates the coefficient 2.

### M3. Theorem 2 and Corollary 2.2 are vacuous, concern a statistic that is not used, and do not explain the structure term (must fix)

- With the paper's own numbers (t = 3, K = 13, ζ_K = √13, log|S_15| ≈ 52), d_t ≥ ζ_K √(8 t_L) · M/σ ≈ 75 M/σ. Since δ_s ≤ M² under (F1), condition (I) needs nδ_s > about 5,700 M². It cannot hold for any wrong tree at n = 2000, and a tree with δ_s = 0.01 M² needs n above 5 × 10⁵.
- The authors concede "nothing is certified at n = 2000" and that the bound "holds on an event of unquantified probability".
- Corollary 2.2 is titled "why a structure term". It asks for w ≈ 5.8 against the 0.5 used. What the term repaired empirically is "the case that falls under neither channel".
- The penalty depends on the computer-algebra representation ("2 − x counts five, not three"). That matters exactly for the same-p near-duplicates it is meant to break.
- w and τ were tuned on the designs.

The acknowledgement is candid but not sufficient. A four-page bound that certifies nothing should not be a headline theorem, and the introduction's "It indicates the direction of the structure term" overclaims.

Fix: cut Theorem 2 to a short remark or the appendix. Motivate the per-node term as a code length or prior over trees, with an oracle inequality in the Barron–Cover / Barron–Birgé–Massart tradition. Define ℓ_s on one canonical representation and report sensitivity to it.

### M4. The verdict "identified" has no statistical guarantee, and the paper's evidence shows it is unreliable (must fix)

Proposition 5 covers the true tree. It says nothing about the verdict. Evidence from the paper:

- montecarlo.tex: the form is right in 77% of "identified" runs, 3 of 52 for the kink law and 0 of 34 for 2log(1+1.5x).
- 41 of the 234 runs with no true candidate were reported identified.
- applications.tex: "it held in two cases of four" on the hold-out half.
- Calibrated simulation: "identified" was attached to a formula without the kink in 8 runs of 20.
- The headline ENIGH verdict "rests on a difference of half a point in the criterion and on the choice of ln n".

There is also a structural flaw. The distance check uses one point per tree (the S-minimising fit), not the tree's whole AR set. Under weak identification of constants, a covered true tree can have its S-minimiser near f̂ while f₀ is far. The trimmed distance drops the 5% largest differences, which is where forms differ.

Fix: define the verdict through the robust set of functions, G_α restricted to the candidates: sup over all (s, θ) with AR_s(θ) ≤ χ²_K of d(f_s(·;θ), f̂) ≤ τ. Then prove limsup P(s₀ ∈ Ŝ, verdict identified, d(f₀, f̂) > τ) ≤ α; this follows from Proposition 5(a). Rename the verdict (for example "non-rejected candidates agree"). State that it is uninformative about the form.

### M5. Proposition 5's nominal coverage is not that of the implemented test, and the test has little power (must fix the statement; power would be nice)

- appendix-proofs.tex admits the winsorized weight makes "a nominal 5% test reject the truth about 9–16% of the time" under t₃ errors.
- Envelope condition (E) is extra.
- The numerical infimum can exceed AR(θ₀), which breaks the inclusion the proof uses.
- The reported 98.8% coverage comes from the conservative χ²_K projection, which masks these distortions.
- The alternative χ²_{K−p} over-rejects in the paper's own calibrated simulation (6.2–7.6%) and is invalid without identification.
- With K ≈ n^{1/3} the S test is weak. The result is 17 of 21 FES runs "weak", and 64% of weakly-flagged ladder runs having the right form.

The main text says "at the nominal level"; it should say "asymptotically at least 1 − α for the unguarded statistic, K fixed, i.i.d.". Consider subvector or conditional procedures, and a principled K.

### M6. The applications are in the misspecified regime, where the theory is nearly silent (must fix)

- Twelve of 24 ENIGH runs reject the selected formula; at n = 32,007 with K = 32 any short formula will be rejected.
- Under misspecification BIC parsimony is asymptotically irrelevant: n(Q*_s − Q*_{s'}) dominates. The pseudo-true formula depends on basis and weight (Theorem 3(a), Hall–Inoue).
- implementation.tex says the formula "should then be reported across bases and weights", then "a comparison across bases is not reported".
- Survey weights and stratification are ignored. Categories with 39–59% zeros are fitted with an additive-error model.
- The hold-out correction Ω_B + G_B V_A G_B′ uses a Jacobian and Wald variance for a kink parameter, which theory.tex says (A4)(b) "excludes".
- All quoted intervals are same-sample and "not corrected for the selection".

Fix: report across bases, K and weights. Use misspecification-robust variances. Compare candidates with Rivers–Vuong / Shi-type tests rather than J + BIC. Present the applications as illustrations, or apply split-sample inference throughout.

### M7. The paper's own evaluation undercuts its motivation (must fix by repositioning and re-evaluating)

- components.tex, Section 6.10: "A menu alone does better than the method on the laws of the menu" (74% against 61%; 91% against 50% under the weak instrument).
- "The plain front with the templates does better than the four sources pooled" (61% against 53%).
- The search's net contribution is 123 of 360 held-out runs. Of these, 89 are 3 − 1.2/x, a form that a library containing 1/x already spans; that leaves 34 runs for one law.
- The method as fixed is therefore dominated by a simpler one "found on the evaluation runs", which "needs runs of its own".

Other weaknesses of the evaluation:

- 630 of the 900 main-grid runs reuse development searches.
- The four held-out laws were hand-picked.
- One n. Errors are homoskedastic in D1–D5.
- Many cells have 12 or 20 seeds.
- Many post hoc McNemar tests.

The acknowledgement is admirably honest, but a submission cannot evaluate a method the authors say is not the one to use.

Fix: define the final method. Then run a pre-specified evaluation on laws drawn at random from the grammar, including approximately-true laws, at several n and with heteroskedastic errors. The primary baselines should be Andrews–Lu selection over a parametric menu and sparse IV with a rich library.

### M8. Overclaims in the introduction and abstract relative to the body (must fix)

- introduction.tex: "This paper fills that gap". Given M7, this is not supported.
- "Distilling a sieve-2SLS curve… gives candidates that select even better". Section 6.10 retracts this: "The distilled front and the library path therefore lower recovery".
- "The expensive alternative… buys nothing that scoring does not". Under simultaneity the plain front contains the truth in 25% of runs against 44–48% for IV-based fronts (Section 6.3), and the one-step search was only tried at the base budget.
- "its list of candidate formulas usually contains the true form". This holds for log and power laws only.
- "a version of it… converges to any Lipschitz law". Theorem 3(b) concerns an estimator that is not implemented. It needs a global minimiser over all trees, a Lipschitz constraint, compact support and identity weight. (S5) is verified only for the restricted operator sets of Lemma 4, not for pow/exp/÷.

Fix: say so in the introduction, or demote Theorem 3(b) and Lemma 4 to the appendix.

### M9. Inference after selection (must fix the claim; the extension would be nice)

Theorem 1(iii) is an oracle-property statement conditional on consistent selection. The Monte Carlo has the right form in 53% of runs. (A4)(b) excludes max/min trees, which include the ENIGH headline formula and the kink law.

A stronger and more honest result is available from the same split: conditional on ŝ, B-sample inference on the pseudo-true parameter with a misspecification-robust variance, with no selection consistency needed.

### M10. Internal inconsistencies (must fix)

- components.tex, end of Section 6.4: "the two experiments… were not rerun: they select with the two-step statistic". This contradicts Section 6.1 ("They were run again… given to both rules") and Table experiments. The same stale wording is in implementation.tex ("which selected with that statistic and without the structure term") and appendix-proofs.tex ("that the experiments of Sections… use").
- components.tex: "The searches are stochastic and unseeded". main.tex Replication lists "the seeds", and cells are described by seeds.
- The operator set in model.tex has no min, but ENIGH selects "min(0.134, …)" and (A4) mentions "a max or a min".
- applications.tex: the quadratic and Working–Leser statistics are 54.2 / 70.5 in Section 7.2 and 53.2 / 70.4 ("J statistic… on the data") in Section 7.3, with no explanation.
- The "hyperbola" template is undefined, while the inverse law is said to have no template.
- limits.tex recommends pooling-style generation, after Section 6.10 showed pooling loses.

## 3. Minor concerns

- The abstract is about 550 words; journals allow 100–150.
- The paper reads as a lab notebook ("old rule / final rule", "first run / second run"). Restructure around one method.
- Notation collisions: θ̂ and θ̃ swap roles between eqs. (pilot), (two-step) and Theorem 1(iii). δ_s is defined with T and then with Π_K T. J is both a statistic and the number of support points. π, κ, σ, M, s, h and F each have two or three meanings.
- The first-stage F of log X is not an identification-strength measure for a nonlinear moment model, and is not robust. D8 has zero linear first stage by design.
- The pseudo-inverse gap in Proposition 1.2 closes easily: ĝ(s,θ) always lies in the range of Ω̂_s(θ), so g′Ω⁺g ≥ ‖g‖²/λ_max still holds.
- Proposition 5(b) and Proposition 4(a) are one-line corollaries. "Conjecture 4(c)" comes with a proof under its hypothesis; call it a conditional proposition.
- The recovery metric has a tolerance artefact (footnote in montecarlo.tex). Wilson intervals are "in the repository's summaries" and should be in the tables.
- τ = 0.2, w = 0.5 and c_n are tuning constants with no guidance beyond the designs.
- Orange juice: the cost instrument is "recovered from the price and the retailer's margin"; discuss exclusion and measurement.
- ENIGH: households without wage income are dropped; discuss selection.
- Lean and AI statements: "machine-checked… entering as named hypotheses" verifies algebra, not the theorems. The acknowledgement says the AI "derived and checked the proofs". The author must be able to certify them; I could not find an error, but this needs independent human verification.

## 4. Missing literature

These are from memory; check details before citing.

- **Identification-robust GMM and diagnostics:** I. Andrews (2018, two-step identification-robust confidence sets, the closest precedent for a robust/non-robust verdict); Andrews–Mikusheva (2016); Guggenberger–Smith (2005); Guggenberger–Kleibergen–Mavroeidis(–Chen) on subvector AR; Chaudhuri–Zivot (2011); Dufour (1997); Wright (2003); Inoue–Rossi (2011); Antoine–Renault (2009); Montiel Olea–Pflueger (2013); Andrews–Stock–Sun (2019).
- **Many or growing moments:** Donald–Newey (2001); Han–Phillips (2006); Newey–Windmeijer (2009); Anatolyev–Gospodinov (2011); Mikusheva–Sun (2022); Jun–Pinkse (2012).
- **Partial identification** (the "weakly identified" set is a criterion-based confidence set): Chernozhukov–Hong–Tamer (2007); Romano–Shaikh; Santos (2012); Chen–Christensen–Tamer (2018).
- **NPIV inference and parametric-versus-nonparametric:** Horowitz (2011, Econometrica); Chen–Pouzo (2015); Freyberger (2017); Breunig (2015); Chernozhukov–Newey–Santos.
- **Specification tests with endogeneity:** Tripathi–Kitamura (2003); Delgado–Domínguez–Lavergne (2006); Lavergne–Patilea; Antoine–Lavergne (2014).
- **Selection, non-nested and misspecified models:** Sin–White (1996); Smith (1992); Kitamura; Godfrey (1983); MacKinnon–White–Davidson (1983); Liao (2013); Cheng–Liao (2015); DiTraglia (2016); Barron–Cover (1991); Barron–Birgé–Massart (1999); Yang (2005).
- **Post-selection:** Pötscher (1991); Fithian–Sun–Taylor (2014); Rinaldo–Wasserman–G'Sell (2019); Andrews–Kitagawa–McCloskey (inference on winners); McCloskey.
- **Unidentified kink or threshold under the null:** Davies (1977, 1987); Andrews–Ploberger (1994); B. Hansen (1996; 2017, regression kink).
- **Engel curves:** Hausman–Newey–Powell (1995); Lewbel (1991); Blundell–Browning–Crawford (2003).
- **Symbolic regression limits:** Virgolin–Pissis (NP-hardness); Fajardo-Fontiveros et al. (2023, learnability limits under noise); SRBench (in the bibliography but apparently uncited).

## 5. Recommendation

**Reject at Econometrica level; at best major revision at Journal of Econometrics level.**

The proofs are correct, but the theoretical content is standard (Andrews–Lu and Stock–Wright on a finite list) or vacuous (Theorem 2). No result covers the implemented procedure. The diagnostic's positive verdict has no guarantee, and the paper's own evaluation shows the method is dominated by a simpler alternative on menu laws and fails on half the held-out laws. The candour is a strength, but it documents the gaps rather than closing them.

The three changes that would most raise the recommendation:

1. **Theory for the actual procedure, with bite.** Selection and S-set coverage with K_n → ∞, the estimated pilot weight and cluster sampling, plus a local-asymptotic treatment of near-duplicates and of over-parameterized trees with unidentified constants. Drop or demote Theorem 2 and Corollary 2.2.
2. **A verdict with a provable error rate.** Use the functional robust set as in M4, a statement that survives misspecification, and a more powerful test than projected χ²_K.
3. **A fixed final method and a clean, pre-specified evaluation.** Use randomly generated and approximately-true laws, several n, heteroskedastic and clustered errors, against menu-plus-MMSC and rich-library sparse IV. Rewrite the paper around that method with a 150-word abstract, and treat the applications as illustrations with basis and weight robustness and split-sample inference.
