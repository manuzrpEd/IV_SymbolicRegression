# Referee Report

**Manuscript:** Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity  
**Journal type:** Applied / computational econometrics (e.g., Journal of Applied Econometrics, Econometrics Journal, Computational Economics)

## 1. Summary of the claims (5 lines)

The paper proposes scoring candidate formulas (from squared-error symbolic regression plus 11 textbook templates) by a shared-weight GMM criterion under the conditional moment restriction \(E[y-f(X)|Z]=0\), selecting one by a BIC-style GMM model-selection criterion (Andrews–Lu plus a node penalty), and issuing a report based on Anderson–Rubin \(S\)-statistics that declares the selected formula “concordant” when other non-rejected forms lie within 0.2 sd of it as a function. Five pre-specified simulations claim that, when the true law is a short formula, the selected formula is closer to the law than a cross-validated sieve IV estimator in 505/688 one-regressor runs and that a positive report verdict is associated with small error; when the law lies outside the formula class the method is at best on a par with the sieve and often worse, a control-function check reduces false positives but withholds many true positives, and form recovery is rare. The procedure is presented not as a method for discovering functional form but as a parsimonious IV point estimate of the structural function accompanied by a heuristic screen. An application to Mexican Engel curves illustrates that different candidate sets can select opposite curvature while the share and elasticity at the median are more tightly determined across non-rejected forms.

## 2. MAJOR concerns

**M1.** Over-claim of practical usefulness relative to the evidence on laws outside the class.  
Location: Abstract (“the formula is on a par with the sieve at \(n=2{,}000\) \ldots and worse at \(n=8{,}000\)”); Introduction (“no detectable advantage”); Section 8 / Tables 11–13.  
Why it is a problem: On 32 new laws outside the class the selected formula is closer than the cross-validated sieve in only 463/960 runs at \(n=2{,}000\) and 46/160 at \(n=8{,}000\); the control-function spline (when its assumption holds) is substantially more accurate; the amended positive verdict is issued in only 31 % of runs and its conditional accuracy falls short of the pre-specified targets (87 % vs expected \(\ge 90\) % overall; mean-by-law 72 % vs expected \(\ge 85\) %). The paper correctly notes these facts yet still frames the method as delivering “a parsimonious point estimate \ldots with a heuristic screen” that applied researchers should use. That framing is not supported once the law is not known a priori to be a short formula.  
Required change: Explicitly restrict the recommended use-case to settings in which the researcher is willing to assume the structural function is well approximated by a short formula from the given operator set, or provide a clear decision rule (based on the report + check) that an applied user can apply without knowing the truth. Soften the abstract and introduction accordingly.

**M2.** The reduced-form check relies on a control-function condition that is stronger than the maintained moment restriction and fails in several designs the paper itself studies.  
Location: Section 7.1 (definition of the check and condition (10)); Tables 9–12.  
Why it is a problem: Condition (10) holds in D1/D9 but fails under heteroskedastic structural error and under the heteroskedastic first stage of D2. When it fails the check withholds a large fraction of the correct positive verdicts (e.g., 26 of 33 right verdicts under heteroskedasticity in the third evaluation; 19 of 26 in the fourth). The paper acknowledges the cost but still presents the amended verdict as the main reporting device. No theoretical guarantee is given for the check; it is purely heuristic.  
Required change: Either (a) make the check optional and report both the plain AR report and the checked version side-by-side in all tables, or (b) restrict the claim of reliability of the positive verdict to designs in which the control-function condition is credible, and quantify the power loss under realistic violations more systematically.

**M3.** Internal inconsistency / post-hoc counts presented as primary evidence.  
Location: Abstract and Introduction (the 0.2-sd counts and the “90 % / 85 % expected” language); Section 5.3; Section 8.4.  
Why it is a problem: Several of the headline accuracy rates at the report’s own threshold of 0.2 (and the by-law averages) were computed after the results had been seen and are explicitly marked as descriptive. The pre-specified primary outcomes used a tighter 0.1 threshold or different denominators. Presenting the more favourable post-hoc numbers in the abstract and opening paragraphs creates a mismatch with the pre-specification discipline the paper otherwise emphasises.  
Required change: Move all post-hoc counts out of the abstract and introduction; keep only the pre-specified primary outcomes there. State clearly in the text which numbers were fixed before any search was run.

**M4.** Coverage of a true form is an event the theory requires but the method does not deliver with high probability.  
Location: Theorem 1 and Proposition 3 (both conditional on a true / minimal true form being among the candidates); Section 5.4 (true form among candidates in only 57 % of confirmatory runs; recovered in 37 %); Section 6 (0 % recovery on 30 new random laws inside the class).  
Why it is a problem: The consistency and the report’s guarantee are conditional on an event that occurs in roughly half the runs even when the law is inside the class, and almost never when the law is a random draw from the same grammar. The paper states this limitation, yet the theoretical results are still presented as the main formal support for the procedure.  
Required change: Either provide a result that does not condition on coverage, or move the theory to a clearly labelled “idealised procedure” subsection and relegate the formal statements to the supplement, emphasising that the only reliable claims are the simulation frequencies.

**M5.** Missing or weak baselines for the function estimate when the law is outside the class.  
Location: Sections 6 and 8; Tables 8 and 13.  
Why it is a problem: The only nonparametric IV comparators are a cross-validated sieve, a penalized sieve, and (in the fifth evaluation) kernel IV. Modern machine-learning IV estimators (DeepIV, DeepGMM, etc.) that the introduction itself cites are absent from the main evaluations. The control-function spline dominates when its assumption holds, yet the paper does not explore hybrid procedures that would use a control-function estimate when the check is large.  
Required change: Add at least one contemporary ML-IV estimator to the fifth-evaluation tables (or document why none is feasible). Discuss whether a hybrid that falls back to the control-function regression when the reduced-form deviation exceeds the threshold would dominate the pure formula approach.

**M6.** The Engel-curve application does not resolve the practical question the method is supposed to answer.  
Location: Section 9 / Tables 15–16.  
Why it is a problem: Two different candidate sets produce formulas of opposite curvature for food-at-home, each declared concordant within its own set. The paper correctly reports ranges over non-rejected forms for the share and elasticity at the median, but then offers no guidance on how an applied researcher should choose among those ranges or decide whether the curvature is identified. The illustration therefore shows the ambiguity rather than resolving it.  
Required change: Either (a) pre-commit to a single candidate-generation rule and report only that rule’s output, or (b) treat the multiplicity as the main finding and quantify how much the economic quantities of interest (share, elasticity, curvature) vary across all non-rejected forms under a fixed, pre-specified candidate set.

## 3. MINOR concerns

**m1.** The structure-term weight \(w=0.5\) was tuned on the development pool; a modest sensitivity analysis is relegated to the supplement. A short table in the main text showing recovery rates at \(w\in\{0,0.25,0.5,1\}\) would be useful.

**m2.** The report’s distance trims the 5 % largest differences. The paper shows that without trimming the number of concordant runs falls, but does not show how often the trimmed and untrimmed distances disagree on the ranking of candidates.

**m3.** Sample-splitting is used for post-selection inference in the theory, yet the applications report no such intervals. Either implement the split-sample intervals or remove the theoretical claim from the main text.

**m4.** The maximal formula size (\(L=15\)) and constant bound (\(C=10\)) are fixed without systematic sensitivity checks in the main evaluations.

**m5.** The companion size study of the \(S\)-statistic (Table 14) shows mild over-rejection under heavy tails; this should be mentioned in the main text when the report is introduced.

**m6.** Notation for the pilot weight versus the selection weight is occasionally ambiguous (hats versus tildes).

## 4. Missing literature

- Recent work on causal symbolic regression / invariant causal prediction under interventions (beyond the citations already present).  
- Modern nonparametric IV estimators with data-driven sieve dimensions and uniform bands that could serve as tighter baselines (Chen–Pouzo, Horowitz, etc., already cited but not implemented).  
- Literature on post-selection inference for GMM model selection (beyond the Leeb–Pötscher references).  
- Any systematic comparison with nonlinear two-stage least squares inside a single parametric family (Amemiya), which remains the classical alternative when the researcher is willing to write down a short list of forms.

## 5. Recommendation

**Major revision.**

The paper is not yet a finished, standalone piece of work suitable for an applied/computational econometrics journal. The pre-specification discipline and the honest reporting of failures are strengths, but the central claim—that the procedure supplies a useful parsimonious point estimate plus a reliable screen—holds cleanly only when the structural function is already known to be a short formula from the given operator set. Outside that knife-edge the method is at best competitive with a sieve and the screen’s reliability falls short of the targets the authors themselves set.

The three changes that would most improve the paper are:

1. Restrict the recommended use-case and rewrite the abstract/introduction accordingly (M1).  
2. Make the control-function check optional and report both versions side-by-side, or restrict the reliability claim to designs in which the condition is credible (M2).  
3. Remove post-hoc accuracy counts from the abstract and opening summary; keep only pre-specified primary outcomes (M3).

With those revisions the paper could become a useful cautionary contribution that documents both the promise and the practical limits of symbolic regression under endogeneity. Without them it over-sells a procedure whose performance is highly sensitive to the unknown distance of the true law from the formula class.
