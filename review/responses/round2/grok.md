<write_file>
<file_path>/home/workdir/artifacts/grok.md</file_path>
<content>
# Referee Report

**Paper:** Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity  
**Anonymous (review copy), 7 December 2026**

## 1. Summary of the claims

The paper proposes a procedure that generates candidate formulas via squared-error symbolic regression plus a fixed menu of textbook shapes, refits their constants by GMM on sieve instruments, selects one by an Andrews–Lu-style GMM criterion (Hansen’s J plus BIC per constant plus a per-node penalty), and reports an Anderson–Rubin-based “formula confidence set” together with a ternary verdict (“concordant” / “discordant” / “rejected”). It claims that, when a true form is among the candidates and the function is identified within that form, selection is consistent for a minimal true form and the positive verdict controls the probability that the selected function is farther than a fixed threshold from the structural function. A pre-specified Monte Carlo with short-formula laws shows that the selected formula is closer to the law than a cross-validated sieve IV estimator in 73 % of one-regressor runs and that a “concordant” verdict is associated with errors below 0.2 sd in 95 % of those runs; form recovery itself is only 37 % overall and essentially zero on randomly drawn laws. Applications to Engel curves illustrate that two candidate sets can return formulas of opposite curvature that are each reported as “concordant” within their own set, while the functions remain close over the bulk of the sample.

## 2. MAJOR concerns

**M1.** The central theoretical guarantee for the report (Proposition 2(d) and the associated claim in the abstract and Introduction) is a bound on a joint event that requires a true form to be among the candidates. In the evaluation this event fails in 131 of the 371 “concordant” runs (35 %). The paper repeatedly states the bound as though it underwrites the empirical reliability of the positive verdict (abstract: “when the report says that the candidates agree, the formula is within 0.1 \ldots in 79 % \ldots and within 0.2 in 95 %”; Introduction, p. 3: “the 95 % is a frequency \ldots and not a guarantee”).  
*Location:* Abstract; Section 3.4, Proposition 2(d); Section 5.3, Table 6 and surrounding text.  
*Why a problem:* The proposition supplies no control once coverage fails; the 95 % figure is therefore an in-sample frequency under a mix of designs in which a true form is present in only 65 % of the concordant runs. Presenting it as evidence that the report “works” is over-claiming.  
*Required change:* Either (i) restrict all claims about the report’s reliability to the subset of runs in which a candidate has the true form, or (ii) supply a different theoretical statement that covers the misspecified case, or (iii) clearly label the 95 % as a simulation frequency under partial coverage and remove language that treats it as a consequence of Proposition 2.

**M2.** The Monte Carlo is confined to laws that are themselves short formulas from the search grammar (or textbook templates). Every evaluation cell is therefore well-specified for the formula class; the cost of the hard restriction to bounded-size, bounded-constant formulas is never measured.  
*Location:* Section 5.1 (“What the design does not cover”); Tables 3–9; abstract claim that the selected formula is “closer \ldots than a cross-validated sieve IV estimate in 73 %”.  
*Why a problem:* The comparison with sieve IV is conducted exclusively on the ground where a formula *can* be exactly right. The paper’s main selling point—a parsimonious formula that estimates the structural function—is therefore evaluated only under conditions that favour it. Nothing is shown about performance when the law lies outside FL.  
*Required change:* Add at least one design whose structural function is deliberately outside the formula class (e.g., a high-frequency or high-dimensional function, or a non-separable model) and report the relative performance of the selected formula versus the sieve estimator under that misspecification. Absent such evidence the 73 % claim must be qualified as holding only inside the class.

**M3.** Coverage of a true form is only 57 % overall and 6 % on the twelve randomly drawn laws (Table 8). Recovery of the form is therefore almost entirely a search-coverage problem, not a statistical-selection problem. The paper nevertheless presents the procedure as a method for obtaining structural formulas and measures “form recovery” as a primary outcome.  
*Location:* Abstract (“Its form is that of the law in 37 % of runs \ldots in 6 % for laws drawn at random”); Section 5.4, Tables 7–9.  
*Why a problem:* On the very designs that most resemble the claimed use-case (unknown functional form), the search almost never proposes the true form. The statistical theory (Theorem 1) is then irrelevant because its premise fails. Calling the selected expression “the formula” of the structural function is misleading when the true form is absent.  
*Required change:* Either strengthen the generators so that coverage on random laws exceeds, say, 50 %, or relegate form recovery to a secondary diagnostic and re-centre the paper’s claims on function estimation under the report’s verdict. The abstract and introduction must stop treating 37 % form recovery as a positive result.

**M4.** The pilot-weight statistic used by the method (equation (5)) is covered by Proposition 1 only under an eigenvalue condition that the paper explicitly does not verify for the spline pilot that is actually computed (Table 1; Section 3.3). The supplement (S5.4) reports that the weight is “far from its limit at n = 2000”.  
*Location:* Proposition 1; Table 1; Section 3.3 remarks; Supplement S5.4.  
*Why a problem:* The consistency claim for the procedure that is *run* therefore rests on an unverified regularity condition. The idealised theory does not apply to the implemented estimator.  
*Required change:* Either verify the eigenvalue bounds for the particular pilot used, or replace the pilot weight by a weight whose properties are known (e.g., the two-step weight of Proposition S1, or a fixed 2SLS weight), or weaken the claims of Proposition 1 to match what is actually proved.

**M5.** In the Mexican Engel-curve application the two candidate sets return formulas of opposite curvature for food-at-home, each declared “concordant” within its own set, while the functions differ by at most 0.05 in share over the bulk of the sample. The paper correctly refrains from declaring either formula a finding, yet still presents the exercise as an illustration of what the procedure “delivers”.  
*Location:* Abstract; Section 6; Supplement S6.2, Tables S17–S18 and Figure S3.  
*Why a problem:* The report’s positive verdict is relative to the candidate set. Different generators produce different “concordant” formulas. A user who sees only one run has no way of knowing that another equally legitimate candidate set would have produced the opposite curvature. The application therefore demonstrates the fragility of the report rather than its usefulness.  
*Required change:* Either (i) require the report to be computed for every generator that is considered “reasonable” and to report only those features that survive across generators, or (ii) drop the claim that the procedure supplies a usable formula and treat the application strictly as a demonstration that the data cannot distinguish the two shapes.

**M6.** The evaluation script, laws, outcomes and the rule that names the primary candidate set were committed before the searches, which is admirable. However, several key numbers that appear in the abstract and introduction (the 0.2 column of Table 6, the decomposition of recovery into coverage \times selection rates, the comparison with first-stage F, the scoring of the search’s own pick, the untrimmed-verdict counts, the report for the larger pool, the two bands) were added *after* the results were seen.  
*Location:* Section 5.1 (“Added after the results were seen”); abstract and Introduction statements that rely on those numbers.  
*Why a problem:* The abstract and the opening claims therefore mix pre-specified and post-hoc quantities without a clear demarcation. A reader cannot tell which frequencies were the original design targets and which were chosen because they looked favourable.  
*Required change:* Move every post-hoc number out of the abstract and the first three pages; confine them to a clearly labelled “additional analyses” subsection. The abstract should report only the pre-specified primary outcomes.

## 3. MINOR concerns

**m1.** The structure-term weight w = 0.5 was tuned on the development experiments and is retained even though a post-hoc recount shows that w = 0 recovers the form slightly more often on the confirmatory runs. The sensitivity analysis is relegated to a parenthetical remark in Section 4.  

**m2.** The report’s distance is trimmed at the 5 % most discrepant observations. The theoretical guarantee then becomes a statement about a weaker (and non-standard) distance. Lemma 3 is correct but the paper never discusses how a user should interpret a “concordant” verdict when the largest discrepancies have been discarded.  

**m3.** Standard errors computed as if the selected form were true cover the law in only 46–58 % of runs (Table 10). The paper correctly refuses to report them in the applications, yet still discusses them at length; the discussion could be shortened.  

**m4.** The search is stochastic. On 152 runs searched four times the selected form coincides in only 51 % of runs (32 % on random laws). The paper reports the fact but does not propose any practical remedy (ensemble, multiple restarts with consensus, etc.).  

**m5.** Discrete instruments are treated only in the supplement (Proposition S2). The main text never warns the user that a discrete instrument with J support points can make any formula with ≥ J constants exactly satisfy the moments.  

**m6.** The applications use clustered standard errors and tests, while the theory assumes independent observations. The discrepancy is acknowledged in Table 1 but never quantified.  

**m7.** The constant bound C = 10 and the maximal formula size L = 15 are hard-wired. Sensitivity to these tuning parameters is never reported in the confirmatory evaluation.  

## 4. Missing literature

- Uniform inference after model selection for GMM / moment models (e.g., the post-selection literature of Leeb–Pötscher, Berk et al., and the more recent hybrid methods of Andrews, Kitagawa & McCloskey). The paper cites the classic impossibility results but does not engage with the constructive literature that would be the natural next step once a form has been selected.  
- Recent work on specification testing of parametric IV models against nonparametric alternatives with data-driven instruments or continuum of moments (Bierens, Horowitz, Tripathi–Kitamura, Santos, Breunig–Chen). The S statistic used here is a fixed-K test; the paper never explains why a more powerful consistent test was not considered for the report.  
- The growing literature on “interpretable” machine-learning methods for causal effects under endogeneity (e.g., causal forests with instrumental variables, deep IV with attention mechanisms that produce local linear approximations). A comparison, even qualitative, would clarify what is gained by insisting on a closed-form formula.  
- Results on the impossibility of distinguishing certain pairs of formulas at a given noise level (already cited for ordinary SR) should be linked more explicitly to the local-to-zero analysis of Proposition 3; the connection is present but under-developed.

## 5. Recommendation

**Major revision.**

The three changes that would most improve the paper are:

1. Recast the claims about the report so that they match exactly what Proposition 2(d) delivers (joint event under coverage) and move every post-hoc frequency out of the abstract and introduction.  
2. Add at least one Monte Carlo design in which the structural function lies outside the formula class, and report the relative performance of the selected formula versus the sieve estimator under that misspecification.  
3. Either improve the candidate generators until coverage on randomly drawn laws is materially higher, or demote form recovery from a primary claimed contribution and centre the paper on function estimation under the identification report.

Until these three points are addressed the paper over-claims both its theoretical guarantees and the practical usefulness of the formulas it returns.
</content>
</write_file>