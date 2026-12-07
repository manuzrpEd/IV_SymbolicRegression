# Response to the first round of reports

The three external reports of round 1 (`grok.md`, `gemini.md`, `chatgpt.md`: major revision, major revision, reject)
agree on five points. This file says what was done about each, then goes through the major concerns one by one.
Section and table numbers are those of the rewritten paper (`paper/main.pdf`) and its supplement (numbers with S).

## What changed, in five points

1. **Title and thesis.** The paper no longer presents the procedure as a way to discover structural equations. The
   title is now "Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity" and the paper is
   organised around one distinction: the instruments pin down the function, not the form. The negative result for
   the form (37% overall, 6% for random laws, a menu of templates beating the search on textbook laws) is in the
   abstract and is the subject of a proposition (Proposition 3, near-duplicates).
2. **Theory scoped to what it covers.** Section 3 is titled "Theory for an idealized procedure". Table 1 lists every
   place where the procedure that is run departs from it, with a status (covered, covered under a stated condition,
   not covered). Two results were added for the procedure as run: Proposition 1 (selection consistency for the
   pilot-weight statistic, without a convergent weight and with a descent that need not reach the minimum) and
   Lemma 3 (the trimmed distance of the report satisfies a weaker triangle inequality, which gives the guarantee
   (9)). The finite-sample bound, which the reports found vacuous, is in the supplement and justifies nothing.
3. **The report and the intervals.** "Concordant" is defined as agreement among the candidates the data do not
   reject, and the paper says in every place that it is not a statement about the form. The guarantee is stated as
   a bound on a joint probability. The 95% is given with the pre-specified 79% (threshold 0.1) beside it, with its
   base rates, and with the result of recomputing the verdicts without trimming. No interval is reported for a
   structural function; the coverage experiment (46-58%) is presented as the reason.
4. **New analyses on the 688 evaluation runs** (`experiments/phase13_*`): the three outcomes kept apart (Table 8);
   the formula that symbolic regression picks by fit, scored on the same runs (Table 5: median error 0.43 against
   0.09, the selected formula closer in 97% of runs); a sup-t sieve band at three dimensions (Table 11) and the band
   of the candidates and constants that the data do not reject (Table 12: 93% coverage when a candidate has the true
   form, 46% otherwise); the verdicts recomputed with the untrimmed distance; the report computed for the larger
   candidate set (341 concordant verdicts, 95% within 0.2); form recovery recounted at other weights of the
   structure term; the selected form compared with its own S-minimizing fit; and the searches of 152 runs repeated
   three times (Section 5.7: same form in all four searches in 51% of runs, same verdict in 80%).
5. **Applications as illustrations.** The exclusion restriction is discussed and stated as untested. The main
   application's conclusion is reduced to what survives the checks: the rejection of two textbook forms on the pooled
   sample (not among households without children, and not for the quadratic within household-size groups), and no
   formula. The paper says that two candidate sets return formulas of opposite curvature, each "concordant".

The paper is now a main text of about 50 pages and a supplement of about 50, in place of one file of 87.

## Concern by concern

Status: **done**, **partly** (what remains is said), **acknowledged** (stated as a limit; no new work), or
**not done**.

### Grok

| | Concern | Status | Where |
|---|---|---|---|
| M1 | Fixed-K theory against K of order n^(1/3) | done | Abstract; Section 3 opening; Table 1; Section 3.6. Nothing is claimed for growing K. |
| M2 | "Concordant" and intervals oversold | done | Sections 3.4, 4.4, 5.3, 5.5; "Reading the output" in Section 7. |
| M3 | Recovery driven by templates; "discovery" framing | done | Title; Introduction; Section 5.4 (68% against 62%). |
| M4 | Fragile formulas presented as findings | done | Section 6.2: no formula is a finding; Table 13 marks formulas that fail their own test. |
| M5 | Vacuous bound used to justify the structure weight | done | Bound moved to supplement S2; the reason for the weight is stated as empirical (Section 3.5). |
| M6 | Missing baselines | partly | Symbolic regression's own pick (Table 5); a sup-t band at three dimensions and the band of the formula confidence set (Section 5.6). The data-driven band of Chen, Christensen and Kankanala is not implemented, and the paper says so. |
| m2 | Eigenvalue bounds of the pilot weight | partly | Proposition 1 states the condition; it is not verified for sample-quantile knots (said after the proposition and in Table 1). |
| m3 | S statistic with guards | partly | Appendix A.4: covered in the limit under conditions (E) and (R); at the cap used, the size exceeds the level for heavy tails (stated in Section 3.4 and Table 1); numerical infimum not covered. |
| m5 | Variation across repetitions of the search | done | Section 5.7. |

### Gemini

| | Concern | Status | Where |
|---|---|---|---|
| M1 | "Confirmatory" status against post hoc choices | done | Section 5.1 distinguishes three levels of commitment, with commit hashes; the abstract gives the pre-specified threshold beside the report's. |
| M2 | Numerical and textual discrepancies | done | Every listed item corrected; an independent pass checked every number in the abstract, introduction, evaluation and conclusion against the tables and the run records. |
| M3 | Idealized assumptions against the implementation | done | As Grok M1, M5; Table 1. |
| M4 | "Concordant" misleading; report trimmed and untrimmed | partly | Reframed and defined (Section 3.4); untrimmed verdicts reported (Section 5.3). The word is kept, with its definition. |
| M5 | Baselines; one two-regressor law; no covariates or weights | partly | Band added; templates with a J test in Section 5.4. The other gaps are stated in "What the design does not cover" and in Section 7. |
| M6 | Post-selection intervals valid only if the form is right | done | Sections 4.4 and 5.5. |
| m1 | Unseeded searches | done | Measured in Section 5.7. |

### ChatGPT

| | Concern | Status | Where |
|---|---|---|---|
| M1 | Theory does not cover the implemented procedure | done | By narrowing the claims (Section 3 title, Table 1) and by Proposition 1 for the statistic as computed. |
| M2 | Report not justified for the trimmed, winsorized statistic | done | Lemma 3 and guarantee (9); Appendix A.4 with conditions (E) and (R); the 95% is called a measured frequency, with the joint frequency (5 of 688) that the proposition bounds. |
| M3 | Exclusion restrictions not defended | acknowledged | Section 6.1 names the failure channel; all results are stated as conditional. |
| M4 | Weight ill-conditioned; no sensitivity | partly | Proposition 1 under an eigenvalue condition; supplement S5.4 compares five statistics; Section 4.1 recounts recovery at five weights of the structure term. No regularization sensitivity. |
| M5 | Constants against instrument rank | acknowledged | Section 6.3: the cap of K - 1 constants is not imposed in those runs. |
| M6 | BIC under clustering | acknowledged | Section 4.5: no result covers it; the penalty with the number of clusters is reported for the main application and changes its formula. |
| M7 | Narrow simulation; one search per run | partly | Limits listed in Section 5.1; repeated searches in Section 5.7. No new designs. |
| M8 | No modern conditional-moment benchmarks | not done | Stated in Section 7. Kernel IV and DeepIV appear in the supplement on two designs, untuned. |
| M9 | ENIGH is not a demand system | acknowledged | Section 6.1 says so; zeros, weights and household size are discussed. |
| M10 | Coverage, form and function conflated | done | Section 2.3; Table 8. |

## What a second round should still find

These are known and are stated in the paper as limits, not hidden:

- No design with a law outside the formula class, one sample size, two instrument strengths, Gaussian errors.
- The nonparametric comparison is one sieve estimator and a plain band; no adversarial or kernel benchmark.
- The theory holds K fixed; the guarantee of the report is asymptotic, joint, and conditional on a true form among
  the candidates.
- Proposition 3 is a local model; its link to the experiments is by analogy.
- The contribution is an honest measurement of what the combination delivers, with standard tools. A referee who
  wants a new estimator with a new limit theory will not find one.
