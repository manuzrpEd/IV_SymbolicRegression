# Response to the third round of reports

The three reports of round 3 (`round3/grok.md`, `round3/gemini.md`, `round3/chatgpt.md`) all recommend a major
revision, and none alleges a wrong number. They ask for the same four things. This file says what was done about
each, then goes through the major concerns one by one, and ends with what was not done. Section and table numbers
are those of the revised paper (`paper/main.pdf`, 69 pages) and its supplement (numbers with an S, 73 pages).

## What changed, in four points

1. **A fifth evaluation on new laws, specified before its data (Section 8).** Thirty-two laws outside the formula
   class, drawn from a seeded generator without screening, eight from each of four families of which three are new;
   seven cells, of which three had not been used for the check; 1,420 searches. The method, the reduced-form check
   and its threshold were not changed. The specification, with seven expectations, was committed before the first
   search. **Both primary expectations failed, and the paper says so in the abstract.** The amended verdict went
   with a function within 0.2 standard deviations of the law in 301 of 347 runs (87%, at least 90% expected), and
   for the average law in 72% of the runs in which it was given (at least 85% expected). The report alone had 420 of
   637 (66%). Twenty-one of the 46 wrong verdicts are on one law, a local oscillation that neither the instruments
   nor the splines of the check resolve. The amended verdict is given in 31% of runs. The paper now calls the check
   a screen and not a guarantee, and no longer says "about 19 times in 20" without the qualifier "on these twelve
   laws".
2. **Stronger baselines, carried through the new evaluation (Section 8.3, Table 13).** A penalized sieve, kernel IV
   and a control-function spline regression, beside the cross-validated sieve, in the sample, on a fresh sample and
   for the derivative, by run and by law, with medians, 90th percentiles and paired differences. The formula is on
   a par with the two sieves at n = 2,000 (closer than the cross-validated sieve in 463 of 960 runs, than the
   penalized sieve in 442), worse than both at n = 8,000 (46 and 53 of 160), better than kernel IV with its default
   tuning (797 of 960), and far worse than the control-function regression where that regression's assumption holds
   (closer in 5 of 640 runs at n = 2,000). The paper says that a user who is prepared to assume the control-function
   condition should use that regression as the estimate.
3. **The claim narrowed.** The abstract, the introduction and the conclusion present the procedure as a parsimonious
   IV point estimate of a structural function with a heuristic screen. The counts in the abstract are outcomes
   named in the specifications, with their denominators labelled; the pooled sums across evaluations (148 of 154, 6
   in 154, 72 in 297) are gone from the abstract and the introduction, and where a pooled count remains in the body
   it is labelled as a sum made after the results.
4. **An applied use of the output (Section 9.3, Table 16).** For food at home on the Mexican survey: the budget
   share and the expenditure elasticity at quartiles of expenditure, for the selected formula, as a range over every
   form that the data do not reject, and for the Working-Leser line, the quadratic and the sieve; with the survey's
   expansion factors in the moments; and within three household compositions. The level is determined to about
   0.02, the elasticity at the median to a range of 0.07 to 0.18 in the two larger compositions, and the curvature
   is not determined. The exercise is not pre-specified and is labelled as such.

Two companion studies were specified with the fifth evaluation. The **size study** (Section 8.5, Table 14) gives
the rejection rate of the true form by the report's statistic, apart from any search, with each guard removed, in
eight designs (heavy tails, heteroskedasticity, a weak instrument, two sample sizes; 16,000 samples). The
**sensitivity study** (Section S8.3, Table S11) rescoring 320 runs with K, w and C changed one at a time.

## Concern by concern

### ChatGPT

- **M1 (the guarantee is not for the implemented diagnostic; calibrate the guarded statistic; vary the guards
  separately).** Done as a size study, Section 8.5 and Table 14: fixed true form, no candidate generation, four
  variants (both guards, each alone, neither), eight designs. At the true constants the statistic as run rejects in
  4.4% to 5.0% of samples in D1, D2 and the weak-instrument design, with or without the guards; the envelope changes
  no rate by more than 0.1 points; the cap raises the rate to 7.4% (from 3.6%) under the heteroskedastic error, to
  6.0% (from 5.6%) under nonlinear confounding and to 6.6% (from 5.2%) with heavy tails at n = 8,000. Minimized over
  the constants, as the report uses it, the statistic leaves the true form out in 0.9% to 3.8% of samples. Not done:
  oracle starts and a more exhaustive minimization; a separate unguarded confidence set reported beside the guarded
  one in every run.
- **M2 (concordance compares representative fits).** The wording was changed after round 3 (the verdict is
  described as agreement among representative fits). New here: the stricter verdict over the whole accepted set was
  evaluated prospectively in the fifth evaluation (Section 8.2): positive in 291 runs, 208 of them within 0.2 (71%);
  with the check 174, 156 within 0.2 (90%).
- **M3 (blind space of the check).** The population target and the null space of the check were stated after round
  3 (Section S1.9). The fifth evaluation now contains the case the referee describes: a local oscillation that the
  spline of the check does not span, on which all 21 amended positive verdicts are wrong (Sections 8.2 and S8.1).
  The paper states that no bound relates the deviation to the error. Not done: designs built to produce
  cancellation under a failed condition; cross-fitting; other nuisance dimensions.
- **M4 (the 96% headline).** The fifth evaluation is the test asked for: a larger independent set of laws and
  confounding mechanisms, the full verdict-by-error table with abstention (Table 12), results at 0.1 and 0.2, by
  cell, by family and by law (Tables 11 and S10), a macro-average over laws (72%), and an interval from resampling
  laws (72% to 96%). The headline is now 87%, with both failed expectations stated.
- **M5 (candidate generation).** The four candidate sets were compared on the new laws in two cells (Sections 8.4
  and S8.2), with the best-in-set error: the pool of four sources is slightly better than the method's set outside
  the class (median 0.175 against 0.191), and the best candidate of the method's set is within 0.2 in 673 of 1,120
  runs against 566 for the selection. Not done: an IV-targeted search under a matched budget; a best-in-grammar
  benchmark.
- **M6 (the law with a pole), M7 (statements of the theory).** Addressed in the wording revision that preceded this
  round's computations (commit history of 8 December); unchanged since.
- **M8 (baselines).** See point 2. The paper no longer uses "parity" as equivalence: it reports counts, medians,
  upper quantiles and paired differences, and says that a p-value above 0.05 is not evidence of equivalence.
- **M9 (the application).** See point 4. The exclusion restriction is still untested and the paper says so.
- **M10 (dependence; discrete instruments).** The sentence that a serial-dependence-robust weight "would weaken the
  tests further" is withdrawn: the paper says that it was not computed and that the direction is not known. For the
  schooling illustration the paper now states that in the reported run no candidate has more than three constants
  against four moment conditions, so the cap of K - 1 would exclude nothing, and that the profile has no causal
  reading over the range of schooling. Not done: a HAC covariance for the orange-juice illustration; the cap
  enforced in the code.
- **M11 (uncertainty).** The contribution is narrowed to point estimation and screening, as the report allows. The
  application shows that the bootstrap interval of the selected formula is narrower than the range over the accepted
  forms in three of six cells and that other estimators fall inside it in 9 of 24 cases, and the protocol asks for
  the range to be reported. No band for the function is offered.
- **M12 (replication).** The repository keeps the front of every search, every candidate fit with its score, and
  scripts that rebuild every table from the records; the replication guide lists what was frozen at which commit
  and which trial runs were excluded. A second search per run was assessed prospectively in the fifth evaluation
  (Section 8.4: same form in 37% of pairs, functions within 0.1 in 64%, same amended verdict in 92%). Not done: a
  frozen archive with a DOI (the author posts to Zenodo himself); a deterministic mode used in the evaluations.
- **Minor.** m2: denominators in the abstract are labelled, with the number of laws. m9: medians, 90th percentiles
  and paired differences are reported. m10: the sign tests are labelled descriptive. m4: unchanged where the
  supplement already says "pilot-weight statistic".
- **Literature.** Added and used: Imbens and Newey (2009), for the control variable in the design with a
  heteroskedastic first stage; Blundell and Powell (2003); Deaton and Muellbauer (1980). Banks, Blundell and Lewbel
  (1997), Andrews and Cheng (2012) and Mikusheva and Sun (2022) were already cited.

### Grok

- **M1 (the theory is conditional on coverage).** The abstract keeps one sentence of theory, with its condition,
  and now opens the description of the result with "a parsimonious point estimate ... with a heuristic screen, and
  not a way to discover the functional form".
- **M2 (the check was chosen on data already seen).** The check, its spline dimensions and the threshold of 0.10
  were committed before the third evaluation and were not changed for the fourth or the fifth; the abstract says so.
  The fifth evaluation reports the outcome separately where the control-function condition holds (256 of 300
  amended verdicts right) and where it fails (45 of 47, with 81 right verdicts withheld).
- **M3 (post hoc numbers in the abstract).** See point 3.
- **M4 (modern baselines).** Kernel IV is carried through the fifth evaluation. DeepIV and adversarial estimators
  are not, and the conclusion says so.
- **M5 (applications).** See point 4.
- **M6 (sensitivity to tuning constants).** Section S8.3, Table S11: K at 7 and 26, w at 0, 0.25 and 1, C at 5 and
  20, on 320 runs of the fifth evaluation. Aggregates are stable (median error 0.186 to 0.203; 88% to 89% of
  amended verdicts within 0.2 in every variant); the selection in a given run is less so (the selected function
  moves by more than 0.1 in 8 to 52 of 320 runs). Not varied: the pilot-sieve grid, the trimming, the cap.

### Gemini

- **M1 (pooled counts not flagged).** The cross-evaluation sums are removed from the abstract and the introduction,
  and labelled where they remain.
- **M2 (gap between theory, implementation and evaluations).** The size study measures the guarded test at the true
  form; the sensitivity study varies three constants; Table 1 is unchanged.
- **M3 (clustering by law; baselines).** Law-level summaries are primary outcome P2 of the fifth evaluation and
  appear in every comparison; baselines as in point 2.
- **M4 (the application).** Composition is now handled by running the procedure within three compositions, with and
  without weights (Section 9.3).
- **M5 (unseeded search).** The conclusion now states that repeating the search is not optional, with the figures
  of the fifth evaluation's second search, and that the search library's seeded single-threaded mode makes one
  search repeatable without removing the dependence.

## What the new evidence did to the paper's claims

It weakened them. The amended verdict is right less often on new kinds of laws than on the twelve it had been
tested on; the formula is not more accurate than a sieve outside the class and is less accurate at the larger
sample; and a control-function regression is much more accurate where its assumption holds. The paper reports each
of these as a result.
