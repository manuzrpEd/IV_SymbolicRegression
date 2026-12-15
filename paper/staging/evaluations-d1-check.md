# Check of `paper/sections/evaluations-d1.tex` against its sources

Every number, count, percentage, ratio and met/not-met claim of the section was compared with the place its `% from`
comment names. Where a comment names `sixth.tex`, the same text is now in `supp-sixth-full.tex` (input by the
supplement); a diff shows the two identical except that the replication subsection was moved, so the numbers are the
same. These were also read: the specifications and summaries `confirmatory.tex`, `second*.tex`, `third*.tex`,
`fourth-results.tex`, `fifth*.tex`, `supp-reanalysis.tex`, `supp-sixth.tex`, `introduction.tex`, `limits.tex` and
`library.tex`, and the generated records `experiments/phase18/expectations.md` and `summary.md` (sixth evaluation)
and `experiments/phase24/expectations.md` and the docstring of `experiments/phase24.py` (the replication).

**Result.** The values are right: every one of the 314 numbers written in digits matches its source, and the
replication table (`tab:sixth-replication`) matches `sixth.tex`, the scoring in `phase24/expectations.md` and the
"known in advance" block of `phase24.py` (lines 57-67) cell for cell. The 13 discrepancies below are about what a
number means: whether an expectation was met, whether an outcome was primary or pre-specified, which cells or
evaluation a number comes from, and three sentences that contradict other sections. They are ordered by how likely a
referee is to be misled; line numbers are those of `evaluations-d1.tex`.

---

## Serious

### 1. Line 152: the replication is said to have met the expectation on the share of right verdicts

**As written:** "The expectation on the share of right amended verdicts outside the class was met in the third
evaluation and in the replication, and not met in the fourth, by one run, in the fifth and in the sixth."

**Sources:**
- `experiments/phase24/expectations.md:10`: "| R2 | **NOT MET** | share of amended positive verdicts (coded check)
  within 0.2 between 65% and 85%: holds; penalized sieve closer than p3 in at least 60% of the runs outside: fails |".
  The same is in `supp-sixth.tex:396`, where the Result column of R2 reads "Not met".
- The section itself, lines 125-127: "The one not met is the second part of R2 ... The first part of R2 holds."
- The five evaluations did not test one expectation. Each set its own threshold:
  - third, at least 95% (`third.tex:35`);
  - fourth, "(1) that share is at least 95%" (`third.tex:76`);
  - fifth, "(1) At least 90%" (`fifth.tex:26`);
  - sixth, "at least 80%" (`supp-sixth.tex:19`, P2);
  - replication, "between 65% and 85% ... (both ends included)" (`phase24.py:40-42`), a band around the sixth's own
    result.

**Problem:** In the replication only one part of an expectation held, and that expectation (R2) was not met. The
sentence says "the expectation", as if one expectation had been tested five times.

**Proposed:** "The share of right amended verdicts outside the class reached the level that its evaluation expected
in the third (98 of 101, at least 95% expected) and in the replication (88 of 109, 65% to 85% expected, the first
part of R2; R2 itself was not met), and not in the fourth (50 of 53 against 95%, by one run), the fifth (301 of 347
against 90%) or the sixth (43 of 56 against 80%)."

### 2. Line 68: no earlier evaluation is said to have compared the formula with the templates alone

**As written:** "Every earlier evaluation ran one search per sample, and none compared the selected formula with the
eleven templates alone or with tuned machine-learning estimators; the sixth does both, ..."

**Sources:** The first, second and fifth evaluations all made this comparison:
- First evaluation. `confirmatory.tex:64`: "(b) the templates alone, a menu of eleven forms scored by the criterion,
  with no search". `confirmatory.tex:70` (a pre-specified expectation): "that on the laws of the menu (b) recovers at
  least as often as (c)". The caption of `tab:conf-error` (`confirmatory.tex:83`): "error of the selected function
  ... for the method (c), the four sources pooled (a), the templates alone (b)".
- Second evaluation. `second.tex:35`, a secondary outcome: "the error of three other estimates, namely ... the
  templates alone, and a penalized sieve". `tab:second-results` has a "Templates" column (`second.tex:51`).
- Fifth evaluation. `fifth.tex:108`: "the method's set gives a smaller error than the templates alone (medians of
  0.191 and 0.242)".
- The section's own Table 1, row 1: "The templates alone recover the textbook laws at least as often: met."

What none of them had was an expectation on the error against the templates alone. The sixth has one (P1).

**Note:** The same sentence is in `sixth.tex:4` and in `supp-sixth-full.tex:6`, which the supplement inputs, so it
should be corrected there as well.

**Proposed:** "... and none had an expectation on the error of the selected formula against that of the eleven
templates alone (the first compared their recovery of the form; the second and fifth reported their errors without an
expectation), or compared the formula with tuned machine-learning estimators; the sixth does both, ..."

### 3. Line 68: every earlier evaluation is said to have run one search per sample

**As written:** "Every earlier evaluation ran one search per sample".

**Sources:**
- `fifth.tex:20`: "Every run of D1 at $n = 2{,}000$ on a law outside the class is searched and scored a second time
  on the same sample (160 runs), and in D1 and D9 at $n = 2{,}000$ a second front is searched by distilling the
  sieve curve ... (320 searches)."
- `supp-sixth.tex:304`: "the 1{,}420 records of the fifth (its 1{,}260 samples and 160 second searches on samples
  already counted)". Also `supp-reanalysis.tex:6` and `fifth.tex:110` ("In the 160 pairs of searches on the same
  sample").
- The same sentence is in `sixth.tex:4` and `supp-sixth-full.tex:6`.

**Problem:** Read as written, the sentence conflicts with the 1,420 records and the 160 second searches of the fifth
evaluation. What was true is that the formula was always selected from one search.

**Proposed:** "In every earlier evaluation the formula was selected from one search per sample (the fifth searched 160
of its samples a second time, only to measure how far two searches agree), ..."

---

## Moderate

### 4. Lines 19, 23 and 26: an expectation on a secondary outcome is listed among the primary ones

**As written:**
- Caption (line 19): "The last column has the expectations on the primary outcomes, with the pre-specified counts."
- Column head (line 23): "Expectations on the primary outcomes".
- Row of the second evaluation (line 26): "... Recovery of the random laws near 6\%: not met".

**Sources:**
- `second.tex:33`: "*Primary outcomes, for the laws outside the class.* The form cannot be recovered, and recovery
  is not an outcome. (1) The error ... (2) False concordance".
- `second.tex:35`: "*Secondary outcomes.* ... and, for the new laws inside the class, whether a candidate has the
  true form and whether the form is recovered, by number of constants."
- The expectation itself is at `second.tex:37`. `earlier.tex:16,19`, which is no longer input, had the same mislabel.

**Related, line 44:** "It ran the method, with one search per run, on laws outside the class." This leaves out the
thirty laws inside the class, 180 of the 708 samples (`second.tex:31`), and those are the laws the recovery
expectation is about.

**Proposed:**
- Row 2: "... Recovery of the random laws near 6\%, an expectation on a secondary outcome: not met". Alternatively,
  add to the caption: "for the second evaluation the column also gives its expectation on the recovery of the thirty
  random laws, a secondary outcome".
- Line 44: "It ran the method, with one search per run, on eleven laws outside the class and thirty new random laws
  inside it."

### 5. Line 133: pre-specified secondary outcomes are presented as re-analysis counts

**As written:** "and on the textbook laws, counted in the re-analysis, it is right in 67 of 67 runs in the third
evaluation, 36 of 36 in the fourth and 78 of 81 in the fifth."

**Sources:** All three counts are secondary outcomes that each evaluation specified, and each evaluation reports them
in its own results.
- Third evaluation. `third.tex:33`: "Secondary: the same by setting, by law and for the textbook laws".
  `third.tex:63`: "For the four textbook laws the check keeps 67 of the 78 concordant runs, all 67 within 0.2".
- Fourth evaluation. `third.tex:76`: "the secondary outcomes are the same share by cell and for the textbook laws".
  `fourth-results.tex:9`: "All & 96 & ... & 36 & 36 of 36 & 36 of 36".
- Fifth evaluation. `fifth.tex:24`: "Secondary: ... the textbook laws". `fifth.tex:71`: "Three of the 81 amended
  positive verdicts on the textbook laws are farther than 0.2".
- The re-analysis (`supp-reanalysis.tex:81`) recounts the same numbers and adds only the share by law.

**Problem:** Line 60 says the re-analysis has "nothing pre-specified", so the phrase "counted in the re-analysis"
tells a reader that these counts were made after the fact. They were not.

**Proposed:** "and on the textbook laws, a secondary outcome of each evaluation, it is right in 67 of 67 runs in the
third, 36 of 36 in the fourth and 78 of 81 in the fifth."

### 6. Line 140: the two kernel estimators are called more accurate although their median errors are higher

**As written:** "Outside the class nonparametric estimators are more accurate, and the paper does not claim
otherwise: at $n = 2{,}000$ the penalized sieve, the tuned kernel IV, the RKHS estimator and the control-function
spline are closer to the law than the final procedure in a majority of the 240 runs (159, 162, 139 and 191), ..."

**Sources:**
- `sixth.tex:58` (also `supp-sixth-full.tex`): "The control-function spline and the penalized sieve also have the
  smaller median error; the two kernel estimators do not, and the RKHS estimator is within 0.2 in fewer runs than the
  procedure (66 against 74)."
- Medians outside the class at $n = 2{,}000$ (`sixth.tex:47-51`): procedure 0.300, tuned kernel IV 0.317, RKHS 0.303.
- In the replication (`supp-sixth.tex:430`): procedure 0.302, tuned kernel IV 0.312, RKHS 0.311.
- The summary of the sixth evaluation (`sixth.tex:149`) leaves the RKHS estimator out of its list of more accurate
  estimators.

**Problem:** Both kernel estimators are closer than the procedure in most runs, but their median errors are higher,
and the RKHS estimator is within 0.2 in fewer runs. "More accurate" holds only for the penalized sieve and the spline.

**Proposed:** "Outside the class nonparametric estimators are closer to the law in most runs, and the paper does not
claim otherwise: at $n = 2{,}000$ the penalized sieve, the tuned kernel IV, the RKHS estimator and the control-function
spline are closer than the final procedure in a majority of the 240 runs (159, 162, 139 and 191), though only the
penalized sieve and the spline also have the lower median error (the RKHS estimator is within 0.2 in fewer runs, 66
against 74), and in the replication ..."

### 7. Lines 137, 133 and 141: four-cell results of the sixth evaluation are set beside three-cell results of the replication

**As written:**
- Line 137: "the final procedure is closer to the law than the templates alone for 15 of the 20 laws, with median
  errors of 0.295 and 0.512 (15 of 20 laws in the replication)".
- Line 133: "positive in 83 of 192 runs inside the class and right in 82 (176 of 181 in the replication)".
- Line 141: "(43 of 56; 88 of 109 in the replication)".

**Sources:**
- On the three cells that the replication repeats, the sixth evaluation has 14 laws (R1), 56 of 56 (R4) and 29 of 37
  (R2): Table `tab:sixth-replication`, lines 105, 113 and 107 of this file; `phase24.py:60-63`.
- `supp-sixth.tex:381`: R1 held on the sixth "with little to spare: the count of laws of R1 on the three cells (14
  against a threshold of 14)".
- The 15 of 20 counts laws closer "in more runs than farther". Counting a tie against the procedure gives 12
  (`supp-sixth.tex:18`: "15 of 20 laws (12 if a tie counts against the procedure)"; `introduction.tex:13`). The
  shortened wording on line 137, "closer ... for 15 of the 20 laws", reads most naturally as the stricter count.

**Problem:** "15 of 20 ... (15 of 20 in the replication)" suggests the replication reproduced the count. On the same
cells it went from 14, exactly at the threshold, to 15.

**Proposed:**
- Line 137: "... the final procedure is closer to the law than the templates alone in more runs than farther for 15
  of the 20 laws (12 if a tie counts against it), with median errors of 0.295 and 0.512; on the three cells that the
  replication repeats the count is 14 in the sixth evaluation and 15 in the replication, ..."
- Line 133: "(56 of 56 on the three cells that the replication repeats, and 176 of 181 in the replication)".
- Line 141: "(43 of 56 over the four cells and 29 of 37 on the three repeated cells; 88 of 109 in the replication)".

---

## Minor

### 8. Lines 8 and 30: the cross-reference for the full report of the sixth evaluation points to its further results

**As written:**
- Line 8: "the supplement reports each in full (Sections~\ref{sec:conf}, ..., \ref{sec:fifth},
  \ref{sec:supp-sixth} and~\ref{sec:supp-sixth-replication})".
- Line 30: "Sixth (Section~\ref{sec:supp-sixth})".

**Sources:**
- `supplement.tex:45-46` inputs `supp-sixth-full` and then `supp-sixth`.
- `supp-sixth-full.tex:1-4`: "\section{The sixth evaluation in full} \label{sec:sixth-full} ... this section gives
  its design and results in full, Section~\ref{sec:supp-sixth} further results".
- `supp-sixth.tex:1`: "\section{Further results of the sixth evaluation}".

**Problem:** The design, the primary expectations and `tab:sixth-errors` and `tab:sixth-verdict`, behind lines 134,
140 and 141, are in `sec:sixth-full`, not in `sec:supp-sixth`.

**Proposed:** On line 8, replace `\ref{sec:supp-sixth}` with `\ref{sec:sixth-full}` (or cite both). On line 30, write
"Sixth (Section~\ref{sec:sixth-full})".

### 9. Line 55: a reading made after the results is not marked as such

**As written:** "Twenty-one of its 46 wrong amended verdicts are on one local oscillation, for which the selected
formula is a multiple of $\log x$."

**Source:** `fifth.tex:52`: "*Where the wrong verdicts are.* What follows in this paragraph was read after the
results. ... Twenty-one of them are on one law, a local oscillation (`bump_7`) for which the selected formula is a
multiple of $\log x$".

**Problem:** The paragraph around it reports pre-specified outcomes, and the section marks other post-hoc counts (line
40: "a count made after the results").

**Proposed:** "Read after the results: twenty-one of its 46 wrong amended verdicts are on one local oscillation, for
which the selected formula is a multiple of $\log x$."

### 10. Line 7, and the section title on line 1: "with one regressor"

**As written:** "was evaluated with one regressor in six simulations". The title is "Six evaluations with one
regressor".

**Sources:**
- `confirmatory.tex:66`: "the two-regressor law, which has no template, in D1, D2 and D5; 20 seeds per cell".
- `tab:conf-recovery`: "Two regressors & 60".
- `supp-reanalysis.tex:6`: "The 60 runs of the first evaluation with two regressors".
- Table 1, row 1, of this section counts "1 with two regressors" among the 21 laws and 748 samples.

**Proposed:** "was evaluated with one regressor in six simulations (the first also ran one law with two regressors, 60
of its 748 runs), and the sixth was repeated with independent draws." The title can stay.

### 11. Line 10, with row 2 of Table 1 (line 26): a law of the grammar that is outside the class

**As written:**
- Line 10: "A law is outside the formula class ... when no tree of the search represents it, and inside it
  otherwise."
- Line 26: "30 random laws of the class".

**Source:** `second.tex:29`: "one of the thirty, `q30`, has a pole inside the support of the regressor ... That law
is neither finite on the support nor square-integrable, so it is a tree of the grammar that is outside the class of
Section~\ref{sec:formulas} of the main paper; it stays in the registered results under their label".

**Proposed:**
- Line 26: "30 random laws of the grammar, in D1 (one, with a pole in the support, is outside the class but counted
  with the laws inside it, as registered)".
- Line 10: alternatively, add "(one random law of the second evaluation, with a pole, is the exception;
  Section~\ref{sec:supp-second-new})". That label exists, at `supp-second.tex:30`.

### 12. Line 92: what the replication left out is dropped

**As written:** "The procedure, the simpler candidate sets and the baselines are unchanged, and the design and six
expectations ... were committed before the first search."

**Sources:**
- `sixth.tex:108`: "The procedure, the simpler candidate sets and the baselines are unchanged; the cell at $n =
  8{,}000$, the untuned kernel IV and several secondary analyses were left out."
- `supp-sixth.tex:375` lists them: "The cell at $n = 8{,}000$, the untuned kernel IV, the moment-loss search and the
  two searches on a fitted curve, the pool of six fronts, ... were left out."

**Problem:** As condensed, the sentence reads as if every baseline and candidate set of the sixth evaluation was run
again.

**Proposed:** "The procedure, three of its simpler candidate sets and its baselines other than the untuned kernel IV
are unchanged, several secondary analyses being left out, and the design and six expectations ... were committed
before the first search." The replication kept one search with the templates, the templates alone and the three
searches without the templates, plus the set with the true form inserted (`supp-sixth.tex:375`).

### 13. Lines 132 and 144: the evaluation behind the number is not named

**As written:**
- Line 132: "at $n = 2{,}000$ it is closer to the law than the penalized sieve, the tuned kernel IV and the RKHS
  estimator in 116 of 144 runs each".
- Line 144: "At $n = 8{,}000$ inside the class the procedure is closer than the spline in 27 of 48 runs."

**Sources:**
- Both counts are from the sixth evaluation. Line 132: `sixth.tex:48-51`, "farther" 116 of 144 for each. Line 144:
  `experiments/phase18/summary.md:1359`, "inside the class, cell strong8 | control-function spline ... 27/48", and
  `introduction.tex:15`.
- The replication's corresponding count for line 132 is "315 to 343 of the 432 runs" (`supp-sixth.tex:488`).

**Problem:** Line 144 sits between two sentences about the replication.

**Proposed:**
- Line 132: "at $n = 2{,}000$ in the sixth evaluation it is closer ... in 116 of 144 runs each (315 to 343 of 432 in
  the replication)".
- Line 144: "In the sixth evaluation, at $n = 8{,}000$ inside the class, the procedure is closer than the spline in 27
  of 48 runs."

---

## Numbers that could not be traced to a source

None. Every number was found in the cited source or in a file it relies on. The following are the source's figures
rounded, with nothing more behind the difference:

| In the section | In the source |
|---|---|
| 1.16 | 1.156 (`supp-sixth.tex:503`) |
| 75% and 80% | 75.0% and 79.7% (`supp-reanalysis.tex:68,70`) |
| 72% | 71.7% (`supp-reanalysis.tex:72`) |
| "at least 0.7" | smallest median 0.717 (`supp-sixth.tex:523`) |
| 0.300, 0.515 | 0.3004, 0.5151 (`phase24.py:60`) |

## Numbers checked and found consistent

- **Numbers in digits:** 314 checked, all consistent in value. This excludes three `\multicolumn{5}` tokens. It
  includes every cell of the replication table and the six numbers of its caption.
- **Counts written in words:** about 80 checked, such as eleven templates, thirty-two laws, twelve seeds, seven, one
  and four of twelve, and five of six. All are consistent except "one regressor" on lines 1 and 7 (item 10).
- **Met / not-met claims:** 41 checked. These are the 15 in Table 1, the 11 "holds"/"fails" entries of the
  replication table, and those on lines 51, 52, 75-78, 125-127 and 152. Forty are consistent with the scoring of
  their evaluation. The exception is "met ... in the replication" on line 152 (item 1). The second evaluation's
  "Recovery ... not met" is correct as a verdict but filed under primary outcomes (item 4).
- **Fifth evaluation, samples against records:** the section uses 1,260 everywhere (Table 1) and never 1,420. That
  is consistent with `supp-reanalysis.tex:6` and `supp-sixth.tex:304`.
