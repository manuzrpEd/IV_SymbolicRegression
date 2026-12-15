# Applications section (sec:apps-main): notes on the condensed version

Files edited: `paper/sections/applications-main.tex` (rewritten) and `paper/sections/supp-applications.tex` (a new subsection at the end, three small edits). Nothing was built or committed.

## Word count

| | texcount: text | headers | captions | text + headers + captions | with the 33 formulas (`-sum`) | `wc -w` | floats |
|---|---|---|---|---|---|---|---|
| New section | 2,050 | 46 | 282 | 2,378 | 2,411 | 2,714 | 2 |
| Old section (as in git HEAD) | 3,329 | 51 | 512 | 3,892 | 3,937 | 4,690 | 4 |

texcount is MiKTeX's (`texcount -nosub`; `-sum` also counts each of the 32 inline formulas and the 1 display as one word). `wc -w` also counts LaTeX commands, citation keys, table cells and pieces of formulas as words. The "about 4,700 words" of the old section is the `wc` count.

- By texcount the new section is in the range 2,300 to 2,600: 2,378 words including headers and captions, or 2,411 with formulas. The prose alone is 2,050.
- By `wc` it is 2,714, about 4% above 2,600.
- The new section is 61% of the old one by texcount and 58% by `wc`.

If it has to be shorter, the paragraph "Earlier checks" (about 190 words) can go: all of its content is already in the supplement. But `implementation.tex:9` cites `sec:apps-enigh` for "the selection is repeated with five values of K", so the sentence on 8 to 48 instruments has to stay in the main text or that citation has to change.

## Tables and figures

- **Kept in the main text, unchanged:**
  - Table `tab:enigh-main` (Engel curves on ENIGH 2022, 24 runs);
  - Figure `fig:enigh-forms` (the food-at-home forms that are not rejected).
- **Moved to the new supplement subsection `sec:apps-further`** ("Further results of the applications of the paper"):
  - `tab:enigh-searches` (five searches and the pooled set);
  - `tab:enigh-unc` (summaries of the uncertainty of the share and the elasticity).
- Both moved tables are unchanged except for one edit in each caption: "Table~\ref{tab:enigh-main}" now reads "Table~\ref{tab:enigh-main} of the main text".
- The new subsection has two short connecting paragraphs. Their content is copied from the old main text:
  - it states that neither table is pre-specified;
  - it gives the sentence on the 0.41-0.47 range of the pooled selection's accepted constants and its overlap (0.467 to 0.474) with the saved form's range, which is nowhere else in the supplement;
  - it records that the row for the selection of the pool of four sources (0.352, 0.453) appears only in `tab:enigh-unc`.

## Labels

None was dropped. Each label below is defined exactly once across `paper/sections/*.tex`, `main.tex` and `supplement.tex` (checked by grep). Every `\ref` in the new section and in the new subsection points to a label that exists.

| Label | Where it is now | Referenced from (other than the section itself) |
|---|---|---|
| `sec:apps-main` | main, kept | confirmatory.tex:201; introduction.tex:30, :40; supp-first.tex:9 |
| `sec:apps-engel` | main, kept | nothing |
| `sec:apps-enigh` | main, kept | implementation.tex:9; supp-first.tex:222; theory.tex:64 |
| `sec:apps-use` | main, kept | appendix-tables.tex:125; supp-theory-main.tex:247; limits.tex:26 |
| `sec:apps-other` | main, kept | implementation.tex:43 |
| `tab:enigh-main` | main, kept | the captions of the two moved tables (supp-applications.tex:426, :449) |
| `fig:enigh-forms` | main, kept | supp-applications.tex:270 ("of the main text") |
| `tab:enigh-searches` | **moved** to supplement, `sec:apps-further` | supp-applications.tex:245, :421, :445; applications-main.tex:42 ("supplement, Table ...") |
| `tab:enigh-unc` | **moved** to supplement, `sec:apps-further` | supp-applications.tex:337, :445; applications-main.tex:64 ("of the supplement") |
| `sec:apps-further` | supplement, new | nothing |

The claims made at the referencing sites still hold in the new text:

- **implementation.tex:9** (selection repeated with five values of K): the "Earlier checks" paragraph gives 8 to 48 instruments in place of 32.
- **theory.tex:64** (food-at-home formulas with a `max`): the saved formula is in the text.
- **implementation.tex:43** (weekly panel; kernel estimator over the week sums): the orange-juice paragraph.
- **introduction.tex:30 and limits.tex:24**: every number is in the new section, namely 32,007 households; five forms, two of them rejected; eight forms in the pooled set; 0.344-0.368; 0.44-0.51; 0.30-0.52; the curvature not determined.
- **supp-first.tex:222** (32,007 households): in the text.

Two references inside the supplement used to say that these tables were in the main text. They now refer to them plainly: supp-applications.tex:245 ("Table~\ref{tab:enigh-searches} has the seven analyses") and :337 ("in Table~\ref{tab:enigh-unc} is the first scheme again").

## Where the content removed from the main text now is (supp-applications.tex line numbers)

- **The ENIGH survey and its sample** ("twenty times larger", public microdata, expenditure in hundreds of pesos): `sec:enigh`, line 43.
- **The saved formula:** its shape and the floor that binds for the top 3%: line 95; kink at the 96.9th percentile in `tab:enigh-pooled-set`.
- **The pool of four sources' selection:**
  - the formula, the kink at the 7th percentile and its verdict: lines 97-102;
  - negative fitted share for 18 households: line 373 (`sec:apps-domain`);
  - share 0.352 and elasticity 0.453 at the median: `tab:enigh-unc`, now in `sec:apps-further`.
- **The five searches:**
  - the table: `tab:enigh-searches`, moved;
  - the protocol, the single searches and the 0.077 difference: `sec:enigh-robust`, lines 245-247.
- **The concave forms:** elasticity of -0.83 to -0.85 below their floor; the 46 and 2 households outside [0, 1]: line 270 and `tab:enigh-pooled-set`.
- **The exclusion restriction:**
  - reduced-form slope of -5.39 points; share 0.340-0.366 over the grid; elasticity 0.42-0.55 for |gamma| <= 1; three of four selections rejected at half a point: lines 274-314 and `tab:enigh-excl`;
  - the Nevo and Rosen comparison: line 274. The main text no longer cites `nevorosen2012`; the supplement still does.
- **"Weights and the sample design":** the paragraph "Survey weights and the design" and "The bootstrap and the strata", lines 316-337, and `tab:enigh-weighted`.
- **The reduced-form check:** the deviations of 0.12 to 0.17, and why a withheld verdict is uninformative when the condition fails: line 339.
- **The other robustness checks:**
  - hold-out: the third formula, and passing for five of the eight shares: line 110;
  - instrument sets and household size (0.19 to 0.33 sd): line 135 and `tab:enigh-bases`;
  - simulation: `sec:enigh-sim`.
- **The sieve and the control-function spline:** the sieve with 4 to 8 splines (0.37 to 0.46) and the choice of splines across resamples; the control-function interval not overlapping the bootstrap interval: line 238.
- **The old summary sentence** ("between roughly 0.36 and 0.51 ...; 0.42 to 0.55 with a direct effect of up to a point"): the rows of `tab:enigh-unc` and line 312.
- **Household compositions** (the households of three and four; 0.32-0.47 and 0.42-0.48; 0.02-0.49 and 0.12-0.54; shares within 0.020/0.057, and 0.023/0.065 weighted; the households of two rejected): lines 199 and 236, and `tab:enigh-unc-cells`.
- **Orange juice:**
  - week-clustered F of 7-151; K = 6 and two sets of controls; the five covariances;
  - the counts under week clustering, including 17 of 18;
  - the selected form in 20, 20 and 19 runs;
  - the failed minimization at 4 lags (19.9 against 2.3);
  - the hyperbolas, the block bootstrap;
  - where: `sec:oj`, lines 379-407, and `tab:oj-hac`.
- **Schooling** (the farthest candidate 1.2 sd away; 8 of 14 others; exact fit with K = 4; the rank safeguard's ranks and the 276 of 954 candidates in 60 simulation runs; the two hyperbolas; the local average effect): `sec:ak`, lines 409-416.
- **The British sample** (details beyond the short paragraph): `sec:engel`.
- **The domain check** (details beyond the 13 of 48 selections): `sec:apps-domain`.

## Numbers that disagree between the main text and the supplement (not fixed)

1. **Elasticity at the median across the eight non-rejected forms of the pooled set, at their S minimizers.**
   - The main text gives 0.36 to 0.50 (applications-main.tex lines 48 and 68). This is copied from the old text, which also had "roughly 0.36 and 0.51".
   - The supplement gives 0.35 to 0.50 (supp-applications.tex line 270).
   - The tables give 0.355-0.500 (`tab:enigh-searches`, `tab:enigh-unc`, `tab:enigh-pooled-set`).
   - The lower end in `experiments/phase20/stability.jsonl` is 0.35480, which rounds to 0.35.
2. **Width of the same range.**
   - The main text gives "a difference of 0.14 in an elasticity" (line 48) but "the forms that pass span 0.15" (line 68).
   - The supplement gives "differ by 0.14" and "the 0.14 that separates the forms" (line 270), but "not known to better than about 0.15" (line 238).
   - Unrounded, 0.49994 - 0.35480 = 0.145; from the printed table, 0.500 - 0.355 = 0.145.

Checked and not inconsistent:

- The eight forms "agree on the share at the median to within 0.008", while the printed range 0.354-0.361 differs by 0.007; the unrounded difference is 0.0075.
- The old main text said the saved formula's floor "binds above the 97th percentile", against 96.9 in `tab:enigh-pooled-set`. That phrase is no longer in the main text.
- The old main text said "in the spirit of" Nevo and Rosen, while the supplement says "Unlike" them. The main text no longer has that phrase.

All other numbers in the new section were checked against the supplement and agree. This covers:

- the counts of Table `tab:enigh-main`: 19 and 17; 8, 3 and 13;
- the five-search numbers;
- the exclusion grid;
- the functionals;
- orange juice;
- schooling;
- the British sample;
- the ENIGH sample.

## Other changes and observations

- **Corrupted characters fixed:**
  - In the old `applications-main.tex` (line 4) and in `supp-applications.tex` (old lines 4-5), the "\r" of "\ref{sec:prop5}" had been replaced by a carriage return. The built PDF showed "Section efsec:prop5". The closing quotes after ``the S statistic, ``the S test and ``not rejected had also been lost.
  - The new main text is written fresh.
  - In the supplement the sentence is restored ("In this section ``the S statistic'' and ``the S test'' are computed quantities and not the infimum of Section~\ref{sec:prop5} of the main paper: ... and the forms ``not rejected'' are its screened set; ..."), and the two broken lines are joined into one. Later line numbers therefore shift by one from git HEAD.
  - Neither edited file now contains control bytes or non-ASCII bytes. Quotes balance except at `$f''$`.
- **What was and was not pre-specified** is kept as strong as before:
  - the paragraph "None of this is a pre-specified analysis" is unchanged in substance;
  - the table and the figure keep "not pre-specified" in their captions;
  - the Bartlett lags are still marked "not pre-specified";
  - the rank safeguard is still "added afterwards".
- **The S statistic.** The opening paragraph keeps the definition of the S statistic used in the applications (the guarded statistic where the local search stops; for the textbook forms, without the winsorized weight).
- **REPLICATION.md (not edited) is now out of date in these places:**
  - lines 1882 and 1964 cite the paper's Table 7 (`tab:enigh-searches`);
  - lines 1883 and 1968 cite Table 8 (`tab:enigh-unc`);
  - lines 1885 and 1966 cite the paragraph "Weights and the sample design" of Section 7.2, which is now only in the supplement, as "Survey weights and the design";
  - table and figure numbers of the main paper after Table 6 will also change.
  - The paragraph names "Food at home: five searches", "The exclusion restriction" and "Earlier checks" are still in the main text.
- **limits.tex:26** (a pre-existing mismatch, not a number) cites `sec:apps-use` for reporting "a penalized sieve estimate beside" the ranges. `sec:apps-use`, old and new, finds the penalized sieve uninformative here (elasticity interval -0.79 to 1.72) and recommends "an estimate that does not depend on the search".
- **The two-regressor application** fits as a new subsection between `sec:apps-use` and `sec:apps-other`, or after `sec:apps-other`. Two sentences of the opening paragraph will then need changing:
  - "The supplement has all four applications in full";
  - "Every statement in them is about one hypothesis ..., that the outcome is a function of one regressor plus an error mean-independent of the instrument".
