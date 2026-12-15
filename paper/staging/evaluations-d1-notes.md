# Notes on `paper/sections/evaluations-d1.tex`

The file condenses `earlier.tex` and `sixth.tex` into one section, `\label{sec:evaluations-d1}`, titled
"Six evaluations with one regressor". No other file was edited and the paper was not built.

## Wiring it in

- It replaces both `\input{sections/earlier}` and `\input{sections/sixth}` in `main.tex` (lines 28 and 29).
  If either input stays, four labels are defined twice: `sec:earlier`, `sec:sixth`, `sec:sixth-replication`
  and `tab:sixth-replication`.
- It cites `\ref{sec:lib-procedure}`, in `library.tex`, once (sixth-evaluation subsection: arm O takes
  its candidates the same way as the final procedure). `library.tex` is not `\input` in `main.tex` yet. Until it is,
  that reference is undefined. The section does not cite `sec:curves`, which no file defines yet.
- Every other `\ref`/`\eqref` in the section resolves to a label that exists. A script checked them
  against all `\label`s in `main.tex`, `supplement.tex` and `sections/*.tex`. Labels in the supplement resolve
  through `xr-hyper`, like the existing cross-document references.
- Packages used: `booktabs`, `array`, `makecell`. The preamble loads all three. Citation keys used:
  `singh2019` and `zhang2023`. Both are in `references.bib`.

## Structure, tables and labels

| Part | Label | Source |
|---|---|---|
| Section | `sec:evaluations-d1` (new) | opening paragraphs condense `earlier.tex` (Designs) |
| Table 1, the six evaluations | `tab:evaluations-d1` (new) | `tab:earlier` plus a sixth row from `sixth.tex` (primary expectations); commit hashes and dates dropped |
| Subsection "The first five evaluations" | `sec:earlier` (kept) | `earlier.tex` paragraphs |
| Subsection "The sixth evaluation" | `sec:sixth` (kept) | `sixth.tex`: design, primary, secondary, seeds |
| Subsection "A replication with independent draws" | `sec:sixth-replication` (kept) | `sixth.tex`, sec:sixth-replication |
| Table 2, the replication | `tab:sixth-replication` (kept) | body identical to `sixth.tex`; the caption now names `Table~\ref{tab:sixth-rep-expect}` where it said "the supplement" |
| Subsection "What the six evaluations establish" | `sec:evaluations-d1-summary` (new) | `sixth.tex` (baselines, verdict, replication, summary), `earlier.tex` (re-analysis), `introduction.tex`, `limits.tex`, `supp-sixth.tex` |

Labels of `earlier.tex` and `sixth.tex` that the new section drops: `tab:earlier`, `sec:sixth-design`,
`sec:sixth-primary`, `sec:sixth-baselines`, `tab:sixth-errors`, `sec:sixth-verdict`, `tab:sixth-verdict`,
`sec:sixth-secondary`, `sec:sixth-seeds`, `sec:sixth-summary`. No main-text file references any of them. One
supplement file references `tab:sixth-errors` (see below).

## (1) References to labels of `earlier.tex` and `sixth.tex`

Main-text files as listed in the brief. Note that `appendix-tables.tex` and `appendix-bound.tex` are `\input`
by `supplement.tex`, not by `main.tex`. `main.tex`, `model.tex`, `proofs-main.tex` and `appendix-bound.tex` have
no such reference. No file uses `\Cref` or `\cref`. Line numbers are those of the working tree when these notes
were written. `theory.tex` has uncommitted changes, so its line numbers may move.

| File:line | Label | What the sentence uses | Kept? | Suggestion |
|---|---|---|---|---|
| introduction.tex:13 | sec:earlier, sec:sixth | "six simulations, each specified ... (Sections~\ref{sec:earlier} and~\ref{sec:sixth}; ...)" | yes | `Section~\ref{sec:evaluations-d1}` reads better |
| introduction.tex:21 | sec:sixth | fifteen expectations: eight met, three not, four undecidable | yes (subsection gives 1 + 7 met, 2 + 1 not, 4 undecidable) | or `Table~\ref{tab:sixth-expect}` of the supplement |
| introduction.tex:21 | sec:earlier | expectations that failed in the first to fourth evaluations | yes (Table `tab:evaluations-d1`, and the text for the part of the third and the four held in the fourth) | or `Table~\ref{tab:evaluations-d1}` |
| introduction.tex:28 | sec:sixth-replication | five of six met; 88 of 109; 412 of 720 | yes | none |
| introduction.tex:40 | sec:earlier, sec:sixth | roadmap: "Section~\ref{sec:earlier} summarizes the first five evaluations, with one table ..., and Section~\ref{sec:sixth} reports the sixth" | resolves, but both are now subsections of one section | rewrite as one sentence on `Section~\ref{sec:evaluations-d1}` (six evaluations with one regressor and the replication of the sixth, one summary table) |
| theory.tex:149 | sec:earlier | "217 of the 637 concordant runs" of the fifth evaluation | yes: Table 1, fifth row, keeps "report alone, 420 of 637" as `tab:earlier` had it (217 = 637 - 420 is printed in neither file) | none, or `Table~\ref{tab:evaluations-d1}` |
| theory.tex:199 | sec:earlier, sec:sixth | "the simulations of Sections ... each specified before its data were drawn" | yes | `Section~\ref{sec:evaluations-d1}` |
| implementation.tex:14 | sec:earlier, sec:sixth | "where it is called the cross-validated sieve" | yes (the definition is in the opening paragraph, under `sec:evaluations-d1`) | `Section~\ref{sec:evaluations-d1}` |
| implementation.tex:32 | sec:earlier, sec:sixth | the verdicts counted | yes | `Section~\ref{sec:evaluations-d1}` |
| implementation.tex:34 | sec:earlier | verdicts of the first and second evaluations counted without the check | yes | none |
| library.tex:14 | sec:earlier, sec:sixth | the earlier evaluations found that the search does not discover forms on no list | yes ("What they do not establish") | `Section~\ref{sec:evaluations-d1}` |
| library.tex:142 | sec:sixth | "the tuned estimators of Section~\ref{sec:sixth}" | yes: names, citations, "tuned on trial samples only" (also all `sixth.tex` said) | none |
| applications-main.tex:6 | sec:earlier | "the method as the first evaluation fixed it" | yes | none |
| limits.tex:8 | sec:sixth-replication | 412 of 720 | yes | none |
| limits.tex:21 | sec:sixth-replication | the replication on twelve seeds, samples sharing no draws | yes | none |
| appendix-tables.tex:119 | sec:sixth | compute of the sixth evaluation | yes | none |
| appendix-tables.tex:120 | sec:sixth-replication | compute of the replication | yes | none |

Supplement files outside the brief's list:

| File:line | Label | Kept? | Suggestion |
|---|---|---|---|
| supplement.tex:24 (twice) | sec:earlier | yes | none |
| supp-reanalysis.tex:42 | sec:earlier ("505 of the 688 runs") | yes | none |
| supp-sixth.tex:4 | sec:sixth | yes | none |
| supp-sixth.tex:84 | **tab:sixth-errors**: "Table~\ref{tab:sixth-groups} splits the errors of Table~\ref{tab:sixth-errors} of the main paper" | **no: undefined once `sixth.tex` is no longer input** | move `tab:sixth-errors` (and `tab:sixth-verdict`) from `sixth.tex` into `supp-sixth.tex` with their labels, or reword the sentence |
| supp-sixth.tex:370 | sec:sixth-replication | yes | none |

The tables of `sixth.tex` that the main text loses are `tab:sixth-errors` and `tab:sixth-verdict`. Some numbers
the new section prints rest on them: the baselines closer in 162 and 191 of 240 runs outside the class; and 59 of
the 141 runs inside the class within 0.2 that carry no verdict. 159 and 139 of 240 also appear in
`supp-sixth.tex`, and 141 appears in `tab:sixth-groups`. Moving the two tables into the supplement keeps a table
behind every number.

## (2) Numbers that disagree between two places (not fixed)

- **Size of the fifth evaluation.** `earlier.tex:22` (`tab:earlier`) gives 1,260 runs, and so does
  `supp-reanalysis.tex:6` ("1{,}260 of the fifth", which leaves out "the 160 second searches of the fifth, which
  are on samples already counted"). Against this, `appendix-tables.tex:125` gives "its 1{,}420 runs (1{,}740
  saved fronts)", and `supp-sixth.tex:304` gives "the 1{,}420 [samples] of the fifth" ("the 748 samples of the
  first evaluation ... and the 1{,}420 of the fifth"). `fifth.tex:48` gives "All 1{,}420 searches", which
  matches 1,260 samples plus 160 second searches. So "runs" and "samples" mean 1,420 in two places and 1,260 in
  two others. The new section follows `tab:earlier`: 1,260 samples.
- These differ only by rounding (no action needed): the law's median absolute elasticity, 1.16 in `sixth.tex`
  and 1.156 in `supp-sixth.tex`; 75% and 80% (`earlier.tex`) against 75.0% and 79.7% (`supp-reanalysis.tex`);
  72% against 71.7%; 81% and 57% (`introduction.tex`) against 80.7% and 57.2%; compute times of 29 h and 37 h
  against 28.0 h and 36.6 h (`appendix-tables.tex`).
- Wording, not numbers: the same baseline is called a "control-function regression" (`fifth.tex`, the summary
  of `sixth.tex`) and the "control-function spline" (the tables of `sixth.tex`, `library.tex`). The new section
  uses "control-function spline", except in the fifth-evaluation paragraph, which keeps "a regression that uses
  the condition".

## (3) Word count

- Prose, without the two tables and their captions: **2,511 words** by `texcount` (words in text; it counts
  numbers and skips table cells and captions). A counter that also counts every inline-math token gives 2,593.
  Headers: 22 words.
- Table 1 (`tab:evaluations-d1`): 584 words, 87 of them in the caption. Table 2 (`tab:sixth-replication`): 327
  words, 85 in the caption.
- Everything together: about 3,500 words.

## Checks run on the section

- A script checked every number in every line against the source files named in the `% from` comment at the end
  of that line. Each number occurs in at least one of them, and the contexts of the key numbers were read by
  hand. Each sentence and table row is on its own line with its comment.
- No commit hashes, dates or `\commit`. "Final" appears only in "the final procedure". Nothing mentions review,
  referees, or earlier versions or drafts of the paper.
- Material that was not pre-specified is labelled as such: the 352 of 371 count of the first evaluation, the
  exploration behind the check, the re-analysis, the fallback rule, the elasticities of the replication.
