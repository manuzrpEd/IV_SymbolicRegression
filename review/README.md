# Referee rounds with other models

This folder holds what is needed to ask other language models for a referee report on the paper, and their answers.

- `paper-anonymous.pdf`: the paper without the author's name, e-mail, ORCID, the repository address, its earlier
  title or the hashes of its commits. It is built from `paper/main.tex` by `paper/make_review_copies.py`, which
  removes those items and nothing else.
- `supplement-anonymous.pdf`: the supplement, anonymized in the same way.
- `referee-prompt.txt`: the instruction to paste, unchanged, with the PDFs attached.
- `responses/`: one file per model and round with its full reply.

## Rounds

- **Round 1 (6 December 2026).** One PDF of 87 pages, under the title "Symbolic IV: Discovering Structural Equations
  under Endogeneity". Replies: `responses/grok.md`, `responses/gemini.md`, `responses/chatgpt.md` (major revision,
  major revision, reject) and three reports by fresh Claude instances (`responses/claude-*.md`).
  `responses/round1-response.md` lists every major concern of the three external reports and what was done about it.
- **Round 2.** The paper rewritten after round 1: a main paper and a supplement, a new title, the theory stated
  for an idealized procedure, and nine further analyses of the evaluation runs. Replies are in `responses/round2/`.
- **Round 3.** The paper after round 2: retargeted to a journal in applied or computational econometrics, shortened
  to 60 pages with a supplement of 67, with a reduced-form check added to the report and two further evaluations
  that test it. Replies are in `responses/round3/` (major revision, three times; none alleges a wrong number).
  `responses/round3-response.md` lists the concerns of the three reports and what was done about each.
- **Round 4.** The paper after round 3: a fifth evaluation on thirty-two new laws with a penalized sieve, kernel IV
  and a control-function regression as baselines, in which both primary expectations failed; a size study of the
  report's test and a sensitivity study of three tuning constants; an applied use of the output on the Mexican
  survey; and the claim narrowed to a point estimate with a screen. The paper has 69 pages and the supplement 73. The review copies
  give no commit hash ("a public commit"). Replies go in `responses/round4/`.

- **Round 5.** The paper after round 4: a sixth evaluation of the procedure with three searches pooled, against
  templates alone, a penalized sieve, a tuned kernel IV, an RKHS minimax estimator and a control-function spline, in
  which two of three primary expectations failed; a study of the size of the report's statistic and a calibrated
  critical value; an audit of its minimizations; a re-analysis of the records of the five earlier evaluations; the
  applications rerun with five searches; and the claim narrowed to the selection of a parametric form with a verdict
  that can be withheld. The first five evaluations are now in the supplement. The paper has 50 pages and the
  supplement 147. Replies go in `responses/round5/`.

## How to run a round

For each of Grok, Gemini and ChatGPT, in a new conversation with no earlier context:

1. Attach `paper-anonymous.pdf` and `supplement-anonymous.pdf`. If the site takes one file only, attach the paper.
2. Paste the whole of `referee-prompt.txt` as the message.
3. Save the complete reply, unedited, as `responses/round5/grok.md`, `gemini.md` or `chatgpt.md` (plain text or
   Markdown; a PDF export is fine too, under the same name with `.pdf`).
4. At the top of the file add two lines: the model and version as the site shows it, and the date.

If a model says it could not read the whole PDF, or its reply stops short, note that at the top of the file instead
of asking again in the same conversation; a second attempt goes in a new conversation and a second file
(`grok-2.md`).
