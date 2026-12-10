# Phase 19: an audit of the minimizations behind the selection and the report

NOT PRE-SPECIFIED AS AN EVALUATION: an audit of numerics on runs of Phase 17 that had already been seen; the subset, the procedure and the rule were fixed before the audit was computed (docstring of `experiments/phase19_audit.py`, which wrote this file). 216 runs audited of 216 in the subset; 0 records with an error.

## 1. Reproduction of the saved values

The copy of the report returns the saved diagnostic (verdict, S of the selected formula, size of the set, largest distance) in 215/216 (100%) runs. The J and the score of the selection are reproduced for 4308/4308 (100%) candidates, and the selected candidate is the saved one in 216/216 (100%) runs. The tables below use the 215 runs whose report is reproduced.

## 2. Counts by cell and by class of law

| Runs | N | Forms with an audited S | S minimum not reached (drop > 0.1) | of which reported infinite, audited finite | Largest finite drop of S | Numerically uncertain candidates (rule) | Forms entering / leaving the set | Runs with a change of the set | S audit alone: concordant to discordant / discordant to concordant / rejected to concordant / rejected to discordant | Candidates with an audited J | J minimum not reached | of which reported infinite, audited finite | Largest finite drop of J | Runs whose selected form changes | Both audits: positive verdict lost / gained | Runs whose verdict changes | Status: stable / uncertain / unstable |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 215 | 4035 | 885 | 274 | 857.58 | 143 | 21 / 0 | 20 | 3 / 2 / 0 / 0 | 4117 | 701 | 72 | 28540.52 | 6 | 3 / 2 | 6 | 123 / 81 / 11 |
| Cell strong | 71 | 1337 | 264 | 117 | 643.16 | 34 | 7 / 0 | 7 | 1 / 1 / 0 / 0 | 1342 | 213 | 0 | 28540.52 | 2 | 1 / 1 | 2 | 46 / 21 / 4 |
| Cell het | 72 | 1383 | 324 | 93 | 718.92 | 46 | 6 / 0 | 6 | 2 / 0 / 0 / 0 | 1384 | 196 | 0 | 22329.80 | 1 | 2 / 0 | 2 | 40 / 29 / 3 |
| Cell D8 | 72 | 1315 | 297 | 64 | 857.58 | 63 | 8 / 0 | 7 | 0 / 1 / 0 / 0 | 1391 | 292 | 72 | 8777.84 | 3 | 0 / 1 | 2 | 37 / 31 / 4 |
| Laws: wave | 48 | 884 | 265 | 87 | 718.92 | 39 | 1 / 0 | 1 | 0 / 1 / 0 / 0 | 901 | 198 | 16 | 14574.50 | 0 | 0 / 1 | 1 | 23 / 24 / 1 |
| Laws: step | 48 | 921 | 157 | 51 | 294.46 | 28 | 9 / 0 | 8 | 1 / 0 / 0 / 0 | 937 | 154 | 16 | 4456.45 | 3 | 1 / 0 | 2 | 30 / 14 / 4 |
| Laws: level | 47 | 923 | 151 | 25 | 857.58 | 36 | 8 / 0 | 8 | 2 / 1 / 0 / 0 | 935 | 108 | 16 | 4142.04 | 0 | 2 / 1 | 3 | 24 / 20 / 3 |
| Laws: bump | 48 | 883 | 253 | 88 | 317.04 | 28 | 2 / 0 | 2 | 0 / 0 / 0 / 0 | 901 | 190 | 16 | 22329.80 | 0 | 0 / 0 | 0 | 33 / 15 / 0 |
| Laws: textbook | 24 | 424 | 59 | 23 | 292.48 | 12 | 1 / 0 | 1 | 0 / 0 / 0 / 0 | 443 | 51 | 8 | 28540.52 | 3 | 0 / 0 | 0 | 13 / 8 / 3 |

"Entering / leaving": forms whose membership of the non-rejected set differs between the report and the audit (after both audits; with the selection unchanged a form can enter and cannot leave). The status is that of the rule in the docstring: unstable when the verdict or the selected form changes, uncertain when a minimum that matters is not reached and nothing changes, stable otherwise.

## 3. Positive verdicts before and after

| Verdict | Concordant runs | Selected function within 0.2 sd of the law | within 0.1 |
|---|---|---|---|
| As reported (V0) | 125/215 (58%) | 87/125 (70%) | 43/125 (34%) |
| Audited S, selection as reported (V1) | 124/215 (58%) | 87/124 (70%) | 43/124 (35%) |
| Audited J and S (V2) | 124/215 (58%) | 87/124 (70%) | 43/124 (35%) |

Positive verdicts that the audit withdraws: 3, of which within 0.2 sd of the law: 1. Runs whose selected form changes: 6; in them the error of the selected function goes from a median of 0.163 to 0.189.

## 4. Where the forms that enter the set were

21 forms are outside the set as reported and inside after the audit of S (selection as reported). Their reported S over the critical value: median 1.36, largest inf. Their distance from the reference function at the audited minimizer is above 0.2 for 5 of them.

Drop of the S minimum over the 4035 audited forms: above 0.1 in 885, above 1 in 793, above 10 in 638 (an infinite reported value counts in each). Over the 1083 forms that are in the set by either value: above 0.1 in 137, above 1 in 81. Differential evolution alone reaches the audited minimum (within 0.1) for 3102/4035 (77%) forms.

## 5. Time

Median seconds per run 253, mean 265, largest 500; total 15.89 worker-hours.

