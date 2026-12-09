# Phase 19: an audit of the minimizations behind the selection and the report

NOT PRE-SPECIFIED AS AN EVALUATION: an audit of numerics on runs of Phase 17 that had already been seen; the subset, the procedure and the rule were fixed before the audit was computed (docstring of `experiments/phase19_audit.py`, which wrote this file). 2 runs audited (TRIAL runs of Phase 17, not the subset); 0 records with an error.

## 1. Reproduction of the saved values

The copy of the report returns the saved diagnostic (verdict, S of the selected formula, size of the set, largest distance) in 2/2 (100%) runs. The J and the score of the selection are reproduced for 38/38 (100%) candidates, and the selected candidate is the saved one in 2/2 (100%) runs. The tables below use the 2 runs whose report is reproduced.

## 2. Counts by cell and by class of law

| Runs | N | Forms with an audited S | S minimum not reached (drop > 0.1) | of which reported infinite, audited finite | Largest finite drop of S | Numerically uncertain candidates (rule) | Forms entering / leaving the set | Runs with a change of the set | S audit alone: concordant to discordant / discordant to concordant / rejected to concordant / rejected to discordant | Candidates with an audited J | J minimum not reached | of which reported infinite, audited finite | Largest finite drop of J | Runs whose selected form changes | Both audits: positive verdict lost / gained | Runs whose verdict changes | Status: stable / uncertain / unstable |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 2 | 35 | 15 | 6 | 126.26 | 2 | 0 / 0 | 0 | 0 / 0 / 0 / 0 | 36 | 11 | 2 | 1352.72 | 0 | 0 / 0 | 0 | 1 / 1 / 0 |
| Cell D2 | 2 | 35 | 15 | 6 | 126.26 | 2 | 0 / 0 | 0 | 0 / 0 / 0 / 0 | 36 | 11 | 2 | 1352.72 | 0 | 0 / 0 | 0 | 1 / 1 / 0 |
| Laws: bump | 2 | 35 | 15 | 6 | 126.26 | 2 | 0 / 0 | 0 | 0 / 0 / 0 / 0 | 36 | 11 | 2 | 1352.72 | 0 | 0 / 0 | 0 | 1 / 1 / 0 |

"Entering / leaving": forms whose membership of the non-rejected set differs between the report and the audit (after both audits; with the selection unchanged a form can enter and cannot leave). The status is that of the rule in the docstring: unstable when the verdict or the selected form changes, uncertain when a minimum that matters is not reached and nothing changes, stable otherwise.

## 3. Positive verdicts before and after

| Verdict | Concordant runs | Selected function within 0.2 sd of the law | within 0.1 |
|---|---|---|---|
| As reported (V0) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| Audited S, selection as reported (V1) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| Audited J and S (V2) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |

Positive verdicts that the audit withdraws: 0, of which within 0.2 sd of the law: 0. Runs whose selected form changes: 0; in them the error of the selected function goes from a median of – to –.

## 4. Where the forms that enter the set were

No form enters the set under the audit of S.

Drop of the S minimum over the 35 audited forms: above 0.1 in 15, above 1 in 15, above 10 in 12 (an infinite reported value counts in each). Over the 14 forms that are in the set by either value: above 0.1 in 2, above 1 in 2. Differential evolution alone reaches the audited minimum (within 0.1) for 28/35 (80%) forms.

## 5. Time

Median seconds per run 559, mean 559, largest 623; total 0.31 worker-hours.

