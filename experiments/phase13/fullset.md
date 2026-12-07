# Phase 13: the report over the whole accepted set

688 one-regressor runs of Phase 12 (0 errors), method's candidates. Written by `experiments/phase13_fullset.py --report`. The diameter is a lower bound (sampled); distances are the report's (5% trimmed, in sd of the reference function).

## 1. The verdict of the report and the verdict over the whole accepted set

| Report \ Whole set | concordant | discordant | rejected | Total |
|---|---|---|---|---|
| concordant | 237 | 134 | 0 | 371 |
| discordant | 11 | 237 | 0 | 248 |
| rejected | 0 | 0 | 69 | 69 |

| Verdict | N | Within 0.1 sd of the law | Within 0.2 sd | Form recovered | A candidate has the true form |
|---|---|---|---|---|---|
| Report: concordant | 371 | 292/371 (79%) | 352/371 (95%) | 197/371 (53%) | 240/371 (65%) |
| Whole set: concordant | 248 | 221/248 (89%) | 241/248 (97%) | 148/248 (60%) | 165/248 (67%) |
| Report concordant, whole set not | 134 | 80/134 (60%) | 121/134 (90%) | 50/134 (37%) | 77/134 (57%) |

Among the runs that the report calls concordant: the reported constants are not accepted by the AR test in 3/371 (1%); an accepted constant is at the bound of the parameter set in 86/371 (23%); the diameter exceeds 0.2 in 63/371 (17%) (median diameter 0.090, 90th percentile 0.212; report's own largest distance between fits, for comparison, is at most 0.2 by definition).

| Runs | N | Report concordant | Whole set concordant | of which within 0.2 sd |
|---|---|---|---|---|
| Textbook laws | 320 | 184 | 124 | 122/124 (98%) |
| Held-out laws | 80 | 50 | 34 | 34/34 (100%) |
| Random laws | 288 | 137 | 90 | 85/90 (94%) |

## 2. The event of the guarantee, as stated for the report that is computed

A candidate has the true form, the report says concordant, and the distance from the law to the reference function (10% trimmed, report's scale) exceeds 1.027 x 0.2: 0/688 (0%) of runs; the bound is 5%. The event with the untrimmed error in sd of the law above 0.2, which the tables of the evaluation use: 5/688 (1%).

Among the concordant runs, the 10%-trimmed distance in the report's scale is above 1.027 x 0.2 in 2/371 (1%); the untrimmed error in sd of the law is above 0.2 in 19/371 (5%).

## 2b. The threshold: how many runs get a positive verdict, and how accurate they are

Whole-set verdict at other thresholds on the diameter (the selected formula passes at its reported constants, no accepted constant at the bound, diameter at most the threshold). The threshold of the report, 0.2, was fixed in development; the grid here was not tuned.

| Threshold | Positive verdicts | Share of runs | Within the threshold of the law | Within 0.1 sd | Within 0.2 sd |
|---|---|---|---|---|---|
| 0.05 | 90 | 13% | 81/90 (90%) | 89/90 (99%) | 90/90 (100%) |
| 0.1 | 166 | 24% | 161/166 (97%) | 161/166 (97%) | 165/166 (99%) |
| 0.15 | 218 | 32% | 212/218 (97%) | 203/218 (93%) | 215/218 (99%) |
| 0.2 | 248 | 36% | 241/248 (97%) | 221/248 (89%) | 241/248 (97%) |
| 0.3 | 333 | 48% | 331/333 (99%) | 261/333 (78%) | 319/333 (96%) |
| 0.5 | 378 | 55% | 376/378 (99%) | 276/378 (73%) | 357/378 (94%) |
| 1.0 | 393 | 57% | 393/393 (100%) | 277/393 (70%) | 360/393 (92%) |

## 2c. Positive verdicts with and without a competitor in the set

| Runs reported as concordant | N | Within 0.1 sd | Within 0.2 sd | Whole set concordant |
|---|---|---|---|---|
| The selected form is the only form accepted | 21 | 18/21 (86%) | 19/21 (90%) | 21/21 (100%) |
| Other forms are accepted too | 350 | 274/350 (78%) | 333/350 (95%) | 216/350 (62%) |

## 3. What the sampling misses: a dense grid for forms with two constants

283 accepted two-constant forms in 105 runs of the subset. Sampled diameter over grid diameter (81 x 81 points over +-8 standard errors): median 1.01, 10th percentile 0.99, minimum 0.57; the sampled one is at least 0.9 of the grid one in 274/283 (97%). The grid is itself finite, so ratios above one occur (maximum 1.98). Forms for which the grid diameter exceeds 0.2 and the sampled one does not: 0 of 283.

Median seconds per run 16.0.
