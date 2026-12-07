# Phase 13: the identification report for the pool (four sources) on the one-regressor runs of Phase 12

688 runs (0 errors). Written by `experiments/phase13_poolreport.py --report`.

## 1. Verdict of the pool's report (trimmed distance, as the report computes it)

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| All one-regressor runs | concordant | 341 | 178/341 (52%) | 275/341 (81%) | 324/341 (95%) | 263/341 (77%) |
| All one-regressor runs | discordant | 308 | 62/308 (20%) | 81/308 (26%) | 177/308 (57%) | 171/308 (56%) |
| All one-regressor runs | rejected | 39 | 2/39 (5%) | 17/39 (44%) | 23/39 (59%) | 23/39 (59%) |
| Textbook laws, strong instruments | concordant | 176 | 111/176 (63%) | 144/176 (82%) | 167/176 (95%) | 176/176 (100%) |
| Textbook laws, strong instruments | discordant | 49 | 20/49 (41%) | 24/49 (49%) | 43/49 (88%) | 49/49 (100%) |
| Textbook laws, strong instruments | rejected | 15 | 2/15 (13%) | 10/15 (67%) | 13/15 (87%) | 15/15 (100%) |
| Textbook laws, weak instrument | discordant | 72 | 19/72 (26%) | 1/72 (1%) | 17/72 (24%) | 72/72 (100%) |
| Textbook laws, weak instrument | rejected | 8 | 0/8 (0%) | 0/8 (0%) | 0/8 (0%) | 8/8 (100%) |
| Held-out laws | concordant | 49 | 29/49 (59%) | 46/49 (94%) | 49/49 (100%) | 43/49 (88%) |
| Held-out laws | discordant | 30 | 1/30 (3%) | 10/30 (33%) | 28/30 (93%) | 14/30 (47%) |
| Held-out laws | rejected | 1 | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) |
| Random laws | concordant | 116 | 38/116 (33%) | 85/116 (73%) | 108/116 (93%) | 44/116 (38%) |
| Random laws | discordant | 157 | 22/157 (14%) | 46/157 (29%) | 89/157 (57%) | 36/157 (23%) |
| Random laws | rejected | 15 | 0/15 (0%) | 7/15 (47%) | 9/15 (60%) | 0/15 (0%) |

## 2. The same with the untrimmed distance

| Runs | Verdict | N | Form recovered | Within 0.1 sd of f0 | Within 0.2 sd of f0 | True form among the candidates |
|---|---|---|---|---|---|---|
| All one-regressor runs | concordant | 209 | 136/209 (65%) | 201/209 (96%) | 209/209 (100%) | 166/209 (79%) |
| All one-regressor runs | discordant | 440 | 104/440 (24%) | 155/440 (35%) | 292/440 (66%) | 268/440 (61%) |
| All one-regressor runs | rejected | 39 | 2/39 (5%) | 17/39 (44%) | 23/39 (59%) | 23/39 (59%) |
| Textbook laws, strong instruments | concordant | 125 | 104/125 (83%) | 120/125 (96%) | 125/125 (100%) | 125/125 (100%) |
| Textbook laws, strong instruments | discordant | 100 | 27/100 (27%) | 48/100 (48%) | 85/100 (85%) | 100/100 (100%) |
| Textbook laws, strong instruments | rejected | 15 | 2/15 (13%) | 10/15 (67%) | 13/15 (87%) | 15/15 (100%) |
| Textbook laws, weak instrument | discordant | 72 | 19/72 (26%) | 1/72 (1%) | 17/72 (24%) | 72/72 (100%) |
| Textbook laws, weak instrument | rejected | 8 | 0/8 (0%) | 0/8 (0%) | 0/8 (0%) | 8/8 (100%) |
| Held-out laws | concordant | 33 | 23/33 (70%) | 32/33 (97%) | 33/33 (100%) | 31/33 (94%) |
| Held-out laws | discordant | 46 | 7/46 (15%) | 24/46 (52%) | 44/46 (96%) | 26/46 (57%) |
| Held-out laws | rejected | 1 | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) |
| Random laws | concordant | 51 | 9/51 (18%) | 49/51 (96%) | 51/51 (100%) | 10/51 (20%) |
| Random laws | discordant | 222 | 51/222 (23%) | 82/222 (37%) | 146/222 (66%) | 70/222 (32%) |
| Random laws | rejected | 15 | 0/15 (0%) | 7/15 (47%) | 9/15 (60%) | 0/15 (0%) |

## 3. The pool's verdict against the method's on the same run

| Method \ Pool | concordant | discordant | rejected | Total |
|---|---|---|---|---|
| concordant | 309 | 55 | 7 | 371 |
| discordant | 21 | 226 | 1 | 248 |
| rejected | 11 | 27 | 31 | 69 |

Same selected formula as the method in 297/688 (43%) of runs. Median number of candidates 35; median number of other candidates in the confidence set, concordant runs: 14. Concordant runs with no other candidate in the set: 0.
