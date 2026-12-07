# Phase 13: the search repeated on the same data

Subset, fixed by rule before any result was read: the one-regressor runs of Phase 12 with the lowest seeds of each cell (grid, design, law): seeds 100–103 in the grids `fresh` (laws of the menu; designs D1, D2, D3, D5) and `held` (held-out laws; D1), seeds 100–102 in the grid `random` (random laws; D1, D9). 152 runs.

Runs with the four searches scored: 152 of 152.

What is computed. Repetition 0 is the search of Phase 12; repetitions 1–3 are three further plain PySR searches on the same data (same seed of the data, same search settings, no random_state), each scored as arm (c) of Phase 12: plain front plus the eleven templates, refit by GMM with the same starts, selected by the criterion, with the identification report. For each run, over its four searches:

- form: whether the selected formulas have the same form, by `phase12_apps.same_form` (the formulas with their constants replaced by parameters, `symiv.expressions.parametrize`, are the same expression). Two algebraically equivalent ways of writing a function count as different forms, so agreement in form is understated; the distance below does not have this limit;
- recovery of the form (`symiv.recovery.form_recovered`, the primary outcome of Phase 12) and the verdict of the report (code names: `identified`, `weakly identified`, `rejected`);
- distance: the largest of the six pairwise RMS distances between the four selected functions (after the refit) over the sample x, divided by sd(y); and the same divided by the scale the identification report uses for its own distances, taken at repetition 0 (the sd of the selected function over the sample, not below 0.1 sd(y));
- source: whether the selected candidate is a formula of the front or a template. A template is the same candidate whatever the search returns; that it is the one selected still depends on no formula of the front having a lower criterion.

Strong and weak instruments: design D5 is the weak one; every other design counts as strong.

## 1. All runs of the subset

### Form of the selected formula across the four searches

| Runs | n | All four the same | Three of four | Two and two | Two the same, two others | All different |
|---|---|---|---|---|---|---|
| All | 152 | 78/152 (51%) | 29/152 (19%) | 6/152 (4%) | 26/152 (17%) | 13/152 (9%) |
| fresh | 64 | 44/64 (69%) | 12/64 (19%) | 3/64 (5%) | 4/64 (6%) | 1/64 (2%) |
| held | 16 | 11/16 (69%) | 4/16 (25%) | 1/16 (6%) | 0/16 (0%) | 0/16 (0%) |
| random | 72 | 23/72 (32%) | 13/72 (18%) | 2/72 (3%) | 22/72 (31%) | 12/72 (17%) |
| Strong instruments (not D5) | 136 | 70/136 (51%) | 23/136 (17%) | 6/136 (4%) | 24/136 (18%) | 13/136 (10%) |
| Weak instruments (D5) | 16 | 8/16 (50%) | 6/16 (38%) | 0/16 (0%) | 2/16 (12%) | 0/16 (0%) |

### Recovery of the form

| Runs | n | Same in all four | Recovered in all four | In none | Rate, repetition 0 | Repetition 1 | Repetition 2 | Repetition 3 |
|---|---|---|---|---|---|---|---|---|
| All | 152 | 143/152 (94%) | 46/152 (30%) | 97/152 (64%) | 51/152 (34%) | 53/152 (35%) | 52/152 (34%) | 49/152 (32%) |
| fresh | 64 | 59/64 (92%) | 37/64 (58%) | 22/64 (34%) | 38/64 (59%) | 41/64 (64%) | 40/64 (62%) | 40/64 (62%) |
| held | 16 | 15/16 (94%) | 7/16 (44%) | 8/16 (50%) | 8/16 (50%) | 8/16 (50%) | 8/16 (50%) | 7/16 (44%) |
| random | 72 | 69/72 (96%) | 2/72 (3%) | 67/72 (93%) | 5/72 (7%) | 4/72 (6%) | 4/72 (6%) | 2/72 (3%) |
| Strong instruments (not D5) | 136 | 128/136 (94%) | 41/136 (30%) | 87/136 (64%) | 46/136 (34%) | 47/136 (35%) | 46/136 (34%) | 43/136 (32%) |
| Weak instruments (D5) | 16 | 15/16 (94%) | 5/16 (31%) | 10/16 (62%) | 5/16 (31%) | 6/16 (38%) | 6/16 (38%) | 6/16 (38%) |

### Verdict

| Runs | n | Same in all four | Three of four | Fewer |
|---|---|---|---|---|
| All | 152 | 121/152 (80%) | 20/152 (13%) | 11/152 (7%) |
| fresh | 64 | 59/64 (92%) | 3/64 (5%) | 2/64 (3%) |
| held | 16 | 15/16 (94%) | 1/16 (6%) | 0/16 (0%) |
| random | 72 | 47/72 (65%) | 16/72 (22%) | 9/72 (12%) |
| Strong instruments (not D5) | 136 | 105/136 (77%) | 20/136 (15%) | 11/136 (8%) |
| Weak instruments (D5) | 16 | 16/16 (100%) | 0/16 (0%) | 0/16 (0%) |

Verdict in repetition 0 (rows) against the verdicts of repetitions 1–3 pooled (columns; three per run; percentages of the row):

| Repetition 0 | Runs | identified | weakly identified | rejected |
|---|---|---|---|---|
| identified | 82 | 234/246 (95%) | 9/246 (4%) | 3/246 (1%) |
| weakly identified | 57 | 9/171 (5%) | 153/171 (89%) | 9/171 (5%) |
| rejected | 13 | 9/39 (23%) | 8/39 (21%) | 22/39 (56%) |

### Distance between the selected functions

Largest pairwise RMS distance among the four selected functions over the sample x, divided by sd(y):

| Runs | n | Median | 75th pct | 90th pct | Maximum | All four within 0.1 | Within 0.2 |
|---|---|---|---|---|---|---|---|
| All | 152 | 0.000 | 0.078 | 0.201 | 0.765 | 124/152 (82%) | 136/152 (89%) |
| fresh | 64 | 0.000 | 0.000 | 0.019 | 0.509 | 60/64 (94%) | 63/64 (98%) |
| held | 16 | 0.000 | 0.022 | 0.101 | 0.104 | 14/16 (88%) | 16/16 (100%) |
| random | 72 | 0.047 | 0.141 | 0.363 | 0.765 | 50/72 (69%) | 57/72 (79%) |
| Strong instruments (not D5) | 136 | 0.000 | 0.083 | 0.216 | 0.765 | 109/136 (80%) | 120/136 (88%) |
| Weak instruments (D5) | 16 | 0.000 | 0.000 | 0.000 | 0.199 | 15/16 (94%) | 16/16 (100%) |

Largest pairwise RMS distance among the four selected functions over the sample x, divided by the scale of the identification report at repetition 0:

| Runs | n | Median | 75th pct | 90th pct | Maximum | All four within 0.1 | Within 0.2 |
|---|---|---|---|---|---|---|---|
| All | 152 | 0.000 | 0.091 | 0.316 | 1.340 | 115/152 (76%) | 132/152 (87%) |
| fresh | 64 | 0.000 | 0.000 | 0.019 | 0.765 | 60/64 (94%) | 62/64 (97%) |
| held | 16 | 0.000 | 0.028 | 0.155 | 0.180 | 13/16 (81%) | 16/16 (100%) |
| random | 72 | 0.059 | 0.186 | 0.505 | 1.340 | 42/72 (58%) | 54/72 (75%) |
| Strong instruments (not D5) | 136 | 0.000 | 0.111 | 0.400 | 1.340 | 100/136 (74%) | 117/136 (86%) |
| Weak instruments (D5) | 16 | 0.000 | 0.000 | 0.000 | 0.246 | 15/16 (94%) | 15/16 (94%) |

### Source of the selected candidate

| Runs | n | Selections (4 per run) that are templates | Runs with a template in all four | Runs with a front formula in all four | Selections whose form is that of a template |
|---|---|---|---|---|---|
| All | 152 | 218/608 (36%) | 44/152 (29%) | 81/152 (53%) | 287/608 (47%) |
| fresh | 64 | 125/256 (49%) | 27/64 (42%) | 24/64 (38%) | 192/256 (75%) |
| held | 16 | 11/64 (17%) | 2/16 (12%) | 12/16 (75%) | 11/64 (17%) |
| random | 72 | 82/288 (28%) | 15/72 (21%) | 45/72 (62%) | 84/288 (29%) |
| Strong instruments (not D5) | 136 | 205/544 (38%) | 41/136 (30%) | 69/136 (51%) | 261/544 (48%) |
| Weak instruments (D5) | 16 | 13/64 (20%) | 3/16 (19%) | 12/16 (75%) | 26/64 (41%) |

## 2. Runs whose repetition-0 verdict is `identified`

### Form of the selected formula across the four searches

| Runs | n | All four the same | Three of four | Two and two | Two the same, two others | All different |
|---|---|---|---|---|---|---|
| All | 82 | 47/82 (57%) | 17/82 (21%) | 2/82 (2%) | 10/82 (12%) | 6/82 (7%) |
| fresh | 36 | 28/36 (78%) | 5/36 (14%) | 1/36 (3%) | 1/36 (3%) | 1/36 (3%) |
| held | 11 | 8/11 (73%) | 3/11 (27%) | 0/11 (0%) | 0/11 (0%) | 0/11 (0%) |
| random | 35 | 11/35 (31%) | 9/35 (26%) | 1/35 (3%) | 9/35 (26%) | 5/35 (14%) |
| Strong instruments (not D5) | 82 | 47/82 (57%) | 17/82 (21%) | 2/82 (2%) | 10/82 (12%) | 6/82 (7%) |

### Recovery of the form

| Runs | n | Same in all four | Recovered in all four | In none | Rate, repetition 0 | Repetition 1 | Repetition 2 | Repetition 3 |
|---|---|---|---|---|---|---|---|---|
| All | 82 | 78/82 (95%) | 37/82 (45%) | 41/82 (50%) | 40/82 (49%) | 41/82 (50%) | 40/82 (49%) | 37/82 (45%) |
| fresh | 36 | 35/36 (97%) | 28/36 (78%) | 7/36 (19%) | 28/36 (78%) | 29/36 (81%) | 28/36 (78%) | 28/36 (78%) |
| held | 11 | 10/11 (91%) | 7/11 (64%) | 3/11 (27%) | 8/11 (73%) | 8/11 (73%) | 8/11 (73%) | 7/11 (64%) |
| random | 35 | 33/35 (94%) | 2/35 (6%) | 31/35 (89%) | 4/35 (11%) | 4/35 (11%) | 4/35 (11%) | 2/35 (6%) |
| Strong instruments (not D5) | 82 | 78/82 (95%) | 37/82 (45%) | 41/82 (50%) | 40/82 (49%) | 41/82 (50%) | 40/82 (49%) | 37/82 (45%) |

### Verdict

| Runs | n | Same in all four | Three of four | Fewer |
|---|---|---|---|---|
| All | 82 | 70/82 (85%) | 12/82 (15%) | 0/82 (0%) |
| fresh | 36 | 35/36 (97%) | 1/36 (3%) | 0/36 (0%) |
| held | 11 | 10/11 (91%) | 1/11 (9%) | 0/11 (0%) |
| random | 35 | 25/35 (71%) | 10/35 (29%) | 0/35 (0%) |
| Strong instruments (not D5) | 82 | 70/82 (85%) | 12/82 (15%) | 0/82 (0%) |

Verdict in repetition 0 (rows) against the verdicts of repetitions 1–3 pooled (columns; three per run; percentages of the row):

| Repetition 0 | Runs | identified | weakly identified | rejected |
|---|---|---|---|---|
| identified | 82 | 234/246 (95%) | 9/246 (4%) | 3/246 (1%) |
| weakly identified | 0 | – | – | – |
| rejected | 0 | – | – | – |

### Distance between the selected functions

Largest pairwise RMS distance among the four selected functions over the sample x, divided by sd(y):

| Runs | n | Median | 75th pct | 90th pct | Maximum | All four within 0.1 | Within 0.2 |
|---|---|---|---|---|---|---|---|
| All | 82 | 0.000 | 0.040 | 0.100 | 0.228 | 74/82 (90%) | 80/82 (98%) |
| fresh | 36 | 0.000 | 0.000 | 0.000 | 0.108 | 35/36 (97%) | 36/36 (100%) |
| held | 11 | 0.000 | 0.005 | 0.099 | 0.104 | 10/11 (91%) | 11/11 (100%) |
| random | 35 | 0.037 | 0.090 | 0.138 | 0.228 | 29/35 (83%) | 33/35 (94%) |
| Strong instruments (not D5) | 82 | 0.000 | 0.040 | 0.100 | 0.228 | 74/82 (90%) | 80/82 (98%) |

Largest pairwise RMS distance among the four selected functions over the sample x, divided by the scale of the identification report at repetition 0:

| Runs | n | Median | 75th pct | 90th pct | Maximum | All four within 0.1 | Within 0.2 |
|---|---|---|---|---|---|---|---|
| All | 82 | 0.000 | 0.041 | 0.135 | 0.480 | 69/82 (84%) | 79/82 (96%) |
| fresh | 36 | 0.000 | 0.000 | 0.000 | 0.112 | 35/36 (97%) | 36/36 (100%) |
| held | 11 | 0.000 | 0.005 | 0.134 | 0.180 | 9/11 (82%) | 11/11 (100%) |
| random | 35 | 0.040 | 0.121 | 0.177 | 0.480 | 25/35 (71%) | 32/35 (91%) |
| Strong instruments (not D5) | 82 | 0.000 | 0.041 | 0.135 | 0.480 | 69/82 (84%) | 79/82 (96%) |

### Source of the selected candidate

| Runs | n | Selections (4 per run) that are templates | Runs with a template in all four | Runs with a front formula in all four | Selections whose form is that of a template |
|---|---|---|---|---|---|
| All | 82 | 99/328 (30%) | 22/82 (27%) | 50/82 (61%) | 152/328 (46%) |
| fresh | 36 | 72/144 (50%) | 16/36 (44%) | 12/36 (33%) | 125/144 (87%) |
| held | 11 | 1/44 (2%) | 0/11 (0%) | 10/11 (91%) | 1/44 (2%) |
| random | 35 | 26/140 (19%) | 6/35 (17%) | 28/35 (80%) | 26/140 (19%) |
| Strong instruments (not D5) | 82 | 99/328 (30%) | 22/82 (27%) | 50/82 (61%) | 152/328 (46%) |

## 3. Compute

Median seconds per search 32, per scoring (refits and report) 14; two worker processes on a shared four-core laptop.
