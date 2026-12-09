# Phase 17: the amended verdict on thirty-two new laws, with other baselines, candidate sets and a second search

1420 runs analysed of 1420 in the design (0 records with an error). Written by `experiments/phase17.py --part report`; the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample or the derivative is named. The amended verdict is positive when the report is concordant and the control-function deviation is at most 0.1.

## 1. Primary outcomes, laws outside the class

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All (P1) | 1120 | 637 | 178/637 (28%) | 420/637 (66%) | 347 | 147/347 (42%) | 301/347 (87%) | 119 | 171 |

P2. Laws with at least one amended positive verdict: 29 of 32. Mean over these laws of the share within 0.2: 71.7%. Laws with at least one amended positive verdict farther than 0.2: 14.

## 2. Verdicts against errors, laws outside the class

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 347/1120 (31%) | 147 | 154 | 46 |
| Positive, withheld by the check | 290/1120 (26%) | 31 | 88 | 171 |
| Discordant | 334/1120 (30%) | 18 | 88 | 228 |
| Rejected | 149/1120 (13%) | 13 | 27 | 109 |
| All | 1120/1120 (100%) | 209 | 357 | 554 |

Cell strong:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 64/160 (40%) | 27 | 31 | 6 |
| Positive, withheld by the check | 31/160 (19%) | 0 | 10 | 21 |
| Discordant | 51/160 (32%) | 3 | 16 | 32 |
| Rejected | 14/160 (9%) | 1 | 0 | 13 |
| All | 160/160 (100%) | 31 | 57 | 72 |

Cell D9:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 48/160 (30%) | 23 | 19 | 6 |
| Positive, withheld by the check | 39/160 (24%) | 1 | 10 | 28 |
| Discordant | 58/160 (36%) | 2 | 23 | 33 |
| Rejected | 15/160 (9%) | 1 | 4 | 10 |
| All | 160/160 (100%) | 27 | 56 | 77 |

Cell D7:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 39/160 (24%) | 13 | 17 | 9 |
| Positive, withheld by the check | 18/160 (11%) | 0 | 4 | 14 |
| Discordant | 77/160 (48%) | 0 | 14 | 63 |
| Rejected | 26/160 (16%) | 2 | 7 | 17 |
| All | 160/160 (100%) | 15 | 42 | 103 |

Cell D8:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 74/160 (46%) | 26 | 34 | 14 |
| Positive, withheld by the check | 22/160 (14%) | 0 | 4 | 18 |
| Discordant | 49/160 (31%) | 3 | 7 | 39 |
| Rejected | 15/160 (9%) | 0 | 1 | 14 |
| All | 160/160 (100%) | 29 | 46 | 85 |

Cell het:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 13/160 (8%) | 6 | 6 | 1 |
| Positive, withheld by the check | 81/160 (51%) | 14 | 31 | 36 |
| Discordant | 44/160 (28%) | 1 | 12 | 31 |
| Rejected | 22/160 (14%) | 2 | 7 | 13 |
| All | 160/160 (100%) | 23 | 56 | 81 |

Cell D2:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 34/160 (21%) | 15 | 18 | 1 |
| Positive, withheld by the check | 73/160 (46%) | 16 | 20 | 37 |
| Discordant | 34/160 (21%) | 7 | 10 | 17 |
| Rejected | 19/160 (12%) | 2 | 4 | 13 |
| All | 160/160 (100%) | 40 | 52 | 68 |

Cell strong8:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 75/160 (47%) | 37 | 29 | 9 |
| Positive, withheld by the check | 26/160 (16%) | 0 | 9 | 17 |
| Discordant | 21/160 (13%) | 2 | 6 | 13 |
| Rejected | 38/160 (24%) | 5 | 4 | 29 |
| All | 160/160 (100%) | 44 | 48 | 68 |

## 3. By cell, by family and by law

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Cell strong | 160 | 95 | 27/95 (28%) | 68/95 (72%) | 64 | 27/64 (42%) | 58/64 (91%) | 10 | 21 |
| Cell D9 | 160 | 87 | 24/87 (28%) | 53/87 (61%) | 48 | 23/48 (48%) | 42/48 (88%) | 11 | 28 |
| Cell D7 | 160 | 57 | 13/57 (23%) | 34/57 (60%) | 39 | 13/39 (33%) | 30/39 (77%) | 4 | 14 |
| Cell D8 | 160 | 96 | 26/96 (27%) | 64/96 (67%) | 74 | 26/74 (35%) | 60/74 (81%) | 4 | 18 |
| Cell het | 160 | 94 | 20/94 (21%) | 57/94 (61%) | 13 | 6/13 (46%) | 12/13 (92%) | 45 | 36 |
| Cell D2 | 160 | 107 | 31/107 (29%) | 69/107 (64%) | 34 | 15/34 (44%) | 33/34 (97%) | 36 | 37 |
| Cell strong8 | 160 | 101 | 37/101 (37%) | 75/101 (74%) | 75 | 37/75 (49%) | 66/75 (88%) | 9 | 17 |

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Family wave | 280 | 180 | 88/180 (49%) | 150/180 (83%) | 100 | 66/100 (66%) | 97/100 (97%) | 53 | 27 |
| Family step | 280 | 118 | 43/118 (36%) | 71/118 (60%) | 58 | 36/58 (62%) | 55/58 (95%) | 16 | 44 |
| Family level | 280 | 123 | 23/123 (19%) | 83/123 (67%) | 64 | 22/64 (34%) | 55/64 (86%) | 28 | 31 |
| Family bump | 280 | 216 | 24/216 (11%) | 116/216 (54%) | 125 | 23/125 (18%) | 94/125 (75%) | 22 | 69 |

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| p17_wave_025a | 35 | 29 | 0/29 (0%) | 29/29 (100%) | 14 | 0/14 (0%) | 14/14 (100%) | 15 | 0 |
| p17_wave_025b | 35 | 29 | 28/29 (97%) | 29/29 (100%) | 25 | 25/25 (100%) | 25/25 (100%) | 4 | 0 |
| p17_wave_050a | 35 | 31 | 26/31 (84%) | 31/31 (100%) | 21 | 17/21 (81%) | 21/21 (100%) | 10 | 0 |
| p17_wave_050b | 35 | 34 | 34/34 (100%) | 34/34 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 10 | 0 |
| p17_wave_100a | 35 | 10 | 0/10 (0%) | 5/10 (50%) | 3 | 0/3 (0%) | 1/3 (33%) | 4 | 3 |
| p17_wave_100b | 35 | 13 | 0/13 (0%) | 2/13 (15%) | 1 | 0/1 (0%) | 0/1 (0%) | 2 | 10 |
| p17_wave_150a | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 0 | – | – | 1 | 10 |
| p17_wave_150b | 35 | 23 | 0/23 (0%) | 19/23 (83%) | 12 | 0/12 (0%) | 12/12 (100%) | 7 | 4 |
| p17_step_1 | 35 | 18 | 0/18 (0%) | 7/18 (39%) | 6 | 0/6 (0%) | 5/6 (83%) | 2 | 10 |
| p17_step_2 | 35 | 17 | 0/17 (0%) | 0/17 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 16 |
| p17_step_3 | 35 | 6 | 0/6 (0%) | 0/6 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 5 |
| p17_step_4 | 35 | 35 | 27/35 (77%) | 35/35 (100%) | 25 | 20/25 (80%) | 25/25 (100%) | 10 | 0 |
| p17_step_5 | 35 | 6 | 0/6 (0%) | 1/6 (17%) | 0 | – | – | 1 | 5 |
| p17_step_6 | 35 | 10 | 0/10 (0%) | 2/10 (20%) | 0 | – | – | 2 | 8 |
| p17_step_7 | 35 | 24 | 16/24 (67%) | 24/24 (100%) | 24 | 16/24 (67%) | 24/24 (100%) | 0 | 0 |
| p17_step_8 | 35 | 2 | 0/2 (0%) | 2/2 (100%) | 1 | 0/1 (0%) | 1/1 (100%) | 1 | 0 |
| p17_level_1 | 35 | 22 | 14/22 (64%) | 20/22 (91%) | 22 | 14/22 (64%) | 20/22 (91%) | 0 | 0 |
| p17_level_2 | 35 | 20 | 6/20 (30%) | 19/20 (95%) | 11 | 6/11 (55%) | 11/11 (100%) | 8 | 1 |
| p17_level_3 | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 2 | 0/2 (0%) | 1/2 (50%) | 0 | 9 |
| p17_level_4 | 35 | 26 | 1/26 (4%) | 22/26 (85%) | 20 | 1/20 (5%) | 18/20 (90%) | 4 | 2 |
| p17_level_5 | 35 | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 0/1 (0%) | 1/1 (100%) | 0 | 3 |
| p17_level_6 | 35 | 11 | 0/11 (0%) | 2/11 (18%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 8 |
| p17_level_7 | 35 | 8 | 0/8 (0%) | 2/8 (25%) | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 3 |
| p17_level_8 | 35 | 21 | 2/21 (10%) | 16/21 (76%) | 2 | 1/2 (50%) | 2/2 (100%) | 14 | 5 |
| p17_bump_1 | 35 | 22 | 1/22 (5%) | 2/22 (9%) | 2 | 1/2 (50%) | 2/2 (100%) | 0 | 20 |
| p17_bump_2 | 35 | 25 | 0/25 (0%) | 0/25 (0%) | 6 | 0/6 (0%) | 0/6 (0%) | 0 | 19 |
| p17_bump_3 | 35 | 29 | 8/29 (28%) | 28/29 (97%) | 23 | 8/23 (35%) | 23/23 (100%) | 5 | 1 |
| p17_bump_4 | 35 | 20 | 8/20 (40%) | 17/20 (85%) | 14 | 8/14 (57%) | 13/14 (93%) | 4 | 2 |
| p17_bump_5 | 35 | 27 | 7/27 (26%) | 27/27 (100%) | 22 | 6/22 (27%) | 22/22 (100%) | 5 | 0 |
| p17_bump_6 | 35 | 34 | 0/34 (0%) | 34/34 (100%) | 29 | 0/29 (0%) | 29/29 (100%) | 5 | 0 |
| p17_bump_7 | 35 | 31 | 0/31 (0%) | 0/31 (0%) | 21 | 0/21 (0%) | 0/21 (0%) | 0 | 10 |
| p17_bump_8 | 35 | 28 | 0/28 (0%) | 8/28 (29%) | 8 | 0/8 (0%) | 5/8 (62%) | 3 | 17 |

Where the condition holds: the check keeps 256/294 (87%) of the report's positive verdicts that are within 0.2.
Where the condition fails: the check keeps 45/126 (36%) of the report's positive verdicts that are within 0.2.

## 4. The stricter verdict over the whole accepted set, laws outside the class

Computed for 637 of the 637 runs that the report calls concordant. Positive over the whole set: 291, of which within 0.2: 208/291 (71%). Positive over the whole set and passing the check: 174, of which within 0.2: 156/174 (90%).

## 5. The textbook laws

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 140 | 88 | 82/88 (93%) | 83/88 (94%) | 81 | 78/81 (96%) | 78/81 (96%) | 5 | 2 |
| Cell strong | 20 | 14 | 12/14 (86%) | 12/14 (86%) | 14 | 12/14 (86%) | 12/14 (86%) | 0 | 0 |
| Cell D9 | 20 | 14 | 13/14 (93%) | 13/14 (93%) | 14 | 13/14 (93%) | 13/14 (93%) | 0 | 0 |
| Cell D7 | 20 | 10 | 10/10 (100%) | 10/10 (100%) | 10 | 10/10 (100%) | 10/10 (100%) | 0 | 0 |
| Cell D8 | 20 | 9 | 9/9 (100%) | 9/9 (100%) | 9 | 9/9 (100%) | 9/9 (100%) | 0 | 0 |
| Cell het | 20 | 13 | 10/13 (77%) | 11/13 (85%) | 6 | 6/6 (100%) | 6/6 (100%) | 5 | 2 |
| Cell D2 | 20 | 12 | 12/12 (100%) | 12/12 (100%) | 12 | 12/12 (100%) | 12/12 (100%) | 0 | 0 |
| Cell strong8 | 20 | 16 | 16/16 (100%) | 16/16 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 0 | 0 |

Where the condition holds the check keeps 63/63 (100%) of the report's positive verdicts.

## 6. The method against the baselines, laws outside the class

Error in the sample:

| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | Median: method | baseline | 90th percentile: method | baseline |
|---|---|---|---|---|---|---|---|---|---|
| n = 2,000, six cells | 960 | cross-validated sieve | 463/960 (48%) | 0.287 | 14 of 32 | 0.204 | 0.212 | 0.629 | 0.541 |
| n = 2,000, six cells | 960 | penalized sieve | 442/960 (46%) | 0.0155 | 11 of 32 | 0.204 | 0.210 | 0.629 | 0.557 |
| n = 2,000, six cells | 960 | kernel IV | 797/960 (83%) | 7.55e-101 | 29 of 32 | 0.204 | 0.403 | 0.629 | 1.358 |
| n = 2,000, six cells | 960 | control-function spline (assumes the condition) | 185/960 (19%) | 1.94e-86 | 0 of 32 | 0.204 | 0.122 | 0.629 | 0.285 |
| Cell strong | 160 | cross-validated sieve | 68/160 (42%) | 0.0687 | 13 of 32 | 0.180 | 0.179 | 0.794 | 0.468 |
| Cell strong | 160 | penalized sieve | 50/160 (31%) | 2.39e-06 | 8 of 32 | 0.180 | 0.153 | 0.794 | 0.344 |
| Cell strong | 160 | kernel IV | 133/160 (83%) | 4.98e-18 | 25 of 32 | 0.180 | 0.312 | 0.794 | 0.803 |
| Cell strong | 160 | control-function spline (assumes the condition) | 0/160 (0%) | 1.37e-48 | 0 of 32 | 0.180 | 0.057 | 0.794 | 0.232 |
| Cell D9 | 160 | cross-validated sieve | 44/160 (28%) | 1.13e-08 | 6 of 32 | 0.198 | 0.169 | 0.728 | 0.448 |
| Cell D9 | 160 | penalized sieve | 46/160 (29%) | 7.59e-08 | 9 of 32 | 0.198 | 0.174 | 0.728 | 0.374 |
| Cell D9 | 160 | kernel IV | 129/160 (81%) | 2.06e-15 | 27 of 32 | 0.198 | 0.331 | 0.728 | 0.930 |
| Cell D9 | 160 | control-function spline (assumes the condition) | 1/160 (1%) | 2.2e-46 | 0 of 32 | 0.198 | 0.061 | 0.728 | 0.231 |
| Cell D7 | 160 | cross-validated sieve | 121/160 (76%) | 5.7e-11 | 25 of 32 | 0.261 | 0.428 | 0.731 | 0.788 |
| Cell D7 | 160 | penalized sieve | 83/160 (52%) | 0.693 | 17 of 32 | 0.261 | 0.269 | 0.731 | 0.710 |
| Cell D7 | 160 | kernel IV | 142/160 (89%) | 4.27e-25 | 31 of 32 | 0.261 | 0.553 | 0.731 | 8.462 |
| Cell D7 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.261 | 0.107 | 0.731 | 0.246 |
| Cell D8 | 160 | cross-validated sieve | 98/160 (61%) | 0.00549 | 23 of 32 | 0.212 | 0.243 | 0.647 | 0.605 |
| Cell D8 | 160 | penalized sieve | 112/160 (70%) | 4.51e-07 | 24 of 32 | 0.212 | 0.305 | 0.647 | 0.934 |
| Cell D8 | 160 | kernel IV | 138/160 (86%) | 9.84e-22 | 28 of 32 | 0.212 | 0.582 | 0.647 | 0.866 |
| Cell D8 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.212 | 0.086 | 0.647 | 0.205 |
| Cell het | 160 | cross-validated sieve | 76/160 (48%) | 0.58 | 14 of 32 | 0.206 | 0.219 | 0.604 | 0.550 |
| Cell het | 160 | penalized sieve | 76/160 (48%) | 0.58 | 15 of 32 | 0.206 | 0.218 | 0.604 | 0.504 |
| Cell het | 160 | kernel IV | 114/160 (71%) | 7.59e-08 | 23 of 32 | 0.206 | 0.314 | 0.604 | 0.708 |
| Cell het | 160 | control-function spline (assumes the condition) | 107/160 (67%) | 2.36e-05 | 21 of 32 | 0.206 | 0.262 | 0.604 | 0.615 |
| Cell D2 | 160 | cross-validated sieve | 56/160 (35%) | 0.000183 | 9 of 32 | 0.179 | 0.144 | 0.384 | 0.273 |
| Cell D2 | 160 | penalized sieve | 75/160 (47%) | 0.477 | 16 of 32 | 0.179 | 0.176 | 0.384 | 0.423 |
| Cell D2 | 160 | kernel IV | 141/160 (88%) | 3.22e-24 | 29 of 32 | 0.179 | 0.421 | 0.384 | 8.653 |
| Cell D2 | 160 | control-function spline (assumes the condition) | 73/160 (46%) | 0.304 | 13 of 32 | 0.179 | 0.162 | 0.384 | 0.276 |
| Cell strong8 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 7 of 32 | 0.164 | 0.141 | 0.615 | 0.380 |
| Cell strong8 | 160 | penalized sieve | 53/160 (33%) | 2.36e-05 | 10 of 32 | 0.164 | 0.131 | 0.615 | 0.287 |
| Cell strong8 | 160 | kernel IV | 122/160 (76%) | 1.8e-11 | 25 of 32 | 0.164 | 0.283 | 0.615 | 0.891 |
| Cell strong8 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.164 | 0.053 | 0.615 | 0.240 |

Error on a fresh sample:

| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | Median: method | baseline | 90th percentile: method | baseline |
|---|---|---|---|---|---|---|---|---|---|
| n = 2,000, six cells | 960 | cross-validated sieve | 443/960 (46%) | 0.0184 | 10 of 32 | 0.205 | 0.209 | 0.663 | 0.545 |
| n = 2,000, six cells | 960 | penalized sieve | 444/960 (46%) | 0.0219 | 11 of 32 | 0.205 | 0.209 | 0.663 | 0.576 |
| n = 2,000, six cells | 960 | kernel IV | 785/960 (82%) | 8.32e-93 | 28 of 32 | 0.205 | 0.401 | 0.663 | 1.337 |
| n = 2,000, six cells | 960 | control-function spline (assumes the condition) | 199/960 (21%) | 5.25e-78 | 0 of 32 | 0.205 | 0.133 | 0.663 | 0.298 |
| Cell strong | 160 | cross-validated sieve | 67/160 (42%) | 0.0478 | 13 of 32 | 0.182 | 0.178 | 0.811 | 0.495 |
| Cell strong | 160 | penalized sieve | 50/160 (31%) | 2.39e-06 | 9 of 32 | 0.182 | 0.155 | 0.811 | 0.368 |
| Cell strong | 160 | kernel IV | 130/160 (81%) | 4.86e-16 | 25 of 32 | 0.182 | 0.314 | 0.811 | 0.811 |
| Cell strong | 160 | control-function spline (assumes the condition) | 1/160 (1%) | 2.2e-46 | 0 of 32 | 0.182 | 0.069 | 0.811 | 0.240 |
| Cell D9 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 6 of 32 | 0.206 | 0.174 | 0.724 | 0.466 |
| Cell D9 | 160 | penalized sieve | 47/160 (29%) | 1.88e-07 | 9 of 32 | 0.206 | 0.172 | 0.724 | 0.382 |
| Cell D9 | 160 | kernel IV | 126/160 (79%) | 1.25e-13 | 25 of 32 | 0.206 | 0.335 | 0.724 | 1.007 |
| Cell D9 | 160 | control-function spline (assumes the condition) | 1/160 (1%) | 2.2e-46 | 0 of 32 | 0.206 | 0.066 | 0.724 | 0.240 |
| Cell D7 | 160 | cross-validated sieve | 104/160 (65%) | 0.000183 | 23 of 32 | 0.261 | 0.384 | 0.891 | 0.802 |
| Cell D7 | 160 | penalized sieve | 84/160 (52%) | 0.58 | 19 of 32 | 0.261 | 0.269 | 0.891 | 0.695 |
| Cell D7 | 160 | kernel IV | 140/160 (88%) | 2.29e-23 | 31 of 32 | 0.261 | 0.524 | 0.891 | 7.999 |
| Cell D7 | 160 | control-function spline (assumes the condition) | 3/160 (2%) | 9.34e-43 | 0 of 32 | 0.261 | 0.112 | 0.891 | 0.274 |
| Cell D8 | 160 | cross-validated sieve | 95/160 (59%) | 0.0216 | 20 of 32 | 0.209 | 0.251 | 0.679 | 0.550 |
| Cell D8 | 160 | penalized sieve | 110/160 (69%) | 2.39e-06 | 24 of 32 | 0.209 | 0.306 | 0.679 | 0.867 |
| Cell D8 | 160 | kernel IV | 136/160 (85%) | 3.44e-20 | 28 of 32 | 0.209 | 0.543 | 0.679 | 0.827 |
| Cell D8 | 160 | control-function spline (assumes the condition) | 6/160 (4%) | 3.02e-38 | 1 of 32 | 0.209 | 0.089 | 0.679 | 0.230 |
| Cell het | 160 | cross-validated sieve | 75/160 (47%) | 0.477 | 15 of 32 | 0.207 | 0.209 | 0.695 | 0.538 |
| Cell het | 160 | penalized sieve | 76/160 (48%) | 0.58 | 16 of 32 | 0.207 | 0.216 | 0.695 | 0.482 |
| Cell het | 160 | kernel IV | 115/160 (72%) | 2.98e-08 | 23 of 32 | 0.207 | 0.321 | 0.695 | 0.752 |
| Cell het | 160 | control-function spline (assumes the condition) | 113/160 (71%) | 1.88e-07 | 23 of 32 | 0.207 | 0.273 | 0.695 | 0.636 |
| Cell D2 | 160 | cross-validated sieve | 56/160 (35%) | 0.000183 | 9 of 32 | 0.183 | 0.154 | 0.395 | 0.280 |
| Cell D2 | 160 | penalized sieve | 77/160 (48%) | 0.693 | 17 of 32 | 0.183 | 0.180 | 0.395 | 0.458 |
| Cell D2 | 160 | kernel IV | 138/160 (86%) | 9.84e-22 | 29 of 32 | 0.183 | 0.437 | 0.395 | 11.317 |
| Cell D2 | 160 | control-function spline (assumes the condition) | 75/160 (47%) | 0.477 | 15 of 32 | 0.183 | 0.172 | 0.395 | 0.287 |
| Cell strong8 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 8 of 32 | 0.163 | 0.139 | 0.613 | 0.395 |
| Cell strong8 | 160 | penalized sieve | 51/160 (32%) | 5.27e-06 | 10 of 32 | 0.163 | 0.131 | 0.613 | 0.288 |
| Cell strong8 | 160 | kernel IV | 124/160 (78%) | 1.61e-12 | 25 of 32 | 0.163 | 0.279 | 0.613 | 0.851 |
| Cell strong8 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.163 | 0.052 | 0.613 | 0.237 |

Error derivative:

| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | Median: method | baseline | 90th percentile: method | baseline |
|---|---|---|---|---|---|---|---|---|---|
| n = 2,000, six cells | 960 | cross-validated sieve | 325/960 (34%) | 8.17e-24 | 6 of 32 | 0.513 | 0.480 | 1.000 | 0.847 |
| n = 2,000, six cells | 960 | penalized sieve | 547/960 (57%) | 1.71e-05 | 22 of 32 | 0.513 | 0.587 | 1.000 | 1.758 |
| n = 2,000, six cells | 960 | kernel IV | 704/960 (73%) | 5.64e-49 | 24 of 32 | 0.513 | 0.766 | 1.000 | 3.231 |
| n = 2,000, six cells | 960 | control-function spline (assumes the condition) | 79/960 (8%) | 3.69e-172 | 0 of 32 | 0.513 | 0.279 | 1.000 | 0.635 |
| Cell strong | 160 | cross-validated sieve | 51/160 (32%) | 5.27e-06 | 6 of 32 | 0.452 | 0.429 | 0.994 | 0.820 |
| Cell strong | 160 | penalized sieve | 73/160 (46%) | 0.304 | 13 of 32 | 0.452 | 0.487 | 0.994 | 0.915 |
| Cell strong | 160 | kernel IV | 115/160 (72%) | 2.98e-08 | 23 of 32 | 0.452 | 0.694 | 0.994 | 1.082 |
| Cell strong | 160 | control-function spline (assumes the condition) | 1/160 (1%) | 2.2e-46 | 0 of 32 | 0.452 | 0.186 | 0.994 | 0.593 |
| Cell D9 | 160 | cross-validated sieve | 37/160 (23%) | 5.47e-12 | 3 of 32 | 0.514 | 0.418 | 1.000 | 0.812 |
| Cell D9 | 160 | penalized sieve | 66/160 (41%) | 0.0325 | 10 of 32 | 0.514 | 0.492 | 1.000 | 0.964 |
| Cell D9 | 160 | kernel IV | 116/160 (72%) | 1.13e-08 | 25 of 32 | 0.514 | 0.721 | 1.000 | 1.229 |
| Cell D9 | 160 | control-function spline (assumes the condition) | 1/160 (1%) | 2.2e-46 | 0 of 32 | 0.514 | 0.186 | 1.000 | 0.593 |
| Cell D7 | 160 | cross-validated sieve | 66/160 (41%) | 0.0325 | 11 of 32 | 0.536 | 0.515 | 1.003 | 0.869 |
| Cell D7 | 160 | penalized sieve | 107/160 (67%) | 2.36e-05 | 23 of 32 | 0.536 | 0.687 | 1.003 | 2.284 |
| Cell D7 | 160 | kernel IV | 117/160 (73%) | 4.19e-09 | 24 of 32 | 0.536 | 0.784 | 1.003 | 10.552 |
| Cell D7 | 160 | control-function spline (assumes the condition) | 6/160 (4%) | 3.02e-38 | 0 of 32 | 0.536 | 0.253 | 1.003 | 0.629 |
| Cell D8 | 160 | cross-validated sieve | 82/160 (51%) | 0.813 | 17 of 32 | 0.558 | 0.601 | 1.075 | 1.203 |
| Cell D8 | 160 | penalized sieve | 122/160 (76%) | 1.8e-11 | 25 of 32 | 0.558 | 0.789 | 1.075 | 7.358 |
| Cell D8 | 160 | kernel IV | 130/160 (81%) | 4.86e-16 | 27 of 32 | 0.558 | 1.099 | 1.075 | 2.805 |
| Cell D8 | 160 | control-function spline (assumes the condition) | 4/160 (2%) | 3.69e-41 | 1 of 32 | 0.558 | 0.259 | 1.075 | 0.686 |
| Cell het | 160 | cross-validated sieve | 53/160 (33%) | 2.36e-05 | 11 of 32 | 0.512 | 0.480 | 1.089 | 0.840 |
| Cell het | 160 | penalized sieve | 83/160 (52%) | 0.693 | 19 of 32 | 0.512 | 0.591 | 1.089 | 1.033 |
| Cell het | 160 | kernel IV | 104/160 (65%) | 0.000183 | 23 of 32 | 0.512 | 0.643 | 1.089 | 1.078 |
| Cell het | 160 | control-function spline (assumes the condition) | 38/160 (24%) | 1.8e-11 | 7 of 32 | 0.512 | 0.367 | 1.089 | 0.663 |
| Cell D2 | 160 | cross-validated sieve | 36/160 (22%) | 1.61e-12 | 5 of 32 | 0.507 | 0.377 | 0.911 | 0.783 |
| Cell D2 | 160 | penalized sieve | 96/160 (60%) | 0.014 | 22 of 32 | 0.507 | 0.564 | 0.911 | 2.560 |
| Cell D2 | 160 | kernel IV | 122/160 (76%) | 1.8e-11 | 25 of 32 | 0.507 | 0.726 | 0.911 | 24.216 |
| Cell D2 | 160 | control-function spline (assumes the condition) | 29/160 (18%) | 1.1e-16 | 5 of 32 | 0.507 | 0.301 | 0.911 | 0.671 |
| Cell strong8 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 8 of 32 | 0.488 | 0.393 | 0.968 | 0.797 |
| Cell strong8 | 160 | penalized sieve | 69/160 (43%) | 0.0966 | 15 of 32 | 0.488 | 0.451 | 0.968 | 0.758 |
| Cell strong8 | 160 | kernel IV | 109/160 (68%) | 5.27e-06 | 20 of 32 | 0.488 | 0.629 | 0.968 | 1.916 |
| Cell strong8 | 160 | control-function spline (assumes the condition) | 3/160 (2%) | 9.34e-43 | 0 of 32 | 0.488 | 0.204 | 0.968 | 0.606 |

## 7. Candidate sets, laws outside the class, cells strong and D9

| Set | N | Method (c) closer | Set closer | Same error | Median error: (c) | set | Median on a fresh sample: (c) | set |
|---|---|---|---|---|---|---|---|---|
| (b) templates alone | 320 | 162 | 67 | 91 | 0.191 | 0.242 | 0.195 | 0.247 |
| (e) distilled + templates | 320 | 105 | 120 | 95 | 0.191 | 0.184 | 0.195 | 0.194 |
| (a) four sources | 320 | 57 | 110 | 153 | 0.191 | 0.175 | 0.195 | 0.186 |

Smallest error among the candidates of (c), all cells: median 0.163, against 0.197 for the selected formula; the best candidate is within 0.2 in 673/1120 (60%) of runs and within 0.1 in 319/1120 (28%); the selected formula in 566/1120 (51%) and 209/1120 (19%).

## 8. The second search, laws outside the class, cell strong

160 pairs of searches on the same sample. Same form selected: 59/160 (37%). The two selected functions within 0.1 sd of the law's sd of each other: 103/160 (64%); within 0.2: 124/160 (78%); median distance 0.000. Same verdict of the report: 123/160 (77%). Same amended verdict (positive or not): 148/160 (92%). Amended positive in both: 56, in one: 12, in neither: 92. Both within 0.2 of the law: 76/160 (48%); one of the two: 16.

## 9. First-stage F by cell

| Cell | N | Median first-stage F |
|---|---|---|
| Cell strong | 160 | 165 |
| Cell D9 | 160 | 165 |
| Cell D7 | 160 | 101 |
| Cell D8 | 160 | 160 |
| Cell het | 160 | 165 |
| Cell D2 | 160 | 146 |
| Cell strong8 | 160 | 425 |
