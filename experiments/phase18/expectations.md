# Phase 18: the expectations of the specification, scored from the records

Written by `experiments/phase18_expectations.py --part report` from `experiments/phase18/analysis.jsonl`, `arms.jsonl` and `runs.jsonl`. The expectations are quoted from the docstring of `experiments/phase18.py`. This scoring was written after the evaluation had finished; the expectations and the tables of `summary.md` were fixed before it. "Within 0.2" is error <= 0.2; "closer" is an error smaller by more than 1e-9 (a smaller difference is a tie), as in the report of `phase18.py`. Thresholds are compared on integers or unrounded numbers. Where the wording admits more than one reading each is computed: MET means that the expectation holds under every reading, NOT MET that a part of it fails under every reading, NOT DECIDABLE that the readings disagree. A number followed by `[summary X: ...]` was compared with the cell of section X of `summary.md`; a difference is marked DIFFERS.

512 samples analysed. Deviations of the reduced-form check are those of the records (the check as coded), except in the section on the stable version.

## Verdicts

| | Verdict | Deciding numbers | Rests on |
|---|---|---|---|
| P1 | **MET** | laws 15 of 20 (wording) / 12 of 20 (majority of runs), threshold 12; medians p3 0.295, b 0.512 | 320 runs, 20 laws x 16 |
| P2 | **NOT MET** — at least 80% of the positive verdicts within 0.2 fails | within 0.2: 43/56 (76.8%), threshold 80%; mean over 9 laws 80.6%, threshold 65% | 56 positive verdicts in 9 laws, of 320 runs |
| P3 | **NOT MET** — median of h_pen below that of the penalized sieve fails; more runs within 0.2 than the penalized sieve fails | medians h_pen 0.260, p3 0.295, pen 0.251; within 0.2: 126, 108, 132 of 320 | 320 runs |
| S1 | **NOT DECIDABLE** — the readings disagree: b closer at least as often as p3: holds if the four laws pooled, fails if each of the four laws | textbook medians p3 0.019, b 0.019; b closer 7, p3 closer 7 of 64; random laws with p3 lower 7 of 8, threshold 6 | 64 textbook runs, 128 random-law runs |
| S2 | **NOT DECIDABLE** — the readings disagree: the true form selected more often from p3, by fewer than 10 points: fails if the test of form without the bound on the number of constants, holds if with the bound | medians p3 0.295, c1 0.303 (ratio 0.974); true form selected, random laws: p3 22, c1 23 of 128 | 320 runs outside; 128 random-law runs |
| S3 | **MET** | cf closer than p3 in 233/240 (97.1%), threshold 85% | 240 runs outside (three cells); 80 outside per cell for dc |
| S4 | **MET** | medians outside the class, strong: ds 0.343, p3 0.317; het: ds 0.469, p3 0.300 | 80 runs outside per cell (strong, het) |
| S5 | **NOT DECIDABLE** — the readings disagree: median of m within 10% of that of c1 in both cells: fails if all laws, holds if laws outside the class; m closer in fewer than 55% of the runs in which they differ: fails if all laws, each cell, holds if all laws, the two cells pooled, fails if laws outside the class, each cell, holds if laws outside the class, the two cells pooled | all laws, strong: m / c1 = 1.061, m closer in 47/85 (55.3%); het: m / c1 = 1.112, m closer in 46/92 (50.0%); thresholds 0.9 to 1.1 and below 55% | 256 runs (128 per cell); 160 outside |
| S6 | **NOT MET** — with the true form inserted, selected in at least 80% of the runs fails under every reading | o 64/128 (50.0%), threshold at least 80%; p3 22/128 (17.2%), threshold below 60% | 128 runs, 8 laws x 16 |
| S7 | **MET** | medians c1 0.206, u100 0.692 (ratio 3.37, threshold 1.5), unorm 0.210 (ratio 1.02); amended positive c1 37, u100 1 of 128 | 128 runs of cell strong (80 outside, 48 inside) |
| S8 | **MET** | within 0.2: 0/64 (0.0%), threshold below 30%; amended positive 0/64 (0.0%), threshold below 15% | 64 runs, 4 laws x 16 |
| S9 | **NOT DECIDABLE** — the readings disagree: the stable runs are within 0.2 more often: fails if all laws, the formula of p3, holds if all laws, the formula of c1, fails if all laws, the three formulas, fails if laws outside the class, the formula of p3, fails if laws outside the class, the formula of c1, fails if laws outside the class, the three formulas | all laws: stable runs 99/111 (89.2%) against 125/139 (89.9%); outside: 24/36 (66.7%) against 43/56 (76.8%) | 111 stable runs against 139 positive verdicts of p3 (all laws); 36 stable runs against 56 positive verdicts of p3 (laws outside the class); every stable run is also in the other group |
| S10 | **MET** | report positive in 90 runs without the guards against 199 with them, of 512 | 512 runs |
| S11 | **MET** | rkhs closer than p3 in 139/240 (57.9%), expected 40% to 65% | 240 runs; 160 for the second part |
| S12 | **MET** | gain outside the class: strong +0.052, D9 +0.022, het -0.026, strong8 +0.066; largest in strong8 | 80 runs outside per cell (128 with the laws inside) |

Primary: 1 met, 2 not met, 0 not decidable, of 3. All fifteen: 8 met, 3 not met, 4 not decidable.

## P1

> P1  The search adds accuracy to the templates outside the class. p3 is closer to the law than b in more runs than it is farther in at least 12 of the 20 laws outside, and the median error of p3 over those runs is below that of b. (Phase 17, one search: 18 of 32 laws; medians 0.197 and 0.264.)

| Law | Runs | p3 closer | b closer | Ties | p3 closer in more runs than farther | p3 closer in more than half of the runs | Median p3 | Median b |
|---|---|---|---|---|---|---|---|---|
| p18_wave_025 | 16 | 0 | 12 | 4 | no | no | 0.070 | 0.066 |
| p18_wave_050 | 16 | 16 | 0 | 0 | yes | yes | 0.090 | 0.194 |
| p18_wave_100 | 16 | 13 | 1 | 2 | yes | yes | 0.133 | 0.142 |
| p18_wave_150 | 16 | 7 | 1 | 8 | yes | no | 0.199 | 0.199 |
| p18_step_1 | 16 | 15 | 0 | 1 | yes | yes | 0.511 | 0.626 |
| p18_step_2 | 16 | 13 | 1 | 2 | yes | yes | 0.290 | 0.643 |
| p18_step_3 | 16 | 12 | 4 | 0 | yes | yes | 0.134 | 0.135 |
| p18_step_4 | 16 | 15 | 0 | 1 | yes | yes | 0.257 | 0.588 |
| p18_level_1 | 16 | 15 | 0 | 1 | yes | yes | 0.247 | 0.776 |
| p18_level_2 | 16 | 11 | 3 | 2 | yes | yes | 0.373 | 0.528 |
| p18_level_3 | 16 | 16 | 0 | 0 | yes | yes | 0.319 | 0.886 |
| p18_level_4 | 16 | 13 | 0 | 3 | yes | yes | 0.413 | 1.035 |
| p18_bump_1 | 16 | 16 | 0 | 0 | yes | yes | 0.116 | 0.248 |
| p18_bump_2 | 16 | 5 | 9 | 2 | no | no | 0.200 | 0.197 |
| p18_bump_3 | 16 | 1 | 13 | 2 | no | no | 0.484 | 0.482 |
| p18_bump_4 | 16 | 2 | 13 | 1 | no | no | 0.299 | 0.299 |
| p18_xwave_1 | 16 | 2 | 2 | 12 | no | no | 0.650 | 0.636 |
| p18_xwave_2 | 16 | 9 | 3 | 4 | yes | yes | 0.468 | 0.484 |
| p18_xwave_3 | 16 | 7 | 2 | 7 | yes | no | 0.648 | 0.672 |
| p18_xwave_4 | 16 | 3 | 0 | 13 | yes | no | 0.598 | 0.598 |

Laws outside the class in which p3 is closer than b in more runs than it is farther: **15 of 20** (threshold 12). Without the tie tolerance of 1e-9: 15.
Laws in which p3 is closer in more than half of the runs (the column of the summary, where a tie counts against p3): 12 of 20 [summary 1.2: 12 of 20].
Runs: p3 closer 191/320 (59.7%) [summary 1.2: 191/320 (60%)], b closer 64/320 (20.0%) [summary 1.2: 64/320 (20%)], ties 65 [summary 1.2: 65].
Median error over the 320 runs outside the class: p3 0.2948 [summary 1.2: 0.295], b 0.5123 [summary 1.2: 0.512].

Readings:

- "closer in more runs than it is farther" compares the two counts and leaves ties out; the summary's column counts the laws in which p3 is closer in more than half of the runs, so that a tie counts against p3. Both are given.
- "the median error of p3 over those runs" is read as the median over all the runs outside the class (the reference numbers of Phase 17 in the parenthesis are pooled medians).

Parts:

- at least 12 of the 20 laws: holds ("closer in more runs than farther" (the wording)); holds ("closer in more than half of the runs" (the summary's column)).
- the median of p3 below that of b: holds.

**P1: MET**.

## P2

> P2  The amended verdict of p3 outside the class. Where it is positive the formula is within 0.2 in at least 80% of the runs, and the mean over the laws with a positive verdict of the share within 0.2 is at least 65%. I do not expect 90% and 85%, the thresholds that Phase 17 missed (it gave 87% and 72%).

| Law | Runs | Amended verdict positive | of which within 0.2 | Share |
|---|---|---|---|---|
| p18_wave_025 | 16 | 9 | 9 | 100.0% |
| p18_wave_050 | 16 | 12 | 12 | 100.0% |
| p18_wave_100 | 16 | 1 | 1 | 100.0% |
| p18_wave_150 | 16 | 4 | 3 | 75.0% |
| p18_step_1 | 16 | 0 | – | – |
| p18_step_2 | 16 | 0 | – | – |
| p18_step_3 | 16 | 8 | 8 | 100.0% |
| p18_step_4 | 16 | 0 | – | – |
| p18_level_1 | 16 | 2 | 1 | 50.0% |
| p18_level_2 | 16 | 0 | – | – |
| p18_level_3 | 16 | 0 | – | – |
| p18_level_4 | 16 | 0 | – | – |
| p18_bump_1 | 16 | 7 | 7 | 100.0% |
| p18_bump_2 | 16 | 2 | 2 | 100.0% |
| p18_bump_3 | 16 | 0 | – | – |
| p18_bump_4 | 16 | 11 | 0 | 0.0% |
| p18_xwave_1 | 16 | 0 | – | – |
| p18_xwave_2 | 16 | 0 | – | – |
| p18_xwave_3 | 16 | 0 | – | – |
| p18_xwave_4 | 16 | 0 | – | – |

Amended verdict of p3 positive, laws outside the class: 56/320 (17.5%) [summary 3.1: 56/320 (18%)].
Of these, within 0.2: **43/56 (76.8%)** (threshold 80%, that is at least 45 of 56) [summary 3.1: 43/56 (77%)].
Laws with at least one positive verdict: 9 of 20 [summary 3.1: 9 of 20 (11 with none)]; mean over these laws of the share within 0.2: **80.56%** (threshold 65%) [summary 3.1: 80.6%]; laws with a positive verdict farther than 0.2: 3 [summary 3.1: 3].
Positive verdicts with an error between 0.195 and 0.205 (where the cut at 0.2 could matter): 1 (0.2009). With every one of them counted as within 0.2 the count would be 44 of 56.

Parts:

- at least 80% of the positive verdicts within 0.2: fails.
- the mean over laws at least 65%: holds.

**P2: NOT MET** — at least 80% of the positive verdicts within 0.2 fails.

## P3

> P3  The fallback rule. Outside the class, h_pen has a lower median error than p3 and than the penalized sieve, and more runs within 0.2 than either. (On the records of Phase 17, where the rule was first looked at: 0.176 against 0.197 and 0.197; 638 against 566 and 570 of 1,120.)

Median error over the 320 runs outside the class: h_pen 0.2596 [summary 4.: 0.260], p3 0.2948 [summary 4.: 0.295], penalized sieve 0.2506 [summary 4.: 0.251].
Runs within 0.2: h_pen 126/320 (39.4%) [summary 4.: 126/320 (39%)], p3 108/320 (33.8%) [summary 4.: 108/320 (34%)], penalized sieve 132/320 (41.2%) [summary 4.: 132/320 (41%)].
h_pen is the formula of p3 in 56 runs and the penalized sieve in the other 264.

Parts:

- median of h_pen below that of p3: holds.
- median of h_pen below that of the penalized sieve: fails.
- more runs within 0.2 than p3: holds.
- more runs within 0.2 than the penalized sieve: fails.

**P3: NOT MET** — median of h_pen below that of the penalized sieve fails; more runs within 0.2 than the penalized sieve fails.

## S1

> S1  Inside the class. On the four textbook laws p3 and b do not differ: their median errors are within 0.01 and b is closer at least as often as p3. On the eight random laws p3 has the lower median error in at least 6.

Textbook laws, 64 runs pooled: median error p3 0.0191 [summary 1.2: 0.019], b 0.0191 [summary 1.2: 0.019], difference 0.0000 (threshold 0.01); p3 closer 7 [summary 1.2: 7/64 (11%)], b closer 7 [summary 1.2: 7/64 (11%)], ties 50.

| Law | Runs | Median p3 | Median b | Difference | p3 closer | b closer | Ties |
|---|---|---|---|---|---|---|---|
| log | 16 | 0.0097 [summary 1.6: 0.010] | 0.0092 [summary 1.6: 0.009] | 0.0005 | 1 | 1 | 14 |
| power | 16 | 0.0077 [summary 1.6: 0.008] | 0.0077 [summary 1.6: 0.008] | 0.0000 | 3 | 2 | 11 |
| kink | 16 | 0.1723 [summary 1.6: 0.172] | 0.1757 [summary 1.6: 0.176] | 0.0034 | 3 | 4 | 9 |
| saturation | 16 | 0.0370 [summary 1.6: 0.037] | 0.0370 [summary 1.6: 0.037] | 0.0000 | 0 | 0 | 16 |

| Random law | Runs | Median p3 | Median b | p3 lower |
|---|---|---|---|---|
| p18_g01 | 16 | 0.0157 [summary 1.6: 0.016] | 0.1240 [summary 1.6: 0.124] | yes |
| p18_g02 | 16 | 0.2300 [summary 1.6: 0.230] | 0.2504 [summary 1.6: 0.250] | yes |
| p18_g03 | 16 | 0.3367 [summary 1.6: 0.337] | 0.5355 [summary 1.6: 0.536] | yes |
| p18_g04 | 16 | 0.0146 [summary 1.6: 0.015] | 0.0897 [summary 1.6: 0.090] | yes |
| p18_g05 | 16 | 0.4455 [summary 1.6: 0.446] | 0.4463 [summary 1.6: 0.446] | yes |
| p18_g06 | 16 | 0.0441 [summary 1.6: 0.044] | 0.0465 [summary 1.6: 0.047] | yes |
| p18_g07 | 16 | 0.1242 [summary 1.6: 0.124] | 0.1213 [summary 1.6: 0.121] | no |
| p18_g08 | 16 | 0.2211 [summary 1.6: 0.221] | 0.4117 [summary 1.6: 0.412] | yes |

Random laws in which p3 has the lower median error: **7 of 8** (threshold 6).

Readings:

- "On the four textbook laws ... their median errors are within 0.01 and b is closer at least as often as p3": pooled over the four laws, or in each law. Both are given.
- "p3 has the lower median error" on the random laws is read as lower than b, the comparison of the sentence before.

Parts:

- textbook medians within 0.01: holds (the four laws pooled); holds (each of the four laws).
- b closer at least as often as p3: holds (the four laws pooled); fails (each of the four laws).
- p3 lower median in at least 6 random laws: holds.

**S1: NOT DECIDABLE** — the readings disagree: b closer at least as often as p3: holds if the four laws pooled, fails if each of the four laws.

## S2

> S2  Pooling three searches adds little accuracy: outside the class the median error of p3 is within 10% of that of c1, on either side. On the random laws the true form is selected more often from p3 than from c1, by fewer than 10 points.

Median error outside the class, 320 runs: p3 0.2948 [summary 1.2: 0.295], c1 0.3027 [summary 1.2: 0.303]; p3 / c1 = 0.9738, c1 / p3 = 1.0269 (within 10%: between 0.9 and 1.1).
Random laws, 128 runs, the selected formula has the true form (the test of form without the bound on the number of constants): p3 22/128 (17.2%) [summary 1.5: 22/128 (17%)], c1 23/128 (18.0%) [summary 1.5: 23/128 (18%)]; difference -0.78 points; both 21, p3 only 1, c1 only 2.
Random laws, 128 runs, the selected formula has the true form (with the bound): p3 20/128 (15.6%) [summary 1.5: 20/128 (16%)], c1 19/128 (14.8%) [summary 1.5: 19/128 (15%)]; difference +0.78 points; both 19, p3 only 1, c1 only 0.

Readings:

- "within 10% of that of c1": 10% of the median of c1, or of p3 ("on either side"). Both are given.
- "the true form is selected": the records hold the test of form with and without the bound on the number of constants. Both are given.

Parts:

- median of p3 within 10% of that of c1: holds (10% of the median of c1); holds (10% of the median of p3).
- the true form selected more often from p3, by fewer than 10 points: fails (the test of form without the bound on the number of constants); holds (with the bound).

**S2: NOT DECIDABLE** — the readings disagree: the true form selected more often from p3, by fewer than 10 points: fails if the test of form without the bound on the number of constants, holds if with the bound.

## S3

> S3  The control function. Outside the class, in strong, D9 and strong8, the control-function spline is closer than p3 in at least 85% of the runs. In strong, the formula that compresses that spline (dc, no instruments in its search, no refit) has a lower median error than p3: where the condition holds I expect the compression of the control-function estimate to beat the method. In het the median error of dc is above that of p3 or within 10% of it.

Outside the class, cells strong, D9 and strong8 pooled: the control-function spline closer than p3 in **233/240 (97.1%)** (threshold 85%), p3 closer in 7, ties 0.
- cell strong: control-function spline closer 80/80 (100.0%), p3 closer 0/80 (0.0%) [summary 5.: 0/80 (0%)] [summary 5.: 80/80 (100%)].
- cell D9: control-function spline closer 76/80 (95.0%), p3 closer 4/80 (5.0%) [summary 5.: 4/80 (5%)] [summary 5.: 76/80 (95%)].
- cell strong8: control-function spline closer 77/80 (96.2%), p3 closer 3/80 (3.8%) [summary 5.: 3/80 (4%)] [summary 5.: 77/80 (96%)].
Cell strong, laws outside the class, 80 runs: median error dc 0.1638, p3 0.3171 [summary 1.1: 0.164] [summary 1.1: 0.317].
Cell het, laws outside the class, 80 runs: median error dc 0.3427, p3 0.2998, dc / p3 = 1.1432 (fails only if dc is below p3 by more than 10%) [summary 1.1: 0.343] [summary 1.1: 0.300].
Cell strong, all laws, 128 runs: median error dc 0.1007, p3 0.2040.
Cell het, all laws, 128 runs: median error dc 0.3217, p3 0.2127, dc / p3 = 1.5126 (fails only if dc is below p3 by more than 10%).

Readings:

- "in strong, D9 and strong8 ... in at least 85% of the runs": the three cells pooled, or each cell. Both are given.
- The sentences on dc do not repeat "outside the class"; they are computed on the laws outside the class and on all laws.

Parts:

- the control-function spline closer than p3 in at least 85% of the runs: holds (the three cells pooled); holds (each of the three cells).
- in strong, median of dc below that of p3: holds (laws outside the class); holds (all laws).
- in het, median of dc above that of p3 or within 10%: holds (laws outside the class); holds (all laws).

**S3: MET**.

## S4

> S4  The compression of the sieve (ds) is not more accurate than p3: its median error outside the class is above that of p3 in both cells.

Outside the class, cell strong, 80 runs: median error ds 0.3434 [summary 1.1: 0.343], p3 0.3171 [summary 1.1: 0.317].
Outside the class, cell het, 80 runs: median error ds 0.4689 [summary 1.1: 0.469], p3 0.2998 [summary 1.1: 0.300].

Parts:

- median of ds above that of p3 in strong: holds.
- median of ds above that of p3 in het: holds.

**S4: MET**.

## S5

> S5  The search on the moment loss adds nothing: the median error of the set m is within 10% of that of c1 in both cells, and m is closer than c1 in fewer than 55% of the runs in which they differ.

- all laws, cell strong, 128 runs: median error m 0.2181, c1 0.2055, m / c1 = 1.0612; they differ in 85 runs, m closer in 47/85 (55.3%), c1 closer in 38, ties 43.
- all laws, cell het, 128 runs: median error m 0.2490, c1 0.2239, m / c1 = 1.1120; they differ in 92 runs, m closer in 46/92 (50.0%), c1 closer in 46, ties 36.
- all laws, the two cells pooled: m closer in 93/177 (52.5%) of the runs in which they differ.
- laws outside the class, cell strong, 80 runs: median error m 0.3208, c1 0.3313, m / c1 = 0.9683; they differ in 59 runs, m closer in 33/59 (55.9%), c1 closer in 26, ties 21 [summary 1.3: 26/80 (32%)] [summary 1.3: 33/80 (41%)] [summary 1.3: 0.321].
- laws outside the class, cell het, 80 runs: median error m 0.3150, c1 0.3212, m / c1 = 0.9807; they differ in 60 runs, m closer in 30/60 (50.0%), c1 closer in 30, ties 20 [summary 1.3: 30/80 (38%)] [summary 1.3: 30/80 (38%)] [summary 1.3: 0.315].
- laws outside the class, the two cells pooled: m closer in 63/119 (52.9%) of the runs in which they differ.
- laws inside the class, cell strong, 48 runs: median error m 0.1262, c1 0.1180, m / c1 = 1.0700; they differ in 26 runs, m closer in 14/26 (53.8%), c1 closer in 12, ties 22 [summary 1.3: 12/48 (25%)] [summary 1.3: 14/48 (29%)] [summary 1.3: 0.126].
- laws inside the class, cell het, 48 runs: median error m 0.1067, c1 0.0716, m / c1 = 1.4898; they differ in 32 runs, m closer in 16/32 (50.0%), c1 closer in 16, ties 16 [summary 1.3: 16/48 (33%)] [summary 1.3: 16/48 (33%)] [summary 1.3: 0.107].
- laws inside the class, the two cells pooled: m closer in 30/58 (51.7%) of the runs in which they differ.
The rows of the laws inside the class are given for completeness and do not enter the verdict.

Readings:

- No class of laws is named; the preamble says that a count is over the runs unless a cell is named, so the literal reading is all laws. Computed on all laws and on the laws outside the class.
- "in fewer than 55% of the runs in which they differ": in each cell, or over the two cells. Both are given.

Parts:

- median of m within 10% of that of c1 in both cells: fails (all laws); holds (laws outside the class).
- m closer in fewer than 55% of the runs in which they differ: fails (all laws, each cell); holds (all laws, the two cells pooled); fails (laws outside the class, each cell); holds (laws outside the class, the two cells pooled).

**S5: NOT DECIDABLE** — the readings disagree: median of m within 10% of that of c1 in both cells: fails if all laws, holds if laws outside the class; m closer in fewer than 55% of the runs in which they differ: fails if all laws, each cell, holds if all laws, the two cells pooled, fails if laws outside the class, each cell, holds if laws outside the class, the two cells pooled.

## S6

> S6  Where recovery fails it is the search that fails, not the selection. On the eight random laws, with the true form inserted (o) the selected formula has the true form in at least 80% of the runs; from p3, in fewer than 60%.

Random laws, 128 runs, the selected formula has the true form (the test of form without the bound on the number of constants): from o **64/128 (50.0%)** (threshold at least 80%) [summary 1.5: 64/128 (50%)]; from p3 **22/128 (17.2%)** (threshold below 60%) [summary 1.5: 22/128 (17%)].
Random laws, 128 runs, the selected formula has the true form (with the bound): from o **64/128 (50.0%)** (threshold at least 80%) [summary 1.5: 64/128 (50%)]; from p3 **20/128 (15.6%)** (threshold below 60%) [summary 1.5: 20/128 (16%)].
A candidate of p3 has the true form in 39/128 (30.5%) of these runs [summary 1.5: 39/128 (30%)]; by construction a candidate of o has it in every run.

| Random law | Runs | o selects the true form | p3 selects it | a candidate of p3 has it |
|---|---|---|---|---|
| p18_g01 | 16 | 14 | 6 | 14 |
| p18_g02 | 16 | 3 | 0 | 0 |
| p18_g03 | 16 | 15 | 2 | 5 |
| p18_g04 | 16 | 15 | 14 | 16 |
| p18_g05 | 16 | 9 | 0 | 0 |
| p18_g06 | 16 | 0 | 0 | 0 |
| p18_g07 | 16 | 1 | 0 | 0 |
| p18_g08 | 16 | 7 | 0 | 4 |

Readings:

- "has the true form": with and without the bound on the number of constants. Both are given.

Parts:

- with the true form inserted, selected in at least 80% of the runs: fails (the test of form without the bound on the number of constants); fails (with the bound).
- from p3, in fewer than 60%: holds (the test of form without the bound on the number of constants); holds (with the bound).

**S6: NOT MET** — with the true form inserted, selected in at least 80% of the runs fails under every reading.

## S7

> S7  Units. With x and y multiplied by 100 the method is worse: the median error of u100 is at least 1.5 times that of c1 on the same samples, and its verdict is positive less often. With the normalized variables (unorm) the median error is within 15% of that of c1.

- cell strong, all laws, 128 runs: median error c1 0.2055, u100 0.6923 (u100 / c1 = 3.3682, threshold 1.5), unorm 0.2096 (unorm / c1 = 1.0200, within 15%: 0.85 to 1.15).
  verdict positive: amended c1 37, u100 1, unorm 43; report alone c1 55, u100 13, unorm 65 (of 128).
- cell strong, laws outside the class, 80 runs: median error c1 0.3313 [summary 6.: 0.331], u100 0.8100 [summary 6.: 0.810] (u100 / c1 = 2.4447, threshold 1.5), unorm 0.2893 [summary 6.: 0.289] (unorm / c1 = 0.8731, within 15%: 0.85 to 1.15).
  verdict positive: amended c1 17 [summary 6.: 17], u100 0 [summary 6.: 0], unorm 16 [summary 6.: 16]; report alone c1 32 [summary 6.: 32], u100 3 [summary 6.: 3], unorm 33 [summary 6.: 33] (of 80).
- cell strong, laws inside the class, 48 runs: median error c1 0.1180 [summary 6.: 0.118], u100 0.4218 [summary 6.: 0.422] (u100 / c1 = 3.5749, threshold 1.5), unorm 0.1381 [summary 6.: 0.138] (unorm / c1 = 1.1704, within 15%: 0.85 to 1.15).
  verdict positive: amended c1 20 [summary 6.: 20], u100 1 [summary 6.: 1], unorm 27 [summary 6.: 27]; report alone c1 23 [summary 6.: 23], u100 10 [summary 6.: 10], unorm 32 [summary 6.: 32] (of 48).
A constant of the selected formula at the bound of 10: c1 5, u100 72, unorm 2 of 128 runs. The rows of the laws inside the class do not enter the verdict.

Readings:

- No class of laws is named: all the laws of cell strong (the literal reading) and the laws outside the class are both given.
- "its verdict is positive less often": the amended verdict, or the report alone. Both are given.

Parts:

- median of u100 at least 1.5 times that of c1: holds (all laws); holds (laws outside the class).
- verdict of u100 positive less often: holds (all laws, amended verdict); holds (all laws, report alone); holds (laws outside the class, amended verdict); holds (laws outside the class, report alone).
- median of unorm within 15% of that of c1: holds (all laws); holds (laws outside the class).

**S7: MET**.

## S8

> S8  The family xwave is the hardest: p3 is within 0.2 in fewer than 30% of its runs and the amended verdict is positive in fewer than 15%.

Family xwave, 64 runs: p3 within 0.2 in **0/64 (0.0%)** (threshold below 30%) [summary 1.1: 0/64 (0%)]; amended verdict positive in **0/64 (0.0%)** (threshold below 15%) [summary 3.1: 0/64 (0%)].

The statement names xwave "the hardest" family; the two thresholds are what is scored. For the comparison, by family:

| Family | Runs | p3 within 0.2 | Amended verdict positive | Median error of p3 |
|---|---|---|---|---|
| wave | 64 | 56/64 (87.5%) | 26/64 (40.6%) | 0.1184 |
| step | 64 | 23/64 (35.9%) | 8/64 (12.5%) | 0.2636 |
| level | 64 | 7/64 (10.9%) | 2/64 (3.1%) | 0.3310 |
| bump | 64 | 22/64 (34.4%) | 20/64 (31.2%) | 0.2473 |
| xwave | 64 | 0/64 (0.0%) | 0/64 (0.0%) | 0.5982 |

Fewest runs within 0.2: xwave. Largest median error: xwave.

Parts:

- p3 within 0.2 in fewer than 30% of the runs of xwave: holds.
- amended verdict positive in fewer than 15%: holds.

**S8: MET**.

## S9

> S9  Stability. The runs in which the three amended verdicts of c1, c2 and c3 are positive and the largest pairwise distance is at most 0.2 are within 0.2 more often than the runs with a positive amended verdict of p3.

| Runs | Stable runs (three amended verdicts positive, largest distance at most 0.2) | p3 within 0.2 | c1 within 0.2 | c1, c2 and c3 all within 0.2 | Runs with a positive amended verdict of p3 | p3 within 0.2 | In both groups |
|---|---|---|---|---|---|---|---|
| all laws | 111 of 512 | 99/111 (89.2%) | 100/111 (90.1%) | 98/111 (88.3%) | 139 | 125/139 (89.9%) | 111 |
| laws outside the class | 36 of 320 | 24/36 (66.7%) | 25/36 (69.4%) | 23/36 (63.9%) | 56 | 43/56 (76.8%) | 36 |
| laws inside the class | 75 of 192 | 75/75 (100.0%) | 75/75 (100.0%) | 75/75 (100.0%) | 83 | 82/83 (98.8%) | 75 |

The summary prints the size of neither group as defined here; of its section 2, the count of c1 amended positive with the three amended verdicts positive, laws outside the class: 36/53 (68%) [summary 2.: 36/53 (68%)]; largest pairwise distance at most 0.2: 206/320 (64%) [summary 2.: 206/320 (64%)].
The three amended verdicts recomputed here from the verdicts and deviations differ from those stored in the field `stability` in 0 runs.
The rows of the laws inside the class do not enter the verdict.

Readings:

- The statement does not say which formula of a stable run is "within 0.2": that of p3 (the final procedure), that of c1, or all three of c1, c2 and c3. All are given.
- No class of laws is named: all laws (the literal reading) and the laws outside the class are both given.

Parts:

- the stable runs are within 0.2 more often: fails (all laws, the formula of p3); holds (all laws, the formula of c1); fails (all laws, the three formulas); fails (laws outside the class, the formula of p3); fails (laws outside the class, the formula of c1); fails (laws outside the class, the three formulas).

**S9: NOT DECIDABLE** — the readings disagree: the stable runs are within 0.2 more often: fails if all laws, the formula of p3, holds if all laws, the formula of c1, fails if all laws, the three formulas, fails if laws outside the class, the formula of p3, fails if laws outside the class, the formula of c1, fails if laws outside the class, the three formulas.

## S10

> S10  The guards. With the guards removed the report of p3 is positive in fewer runs than with them.

| Runs | N | Report of p3 positive: with the guards | guards removed | both | Amended positive: with the guards | guards removed |
|---|---|---|---|---|---|---|
| all laws | 512 | 199 | 90 | 88 | 139 | 65 |
| laws outside the class | 320 | 101 [summary 3.4: 101/320 (32%)] | 51 [summary 3.4: 51/320 (16%)] | 50 [summary 3.4: 50] | 56 | 30 |
| laws inside the class | 192 | 98 [summary 3.4: 98/192 (51%)] | 39 [summary 3.4: 39/192 (20%)] | 38 [summary 3.4: 38] | 83 | 35 |

Parts:

- the report of p3 positive in fewer runs with the guards removed: holds (all laws); holds (laws outside the class); holds (laws inside the class).

**S10: MET**.

## S11

> S11  The new baselines, outside the class at n = 2,000: the RKHS minimax estimator is closer than p3 in 40% to 65% of the runs, and the control-function spline is closer than it in most runs of strong and D9.

Outside the class, n = 2,000 (cells strong, D9, het), 240 runs: the RKHS estimator closer than p3 in **139/240 (57.9%)** (expected between 40% and 65%) [summary 5.: 139/240 (58%)], p3 closer in 101/240 (42.1%) [summary 5.: 101/240 (42%)], ties 0.
- cell strong, outside the class: the control-function spline closer than rkhs in 76/80 (95.0%), rkhs closer in 4, ties 0.
- cell D9, outside the class: the control-function spline closer than rkhs in 79/80 (98.8%), rkhs closer in 1, ties 0.
- strong and D9 pooled: the control-function spline closer than rkhs in 155/160 (96.9%).
- cell strong, outside the class: the control-function spline closer than p3 in 80/80 (100.0%), p3 closer in 0, ties 0 [summary 5.: 80/80 (100%)].
- cell D9, outside the class: the control-function spline closer than p3 in 76/80 (95.0%), p3 closer in 4, ties 0 [summary 5.: 76/80 (95%)].
- strong and D9 pooled: the control-function spline closer than p3 in 156/160 (97.5%).

Readings:

- "the control-function spline is closer than it": "it" is the RKHS estimator by the grammar of the sentence, p3 by the theme of the section. Both are given.
- "in most runs of strong and D9": pooled, or in each cell. Both are given.

Parts:

- the RKHS estimator closer than p3 in 40% to 65% of the runs: holds.
- the control-function spline closer than it in most runs of strong and D9: holds ("it" is the RKHS estimator (the grammar of the sentence), the two cells pooled); holds ("it" is the RKHS estimator (the grammar of the sentence), each cell); holds ("it" is p3, the two cells pooled); holds ("it" is p3, each cell).

**S11: MET**.

## S12

> S12  The gain of h_pen over p3 in median error is largest in strong8.

| Runs | Cell | N | Median p3 | Median h_pen | Gain (difference) | Gain as a share of the median of p3 | Median over runs of (error p3 - error h_pen) | Runs in which h_pen is the sieve |
|---|---|---|---|---|---|---|---|---|
| laws outside the class | strong | 80 | 0.3171 [summary 4.: 0.317] | 0.2649 [summary 4.: 0.265] | +0.0522 | +16.5% | +0.0493 | 63 |
| laws outside the class | D9 | 80 | 0.2817 [summary 4.: 0.282] | 0.2596 [summary 4.: 0.260] | +0.0221 | +7.8% | +0.0331 | 63 |
| laws outside the class | het | 80 | 0.2998 [summary 4.: 0.300] | 0.3259 [summary 4.: 0.326] | -0.0261 | -8.7% | +0.0227 | 77 |
| laws outside the class | strong8 | 80 | 0.2652 [summary 4.: 0.265] | 0.1993 [summary 4.: 0.199] | +0.0660 | +24.9% | +0.0016 | 61 |
| laws outside the class | largest gain | | | | strong8 | strong8 | | |
| all laws | strong | 128 | 0.2040 | 0.2040 | +0.0000 | +0.0% | +0.0000 | 90 |
| all laws | D9 | 128 | 0.2020 | 0.2150 | -0.0130 | -6.4% | +0.0000 | 91 |
| all laws | het | 128 | 0.2127 | 0.2586 | -0.0459 | -21.6% | +0.0000 | 110 |
| all laws | strong8 | 128 | 0.1729 | 0.1295 | +0.0434 | +25.1% | +0.0000 | 82 |
| all laws | largest gain | | | | strong8 | strong8 | | |
| laws inside the class | strong | 48 | 0.1180 [summary 4.: 0.118] | 0.1179 [summary 4.: 0.118] | +0.0001 | +0.1% | +0.0000 | 27 |
| laws inside the class | D9 | 48 | 0.0948 [summary 4.: 0.095] | 0.1230 [summary 4.: 0.123] | -0.0282 | -29.8% | +0.0000 | 28 |
| laws inside the class | het | 48 | 0.0605 [summary 4.: 0.061] | 0.1391 [summary 4.: 0.139] | -0.0786 | -129.8% | -0.0122 | 33 |
| laws inside the class | strong8 | 48 | 0.0229 [summary 4.: 0.023] | 0.0801 [summary 4.: 0.080] | -0.0572 | -249.9% | +0.0000 | 21 |
| laws inside the class | largest gain | | | | strong | strong | | |

The rows of the laws inside the class do not enter the verdict.

Readings:

- "The gain in median error": the difference of the two medians, or that difference as a share of the median of p3. Both are given, with the median of the paired differences beside them.
- No class is named; P3, which defines the rule, is stated outside the class. The laws outside the class and all laws are both given.

Parts:

- the gain of h_pen over p3 in median error is largest in strong8: holds (laws outside the class, difference of medians); holds (laws outside the class, relative difference); holds (all laws, difference of medians); holds (all laws, relative difference).

**S12: MET**.

## Sensitivity to the stable version of the reduced-form check

NOT PRE-SPECIFIED. `symiv.reduced_form_stable.control_function_deviation_stable` in place of `symiv.reduced_form.control_function_deviation`, on the selected formula of p3, c1, c2, c3 and of the two units variants (on the rescaled sample), each sample regenerated from its seed (`--part stable`, records in `phase18/stable_check.jsonl`; one process, 74 s of computation for 512 samples, 0.14 s per sample at the median). The amended verdict is positive when the report is concordant and the deviation is at most 0.10; a deviation that is infinite or above 1e6 counts as above the threshold. "Coded now" is the check as coded run again on the regenerated sample.

| Set | Runs | Largest abs(coded now - saved) | Coded now on the other side of 0.10 than saved | Largest abs(stable - saved) | above 1e-6 | above 0.001 | above 0.01 | df differs | Deviation crosses 0.10 (all runs) | Report concordant | Amended verdict changes | to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p3 | 512 | 0 | 0 | 0.0585 | 84 | 41 | 13 | 59 | 1 | 199 | 1 | 0 | 1 |
| c1 | 512 | 0 | 0 | 0.0585 | 84 | 41 | 12 | 57 | 0 | 223 | 0 | 0 | 0 |
| c2 | 512 | 0 | 0 | 0.0511 | 89 | 46 | 13 | 65 | 0 | 222 | 0 | 0 | 0 |
| c3 | 512 | 0 | 0 | 0.0360 | 93 | 43 | 15 | 59 | 1 | 216 | 1 | 0 | 1 |
| u100 | 128 | 0 | 0 | 0.0102 | 34 | 15 | 1 | 6 | 0 | 13 | 0 | 0 | 0 |
| unorm | 128 | 0 | 0 | 0.2562 | 18 | 11 | 4 | 15 | 1 | 65 | 1 | 0 | 1 |

The saved deviation read from `arms.jsonl` differs from the one in `analysis.jsonl` in 0 set-runs.

Every amended verdict that changes:

| Set | Cell | Law | Seed | Class | Selected formula | Deviation: saved | stable | df: coded | stable | Error of the formula | Change |
|---|---|---|---|---|---|---|---|---|---|---|---|
| p3 | strong8 | p18_g02 | 601 | in | `log(0.50825281578764*x0 + 1.25713860435307)` | 0.0987 | 0.1347 | 5 | 4 | 0.176 | to withheld |
| c3 | strong8 | p18_g02 | 601 | in | `log(0.50825281578764*x0 + 1.25713860435307)` | 0.0987 | 0.1347 | 5 | 4 | 0.176 | to withheld |
| unorm | strong | p18_g02 | 602 | in | `log(0.161898143822067*x0 + 0.70197150504904)` | 0.0563 | 0.1796 | 5 | 4 | 0.240 | to withheld |

The expectations with the stable deviation in place of the saved one (the amended verdict enters P2, P3, S7, S8, S9, S10 in its amended columns, and S12; the others do not depend on it):

| | With the saved deviation | Verdict | With the stable deviation | Verdict | Verdict changes |
|---|---|---|---|---|---|
| P1 | laws 15 of 20 (wording) / 12 of 20 (majority of runs), threshold 12; medians p3 0.295, b 0.512 | MET | the same numbers | MET | no |
| P2 | within 0.2: 43/56 (76.8%), threshold 80%; mean over 9 laws 80.6%, threshold 65% | NOT MET | the same numbers | NOT MET | no |
| P3 | medians h_pen 0.260, p3 0.295, pen 0.251; within 0.2: 126, 108, 132 of 320 | NOT MET | the same numbers | NOT MET | no |
| S1 | textbook medians p3 0.019, b 0.019; b closer 7, p3 closer 7 of 64; random laws with p3 lower 7 of 8, threshold 6 | NOT DECIDABLE | the same numbers | NOT DECIDABLE | no |
| S2 | medians p3 0.295, c1 0.303 (ratio 0.974); true form selected, random laws: p3 22, c1 23 of 128 | NOT DECIDABLE | the same numbers | NOT DECIDABLE | no |
| S3 | cf closer than p3 in 233/240 (97.1%), threshold 85% | MET | the same numbers | MET | no |
| S4 | medians outside the class, strong: ds 0.343, p3 0.317; het: ds 0.469, p3 0.300 | MET | the same numbers | MET | no |
| S5 | all laws, strong: m / c1 = 1.061, m closer in 47/85 (55.3%); het: m / c1 = 1.112, m closer in 46/92 (50.0%); thresholds 0.9 to 1.1 and below 55% | NOT DECIDABLE | the same numbers | NOT DECIDABLE | no |
| S6 | o 64/128 (50.0%), threshold at least 80%; p3 22/128 (17.2%), threshold below 60% | NOT MET | the same numbers | NOT MET | no |
| S7 | medians c1 0.206, u100 0.692 (ratio 3.37, threshold 1.5), unorm 0.210 (ratio 1.02); amended positive c1 37, u100 1 of 128 | MET | the same numbers | MET | no |
| S8 | within 0.2: 0/64 (0.0%), threshold below 30%; amended positive 0/64 (0.0%), threshold below 15% | MET | the same numbers | MET | no |
| S9 | all laws: stable runs 99/111 (89.2%) against 125/139 (89.9%); outside: 24/36 (66.7%) against 43/56 (76.8%) | NOT DECIDABLE | all laws: stable runs 99/111 (89.2%) against 124/138 (89.9%); outside: 24/36 (66.7%) against 43/56 (76.8%) | NOT DECIDABLE | no |
| S10 | report positive in 90 runs without the guards against 199 with them, of 512 | MET | the same numbers | MET | no |
| S11 | rkhs closer than p3 in 139/240 (57.9%), expected 40% to 65% | MET | the same numbers | MET | no |
| S12 | gain outside the class: strong +0.052, D9 +0.022, het -0.026, strong8 +0.066; largest in strong8 | MET | the same numbers | MET | no |
| P2 computed for c1 (not an expectation) | within 0.2: 40/53 (75.5%), threshold 80%; mean over 10 laws 80.0%, threshold 65% | thresholds not met | the same numbers | thresholds not met | no |

- Amended verdict of p3, laws outside the class: saved 56 positive, 43 within 0.2 (43/56 (76.8%)); stable 56 positive, 43 within 0.2 (43/56 (76.8%)); changed to positive 0, to withheld 0.
- Amended verdict of p3, laws inside the class: saved 83 positive, 82 within 0.2 (82/83 (98.8%)); stable 82 positive, 81 within 0.2 (81/82 (98.8%)); changed to positive 0, to withheld 1.
- Amended verdict of c1, laws outside the class: saved 53 positive, 40 within 0.2 (40/53 (75.5%)); stable 53 positive, 40 within 0.2 (40/53 (75.5%)); changed to positive 0, to withheld 0.
- Amended verdict of c1, laws inside the class: saved 84 positive, 83 within 0.2 (83/84 (98.8%)); stable 84 positive, 83 within 0.2 (83/84 (98.8%)); changed to positive 0, to withheld 0.

**P2 with the stable check: NOT MET** (within 0.2: 43/56 (76.8%), threshold 80%; mean over 9 laws 80.6%, threshold 65%); with the check as coded: NOT MET (within 0.2: 43/56 (76.8%), threshold 80%; mean over 9 laws 80.6%, threshold 65%).

## Things a reader should know

### The records

- Samples: 512 analysed of 512 in the design; 512 scored; laws 32, each with 16 runs and 4 per cell; seeds 600, 601, 602, 603. Scoring records with an error: 0; analysis records with an exception: 0.
- Searches: 2560 records, 0 with an error, 0 repeated; by name e 256, f 256, m 256, s1 512, s2 512, s3 512, u100 128, unorm 128.
- Candidate sets against the specification (c1, p3, c2, c3, b, s1only, s3only in every cell; m, e, f, a in strong and het; o on the laws inside the class; u100 and unorm in strong): samples whose sets differ from that list: 0. Estimators against the specification (sr, the sieve, the penalized sieve, the control-function spline, kiv_tuned and rkhs in every cell; ds and dc in strong and het; kernel IV as coded at n = 2,000 only): samples that differ: 0. Candidate sets that raised: 0; samples with a missing search: 0; baselines, formulas or whole-set verdicts that raised in the analysis: 0; extra baselines absent: none.
- By design and not a failure: the sets m, e, f and a and the estimators ds and dc exist in the cells strong and het only (S3, S4 and S5 rest on those cells); kernel IV as coded in Phase 17 is not computed in strong8; DeepIV is not run; the units arm is cell strong only.
- Not finite: refits without a finite J 130 of 30754; two-step fits inside the report without a finite J 130 of 32175; S statistics not finite 1700 of 64090 (2.7%; samples with at least one: 434 of 512); pilot weight rank deficient in 0 samples; check not computable (deviation infinite) in 0 of 5056 sets.
- Estimates not finite, by estimator and error: ds (fresh 2); m (fresh 1); s1only (fresh 1); u100 (fresh 3); unorm (fresh 1). No error in the sample is infinite, so no expectation (all are stated on the error in the sample) is touched by them.

### How many samples each expectation rests on

| | Rests on |
|---|---|
| P1 | 320 runs, 20 laws x 16 |
| P2 | 56 positive verdicts in 9 laws, of 320 runs |
| P3 | 320 runs |
| S1 | 64 textbook runs, 128 random-law runs |
| S2 | 320 runs outside; 128 random-law runs |
| S3 | 240 runs outside (three cells); 80 outside per cell for dc |
| S4 | 80 runs outside per cell (strong, het) |
| S5 | 256 runs (128 per cell); 160 outside |
| S6 | 128 runs, 8 laws x 16 |
| S7 | 128 runs of cell strong (80 outside, 48 inside) |
| S8 | 64 runs, 4 laws x 16 |
| S9 | 111 stable runs against 139 positive verdicts of p3 (all laws); 36 stable runs against 56 positive verdicts of p3 (laws outside the class); every stable run is also in the other group |
| S10 | 512 runs |
| S11 | 240 runs; 160 for the second part |
| S12 | 80 runs outside per cell (128 with the laws inside) |

Each law has 16 runs (4 cells x 4 seeds), so a count "by law" rests on 16 runs per law and a count by law and cell on 4. The runs of a law are not independent draws of a law: the bootstrap intervals of `summary.md` resample laws and are wide (for the first part of P2, 38% to 100%).

### Checks of the records for errors of computation

- The three squared-error searches of a sample (unseeded, so they should differ): the three fronts are identical in 0 of 512 samples, two of the three in 0.
- The same error (to 1e-9) for two estimators, which happens when the same formula is selected: p3 and c1 in 378 of 512 runs, c1 and c2 in 297, c1 and c3 in 302, c1, c2 and c3 all three in 276, p3 and b in 161, c1 and b in 188. The selected formula of p3 is a template in 131 runs and that of c1 in 160.
- Baselines with the same error (to 1e-9) on a run, which would point to one being computed in place of another: none, for any pair of the six.
- The error of a selected formula is computed twice, in the scoring (`rel_error`, arms.jsonl) and in the analysis (`error`, analysis.jsonl): largest difference 0. The deviation in the two files: largest difference 0.
- p3 holds every candidate of c1 except in 0 samples; its selected formula has a criterion above that of c1 (which a larger candidate set should not give) in 0 samples.
- The smallest error among the candidates of a set is above the error of the selected formula (it should not be) in 0 set-runs.
- h_pen is not stored: it is the error of p3 where the amended verdict of p3 is positive and that of the penalized sieve elsewhere, computed here as in the report; runs in which it is neither: 0.
- Median first-stage F by cell: strong 161, D9 161, het 161, strong8 412 (the instruments are strong in every cell; strong8 has four times the sample).
- The samples share their draws. The first-stage F takes 8 distinct values over the 512 samples: one for each seed and sample size (8 combinations; largest number of distinct values within a combination: 1), the same for the 32 laws and for the cells strong, D9 and het. In the regenerated samples the regressor takes 8 distinct arrays and the instruments 8 over the 512 samples (4 over the 384 samples of n = 2,000): for a seed, x and z are the same numbers for every law and in strong, D9 and het, and strong8 is another draw. The structural error y - f0(x) (rounded to 1e-8) takes 16 distinct arrays: within a cell and seed it is the same for every law (at most 1 per cell and seed). So the 16 runs of a law are 4 seeds, and the laws of a cell are compared on the same 4 draws of (x, z, error): the runs are far from 512 independent samples, and a count over runs carries the dependence of 4 seeds per cell. This is how `simulate` draws a sample from a seed, not an error of this evaluation.
- Units arm: with x and y multiplied by 100 a constant of the selected formula is at the bound of 10 in 72 of 128 runs (c1: 5), and the denominator of the formula carried back changes sign on the grid in 24 runs. The amended verdict of u100 is positive in 1 of them: S7 is decided by the bound on the constants as much as by the search.
- Family xwave: the report of p3 is concordant in 0 of 64 runs and p3 is within 0.2 in 0; the second threshold of S8 is met with no positive verdict at all, and P2 holds no information about this family.
- P2 rests on 56 positive verdicts in 9 of 20 laws; p18_wave_050 gives 12, p18_bump_4 gives 11, p18_wave_025 gives 9 (32 of 56). By cell: strong 17 positive, 12 within 0.2, D9 17 positive, 14 within 0.2, het 3 positive, 3 within 0.2, strong8 19 positive, 14 within 0.2.
- The specification: commits that touch `experiments/phase18.py`: fe06032 2026-12-09 20:27:27 +0100; first line of `phase18/logs/run.log`: 2026-12-09 20:27:52; uncommitted changes to `phase18.py`, `laws.json` or `src/` when this was written: none.

### Jacobian diagnostics and the flag of weak identification (section 7 of the summary)

In short. The report flags the selected formula of p3 as weakly identified in 242/512 (47.3%) of the runs (164/320 (51.2%) outside the class, 78/192 (40.6%) inside). The flagged formula is within 0.2 in 64/242 (26.4%) of the flagged runs against 185/270 (68.5%) of the others and 158/199 (79.4%) of the concordant ones (outside the class: 25/164 (15.2%) against 83/156 (53.2%)); median error 0.338 against 0.131. A flagged run never has a positive verdict, by construction; 64 of the 249 runs within 0.2 are flagged and so withheld. The Jacobian diagnostic has no threshold in the specification and does not order accuracy: outside the class the lowest tercile of the scaled smallest singular value is within 0.2 in 32/103 (31.1%), the middle in 27/103 (26.2%) and the highest in 47/104 (45.2%); the positive verdicts of the highest tercile are within 0.2 in 23/34 (67.6%) and those of the lowest in 8/10 (80.0%). The report's flag is raised in 76/103 (73.8%) of the lowest tercile and 32/104 (30.8%) of the highest (table below).

The specification defines no threshold on the Jacobian diagnostics; section 7 prints terciles. The flag that the procedure itself raises is the verdict "weakly identified" of the report (discordant: a form that is not rejected lies farther than 0.2 from the selected one). Both are given for p3.

| Runs | Report of p3 | N | Median error | Within 0.2 | Amended verdict positive | of which within 0.2 |
|---|---|---|---|---|---|---|
| outside the class | weakly identified (flagged) | 164/320 (51.2%) | 0.403 | 25/164 (15.2%) | 0 | – |
| outside the class | concordant | 101/320 (31.6%) | 0.139 | 65/101 (64.4%) | 56 | 43/56 (76.8%) |
| outside the class | rejected | 55/320 (17.2%) | 0.287 | 18/55 (32.7%) | 0 | – |
| inside the class | weakly identified (flagged) | 78/192 (40.6%) | 0.202 | 39/78 (50.0%) | 0 | – |
| inside the class | concordant | 98/192 (51.0%) | 0.016 | 93/98 (94.9%) | 83 | 82/83 (98.8%) |
| inside the class | rejected | 16/192 (8.3%) | 0.131 | 9/16 (56.2%) | 0 | – |

| Runs | Smallest singular value of the Jacobian, columns scaled | N | Range | Median error | Within 0.2 | Report weakly identified | Amended positive | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|
| outside the class | lowest tercile | 103 [summary 7.: 103] | 0.000107 to 0.223 | 0.279 [summary 7.: 0.279] | 32/103 (31.1%) [summary 7.: 32/103 (31%)] | 76/103 (73.8%) | 10 [summary 7.: 10] | 8/10 (80.0%) |
| outside the class | middle tercile | 103 [summary 7.: 103] | 0.223 to 0.697 | 0.402 [summary 7.: 0.402] | 27/103 (26.2%) [summary 7.: 27/103 (26%)] | 56/103 (54.4%) | 12 [summary 7.: 12] | 12/12 (100.0%) |
| outside the class | highest tercile | 104 [summary 7.: 104] | 0.711 to 1 | 0.240 [summary 7.: 0.240] | 47/104 (45.2%) [summary 7.: 47/104 (45%)] | 32/104 (30.8%) | 34 [summary 7.: 34] | 23/34 (67.6%) |
| outside the class | no constants, or not finite | 10 | – | 0.202 | 2/10 (20.0%) | 0 | 0 | – |
| inside the class | lowest tercile | 63 [summary 7.: 63] | 0 to 0.248 | 0.082 [summary 7.: 0.082] | 43/63 (68.3%) [summary 7.: 43/63 (68%)] | 32/63 (50.8%) | 24 [summary 7.: 24] | 24/24 (100.0%) |
| inside the class | middle tercile | 64 [summary 7.: 64] | 0.251 to 0.472 | 0.037 [summary 7.: 0.037] | 49/64 (76.6%) [summary 7.: 49/64 (77%)] | 22/64 (34.4%) | 30 [summary 7.: 30] | 29/30 (96.7%) |
| inside the class | highest tercile | 64 [summary 7.: 64] | 0.475 to 1 | 0.095 [summary 7.: 0.095] | 48/64 (75.0%) [summary 7.: 48/64 (75%)] | 23/64 (35.9%) | 29 [summary 7.: 29] | 29/29 (100.0%) |
| inside the class | no constants, or not finite | 1 | – | 0.083 | 1/1 (100.0%) | 1 | 0 | – |

With cuts that are mine and not the specification's: the scaled smallest singular value is below 0.01 in 21/501 (4.2%) of the runs of p3 with a finite Jacobian (within 0.2: 8/21 (38.1%); amended positive 0), and the condition number is above 100 in 27/501 (5.4%) (within 0.2: 11/27 (40.7%); amended positive 0).

## Comparison with summary.md

159 numbers of this file were compared with the cell of `summary.md` that prints the same quantity (in the format of the summary); 159 are equal and 0 differ or were not found.

Quantities that decide an expectation and that `summary.md` does not print: the count of laws of P1 as worded (the summary counts a majority of the runs, ties against p3); the pooled count of S3 over three cells; the comparisons of S5 over all laws; the accuracy of the stable runs of S9; the control-function spline against the RKHS estimator in S11; the comparisons of S7 over all the laws of cell strong.

