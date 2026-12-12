# Phase 24: the expectations of the specification, evaluated on the records

Written by `experiments/phase24.py` from `experiments/phase24/analysis.jsonl`. Each expectation is the boolean function `score` of that file, written before the run; the text of each is quoted from its docstring. "Closer" is an error smaller by more than 1e-9; "within 0.2" is error <= 0.2; shares are compared as integers.

1152 samples analysed of 1152.

| | Result | Parts |
|---|---|---|
| R1 | **MET** | p3 closer than b in more runs than farther in at least 14 of the 20 laws outside: holds; median error of p3 below that of b over the runs outside: holds |
| R2 | **NOT MET** | share of amended positive verdicts (coded check) within 0.2 between 65% and 85%: holds; penalized sieve closer than p3 in at least 60% of the runs outside: fails |
| R3 | **MET** | median error of h_pen not below that of the penalized sieve, outside: holds |
| R4 | **MET** | p3 closer than the penalized sieve in at least 70% of the runs inside: holds; at least 95% of the amended positive verdicts (coded check) within 0.2, inside: holds |
| R5 | **MET** | median derivative error of p3 below half that of the penalized sieve, inside: holds; derivative error of p3 the smaller in at least 65% of the runs inside: holds |
| R6 | **MET** | true form selected by p3 in fewer than 30% of the runs on the random laws: holds; true form among the candidates of p3 in fewer than 45%: holds; with the true form inserted (o), selected in between 40% and 65%: holds |
| R7 | reported, no expectation |  |

Met: 5 of 6.

## R1

> Outside the class, the final procedure p3 is closer to the law than the templates alone (b) in more runs than it is farther (ties excluded) for at least 14 of the 20 laws, and has the lower median error over the 720 runs. Mechanically: for each law, k_c = runs with p3 closer than b and k_f = runs with b closer than p3; the law counts if k_c > k_f; the count is at least 14 AND median(error p3) < median(error b) over the runs outside.

- laws with p3 closer in more runs than farther: 15 of 20 (threshold 14)
- median error over 720 runs: p3 0.3016, b 0.5221
- runs: p3 closer 433/720 (60.1%), b closer 156/720 (21.7%)

| Law | Runs | p3 closer | b closer | Ties | Counts |
|---|---|---|---|---|---|
| p18_wave_025 | 36 | 4 | 29 | 3 | no |
| p18_wave_050 | 36 | 35 | 1 | 0 | yes |
| p18_wave_100 | 36 | 30 | 5 | 1 | yes |
| p18_wave_150 | 36 | 12 | 5 | 19 | yes |
| p18_step_1 | 36 | 31 | 5 | 0 | yes |
| p18_step_2 | 36 | 36 | 0 | 0 | yes |
| p18_step_3 | 36 | 22 | 13 | 1 | yes |
| p18_step_4 | 36 | 36 | 0 | 0 | yes |
| p18_level_1 | 36 | 33 | 0 | 3 | yes |
| p18_level_2 | 36 | 24 | 5 | 7 | yes |
| p18_level_3 | 36 | 36 | 0 | 0 | yes |
| p18_level_4 | 36 | 31 | 1 | 4 | yes |
| p18_bump_1 | 36 | 32 | 1 | 3 | yes |
| p18_bump_2 | 36 | 6 | 24 | 6 | no |
| p18_bump_3 | 36 | 12 | 19 | 5 | no |
| p18_bump_4 | 36 | 11 | 24 | 1 | no |
| p18_xwave_1 | 36 | 2 | 13 | 21 | no |
| p18_xwave_2 | 36 | 18 | 1 | 17 | yes |
| p18_xwave_3 | 36 | 14 | 6 | 16 | yes |
| p18_xwave_4 | 36 | 8 | 4 | 24 | yes |

- p3 closer than b in more runs than farther in at least 14 of the 20 laws outside: **holds**.
- median error of p3 below that of b over the runs outside: **holds**.

**R1: MET**.

## R2

> Outside the class, the share of amended positive verdicts of p3 (coded check) whose selected function is within 0.2 is between 65% and 85% pooled over runs (both ends included); and the penalized sieve is closer than p3 in at least 60% of the 720 runs.

- amended positive (coded check): 109/720 (15.1%); of which within 0.2: 88/109 (80.7%) (expected 65% to 85%)
- penalized sieve closer than p3: 412/720 (57.2%) (threshold 60%)
- not part of the expectation, with the stable check: positive 110/720 (15.3%); of which within 0.2: 89/110 (80.9%)

- share of amended positive verdicts (coded check) within 0.2 between 65% and 85%: **holds**.
- penalized sieve closer than p3 in at least 60% of the runs outside: **fails**.

**R2: NOT MET**.

## R3

> Outside the class, the fallback rule h_pen (the formula of p3 where its amended verdict, coded check, is positive; the penalized sieve elsewhere) does NOT have a lower median error than the penalized sieve: median(error h_pen) >= median(error pen).

- median error over 720 runs: h_pen 0.2948, penalized sieve 0.2911
- h_pen is the formula of p3 in 109 runs
- not part of the expectation, with the stable check: h_pen_st 0.2948, penalized sieve 0.2911 (720 runs)

- median error of h_pen not below that of the penalized sieve, outside: **holds**.

**R3: MET**.

## R4

> Inside the class, p3 is closer than the penalized sieve in at least 70% of the 432 runs, and at least 95% of the amended positive verdicts of p3 (coded check) are within 0.2.

- p3 closer than the penalized sieve: 330/432 (76.4%) (threshold 70%)
- amended positive (coded check): 181/432 (41.9%); of which within 0.2: 176/181 (97.2%) (threshold 95%)
- not part of the expectation, with the stable check: positive 180/432 (41.7%); of which within 0.2: 176/180 (97.8%)

- p3 closer than the penalized sieve in at least 70% of the runs inside: **holds**.
- at least 95% of the amended positive verdicts (coded check) within 0.2, inside: **holds**.

**R4: MET**.

## R5

> Inside the class, the median derivative error of p3 is below half that of the penalized sieve, and the derivative error of p3 is the smaller of the two (by more than 1e-9) in at least 65% of the runs.

- median derivative error over 432 runs: p3 0.1656, penalized sieve 0.6318 (ratio 0.262, threshold 0.5)
- derivative error of p3 the smaller: 365/432 (84.5%) (threshold 65%)

- median derivative error of p3 below half that of the penalized sieve, inside: **holds**.
- derivative error of p3 the smaller in at least 65% of the runs inside: **holds**.

**R5: MET**.

## R6

> Inside the class on the 8 random laws, the true form (`symiv.recovery.form_recovered` without the bound on the number of constants: `exact` and `coverage_exact` of the records) is selected by p3 in fewer than 30% of the runs and is among the candidates of p3 in fewer than 45%; with the true form inserted (set o) it is selected in between 40% and 65% of the runs (both ends included).

- true form selected by p3: 52/288 (18.1%) (threshold below 30%)
- true form among the candidates of p3: 73/288 (25.3%) (threshold below 45%)
- true form selected from o: 139/288 (48.3%) (expected 40% to 65%)

- true form selected by p3 in fewer than 30% of the runs on the random laws: **holds**.
- true form among the candidates of p3 in fewer than 45%: **holds**.
- with the true form inserted (o), selected in between 40% and 65%: **holds**.

**R6: MET**.

## R7

> Dispersion. The standard deviation across the 12 seed indices (divisor 11) of the per-seed share of runs of p3 within 0.2 outside the class (60 runs per seed index) is reported. No expectation.

- per-seed share of runs of p3 within 0.2 outside the class: 700: 19/60, 701: 20/60, 702: 19/60, 703: 23/60, 704: 17/60, 705: 18/60, 706: 22/60, 707: 18/60, 708: 19/60, 709: 18/60, 710: 18/60, 711: 20/60
- standard deviation across 12 seed indices: 2.9 points; pooled share 231/720 (32.1%)
- binomial standard deviation of a share of 60 independent runs at the pooled share: 6.0 points (runs on one law are not exchangeable with runs on another, so this is a reference and not a test)

