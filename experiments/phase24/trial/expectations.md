# Phase 24: the expectations of the specification, evaluated on the records
THIS IS A TRIAL on seed indices outside the design. Its numbers test the code and are not results.

Written by `experiments/phase24.py` from `experiments/phase24/trial/analysis.jsonl`. Each expectation is the boolean function `score` of that file, written before the run; the text of each is quoted from its docstring. "Closer" is an error smaller by more than 1e-9; "within 0.2" is error <= 0.2; shares are compared as integers.

3 samples analysed of 3.

| | Result | Parts |
|---|---|---|
| R1 | **NOT MET** | p3 closer than b in more runs than farther in at least 14 of the 20 laws outside: fails; median error of p3 below that of b over the runs outside: fails |
| R2 | **NOT MET** | share of amended positive verdicts (coded check) within 0.2 between 65% and 85%: fails; penalized sieve closer than p3 in at least 60% of the runs outside: fails |
| R3 | **NOT MET** | median error of h_pen not below that of the penalized sieve, outside: fails |
| R4 | **MET** | p3 closer than the penalized sieve in at least 70% of the runs inside: holds; at least 95% of the amended positive verdicts (coded check) within 0.2, inside: holds |
| R5 | **MET** | median derivative error of p3 below half that of the penalized sieve, inside: holds; derivative error of p3 the smaller in at least 65% of the runs inside: holds |
| R6 | **NOT MET** | true form selected by p3 in fewer than 30% of the runs on the random laws: holds; true form among the candidates of p3 in fewer than 45%: fails; with the true form inserted (o), selected in between 40% and 65%: fails |
| R7 | reported, no expectation |  |

Met: 2 of 6.

## R1

> Outside the class, the final procedure p3 is closer to the law than the templates alone (b) in more runs than it is farther (ties excluded) for at least 14 of the 20 laws, and has the lower median error over the 720 runs. Mechanically: for each law, k_c = runs with p3 closer than b and k_f = runs with b closer than p3; the law counts if k_c > k_f; the count is at least 14 AND median(error p3) < median(error b) over the runs outside.

- laws with p3 closer in more runs than farther: 0 of 2 (threshold 14)
- median error over 2 runs: p3 0.4265, b 0.4218
- runs: p3 closer 0/2 (0.0%), b closer 2/2 (100.0%)

| Law | Runs | p3 closer | b closer | Ties | Counts |
|---|---|---|---|---|---|
| p18_xwave_1 | 1 | 0 | 1 | 0 | no |
| p18_wave_025 | 1 | 0 | 1 | 0 | no |

- p3 closer than b in more runs than farther in at least 14 of the 20 laws outside: **fails**.
- median error of p3 below that of b over the runs outside: **fails**.

**R1: NOT MET**.

## R2

> Outside the class, the share of amended positive verdicts of p3 (coded check) whose selected function is within 0.2 is between 65% and 85% pooled over runs (both ends included); and the penalized sieve is closer than p3 in at least 60% of the 720 runs.

- amended positive (coded check): 1/2 (50.0%); of which within 0.2: 1/1 (100.0%) (expected 65% to 85%)
- penalized sieve closer than p3: 1/2 (50.0%) (threshold 60%)
- not part of the expectation, with the stable check: positive 1/2 (50.0%); of which within 0.2: 1/1 (100.0%)

- share of amended positive verdicts (coded check) within 0.2 between 65% and 85%: **fails**.
- penalized sieve closer than p3 in at least 60% of the runs outside: **fails**.

**R2: NOT MET**.

## R3

> Outside the class, the fallback rule h_pen (the formula of p3 where its amended verdict, coded check, is positive; the penalized sieve elsewhere) does NOT have a lower median error than the penalized sieve: median(error h_pen) >= median(error pen).

- median error over 2 runs: h_pen 0.3380, penalized sieve 0.3451
- h_pen is the formula of p3 in 1 runs
- not part of the expectation, with the stable check: h_pen_st 0.3380, penalized sieve 0.3451 (2 runs)

- median error of h_pen not below that of the penalized sieve, outside: **fails**.

**R3: NOT MET**.

## R4

> Inside the class, p3 is closer than the penalized sieve in at least 70% of the 432 runs, and at least 95% of the amended positive verdicts of p3 (coded check) are within 0.2.

- p3 closer than the penalized sieve: 1/1 (100.0%) (threshold 70%)
- amended positive (coded check): 1/1 (100.0%); of which within 0.2: 1/1 (100.0%) (threshold 95%)
- not part of the expectation, with the stable check: positive 1/1 (100.0%); of which within 0.2: 1/1 (100.0%)

- p3 closer than the penalized sieve in at least 70% of the runs inside: **holds**.
- at least 95% of the amended positive verdicts (coded check) within 0.2, inside: **holds**.

**R4: MET**.

## R5

> Inside the class, the median derivative error of p3 is below half that of the penalized sieve, and the derivative error of p3 is the smaller of the two (by more than 1e-9) in at least 65% of the runs.

- median derivative error over 1 runs: p3 0.0241, penalized sieve 2.5779 (ratio 0.009, threshold 0.5)
- derivative error of p3 the smaller: 1/1 (100.0%) (threshold 65%)

- median derivative error of p3 below half that of the penalized sieve, inside: **holds**.
- derivative error of p3 the smaller in at least 65% of the runs inside: **holds**.

**R5: MET**.

## R6

> Inside the class on the 8 random laws, the true form (`symiv.recovery.form_recovered` without the bound on the number of constants: `exact` and `coverage_exact` of the records) is selected by p3 in fewer than 30% of the runs and is among the candidates of p3 in fewer than 45%; with the true form inserted (set o) it is selected in between 40% and 65% of the runs (both ends included).

- true form selected by p3: 0/1 (0.0%) (threshold below 30%)
- true form among the candidates of p3: 1/1 (100.0%) (threshold below 45%)
- true form selected from o: 1/1 (100.0%) (expected 40% to 65%)

- true form selected by p3 in fewer than 30% of the runs on the random laws: **holds**.
- true form among the candidates of p3 in fewer than 45%: **fails**.
- with the true form inserted (o), selected in between 40% and 65%: **fails**.

**R6: NOT MET**.

## R7

> Dispersion. The standard deviation across the 12 seed indices (divisor 11) of the per-seed share of runs of p3 within 0.2 outside the class (60 runs per seed index) is reported. No expectation.

- per-seed share of runs of p3 within 0.2 outside the class: 1990001: 0/1, 1990002: 1/1
- standard deviation across 2 seed indices: 70.7 points; pooled share 1/2 (50.0%)
- binomial standard deviation of a share of 1 independent runs at the pooled share: 50.0 points (runs on one law are not exchangeable with runs on another, so this is a reference and not a test)

