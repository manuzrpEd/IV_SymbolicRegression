# Phase 18: the three primary outcomes by seed

Written by `experiments/phase18_byseed.py` from `experiments/phase18/analysis.jsonl`. NOT PRE-SPECIFIED. Definitions as in `phase18_expectations.py`. Each seed has 128 runs: 80 on the 20 laws outside the class (one run per law and cell) and 48 on the 12 laws inside it. Within a seed the samples of a cell share their draws of the instrument and of the shocks, so the four columns are the four independent replications of the design that the evaluation contains.

| | Seed 600 | Seed 601 | Seed 602 | Seed 603 | All |
|---|---|---|---|---|---|
| Runs outside the class | 80 | 80 | 80 | 80 | 320 |
| P1: laws (of 20) with p3 closer than b in more runs than farther (the wording) | 12 | 16 | 14 | 16 | 15 |
| P1: laws (of 20) with p3 closer in more than half of the runs | 10 | 10 | 10 | 11 | 12 |
| P1: runs with p3 closer | 49/80 (61.2%) | 46/80 (57.5%) | 44/80 (55.0%) | 52/80 (65.0%) | 191/320 (59.7%) |
| P1: runs with b closer | 17/80 (21.2%) | 16/80 (20.0%) | 18/80 (22.5%) | 13/80 (16.2%) | 64/320 (20.0%) |
| P1: median error of p3 | 0.277 | 0.309 | 0.301 | 0.289 | 0.295 |
| P1: median error of b | 0.491 | 0.527 | 0.508 | 0.527 | 0.512 |
| P2: amended verdict of p3 positive | 14/80 (17.5%) | 12/80 (15.0%) | 14/80 (17.5%) | 16/80 (20.0%) | 56/320 (17.5%) |
| P2: of which within 0.2 | 10/14 (71.4%) | 9/12 (75.0%) | 11/14 (78.6%) | 13/16 (81.2%) | 43/56 (76.8%) |
| P2: laws with a positive verdict | 7 | 7 | 6 | 7 | 9 |
| P2: mean over those laws of the share within 0.2 | 81.0% | 71.4% | 83.3% | 85.7% | 80.6% |
| P3: median error of h_pen | 0.294 | 0.260 | 0.241 | 0.245 | 0.260 |
| P3: median error of p3 | 0.277 | 0.309 | 0.301 | 0.289 | 0.295 |
| P3: median error of the penalized sieve | 0.272 | 0.259 | 0.219 | 0.245 | 0.251 |
| P3: within 0.2, h_pen | 31/80 (38.8%) | 30/80 (37.5%) | 33/80 (41.2%) | 32/80 (40.0%) | 126/320 (39.4%) |
| P3: within 0.2, p3 | 27/80 (33.8%) | 25/80 (31.2%) | 27/80 (33.8%) | 29/80 (36.2%) | 108/320 (33.8%) |
| P3: within 0.2, penalized sieve | 33/80 (41.2%) | 32/80 (40.0%) | 35/80 (43.8%) | 32/80 (40.0%) | 132/320 (41.2%) |
| Inside the class: amended verdict of p3 positive | 20/48 (41.7%) | 18/48 (37.5%) | 23/48 (47.9%) | 22/48 (45.8%) | 83/192 (43.2%) |
| Inside the class: of which within 0.2 | 20/20 (100.0%) | 18/18 (100.0%) | 22/23 (95.7%) | 22/22 (100.0%) | 82/83 (98.8%) |

With one seed a law has four runs (one per cell), so the count of laws of P1 is over four runs per law and a tie of two against two counts against p3 in both readings.

The thresholds of the specification, applied to one seed at a time (they were written for the four seeds together):

| | Seed 600 | Seed 601 | Seed 602 | Seed 603 | All |
|---|---|---|---|---|---|
| P1 (at least 12 laws by the wording, and median of p3 below that of b) | holds | holds | holds | holds | holds |
| P2, first part (at least 80% of the positive verdicts within 0.2) | fails | fails | fails | holds | fails |
| P2, second part (mean over laws at least 65%) | holds | holds | holds | holds | holds |
| P3, median of h_pen below that of p3 | fails | holds | holds | holds | holds |
| P3, median of h_pen below that of the penalized sieve | fails | fails | fails | fails | fails |
| P3, more runs within 0.2 than the penalized sieve | fails | fails | fails | fails | fails |

## Distinct draws in the records of each evaluation

`simulate` (src/symiv/dgp/designs.py) calls `np.random.default_rng(seed)` and then draws the instrument, the first-stage shock and the structural shock in that order, whatever the law. The count below is made from the keys of the records (design, parameters, n, seed), not by drawing the samples again: 'draws' counts the distinct triples of shocks, '(x, z)' the distinct arrays of regressor and instrument.

| Records | Samples | Laws | Seeds | Distinct draws of the shocks | Distinct (x, z) |
|---|---|---|---|---|---|
| phase12/arms.jsonl | 748 | 21 | 20 | 40 | 80 |
| phase14/arms.jsonl | 708 | 41 | 10 | 18 | 28 |
| phase15/arms.jsonl | 512 | 16 | 8 | 8 | 16 |
| phase16/arms.jsonl | 384 | 16 | 6 | 12 | 18 |
| phase17/arms.jsonl | 1420 | 36 | 5 | 15 | 25 |
| phase18/arms.jsonl | 512 | 32 | 4 | 8 | 8 |
