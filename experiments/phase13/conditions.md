# Phase 13: conditions of the theory on the evaluation runs

One-regressor runs of Phase 12, method's candidates. Written by `experiments/phase13_conditions.py --report`. Not in the specification of the evaluation.

## 1. The pilot weight (688 runs)

Condition number of Omega_hat (largest over smallest eigenvalue): median 5.1, 90th percentile 23.9, 99th 2099.9, maximum 32955.8. Full numerical rank in 688/688 (100%) of runs. Smallest eigenvalue over the pilot's residual variance: median 0.00018, minimum 6.6e-07; largest: median 0.0008, maximum 0.077.

- strong instruments: median condition number 5.2, maximum 32955.8.
- weak instrument: median condition number 3.5, maximum 25.7.

## 2. Admissibility of the selected formula between and beyond the sample points

| Runs | N | Pole between sample points | Leaves the envelope 3 max|y| between sample points | Explodes at 2 or 10 times the largest x |
|---|---|---|---|---|
| All | 688 | 0/688 (0%) | 0/688 (0%) | 8/688 (1%) |
| Reported concordant | 371 | 0/371 (0%) | 0/371 (0%) | 3/371 (1%) |

## 3. Optimization of the true form (391 runs in which a candidate has the true form)

J from the standard starts minus J from a start at the true constants: within 0.01 in 369/391 (94%); above 0.01 (the standard starts stop above the oracle) in 0/391 (0%), above 1 in 0/391 (0%), largest 0.00; below -0.01 (the oracle start stops above) in 22/391 (6%), lowest -11.70. A candidate of the true form can have more constants than the law (a tree that nests it), so a negative gap is not an error.

## 4. The report with the unguarded S statistic (688 runs)

| Guarded \ Unguarded | concordant | discordant | rejected | Total |
|---|---|---|---|---|
| concordant | 193 | 178 | 0 | 371 |
| discordant | 1 | 247 | 0 | 248 |
| rejected | 7 | 4 | 58 | 69 |

| Report | Concordant | of which within 0.1 sd | within 0.2 sd | True form outside the set, of runs with one |
|---|---|---|---|---|
| Guarded (the method) | 371 | 292/371 (79%) | 352/371 (95%) | 3/391 (1%) |
| Unguarded | 201 | 156/201 (78%) | 190/201 (95%) | 1/391 (0%) |

Median number of other candidates in the confidence set: guarded 4, unguarded 6.

## 5. The headline rates by law, and with one law left out

Runs are clustered in laws (20 laws with one regressor: 4 textbook, 4 held out, 12 random). The four headline rates of the evaluation, for each law, and the range of each rate over the 20 subsets that leave one law out.

| Law | Runs | Closer than the sieve | Concordant | of which within 0.1 | within 0.2 | Form recovered |
|---|---|---|---|---|---|---|
| kink (fresh) | 80 | 58/80 (72%) | 46 | 23/46 (50%) | 42/46 (91%) | 22/80 (28%) |
| log (fresh) | 80 | 74/80 (92%) | 59 | 59/59 (100%) | 59/59 (100%) | 79/80 (99%) |
| power (fresh) | 80 | 71/80 (89%) | 58 | 57/58 (98%) | 58/58 (100%) | 65/80 (81%) |
| saturation (fresh) | 80 | 60/80 (75%) | 21 | 18/21 (86%) | 20/21 (95%) | 32/80 (40%) |
| expsat (held) | 20 | 17/20 (85%) | 3 | 3/3 (100%) | 3/3 (100%) | 0/20 (0%) |
| inverse (held) | 20 | 20/20 (100%) | 19 | 19/19 (100%) | 19/19 (100%) | 20/20 (100%) |
| log1p (held) | 20 | 9/20 (45%) | 10 | 10/10 (100%) | 10/10 (100%) | 1/20 (5%) |
| shiftpower (held) | 20 | 17/20 (85%) | 18 | 18/18 (100%) | 18/18 (100%) | 18/20 (90%) |
| r01 (random) | 24 | 8/24 (33%) | 4 | 0/4 (0%) | 4/4 (100%) | 0/24 (0%) |
| r02 (random) | 24 | 22/24 (92%) | 20 | 14/20 (70%) | 20/20 (100%) | 12/24 (50%) |
| r03 (random) | 24 | 11/24 (46%) | 0 | – | – | 0/24 (0%) |
| r04 (random) | 24 | 12/24 (50%) | 20 | 10/20 (50%) | 18/20 (90%) | 2/24 (8%) |
| r05 (random) | 24 | 16/24 (67%) | 12 | 7/12 (58%) | 10/12 (83%) | 0/24 (0%) |
| r06 (random) | 24 | 24/24 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 0/24 (0%) |
| r07 (random) | 24 | 13/24 (54%) | 2 | 0/2 (0%) | 1/2 (50%) | 0/24 (0%) |
| r08 (random) | 24 | 9/24 (38%) | 5 | 0/5 (0%) | 0/5 (0%) | 1/24 (4%) |
| r09 (random) | 24 | 20/24 (83%) | 13 | 12/13 (92%) | 13/13 (100%) | 0/24 (0%) |
| r10 (random) | 24 | 10/24 (42%) | 2 | 0/2 (0%) | 0/2 (0%) | 0/24 (0%) |
| r11 (random) | 24 | 10/24 (42%) | 22 | 6/22 (27%) | 20/22 (91%) | 0/24 (0%) |
| r12 (random) | 24 | 24/24 (100%) | 21 | 20/21 (95%) | 21/21 (100%) | 1/24 (4%) |
| All | 688 | 505/688 (73%) | 371 | 292/371 (79%) | 352/371 (95%) | 253/688 (37%) |

Leaving one law out: closer than the sieve 71–75%; concordant runs within 0.1 75–83%; concordant runs within 0.2 94–96%; form recovered 29–38%.

Law-level view: the method is closer than the sieve in more than half of the runs of 13 of the 20 laws; among the 19 laws with a concordant run, the share of concordant runs within 0.2 has a minimum of 0% and a median of 100%.
