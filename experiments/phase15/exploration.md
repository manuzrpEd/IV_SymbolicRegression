# The control-function check on the runs of Phases 12 and 14 (exploratory)

Written by `experiments/phase15_exploration.py`. The rule was chosen on these runs; Phase 15 tests it on new ones. For each group: the runs that the report calls concordant and, for a threshold on the deviation, those that the amended verdict keeps and how many of them have a selected function within 0.1 and 0.2 sd of the law.

| Runs | N | Rule | Concordant | within 0.1 | within 0.2 | farther than 0.2 |
|---|---|---|---|---|---|---|
| Phase 12, one regressor | 688 | report alone | 371 | 292 | 352 | 19 |
| Phase 12, one regressor | 688 | deviation <= 0.05 | 284 | 254 | 282 | 2 |
| Phase 12, one regressor | 688 | deviation <= 0.10 | 348 | 292 | 343 | 5 |
| Phase 12, one regressor | 688 | deviation <= 0.15 | 363 | 292 | 352 | 11 |
| Phase 12, one regressor | 688 | deviation <= 0.20 | 367 | 292 | 352 | 15 |
| Phase 12, one regressor | 688 | Wald test, p >= 0.05 | 171 | 154 | 171 | 0 |
| Phase 14, laws outside the class, n = 2,000 | 440 | report alone | 200 | 82 | 161 | 39 |
| Phase 14, laws outside the class, n = 2,000 | 440 | deviation <= 0.05 | 32 | 28 | 32 | 0 |
| Phase 14, laws outside the class, n = 2,000 | 440 | deviation <= 0.10 | 113 | 65 | 111 | 2 |
| Phase 14, laws outside the class, n = 2,000 | 440 | deviation <= 0.15 | 140 | 67 | 130 | 10 |
| Phase 14, laws outside the class, n = 2,000 | 440 | deviation <= 0.20 | 165 | 79 | 147 | 18 |
| Phase 14, laws outside the class, n = 2,000 | 440 | Wald test, p >= 0.05 | 1 | 1 | 1 | 0 |
| Phase 14, laws outside the class, n = 8,000 | 88 | report alone | 48 | 29 | 46 | 2 |
| Phase 14, laws outside the class, n = 8,000 | 88 | deviation <= 0.05 | 24 | 24 | 24 | 0 |
| Phase 14, laws outside the class, n = 8,000 | 88 | deviation <= 0.10 | 42 | 29 | 42 | 0 |
| Phase 14, laws outside the class, n = 8,000 | 88 | deviation <= 0.15 | 46 | 29 | 46 | 0 |
| Phase 14, laws outside the class, n = 8,000 | 88 | deviation <= 0.20 | 47 | 29 | 46 | 1 |
| Phase 14, laws outside the class, n = 8,000 | 88 | Wald test, p >= 0.05 | 1 | 1 | 1 | 0 |
| Phase 14, new laws inside the class | 180 | report alone | 57 | 33 | 51 | 6 |
| Phase 14, new laws inside the class | 180 | deviation <= 0.05 | 37 | 30 | 36 | 1 |
| Phase 14, new laws inside the class | 180 | deviation <= 0.10 | 51 | 33 | 48 | 3 |
| Phase 14, new laws inside the class | 180 | deviation <= 0.15 | 54 | 33 | 51 | 3 |
| Phase 14, new laws inside the class | 180 | deviation <= 0.20 | 55 | 33 | 51 | 4 |
| Phase 14, new laws inside the class | 180 | Wald test, p >= 0.05 | 24 | 21 | 22 | 2 |

Runs of Phase 12 in which the form is recovered, and the Wald test at the 5% level:

| Design | Form recovered | Test rejects |
|---|---|---|
| D1 | 115 | 11 |
| D2 | 62 | 62 |
| D3 | 47 | 6 |
| D5 | 27 | 3 |
| D9 | 2 | 1 |
