# Phase 37, post hoc: sensitivity of the procedure to three of its fixed choices

Written by `experiments/phase37_sens.py --part report` on 324 samples (cells base1000, weak). The refit selects the formula of the record in 324; of the best 40 forms of the recomputed library ranking, the median number among the library forms of the run is 40.000.

## Candidates: formulas reported, within 0.2, and median errors of what is reported (function; elasticity)

| variant | group | samples | reported | reported within 0.2 | function | elasticity |
|---|---|---:|---:|---:|---:|---:|
| base | A | 108 | 102 | 76 | 0.112 | 0.045 |
| base | B | 108 | 80 | 69 | 0.100 | 0.077 |
| base | C | 108 | 10 | 8 | 0.133 | 0.456 |
| lib20 | A | 108 | 101 | 75 | 0.115 | 0.045 |
| lib20 | B | 108 | 80 | 69 | 0.100 | 0.077 |
| lib20 | C | 108 | 10 | 8 | 0.133 | 0.456 |
| lib80 | A | 108 | 102 | 77 | 0.112 | 0.045 |
| lib80 | B | 108 | 80 | 69 | 0.100 | 0.077 |
| lib80 | C | 108 | 10 | 8 | 0.133 | 0.456 |
| size10 | A | 108 | 99 | 76 | 0.105 | 0.049 |
| size10 | B | 108 | 63 | 55 | 0.136 | 0.118 |
| size10 | C | 108 | 9 | 7 | 0.133 | 0.456 |

Paired against the procedure as in Phase 37 (function error of what is reported): closer / farther, by more than 1e-9.

| variant | A | B | C |
|---|---|---|---|
| lib20 | 4 / 7 | 0 / 0 | 0 / 0 |
| lib80 | 2 / 1 | 0 / 0 | 0 / 0 |
| size10 | 17 / 15 | 16 / 20 | 1 / 3 |

## The bootstrap: coverage of the 95% intervals for the elasticities at the median point, samples with a reported formula

| forms | group | intervals | coverage | median length |
|---|---|---:|---:|---:|
| 3 | A | 197 | 85% | 0.109 |
| 3 | B | 137 | 73% | 0.116 |
| 5 | A | 197 | 88% | 0.119 |
| 5 | B | 137 | 77% | 0.134 |
| 10 | A | 197 | 90% | 0.131 |
| 10 | B | 137 | 79% | 0.170 |

Compute: 10.2 worker-hours, median 96 s per sample.

