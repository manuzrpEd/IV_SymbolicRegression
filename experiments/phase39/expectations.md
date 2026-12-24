# Phase 39: the expectations

Written by `experiments/phase39.py --part analysis` from 36 of 36 units.

| | expectation | holds |
|---|---|---|
| A1 | food: a formula reported on at least 2 of the 3 samples: 3 (E95: formula, BDP: formula, SHIW: formula) | yes |
| A2 | food, where a formula is reported: decreasing over the interior and elasticity at the median in (0, 1): E95: decreasing, elasticity 0.684; BDP: decreasing, elasticity 0.635; SHIW: decreasing, elasticity 0.139 | yes |
| A3 | food: the half selects the form of the whole sample in at least half of the halves, on at least 2 of the 3 samples: 0 (E95: same form in 4 of 10 (40%) of the halves (one direction enough: 5); BDP: same form in 2 of 10 (20%) of the halves (one direction enough: 2); SHIW: same form in 0 of 10 (0%) of the halves (one direction enough: 0)) | NO |
| A4 | food: the reported estimate of a half not rejected by the Anderson-Rubin test on the other half in >= 80%: 28 of 30 (93%) | yes |
| A5 | food, where a formula is reported: the bootstrap interval of the elasticity at the median shorter than the spline's and overlapping it: E95: formula [0.585, 0.758], spline [0.438, 0.743]; BDP: formula [0.559, 0.691], spline [0.538, 0.789]; SHIW: formula [-0.065, 0.286], spline [-0.196, 0.419] | yes |
| A6 | food: the elasticity at the median reported on all rows within half the length of H's interval of H's in >= 80% of the fits of H: 29 of 30 (97%) | yes |
| A7 | the other shares: a formula reported for at least 6 of 11: 7 | yes |
