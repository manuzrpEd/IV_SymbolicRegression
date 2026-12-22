# Phase 39: the expectations (trial)

Written by `experiments/phase39.py --part trial` from 2 of 2 units of the TRIAL on the development sample: a test of the code.

| | expectation | holds |
|---|---|---|
| A1 | food: a formula reported on at least 2 of the 1 samples: 1 (GAS: formula) | yes |
| A2 | food, where a formula is reported: decreasing over the interior and elasticity at the median in (0, 1): GAS: decreasing, elasticity 0.861 | yes |
| A3 | food: the half selects the form of the whole sample in at least half of the halves, on at least 2 of the 1 samples: 0 (GAS: same form in 0 of 2 (0%) of the halves (one direction enough: 0)) | NO |
| A4 | food: the reported estimate of a half not rejected by the Anderson-Rubin test on the other half in >= 80%: 2 of 2 (100%) | yes |
| A5 | food, where a formula is reported: the bootstrap interval of the elasticity at the median shorter than the spline's and overlapping it: GAS: formula [0.860, 1.000], spline [-0.225, 0.910] | yes |
| A6 | food: the elasticity at the median reported on all rows within half the length of H's interval of H's in >= 80% of the fits of H: 1 of 2 (50%) | NO |
| A7 | the other shares: a formula reported for at least 6 of 0: 0 | not evaluated |
