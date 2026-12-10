# Phase 20: domain and economic-restriction checks of the reported formulas (not pre-specified)

Written by `experiments/phase20_domain.py` with `symiv.domain`. Intervals of the regressor in the sample of each run: central (1st–99th percentile), sample (minimum to maximum), wide (the sample range extended by 10% of its length on each side). A budget share is also required to stay in [0, 1]. The check is numerical (a grid of 4,001 points and bisection).

## Counts

| Source | Formulas | Violation on the central interval | on the sample range | on the wide interval | With an active kink in the sample range | Fitted share outside [0, 1] for at least one household |
|---|---|---|---|---|---|---|
| ENIGH, 24 runs | 48 | 13 | 22 | 23 | 18 | 22 |
| ENIGH, hold-out | 14 | 4 | 6 | 7 | 4 | 6 |
| ENIGH food at home, phase17 | 61 | 4 | 43 | 43 | 14 | 43 |
| FES | 42 | 0 | 1 | 11 | 1 | 1 |
| orange juice | 44 | 0 | 0 | 0 | 3 | – |
| schooling | 32 | 2 | 2 | 2 | 1 | – |
| Phase 20, exclusion | 22 | 0 | 4 | 4 | 18 | 4 |
| Phase 20, weighted | 7 | 0 | 2 | 2 | 5 | 2 |
| Phase 20, stability | 22 | 0 | 5 | 5 | 17 | 5 |
| orange juice, covariances of Phase 20 | 128 | 2 | 6 | 9 | 9 | – |
| all | 420 | 25 | 91 | 106 | 90 | 83 |

## Violations on the central interval (1st–99th percentile)

| Source | Run | Formula | Interval | Violations | Households outside [0, 1] or non-finite |
|---|---|---|---|---|---|
| ENIGH, 24 runs | food_away, all, method (concordant) | `0.03758*x0 - 0.1665` | [4.34, 7.44] | share below 0 on [4.336, 4.43] | 453 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | food_away, all, pool (concordant) | `0.03758*x0 - 0.1665` | [4.34, 7.44] | share below 0 on [4.336, 4.43] | 453 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | communications, all, method (rejected) | `-0.5148*log(x0)**2 + 1.883*log(x0) - 1.663` | [4.34, 7.44] | share below 0 on [4.336, 4.434] | 468 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | communications, all, pool (rejected) | `-0.5148*log(x0)**2 + 1.883*log(x0) - 1.663` | [4.34, 7.44] | share below 0 on [4.336, 4.434] | 468 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | food_away, nokids, method (concordant) | `0.03934*x0 - 0.1718` | [4.33, 7.46] | share below 0 on [4.33, 4.366] | 161 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | food_away, nokids, pool (concordant) | `0.03934*x0 - 0.1718` | [4.33, 7.46] | share below 0 on [4.33, 4.366] | 161 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | leisure, nokids, method (rejected) | `0.013*x0 - 0.05963` | [4.33, 7.46] | share below 0 on [4.33, 4.586] | 296 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | leisure, nokids, pool (rejected) | `0.013*x0 - 0.05963` | [4.33, 7.46] | share below 0 on [4.33, 4.586] | 296 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | food_away, kids, method (rejected) | `0.03294*x0 - 0.1438` | [4.34, 7.42] | share below 0 on [4.338, 4.364] | 196 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, 24 runs | food_away, kids, pool (rejected) | `0.03294*x0 - 0.1438` | [4.34, 7.42] | share below 0 on [4.338, 4.364] | 196 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, 24 runs | public_transport, kids, method (concordant) | `x0**2*Max(-5.235e-7, 0.007285 - 0.001045*x0)` | [4.34, 7.42] | share below 0 on [6.97, 7.423] | 598 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, 24 runs | communications, kids, method (concordant) | `-0.4735*log(x0)**2 + 1.744*log(x0) - 1.55` | [4.34, 7.42] | share below 0 on [4.338, 4.485] | 305 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, 24 runs | communications, kids, pool (concordant) | `(x0 - 4.261)*exp(-0.513039404485701*x0) - 0.02653` | [4.34, 7.42] | share below 0 on [4.338, 4.533] | 345 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, hold-out | food_away, first half, method | `0.2091*log(x0) - 0.3139` | [4.34, 7.44] | share below 0 on [4.336, 4.489] | 529 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, hold-out | food_away, first half, pool | `0.2091*log(x0) - 0.3139` | [4.34, 7.44] | share below 0 on [4.336, 4.489] | 529 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, hold-out | communications, first half, method | `-0.5271*log(x0)**2 + 1.925*log(x0) - 1.698` | [4.34, 7.44] | share below 0 on [4.336, 4.437] | 474 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, hold-out | communications, first half, pool | `-0.5271*log(x0)**2 + 1.925*log(x0) - 1.698` | [4.34, 7.44] | share below 0 on [4.336, 4.437] | 474 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `0.9206 - 0.01694*x0**2` | [4.31, 7.48] | share below 0 on [7.372, 7.478] | 45 below 0, 0 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `-1.1*log(x0)**2 + 2.703*log(x0) - 1.004` | [4.31, 7.48] | share below 0 on [7.409, 7.478] | 42 below 0, 0 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `-0.008907*x0**2 - 0.09306*x0 + 1.187` | [4.31, 7.48] | share below 0 on [7.447, 7.478] | 40 below 0, 0 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `0.947 - 0.01694*x0**2` | [4.34, 7.48] | share below 0 on [7.477, 7.477] | 38 below 0, 0 above 1, 0 non-finite of 3724 |
| schooling | 30 within-cohort QOB contrasts (AK Table V): candidate 5 | `0.3519/(x0 - 8.089)` | [5, 21] | denominator x0 - 8.08940028660498 is zero at 8.0894 | 0 non-finite of 329509 |
| schooling | 3 overall QOB contrasts: candidate 8 | `0.5219/(x0 - 6.04)` | [5, 21] | denominator x0 - 6.04033090467795 is zero at 6.0403 | 0 non-finite of 329509 |
| orange juice, covariances of Phase 20 | product 4, promo, indep, ln n (rejected) | `-0.0515*x0/(x0 - 2.358)` | [2.33, 4.78] | denominator x0 - 2.35777040552495 is zero at 2.3578 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 4, cross, indep, ln n (rejected) | `0.005137/(-0.0268 + exp(-1.35421617892875*x0))` | [2.33, 4.78] | denominator -0.0268044928175292 + exp(-1.35421617892875*x0) is zero at 2.6725 | 0 non-finite of 9649 |

## Violations on the sample range that are not on the central interval

| Source | Run | Formula | Interval | Violations | Households outside [0, 1] or non-finite |
|---|---|---|---|---|---|
| ENIGH, 24 runs | food_home, all, pool (concordant) | `-0.7655 + 6.486/Max(4.954, x0)` | [1.51, 9.74] | share below 0 on [8.476, 9.743] | 18 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | energy, all, method (rejected) | `0.1329 - 0.01382*Max(5.968, x0)` | [1.51, 9.74] | share below 0 on [9.611, 9.743] | 2 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | energy, all, pool (concordant) | `-0.03334*log(x0)**2 + 0.1667 - 4.338*exp(-x0)` | [1.51, 9.74] | share below 0 on [1.512, 3.671], [9.332, 9.743] | 49 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | food_home, nokids, method (concordant) | `log(8.1956943359619/x0)` | [1.51, 9.74] | share below 0 on [8.198, 9.743]; share above 1 on [1.512, 3.014] | 21 below 0, 5 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | vehicle_fuel, all, pool (rejected) | `-Max(-0.1339, -6.185e-5*exp(1.241431568492*x0)) - 0.01332` | [1.51, 9.74] | share below 0 on [1.512, 4.327] | 312 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH, 24 runs | energy, nokids, pool (discordant) | `0.08175 - 0.0009003*x0**2` | [1.51, 9.74] | share below 0 on [9.531, 9.743] | 1 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | communications, nokids, method (discordant) | `x0*Max(0.06002, 0.1961 - 0.01592*x0) - 0.539` | [1.51, 9.74] | share below 0 on [1.512, 4.144], [8.169, 8.98] | 109 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | communications, nokids, pool (discordant) | `x0*Max(0.06002, 0.1961 - 0.01592*x0) - 0.539` | [1.51, 9.74] | share below 0 on [1.512, 4.144], [8.169, 8.98] | 109 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, 24 runs | energy, kids, pool (discordant) | `-0.09638 - 7.808*exp(-x0) + 0.9782/x0` | [2.2, 9.74] | share below 0 on [2.204, 3.938] | 44 below 0, 0 above 1, 0 non-finite of 17568 |
| ENIGH, hold-out | leisure, first half, method | `0.000211/(-0.00181 + exp(-0.690739588440949*x0))` | [1.51, 9.74] | denominator -0.00180954113230328 + exp(-0.690739588440949*x0) is zero at 9.1419; share below 0 on [9.142, 9.743]; share above 1 on [8.984, 9.14] | 4 below 0, 2 above 1, 0 non-finite of 32007 |
| ENIGH, hold-out | leisure, first half, pool | `0.000211/(-0.00181 + exp(-0.690739588440949*x0))` | [1.51, 9.74] | denominator -0.00180954113230328 + exp(-0.690739588440949*x0) is zero at 9.1419; share below 0 on [9.142, 9.743]; share above 1 on [8.984, 9.14] | 4 below 0, 2 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|U, wl | `1.348 - 0.1706*x0` | [1.51, 9.74] | share below 0 on [7.903, 9.743]; share above 1 on [1.512, 2.039] | 93 below 0, 1 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|U, quad | `0.01601*x0**2 - 0.3644*x0 + 1.928` | [1.51, 9.74] | share below 0 on [8.36, 9.743]; share above 1 on [1.512, 2.92] | 25 below 0, 8 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|U, pooled | `-0.7655 + 6.486/Max(4.954, x0)` | [1.51, 9.74] | share below 0 on [8.476, 9.743] | 18 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|W, wl | `1.368 - 0.1727*x0` | [1.51, 9.74] | share below 0 on [7.922, 9.743]; share above 1 on [1.512, 2.128] | 90 below 0, 1 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|W, quad | `0.01505*x0**2 - 0.354*x0 + 1.907` | [1.51, 9.74] | share below 0 on [8.358, 9.743]; share above 1 on [1.512, 2.926] | 25 below 0, 8 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | S0|W, pooled | `-0.7655 + 6.486/Max(4.954, x0)` | [1.51, 9.74] | share below 0 on [8.476, 9.743] | 18 below 0, 0 above 1, 0 non-finite of 32007 |
| ENIGH food at home, phase17 | c2k0|U, selected (rejected) | `2.068 - log(x0)` | [1.51, 9.39] | share below 0 on [7.909, 9.389]; share above 1 on [1.512, 2.909] | 12 below 0, 4 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|U, non-rejected form at its S minimizer | `Max(-0.01391, 2.068 - log(Max(4.21480087899149, x0)))` | [1.51, 9.39] | share below 0 on [7.91, 9.389] | 12 below 0, 0 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|U, non-rejected form at its S minimizer | `0.02654*x0**2 - 0.4916*x0 + 2.263` | [1.51, 9.39] | share below 0 on [8.535, 9.389]; share above 1 on [1.512, 3.08] | 2 below 0, 6 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|U, wl | `1.337 - 0.176*x0` | [1.51, 9.39] | share below 0 on [7.597, 9.389]; share above 1 on [1.512, 1.914] | 23 below 0, 1 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|U, quad | `0.02453*x0**2 - 0.4668*x0 + 2.187` | [1.51, 9.39] | share below 0 on [8.35, 9.389]; share above 1 on [1.512, 3.023] | 3 below 0, 5 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|W, selected (rejected) | `2.07 - log(x0)` | [1.51, 9.39] | share below 0 on [7.928, 9.389]; share above 1 on [1.512, 2.916] | 10 below 0, 4 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|W, non-rejected form at its S minimizer | `0.02952*x0**2 - 0.5326*x0 + 2.401` | [1.51, 9.39] | share below 0 on [8.87, 9.171]; share above 1 on [1.512, 3.198] | 1 below 0, 8 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|W, wl | `1.355 - 0.1786*x0` | [1.51, 9.39] | share below 0 on [7.586, 9.389]; share above 1 on [1.512, 1.985] | 24 below 0, 1 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c2k0|W, quad | `0.02685*x0**2 - 0.498*x0 + 2.292` | [1.51, 9.39] | share below 0 on [8.458, 9.389]; share above 1 on [1.512, 3.117] | 2 below 0, 7 above 1, 0 non-finite of 4774 |
| ENIGH food at home, phase17 | c3k1|U, non-rejected form at its S minimizer | `1.428 - 0.1878*x0` | [2.2, 9.1] | share below 0 on [7.606, 9.102]; share above 1 on [2.204, 2.28] | 21 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, non-rejected form at its S minimizer | `2.269 - 1.102*log(x0)` | [2.2, 9.1] | share below 0 on [7.839, 9.102]; share above 1 on [2.204, 3.163] | 10 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, non-rejected form at its S minimizer | `0.02514*log(x0)**2 - 1.191*log(x0) + 2.347` | [2.2, 9.1] | share below 0 on [7.853, 9.102]; share above 1 on [2.204, 3.188] | 10 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, non-rejected form at its S minimizer | `0.5504*x0 - 0.7382*Max(0, x0 - 1.935)` | [2.2, 9.1] | share below 0 on [7.606, 9.102]; share above 1 on [2.204, 2.28] | 21 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, non-rejected form at its S minimizer | `0.024*x0**2 - 0.4734*x0 + 2.267` | [2.2, 9.1] | share below 0 on [8.186, 9.102]; share above 1 on [2.204, 3.194] | 4 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, wl | `1.415 - 0.1854*x0` | [2.2, 9.1] | share below 0 on [7.629, 9.102]; share above 1 on [2.204, 2.235] | 21 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|U, quad | `0.0256*x0**2 - 0.4919*x0 + 2.32` | [2.2, 9.1] | share below 0 on [8.31, 9.102]; share above 1 on [2.204, 3.225] | 2 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `1.484 - 0.1966*x0` | [2.2, 9.1] | share below 0 on [7.551, 9.102]; share above 1 on [2.204, 2.463] | 25 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `0.1873*x0 - 0.3846*Max(0, x0 - 3.871)` | [2.2, 9.1] | share below 0 on [7.546, 9.102] | 25 below 0, 0 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, wl | `1.459 - 0.192*x0` | [2.2, 9.1] | share below 0 on [7.596, 9.102]; share above 1 on [2.204, 2.387] | 22 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c3k1|W, quad | `0.0253*x0**2 - 0.4907*x0 + 2.33` | [2.2, 9.1] | share below 0 on [8.296, 9.102]; share above 1 on [2.204, 3.256] | 3 below 0, 1 above 1, 0 non-finite of 3834 |
| ENIGH food at home, phase17 | c4k2|U, non-rejected form at its S minimizer | `2.276 - 1.092*log(x0)` | [2.84, 8.6] | share below 0 on [8.035, 8.596]; share above 1 on [2.839, 3.216] | 4 below 0, 2 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|U, non-rejected form at its S minimizer | `0.1916*log(x0)**2 - 1.775*log(x0) + 2.882` | [2.84, 8.6] | share below 0 on [8.16, 8.596]; share above 1 on [2.839, 3.39] | 4 below 0, 4 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|U, non-rejected form at its S minimizer | `0.02507*x0**2 - 0.4866*x0 + 2.331` | [2.84, 8.6] | share above 1 on [2.839, 3.294] | 0 below 0, 4 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|U, wl | `1.419 - 0.1821*x0` | [2.84, 8.6] | share below 0 on [7.792, 8.596] | 13 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|U, quad | `0.02315*x0**2 - 0.4628*x0 + 2.259` | [2.84, 8.6] | share below 0 on [8.461, 8.596]; share above 1 on [2.839, 3.246] | 1 below 0, 3 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, selected (discordant) | `1.476 - 0.1903*x0` | [2.84, 8.6] | share below 0 on [7.756, 8.596] | 16 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `1.514 - 0.1971*x0` | [2.84, 8.6] | share below 0 on [7.682, 8.596] | 20 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `2.373 - 1.142*log(x0)` | [2.84, 8.6] | share below 0 on [7.982, 8.596]; share above 1 on [2.839, 3.324] | 8 below 0, 4 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `-0.6885*log(x0)**2 + 1.269*log(x0) + 0.2683` | [2.84, 8.6] | share below 0 on [7.655, 8.596] | 21 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `0.5331*x0 - 0.7302*Max(0, x0 - 2.073)` | [2.84, 8.6] | share below 0 on [7.682, 8.596] | 20 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `0.005225*x0**2 - 0.2581*x0 + 1.69` | [2.84, 8.6] | share below 0 on [7.773, 8.596] | 13 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, wl | `1.468 - 0.1891*x0` | [2.84, 8.6] | share below 0 on [7.764, 8.596] | 13 below 0, 0 above 1, 0 non-finite of 3724 |
| ENIGH food at home, phase17 | c4k2|W, quad | `0.01939*x0**2 - 0.4213*x0 + 2.155` | [2.84, 8.6] | share below 0 on [8.241, 8.596]; share above 1 on [2.839, 3.218] | 3 below 0, 3 above 1, 0 non-finite of 3724 |
| FES | fares, nokids, method (discordant) | `0.004939*x0/(x0 - 3.805)` | [3.61, 6.95] | denominator x0 - 3.80518137072898 is zero at 3.8052; share below 0 on [3.609, 3.805]; share above 1 on [3.806, 3.824] | 1 below 0, 0 above 1, 0 non-finite of 628 |
| Phase 20, exclusion | lin:+1, selected (rejected) | `0.02446*x0**2 - 0.486*x0 + 2.345` | [1.51, 9.74] | share below 0 on [8.264, 9.743]; share above 1 on [1.512, 3.323] | 34 below 0, 18 above 1, 0 non-finite of 32007 |
| Phase 20, exclusion | lin:+2, selected (rejected) | `0.02963*x0**2 - 0.5675*x0 + 2.642` | [1.51, 9.74] | share below 0 on [7.988, 9.743]; share above 1 on [1.512, 3.551] | 75 below 0, 34 above 1, 0 non-finite of 32007 |
| Phase 20, exclusion | sq:-1, selected (rejected) | `0.02585*x0**2 - 0.4816*x0 + 2.272` | [1.51, 9.74] | share above 1 on [1.512, 3.185] | 0 below 0, 13 above 1, 0 non-finite of 32007 |
| Phase 20, exclusion | sq:-2, selected (rejected) | `3.353*x0*exp(-0.696955647652166*x0)` | [1.51, 9.74] | share above 1 on [1.512, 3.556] | 0 below 0, 34 above 1, 0 non-finite of 32007 |
| Phase 20, weighted | analyse:WU, selected (rejected) | `2.111 - log(x0)` | [1.51, 9.74] | share below 0 on [8.253, 9.743]; share above 1 on [1.512, 3.035] | 35 below 0, 10 above 1, 0 non-finite of 32007 |
| Phase 20, weighted | analyse:WW, selected (rejected) | `2.118 - log(x0)` | [1.51, 9.74] | share below 0 on [8.317, 9.743]; share above 1 on [1.512, 3.058] | 30 below 0, 10 above 1, 0 non-finite of 32007 |
| Phase 20, stability | analyse:4, selected (rejected) | `2.111 - log(x0)` | [1.51, 9.74] | share below 0 on [8.253, 9.743]; share above 1 on [1.512, 3.035] | 35 below 0, 10 above 1, 0 non-finite of 32007 |
| Phase 20, stability | analyse:4, non-rejected form | `2.212 - 1.056*log(Max(4.73272019918672, x0))` | [1.51, 9.74] | share below 0 on [8.122, 9.743] | 46 below 0, 0 above 1, 0 non-finite of 32007 |
| Phase 20, stability | analyse:5, non-rejected form | `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | [1.51, 9.74] | share above 1 on [1.512, 2.212] | 0 below 0, 2 above 1, 0 non-finite of 32007 |
| Phase 20, stability | analyse:pooled, non-rejected form | `2.212 - 1.056*log(Max(4.73272019842707, x0))` | [1.51, 9.74] | share below 0 on [8.122, 9.743] | 46 below 0, 0 above 1, 0 non-finite of 32007 |
| Phase 20, stability | analyse:pooled, non-rejected form | `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | [1.51, 9.74] | share above 1 on [1.512, 2.212] | 0 below 0, 2 above 1, 0 non-finite of 32007 |
| orange juice, covariances of Phase 20 | product 3, promo, indep, ln n (rejected) | `-0.02731/(x0 - 2.408)` | [1.95, 5.23] | denominator x0 - 2.40749589934108 is zero at 2.4075 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 9, promo, indep, ln n (rejected) | `-0.02631/(x0 - 1.553)` | [1.08, 4.81] | denominator x0 - 1.55284643415208 is zero at 1.5528 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 8, cross, indep, ln n (rejected) | `-0.06773/(x0 - 1.549)` | [1.42, 4.2] | denominator x0 - 1.54926192807922 is zero at 1.5493 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 8, cross, hac8, ln weeks (discordant) | `0.04081/(x0 - 1.545)` | [1.42, 4.2] | denominator x0 - 1.54544589768253 is zero at 1.5454 | 0 non-finite of 9649 |

## Violations on the wide interval that are not on the sample range

| Source | Run | Formula | Interval | Violations | Households outside [0, 1] or non-finite |
|---|---|---|---|---|---|
| ENIGH, 24 runs | energy, nokids, method (discordant) | `0.1154 - 0.01107*x0` | [0.689, 10.6] | share below 0 on [10.42, 10.57] | 0 below 0, 0 above 1, 0 non-finite of 14439 |
| ENIGH, hold-out | public_transport, first half, pool | `(x0*log(x0))**1.091*exp(-3.18625568117527*Max(1.66000410608542, x0 - 4.31733404191631))` | [0.689, 10.6] | non-finite on [0.6892, 0.9979]; base x0*log(x0) of a non-integer power is not positive on [0.6892, 0.9979] | 0 below 0, 0 above 1, 0 non-finite of 32007 |
| FES | alcohol, all, method (discordant) | `0.1933 - 0.02504*x0` | [3.23, 7.81] | share below 0 on [7.722, 7.811] | 0 below 0, 0 above 1, 0 non-finite of 1655 |
| FES | alcohol, all, pool (discordant) | `0.1933 - 0.02504*x0` | [3.23, 7.81] | share below 0 on [7.722, 7.811] | 0 below 0, 0 above 1, 0 non-finite of 1655 |
| FES | food, nokids, method (discordant) | `0.725 - 0.1017*x0` | [3.28, 7.28] | share below 0 on [7.129, 7.281] | 0 below 0, 0 above 1, 0 non-finite of 628 |
| FES | food, nokids, pool (discordant) | `-0.279*x0 + log(x0)` | [3.28, 7.28] | share below 0 on [6.949, 7.281] | 0 below 0, 0 above 1, 0 non-finite of 628 |
| FES | leisure, all, method (discordant) | `0.0005113*exp(x0)` | [3.23, 7.81] | share above 1 on [7.579, 7.811] | 0 below 0, 0 above 1, 0 non-finite of 1655 |
| FES | leisure, all, pool (discordant) | `0.0005113*exp(x0)` | [3.23, 7.81] | share above 1 on [7.579, 7.811] | 0 below 0, 0 above 1, 0 non-finite of 1655 |
| FES | fares, nokids, pool (discordant) | `Max(0.01875, 6.176 - 1.532*x0)` | [3.28, 7.28] | share above 1 on [3.275, 3.377] | 0 below 0, 0 above 1, 0 non-finite of 628 |
| FES | fuel, nokids, method (concordant) | `0.1147/(x0 - 3.366)` | [3.28, 7.28] | denominator x0 - 3.36554018228408 is zero at 3.3655; share below 0 on [3.275, 3.365]; share above 1 on [3.366, 3.479] | 0 below 0, 0 above 1, 0 non-finite of 628 |
| FES | leisure, kids, method (discordant) | `0.0004845*exp(x0)` | [4.16, 7.73] | share above 1 on [7.632, 7.726] | 0 below 0, 0 above 1, 0 non-finite of 1027 |
| FES | leisure, kids, pool (discordant) | `0.0004845*exp(x0)` | [4.16, 7.73] | share above 1 on [7.632, 7.726] | 0 below 0, 0 above 1, 0 non-finite of 1027 |
| orange juice, covariances of Phase 20 | product 8, promo, hac4, ln n (discordant) | `0.06529/(x0 - 1.419)` | [1.14, 4.48] | denominator x0 - 1.41914669051722 is zero at 1.4191 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 8, promo, hac8, ln n (discordant) | `0.1069/(x0 - 1.417)` | [1.14, 4.48] | denominator x0 - 1.41685529705438 is zero at 1.4169 | 0 non-finite of 9649 |
| orange juice, covariances of Phase 20 | product 8, promo, hac13, ln n (discordant) | `0.1412/(x0 - 1.415)` | [1.14, 4.48] | denominator x0 - 1.41450360521938 is zero at 1.4145 | 0 non-finite of 9649 |

## Active kinks of max/min terms

The percentile is the share of the run's sample at or below the kink. Left and right: the one-sided derivatives of the formula at the kink.

| Source | Run | Formula | Kink at (percentile) | Left derivative | Right derivative |
|---|---|---|---|---|---|
| ENIGH, 24 runs | clothing, all, pool (rejected) | `x0*Max(0.006857, 0.3504**x0)` | 4.751 (3.9) | -0.02731 | 0.006857 |
| ENIGH, 24 runs | food_home, all, method (concordant) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 7.047 (96.9) | -0.213 | -2.914e-12 |
| ENIGH, 24 runs | food_home, all, pool (concordant) | `-0.7655 + 6.486/Max(4.954, x0)` | 4.954 (7.1) | 5.551e-13 | -0.2643 |
| ENIGH, 24 runs | energy, all, method (rejected) | `0.1329 - 0.01382*Max(5.968, x0)` | 5.968 (61.0) | 6.939e-14 | -0.01382 |
| ENIGH, 24 runs | public_transport, all, method (rejected) | `0.002419/Max(0.04539, x0 - 6.254)` | 6.299 (79.5) | 0 | -1.174 |
| ENIGH, 24 runs | public_transport, all, pool (rejected) | `0.002419/Max(0.04539, x0 - 6.254)` | 6.299 (79.5) | -6.939e-14 | -1.174 |
| ENIGH, 24 runs | food_home, nokids, pool (discordant) | `Max(0.02134, 2.104 - Max(1.512, log(x0)))` | 4.534 (1.8) | 0 | -0.2206 |
| ENIGH, 24 runs | food_home, nokids, pool (discordant) | `Max(0.02134, 2.104 - Max(1.512, log(x0)))` | 8.029 (99.8) | -0.1245 | -1.735e-14 |
| ENIGH, 24 runs | leisure, all, pool (rejected) | `Max(0.008156, 0.09225*log(x0) - 0.1489)` | 5.486 (28.4) | -8.674e-15 | 0.01682 |
| ENIGH, 24 runs | vehicle_fuel, all, pool (rejected) | `-Max(-0.1339, -6.185e-5*exp(1.241431568492*x0)) - 0.01332` | 6.186 (73.9) | 0.1662 | 2.984e-12 |
| ENIGH, 24 runs | public_transport, nokids, method (rejected) | `(x0 + 10.0)*exp(-Max(5.29567829393836, x0 - 0.143547582121545))` | 5.439 (23.5) | 0.005013 | -0.07239 |
| ENIGH, 24 runs | public_transport, nokids, pool (rejected) | `Max(1.438, x0 - 4.73)**(-7.464)` | 6.168 (70.4) | -2.29e-12 | -0.346 |
| ENIGH, 24 runs | food_home, kids, pool (discordant) | `Max(0.1219, 1.516 - 0.198*Max(4.932, x0))` | 4.932 (7.1) | 0 | -0.198 |
| ENIGH, 24 runs | food_home, kids, pool (discordant) | `Max(0.1219, 1.516 - 0.198*Max(4.932, x0))` | 7.04 (97.1) | -0.198 | -3.081e-11 |
| ENIGH, 24 runs | public_transport, kids, method (concordant) | `x0**2*Max(-5.235e-7, 0.007285 - 0.001045*x0)` | 6.97 (96.6) | -0.05079 | -7.298e-06 |
| ENIGH, 24 runs | public_transport, kids, pool (discordant) | `Max(1.658, x0 - 4.441)**(-6.096)` | 6.099 (71.6) | 0 | -0.1683 |
| ENIGH, 24 runs | communications, nokids, method (discordant) | `x0*Max(0.06002, 0.1961 - 0.01592*x0) - 0.539` | 8.543 (100.0) | -0.07602 | 0.06002 |
| ENIGH, 24 runs | communications, nokids, pool (discordant) | `x0*Max(0.06002, 0.1961 - 0.01592*x0) - 0.539` | 8.543 (100.0) | -0.07602 | 0.06002 |
| ENIGH, 24 runs | vehicle_fuel, kids, pool (rejected) | `Max(-2.49, x0*(x0*(0.3058 - 0.01869*x0) - 1.564)) + 2.505` | 3.218 (0.0) | -0.1768 | 0 |
| ENIGH, 24 runs | vehicle_fuel, kids, pool (rejected) | `Max(-2.49, x0*(x0*(0.3058 - 0.01869*x0) - 1.564)) + 2.505` | 5.232 (16.9) | 0 | 0.1009 |
| ENIGH, 24 runs | vehicle_fuel, kids, pool (rejected) | `Max(-2.49, x0*(x0*(0.3058 - 0.01869*x0) - 1.564)) + 2.505` | 7.911 (99.8) | -0.2351 | 0 |
| ENIGH, 24 runs | energy, kids, method (discordant) | `1/(x0**1.48*Max(1.044, 5.369/x0)**10.0)` | 5.143 (13.3) | 0.09538 | -0.01657 |
| ENIGH, hold-out | energy, first half, method | `Max(5.873, x0)**(-1.692)` | 5.873 (54.7) | 3.469e-14 | -0.0144 |
| ENIGH, hold-out | energy, first half, pool | `Max(5.873, x0)**(-1.692)` | 5.873 (54.7) | 3.469e-14 | -0.0144 |
| ENIGH, hold-out | public_transport, first half, pool | `(x0*log(x0))**1.091*exp(-3.18625568117527*Max(1.66000410608542, x0 - 4.31733404191631))` | 5.977 (61.7) | 0.01903 | -0.194 |
| ENIGH, hold-out | vehicle_fuel, first half, pool | `Max(0.006668, 0.585 - Max(2.974, x0 - 3.808)/x0)` | 5.143 (12.3) | 2.784e-12 | 0.1125 |
| ENIGH, hold-out | vehicle_fuel, first half, pool | `Max(0.006668, 0.585 - Max(2.974, x0 - 3.808)/x0)` | 6.783 (93.7) | 0.06465 | -0.08278 |
| ENIGH, hold-out | vehicle_fuel, first half, pool | `Max(0.006668, 0.585 - Max(2.974, x0 - 3.808)/x0)` | 9.032 (100.0) | -0.04668 | -4.45e-12 |
| ENIGH food at home, phase17 | S0|U, selected (concordant) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 7.047 (96.9) | -0.213 | -2.914e-12 |
| ENIGH food at home, phase17 | S0|U, non-rejected form at its S minimizer | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 7.049 (96.9) | -0.2132 | -2.082e-12 |
| ENIGH food at home, phase17 | S0|U, pooled | `-0.7655 + 6.486/Max(4.954, x0)` | 4.954 (7.1) | 5.551e-13 | -0.2643 |
| ENIGH food at home, phase17 | S0|W, selected (concordant) | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` | 7.151 (97.7) | -0.2146 | -2.498e-12 |
| ENIGH food at home, phase17 | S0|W, non-rejected form at its S minimizer | `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` | 7.094 (97.2) | -0.2155 | -1.249e-12 |
| ENIGH food at home, phase17 | S0|W, non-rejected form at its S minimizer | `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | 1.693 (0.0) | 0 | 0.6292 |
| ENIGH food at home, phase17 | S0|W, non-rejected form at its S minimizer | `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | 6.884 (95.2) | -0.2453 | -3.331e-12 |
| ENIGH food at home, phase17 | S0|W, pooled | `-0.7655 + 6.486/Max(4.954, x0)` | 4.954 (7.1) | 5.551e-13 | -0.2643 |
| ENIGH food at home, phase17 | c2k0|U, non-rejected form at its S minimizer | `Max(-0.01391, 2.068 - log(Max(4.21480087899149, x0)))` | 4.215 (1.7) | 0 | -0.2373 |
| ENIGH food at home, phase17 | c2k0|U, non-rejected form at its S minimizer | `Max(-0.01391, 2.068 - log(Max(4.21480087899149, x0)))` | 8.02 (99.9) | -0.1247 | 8.674e-15 |
| ENIGH food at home, phase17 | c3k1|W, non-rejected form at its S minimizer | `0.1873*x0 - 0.3846*Max(0, x0 - 3.871)` | 3.871 (0.2) | 0.1873 | -0.1973 |
| ENIGH food at home, phase17 | c4k2|U, selected (concordant) | `Max(0.1212, -0.5778*x0 + 2.116*log(x0))` | 6.821 (94.3) | -0.2676 | -4.58e-12 |
| ENIGH food at home, phase17 | c4k2|U, non-rejected form at its S minimizer | `Max(0.1381, -0.5943*x0 + 2.169*log(x0))` | 6.724 (92.9) | -0.2717 | -1.388e-13 |
| ENIGH food at home, phase17 | c4k2|U, non-rejected form at its S minimizer | `1.115*Max(0.1281, -0.03252*x0**2 + log(x0) - 0.3317)` | 6.638 (91.4) | -0.3135 | -1.249e-12 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `Max(0.1303, -0.5943*x0 + 2.176*log(x0))` | 6.796 (94.0) | -0.2742 | 0 |
| ENIGH food at home, phase17 | c4k2|W, non-rejected form at its S minimizer | `2.033*Max(0.07124, -0.02506*x0**2 + log(x0) - 0.7241)` | 6.6 (90.5) | -0.3644 | 0 |
| FES | fares, nokids, pool (discordant) | `Max(0.01875, 6.176 - 1.532*x0)` | 4.019 (0.3) | -1.532 | -2.961e-11 |
| orange juice | product 1, promo, method | `Max(-0.3173, 4.071 - x0)` | 4.388 (40.6) | -1 | -2.776e-13 |
| orange juice | product 1, promo, pool | `Max(-0.3173, 4.071 - x0)` | 4.388 (40.6) | -1 | -7.661e-11 |
| orange juice | product 8, promo, pool | `Max(10.0/x0, x0) - 3.58` | 3.162 (34.4) | -1 | 1 |
| schooling | 30 within-cohort QOB contrasts (AK Table V): candidate 6 | `Max(-0.7345, 0.0942*x0 - 1.3)` | 6 (1.8) | 1.665e-12 | 0.0942 |
| Phase 20, exclusion | lin:+0, selected (concordant) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 7.047 (96.9) | -0.213 | -3.331e-12 |
| Phase 20, exclusion | lin:+0, non-rejected form | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 7.049 (96.9) | -0.2132 | 0 |
| Phase 20, exclusion | lin:-1, selected (rejected) | `Max(0.1444, -0.4632*x0 + 1.737*log(x0))` | 1.719 (0.0) | 4.163e-13 | 0.5472 |
| Phase 20, exclusion | lin:-1, selected (rejected) | `Max(0.1444, -0.4632*x0 + 1.737*log(x0))` | 6.964 (96.2) | -0.2139 | -4.163e-13 |
| Phase 20, exclusion | lin:+0.25, selected (concordant) | `Max(0.1097, -0.3604*x0 + log(x0) + 0.6949)` | 7.038 (96.8) | -0.2183 | 0 |
| Phase 20, exclusion | lin:+0.25, non-rejected form | `Max(0.1098, -0.361*x0 + log(x0) + 0.6985)` | 7.034 (96.8) | -0.2189 | 0 |
| Phase 20, exclusion | lin:-0.25, selected (concordant) | `Max(0.1196, -0.3492*x0 + log(x0) + 0.6301)` | 7.058 (97.0) | -0.2075 | -7.702e-12 |
| Phase 20, exclusion | lin:-0.25, non-rejected form | `Max(0.1188, -0.3493*x0 + log(x0) + 0.6304)` | 7.061 (97.0) | -0.2076 | -2.914e-12 |
| Phase 20, exclusion | lin:+0.5, selected (rejected) | `Max(0.1059, -0.3666*x0 + log(x0) + 0.7309)` | 7.02 (96.6) | -0.2242 | -6.453e-12 |
| Phase 20, exclusion | lin:-0.5, selected (concordant) | `Max(0.1245, -0.3435*x0 + log(x0) + 0.5968)` | 7.069 (97.1) | -0.202 | -6.939e-14 |
| Phase 20, exclusion | lin:-0.5, non-rejected form | `Max(0.1235, -0.3436*x0 + log(x0) + 0.5973)` | 7.074 (97.1) | -0.2022 | -3.747e-12 |
| Phase 20, exclusion | lin:-2, selected (rejected) | `Max(0.1658, -0.4183*x0 + 1.589*log(x0))` | 1.768 (0.0) | 1.249e-12 | 0.4801 |
| Phase 20, exclusion | lin:-2, selected (rejected) | `Max(0.1658, -0.4183*x0 + 1.589*log(x0))` | 6.986 (96.4) | -0.1909 | -4.58e-12 |
| Phase 20, exclusion | sq:+0.25, selected (concordant) | `Max(0.1063, -0.3534*x0 + log(x0) + 0.6545)` | 7.098 (97.3) | -0.2125 | -1.249e-12 |
| Phase 20, exclusion | sq:+0.25, non-rejected form | `Max(0.1058, -0.3536*x0 + log(x0) + 0.6561)` | 7.098 (97.3) | -0.2127 | -2.29e-12 |
| Phase 20, exclusion | sq:-0.25, selected (rejected) | `Max(0.122, -0.356*x0 + log(x0) + 0.6691)` | 7.004 (96.5) | -0.2132 | -4.788e-12 |
| Phase 20, exclusion | sq:+0.5, selected (rejected) | `Max(0.09764, -0.3521*x0 + log(x0) + 0.6475)` | 7.148 (97.6) | -0.2122 | -1.388e-13 |
| Phase 20, exclusion | sq:-0.5, selected (rejected) | `Max(0.1289, -0.357*x0 + log(x0) + 0.6741)` | 6.964 (96.2) | -0.2134 | -3.747e-12 |
| Phase 20, exclusion | sq:+1, selected (rejected) | `Max(0.08225, -0.3521*x0 + log(x0) + 0.6489)` | 7.225 (98.1) | -0.2137 | -3.331e-12 |
| Phase 20, exclusion | sq:+2, selected (rejected) | `Max(0.04792, -0.3542*x0 + log(x0) + 0.6633)` | 7.381 (98.8) | -0.2187 | -8.639e-12 |
| Phase 20, weighted | analyse:UU, selected (concordant) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 7.047 (96.9) | -0.213 | -2.914e-12 |
| Phase 20, weighted | analyse:UU, non-rejected form | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 7.049 (96.9) | -0.2132 | -2.082e-12 |
| Phase 20, weighted | analyse:UW, selected (concordant) | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` | 7.151 (97.7) | -0.2146 | -2.498e-12 |
| Phase 20, weighted | analyse:UW, non-rejected form | `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` | 7.094 (97.2) | -0.2155 | -1.249e-12 |
| Phase 20, weighted | analyse:UW, non-rejected form | `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | 1.693 (0.0) | 0 | 0.6292 |
| Phase 20, weighted | analyse:UW, non-rejected form | `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | 6.884 (95.2) | -0.2453 | -3.331e-12 |
| Phase 20, stability | analyse:1, non-rejected form | `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | 4.628 (2.6) | 0.1259 | -0.15 |
| Phase 20, stability | analyse:1, non-rejected form | `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | 5.709 (43.1) | -0.1949 | -0.2198 |
| Phase 20, stability | analyse:1, non-rejected form | `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | 5.627 (37.5) | -0.1855 | -0.2572 |
| Phase 20, stability | analyse:2, selected (concordant) | `Max(0.1075, log(0.739609429465532**x0*(x0 + 2.44511521759518)))` | 7.135 (97.6) | -0.1973 | -2.706e-12 |
| Phase 20, stability | analyse:2, non-rejected form | `Max(0.1068, log(0.739551591588788**x0*(x0 + 2.44851547331046)))` | 7.138 (97.6) | -0.1974 | -2.151e-12 |
| Phase 20, stability | analyse:3, selected (rejected) | `Max(0.1267, -0.5178*x0 + 1.917*log(x0))` | 1.683 (0.0) | 4.163e-12 | 0.6208 |
| Phase 20, stability | analyse:3, selected (rejected) | `Max(0.1267, -0.5178*x0 + 1.917*log(x0))` | 6.912 (95.6) | -0.2405 | -4.163e-12 |
| Phase 20, stability | analyse:4, non-rejected form | `2.212 - 1.056*log(Max(4.73272019918672, x0))` | 4.733 (3.7) | 0 | -0.2232 |
| Phase 20, stability | analyse:5, selected (concordant) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 7.047 (96.9) | -0.213 | 6.939e-14 |
| Phase 20, stability | analyse:5, non-rejected form | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 7.049 (96.9) | -0.2132 | -3.539e-12 |
| Phase 20, stability | analyse:5, non-rejected form | `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | 7.172 (97.8) | -0.1942 | -2.831e-11 |
| Phase 20, stability | analyse:pooled, non-rejected form | `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | 4.628 (2.6) | 0.1259 | -0.15 |
| Phase 20, stability | analyse:pooled, non-rejected form | `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | 5.709 (43.1) | -0.1949 | -0.2198 |
| Phase 20, stability | analyse:pooled, non-rejected form | `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | 5.627 (37.5) | -0.1855 | -0.2572 |
| Phase 20, stability | analyse:pooled, non-rejected form | `Max(0.1068, log(0.739551591586512**x0*(x0 + 2.44851547345486)))` | 7.138 (97.6) | -0.1974 | -1.943e-12 |
| Phase 20, stability | analyse:pooled, non-rejected form | `2.212 - 1.056*log(Max(4.73272019842707, x0))` | 4.733 (3.7) | 0 | -0.2232 |
| Phase 20, stability | analyse:pooled, non-rejected form | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 7.049 (96.9) | -0.2132 | -2.706e-12 |
| Phase 20, stability | analyse:pooled, non-rejected form | `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | 7.172 (97.8) | -0.1942 | -1.52e-11 |
| orange juice, covariances of Phase 20 | product 1, promo, week, ln n (discordant) | `Max(-0.3173, 4.071 - x0)` | 4.388 (40.6) | -1 | -2.776e-13 |
| orange juice, covariances of Phase 20 | product 1, promo, hac8, ln n (discordant) | `Max(-0.2853, 4.022 - x0)` | 4.307 (38.6) | -1 | 0 |
| orange juice, covariances of Phase 20 | product 1, promo, indep, ln n (rejected) | `Max(0.6809 - 0.1875*x0, 3.981 - x0)` | 4.062 (32.8) | -1 | -0.1875 |
| orange juice, covariances of Phase 20 | product 1, promo, hac4, ln n (discordant) | `Max(-0.2898, 4.028 - x0)` | 4.318 (38.6) | -1 | -2.748e-11 |
| orange juice, covariances of Phase 20 | product 1, promo, hac13, ln n (discordant) | `Max(-0.2708, 4.011 - x0)` | 4.282 (38.3) | -1 | -3.83e-11 |
| orange juice, covariances of Phase 20 | product 3, promo, indep, ln weeks (rejected) | `(4.885 - x0)*Max(3.227 - x0, x0 - 4.241)` | 3.734 (4.5) | -0.6439 | 1.658 |
| orange juice, covariances of Phase 20 | product 3, cross, indep, ln n (concordant) | `(4.649 - x0)*Max(3.496 - x0, x0 - 3.751)` | 3.623 (4.4) | -0.8985 | 1.154 |
| orange juice, covariances of Phase 20 | product 7, cross, indep, ln weeks (rejected) | `0.8686*Max(-0.1235, 6.305 - 2.0*x0)` | 3.214 (31.4) | -1.737 | -1.277e-11 |
| orange juice, covariances of Phase 20 | product 10, cross, indep, ln n (rejected) | `4.936 - 5.004*Max(0.7009, log(x0))` | 2.016 (7.0) | -6.661e-12 | -2.483 |

## Quartiles within 0.01 of an active kink

0 of 420 formulas have a quartile of the regressor within 0.01 of an active kink; for these the derivative and the elasticity at that quartile are not defined, and the two one-sided values are:


