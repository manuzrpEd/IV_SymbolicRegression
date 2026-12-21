# The check of the control-function condition in the application (POST HOC)

Written by `experiments/phase36_enigh_check.py`. The J test at the control-function spline (`symiv.cfcheck.spline_j`), clustered by primary sampling unit; P's own J test; and what the rule F3 of Phase 38 would report at its draft levels (0.05, 0.05). The check was written after these data had been analysed.

Units: 24 of 24; the first step has the tuning of the record in 24.

| share | sample | n | spline J (df) | p | p, first stage known | P's J (df) | p | formula reported | F3 reports |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| food_home | full | 32007 | 83.8 (35) | 7e-06 | 0.456 | 32.1 (33) | 0.514 | no | P |
| food_away | full | 32007 | 38.7 (35) | 0.306 | 0.615 | 45.9 (34) | 0.0834 | yes | formula |
| clothing | full | 32007 | 50.0 (35) | 0.0483 | 0.285 | 54.9 (34) | 0.0132 | no | spline |
| energy | full | 32007 | 83.8 (35) | 7.02e-06 | 0.0662 | 63.1 (34) | 0.00176 | no | spline |
| public_transport | full | 32007 | 98.9 (35) | 5.19e-08 | 2.24e-06 | 91.1 (34) | 4.14e-07 | no | spline |
| vehicle_fuel | full | 32007 | 87.5 (35) | 2.21e-06 | 0.000175 | 140.4 (33) | 3.33e-15 | no | spline |
| communications | full | 32007 | 141.8 (35) | 8.55e-15 | 0.00369 | 70.4 (33) | 0.000162 | no | spline |
| leisure | full | 32007 | 36.5 (35) | 0.399 | 0.677 | 46.7 (32) | 0.0454 | no | spline |
| food_home | half1 | 16087 | 58.9 (30) | 0.00125 | 0.402 | 42.9 (29) | 0.0466 | no | spline |
| food_home | half2 | 15920 | 54.2 (30) | 0.00438 | 0.476 | 53.2 (29) | 0.00404 | no | spline |
| food_away | half1 | 16087 | 32.3 (30) | 0.355 | 0.554 | 29.4 (29) | 0.443 | yes | formula |
| food_away | half2 | 15920 | 33.6 (30) | 0.298 | 0.46 | 41.2 (28) | 0.0511 | no | spline |
| clothing | half1 | 16087 | 31.7 (30) | 0.379 | 0.718 | 29.8 (29) | 0.425 | yes | formula |
| clothing | half2 | 15920 | 47.9 (30) | 0.0202 | 0.104 | 52.8 (28) | 0.00312 | no | spline |
| energy | half1 | 16087 | 64.4 (30) | 0.000263 | 0.241 | 29.1 (28) | 0.406 | yes | formula |
| energy | half2 | 15920 | 55.0 (30) | 0.00355 | 0.138 | 44.0 (28) | 0.0279 | no | spline |
| public_transport | half1 | 16087 | 51.8 (30) | 0.00795 | 0.00573 | 43.7 (29) | 0.0392 | no | spline |
| public_transport | half2 | 15920 | 63.3 (30) | 0.000365 | 0.00598 | 56.2 (29) | 0.00179 | no | spline |
| vehicle_fuel | half1 | 16087 | 46.0 (30) | 0.0311 | 0.115 | 62.7 (28) | 0.000179 | no | spline |
| vehicle_fuel | half2 | 15920 | 49.3 (30) | 0.0145 | 0.0806 | 139.6 (28) | 9.08e-17 | no | spline |
| communications | half1 | 16087 | 65.3 (30) | 0.000199 | 0.591 | 69.3 (29) | 3.75e-05 | no | spline |
| communications | half2 | 15920 | 93.2 (30) | 2.14e-08 | 0.00382 | 90.1 (28) | 1.95e-08 | no | spline |
| leisure | half1 | 16087 | 35.1 (30) | 0.239 | 0.249 | 45.0 (28) | 0.0221 | no | spline |
| leisure | half2 | 15920 | 21.4 (30) | 0.873 | 0.913 | 38.8 (29) | 0.105 | no | spline |

The check at richer splines in log x: the p-value at the cross-validated tuning (J, q), then with J raised one step (u1) and two steps (u2) on the grid, q held, and two steps with q = 2 (u2q2); in brackets the number of columns of the spline in log x. Then the control spline in the first-stage residual with 7 and 11 columns instead of 4 (v8, v12), and 11 columns with J raised two steps (u2v12).

| share | sample | (J, q) | cross-validated | u1 | u2 | u2q2 | v8 | v12 | u2v12 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| food_home | full | (8, 2) | 7e-06 (19) | 7.68e-06 (23) | 6.55e-06 (27) | 6.55e-06 (27) | 3.71e-06 | 2.83e-06 | 2.38e-06 |
| food_away | full | (8, 1) | 0.306 (16) | 0.339 (20) | 0.361 (24) | 0.292 (27) | 0.241 | 0.258 | 0.296 |
| clothing | full | (8, 2) | 0.0483 (19) | 0.0509 (23) | 0.0517 (27) | 0.0517 (27) | 0.0552 | 0.0443 | 0.0481 |
| energy | full | (8, 2) | 7.02e-06 (19) | 6.8e-06 (23) | 7.83e-06 (27) | 7.83e-06 (27) | 8.83e-06 | 6.42e-06 | 9.83e-06 |
| public_transport | full | (8, 2) | 5.19e-08 (19) | 2.77e-08 (23) | 2.72e-08 (27) | 2.72e-08 (27) | 2.93e-08 | 4.99e-08 | 4.03e-08 |
| vehicle_fuel | full | (8, 2) | 2.21e-06 (19) | 2.03e-06 (23) | 2.1e-06 (27) | 2.1e-06 (27) | 1.61e-06 | 1.96e-06 | 1.53e-06 |
| communications | full | (6, 1) | 8.55e-15 (12) | 1.53e-14 (16) | 1.74e-14 (20) | 1.69e-13 (23) | 2.57e-15 | 3.71e-15 | 5.26e-15 |
| leisure | full | (6, 2) | 0.399 (15) | 0.372 (19) | 0.363 (23) | 0.363 (23) | 0.388 | 0.384 | 0.342 |
| food_home | half1 | (8, 2) | 0.00125 (19) | 0.00129 (23) | 0.0012 (27) | 0.0012 (27) | 0.000967 | 0.000984 | 0.00101 |
| food_home | half2 | (4, 2) | 0.00438 (11) | 0.0339 (15) | 0.0287 (19) | 0.0287 (19) | 0.0023 | 0.00198 | 0.0158 |
| food_away | half1 | (8, 1) | 0.355 (16) | 0.369 (20) | 0.371 (24) | 0.323 (27) | 0.358 | 0.306 | 0.323 |
| food_away | half2 | (8, 1) | 0.298 (16) | 0.309 (20) | 0.338 (24) | 0.251 (27) | 0.277 | 0.3 | 0.262 |
| clothing | half1 | (4, 0) | 0.379 (7) | 0.359 (11) | 0.379 (15) | 0.711 (19) | 0.388 | 0.329 | 0.379 |
| clothing | half2 | (8, 2) | 0.0202 (19) | 0.0205 (23) | 0.0203 (27) | 0.0203 (27) | 0.0297 | 0.0278 | 0.0277 |
| energy | half1 | (4, 2) | 0.000263 (11) | 0.000218 (15) | 0.000392 (19) | 0.000392 (19) | 0.000382 | 0.000302 | 0.000617 |
| energy | half2 | (8, 0) | 0.00355 (15) | 0.0028 (19) | 0.00279 (23) | 0.016 (27) | 0.00371 | 0.00332 | 0.00344 |
| public_transport | half1 | (8, 0) | 0.00795 (15) | 0.00257 (19) | 0.00324 (23) | 0.00512 (27) | 0.00363 | 0.0132 | 0.00673 |
| public_transport | half2 | (8, 2) | 0.000365 (19) | 0.000349 (23) | 0.00037 (27) | 0.00037 (27) | 0.000502 | 0.000479 | 0.000648 |
| vehicle_fuel | half1 | (8, 2) | 0.0311 (19) | 0.0321 (23) | 0.0311 (27) | 0.0311 (27) | 0.0304 | 0.0388 | 0.0382 |
| vehicle_fuel | half2 | (6, 2) | 0.0145 (15) | 0.0241 (19) | 0.0222 (23) | 0.0222 (23) | 0.0146 | 0.0119 | 0.0146 |
| communications | half1 | (6, 1) | 0.000199 (12) | 0.000205 (16) | 0.000243 (20) | 0.000434 (23) | 0.000116 | 0.00012 | 0.00013 |
| communications | half2 | (6, 2) | 2.14e-08 (15) | 2.44e-08 (19) | 2.26e-08 (23) | 2.26e-08 (23) | 1.53e-08 | 1.28e-08 | 1.18e-08 |
| leisure | half1 | (6, 0) | 0.239 (11) | 0.252 (15) | 0.257 (19) | 0.36 (23) | 0.257 | 0.24 | 0.233 |
| leisure | half2 | (6, 0) | 0.873 (11) | 0.845 (15) | 0.842 (19) | 0.858 (23) | 0.777 | 0.564 | 0.541 |

The moments alone: Hansen's J of the sieve (two-step efficient GMM, clustered) with the spline in log x of the first step and of u2, against the check at the same splines.

| share | sample | check, p | sieve J (df) | p | check u2, p | sieve u2 J (df) | p |
|---|---|---:|---:|---:|---:|---:|---:|
| food_home | full | 7e-06 | 7.6 (18) | 0.984 | 6.55e-06 | 7.0 (14) | 0.934 |
| food_away | full | 0.306 | 19.8 (21) | 0.533 | 0.361 | 17.9 (17) | 0.396 |
| clothing | full | 0.0483 | 15.9 (18) | 0.598 | 0.0517 | 15.2 (14) | 0.364 |
| energy | full | 7.02e-06 | 18.1 (18) | 0.45 | 7.83e-06 | 14.3 (14) | 0.43 |
| public_transport | full | 5.19e-08 | 13.2 (18) | 0.778 | 2.72e-08 | 5.5 (14) | 0.978 |
| vehicle_fuel | full | 2.21e-06 | 15.7 (18) | 0.612 | 2.1e-06 | 6.7 (14) | 0.945 |
| communications | full | 8.55e-15 | 29.8 (24) | 0.193 | 1.74e-14 | 25.2 (19) | 0.155 |
| leisure | full | 0.399 | 16.4 (21) | 0.748 | 0.363 | 12.8 (16) | 0.685 |
| food_home | half1 | 0.00125 | 12.5 (13) | 0.489 | 0.0012 | 8.9 (9) | 0.448 |
| food_home | half2 | 0.00438 | 17.2 (20) | 0.638 | 0.0287 | 5.8 (13) | 0.952 |
| food_away | half1 | 0.355 | 23.2 (16) | 0.108 | 0.371 | 17.9 (12) | 0.119 |
| food_away | half2 | 0.298 | 16.5 (16) | 0.416 | 0.338 | 8.9 (12) | 0.709 |
| clothing | half1 | 0.379 | 23.0 (24) | 0.522 | 0.379 | 14.9 (17) | 0.602 |
| clothing | half2 | 0.0202 | 15.5 (13) | 0.274 | 0.0203 | 17.9 (9) | 0.0361 |
| energy | half1 | 0.000263 | 16.5 (20) | 0.686 | 0.000392 | 7.5 (13) | 0.875 |
| energy | half2 | 0.00355 | 26.4 (17) | 0.067 | 0.00279 | 16.4 (13) | 0.227 |
| public_transport | half1 | 0.00795 | 17.5 (17) | 0.419 | 0.00324 | 10.7 (13) | 0.633 |
| public_transport | half2 | 0.000365 | 18.2 (13) | 0.148 | 0.00037 | 10.9 (9) | 0.282 |
| vehicle_fuel | half1 | 0.0311 | 7.2 (13) | 0.889 | 0.0311 | 5.8 (9) | 0.758 |
| vehicle_fuel | half2 | 0.0145 | 16.4 (16) | 0.425 | 0.0222 | 12.1 (11) | 0.36 |
| communications | half1 | 0.000199 | 16.4 (19) | 0.631 | 0.000243 | 12.2 (14) | 0.594 |
| communications | half2 | 2.14e-08 | 28.8 (16) | 0.0251 | 2.26e-08 | 8.8 (11) | 0.636 |
| leisure | half1 | 0.239 | 23.5 (20) | 0.264 | 0.257 | 16.3 (15) | 0.365 |
| leisure | half2 | 0.873 | 18.4 (20) | 0.561 | 0.842 | 10.6 (15) | 0.778 |

Out of sample: the Anderson-Rubin statistic on the other half of the sieve estimated on the moments of a half, and of the first step (the control-function spline) of that half; in brackets the statistic of the spline in the record of `phase36_enigh_formula.py`; and the statistic of the sieve with the variance of its estimate ("corrected").

| share | estimated on | critical value | sieve | sieve, corrected | spline |
|---|---|---:|---:|---:|---:|
| food_home | half1 | 45.0 | 52.2 * | 35.1 | 58.0 * (58.0) |
| food_home | half2 | 45.0 | 54.8 * | 43.0 | 53.8 * (53.8) |
| food_away | half1 | 45.0 | 38.1 | 28.9 | 41.0 (41.0) |
| food_away | half2 | 45.0 | 41.2 | 32.3 | 34.0 (34.0) |
| clothing | half1 | 45.0 | 47.6 * | 43.6 | 50.0 * (50.0) |
| clothing | half2 | 45.0 | 51.1 * | 24.2 | 33.6 (33.6) |
| energy | half1 | 45.0 | 45.0 * | 39.9 | 43.6 (43.6) |
| energy | half2 | 45.0 | 45.9 * | 28.4 | 69.6 * (69.6) |
| public_transport | half1 | 45.0 | 40.9 | 33.8 | 68.3 * (68.3) |
| public_transport | half2 | 45.0 | 36.6 | 25.8 | 64.6 * (64.6) |
| vehicle_fuel | half1 | 45.0 | 40.0 | 23.1 | 65.3 * (65.3) |
| vehicle_fuel | half2 | 45.0 | 53.7 * | 27.9 | 58.0 * (58.0) |
| communications | half1 | 45.0 | 43.9 | 38.5 | 61.1 * (61.1) |
| communications | half2 | 45.0 | 35.7 | 28.7 | 36.7 (36.7) |
| leisure | half1 | 45.0 | 48.7 * | 31.4 | 46.0 * (46.0) |
| leisure | half2 | 45.0 | 59.5 * | 44.4 | 59.9 * (59.9) |

Rejected (*): the sieve in 9 of 16, corrected in 0 of 16, the spline in 11 of 16.

On all households: the expenditure elasticity averaged over the interior households and at the median household, by the formula of the record (reported or not), the control-function spline, and the sieve estimated on the moments (standard error in brackets).

| share | check, p | mean: formula | spline | sieve (se) | median: formula | spline | sieve (se) |
|---|---:|---:|---:|---:|---:|---:|---:|
| food_home | 7e-06 | 0.44 | 0.44 | 0.42 (0.01) | 0.43 | 0.45 | 0.43 (0.20) |
| food_away | 0.31 | 1.88 | 1.93 | 2.09 (0.23) | 2.00 | 1.78 | -0.30 (0.84) |
| clothing | 0.048 | 1.17 | 1.23 | 1.30 (0.04) | 1.16 | 1.18 | 0.98 (0.54) |
| energy | 7e-06 | 0.88 | 0.89 | 0.84 (0.03) | 0.81 | 0.88 | 1.79 (0.45) |
| public_transport | 5.2e-08 | 0.46 | 0.35 | 0.23 (0.15) | 0.30 | 0.47 | 1.22 (0.66) |
| vehicle_fuel | 2.2e-06 | 2.39 | 2.41 | 2.26 (0.21) | 1.92 | 2.06 | 2.02 (0.65) |
| communications | 8.6e-15 | 1.39 | 1.36 | 1.43 (0.04) | 1.17 | 1.20 | 1.23 (0.05) |
| leisure | 0.4 | 1.80 | 1.75 | 1.91 (0.09) | 1.81 | 1.89 | 2.21 (0.25) |

P's formulas (Phase 28):

- food_home, full: `Max(0.476162477488232, x1**(-0.395257607816057))/(x0 + x1**(-0.207175857706737))`
- food_away, full: `0.138527419118214*x0/Max(2.765953351701, x0 + log(x1))`
- clothing, full: `0.0530383488674051 - 0.0913611802065905/(x1 + x1**x0)`
- energy, full: `0.0555675893676943/Max(x0, log(x1))**0.373541380360236`
- public_transport, full: `0.431247487687022/(x0**x0*x1 + 4.93913567007704)`
- vehicle_fuel, full: `0.125125027246086*exp(-7.09115389812641/(x0*x1*(x1 + 1.31432895546129)**x0))`
- communications, full: `0.113299734503172/Max(exp(Max(0.61678120396596, 1/(x0*x1**0.433805669581349))), log(x0*x1))`
- leisure, full: `0.000801590274302657*x1 + 0.0449002184152098 - 0.0473433457987558*exp(-0.341559499197842*x0)`

