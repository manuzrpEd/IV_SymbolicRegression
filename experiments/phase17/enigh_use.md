# Food at home on ENIGH 2022: functionals of the Engel curve across the accepted forms

Written by `experiments/phase17_enigh.py`, whose docstring is the specification. The analysis was specified after the earlier results of the application had been seen; it is not pre-specified. t is log quarterly monetary expenditure (hundreds of pesos); the instrument is log household wages; tests and weights are clustered by primary sampling unit. U: unweighted. W: the survey's expansion factor in the moments, the quantiles and the bootstrap (the search and the reduced-form check are unweighted).

## Samples

| Sample | Households | Sampling units | Used | Largest weight / mean weight |
|---|---|---|---|---|
| S0: all households of the application's sample | 32007 | 9003 | yes | 15.6 |
| c2k0: couple without children | 4774 | 3598 | yes | 8.0 |
| c3k1: couple with one child | 3834 | 2909 | yes | 8.4 |
| c4k2: couple with two children | 3724 | 2757 | yes | 15.8 |
| c5k3: couple with three children | 1185 | 1047 | no (fewer than 1500) | 7.3 |

Reproduction of the saved selection (S0, unweighted, against `phase12/apps_enigh.jsonl`): same formula True, same verdict True, |difference in S of the selection| 0, same number of candidates True and of other candidates in the set True; |difference in S| of the Working–Leser form 0, of the quadratic 0.

## Selection, verdict and set

| Sample | Weighting | n | K | Selected formula (source) | S (critical) | Verdict | Forms in the set | Check deviation (unweighted) | Verdict after the check | Working–Leser S | Quadratic S | Sieve J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | U | 32007 | 32 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` (plain) | 38.9 (46.2) | concordant | 1 of 18 | 0.026 | concordant | 70.5 (rejected) | 54.2 (rejected) | 7 |
| S0 | W | 32007 | 32 | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` (plain) | 41.3 (46.2) | concordant | 2 of 18 | 0.029 | concordant | 62.1 (rejected) | 60.0 (rejected) | 8 |
| c2k0 | U | 4774 | 17 | `2.068 - log(x0)` (plain) | 33.4 (27.6) | rejected | 2 of 18 | 0.042 | rejected | 38.8 (rejected) | 21.3 | 6 |
| c2k0 | W | 4774 | 17 | `2.07 - log(x0)` (plain) | 37.2 (27.6) | rejected | 1 of 18 | 0.042 | rejected | 37.6 (rejected) | 24.5 | 4 |
| c3k1 | U | 3834 | 16 | `(0.6064*0.7793**x0*x0)**x0` (plain) | 11.9 (26.3) | concordant | 8 of 18 | 0.059 | concordant | 23.0 | 18.1 | 4 |
| c3k1 | W | 3834 | 16 | `(0.6148*0.7779**x0*x0)**x0` (plain) | 20.3 (26.3) | concordant | 8 of 18 | 0.058 | concordant | 24.1 | 23.9 | 10 |
| c4k2 | U | 3724 | 16 | `Max(0.1212, -0.5778*x0 + 2.116*log(x0))` (plain) | 10.4 (26.3) | concordant | 5 of 17 | 0.000 | concordant | 27.7 (rejected) | 20.6 | 4 |
| c4k2 | W | 3724 | 16 | `1.476 - 0.1903*x0` (plain+templates) | 24.1 (26.3) | discordant | 8 of 17 | 0.000 | discordant | 24.1 | 24.0 | 8 |

"Forms in the set" counts the selected formula when its S test does not reject it. The forms of each set, at the constants that minimize their S statistics:

- S0|U: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, selected form)
- S0|W: `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` (S 41.3, selected form); `Max(0.135, -0.5304*x0 + 1.963*log(x0))` (S 42.4, 0.05 sd away)
- c2k0|U: `Max(-0.01391, 2.068 - log(Max(4.21480087899149, x0)))` (S 27.4, 0.01 sd away); `0.02654*x0**2 - 0.4916*x0 + 2.263` (S 24.9, 0.06 sd away)
- c2k0|W: `0.02952*x0**2 - 0.5326*x0 + 2.401` (S 27.4, 0.08 sd away)
- c3k1|U: `(0.6047*0.7796**x0*x0)**x0` (S 11.9, selected form); `1.428 - 0.1878*x0` (S 23.0, 0.06 sd away); `(0.5513*0.7625**x0*x0**1.127)**x0` (S 11.8, 0.01 sd away); `(0.1816*0.5445**x0*x0**2.844)**x0 + 0.07476` (S 8.9, 0.06 sd away); `2.269 - 1.102*log(x0)` (S 20.0, 0.05 sd away); `0.02514*log(x0)**2 - 1.191*log(x0) + 2.347` (S 20.0, 0.05 sd away); `0.5504*x0 - 0.7382*Max(0, x0 - 1.935)` (S 23.0, 0.06 sd away); `0.024*x0**2 - 0.4734*x0 + 2.267` (S 18.3, 0.05 sd away)
- c3k1|W: `(0.6073*0.7795**x0*x0)**x0` (S 20.3, selected form); `1.484 - 0.1966*x0` (S 24.2, 0.04 sd away); `0.9206 - 0.01694*x0**2` (S 24.1, 0.07 sd away); `(0.2847*0.6466**x0*x0**2.051)**x0` (S 17.4, 0.08 sd away); `(0.06656*0.4193**x0*x0**4.279)**x0 + 0.08421` (S 12.8, 0.11 sd away); `-1.1*log(x0)**2 + 2.703*log(x0) - 1.004` (S 23.0, 0.07 sd away); `0.1873*x0 - 0.3846*Max(0, x0 - 3.871)` (S 23.6, 0.04 sd away); `-0.008907*x0**2 - 0.09306*x0 + 1.187` (S 24.0, 0.06 sd away)
- c4k2|U: `Max(0.1381, -0.5943*x0 + 2.169*log(x0))` (S 10.4, selected form); `1.115*Max(0.1281, -0.03252*x0**2 + log(x0) - 0.3317)` (S 10.0, 0.05 sd away); `2.276 - 1.092*log(x0)` (S 22.9, 0.14 sd away); `0.1916*log(x0)**2 - 1.775*log(x0) + 2.882` (S 22.6, 0.15 sd away); `0.02507*x0**2 - 0.4866*x0 + 2.331` (S 20.7, 0.14 sd away)
- c4k2|W: `1.514 - 0.1971*x0` (S 24.1, selected form); `0.947 - 0.01694*x0**2` (S 25.1, 0.06 sd away); `Max(0.1303, -0.5943*x0 + 2.176*log(x0))` (S 12.4, 0.12 sd away); `2.033*Max(0.07124, -0.02506*x0**2 + log(x0) - 0.7241)` (S 10.4, 0.21 sd away); `2.373 - 1.142*log(x0)` (S 25.0, 0.06 sd away); `-0.6885*log(x0)**2 + 1.269*log(x0) + 0.2683` (S 23.8, 0.04 sd away); `0.5331*x0 - 0.7302*Max(0, x0 - 2.073)` (S 24.1, 0.03 sd away); `0.005225*x0**2 - 0.2581*x0 + 1.69` (S 24.0, 0.03 sd away)

## Functionals

Share at the 25th, 50th and 75th percentiles of expenditure (F1); the share at the 75th minus the share at the 25th (F2); the expenditure elasticity of food at home, 1 + f'/f, at the same percentiles (F3); the sign of f'' at the median (F4). Brackets: 2.5th and 97.5th percentiles of a cluster bootstrap that refits the constants of the selected form. They are conditional on that form and are not confidence intervals for the structural function. "Accepted forms": minimum to maximum over the forms of the set, each at its S minimizer. Working–Leser and quadratic: two-step GMM; "(rejected)" when the S test rejects the form.

### S0: all households of the application's sample (n = 32007)

| Weighting | Estimator | Share p25 | Share p50 | Share p75 | p75 − p25 | Elasticity p25 | Elasticity p50 | Elasticity p75 | Sign of f'' at p50 |
|---|---|---|---|---|---|---|---|---|---|
| U | Selected formula | 0.428 [0.425, 0.431] | 0.361 [0.359, 0.364] | 0.286 [0.283, 0.290] | -0.142 [-0.147, -0.137] | 0.602 [0.589, 0.616] | 0.495 [0.478, 0.514] | 0.322 [0.295, 0.353] | - |
| U | Accepted forms (1): range | 0.428 to 0.428 | 0.361 to 0.361 | 0.286 to 0.286 | -0.143 to -0.143 | 0.601 to 0.601 | 0.494 to 0.494 | 0.321 to 0.321 | - |
| U | Pooled set's formula (unweighted fit) | 0.430 | 0.352 | 0.280 | -0.150 | 0.487 | 0.453 | 0.398 | + |
| U | Working–Leser (rejected) | 0.422 | 0.358 | 0.289 | -0.133 | 0.596 | 0.523 | 0.410 | 0 |
| U | Quadratic (rejected) | 0.421 | 0.351 | 0.282 | -0.139 | 0.548 | 0.492 | 0.413 | + |
| U | Sieve 2SLS | 0.442 | 0.350 | 0.277 | -0.165 | 0.479 | 0.373 | 0.412 | + |
| W | Selected formula | 0.431 [0.426, 0.436] | 0.363 [0.359, 0.367] | 0.286 [0.280, 0.293] | -0.145 [-0.152, -0.137] | 0.603 [0.584, 0.624] | 0.496 [0.470, 0.526] | 0.320 [0.276, 0.370] | - |
| W | Accepted forms (2): range | 0.432 to 0.436 | 0.363 to 0.366 | 0.282 to 0.284 | -0.154 to -0.147 | 0.599 to 0.609 | 0.469 to 0.490 | 0.232 to 0.310 | - |
| W | Pooled set's formula (unweighted fit) | 0.423 | 0.345 | 0.272 | -0.151 | 0.485 | 0.449 | 0.390 | + |
| W | Working–Leser (rejected) | 0.426 | 0.359 | 0.289 | -0.137 | 0.594 | 0.520 | 0.402 | 0 |
| W | Quadratic (rejected) | 0.424 | 0.353 | 0.283 | -0.141 | 0.552 | 0.496 | 0.413 | + |
| W | Sieve 2SLS | 0.452 | 0.360 | 0.270 | -0.182 | 0.623 | 0.208 | 0.393 | + |

Quantiles of t (25th, 50th, 75th): U: 5.428, 5.806, 6.207; W: 5.456, 5.839, 6.249. Bootstrap replications used: U: 200 of 200; W: 200 of 200.

### c2k0: couple without children (n = 4774)

| Weighting | Estimator | Share p25 | Share p50 | Share p75 | p75 − p25 | Elasticity p25 | Elasticity p50 | Elasticity p75 | Sign of f'' at p50 |
|---|---|---|---|---|---|---|---|---|---|
| U | Selected formula (rejected by its S test) | 0.401 [0.396, 0.410] | 0.326 [0.320, 0.334] | 0.253 [0.247, 0.261] | -0.148 [-0.155, -0.144] | 0.529 [0.524, 0.538] | 0.462 [0.454, 0.475] | 0.357 [0.343, 0.376] | + |
| U | Accepted forms (2): range | 0.402 to 0.404 | 0.321 to 0.326 | 0.245 to 0.253 | -0.159 to -0.148 | 0.479 to 0.530 | 0.412 to 0.463 | 0.323 to 0.357 | + |
| U | Working–Leser (rejected) | 0.405 | 0.332 | 0.257 | -0.149 | 0.566 | 0.470 | 0.314 | 0 |
| U | Quadratic | 0.403 | 0.322 | 0.246 | -0.158 | 0.487 | 0.420 | 0.327 | + |
| U | Sieve 2SLS | 0.421 | 0.318 | 0.229 | -0.192 | 0.412 | 0.242 | 0.277 | + |
| W | Selected formula (rejected by its S test) | 0.398 [0.388, 0.425] | 0.318 [0.311, 0.345] | 0.240 [0.231, 0.270] | -0.158 [-0.164, -0.150] | 0.528 [0.518, 0.559] | 0.455 [0.442, 0.498] | 0.332 [0.311, 0.402] | + |
| W | Accepted forms (1): range | 0.402 to 0.402 | 0.312 to 0.312 | 0.228 to 0.228 | -0.174 to -0.174 | 0.458 to 0.458 | 0.384 to 0.384 | 0.280 to 0.280 | + |
| W | Working–Leser (rejected) | 0.403 | 0.325 | 0.241 | -0.162 | 0.557 | 0.450 | 0.259 | 0 |
| W | Quadratic | 0.401 | 0.312 | 0.230 | -0.171 | 0.471 | 0.397 | 0.291 | + |
| W | Sieve 2SLS | 0.409 | 0.311 | 0.221 | -0.188 | 0.435 | 0.327 | 0.209 | + |

Quantiles of t (25th, 50th, 75th): U: 5.294, 5.709, 6.139; W: 5.326, 5.768, 6.236. Bootstrap replications used: U: 200 of 200; W: 200 of 200.

### c3k1: couple with one child (n = 3834)

| Weighting | Estimator | Share p25 | Share p50 | Share p75 | p75 − p25 | Elasticity p25 | Elasticity p50 | Elasticity p75 | Sign of f'' at p50 |
|---|---|---|---|---|---|---|---|---|---|
| U | Selected formula | 0.433 [0.424, 0.440] | 0.349 [0.342, 0.356] | 0.258 [0.250, 0.269] | -0.175 [-0.185, -0.161] | 0.511 [0.476, 0.549] | 0.387 [0.348, 0.434] | 0.241 [0.195, 0.294] | + |
| U | Accepted forms (8): range | 0.423 to 0.443 | 0.342 to 0.352 | 0.251 to 0.269 | -0.192 to -0.156 | 0.487 to 0.558 | 0.320 to 0.466 | 0.165 to 0.323 | +, 0 |
| U | Working–Leser | 0.424 | 0.352 | 0.270 | -0.154 | 0.563 | 0.473 | 0.313 | 0 |
| U | Quadratic | 0.423 | 0.342 | 0.259 | -0.164 | 0.484 | 0.419 | 0.321 | + |
| U | Sieve 2SLS | 0.441 | 0.350 | 0.253 | -0.188 | 0.487 | 0.341 | 0.189 | + |
| W | Selected formula | 0.442 [0.428, 0.450] | 0.352 [0.342, 0.363] | 0.254 [0.245, 0.268] | -0.187 [-0.196, -0.168] | 0.504 [0.465, 0.559] | 0.374 [0.332, 0.438] | 0.219 [0.173, 0.294] | + |
| W | Accepted forms (8): range | 0.433 to 0.460 | 0.352 to 0.363 | 0.245 to 0.267 | -0.214 to -0.170 | 0.514 to 0.585 | 0.277 to 0.459 | 0.070 to 0.252 | +, -, 0 |
| W | Working–Leser | 0.432 | 0.354 | 0.265 | -0.166 | 0.555 | 0.458 | 0.276 | 0 |
| W | Quadratic | 0.429 | 0.344 | 0.257 | -0.172 | 0.487 | 0.420 | 0.315 | + |
| W | Sieve 2SLS | 0.367 | 0.409 | 0.254 | -0.113 | 2.197 | -3.456 | 0.594 | + |

Quantiles of t (25th, 50th, 75th): U: 5.340, 5.731, 6.173; W: 5.348, 5.750, 6.214. Bootstrap replications used: U: 200 of 200; W: 200 of 200.

### c4k2: couple with two children (n = 3724)

| Weighting | Estimator | Share p25 | Share p50 | Share p75 | p75 − p25 | Elasticity p25 | Elasticity p50 | Elasticity p75 | Sign of f'' at p50 |
|---|---|---|---|---|---|---|---|---|---|
| U | Selected formula | 0.449 [0.441, 0.457] | 0.379 [0.370, 0.383] | 0.291 [0.278, 0.300] | -0.158 [-0.174, -0.146] | 0.587 [0.551, 0.618] | 0.446 [0.386, 0.490] | 0.197 [0.087, 0.276] | - |
| U | Accepted forms (5): range | 0.435 to 0.454 | 0.362 to 0.382 | 0.285 to 0.293 | -0.169 to -0.143 | 0.504 to 0.594 | 0.415 to 0.480 | 0.073 to 0.395 | +, - |
| U | Working–Leser (rejected) | 0.437 | 0.372 | 0.300 | -0.137 | 0.583 | 0.510 | 0.392 | 0 |
| U | Quadratic | 0.436 | 0.363 | 0.289 | -0.147 | 0.511 | 0.458 | 0.382 | + |
| U | Sieve 2SLS | 0.452 | 0.369 | 0.282 | -0.169 | 0.496 | 0.380 | 0.263 | + |
| W | Selected formula | 0.441 [0.424, 0.448] | 0.371 [0.363, 0.380] | 0.294 [0.289, 0.314] | -0.147 [-0.156, -0.115] | 0.569 [0.557, 0.650] | 0.487 [0.472, 0.602] | 0.353 [0.319, 0.521] | 0 |
| W | Accepted forms (8): range | 0.439 to 0.464 | 0.364 to 0.387 | 0.276 to 0.294 | -0.188 to -0.152 | 0.521 to 0.612 | 0.376 to 0.477 | -0.108 to 0.359 | +, -, 0 |
| W | Working–Leser | 0.440 | 0.371 | 0.294 | -0.146 | 0.570 | 0.490 | 0.357 | 0 |
| W | Quadratic | 0.438 | 0.363 | 0.287 | -0.151 | 0.519 | 0.460 | 0.370 | + |
| W | Sieve 2SLS | 0.413 | 0.449 | 0.225 | -0.188 | 0.143 | 1.496 | -2.394 | - |

Quantiles of t (25th, 50th, 75th): U: 5.393, 5.750, 6.145; W: 5.436, 5.803, 6.209. Bootstrap replications used: U: 200 of 200; W: 200 of 200.

## Summary

Spread (maximum minus minimum) across the point estimators of a cell (selected formula, Working–Leser, quadratic, sieve, and for S0 the pooled set's formula), the width of the range over the accepted forms, and the width of the selected formula's conditional interval:

| Sample | Weighting | Share p50: spread | accepted forms | interval | p75 − p25: spread | accepted forms | interval | Elasticity p50: spread | accepted forms | interval | Signs of f'' at p50: selected / accepted forms / Working–Leser / quadratic / sieve |
|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | U | 0.011 | 0.000 | 0.005 | 0.032 | 0.000 | 0.010 | 0.150 | 0.000 | 0.036 | - / - / 0 / + / + / pooled + |
| S0 | W | 0.018 | 0.003 | 0.008 | 0.045 | 0.007 | 0.015 | 0.312 | 0.020 | 0.056 | - / - / 0 / + / + / pooled + |
| c2k0 | U | 0.015 | 0.005 | 0.014 | 0.044 | 0.011 | 0.011 | 0.229 | 0.050 | 0.021 | + / + / 0 / + / + |
| c2k0 | W | 0.013 | 0.000 | 0.035 | 0.030 | 0.000 | 0.014 | 0.128 | 0.000 | 0.056 | + / + / 0 / + / + |
| c3k1 | U | 0.010 | 0.010 | 0.014 | 0.033 | 0.035 | 0.024 | 0.132 | 0.146 | 0.086 | + / +, 0 / 0 / + / + |
| c3k1 | W | 0.065 | 0.011 | 0.021 | 0.074 | 0.045 | 0.028 | 3.913 | 0.182 | 0.107 | + / +, -, 0 / 0 / + / + |
| c4k2 | U | 0.016 | 0.019 | 0.014 | 0.032 | 0.027 | 0.028 | 0.130 | 0.065 | 0.104 | - / +, - / 0 / + / + |
| c4k2 | W | 0.086 | 0.023 | 0.017 | 0.042 | 0.037 | 0.041 | 1.036 | 0.101 | 0.130 | 0 / +, -, 0 / 0 / + / - |

- Across point estimators, the largest spread of the share at the median is 0.086 (c4k2|W), of the difference p75 − p25 0.074 (c3k1|W), of the elasticity at the median 3.913 (c3k1|W), at the 25th percentile 1.710 (c3k1|W) and at the 75th 2.764 (c4k2|W).
- The sign of f'' at the median differs among the point estimators whose f'' is not zero in 4 of 8 cells (S0|U, S0|W, c4k2|U, c4k2|W); the Working–Leser form has f'' = 0 by construction.
- The set has more than one form in 6 of 8 cells (S0|W, c2k0|U, c3k1|U, c3k1|W, c4k2|U, c4k2|W); where it has one form or none, the range over the accepted forms carries no information about agreement across forms.
- Among those, the widest range of the elasticity at the median over the accepted forms is 0.277 to 0.459 (c3k1|W); accepted forms with both signs of f'' at the median occur in 3 cells (c3k1|W, c4k2|U, c4k2|W).
- Comparison estimates (Working–Leser, quadratic, sieve, pooled) that fall inside the selected formula's conditional interval: share at the median 14 of 26; p75 − p25 11 of 26; elasticity at the median 9 of 26.
- Weighting: the selected form is the same under U and W in 3 of 4 samples and the verdict in 3; the largest weighted-minus-unweighted difference of the selected formula's share at the median is -0.008 (c2k0) and of its elasticity at the median +0.042 (c4k2); each is evaluated at the quantiles of its own weighting.
- Strata (U): the selected formula's elasticity at the stratum's median is 0.462 (c2k0), 0.387 (c3k1), 0.446 (c4k2); its share there 0.326 (c2k0), 0.349 (c3k1), 0.379 (c4k2); the sieve's elasticity 0.242 (c2k0), 0.341 (c3k1), 0.380 (c4k2); on S0 the selected formula gives 0.495 and 0.361.
- Strata (W): the selected formula's elasticity at the stratum's median is 0.455 (c2k0), 0.374 (c3k1), 0.487 (c4k2); its share there 0.318 (c2k0), 0.352 (c3k1), 0.371 (c4k2); the sieve's elasticity 0.327 (c2k0), -3.456 (c3k1), 1.496 (c4k2); on S0 the selected formula gives 0.496 and 0.363.
- Verdicts and check deviations: S0|U: concordant, deviation 0.026; S0|W: concordant, deviation 0.029; c2k0|U: rejected, deviation 0.042; c2k0|W: rejected, deviation 0.042; c3k1|U: concordant, deviation 0.059; c3k1|W: concordant, deviation 0.058; c4k2|U: concordant, deviation 0.000; c4k2|W: discordant, deviation 0.000.
- The S test rejects the Working–Leser form in 5 of 8 cells (S0|U, S0|W, c2k0|U, c2k0|W, c4k2|U) and the quadratic in 2 (S0|U, S0|W).

## Timings

- search c2k0: 233 s (8 formulas on the front)
- search c3k1: 12 s (8 formulas on the front)
- search c4k2: 8 s (7 formulas on the front)
- S0|U: analysis 316 s, bootstrap 407 s (200 replications)
- S0|W: analysis 312 s, bootstrap 448 s (200 replications)
- c2k0|U: analysis 19 s, bootstrap 57 s (200 replications)
- c2k0|W: analysis 18 s, bootstrap 79 s (200 replications)
- c3k1|U: analysis 29 s, bootstrap 63 s (200 replications)
- c3k1|W: analysis 24 s, bootstrap 64 s (200 replications)
- c4k2|U: analysis 20 s, bootstrap 75 s (200 replications)
- c4k2|W: analysis 21 s, bootstrap 49 s (200 replications)
