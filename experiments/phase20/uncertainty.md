# Phase 20: uncertainty summaries for the share and the elasticity of food at home at median expenditure (not pre-specified)

Written by `experiments/phase20_uncertainty.py`, whose docstring defines the four summaries. (a) bootstrap over sampling units within the selected form; (b) range over the non-rejected forms at their S minimizers; (c) range over all accepted constants of all non-rejected forms (an inner approximation; "B": an end is at the bound of the parameter cube; "?": the two computations of an end disagree); (d) alternative estimators with percentile intervals from the same resamples as (a). None accounts for forms that the search did not propose; (a) is conditional on the selected form.

## Share at median expenditure

| Sample | Weighting | Verdict | Selected | (a) within the form | Forms | (b) across forms | (c) all accepted constants | (d) sieve | penalized sieve | control-function spline | Hull of (a)–(c) | Hull of (a)–(d) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0: all households | U | concordant | 0.361 | [0.359, 0.364] | 1 | 0.361 to 0.361 | 0.358 to 0.364 | 0.350 [0.345, 0.364] | 0.351 [0.335, 0.424] | 0.355 [0.352, 0.358] | 0.358 to 0.364 | 0.335 to 0.424 |
| S0: all households | W | concordant | 0.363 | [0.359, 0.367] | 2 | 0.363 to 0.366 | 0.359 to 0.369 | 0.360 [0.354, 0.372] | 0.367 [0.349, 0.397] | 0.357 [0.352, 0.362] | 0.359 to 0.369 | 0.349 to 0.397 |
| c2k0: two members, no minor | U | rejected | 0.326 (rejected by its S test) | [0.320, 0.334] | 2 | 0.321 to 0.326 | 0.316 to 0.327 | 0.318 [0.295, 0.352] | 0.330 [0.194, 0.337] | 0.321 [0.313, 0.331] | 0.316 to 0.334 | 0.194 to 0.352 |
| c2k0: two members, no minor | W | rejected | 0.318 (rejected by its S test) | [0.311, 0.345] | 1 | 0.312 to 0.312 | 0.310 to 0.313 | 0.311 [0.288, 0.330] | 0.312 [0.243, 0.353] | 0.315 [0.302, 0.326] | 0.310 to 0.345 | 0.243 to 0.353 |
| c3k1: three members, one minor | U | concordant | 0.349 | [0.342, 0.356] | 8 | 0.342 to 0.352 | 0.329 to 0.377 ? | 0.350 [0.339, 0.378] | 0.357 [0.314, 0.395] | 0.357 [0.346, 0.366] | 0.329 to 0.377 | 0.314 to 0.395 |
| c3k1: three members, one minor | W | concordant | 0.352 | [0.342, 0.363] | 8 | 0.352 to 0.363 | 0.334 to 0.390 ? | 0.409 [0.348, 0.446] | 0.374 [0.353, 0.459] | 0.359 [0.342, 0.373] | 0.334 to 0.390 | 0.334 to 0.459 |
| c4k2: four members, two minors | U | concordant | 0.379 | [0.370, 0.383] | 5 | 0.362 to 0.382 | 0.353 to 0.410 ? | 0.369 [0.358, 0.415] | 0.389 [0.362, 0.422] | 0.370 [0.359, 0.377] | 0.353 to 0.410 | 0.353 to 0.422 |
| c4k2: four members, two minors | W | discordant | 0.371 | [0.363, 0.380] | 8 | 0.364 to 0.387 | 0.354 to 0.419 ? | 0.449 [0.358, 0.458] | 0.445 [0.361, 0.475] | 0.371 [0.358, 0.383] | 0.354 to 0.419 | 0.354 to 0.475 |

## Expenditure elasticity at median expenditure

| Sample | Weighting | Verdict | Selected | (a) within the form | Forms | (b) across forms | (c) all accepted constants | (d) sieve | penalized sieve | control-function spline | Hull of (a)–(c) | Hull of (a)–(d) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0: all households | U | concordant | 0.495 | [0.478, 0.514] | 1 | 0.494 to 0.494 | 0.467 to 0.518 | 0.373 [0.287, 0.577] | 0.749 [-0.788, 1.722] | 0.425 [0.370, 0.464] | 0.467 to 0.518 | -0.788 to 1.722 |
| S0: all households | W | concordant | 0.496 | [0.470, 0.526] | 2 | 0.469 to 0.490 | 0.440 to 0.516 | 0.208 [-0.043, 0.481] | 0.444 [-0.580, 0.840] | 0.417 [0.352, 0.474] | 0.440 to 0.526 | -0.580 to 0.840 |
| c2k0: two members, no minor | U | rejected | 0.462 (rejected by its S test) | [0.454, 0.475] | 2 | 0.412 to 0.463 | 0.381 to 0.464 | 0.242 [-1.891, 0.409] | 0.015 [-7.052, 0.917] | 0.297 [0.130, 0.420] | 0.381 to 0.475 | -7.052 to 0.917 |
| c2k0: two members, no minor | W | rejected | 0.455 (rejected by its S test) | [0.442, 0.498] | 1 | 0.384 to 0.384 | 0.372 to 0.395 ? | 0.327 [-0.067, 0.447] | -0.045 [-0.604, 1.846] | 0.395 [0.188, 0.553] | 0.372 to 0.498 | -0.604 to 1.846 |
| c3k1: three members, one minor | U | concordant | 0.387 | [0.348, 0.434] | 8 | 0.320 to 0.466 | 0.024 to 0.493 ? | 0.341 [0.006, 0.436] | 0.120 [-2.137, 0.450] | 0.250 [0.123, 0.427] | 0.024 to 0.493 | -2.137 to 0.493 |
| c3k1: three members, one minor | W | concordant | 0.374 | [0.332, 0.438] | 8 | 0.277 to 0.459 | -0.048 to 0.494 B ? | -3.456 [-0.946, 0.471] | 0.130 [-2.131, 0.571] | 0.123 [-0.072, 0.322] | -0.048 to 0.494 | -2.131 to 0.571 |
| c4k2: four members, two minors | U | concordant | 0.446 | [0.386, 0.490] | 5 | 0.415 to 0.480 | 0.119 to 0.537 ? | 0.380 [0.004, 0.465] | 0.303 [0.001, 1.449] | 0.399 [0.256, 0.548] | 0.119 to 0.537 | 0.001 to 1.449 |
| c4k2: four members, two minors | W | discordant | 0.487 | [0.472, 0.602] | 8 | 0.376 to 0.477 | -0.367 to 0.531 B ? | 1.496 [-0.105, 0.498] | 0.616 [-0.694, 1.157] | 0.478 [0.286, 0.640] | -0.367 to 0.602 | -0.694 to 1.157 |

## (c) by form

| Cell | Form at its S minimizer | Constants | S saved | S recomputed | Accepted starts | Share: range | Elasticity: range | Seconds |
|---|---|---|---|---|---|---|---|---|
| c2k0:W | `0.02952*x0**2 - 0.5326*x0 + 2.401` | 3 | 27.35 | 27.35 | 9 | 0.310 to 0.313 | 0.372 to 0.395 ? | 55 |
| S0:U | `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 3 | 38.86 | 38.86 | 9 | 0.358 to 0.364 | 0.467 to 0.518 | 1360 |
| S0:W | `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` | 3 | 41.26 | 41.26 | 9 | 0.359 to 0.366 | 0.459 to 0.516 | 976 |
| S0:W | `Max(0.135, -0.5304*x0 + 1.963*log(x0))` | 3 | 42.42 | 42.42 | 9 | 0.363 to 0.369 | 0.440 to 0.500 | 1445 |
| c2k0:U | `Max(-0.01391, 2.068 - log(Max(4.21480087899149, x0)))` | 3 | 27.39 | 27.39 | 9 | 0.325 to 0.327 | 0.461 to 0.464 | 109 |
| c2k0:U | `0.02654*x0**2 - 0.4916*x0 + 2.263` | 3 | 24.89 | 24.89 | 9 | 0.316 to 0.326 | 0.381 to 0.444 | 93 |
| c3k1:U | `(0.6047*0.7796**x0*x0)**x0` | 2 | 11.88 | 11.88 | 9 | 0.338 to 0.359 | 0.309 to 0.463 | 43 |
| c3k1:U | `1.428 - 0.1878*x0` | 2 | 23.00 | 23.00 | 9 | 0.347 to 0.356 | 0.438 to 0.493 | 43 |
| c3k1:U | `(0.5513*0.7625**x0*x0**1.127)**x0` | 3 | 11.79 | 11.79 | 9 | 0.330 to 0.372 ? | 0.306 to 0.463 ? | 138 |
| c3k1:U | `(0.1816*0.5445**x0*x0**2.844)**x0 + 0.07476` | 4 | 8.94 | 8.94 | 9 | 0.329 to 0.377 ? | 0.024 to 0.490 ? | 200 |
| c3k1:U | `2.269 - 1.102*log(x0)` | 2 | 19.97 | 19.97 | 9 | 0.339 to 0.351 | 0.403 to 0.480 | 34 |
| c3k1:U | `0.02514*log(x0)**2 - 1.191*log(x0) + 2.347` | 3 | 19.96 | 19.96 | 9 | 0.332 to 0.358 | 0.384 to 0.492 | 63 |
| c3k1:U | `0.5504*x0 - 0.7382*Max(0, x0 - 1.935)` | 3 | 23.00 | 23.00 | 9 | 0.347 to 0.356 | 0.438 to 0.493 | 127 |
| c3k1:U | `0.024*x0**2 - 0.4734*x0 + 2.267` | 3 | 18.26 | 18.26 | 9 | 0.330 to 0.357 | 0.344 to 0.493 | 74 |
| c3k1:W | `(0.6073*0.7795**x0*x0)**x0` | 2 | 20.30 | 20.30 | 9 | 0.343 to 0.360 | 0.319 to 0.448 | 61 |
| c3k1:W | `1.484 - 0.1966*x0` | 2 | 24.15 | 24.15 | 9 | 0.349 to 0.359 | 0.412 to 0.476 | 38 |
| c3k1:W | `0.9206 - 0.01694*x0**2` | 2 | 24.10 | 24.10 | 9 | 0.356 to 0.365 | 0.427 to 0.491 | 28 |
| c3k1:W | `(0.2847*0.6466**x0*x0**2.051)**x0` | 3 | 17.36 | 17.36 | 9 | 0.341 to 0.386 ? | 0.265 to 0.452 ? | 145 |
| c3k1:W | `(0.06656*0.4193**x0*x0**4.279)**x0 + 0.08421` | 4 | 12.77 | 12.77 | 9 | 0.334 to 0.390 | -0.048 to 0.468 B ? | 218 |
| c3k1:W | `-1.1*log(x0)**2 + 2.703*log(x0) - 1.004` | 3 | 22.97 | 22.97 | 9 | 0.346 to 0.375 | 0.406 to 0.489 | 38 |
| c3k1:W | `0.1873*x0 - 0.3846*Max(0, x0 - 3.871)` | 3 | 23.64 | 23.64 | 9 | 0.349 to 0.372 | 0.346 to 0.478 | 58 |
| c3k1:W | `-0.008907*x0**2 - 0.09306*x0 + 1.187` | 3 | 23.97 | 23.97 | 9 | 0.345 to 0.371 | 0.407 to 0.494 | 53 |
| c4k2:U | `Max(0.1381, -0.5943*x0 + 2.169*log(x0))` | 3 | 10.41 | 10.41 | 9 | 0.365 to 0.388 | 0.284 to 0.533 | 56 |
| c4k2:U | `1.115*Max(0.1281, -0.03252*x0**2 + log(x0) - 0.3317)` | 4 | 10.03 | 10.03 | 9 | 0.365 to 0.410 ? | 0.119 to 0.537 ? | 162 |
| c4k2:U | `2.276 - 1.092*log(x0)` | 2 | 22.94 | 22.94 | 9 | 0.361 to 0.370 | 0.451 to 0.507 | 20 |
| c4k2:U | `0.1916*log(x0)**2 - 1.775*log(x0) + 2.882` | 3 | 22.57 | 22.57 | 10 | 0.355 to 0.372 | 0.426 to 0.511 | 50 |
| c4k2:U | `0.02507*x0**2 - 0.4866*x0 + 2.331` | 3 | 20.71 | 20.71 | 9 | 0.353 to 0.372 | 0.388 to 0.511 | 76 |
| c4k2:W | `1.514 - 0.1971*x0` | 2 | 24.07 | 24.07 | 9 | 0.366 to 0.375 | 0.433 to 0.501 | 21 |
| c4k2:W | `0.947 - 0.01694*x0**2` | 2 | 25.11 | 25.11 | 9 | 0.373 to 0.380 | 0.452 to 0.502 | 20 |
| c4k2:W | `Max(0.1303, -0.5943*x0 + 2.176*log(x0))` | 3 | 12.36 | 12.36 | 9 | 0.361 to 0.389 | 0.255 to 0.526 ? | 80 |
| c4k2:W | `2.033*Max(0.07124, -0.02506*x0**2 + log(x0) - 0.7241)` | 4 | 10.38 | 10.38 | 9 | 0.362 to 0.419 ? | -0.367 to 0.531 B ? | 171 |
| c4k2:W | `2.373 - 1.142*log(x0)` | 2 | 24.99 | 24.99 | 9 | 0.360 to 0.368 | 0.433 to 0.485 | 26 |
| c4k2:W | `-0.6885*log(x0)**2 + 1.269*log(x0) + 0.2683` | 3 | 23.76 | 23.76 | 9 | 0.359 to 0.383 | 0.428 to 0.502 | 39 |
| c4k2:W | `0.5331*x0 - 0.7302*Max(0, x0 - 2.073)` | 3 | 24.07 | 24.07 | 9 | 0.366 to 0.375 | 0.432 to 0.501 | 104 |
| c4k2:W | `0.005225*x0**2 - 0.2581*x0 + 1.69` | 3 | 24.01 | 24.01 | 9 | 0.354 to 0.381 | 0.408 to 0.504 | 66 |

## (d) replications

- S0:U: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 1055 s.
- S0:W: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 1281 s.
- c2k0:U: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 205 s.
- c2k0:W: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 242 s.
- c3k1:U: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 212 s.
- c3k1:W: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 208 s.
- c4k2:U: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 203 s.
- c4k2:W: used sieve 2SLS (cross-validated) 200, penalized sieve 200, control-function spline 200 of 200; 0 failed; 191 s.

## Timings

alt:c3k1:U:B10: 39 s; alt:c3k1:W:B10: 15 s; env:c2k0:W: 79 s; alt:S0:U:B3: 37 s; env:S0:U: 1382 s; alt:S0:U: 1055 s; alt:S0:W: 1281 s; alt:c2k0:U: 205 s; alt:c2k0:W: 242 s; alt:c3k1:U: 212 s; alt:c3k1:W: 208 s; alt:c4k2:U: 203 s; alt:c4k2:W: 191 s; env:S0:W: 2422 s; env:c2k0:U: 203 s; env:c3k1:U: 724 s; env:c3k1:W: 642 s; env:c4k2:U: 366 s; env:c4k2:W: 530 s.
