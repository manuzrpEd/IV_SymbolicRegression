# Phase 18, trial: nonparametric IV baselines (NOT PRE-SPECIFIED; trial seeds 910 and above)

Computed from `baselines.jsonl` only. Error: root mean squared distance to the law over the sample points, in
standard deviations of the law. A trial to choose baselines and measure their cost; not a result of the paper.
Records: 323 fits, 0 exceptions.

## Cell strong (D1, n = 2,000)

| estimator | fits | laws | median error | 90th pct | within 0.2 | median, textbook laws | median, laws outside | median error, fresh sample | median seconds per fit |
|---|---|---|---|---|---|---|---|---|---|
| sieve, cross-validated | 24 | 8 | 0.140 | 0.434 | 14/24 | 0.079 | 0.237 | 0.136 | 0.47 |
| sieve, penalized | 24 | 8 | 0.177 | 0.431 | 14/24 | 0.133 | 0.195 | 0.172 | 0.63 |
| control-function spline (assumes the condition) | 24 | 8 | 0.046 | 0.165 | 24/24 | 0.022 | 0.151 | 0.050 | 0.01 |
| kernel IV as coded | 16 | 8 | 0.359 | 0.808 | 0/16 | 0.463 | 0.340 | 0.355 | 16.77 |
| kernel IV, tuned | 24 | 8 | 0.204 | 0.446 | 11/24 | 0.145 | 0.215 | 0.208 | 2.04 |
| RKHS minimax (MMR-IV) | 24 | 8 | 0.151 | 0.382 | 16/24 | 0.099 | 0.250 | 0.147 | 2.81 |
| DeepIV | 4 | 4 | 0.372 | 0.636 | 1/4 | 0.290 | 0.473 | 0.381 | 17.72 |

The rows do not all rest on the same samples: the columns `fits` and `laws` say what each rests on.

Median error by law:

| law | sieve | pen | cf | kiv | kiv_tuned | mmr | deepiv |
|---|---|---|---|---|---|---|---|
| log | 0.022 (3) | 0.068 (3) | 0.011 (3) | 0.297 (2) | 0.026 (3) | 0.041 (3) | 0.086 (1) |
| power | 0.067 (3) | 0.176 (3) | 0.016 (3) | 0.621 (2) | 0.238 (3) | 0.052 (3) | - |
| kink | 0.167 (3) | 0.372 (3) | 0.047 (3) | 0.739 (2) | 0.351 (3) | 0.156 (3) | 0.495 (1) |
| saturation | 0.091 (3) | 0.067 (3) | 0.040 (3) | 0.314 (2) | 0.090 (3) | 0.160 (3) | - |
| p17_wave_100a | 0.113 (3) | 0.167 (3) | 0.044 (3) | 0.247 (2) | 0.072 (3) | 0.138 (3) | 0.248 (1) |
| p17_level_5 | 0.454 (3) | 0.450 (3) | 0.138 (3) | 0.856 (2) | 0.585 (3) | 0.504 (3) | - |
| p17_step_6 | 0.373 (3) | 0.262 (3) | 0.161 (3) | 0.340 (2) | 0.244 (3) | 0.270 (3) | 0.697 (1) |
| p17_bump_2 | 0.236 (3) | 0.177 (3) | 0.173 (3) | 0.343 (2) | 0.203 (3) | 0.196 (3) | - |

## Cell het (D1 {"het": 0.5}, n = 2,000)

| estimator | fits | laws | median error | 90th pct | within 0.2 | median, textbook laws | median, laws outside | median error, fresh sample | median seconds per fit |
|---|---|---|---|---|---|---|---|---|---|
| sieve, cross-validated | 24 | 8 | 0.239 | 0.539 | 11/24 | 0.118 | 0.312 | 0.232 | 0.55 |
| sieve, penalized | 24 | 8 | 0.221 | 0.533 | 10/24 | 0.176 | 0.288 | 0.218 | 0.57 |
| control-function spline (assumes the condition) | 24 | 8 | 0.227 | 0.439 | 9/24 | 0.170 | 0.276 | 0.225 | 0.01 |
| kernel IV as coded | 16 | 8 | 0.389 | 0.872 | 0/16 | 0.487 | 0.388 | 0.397 | 12.85 |
| kernel IV, tuned | 24 | 8 | 0.207 | 0.564 | 10/24 | 0.175 | 0.225 | 0.215 | 3.11 |
| RKHS minimax (MMR-IV) | 24 | 8 | 0.150 | 0.408 | 15/24 | 0.079 | 0.239 | 0.147 | 2.74 |
| DeepIV | 4 | 4 | 0.411 | 0.609 | 1/4 | 0.323 | 0.465 | 0.421 | 10.01 |

The rows do not all rest on the same samples: the columns `fits` and `laws` say what each rests on.

Median error by law:

| law | sieve | pen | cf | kiv | kiv_tuned | mmr | deepiv |
|---|---|---|---|---|---|---|---|
| log | 0.040 (3) | 0.155 (3) | 0.113 (3) | 0.296 (2) | 0.045 (3) | 0.027 (3) | 0.112 (1) |
| power | 0.100 (3) | 0.196 (3) | 0.081 (3) | 0.621 (2) | 0.246 (3) | 0.051 (3) | - |
| kink | 0.307 (3) | 0.339 (3) | 0.230 (3) | 0.800 (2) | 0.358 (3) | 0.173 (3) | 0.534 (1) |
| saturation | 0.160 (3) | 0.072 (3) | 0.412 (3) | 0.362 (2) | 0.140 (3) | 0.159 (3) | - |
| p17_wave_100a | 0.172 (3) | 0.207 (3) | 0.184 (3) | 0.323 (2) | 0.135 (3) | 0.132 (3) | 0.288 (1) |
| p17_level_5 | 0.556 (3) | 0.569 (3) | 0.482 (3) | 0.872 (2) | 0.578 (3) | 0.493 (3) | - |
| p17_step_6 | 0.451 (3) | 0.435 (3) | 0.343 (3) | 0.926 (2) | 0.466 (3) | 0.303 (3) | 0.642 (1) |
| p17_bump_2 | 0.240 (3) | 0.202 (3) | 0.225 (3) | 0.361 (2) | 0.212 (3) | 0.235 (3) | - |

## Cell strong8 (D1, n = 8,000)

| estimator | fits | laws | median error | 90th pct | within 0.2 | median, textbook laws | median, laws outside | median error, fresh sample | median seconds per fit |
|---|---|---|---|---|---|---|---|---|---|
| sieve, cross-validated | 8 | 8 | 0.110 | 0.317 | 5/8 | 0.066 | 0.247 | 0.089 | 1.13 |
| sieve, penalized | 8 | 8 | 0.206 | 0.490 | 4/8 | 0.179 | 0.206 | 0.206 | 0.93 |
| control-function spline (assumes the condition) | 8 | 8 | 0.077 | 0.172 | 8/8 | 0.031 | 0.162 | 0.071 | 0.09 |
| kernel IV as coded | 1 | 1 | 0.101 | 0.101 | 1/1 | - | 0.101 | 0.105 | 457.23 |
| kernel IV, tuned | 8 | 8 | 0.227 | 0.391 | 3/8 | 0.175 | 0.227 | 0.216 | 8.64 |
| RKHS minimax (MMR-IV) | 8 | 8 | 0.152 | 0.299 | 5/8 | 0.091 | 0.232 | 0.125 | 7.19 |
| DeepIV | 2 | 2 | 0.179 | 0.224 | 1/2 | 0.123 | 0.235 | 0.178 | 18.18 |

The rows do not all rest on the same samples: the columns `fits` and `laws` say what each rests on.

Median error by law:

| law | sieve | pen | cf | kiv | kiv_tuned | mmr | deepiv |
|---|---|---|---|---|---|---|---|
| log | 0.007 (1) | 0.045 (1) | 0.008 (1) | - | 0.021 (1) | 0.025 (1) | 0.123 (1) |
| power | 0.059 (1) | 0.269 (1) | 0.033 (1) | - | 0.258 (1) | 0.073 (1) | - |
| kink | 0.141 (1) | 0.481 (1) | 0.099 (1) | - | 0.417 (1) | 0.174 (1) | - |
| saturation | 0.074 (1) | 0.089 (1) | 0.030 (1) | - | 0.092 (1) | 0.109 (1) | - |
| p17_wave_100a | 0.078 (1) | 0.153 (1) | 0.054 (1) | 0.101 (1) | 0.058 (1) | 0.130 (1) | 0.235 (1) |
| p17_level_5 | 0.461 (1) | 0.512 (1) | 0.153 (1) | - | 0.380 (1) | 0.434 (1) | - |
| p17_step_6 | 0.255 (1) | 0.226 (1) | 0.170 (1) | - | 0.235 (1) | 0.223 (1) | - |
| p17_bump_2 | 0.238 (1) | 0.186 (1) | 0.175 (1) | - | 0.220 (1) | 0.241 (1) | - |

## Tuning at the edge of its grid

| estimator | cell | penalties chosen | at an end of the grid |
|---|---|---|---|
| kernel IV as coded | strong | 32 | 0 |
| kernel IV as coded | het | 32 | 0 |
| kernel IV as coded | strong8 | 2 | 0 |
| kernel IV, tuned | strong | 96 | 3 |
| kernel IV, tuned | het | 96 | 3 |
| kernel IV, tuned | strong8 | 32 | 0 |
| RKHS minimax (MMR-IV) | strong | 24 | 0 |
| RKHS minimax (MMR-IV) | het | 24 | 0 |
| RKHS minimax (MMR-IV) | strong8 | 8 | 0 |

## Seconds per fit (median; one fit at a time per process, on a machine that was busy with other work)

| estimator | n = 2,000 | fits | n = 8,000 | fits |
|---|---|---|---|---|
| sieve, cross-validated | 0.49 | 48 | 1.13 | 8 |
| sieve, penalized | 0.62 | 48 | 0.93 | 8 |
| control-function spline (assumes the condition) | 0.01 | 48 | 0.09 | 8 |
| kernel IV as coded | 13.99 | 32 | 457.23 | 1 |
| kernel IV, tuned | 2.66 | 48 | 8.64 | 8 |
| RKHS minimax (MMR-IV) | 2.74 | 48 | 7.19 | 8 |
| DeepIV | 10.11 | 8 | 18.18 | 2 |
