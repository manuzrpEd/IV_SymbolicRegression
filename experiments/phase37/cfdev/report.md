# Phase 37, development (post hoc): baselines with the control function, the test LM2, intervals for the spline

Written by `experiments/phase37_cfdev.py --part report`. Computed after the results of Phase 37 were known, on its samples: a description that chooses what a later evaluation should test, not evidence. Errors: RMS of the estimate minus the law over the sample, divided by the sd of the law ("function"); RMS error of the elasticities over the interior points ("elasticity").

Samples joined: 971 of 971. The refit selects the formula of the record in 971; the first step is reproduced by the bootstrap's fit with the tuning held in 971; the spline's function error equals that of the record (to 1e-9) in 971.

## 1. Median function error

| estimator | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |
|---|---:|---:|---:|---:|---:|---:|
| procedure | 0.072 | 0.065 | 0.134 | 0.209 | 0.253 | 0.196 |
| spline (its first step) | 0.124 | 0.176 | 0.134 | 0.209 | 0.253 | 0.196 |
| procedure, templates only | 0.120 | 0.171 | 0.134 | 0.209 | 0.253 | 0.196 |
| templates only, verdict ignored | 0.146 | 0.289 | 0.334 | 0.218 | 0.311 | 0.362 |
| translog with the control function | 0.261 | 0.493 | 0.333 | 0.604 | 0.644 | 0.363 |
| translog 2SLS | 0.356 | 0.532 | 0.369 | 0.433 | 0.582 | 0.338 |
| Cobb-Douglas with the control function | 0.520 | 0.757 | 0.421 | 0.680 | 0.846 | 0.421 |
| Cobb-Douglas 2SLS | 0.518 | 0.757 | 0.421 | 0.630 | 0.810 | 0.415 |
| average over candidates by BIC | 0.065 | 0.055 | 0.224 | 0.095 | 0.110 | 0.261 |
| formula ignoring endogeneity | 0.660 | 0.420 | 0.452 | 0.222 | 0.312 | 0.390 |
| extended control function | 0.166 | 0.194 | 0.153 | 0.172 | 0.238 | 0.180 |
| GMM selection P | 0.189 | 0.163 | 0.319 | 0.152 | 0.100 | 0.291 |
| sieve | 0.306 | 0.391 | 0.363 | 0.205 | 0.341 | 0.277 |
| adaptive sieve | 0.350 | 0.324 | 0.344 | 0.248 | 0.310 | 0.302 |

## 1. Median elasticity error

| estimator | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |
|---|---:|---:|---:|---:|---:|---:|
| procedure | 0.040 | 0.062 | 0.502 | 0.212 | 0.385 | 0.508 |
| spline (its first step) | 0.088 | 0.176 | 0.502 | 0.222 | 0.385 | 0.508 |
| procedure, templates only | 0.080 | 0.157 | 0.502 | 0.222 | 0.385 | 0.508 |
| templates only, verdict ignored | 0.091 | 0.215 | 0.954 | 0.148 | 0.258 | 0.975 |
| translog with the control function | 0.148 | 0.442 | 0.954 | 0.201 | 0.614 | 0.977 |
| translog 2SLS | 0.200 | 0.491 | 0.958 | 0.194 | 0.639 | 0.980 |
| Cobb-Douglas with the control function | 0.239 | 0.549 | 1.028 | 0.238 | 0.668 | 1.019 |
| Cobb-Douglas 2SLS | 0.239 | 0.545 | 1.028 | 0.247 | 0.747 | 1.024 |
| average over candidates by BIC | 0.038 | 0.049 | 0.764 | 0.120 | 0.183 | 0.759 |
| formula ignoring endogeneity | 0.299 | 0.368 | 0.924 | 0.280 | 0.389 | 0.910 |
| extended control function | 0.103 | 0.198 | 0.504 | 0.155 | 0.388 | 0.493 |
| GMM selection P | 0.089 | 0.136 | 0.956 | 0.098 | 0.102 | 0.991 |
| sieve | 0.181 | 0.420 | 0.959 | 0.196 | 0.527 | 0.940 |
| adaptive sieve | 0.207 | 0.323 | 0.889 | 0.179 | 0.452 | 0.856 |

## 2. The procedure against the new baselines, where the condition holds

Closer / farther (function error, by more than the tie), in the five cells where the condition holds; and the median error by d for groups A and B (the form of E6).

| baseline | A | B | C | A d=1 | A d=2 | A d=3 | B d=1 | B d=2 | B d=3 |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| procedure, templates only | 193/53 | 175/24 | 7/14 | 0.054 | 0.172 | 0.121 | 0.073 | 0.185 | 0.247 |
| translog with the control function | 246/24 | 270/0 | 260/9 | 0.228 | 0.370 | 0.283 | 0.395 | 0.435 | 0.569 |
| Cobb-Douglas with the control function | 265/4 | 270/0 | 263/6 | 0.465 | 0.562 | 0.525 | 0.583 | 0.696 | 0.799 |
| average over candidates by BIC | 107/163 | 82/175 | 205/64 | 0.057 | 0.083 | 0.062 | 0.036 | 0.046 | 0.154 |
| formula ignoring endogeneity | 270/0 | 245/25 | 269/1 | 0.738 | 0.820 | 0.306 | 0.384 | 0.380 | 0.462 |
| extended control function | 256/14 | 259/11 | 235/35 | 0.103 | 0.229 | 0.142 | 0.097 | 0.206 | 0.278 |
| procedure | - | - | - | 0.054 | 0.092 | 0.065 | 0.044 | 0.050 | 0.203 |

## 3. The test LM2 of the control-function condition

Share of samples where LM2 rejects, by cell (all groups and d).

| cell | samples | p < 0.05 | p < 0.01 | p < 0.0001 |
|---|---:|---:|---:|---:|
| base500 | 162 | 28% | 14% | 3% |
| base1000 | 162 | 36% | 20% | 8% |
| base2000 | 162 | 35% | 21% | 6% |
| weak | 162 | 23% | 7% | 1% |
| skew | 162 | 52% | 34% | 12% |
| hfs | 161 | 98% | 96% | 89% |

By d, in the cells where the condition holds and in hfs:

| d | holds, p < 0.05 | holds, p < 1e-4 | hfs, p < 0.05 | hfs, p < 1e-4 |
|---|---:|---:|---:|---:|
| 1 | 22% | 2% | 100% | 96% |
| 2 | 39% | 6% | 94% | 85% |
| 3 | 43% | 9% | 100% | 87% |

Where the procedure reports no formula: the share where LM2 rejects at 1e-4.

| | A | B | C |
|---|---:|---:|---:|
| holds | 0% of 13 | 30% of 69 | 2% of 246 |
| hfs | 94% of 49 | 88% of 52 | 87% of 54 |

### The J test at the spline

`symiv.cfcheck.spline_j` (records of experiments/phase37_splinej.py, 971 samples): the share that rejects; "naive": the same statistic with the first stage taken as known.

| cell | samples | p < 0.05 | p < 0.01 | naive, p < 0.05 |
|---|---:|---:|---:|---:|
| base500 | 162 | 2% | 0% | 1% |
| base1000 | 162 | 5% | 1% | 1% |
| base2000 | 162 | 3% | 1% | 1% |
| weak | 162 | 3% | 0% | 1% |
| skew | 162 | 6% | 0% | 2% |
| hfs | 161 | 84% | 72% | 34% |

By d and group, p < 0.05:

| | A, d=1 | A, d=2 | A, d=3 | B, d=1 | B, d=2 | B, d=3 | C, d=1 | C, d=2 | C, d=3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| holds | 2% | 4% | 2% | 6% | 2% | 1% | 8% | 1% | 7% |
| hfs | 82% | 72% | 94% | 94% | 61% | 56% | 94% | 100% | 100% |

Where the procedure reports no formula, the share where it rejects at 5%:

| | A | B | C |
|---|---:|---:|---:|
| holds | 38% of 13 | 3% of 69 | 5% of 246 |
| hfs | 82% of 49 | 69% of 52 | 98% of 54 |

## 4. Candidate rules with three outcomes

The formula if the procedure reports one; otherwise the fallback (P, the GMM selection on the instruments' moments, or x2, the extended control function) if LM2 rejects at the level, otherwise the spline. "all": the fallback whenever no formula is reported. Median function error and, in brackets, median elasticity error.

| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |
|---|---:|---:|---:|---:|---:|---:|
| procedure (formula or spline) | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.209 (0.212) | 0.253 (0.385) | 0.196 (0.508) |
| P if LM2 p < 0.05 | 0.072 (0.040) | 0.065 (0.062) | 0.172 (0.617) | 0.152 (0.098) | 0.108 (0.116) | 0.291 (0.985) |
| P if LM2 p < 0.01 | 0.072 (0.040) | 0.065 (0.062) | 0.148 (0.530) | 0.152 (0.098) | 0.113 (0.133) | 0.291 (0.985) |
| P if LM2 p < 0.0001 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.511) | 0.154 (0.101) | 0.118 (0.140) | 0.291 (0.985) |
| P whenever no formula | 0.075 (0.038) | 0.064 (0.061) | 0.318 (0.956) | 0.152 (0.098) | 0.108 (0.116) | 0.291 (0.991) |
| x2 if LM2 p < 0.05 | 0.072 (0.040) | 0.065 (0.062) | 0.148 (0.502) | 0.172 (0.150) | 0.238 (0.388) | 0.180 (0.493) |
| x2 if LM2 p < 0.01 | 0.072 (0.040) | 0.065 (0.062) | 0.139 (0.502) | 0.172 (0.150) | 0.238 (0.388) | 0.180 (0.493) |
| x2 if LM2 p < 0.0001 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.172 (0.150) | 0.238 (0.388) | 0.180 (0.493) |
| x2 whenever no formula | 0.072 (0.040) | 0.065 (0.062) | 0.151 (0.504) | 0.172 (0.150) | 0.238 (0.388) | 0.180 (0.493) |
| P if spline J p < 0.05 | 0.075 (0.040) | 0.065 (0.062) | 0.139 (0.511) | 0.167 (0.124) | 0.135 (0.188) | 0.291 (0.991) |
| P if spline J p < 0.01 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.167 (0.130) | 0.168 (0.234) | 0.280 (0.980) |
| x2 if spline J p < 0.05 | 0.072 (0.040) | 0.065 (0.062) | 0.136 (0.502) | 0.178 (0.150) | 0.222 (0.388) | 0.180 (0.493) |
| x2 if spline J p < 0.01 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.178 (0.150) | 0.222 (0.388) | 0.183 (0.499) |
| P if spline J p < 0.05 and P's J p >= 0.01 | 0.075 (0.040) | 0.065 (0.062) | 0.139 (0.505) | 0.160 (0.124) | 0.135 (0.188) | 0.236 (0.761) |
| P if spline J p < 0.05 and P's J p >= 0.05 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.505) | 0.160 (0.124) | 0.182 (0.211) | 0.227 (0.730) |
| P if spline J p < 0.05 and P's J p >= 0.1 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.505) | 0.160 (0.125) | 0.182 (0.222) | 0.212 (0.623) |
| P if spline J p < 0.05 and P's J p >= 0.25 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.505) | 0.160 (0.139) | 0.207 (0.234) | 0.211 (0.523) |
| P if spline J p < 0.05 and P's J p >= 0.5 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.505) | 0.178 (0.174) | 0.210 (0.267) | 0.203 (0.508) |
| P if spline J p < 0.01 and P's J p >= 0.01 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.160 (0.130) | 0.158 (0.229) | 0.236 (0.761) |
| P if spline J p < 0.01 and P's J p >= 0.05 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.160 (0.130) | 0.197 (0.234) | 0.227 (0.730) |
| P if spline J p < 0.01 and P's J p >= 0.1 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.160 (0.144) | 0.197 (0.234) | 0.212 (0.623) |
| P if spline J p < 0.01 and P's J p >= 0.25 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.160 (0.157) | 0.210 (0.307) | 0.211 (0.523) |
| P if spline J p < 0.01 and P's J p >= 0.5 | 0.075 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.178 (0.181) | 0.215 (0.336) | 0.203 (0.508) |
| P if no formula and P's J p >= 0.01 | 0.075 (0.038) | 0.064 (0.061) | 0.247 (0.920) | 0.122 (0.098) | 0.108 (0.116) | 0.236 (0.761) |
| P if no formula and P's J p >= 0.05 | 0.075 (0.039) | 0.064 (0.061) | 0.231 (0.709) | 0.122 (0.098) | 0.118 (0.133) | 0.227 (0.730) |
| P if no formula and P's J p >= 0.1 | 0.075 (0.040) | 0.064 (0.060) | 0.215 (0.677) | 0.122 (0.101) | 0.121 (0.140) | 0.212 (0.623) |
| P if no formula and P's J p >= 0.25 | 0.075 (0.040) | 0.064 (0.060) | 0.185 (0.604) | 0.122 (0.124) | 0.155 (0.194) | 0.211 (0.523) |
| P if no formula and P's J p >= 0.5 | 0.075 (0.039) | 0.064 (0.061) | 0.155 (0.567) | 0.127 (0.156) | 0.187 (0.222) | 0.203 (0.508) |

How often each rule with P's J falls back on P (share of all samples of the block), and the share where P's own J test rejects at 5%:

| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs |
|---|---:|---:|---:|---:|---:|---:|
| P#sj0.05&pj0.01 | 1% | 1% | 2% | 72% | 59% | 54% |
| P#sj0.05&pj0.05 | 1% | 1% | 1% | 70% | 54% | 39% |
| P#sj0.05&pj0.1 | 1% | 0% | 1% | 62% | 52% | 33% |
| P#sj0.05&pj0.25 | 1% | 0% | 1% | 55% | 41% | 20% |
| P#sj0.05&pj0.5 | 0% | 0% | 0% | 30% | 33% | 17% |
| P#sj0.01&pj0.01 | 0% | 0% | 0% | 62% | 52% | 50% |
| P#sj0.01&pj0.05 | 0% | 0% | 0% | 60% | 46% | 37% |
| P#sj0.01&pj0.1 | 0% | 0% | 0% | 53% | 44% | 31% |
| P#sj0.01&pj0.25 | 0% | 0% | 0% | 49% | 37% | 19% |
| P#sj0.01&pj0.5 | 0% | 0% | 0% | 25% | 30% | 15% |
| P#sjall&pj0.01 | 4% | 23% | 69% | 89% | 89% | 54% |
| P#sjall&pj0.05 | 3% | 22% | 56% | 87% | 83% | 39% |
| P#sjall&pj0.1 | 3% | 21% | 47% | 79% | 80% | 33% |
| P#sjall&pj0.25 | 2% | 19% | 32% | 72% | 65% | 20% |
| P#sjall&pj0.5 | 1% | 17% | 19% | 43% | 56% | 17% |
| P's J rejects at 5% | 7% | 7% | 36% | 8% | 15% | 61% |

How often each rule gives a formula (the procedure's, or P's on the fallback) farther than 0.2 from the law (function error), as a share of all samples of the block; and, in the last two columns, the median function error of the rule over the samples of C in hfs relative to the spline's, and over A and B in hfs relative to the procedure's.

| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs | C hfs: rule / spline | A+B hfs: rule / procedure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P#sj0.05&pj0.01 | 17% | 6% | 3% | 38% | 15% | 33% | 1.200 | 0.678 |
| P#sj0.05&pj0.05 | 16% | 6% | 2% | 36% | 13% | 24% | 1.156 | 0.784 |
| P#sj0.05&pj0.1 | 16% | 6% | 2% | 28% | 13% | 19% | 1.080 | 0.784 |
| P#sj0.05&pj0.25 | 16% | 6% | 2% | 25% | 9% | 13% | 1.072 | 0.827 |
| P#sj0.05&pj0.5 | 16% | 6% | 1% | 11% | 7% | 11% | 1.033 | 0.910 |
| P#sj0.01&pj0.01 | 16% | 6% | 1% | 32% | 11% | 30% | 1.200 | 0.705 |
| P#sj0.01&pj0.05 | 16% | 6% | 1% | 30% | 9% | 22% | 1.156 | 0.787 |
| P#sj0.01&pj0.1 | 16% | 6% | 1% | 23% | 9% | 17% | 1.080 | 0.787 |
| P#sj0.01&pj0.25 | 16% | 6% | 1% | 23% | 7% | 11% | 1.072 | 0.891 |
| P#sj0.01&pj0.5 | 16% | 6% | 1% | 9% | 6% | 9% | 1.033 | 0.918 |
| P#sjall&pj0.01 | 18% | 22% | 56% | 40% | 28% | 33% | 1.200 | 0.488 |
| P#sjall&pj0.05 | 17% | 21% | 44% | 38% | 26% | 24% | 1.156 | 0.527 |
| P#sjall&pj0.1 | 17% | 20% | 38% | 30% | 26% | 19% | 1.080 | 0.536 |
| P#sjall&pj0.25 | 17% | 19% | 27% | 26% | 20% | 13% | 1.072 | 0.634 |
| P#sjall&pj0.5 | 16% | 17% | 16% | 11% | 19% | 11% | 1.033 | 0.738 |

Rules with the average over the candidates by BIC ("bma"): F_bma reports the average where the procedure reports a formula and the spline elsewhere; "F#bmasj..." falls back on the average, "bma#bmasj..." also reports the average where the procedure reports a formula. Median function error, (elasticity error), and in the last two columns closer/farther than the procedure over A and B, where the condition holds and in hfs.

| rule | A, holds | B, holds | C, holds | A, hfs | B, hfs | C, hfs | vs F, AB holds | vs F, AB hfs |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| F_bma | 0.069 (0.039) | 0.065 (0.052) | 0.134 (0.502) | 0.209 (0.212) | 0.253 (0.385) | 0.196 (0.508) | 274/171 | 2/4 |
| F#bmasj0.05 | 0.072 (0.040) | 0.065 (0.061) | 0.134 (0.509) | 0.127 (0.145) | 0.191 (0.233) | 0.261 (0.759) | 5/2 | 60/16 |
| F#bmasj0.05&pj0.05 | 0.072 (0.040) | 0.065 (0.061) | 0.134 (0.502) | 0.127 (0.145) | 0.206 (0.235) | 0.212 (0.650) | 3/2 | 52/14 |
| F#bmasj0.05&pj0.25 | 0.072 (0.040) | 0.065 (0.062) | 0.133 (0.502) | 0.133 (0.149) | 0.206 (0.251) | 0.197 (0.523) | 1/1 | 43/8 |
| F#bmasj0.01 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.178 (0.152) | 0.207 (0.261) | 0.256 (0.684) | 1/0 | 51/14 |
| F#bmasj0.01&pj0.05 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.178 (0.152) | 0.217 (0.261) | 0.212 (0.650) | 1/0 | 45/12 |
| F#bmasj0.01&pj0.25 | 0.072 (0.040) | 0.065 (0.062) | 0.134 (0.502) | 0.178 (0.164) | 0.217 (0.272) | 0.197 (0.523) | 1/0 | 38/8 |
| bma#bmasj0.05 | 0.066 (0.039) | 0.065 (0.052) | 0.134 (0.509) | 0.127 (0.145) | 0.191 (0.230) | 0.261 (0.759) | 279/173 | 62/20 |
| bma#bmasj0.05&pj0.05 | 0.069 (0.039) | 0.065 (0.052) | 0.134 (0.502) | 0.127 (0.145) | 0.206 (0.235) | 0.212 (0.650) | 277/173 | 54/18 |
| bma#bmasj0.05&pj0.25 | 0.069 (0.039) | 0.065 (0.052) | 0.133 (0.502) | 0.133 (0.149) | 0.206 (0.251) | 0.197 (0.523) | 275/172 | 45/12 |
| bma#bmasj0.01 | 0.069 (0.039) | 0.065 (0.052) | 0.134 (0.502) | 0.178 (0.152) | 0.207 (0.261) | 0.256 (0.684) | 275/171 | 53/18 |
| bma#bmasj0.01&pj0.05 | 0.069 (0.039) | 0.065 (0.052) | 0.134 (0.502) | 0.178 (0.152) | 0.217 (0.261) | 0.212 (0.650) | 275/171 | 47/16 |
| bma#bmasj0.01&pj0.25 | 0.069 (0.039) | 0.065 (0.052) | 0.134 (0.502) | 0.178 (0.164) | 0.217 (0.272) | 0.197 (0.523) | 275/171 | 40/12 |

## 5. Intervals for the spline and for what the procedure reports

Nominal 95% intervals for the elasticities at the median point. Spline: the pairs bootstrap with the tuning held. Procedure: the bootstrap of the formula (Phase 37) where a formula is reported, the spline's interval otherwise.

| | spline, all samples | spline, where no formula | procedure |
|---|---|---|---|
| A, holds | 82% (411/500) | 77% (17/22) | 92% (486/531) |
| B, holds | 80% (419/525) | 81% (142/176) | 84% (440/525) |
| C, holds | 51% (274/540) | 50% (253/502) | 50% (272/540) |
| A, hfs | 73% (70/96) | 73% (62/85) | 74% (71/96) |
| B, hfs | 70% (69/99) | 70% (67/96) | 70% (69/99) |
| C, hfs | 33% (36/108) | 33% (36/108) | 33% (36/108) |
| all groups, holds | 71% (1104/1565) | 59% (412/700) | 75% (1198/1596) |

By cell (all groups, the spline's interval in every sample):

| cell | coverage | median length |
|---|---|---:|
| base500 | 76% (240/315) | 0.457 |
| base1000 | 70% (223/318) | 0.372 |
| base2000 | 62% (191/308) | 0.271 |
| weak | 79% (246/310) | 0.372 |
| skew | 65% (204/314) | 0.339 |
| hfs | 58% (175/303) | 0.434 |

## 6. Relative errors of the elasticities at the median point

|estimate - truth| / |truth| for each regressor at the median point (the vector of the medians of the regressors), over the samples where the point is defined. Procedure: the formula's estimate where it reports one, the spline's otherwise. Median, and in brackets the share within 10%; absolute errors for comparison.

| block | values | procedure, relative | spline, relative | procedure, absolute | spline, absolute |
|---|---:|---|---|---:|---:|
| A, holds | 450 | 0.057 (65%) | 0.158 (36%) | 0.012 | 0.038 |
| B, holds | 540 | 0.108 (49%) | 0.345 (21%) | 0.038 | 0.093 |
| C, holds | 540 | 0.239 (24%) | 0.239 (23%) | 0.246 | 0.246 |
| A, hfs | 89 | 0.328 (20%) | 0.354 (18%) | 0.114 | 0.113 |
| B, hfs | 108 | 0.957 (15%) | 0.957 (13%) | 0.268 | 0.268 |
| C, hfs | 108 | 0.415 (14%) | 0.415 (14%) | 0.351 | 0.351 |

Compute: 12.4 worker-hours, median 38 s per sample.

