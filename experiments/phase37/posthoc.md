# Phase 37: post hoc analyses of the records

Written by `experiments/phase37_posthoc.py` on 971 samples, after the results had been read. Nothing here was specified in advance.

## 1. Every part of every expectation, with a 95% interval over laws

2,000 draws of the laws with replacement, the samples of a law together (`phase37.law_interval`). 'Clears': the whole interval is on the required side of the threshold.

| E | part | estimate | 95% interval over laws | threshold | met | clears |
|---|---|---|---|---|---|---|
| E1 | A: share closer than the spline | 0.822 | 0.749 to 0.884 | >= 0.65 | yes | yes |
| E1 | A: ratio of medians to the spline | 0.583 | 0.352 to 0.814 | <= 0.7 | yes | no |
| E2 | B: share closer than the spline | 0.696 | 0.546 to 0.826 | >= 0.5 | yes | yes |
| E2 | B: ratio of medians to the spline | 0.370 | 0.287 to 0.636 | <= 0.8 | yes | yes |
| E3 | C: share with a formula reported | 0.089 | 0.020 to 0.176 | <= 0.15 | yes | no |
| E3 | C: ratio of medians to the spline | 0.998 | 0.986 to 1.024 | <= 1.05 | yes | yes |
| E4 | reported formulas within 0.2 | 0.871 | 0.800 to 0.928 | >= 0.85 | yes | no |
| E5 | A: elasticity, ratio of medians to the spline | 0.457 | 0.272 to 0.687 | <= 0.7 | yes | yes |
| E5 | A: elasticity, ratio of medians to the sieve | 0.223 | 0.127 to 0.365 | <= 0.7 | yes | yes |
| E5 | B: elasticity, ratio of medians to the spline | 0.351 | 0.213 to 0.645 | <= 0.7 | yes | yes |
| E5 | B: elasticity, ratio of medians to the sieve | 0.147 | 0.094 to 0.283 | <= 0.7 | yes | yes |
| E6 | A, d = 1: ratio of medians to the best of eight rivals | 0.608 | 0.460 to 1.000 | < 1 | yes | no |
| E6 | A, d = 2: ratio of medians to the best of eight rivals | 0.557 | 0.173 to 0.925 | < 1 | yes | yes |
| E6 | A, d = 3: ratio of medians to the best of eight rivals | 0.529 | 0.279 to 0.815 | < 1 | yes | yes |
| E6 | B, d = 1: ratio of medians to the best of eight rivals | 0.572 | 0.360 to 0.945 | < 1 | yes | yes |
| E6 | B, d = 2: ratio of medians to the best of eight rivals | 0.264 | 0.188 to 0.379 | < 1 | yes | yes |
| E6 | B, d = 3: ratio of medians to the best of eight rivals | 0.821 | 0.385 to 1.293 | < 1 | yes | no |
| E7 | closer / farther, against the GMM selection | 6.788 | 4.664 to 10.739 | >= 2 | yes | yes |
| E7 | closer / farther, against the distance rule | 5.627 | 3.824 to 9.060 | >= 2 | yes | yes |
| E8 | true form rejected, lack of fit | 0.026 | 0.013 to 0.041 | <= 0.08 | yes | yes |
| E8 | true form rejected, J | 0.031 | 0.019 to 0.045 | <= 0.08 | yes | yes |
| E9 | A: bootstrap coverage | 0.921 | 0.882 to 0.958 | >= 0.9 | yes | no |
| E9 | B: bootstrap coverage | 0.854 | 0.793 to 0.907 | >= 0.8 | yes | no |
| E10 | condition fails: formula beyond 0.2 reported | 0.019 | 0.000 to 0.050 | <= 0.1 | yes | yes |

## 2. Recall: is the true form among the candidates? (cells where the condition holds)

| group | d | samples | true form among the candidates | selected, of those | also reported | selected, all samples |
|---|---|---|---|---|---|---|
| A | 1 | 90 | 90 | 37 | 35 | 37 |
| A | 2 | 90 | 87 | 34 | 33 | 34 |
| A | 3 | 90 | 71 | 15 | 15 | 15 |
| B | 1 | 90 | 31 | 23 | 23 | 23 |
| B | 2 | 90 | 53 | 36 | 36 | 36 |
| B | 3 | 90 | 26 | 24 | 23 | 24 |

## 3. Losses: reported formulas farther from the law than the spline (function error)

| group | formulas reported | farther than the spline | ratio of errors, median | 90th percentile | largest |
|---|---|---|---|---|---|
| A | 257 | 35 | 1.14 | 1.41 | 2.21 |
| B | 201 | 13 | 1.07 | 1.18 | 1.33 |
| C | 24 | 15 | 1.14 | 1.59 | 1.88 |

## 4. The gap with the development samples

Median function error of the procedure (the formula if reported, otherwise the spline) and of the spline, in the same designs: n = 500, 1,000, 2,000 with pi = 1 (development: Phase 26's cell hom, records of experiments/phase36/formula; here: base500, base1000, base2000).

| group | laws | development: laws, samples | procedure | spline | evaluation: laws, samples | procedure | spline |
|---|---|---|---|---|---|---|---|
| A | all | 9, 108 | 0.026 | 0.065 | 18, 162 | 0.060 | 0.118 |
| A | at most 3 constants | 5, 60 | 0.024 | 0.053 | 7, 63 | 0.022 | 0.103 |
| A | more than 3 constants | 4, 48 | 0.029 | 0.084 | 11, 99 | 0.090 | 0.124 |
| B | all | 9, 108 | 0.066 | 0.156 | 18, 162 | 0.053 | 0.164 |

Listed laws in the other two designs where the condition holds: weak, procedure 0.132, spline 0.188; skew, procedure 0.048, spline 0.115.

## 5. The ranges of the regressors by design

Over every regressor of every sample of the design (the samples drawn again; nothing estimated). Ratio: largest to smallest x within a sample.

| design | samples | 0.1% | 1% | median | 99% | 99.9% | largest | ratio, median | ratio, largest |
|---|---|---|---|---|---|---|---|---|---|
| base500 | 162 | 0.0123 | 0.0379 | 0.993 | 26.2 | 79.6 | 356.7 | 8.7e+03 | 7.937e+04 |
| base1000 | 162 | 0.0127 | 0.0375 | 0.999 | 26.9 | 80.1 | 515 | 1.52e+04 | 1.169e+05 |
| base2000 | 162 | 0.0125 | 0.0372 | 0.995 | 26.9 | 78.9 | 748.1 | 2.26e+04 | 1.767e+05 |
| weak | 162 | 0.036 | 0.0817 | 0.999 | 12.2 | 27.9 | 146.9 | 1.51e+03 | 7493 |
| skew | 162 | 0.0112 | 0.0433 | 0.936 | 26.8 | 101 | 5.232e+04 | 3.03e+04 | 2.413e+07 |
| hfs | 162 | 0.0355 | 0.0701 | 0.853 | 59.1 | 536 | 2.038e+06 | 5.4e+04 | 4.358e+07 |

## 6. The design in which the condition fails (hfs): median errors

| estimator | function, A | B | C | elasticity, A | B | C |
|---|---|---|---|---|---|---|
| F | 0.209 | 0.253 | 0.196 | 0.212 | 0.385 | 0.508 |
| sel | 0.096 | 0.110 | 0.261 | 0.128 | 0.183 | 0.759 |
| cf | 0.209 | 0.253 | 0.196 | 0.222 | 0.385 | 0.508 |
| P | 0.152 | 0.100 | 0.291 | 0.098 | 0.102 | 0.991 |
| sieve | 0.205 | 0.341 | 0.277 | 0.196 | 0.527 | 0.940 |
| pen | 0.326 | 0.394 | 0.278 | 0.209 | 0.536 | 0.825 |
| adaptive | 0.248 | 0.310 | 0.302 | 0.179 | 0.452 | 0.856 |
| kiv | 0.453 | 0.558 | 0.262 | 0.278 | 0.462 | 0.802 |
| rkhs | 0.161 | 0.148 | 0.213 | 0.182 | 0.359 | 0.644 |
| loglin | 0.630 | 0.810 | 0.415 | 0.247 | 0.747 | 1.024 |
| translog | 0.433 | 0.582 | 0.338 | 0.194 | 0.639 | 0.980 |
| oracle | 0.067 | 0.020 | -- | 0.069 | 0.021 | -- |

## 7. The strong failure of Section 4 (development samples of the procedure as fixed)

Samples 216 (cells het and het50), formulas reported 0; listed laws 72: median function error of the formula selected under the condition 0.144, of the GMM selection P 0.094.
