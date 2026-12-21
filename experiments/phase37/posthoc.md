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
