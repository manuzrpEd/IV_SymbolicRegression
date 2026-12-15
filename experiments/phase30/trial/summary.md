# Phase 30: S2, V2 and R2 on new samples — TRIAL seeds, not evidence

Written by `experiments/phase30.py --part analysis --trial`. 11 of the 11 samples of the trial have a candidate record.
Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27; spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. True form selected: groups A and B only. The expectations are in expectations.md; the tables below are not expectations.

### Main cells, by group and d

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.035 | 0.035 | 0.027 | 0.046 | 0.035 | 0.035 | 0 / 0 | 0 / 1 | 0/1 (0%) |
| group A, d = 2 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.021 | 0.021 | 0.045 | 0.115 | 0.021 | 0.021 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group A, d = 3 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.030 | 0.030 | 0.064 | 0.197 | 0.030 | 0.029 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group B, d = 1 | 1 | 0/1 (0%) | – | 0 / 0 | 0.264 | 0.264 | 0.182 | 0.832 | 0.182 | 0.820 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group B, d = 2 | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.084 | 0.084 | 0.090 | 0.183 | 0.084 | 0.066 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group B, d = 3 | 1 | 0/1 (0%) | – | 0 / 0 | 0.092 | 0.092 | 0.070 | 0.140 | 0.070 | 0.047 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group C, d = 1 | 1 | 0/1 (0%) | – | – | 0.235 | 0.369 | 0.134 | 0.335 | 0.134 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |
| group C, d = 2 | 1 | 0/1 (0%) | – | – | 0.203 | 0.209 | 0.038 | 0.185 | 0.038 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |
| group C, d = 3 | 1 | 0/1 (0%) | – | – | 0.287 | 0.287 | 0.118 | 0.294 | 0.118 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group A, d >= 2 | 2 | 2/2 (100%) | 2/2 (100%) | 2 / 2 | 0.025 | 0.025 | 0.055 | 0.156 | 0.025 | 0.025 | 0 / 0 | 2 / 0 | 2/2 (100%) |
| group B, d >= 2 | 2 | 1/2 (50%) | 1/1 (100%) | 0 / 0 | 0.088 | 0.088 | 0.080 | 0.161 | 0.077 | 0.057 | 0 / 0 | 1 / 0 | 2/2 (100%) |
| group C, d >= 2 | 2 | 0/2 (0%) | – | – | 0.245 | 0.248 | 0.078 | 0.239 | 0.078 | – | 1 / 0 | 0 / 0 | 2/2 (100%) |
| groups A and B | 6 | 4/6 (67%) | 4/4 (100%) | 3 / 3 | 0.059 | 0.059 | 0.067 | 0.161 | 0.052 | 0.041 | 0 / 0 | 3 / 1 | 5/6 (83%) |
| all main cells | 9 | 4/9 (44%) | 4/4 (100%) | 3 / 3 | 0.092 | 0.092 | 0.070 | 0.185 | 0.070 | 0.041 | 2 / 0 | 3 / 1 | 8/9 (89%) |

### Main cells, by group and n

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, n = 500 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.035 | 0.035 | 0.027 | 0.046 | 0.035 | 0.035 | 0 / 0 | 0 / 1 | 0/1 (0%) |
| group A, n = 1,000 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.030 | 0.030 | 0.064 | 0.197 | 0.030 | 0.029 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group A, n = 2,000 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.021 | 0.021 | 0.045 | 0.115 | 0.021 | 0.021 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group B, n = 500 | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.084 | 0.084 | 0.090 | 0.183 | 0.084 | 0.066 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| group B, n = 1,000 | 1 | 0/1 (0%) | – | 0 / 0 | 0.264 | 0.264 | 0.182 | 0.832 | 0.182 | 0.820 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group B, n = 2,000 | 1 | 0/1 (0%) | – | 0 / 0 | 0.092 | 0.092 | 0.070 | 0.140 | 0.070 | 0.047 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group C, n = 500 | 1 | 0/1 (0%) | – | – | 0.287 | 0.287 | 0.118 | 0.294 | 0.118 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group C, n = 1,000 | 1 | 0/1 (0%) | – | – | 0.203 | 0.209 | 0.038 | 0.185 | 0.038 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |
| group C, n = 2,000 | 1 | 0/1 (0%) | – | – | 0.235 | 0.369 | 0.134 | 0.335 | 0.134 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |

### Main cells, by d and n (all groups)

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1, n = 500 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.035 | 0.035 | 0.027 | 0.046 | 0.035 | 0.035 | 0 / 0 | 0 / 1 | 0/1 (0%) |
| d = 1, n = 1,000 | 1 | 0/1 (0%) | – | 0 / 0 | 0.264 | 0.264 | 0.182 | 0.832 | 0.182 | 0.820 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| d = 1, n = 2,000 | 1 | 0/1 (0%) | – | – | 0.235 | 0.369 | 0.134 | 0.335 | 0.134 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |
| d = 2, n = 500 | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.084 | 0.084 | 0.090 | 0.183 | 0.084 | 0.066 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| d = 2, n = 1,000 | 1 | 0/1 (0%) | – | – | 0.203 | 0.209 | 0.038 | 0.185 | 0.038 | – | 1 / 0 | 0 / 0 | 1/1 (100%) |
| d = 2, n = 2,000 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.021 | 0.021 | 0.045 | 0.115 | 0.021 | 0.021 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| d = 3, n = 500 | 1 | 0/1 (0%) | – | – | 0.287 | 0.287 | 0.118 | 0.294 | 0.118 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| d = 3, n = 1,000 | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.030 | 0.030 | 0.064 | 0.197 | 0.030 | 0.029 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| d = 3, n = 2,000 | 1 | 0/1 (0%) | – | 0 / 0 | 0.092 | 0.092 | 0.070 | 0.140 | 0.070 | 0.047 | 0 / 0 | 0 / 0 | 1/1 (100%) |

### Weak cells (d = 2, n = 1,000), by pi and group

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pi = 0.4, group A | 1 | 0/1 (0%) | – | 1 / 0 | 0.115 | 0.202 | 0.080 | 0.272 | 0.080 | 0.115 | 1 / 0 | 0 / 0 | 1/1 (100%) |
| pi = 0.6, group C | 1 | 0/1 (0%) | – | – | 0.213 | 0.213 | 0.065 | 0.224 | 0.065 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| pi = 0.4, all groups | 1 | 0/1 (0%) | – | 1 / 0 | 0.115 | 0.202 | 0.080 | 0.272 | 0.080 | 0.115 | 1 / 0 | 0 / 0 | 1/1 (100%) |
| pi = 0.6, all groups | 1 | 0/1 (0%) | – | – | 0.213 | 0.213 | 0.065 | 0.224 | 0.065 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| all weak cells | 2 | 0/2 (0%) | – | 1 / 0 | 0.164 | 0.207 | 0.073 | 0.248 | 0.073 | 0.115 | 1 / 0 | 0 / 0 | 2/2 (100%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 1 | 0/1 (0%) | 0.035 | 0.027 | 0.034 | 0.026 | 0.069 | 0.052 |
| group A, d = 2 | 1 | 1/1 (100%) | 0.021 | 0.045 | 0.022 | 0.093 | 0.008 | 0.116 |
| group A, d = 3 | 1 | 1/1 (100%) | 0.030 | 0.064 | 0.032 | 0.127 | 0.009 | 0.120 |
| group B, d = 2 | 1 | 1/1 (100%) | 0.084 | 0.090 | 0.091 | 0.101 | 0.101 | 0.053 |
| group A, d >= 2 | 2 | 2/2 (100%) | 0.025 | 0.055 | 0.027 | 0.110 | 0.008 | 0.118 |
| group B, d >= 2 | 1 | 1/1 (100%) | 0.084 | 0.090 | 0.091 | 0.101 | 0.101 | 0.053 |
| all main cells | 4 | 3/4 (75%) | 0.032 | 0.055 | 0.033 | 0.097 | 0.039 | 0.084 |

### Records

- run records with an error: 0 of 11; analysis records with an exception: 0 of 11; candidate records with an error: 0 of 11
- samples of the trial without a candidate record: 0
- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula and of the first step against the analysis record): 11 of 11
- samples without an S2 selection (no candidate with a finite score and a finite distance): 0
- samples in which S2 and the original rule select the same candidate: 3 of 11

### Seconds per sample in the trial (run + analysis + candidate records, as recorded)

| d | n | pi | law | run | of which searches | analysis | candidates |
|---|---|---|---|---|---|---|---|
| 1 | 2,000 | 1 | wave | 288 | 222 | 3 | 2 |
| 1 | 500 | 1 | log | 342 | 268 | 2 | 1 |
| 1 | 1,000 | 1 | ghump | 421 | 333 | 3 | 2 |
| 2 | 500 | 1 | loglin | 260 | 178 | 4 | 6 |
| 2 | 2,000 | 1 | cobb_douglas | 269 | 149 | 6 | 4 |
| 2 | 1,000 | 1 | wave | 370 | 300 | 5 | 8 |
| 3 | 500 | 1 | wave | 355 | 145 | 6 | 15 |
| 3 | 2,000 | 1 | loglin | 475 | 108 | 13 | 11 |
| 3 | 1,000 | 1 | cobb_douglas | 655 | 433 | 9 | 7 |
| 2 | 1,000 | 0.4 | cobb_douglas | 518 | 411 | 5 | 3 |
| 2 | 1,000 | 0.6 | wave | 359 | 289 | 6 | 7 |

