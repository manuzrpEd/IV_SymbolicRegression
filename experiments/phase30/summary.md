# Phase 30: S2, V2 and R2 on new samples

Written by `experiments/phase30.py --part analysis`. 792 of the 792 samples of the design have a candidate record.
Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27; spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. True form selected: groups A and B only. The expectations are in expectations.md; the tables below are not expectations.

### Main cells, by group and d

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 72 | 60/72 (83%) | 60/60 (100%) | 67 / 54 | 0.023 | 0.029 | 0.027 | 0.091 | 0.023 | 0.023 | 22 / 1 | 38 / 22 | 50/72 (69%) |
| group A, d = 2 | 72 | 34/72 (47%) | 34/34 (100%) | 28 / 24 | 0.091 | 0.099 | 0.067 | 0.184 | 0.067 | 0.046 | 19 / 3 | 21 / 13 | 59/72 (82%) |
| group A, d = 3 | 72 | 20/72 (28%) | 20/20 (100%) | 44 / 37 | 0.089 | 0.115 | 0.082 | 0.235 | 0.081 | 0.054 | 15 / 1 | 18 / 2 | 70/72 (97%) |
| group B, d = 1 | 72 | 18/72 (25%) | 17/18 (94%) | 11 / 18 | 0.135 | 0.169 | 0.127 | 0.462 | 0.128 | 0.126 | 38 / 5 | 7 / 11 | 61/72 (85%) |
| group B, d = 2 | 72 | 23/72 (32%) | 23/23 (100%) | 3 / 3 | 0.152 | 0.163 | 0.228 | 0.435 | 0.228 | 0.057 | 27 / 12 | 14 / 9 | 63/72 (88%) |
| group B, d = 3 | 72 | 3/72 (4%) | 3/3 (100%) | 25 / 31 | 0.109 | 0.098 | 0.224 | 0.498 | 0.224 | 0.060 | 12 / 12 | 1 / 2 | 70/72 (97%) |
| group C, d = 1 | 72 | 13/72 (18%) | 11/13 (85%) | – | 0.298 | 0.314 | 0.130 | 0.309 | 0.130 | – | 22 / 0 | 2 / 11 | 61/72 (85%) |
| group C, d = 2 | 72 | 0/72 (0%) | – | – | 0.207 | 0.212 | 0.078 | 0.213 | 0.078 | – | 17 / 0 | 0 / 0 | 72/72 (100%) |
| group C, d = 3 | 72 | 0/72 (0%) | – | – | 0.296 | 0.300 | 0.107 | 0.286 | 0.107 | – | 19 / 0 | 0 / 0 | 72/72 (100%) |
| group A, d >= 2 | 144 | 54/144 (38%) | 54/54 (100%) | 72 / 61 | 0.090 | 0.101 | 0.079 | 0.204 | 0.078 | 0.049 | 34 / 4 | 39 / 15 | 129/144 (90%) |
| group B, d >= 2 | 144 | 26/144 (18%) | 26/26 (100%) | 28 / 34 | 0.123 | 0.109 | 0.227 | 0.463 | 0.227 | 0.058 | 39 / 24 | 15 / 11 | 133/144 (92%) |
| group C, d >= 2 | 144 | 0/144 (0%) | – | – | 0.284 | 0.288 | 0.102 | 0.269 | 0.102 | – | 36 / 0 | 0 / 0 | 144/144 (100%) |
| groups A and B | 432 | 158/432 (37%) | 157/158 (99%) | 178 / 167 | 0.100 | 0.104 | 0.091 | 0.236 | 0.099 | 0.051 | 133 / 34 | 99 / 59 | 373/432 (86%) |
| all main cells | 648 | 171/648 (26%) | 168/171 (98%) | 178 / 167 | 0.142 | 0.164 | 0.101 | 0.264 | 0.105 | 0.051 | 191 / 34 | 101 / 70 | 578/648 (89%) |

### Main cells, by group and n

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, n = 500 | 72 | 30/72 (42%) | 30/30 (100%) | 40 / 30 | 0.101 | 0.129 | 0.080 | 0.215 | 0.079 | 0.058 | 20 / 1 | 20 / 10 | 62/72 (86%) |
| group A, n = 1,000 | 72 | 42/72 (58%) | 42/42 (100%) | 47 / 42 | 0.065 | 0.071 | 0.068 | 0.189 | 0.065 | 0.044 | 17 / 3 | 25 / 17 | 55/72 (76%) |
| group A, n = 2,000 | 72 | 42/72 (58%) | 42/42 (100%) | 52 / 43 | 0.031 | 0.045 | 0.061 | 0.169 | 0.043 | 0.025 | 19 / 1 | 32 / 10 | 62/72 (86%) |
| group B, n = 500 | 72 | 12/72 (17%) | 11/12 (92%) | 5 / 8 | 0.170 | 0.203 | 0.212 | 0.586 | 0.212 | 0.110 | 39 / 10 | 5 / 7 | 65/72 (90%) |
| group B, n = 1,000 | 72 | 14/72 (19%) | 14/14 (100%) | 16 / 21 | 0.130 | 0.119 | 0.169 | 0.465 | 0.169 | 0.064 | 21 / 10 | 9 / 5 | 67/72 (93%) |
| group B, n = 2,000 | 72 | 18/72 (25%) | 18/18 (100%) | 18 / 23 | 0.093 | 0.080 | 0.145 | 0.385 | 0.145 | 0.038 | 17 / 9 | 8 / 10 | 62/72 (86%) |
| group C, n = 500 | 72 | 5/72 (7%) | 3/5 (60%) | – | 0.293 | 0.300 | 0.113 | 0.313 | 0.115 | – | 22 / 0 | 0 / 5 | 67/72 (93%) |
| group C, n = 1,000 | 72 | 4/72 (6%) | 4/4 (100%) | – | 0.279 | 0.291 | 0.107 | 0.284 | 0.107 | – | 21 / 0 | 1 / 3 | 69/72 (96%) |
| group C, n = 2,000 | 72 | 4/72 (6%) | 4/4 (100%) | – | 0.282 | 0.289 | 0.100 | 0.263 | 0.105 | – | 15 / 0 | 1 / 3 | 69/72 (96%) |

### Main cells, by d and n (all groups)

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1, n = 500 | 72 | 27/72 (38%) | 24/27 (89%) | 23 / 21 | 0.148 | 0.233 | 0.100 | 0.323 | 0.107 | 0.094 | 34 / 1 | 10 / 17 | 55/72 (76%) |
| d = 1, n = 1,000 | 72 | 31/72 (43%) | 31/31 (100%) | 27 / 26 | 0.121 | 0.164 | 0.077 | 0.249 | 0.093 | 0.061 | 27 / 3 | 16 / 15 | 57/72 (79%) |
| d = 1, n = 2,000 | 72 | 33/72 (46%) | 33/33 (100%) | 28 / 25 | 0.103 | 0.125 | 0.069 | 0.201 | 0.088 | 0.023 | 21 / 2 | 21 / 12 | 60/72 (83%) |
| d = 2, n = 500 | 72 | 16/72 (22%) | 16/16 (100%) | 9 / 7 | 0.189 | 0.202 | 0.106 | 0.232 | 0.110 | 0.070 | 24 / 7 | 11 / 5 | 67/72 (93%) |
| d = 2, n = 1,000 | 72 | 21/72 (29%) | 21/21 (100%) | 9 / 10 | 0.157 | 0.163 | 0.078 | 0.211 | 0.086 | 0.049 | 21 / 5 | 12 / 9 | 63/72 (88%) |
| d = 2, n = 2,000 | 72 | 20/72 (28%) | 20/20 (100%) | 13 / 10 | 0.126 | 0.134 | 0.072 | 0.189 | 0.075 | 0.032 | 18 / 3 | 12 / 8 | 64/72 (89%) |
| d = 3, n = 500 | 72 | 4/72 (6%) | 4/4 (100%) | 13 / 10 | 0.182 | 0.270 | 0.131 | 0.393 | 0.131 | 0.081 | 23 / 3 | 4 / 0 | 72/72 (100%) |
| d = 3, n = 1,000 | 72 | 8/72 (11%) | 8/8 (100%) | 27 / 27 | 0.148 | 0.141 | 0.107 | 0.270 | 0.107 | 0.060 | 11 / 5 | 7 / 1 | 71/72 (99%) |
| d = 3, n = 2,000 | 72 | 11/72 (15%) | 11/11 (100%) | 29 / 31 | 0.112 | 0.099 | 0.102 | 0.262 | 0.102 | 0.032 | 12 / 5 | 8 / 3 | 69/72 (96%) |

### Weak cells (d = 2, n = 1,000), by pi and group

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pi = 0.4, group A | 24 | 6/24 (25%) | 6/6 (100%) | 7 / 1 | 0.141 | 0.195 | 0.120 | 0.358 | 0.118 | 0.109 | 15 / 1 | 6 / 0 | 24/24 (100%) |
| pi = 0.4, group B | 24 | 5/24 (21%) | 5/5 (100%) | 0 / 0 | 0.231 | 0.386 | 0.247 | 0.648 | 0.247 | 0.203 | 21 / 0 | 3 / 2 | 22/24 (92%) |
| pi = 0.4, group C | 24 | 0/24 (0%) | – | – | 0.234 | 0.262 | 0.121 | 0.273 | 0.121 | – | 11 / 0 | 0 / 0 | 24/24 (100%) |
| pi = 0.6, group A | 24 | 7/24 (29%) | 7/7 (100%) | 7 / 4 | 0.130 | 0.150 | 0.096 | 0.318 | 0.103 | 0.088 | 13 / 0 | 5 / 2 | 22/24 (92%) |
| pi = 0.6, group B | 24 | 5/24 (21%) | 5/5 (100%) | 0 / 0 | 0.178 | 0.263 | 0.225 | 0.786 | 0.225 | 0.114 | 18 / 0 | 4 / 1 | 23/24 (96%) |
| pi = 0.6, group C | 24 | 0/24 (0%) | – | – | 0.233 | 0.246 | 0.091 | 0.242 | 0.091 | – | 12 / 1 | 0 / 0 | 24/24 (100%) |
| pi = 0.4, all groups | 72 | 11/72 (15%) | 11/11 (100%) | 7 / 1 | 0.212 | 0.280 | 0.144 | 0.359 | 0.144 | 0.142 | 47 / 1 | 9 / 2 | 70/72 (97%) |
| pi = 0.6, all groups | 72 | 12/72 (17%) | 12/12 (100%) | 7 / 4 | 0.172 | 0.231 | 0.106 | 0.333 | 0.110 | 0.106 | 43 / 1 | 9 / 3 | 69/72 (96%) |
| all weak cells | 144 | 23/144 (16%) | 23/23 (100%) | 14 / 5 | 0.184 | 0.244 | 0.126 | 0.351 | 0.136 | 0.117 | 90 / 2 | 18 / 5 | 139/144 (97%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 60 | 38/60 (63%) | 0.022 | 0.026 | 0.014 | 0.049 | 0.017 | 0.070 |
| group A, d = 2 | 34 | 21/34 (62%) | 0.044 | 0.055 | 0.040 | 0.111 | 0.016 | 0.126 |
| group A, d = 3 | 20 | 18/20 (90%) | 0.027 | 0.073 | 0.027 | 0.158 | 0.007 | 0.157 |
| group B, d = 1 | 18 | 7/18 (39%) | 0.084 | 0.062 | 0.201 | 0.201 | 0.506 | 0.523 |
| group B, d = 2 | 23 | 14/23 (61%) | 0.059 | 0.058 | 0.077 | 0.085 | 0.051 | 0.047 |
| group B, d = 3 | 3 | 1/3 (33%) | 0.081 | 0.074 | 0.071 | 0.112 | 0.076 | 0.033 |
| group C, d = 1 | 13 | 2/13 (15%) | 0.105 | 0.065 | 0.373 | 0.251 | 0.620 | 0.419 |
| group A, d >= 2 | 54 | 39/54 (72%) | 0.037 | 0.064 | 0.036 | 0.135 | 0.013 | 0.138 |
| group B, d >= 2 | 26 | 15/26 (58%) | 0.064 | 0.068 | 0.076 | 0.087 | 0.055 | 0.047 |
| all main cells | 171 | 101/171 (59%) | 0.046 | 0.058 | 0.050 | 0.104 | 0.029 | 0.090 |
| pi = 0.4, group A | 6 | 6/6 (100%) | 0.074 | 0.087 | 0.063 | 0.099 | 0.019 | 0.103 |
| pi = 0.4, group B | 5 | 3/5 (60%) | 0.099 | 0.076 | 0.114 | 0.093 | 0.043 | 0.035 |
| pi = 0.6, group A | 7 | 5/7 (71%) | 0.052 | 0.077 | 0.041 | 0.111 | 0.018 | 0.118 |
| pi = 0.6, group B | 5 | 4/5 (80%) | 0.066 | 0.085 | 0.069 | 0.123 | 0.077 | 0.070 |
| all weak cells | 23 | 18/23 (78%) | 0.064 | 0.080 | 0.062 | 0.111 | 0.025 | 0.084 |

### Records

- run records with an error: 0 of 792; analysis records with an exception: 0 of 792; candidate records with an error: 0 of 792
- samples of the design without a candidate record: 0
- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula and of the first step against the analysis record): 792 of 792
- samples without an S2 selection (no candidate with a finite score and a finite distance): 0
- samples in which S2 and the original rule select the same candidate: 338 of 792

