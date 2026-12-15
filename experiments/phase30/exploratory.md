# Phase 30: the exploration the rule comes from — USED samples, not evidence

Written by `experiments/phase30.py --part exploratory` from `phase29/candidates.jsonl`: the 972 samples of the homoskedastic cells of Phase 26 with n = 500, 1,000, 2,000 (12 seed indices) and the 216 samples of Phase 27 at pi = 0.4 and 0.6. S2, V2 and the constants LAMBDA = 50, TAU = 0.1, LEVEL = 0.05 were chosen on these samples, so nothing below tests the rule. The tables and the functions that score the expectations are those of `--part analysis`.

### Main cells, by group and d

| samples of | n | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 108 | 97/108 (90%) | 96/97 (99%) | 99 / 83 | 0.024 | 0.024 | 0.027 | 0.086 | 0.024 | 0.023 | 28 / 0 | 60 / 37 | 71/108 (66%) |
| group A, d = 2 | 108 | 45/108 (42%) | 45/45 (100%) | 44 / 35 | 0.089 | 0.102 | 0.066 | 0.174 | 0.068 | 0.046 | 31 / 1 | 33 / 12 | 96/108 (89%) |
| group A, d = 3 | 108 | 29/108 (27%) | 29/29 (100%) | 62 / 44 | 0.101 | 0.135 | 0.090 | 0.253 | 0.087 | 0.054 | 33 / 0 | 28 / 1 | 107/108 (99%) |
| group B, d = 1 | 108 | 35/108 (32%) | 33/35 (94%) | 19 / 16 | 0.129 | 0.191 | 0.131 | 0.458 | 0.131 | 0.126 | 63 / 3 | 12 / 23 | 85/108 (79%) |
| group B, d = 2 | 108 | 30/108 (28%) | 30/30 (100%) | 3 / 1 | 0.165 | 0.165 | 0.205 | 0.428 | 0.205 | 0.055 | 46 / 11 | 19 / 11 | 97/108 (90%) |
| group B, d = 3 | 108 | 12/108 (11%) | 12/12 (100%) | 48 / 54 | 0.093 | 0.088 | 0.226 | 0.474 | 0.226 | 0.048 | 19 / 17 | 4 / 8 | 100/108 (93%) |
| group C, d = 1 | 108 | 26/108 (24%) | 19/26 (73%) | – | 0.258 | 0.316 | 0.128 | 0.316 | 0.128 | – | 40 / 1 | 4 / 22 | 86/108 (80%) |
| group C, d = 2 | 108 | 0/108 (0%) | – | – | 0.209 | 0.211 | 0.077 | 0.214 | 0.077 | – | 32 / 1 | 0 / 0 | 108/108 (100%) |
| group C, d = 3 | 108 | 0/108 (0%) | – | – | 0.295 | 0.300 | 0.111 | 0.297 | 0.111 | – | 22 / 0 | 0 / 0 | 108/108 (100%) |
| group A, d >= 2 | 216 | 74/216 (34%) | 74/74 (100%) | 106 / 79 | 0.094 | 0.107 | 0.080 | 0.204 | 0.078 | 0.048 | 64 / 1 | 61 / 13 | 203/216 (94%) |
| group B, d >= 2 | 216 | 42/216 (19%) | 42/42 (100%) | 51 / 55 | 0.109 | 0.103 | 0.219 | 0.440 | 0.219 | 0.052 | 65 / 28 | 23 / 19 | 197/216 (91%) |
| group C, d >= 2 | 216 | 0/216 (0%) | – | – | 0.285 | 0.286 | 0.099 | 0.282 | 0.099 | – | 54 / 1 | 0 / 0 | 216/216 (100%) |
| groups A and B | 648 | 248/648 (38%) | 245/248 (99%) | 275 / 233 | 0.093 | 0.105 | 0.094 | 0.249 | 0.102 | 0.051 | 220 / 32 | 156 / 92 | 556/648 (86%) |
| all main cells | 972 | 274/972 (28%) | 264/274 (96%) | 275 / 233 | 0.135 | 0.164 | 0.102 | 0.272 | 0.108 | 0.051 | 314 / 34 | 160 / 114 | 858/972 (88%) |

### Main cells, by group and n

| samples of | n | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, n = 500 | 108 | 51/108 (47%) | 50/51 (98%) | 56 / 36 | 0.092 | 0.139 | 0.078 | 0.228 | 0.077 | 0.060 | 39 / 0 | 28 / 23 | 85/108 (79%) |
| group A, n = 1,000 | 108 | 56/108 (52%) | 56/56 (100%) | 68 / 59 | 0.064 | 0.091 | 0.071 | 0.185 | 0.053 | 0.035 | 22 / 1 | 42 / 14 | 94/108 (87%) |
| group A, n = 2,000 | 108 | 64/108 (59%) | 64/64 (100%) | 81 / 67 | 0.038 | 0.051 | 0.058 | 0.153 | 0.041 | 0.033 | 31 / 0 | 51 / 13 | 95/108 (88%) |
| group B, n = 500 | 108 | 19/108 (18%) | 17/19 (89%) | 22 / 16 | 0.135 | 0.158 | 0.197 | 0.523 | 0.197 | 0.086 | 54 / 9 | 10 / 9 | 99/108 (92%) |
| group B, n = 1,000 | 108 | 29/108 (27%) | 29/29 (100%) | 25 / 27 | 0.127 | 0.117 | 0.156 | 0.456 | 0.156 | 0.072 | 38 / 10 | 14 / 15 | 93/108 (86%) |
| group B, n = 2,000 | 108 | 29/108 (27%) | 29/29 (100%) | 23 / 28 | 0.097 | 0.100 | 0.151 | 0.353 | 0.152 | 0.039 | 36 / 12 | 11 / 18 | 90/108 (83%) |
| group C, n = 500 | 108 | 10/108 (9%) | 6/10 (60%) | – | 0.286 | 0.301 | 0.112 | 0.315 | 0.115 | – | 42 / 0 | 2 / 8 | 100/108 (93%) |
| group C, n = 1,000 | 108 | 8/108 (7%) | 6/8 (75%) | – | 0.282 | 0.291 | 0.107 | 0.290 | 0.113 | – | 27 / 2 | 2 / 6 | 102/108 (94%) |
| group C, n = 2,000 | 108 | 8/108 (7%) | 7/8 (88%) | – | 0.283 | 0.294 | 0.097 | 0.272 | 0.106 | – | 25 / 0 | 0 / 8 | 100/108 (93%) |

### Main cells, by d and n (all groups)

| samples of | n | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1, n = 500 | 108 | 52/108 (48%) | 45/52 (87%) | 38 / 28 | 0.140 | 0.197 | 0.088 | 0.322 | 0.104 | 0.069 | 43 / 2 | 22 / 30 | 78/108 (72%) |
| d = 1, n = 1,000 | 108 | 52/108 (48%) | 50/52 (96%) | 39 / 34 | 0.123 | 0.182 | 0.078 | 0.294 | 0.098 | 0.053 | 43 / 1 | 28 / 24 | 84/108 (78%) |
| d = 1, n = 2,000 | 108 | 54/108 (50%) | 53/54 (98%) | 41 / 37 | 0.110 | 0.156 | 0.067 | 0.214 | 0.089 | 0.039 | 45 / 1 | 26 / 28 | 80/108 (74%) |
| d = 2, n = 500 | 108 | 22/108 (20%) | 22/22 (100%) | 12 / 5 | 0.157 | 0.178 | 0.097 | 0.231 | 0.105 | 0.071 | 50 / 3 | 13 / 9 | 99/108 (92%) |
| d = 2, n = 1,000 | 108 | 25/108 (23%) | 25/25 (100%) | 16 / 15 | 0.149 | 0.160 | 0.077 | 0.214 | 0.086 | 0.051 | 28 / 5 | 18 / 7 | 101/108 (94%) |
| d = 2, n = 2,000 | 108 | 28/108 (26%) | 28/28 (100%) | 19 / 16 | 0.121 | 0.145 | 0.069 | 0.178 | 0.071 | 0.036 | 31 / 5 | 21 / 7 | 101/108 (94%) |
| d = 3, n = 500 | 108 | 6/108 (6%) | 6/6 (100%) | 28 / 19 | 0.185 | 0.246 | 0.136 | 0.379 | 0.136 | 0.071 | 42 / 4 | 5 / 1 | 107/108 (99%) |
| d = 3, n = 1,000 | 108 | 16/108 (15%) | 16/16 (100%) | 38 / 37 | 0.153 | 0.140 | 0.109 | 0.281 | 0.110 | 0.063 | 16 / 7 | 12 / 4 | 104/108 (96%) |
| d = 3, n = 2,000 | 108 | 19/108 (18%) | 19/19 (100%) | 44 / 42 | 0.099 | 0.102 | 0.098 | 0.259 | 0.098 | 0.035 | 16 / 6 | 15 / 4 | 104/108 (96%) |

### Weak cells (d = 2, n = 1,000), by pi and group

| samples of | n | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| pi = 0.4, group A | 36 | 8/36 (22%) | 8/8 (100%) | 7 / 0 | 0.158 | 0.238 | 0.123 | 0.383 | 0.127 | 0.147 | 25 / 1 | 5 / 3 | 33/36 (92%) |
| pi = 0.4, group B | 36 | 8/36 (22%) | 8/8 (100%) | 0 / 0 | 0.204 | 0.354 | 0.214 | 0.663 | 0.214 | 0.148 | 31 / 0 | 3 / 5 | 31/36 (86%) |
| pi = 0.4, group C | 36 | 0/36 (0%) | – | – | 0.249 | 0.265 | 0.121 | 0.277 | 0.121 | – | 14 / 1 | 0 / 0 | 36/36 (100%) |
| pi = 0.6, group A | 36 | 13/36 (36%) | 13/13 (100%) | 12 / 5 | 0.128 | 0.174 | 0.098 | 0.274 | 0.098 | 0.108 | 21 / 0 | 12 / 1 | 35/36 (97%) |
| pi = 0.6, group B | 36 | 10/36 (28%) | 10/10 (100%) | 0 / 0 | 0.166 | 0.284 | 0.239 | 0.509 | 0.239 | 0.105 | 21 / 1 | 4 / 6 | 30/36 (83%) |
| pi = 0.6, group C | 36 | 0/36 (0%) | – | – | 0.234 | 0.245 | 0.104 | 0.259 | 0.104 | – | 15 / 0 | 0 / 0 | 36/36 (100%) |
| pi = 0.4, all groups | 108 | 16/108 (15%) | 16/16 (100%) | 7 / 0 | 0.217 | 0.282 | 0.141 | 0.373 | 0.139 | 0.147 | 70 / 2 | 8 / 8 | 100/108 (93%) |
| pi = 0.6, all groups | 108 | 23/108 (21%) | 23/23 (100%) | 12 / 5 | 0.185 | 0.227 | 0.109 | 0.314 | 0.110 | 0.106 | 57 / 1 | 16 / 7 | 101/108 (94%) |
| all weak cells | 216 | 39/216 (18%) | 39/39 (100%) | 19 / 5 | 0.197 | 0.247 | 0.128 | 0.342 | 0.131 | 0.127 | 127 / 3 | 24 / 15 | 201/216 (93%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 97 | 60/97 (62%) | 0.022 | 0.025 | 0.016 | 0.043 | 0.014 | 0.068 |
| group A, d = 2 | 45 | 33/45 (73%) | 0.028 | 0.057 | 0.027 | 0.116 | 0.009 | 0.112 |
| group A, d = 3 | 29 | 28/29 (97%) | 0.024 | 0.074 | 0.025 | 0.171 | 0.007 | 0.139 |
| group B, d = 1 | 35 | 12/35 (34%) | 0.089 | 0.068 | 0.187 | 0.208 | 0.422 | 0.493 |
| group B, d = 2 | 30 | 19/30 (63%) | 0.057 | 0.059 | 0.078 | 0.088 | 0.043 | 0.041 |
| group B, d = 3 | 12 | 4/12 (33%) | 0.093 | 0.073 | 0.155 | 0.111 | 0.059 | 0.033 |
| group C, d = 1 | 26 | 4/26 (15%) | 0.119 | 0.070 | 0.379 | 0.268 | 0.637 | 0.452 |
| group A, d >= 2 | 74 | 61/74 (82%) | 0.027 | 0.064 | 0.025 | 0.130 | 0.009 | 0.120 |
| group B, d >= 2 | 42 | 23/42 (55%) | 0.068 | 0.061 | 0.090 | 0.092 | 0.049 | 0.036 |
| all main cells | 274 | 160/274 (58%) | 0.047 | 0.059 | 0.048 | 0.111 | 0.031 | 0.104 |
| pi = 0.4, group A | 8 | 5/8 (62%) | 0.101 | 0.084 | 0.091 | 0.102 | 0.037 | 0.087 |
| pi = 0.4, group B | 8 | 3/8 (38%) | 0.105 | 0.099 | 0.129 | 0.107 | 0.071 | 0.053 |
| pi = 0.6, group A | 13 | 12/13 (92%) | 0.063 | 0.070 | 0.063 | 0.105 | 0.021 | 0.077 |
| pi = 0.6, group B | 10 | 4/10 (40%) | 0.084 | 0.075 | 0.091 | 0.087 | 0.043 | 0.061 |
| all weak cells | 39 | 24/39 (62%) | 0.082 | 0.078 | 0.086 | 0.102 | 0.038 | 0.072 |

## The expectation functions on the used samples (the values that the thresholds were set against)

## C1: MET
- main cells: V2 positives within 0.2 in >= 90%: 264/274 (96%): yes
- groups A and B: V2 positives within 0.2 in >= 95%: 245/248 (99%): yes
- group A: 170 of 171 positive samples within 0.2
- group B: 75 of 77 positive samples within 0.2
- group C: 19 of 26 positive samples within 0.2

## C2: MET
- group C, d >= 2: V2 positive in <= 5%: 0/216 (0%): yes

## C3: MET
- group A, d >= 2, V2 positive: formula closer than the spline in >= 70%: 61/74 (82%): yes
- same samples: median error of the formula 0.027 at most 0.6 x that of the spline 0.064 (= 0.038): yes

## C4: MET
- group A, d >= 2: V2 positive in >= 25%: 74/216 (34%): yes
- group A, d = 1: V2 positive in >= 75%: 97/108 (90%): yes

## C5: MET
- main cells (972 samples): S2 closer than the original selection in 314, farther in 34; closer >= 2 x farther: yes
- group A, d >= 2 (216 samples): median error of S2 0.094 lower than that of the original selection 0.107: yes

## C6: MET
- pi = 0.4, group A (36 samples): median error of S2 0.158 lower than that of the original selection 0.238: yes
- pi = 0.4, group B (36 samples): median error of S2 0.204 lower than that of the original selection 0.354: yes
- pi = 0.6, group A (36 samples): median error of S2 0.128 lower than that of the original selection 0.174: yes
- pi = 0.6, group B (36 samples): median error of S2 0.166 lower than that of the original selection 0.284: yes
- weak cells: V2 positives within 0.2 in >= 90%: 39/39 (100%): yes

## C7: MET
- main cells: R2 no farther than the spline in >= 85%: 858/972 (88%): yes

