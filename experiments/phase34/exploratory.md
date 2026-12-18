# Phase 34: the expectation functions on USED samples and on exploratory draws — not evidence

Written by `experiments/phase34.py --part exploratory`. Nothing below tests the rule. The thresholds of the expectations were set with these values in view. The functions and the tables are those of `--part analysis`.

Part N: 810 draws made for this purpose (tag `phase34-exploratory-<form>`, seed indices [0, 1], the five forms, n = 500, 1,000, 2,000, the 27 laws); they are not samples of the design and `--part count` and `--part check` verify that the design shares no seed and no array with them. Part F: 1080 used candidate records at n = 1,000 with the first-stage coefficient 1: the heteroskedastic samples of Phases 26 and 31 as `het50` (540), the homoskedastic samples of Phases 26 and 30 as `hom` (540); LM2, the error of x2 and each candidate's distance from x2 are those of `experiments/phase33/diag.jsonl` and `lm2.jsonl`. There is no used sample with formulas at het = 0.25, so F7 has no value here.

Errors: function error RMS(f_hat - f0)/sd(f0) in the sample. Spline: the control-function spline, P's first step. x2: the extended control function. LM2 rejects: its chi-square p-value is below 0.0001. Gated (Part N): x2 where LM2 rejects, the spline elsewhere. S2, V2, R2: the distance rule of `symiv.selection2` (R2: the S2 formula if V2 is positive, otherwise the spline). R3, the rule under test: the S2 formula if V2 is positive, otherwise x2 if LM2 rejects and the spline if not. Q4 (recorded, not the rule under test): R2 where LM2 does not reject; where it rejects, the distance rule with x2 as the first step. Original selection: the formula P selects. Closer and farther: by more than 1e-9.

## Part N on the exploratory draws

| form | n | d | samples | LM2 rejects | median error: spline | x2 | gated | gated closer / farther than spline | x2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|
| hom | 500 | 1 | 18 | 1/18 (6%) | 0.117 | 0.121 | 0.117 | 0 / 1 | 5 / 13 |
| hom | 500 | 2 | 18 | 0/18 (0%) | 0.121 | 0.142 | 0.121 | 0 / 0 | 1 / 17 |
| hom | 500 | 3 | 18 | 1/18 (6%) | 0.137 | 0.152 | 0.137 | 0 / 1 | 0 / 18 |
| hom | 500 | all | 54 | 2/54 (4%) | 0.122 | 0.139 | 0.122 | 0 / 2 | 6 / 48 |
| hom | 1,000 | 1 | 18 | 0/18 (0%) | 0.088 | 0.085 | 0.088 | 0 / 0 | 4 / 14 |
| hom | 1,000 | 2 | 18 | 3/18 (17%) | 0.071 | 0.083 | 0.071 | 0 / 3 | 1 / 17 |
| hom | 1,000 | 3 | 18 | 1/18 (6%) | 0.099 | 0.119 | 0.099 | 0 / 1 | 1 / 17 |
| hom | 1,000 | all | 54 | 4/54 (7%) | 0.097 | 0.108 | 0.097 | 0 / 4 | 6 / 48 |
| hom | 2,000 | 1 | 18 | 1/18 (6%) | 0.075 | 0.096 | 0.075 | 0 / 1 | 2 / 16 |
| hom | 2,000 | 2 | 18 | 1/18 (6%) | 0.069 | 0.082 | 0.074 | 0 / 1 | 0 / 18 |
| hom | 2,000 | 3 | 18 | 0/18 (0%) | 0.103 | 0.110 | 0.103 | 0 / 0 | 0 / 18 |
| hom | 2,000 | all | 54 | 2/54 (4%) | 0.089 | 0.102 | 0.089 | 0 / 2 | 2 / 52 |
| hom, group A | all | all | 54 | 4/54 (7%) | 0.070 | 0.086 | 0.074 | 0 / 4 | 4 / 50 |
| hom, group B | all | all | 54 | 2/54 (4%) | 0.169 | 0.206 | 0.169 | 0 / 2 | 2 / 52 |
| hom, group C | all | all | 54 | 2/54 (4%) | 0.109 | 0.123 | 0.109 | 0 / 2 | 8 / 46 |
| **hom** | all | all | 162 | 8/162 (5%) | 0.102 | 0.123 | 0.102 | 0 / 8 | 14 / 148 |
| het25 | 500 | 1 | 18 | 14/18 (78%) | 0.202 | 0.129 | 0.129 | 10 / 4 | 14 / 4 |
| het25 | 500 | 2 | 18 | 11/18 (61%) | 0.162 | 0.141 | 0.162 | 7 / 4 | 13 / 5 |
| het25 | 500 | 3 | 18 | 11/18 (61%) | 0.153 | 0.190 | 0.193 | 1 / 10 | 5 / 13 |
| het25 | 500 | all | 54 | 36/54 (67%) | 0.168 | 0.157 | 0.169 | 18 / 18 | 32 / 22 |
| het25 | 1,000 | 1 | 18 | 16/18 (89%) | 0.167 | 0.113 | 0.113 | 16 / 0 | 18 / 0 |
| het25 | 1,000 | 2 | 18 | 16/18 (89%) | 0.131 | 0.099 | 0.099 | 16 / 0 | 18 / 0 |
| het25 | 1,000 | 3 | 18 | 15/18 (83%) | 0.150 | 0.133 | 0.133 | 13 / 2 | 14 / 4 |
| het25 | 1,000 | all | 54 | 47/54 (87%) | 0.138 | 0.113 | 0.113 | 45 / 2 | 50 / 4 |
| het25 | 2,000 | 1 | 18 | 17/18 (94%) | 0.186 | 0.067 | 0.067 | 17 / 0 | 18 / 0 |
| het25 | 2,000 | 2 | 18 | 17/18 (94%) | 0.113 | 0.099 | 0.099 | 16 / 1 | 17 / 1 |
| het25 | 2,000 | 3 | 18 | 18/18 (100%) | 0.138 | 0.118 | 0.118 | 17 / 1 | 17 / 1 |
| het25 | 2,000 | all | 54 | 52/54 (96%) | 0.138 | 0.109 | 0.109 | 50 / 2 | 52 / 2 |
| het25, group A | all | all | 54 | 49/54 (91%) | 0.104 | 0.083 | 0.083 | 44 / 5 | 46 / 8 |
| het25, group B | all | all | 54 | 46/54 (85%) | 0.283 | 0.216 | 0.222 | 35 / 11 | 41 / 13 |
| het25, group C | all | all | 54 | 40/54 (74%) | 0.140 | 0.129 | 0.148 | 34 / 6 | 47 / 7 |
| **het25** | all | all | 162 | 135/162 (83%) | 0.147 | 0.123 | 0.131 | 113 / 22 | 134 / 28 |
| het50 | 500 | 1 | 18 | 16/18 (89%) | 0.186 | 0.121 | 0.121 | 16 / 0 | 18 / 0 |
| het50 | 500 | 2 | 18 | 16/18 (89%) | 0.223 | 0.164 | 0.164 | 15 / 1 | 17 / 1 |
| het50 | 500 | 3 | 18 | 17/18 (94%) | 0.242 | 0.190 | 0.190 | 17 / 0 | 18 / 0 |
| het50 | 500 | all | 54 | 49/54 (91%) | 0.231 | 0.171 | 0.171 | 48 / 1 | 53 / 1 |
| het50 | 1,000 | 1 | 18 | 18/18 (100%) | 0.283 | 0.162 | 0.162 | 18 / 0 | 18 / 0 |
| het50 | 1,000 | 2 | 18 | 18/18 (100%) | 0.188 | 0.128 | 0.128 | 18 / 0 | 18 / 0 |
| het50 | 1,000 | 3 | 18 | 18/18 (100%) | 0.216 | 0.159 | 0.159 | 18 / 0 | 18 / 0 |
| het50 | 1,000 | all | 54 | 54/54 (100%) | 0.216 | 0.152 | 0.152 | 54 / 0 | 54 / 0 |
| het50 | 2,000 | 1 | 18 | 18/18 (100%) | 0.227 | 0.101 | 0.101 | 18 / 0 | 18 / 0 |
| het50 | 2,000 | 2 | 18 | 18/18 (100%) | 0.220 | 0.102 | 0.102 | 18 / 0 | 18 / 0 |
| het50 | 2,000 | 3 | 18 | 18/18 (100%) | 0.214 | 0.122 | 0.122 | 18 / 0 | 18 / 0 |
| het50 | 2,000 | all | 54 | 54/54 (100%) | 0.220 | 0.117 | 0.117 | 54 / 0 | 54 / 0 |
| het50, group A | all | all | 54 | 53/54 (98%) | 0.158 | 0.090 | 0.090 | 53 / 0 | 54 / 0 |
| het50, group B | all | all | 54 | 52/54 (96%) | 0.351 | 0.237 | 0.237 | 51 / 1 | 53 / 1 |
| het50, group C | all | all | 54 | 52/54 (96%) | 0.204 | 0.142 | 0.142 | 52 / 0 | 54 / 0 |
| **het50** | all | all | 162 | 157/162 (97%) | 0.221 | 0.151 | 0.151 | 156 / 1 | 161 / 1 |
| even | 500 | 1 | 18 | 15/18 (83%) | 0.206 | 0.129 | 0.129 | 15 / 0 | 18 / 0 |
| even | 500 | 2 | 18 | 17/18 (94%) | 0.181 | 0.180 | 0.180 | 11 / 6 | 12 / 6 |
| even | 500 | 3 | 18 | 16/18 (89%) | 0.188 | 0.204 | 0.204 | 5 / 11 | 7 / 11 |
| even | 500 | all | 54 | 48/54 (89%) | 0.188 | 0.183 | 0.183 | 31 / 17 | 37 / 17 |
| even | 1,000 | 1 | 18 | 18/18 (100%) | 0.169 | 0.135 | 0.135 | 18 / 0 | 18 / 0 |
| even | 1,000 | 2 | 18 | 18/18 (100%) | 0.156 | 0.138 | 0.138 | 16 / 2 | 16 / 2 |
| even | 1,000 | 3 | 18 | 18/18 (100%) | 0.171 | 0.177 | 0.177 | 9 / 9 | 9 / 9 |
| even | 1,000 | all | 54 | 54/54 (100%) | 0.162 | 0.155 | 0.155 | 43 / 11 | 43 / 11 |
| even | 2,000 | 1 | 18 | 18/18 (100%) | 0.149 | 0.114 | 0.114 | 17 / 1 | 17 / 1 |
| even | 2,000 | 2 | 18 | 18/18 (100%) | 0.149 | 0.114 | 0.114 | 18 / 0 | 18 / 0 |
| even | 2,000 | 3 | 18 | 18/18 (100%) | 0.139 | 0.127 | 0.127 | 16 / 2 | 16 / 2 |
| even | 2,000 | all | 54 | 54/54 (100%) | 0.141 | 0.122 | 0.122 | 51 / 3 | 51 / 3 |
| even, group A | all | all | 54 | 50/54 (93%) | 0.120 | 0.106 | 0.111 | 42 / 8 | 46 / 8 |
| even, group B | all | all | 54 | 54/54 (100%) | 0.304 | 0.255 | 0.255 | 38 / 16 | 38 / 16 |
| even, group C | all | all | 54 | 52/54 (96%) | 0.154 | 0.145 | 0.145 | 45 / 7 | 47 / 7 |
| **even** | all | all | 162 | 156/162 (96%) | 0.162 | 0.156 | 0.156 | 125 / 31 | 131 / 31 |
| sign | 500 | 1 | 18 | 18/18 (100%) | 0.441 | 0.173 | 0.173 | 18 / 0 | 18 / 0 |
| sign | 500 | 2 | 18 | 18/18 (100%) | 0.383 | 0.186 | 0.186 | 18 / 0 | 18 / 0 |
| sign | 500 | 3 | 18 | 18/18 (100%) | 0.362 | 0.216 | 0.216 | 18 / 0 | 18 / 0 |
| sign | 500 | all | 54 | 54/54 (100%) | 0.379 | 0.207 | 0.207 | 54 / 0 | 54 / 0 |
| sign | 1,000 | 1 | 18 | 18/18 (100%) | 0.372 | 0.108 | 0.108 | 18 / 0 | 18 / 0 |
| sign | 1,000 | 2 | 18 | 18/18 (100%) | 0.369 | 0.141 | 0.141 | 18 / 0 | 18 / 0 |
| sign | 1,000 | 3 | 18 | 18/18 (100%) | 0.363 | 0.136 | 0.136 | 18 / 0 | 18 / 0 |
| sign | 1,000 | all | 54 | 54/54 (100%) | 0.367 | 0.130 | 0.130 | 54 / 0 | 54 / 0 |
| sign | 2,000 | 1 | 18 | 18/18 (100%) | 0.380 | 0.155 | 0.155 | 18 / 0 | 18 / 0 |
| sign | 2,000 | 2 | 18 | 18/18 (100%) | 0.399 | 0.099 | 0.099 | 18 / 0 | 18 / 0 |
| sign | 2,000 | 3 | 18 | 18/18 (100%) | 0.365 | 0.145 | 0.145 | 18 / 0 | 18 / 0 |
| sign | 2,000 | all | 54 | 54/54 (100%) | 0.375 | 0.141 | 0.141 | 54 / 0 | 54 / 0 |
| sign, group A | all | all | 54 | 54/54 (100%) | 0.314 | 0.100 | 0.100 | 54 / 0 | 54 / 0 |
| sign, group B | all | all | 54 | 54/54 (100%) | 0.486 | 0.274 | 0.274 | 54 / 0 | 54 / 0 |
| sign, group C | all | all | 54 | 54/54 (100%) | 0.361 | 0.138 | 0.138 | 54 / 0 | 54 / 0 |
| **sign** | all | all | 162 | 162/162 (100%) | 0.375 | 0.151 | 0.151 | 162 / 0 | 162 / 0 |

## Part F on the used samples

| samples of | samples | V2 positive | of which within 0.2 | LM2 rejects | R3: formula / x2 / spline | median error: R3 | R2 | spline | x2 | original selection | S2 | R3 closer / farther than spline | R3 closer / farther than original | R3 a formula beyond 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A, d = 1 | 60 | 21/60 (35%) | 21/21 (100%) | 60/60 (100%) | 21 / 39 / 0 | 0.042 | 0.127 | 0.128 | 0.044 | 0.025 | 0.028 | 60 / 0 | 9 / 36 | 0 |
| het50, group A, d = 2 | 60 | 4/60 (7%) | 4/4 (100%) | 60/60 (100%) | 4 / 56 / 0 | 0.102 | 0.163 | 0.163 | 0.102 | 0.100 | 0.096 | 60 / 0 | 23 / 34 | 0 |
| het50, group A, d = 3 | 60 | 8/60 (13%) | 8/8 (100%) | 60/60 (100%) | 8 / 52 / 0 | 0.122 | 0.196 | 0.196 | 0.122 | 0.109 | 0.109 | 59 / 1 | 27 / 27 | 0 |
| het50, group A | 180 | 33/180 (18%) | 33/33 (100%) | 180/180 (100%) | 33 / 147 / 0 | 0.095 | 0.163 | 0.163 | 0.096 | 0.077 | 0.088 | 179 / 1 | 59 / 97 | 0 |
| het50, group B, d = 1 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.155 | 0.543 | 0.543 | 0.155 | 0.328 | 0.488 | 60 / 0 | 54 / 6 | 0 |
| het50, group B, d = 2 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.250 | 0.315 | 0.315 | 0.250 | 0.190 | 0.209 | 57 / 3 | 26 / 34 | 0 |
| het50, group B, d = 3 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.237 | 0.277 | 0.277 | 0.237 | 0.091 | 0.146 | 59 / 1 | 20 / 40 | 0 |
| het50, group B | 180 | 0/180 (0%) | – | 180/180 (100%) | 0 / 180 / 0 | 0.214 | 0.330 | 0.330 | 0.214 | 0.183 | 0.222 | 176 / 4 | 100 / 80 | 0 |
| het50, group C, d = 1 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.153 | 0.220 | 0.220 | 0.153 | 0.310 | 0.300 | 60 / 0 | 59 / 1 | 0 |
| het50, group C, d = 2 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.110 | 0.185 | 0.185 | 0.110 | 0.224 | 0.225 | 60 / 0 | 60 / 0 | 0 |
| het50, group C, d = 3 | 60 | 0/60 (0%) | – | 60/60 (100%) | 0 / 60 / 0 | 0.147 | 0.202 | 0.202 | 0.147 | 0.306 | 0.301 | 60 / 0 | 60 / 0 | 0 |
| het50, group C | 180 | 0/180 (0%) | – | 180/180 (100%) | 0 / 180 / 0 | 0.142 | 0.204 | 0.204 | 0.142 | 0.299 | 0.295 | 180 / 0 | 179 / 1 | 0 |
| **het50, all groups** | 540 | 33/540 (6%) | 33/33 (100%) | 540/540 (100%) | 33 / 507 / 0 | 0.137 | 0.215 | 0.215 | 0.137 | 0.192 | 0.204 | 535 / 5 | 338 / 178 | 0 |
| hom, group A, d = 1 | 60 | 54/60 (90%) | 54/54 (100%) | 0/60 (0%) | 54 / 0 / 6 | 0.023 | 0.023 | 0.028 | 0.036 | 0.023 | 0.023 | 33 / 21 | 17 / 3 | 0 |
| hom, group A, d = 2 | 60 | 28/60 (47%) | 28/28 (100%) | 2/60 (3%) | 28 / 2 / 30 | 0.066 | 0.066 | 0.065 | 0.075 | 0.097 | 0.095 | 18 / 12 | 21 / 19 | 0 |
| hom, group A, d = 3 | 60 | 16/60 (27%) | 16/16 (100%) | 5/60 (8%) | 16 / 2 / 42 | 0.081 | 0.081 | 0.083 | 0.100 | 0.121 | 0.102 | 16 / 2 | 29 / 19 | 0 |
| hom, group A | 180 | 98/180 (54%) | 98/98 (100%) | 7/180 (4%) | 98 / 4 / 78 | 0.063 | 0.063 | 0.069 | 0.080 | 0.082 | 0.065 | 67 / 35 | 67 / 41 | 0 |
| hom, group B, d = 1 | 60 | 17/60 (28%) | 17/17 (100%) | 1/60 (2%) | 17 / 1 / 42 | 0.128 | 0.128 | 0.130 | 0.142 | 0.171 | 0.134 | 8 / 10 | 44 / 8 | 0 |
| hom, group B, d = 2 | 60 | 18/60 (30%) | 18/18 (100%) | 4/60 (7%) | 18 / 4 / 38 | 0.213 | 0.213 | 0.213 | 0.236 | 0.166 | 0.173 | 12 / 10 | 23 / 20 | 0 |
| hom, group B, d = 3 | 60 | 8/60 (13%) | 8/8 (100%) | 4/60 (7%) | 8 / 3 / 49 | 0.209 | 0.207 | 0.207 | 0.220 | 0.089 | 0.100 | 3 / 8 | 14 / 40 | 0 |
| hom, group B | 180 | 43/180 (24%) | 43/43 (100%) | 9/180 (5%) | 43 / 8 / 129 | 0.163 | 0.159 | 0.157 | 0.195 | 0.119 | 0.128 | 23 / 28 | 81 / 68 | 0 |
| hom, group C, d = 1 | 60 | 12/60 (20%) | 10/12 (83%) | 0/60 (0%) | 12 / 0 / 48 | 0.132 | 0.132 | 0.132 | 0.137 | 0.314 | 0.259 | 3 / 9 | 55 / 0 | 2 |
| hom, group C, d = 2 | 60 | 0/60 (0%) | – | 2/60 (3%) | 0 / 2 / 58 | 0.075 | 0.075 | 0.075 | 0.087 | 0.210 | 0.209 | 0 / 2 | 58 / 2 | 0 |
| hom, group C, d = 3 | 60 | 0/60 (0%) | – | 0/60 (0%) | 0 / 0 / 60 | 0.107 | 0.107 | 0.107 | 0.119 | 0.298 | 0.291 | 0 / 0 | 60 / 0 | 0 |
| hom, group C | 180 | 12/180 (7%) | 10/12 (83%) | 2/180 (1%) | 12 / 2 / 166 | 0.112 | 0.112 | 0.107 | 0.119 | 0.291 | 0.280 | 3 / 11 | 173 / 2 | 2 |
| **hom, all groups** | 540 | 153/540 (28%) | 151/153 (99%) | 18/540 (3%) | 153 / 14 / 373 | 0.102 | 0.102 | 0.094 | 0.112 | 0.156 | 0.141 | 93 / 74 | 321 / 111 | 2 |

### Q4 on the used samples

| samples of | samples | LM2 rejects | Q4: formula / x2 / spline | formulas where LM2 rejects | of which within 0.2 | median error: Q4 | R3 | spline | Q4 closer / farther than spline | Q4 closer / farther than R3 |
|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A | 180 | 180/180 (100%) | 90 / 90 / 0 | 90 | 90/90 (100%) | 0.090 | 0.095 | 0.163 | 179 / 1 | 57 / 15 |
| het50, group B | 180 | 180/180 (100%) | 17 / 163 / 0 | 17 | 17/17 (100%) | 0.214 | 0.214 | 0.330 | 176 / 4 | 8 / 9 |
| het50, group C | 180 | 180/180 (100%) | 5 / 175 / 0 | 5 | 4/5 (80%) | 0.142 | 0.142 | 0.204 | 180 / 0 | 1 / 4 |
| **het50, all groups** | 540 | 540/540 (100%) | 112 / 428 / 0 | 112 | 111/112 (99%) | 0.138 | 0.137 | 0.215 | 535 / 5 | 66 / 28 |
| hom, group A | 180 | 7/180 (4%) | 98 / 4 / 78 | 3 | 3/3 (100%) | 0.064 | 0.063 | 0.069 | 66 / 36 | 0 / 2 |
| hom, group B | 180 | 9/180 (5%) | 43 / 8 / 129 | 1 | 1/1 (100%) | 0.163 | 0.163 | 0.157 | 24 / 27 | 1 / 0 |
| hom, group C | 180 | 2/180 (1%) | 12 / 2 / 166 | 0 | – | 0.112 | 0.112 | 0.107 | 3 / 11 | 0 / 0 |
| **hom, all groups** | 540 | 18/540 (3%) | 153 / 14 / 373 | 4 | 4/4 (100%) | 0.102 | 0.102 | 0.094 | 93 / 74 | 1 / 2 |

## The expectation functions (the values that the thresholds were set against)

## N1: MET
- Part N, hom: LM2 rejects in <= 6%: 8/162 (5%): yes
- n = 500: 2/54 (4%)
- n = 1,000: 4/54 (7%)
- n = 2,000: 2/54 (4%)

## N2: MET
- Part N, het50, n in (1000, 2000): LM2 rejects in >= 95%: 108/108 (100%): yes
- Part N, het50, n in (1000, 2000): gated closer than the spline in >= 90%: 108/108 (100%): yes
- Part N, het50, n = 500: LM2 rejects in >= 75%: 49/54 (91%): yes
- Part N, het50, all n: median gated 0.151 <= 0.8 x median spline 0.221: yes
- n = 500: LM2 rejects in 49/54 (91%); gated closer than the spline in 48/54 (89%); medians 0.171 against 0.231
- n = 1,000: LM2 rejects in 54/54 (100%); gated closer than the spline in 54/54 (100%); medians 0.152 against 0.216
- n = 2,000: LM2 rejects in 54/54 (100%); gated closer than the spline in 54/54 (100%); medians 0.117 against 0.220

## N3: MET
- Part N, het25, n in (1000, 2000): LM2 rejects in >= 75%: 99/108 (92%): yes
- Part N, het25, n in (1000, 2000): gated closer than the spline in >= 70%: 95/108 (88%): yes
- n = 500: LM2 rejects in 36/54 (67%); gated closer than the spline in 18/54 (33%); medians 0.169 against 0.168
- n = 1,000: LM2 rejects in 47/54 (87%); gated closer than the spline in 45/54 (83%); medians 0.113 against 0.138
- n = 2,000: LM2 rejects in 52/54 (96%); gated closer than the spline in 50/54 (93%); medians 0.109 against 0.138

## N4: MET
- Part N, hom: gated no farther than the spline in >= 94%: 154/162 (95%): yes
- medians: gated 0.102, spline 0.102, x2 in every sample 0.123

## N5: MET
- Part N, even: median gated 0.156 <= 1 x median spline 0.162: yes
- LM2 rejects in 156/162 (96%); gated closer than the spline in 125, farther in 31
- a weak expectation: the margin in the exploration was thin

## N6: MET
- Part N, sign: gated closer than the spline in >= 90%: 162/162 (100%): yes
- LM2 rejects in 162/162 (100%); medians: gated 0.151, spline 0.375

## F1: MET
- Part F, het50: R3 closer than the spline in >= 90%: 535/540 (99%): yes
- group A: 179/180 (99%)
- group B: 176/180 (98%)
- group C: 180/180 (100%)
- LM2 rejects in 540/540 (100%)

## F2: MET
- Part F, het50, group A: median R3 0.095 <= 0.75 x median spline 0.163: yes
- Part F, het50, group A: median spline - median R3 >= 0.5 x (median spline - median original selection 0.077): yes

## F3: MET
- Part F, het50, group C: R3 a formula farther than 0.2 in <= 5%: 0/180 (0%): yes
- Part F, het50, group C: median R3 0.142 <= 1 x median spline 0.204: yes

## F4: MET
- Part F, hom: LM2 rejects in <= 8%: 18/540 (3%): yes
- Part F, hom: median R3 0.102 <= median R2 0.102 + 0.005: yes
- Part F, hom: median R3 0.102 <= median spline 0.094 + 0.02: yes
- R3 closer than the spline in 93, farther in 74; R2 (the rule without the gate): median 0.102, closer in 93, farther in 60

## F5: MET
- Part F, het50, LM2 rejects: formulas reported by Q4 within 0.2 in >= 90%: 111/112 (99%): yes
- SECONDARY: about Q4 (the distance rule on x2 where LM2 rejects), which is recorded and is not the rule under test
- group A: 90 of 90 within 0.2
- group B: 17 of 17 within 0.2
- group C: 4 of 5 within 0.2

## F6: MET
- Part F, het50, group A (180 samples): R3 closer than the original selection in 59, farther in 97; farther >= closer: yes
- A STATED SHORTFALL of the rule: MET means that the shortfall occurred (R3 was farther from the law than the formula P selects at least as often as it was closer); NOT MET means that R3 did better than expected
- medians: R3 0.095, original selection 0.077, spline 0.163

## F7: no verdict
- Part F, het25, group A: median R3 – <= 1 x median spline –: not scored
- LM2 rejects in –; R3 closer than the spline in 0, farther in 0; median original selection –
- a weak expectation: no sample with formulas at het = 0.25 had been seen when it was written

