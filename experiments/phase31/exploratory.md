# Phase 31: the heteroskedastic samples of Phase 26 — USED samples, not evidence

Written by `experiments/phase31.py --part exploratory` from `phase29/candidates.jsonl`: the 324 samples of the heteroskedastic cell of Phase 26 (n = 1,000, 12 seed indices). These samples were read before the expectations of Phase 31 were written, so nothing below tests the rule (LAMBDA = 50, TAU = 0.1, LEVEL = 0.05). The tables and the functions that score the expectations are those of `--part analysis`.

Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27, which P reports; spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. True form selected: groups A and B only.

### By group and d

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 36 | 12/36 (33%) | 12/12 (100%) | 24 / 32 | 0.027 | 0.022 | 0.127 | 0.091 | 0.125 | 0.022 | 1 / 15 | 12 / 0 | 36/36 (100%) |
| group A, d = 2 | 36 | 4/36 (11%) | 4/4 (100%) | 14 / 14 | 0.098 | 0.106 | 0.162 | 0.234 | 0.162 | 0.047 | 9 / 4 | 4 / 0 | 36/36 (100%) |
| group A, d = 3 | 36 | 6/36 (17%) | 6/6 (100%) | 10 / 12 | 0.106 | 0.105 | 0.192 | 0.255 | 0.192 | 0.053 | 1 / 7 | 6 / 0 | 36/36 (100%) |
| group B, d = 1 | 36 | 0/36 (0%) | – | 1 / 1 | 0.520 | 0.312 | 0.524 | 0.450 | 0.524 | 0.080 | 10 / 16 | 0 / 0 | 36/36 (100%) |
| group B, d = 2 | 36 | 0/36 (0%) | – | 0 / 0 | 0.228 | 0.208 | 0.331 | 0.468 | 0.331 | 0.077 | 11 / 12 | 0 / 0 | 36/36 (100%) |
| group B, d = 3 | 36 | 0/36 (0%) | – | 14 / 18 | 0.100 | 0.079 | 0.274 | 0.494 | 0.274 | 0.038 | 2 / 9 | 0 / 0 | 36/36 (100%) |
| group C, d = 1 | 36 | 0/36 (0%) | – | – | 0.310 | 0.315 | 0.233 | 0.315 | 0.233 | – | 10 / 6 | 0 / 0 | 36/36 (100%) |
| group C, d = 2 | 36 | 0/36 (0%) | – | – | 0.226 | 0.226 | 0.183 | 0.222 | 0.183 | – | 9 / 4 | 0 / 0 | 36/36 (100%) |
| group C, d = 3 | 36 | 0/36 (0%) | – | – | 0.300 | 0.306 | 0.202 | 0.306 | 0.202 | – | 5 / 3 | 0 / 0 | 36/36 (100%) |
| group A, all d | 108 | 22/108 (20%) | 22/22 (100%) | 48 / 58 | 0.096 | 0.080 | 0.160 | 0.211 | 0.160 | 0.041 | 11 / 26 | 22 / 0 | 108/108 (100%) |
| group B, all d | 108 | 0/108 (0%) | – | 15 / 19 | 0.214 | 0.165 | 0.335 | 0.465 | 0.335 | 0.055 | 23 / 37 | 0 / 0 | 108/108 (100%) |
| group C, all d | 108 | 0/108 (0%) | – | – | 0.296 | 0.299 | 0.200 | 0.300 | 0.200 | – | 24 / 13 | 0 / 0 | 108/108 (100%) |
| groups A and B | 216 | 22/216 (10%) | 22/22 (100%) | 63 / 77 | 0.121 | 0.109 | 0.234 | 0.271 | 0.234 | 0.050 | 34 / 63 | 22 / 0 | 216/216 (100%) |
| all samples | 324 | 22/324 (7%) | 22/22 (100%) | 63 / 77 | 0.203 | 0.194 | 0.209 | 0.290 | 0.209 | 0.050 | 58 / 76 | 22 / 0 | 324/324 (100%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 12 | 12/12 (100%) | 0.024 | 0.080 | 0.012 | 0.116 | 0.009 | 0.245 |
| group A, d = 2 | 4 | 4/4 (100%) | 0.084 | 0.136 | 0.081 | 0.202 | 0.027 | 0.174 |
| group A, d = 3 | 6 | 6/6 (100%) | 0.047 | 0.107 | 0.035 | 0.197 | 0.010 | 0.169 |
| group A, all d | 22 | 22/22 (100%) | 0.033 | 0.097 | 0.024 | 0.152 | 0.010 | 0.220 |
| groups A and B | 22 | 22/22 (100%) | 0.033 | 0.097 | 0.024 | 0.152 | 0.010 | 0.220 |
| all samples | 22 | 22/22 (100%) | 0.033 | 0.097 | 0.024 | 0.152 | 0.010 | 0.220 |

### The verdict of P on the same samples, and the selections against the spline

Verdict of P: for d = 1 the amended verdict (report identified and check deviation <= 0.10), for d > 1 the report identified; it is a verdict on the original selection.

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 36 | 12/36 (33%) | 12/12 (100%) | 11/36 (31%) | 11/11 (100%) | 10 | 33 | 25 | 24 | 36 / 0 | 33 / 3 |
| group A, d = 2 | 36 | 4/36 (11%) | 4/4 (100%) | 25/36 (69%) | 22/25 (88%) | 4 | 33 | 35 | 24 | 28 / 8 | 35 / 1 |
| group A, d = 3 | 36 | 6/36 (17%) | 6/6 (100%) | 20/36 (56%) | 15/20 (75%) | 6 | 28 | 28 | 21 | 26 / 10 | 27 / 9 |
| group B, d = 1 | 36 | 0/36 (0%) | – | 0/36 (0%) | – | 0 | 12 | 13 | 12 | 29 / 7 | 24 / 12 |
| group B, d = 2 | 36 | 0/36 (0%) | – | 17/36 (47%) | 11/17 (65%) | 0 | 17 | 15 | 6 | 26 / 10 | 32 / 4 |
| group B, d = 3 | 36 | 0/36 (0%) | – | 5/36 (14%) | 3/5 (60%) | 0 | 29 | 24 | 10 | 31 / 5 | 30 / 6 |
| group C, d = 1 | 36 | 0/36 (0%) | – | 3/36 (8%) | 0/3 (0%) | 0 | 8 | 13 | 14 | 11 / 25 | 13 / 23 |
| group C, d = 2 | 36 | 0/36 (0%) | – | 10/36 (28%) | 0/10 (0%) | 0 | 8 | 8 | 23 | 2 / 34 | 2 / 34 |
| group C, d = 3 | 36 | 0/36 (0%) | – | 10/36 (28%) | 0/10 (0%) | 0 | 0 | 0 | 16 | 1 / 35 | 1 / 35 |
| group A, all d | 108 | 22/108 (20%) | 22/22 (100%) | 56/108 (52%) | 48/56 (86%) | 20 | 94 | 88 | 69 | 90 / 18 | 95 / 13 |
| group B, all d | 108 | 0/108 (0%) | – | 22/108 (20%) | 14/22 (64%) | 0 | 58 | 52 | 28 | 86 / 22 | 86 / 22 |
| group C, all d | 108 | 0/108 (0%) | – | 23/108 (21%) | 0/23 (0%) | 0 | 16 | 21 | 53 | 14 / 94 | 16 / 92 |
| groups A and B | 216 | 22/216 (10%) | 22/22 (100%) | 78/216 (36%) | 62/78 (79%) | 20 | 152 | 140 | 97 | 176 / 40 | 181 / 35 |
| all samples | 324 | 22/324 (7%) | 22/22 (100%) | 101/324 (31%) | 62/101 (61%) | 20 | 168 | 161 | 150 | 190 / 134 | 197 / 127 |

## The expectation functions on the used samples (the values that the thresholds were set against)

## H1: MET
- V2 positives within 0.2 in >= 90%: 22/22 (100%): yes
- group A: 22 of 22 positive samples within 0.2
- group B: 0 of 0 positive samples within 0.2
- group C: 0 of 0 positive samples within 0.2

## H2: MET
- group C: V2 positive in <= 5%: 0/108 (0%): yes

## H3: MET
- groups A and B (216 samples): S2 closer than the original selection in 34, farther in 63; farther > closer: yes
- group A: S2 closer in 11, farther in 26 of 108
- group B: S2 closer in 23, farther in 37 of 108
- an expected failure of the rule: MET means that S2 lost against the original selection, as expected

## H4: MET
- group A: V2 positive in >= 10%: 22/108 (20%): yes

## H5: MET
- group A: the original selection closer than the spline in >= 70%: 90/108 (83%): yes
- d = 1: 36/36 (100%)
- d = 2: 28/36 (78%)
- d = 3: 26/36 (72%)

