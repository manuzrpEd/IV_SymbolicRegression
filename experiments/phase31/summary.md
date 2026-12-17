# Phase 31: S2, V2 and R2 on new samples of the heteroskedastic cell

Written by `experiments/phase31.py --part analysis`. 216 of the 216 samples of the design have a candidate record.
Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27, which P reports; spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. True form selected: groups A and B only. The expectations are in expectations.md; the tables below are not expectations.

### By group and d

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 24 | 9/24 (38%) | 9/9 (100%) | 16 / 21 | 0.031 | 0.031 | 0.133 | 0.152 | 0.133 | 0.019 | 3 / 7 | 9 / 0 | 24/24 (100%) |
| group A, d = 2 | 24 | 0/24 (0%) | – | 12 / 11 | 0.075 | 0.088 | 0.169 | 0.188 | 0.169 | 0.035 | 4 / 6 | 0 / 0 | 24/24 (100%) |
| group A, d = 3 | 24 | 2/24 (8%) | 2/2 (100%) | 7 / 7 | 0.124 | 0.124 | 0.209 | 0.258 | 0.209 | 0.057 | 4 / 1 | 2 / 0 | 24/24 (100%) |
| group B, d = 1 | 24 | 0/24 (0%) | – | 1 / 0 | 0.481 | 0.349 | 0.573 | 0.474 | 0.573 | 0.097 | 9 / 7 | 0 / 0 | 24/24 (100%) |
| group B, d = 2 | 24 | 0/24 (0%) | – | 0 / 0 | 0.181 | 0.182 | 0.298 | 0.443 | 0.298 | 0.054 | 9 / 4 | 0 / 0 | 24/24 (100%) |
| group B, d = 3 | 24 | 0/24 (0%) | – | 9 / 9 | 0.214 | 0.124 | 0.298 | 0.464 | 0.298 | 0.040 | 4 / 7 | 0 / 0 | 24/24 (100%) |
| group C, d = 1 | 24 | 0/24 (0%) | – | – | 0.298 | 0.304 | 0.216 | 0.303 | 0.216 | – | 6 / 4 | 0 / 0 | 24/24 (100%) |
| group C, d = 2 | 24 | 0/24 (0%) | – | – | 0.224 | 0.223 | 0.207 | 0.261 | 0.207 | – | 7 / 5 | 0 / 0 | 24/24 (100%) |
| group C, d = 3 | 24 | 0/24 (0%) | – | – | 0.304 | 0.312 | 0.208 | 0.300 | 0.208 | – | 1 / 2 | 0 / 0 | 24/24 (100%) |
| group A, all d | 72 | 11/72 (15%) | 11/11 (100%) | 35 / 39 | 0.078 | 0.067 | 0.177 | 0.192 | 0.177 | 0.043 | 11 / 14 | 11 / 0 | 72/72 (100%) |
| group B, all d | 72 | 0/72 (0%) | – | 10 / 9 | 0.241 | 0.189 | 0.326 | 0.457 | 0.326 | 0.058 | 22 / 18 | 0 / 0 | 72/72 (100%) |
| group C, all d | 72 | 0/72 (0%) | – | – | 0.294 | 0.298 | 0.214 | 0.299 | 0.214 | – | 14 / 11 | 0 / 0 | 72/72 (100%) |
| groups A and B | 144 | 11/144 (8%) | 11/11 (100%) | 45 / 48 | 0.138 | 0.115 | 0.236 | 0.278 | 0.236 | 0.051 | 33 / 32 | 11 / 0 | 144/144 (100%) |
| all samples | 216 | 11/216 (5%) | 11/11 (100%) | 45 / 48 | 0.205 | 0.190 | 0.217 | 0.286 | 0.217 | 0.051 | 47 / 43 | 11 / 0 | 216/216 (100%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 9 | 9/9 (100%) | 0.028 | 0.082 | 0.020 | 0.102 | 0.005 | 0.245 |
| group A, d = 3 | 2 | 2/2 (100%) | 0.054 | 0.106 | 0.045 | 0.211 | 0.011 | 0.185 |
| group A, all d | 11 | 11/11 (100%) | 0.034 | 0.088 | 0.021 | 0.115 | 0.006 | 0.237 |
| groups A and B | 11 | 11/11 (100%) | 0.034 | 0.088 | 0.021 | 0.115 | 0.006 | 0.237 |
| all samples | 11 | 11/11 (100%) | 0.034 | 0.088 | 0.021 | 0.115 | 0.006 | 0.237 |

### The verdict of P on the same samples, and the selections against the spline

Verdict of P: for d = 1 the amended verdict (report identified and check deviation <= 0.10), for d > 1 the report identified; it is a verdict on the original selection.

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 24 | 9/24 (38%) | 9/9 (100%) | 8/24 (33%) | 8/8 (100%) | 8 | 22 | 17 | 16 | 23 / 1 | 22 / 2 |
| group A, d = 2 | 24 | 0/24 (0%) | – | 14/24 (58%) | 11/14 (79%) | 0 | 21 | 22 | 15 | 18 / 6 | 21 / 3 |
| group A, d = 3 | 24 | 2/24 (8%) | 2/2 (100%) | 16/24 (67%) | 15/16 (94%) | 2 | 21 | 22 | 11 | 21 / 3 | 22 / 2 |
| group B, d = 1 | 24 | 0/24 (0%) | – | 0/24 (0%) | – | 0 | 7 | 7 | 8 | 20 / 4 | 17 / 7 |
| group B, d = 2 | 24 | 0/24 (0%) | – | 8/24 (33%) | 7/8 (88%) | 0 | 14 | 14 | 4 | 19 / 5 | 23 / 1 |
| group B, d = 3 | 24 | 0/24 (0%) | – | 6/24 (25%) | 2/6 (33%) | 0 | 16 | 11 | 3 | 18 / 6 | 19 / 5 |
| group C, d = 1 | 24 | 0/24 (0%) | – | 0/24 (0%) | – | 0 | 6 | 8 | 8 | 9 / 15 | 12 / 12 |
| group C, d = 2 | 24 | 0/24 (0%) | – | 5/24 (21%) | 2/5 (40%) | 0 | 4 | 5 | 12 | 5 / 19 | 6 / 18 |
| group C, d = 3 | 24 | 0/24 (0%) | – | 7/24 (29%) | 0/7 (0%) | 0 | 0 | 0 | 11 | 0 / 24 | 0 / 24 |
| group A, all d | 72 | 11/72 (15%) | 11/11 (100%) | 38/72 (53%) | 34/38 (89%) | 10 | 64 | 61 | 42 | 62 / 10 | 65 / 7 |
| group B, all d | 72 | 0/72 (0%) | – | 14/72 (19%) | 9/14 (64%) | 0 | 37 | 32 | 15 | 57 / 15 | 59 / 13 |
| group C, all d | 72 | 0/72 (0%) | – | 12/72 (17%) | 2/12 (17%) | 0 | 10 | 13 | 31 | 14 / 58 | 18 / 54 |
| groups A and B | 144 | 11/144 (8%) | 11/11 (100%) | 52/144 (36%) | 43/52 (83%) | 10 | 101 | 93 | 57 | 119 / 25 | 124 / 20 |
| all samples | 216 | 11/216 (5%) | 11/11 (100%) | 64/216 (30%) | 45/64 (70%) | 10 | 111 | 106 | 88 | 133 / 83 | 142 / 74 |

### Records

- run records with an error: 0 of 216; analysis records with an exception: 0 of 216; candidate records with an error: 0 of 216
- samples of the design without a candidate record: 0
- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula and of the first step against the analysis record): 216 of 216
- samples without an S2 selection (no candidate with a finite score and a finite distance): 0
- samples in which S2 and the original rule select the same candidate: 93 of 216

