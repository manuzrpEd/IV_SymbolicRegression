# Phase 31: S2, V2 and R2 on new samples of the heteroskedastic cell — TRIAL seeds, not evidence

Written by `experiments/phase31.py --part analysis --trial`. 6 of the 6 samples of the trial have a candidate record.
Errors: function RMS(f_hat - f0)/sd(f0) in the sample; derivatives in log x, pooled, relative; elasticities RMS over the interior points. S2: the formula of the rule with the distance from the first step; original: the formula of the rule of Phases 26 and 27, which P reports; spline: the control-function spline (P's first step); sieve: the tensor sieve for d >= 2, the additive one for d = 1; R2: the S2 formula if V2 is positive, otherwise the spline; oracle: the true form with estimated constants (groups A and B). Closer and farther: by more than 1e-9. True form selected: groups A and B only. The expectations are in expectations.md; the tables below are not expectations.

### By group and d

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 1 | 0/1 (0%) | – | 1 / 1 | 0.016 | 0.016 | 0.136 | 0.107 | 0.136 | 0.016 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group A, d = 3 | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.112 | 0.112 | 0.112 | 0.153 | 0.112 | 0.055 | 0 / 0 | 0 / 1 | 0/1 (0%) |
| group B, d = 1 | 1 | 0/1 (0%) | – | 0 / 0 | 0.616 | 0.778 | 0.672 | 0.615 | 0.672 | 0.485 | 1 / 0 | 0 / 0 | 1/1 (100%) |
| group B, d = 2 | 1 | 0/1 (0%) | – | 0 / 0 | 0.096 | 0.096 | 0.216 | 0.210 | 0.216 | 0.055 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group C, d = 2 | 1 | 0/1 (0%) | – | – | 0.233 | 0.233 | 0.189 | 0.273 | 0.189 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group C, d = 3 | 1 | 0/1 (0%) | – | – | 0.308 | 0.308 | 0.229 | 0.366 | 0.229 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| group A, all d | 2 | 1/2 (50%) | 1/1 (100%) | 1 / 1 | 0.064 | 0.064 | 0.124 | 0.130 | 0.124 | 0.036 | 0 / 0 | 0 / 1 | 1/2 (50%) |
| group B, all d | 2 | 0/2 (0%) | – | 0 / 0 | 0.356 | 0.437 | 0.444 | 0.413 | 0.444 | 0.270 | 1 / 0 | 0 / 0 | 2/2 (100%) |
| group C, all d | 2 | 0/2 (0%) | – | – | 0.270 | 0.270 | 0.209 | 0.319 | 0.209 | – | 0 / 0 | 0 / 0 | 2/2 (100%) |
| groups A and B | 4 | 1/4 (25%) | 1/1 (100%) | 1 / 1 | 0.104 | 0.104 | 0.176 | 0.182 | 0.176 | 0.055 | 1 / 0 | 0 / 1 | 3/4 (75%) |
| all samples | 6 | 1/6 (17%) | 1/1 (100%) | 1 / 1 | 0.173 | 0.173 | 0.202 | 0.242 | 0.202 | 0.055 | 1 / 0 | 0 / 1 | 5/6 (83%) |

### Where V2 is positive: the formula beside the spline

| samples of | V2 positive | formula closer than spline | median function error: formula | spline | median derivative error: formula | spline | median elasticity error (RMS): formula | spline |
|---|---|---|---|---|---|---|---|---|
| group A, d = 3 | 1 | 0/1 (0%) | 0.112 | 0.112 | 0.216 | 0.200 | 0.091 | 0.163 |
| group A, all d | 1 | 0/1 (0%) | 0.112 | 0.112 | 0.216 | 0.200 | 0.091 | 0.163 |
| groups A and B | 1 | 0/1 (0%) | 0.112 | 0.112 | 0.216 | 0.200 | 0.091 | 0.163 |
| all samples | 1 | 0/1 (0%) | 0.112 | 0.112 | 0.216 | 0.200 | 0.091 | 0.163 |

### The verdict of P on the same samples, and the selections against the spline

Verdict of P: for d = 1 the amended verdict (report identified and check deviation <= 0.10), for d > 1 the report identified; it is a verdict on the original selection.

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| group A, d = 1 | 1 | 0/1 (0%) | – | 0/1 (0%) | – | 0 | 1 | 1 | 1 | 1 / 0 | 1 / 0 |
| group A, d = 3 | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 | 1 | 1 | 1 | 0 / 1 | 0 / 1 |
| group B, d = 1 | 1 | 0/1 (0%) | – | 0/1 (0%) | – | 0 | 0 | 0 | 0 | 0 / 1 | 1 / 0 |
| group B, d = 2 | 1 | 0/1 (0%) | – | 1/1 (100%) | 1/1 (100%) | 0 | 1 | 1 | 0 | 1 / 0 | 1 / 0 |
| group C, d = 2 | 1 | 0/1 (0%) | – | 0/1 (0%) | – | 0 | 0 | 0 | 1 | 0 / 1 | 0 / 1 |
| group C, d = 3 | 1 | 0/1 (0%) | – | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 0 | 0 | 0 / 1 | 0 / 1 |
| group A, all d | 2 | 1/2 (50%) | 1/1 (100%) | 1/2 (50%) | 1/1 (100%) | 1 | 2 | 2 | 2 | 1 / 1 | 1 / 1 |
| group B, all d | 2 | 0/2 (0%) | – | 1/2 (50%) | 1/1 (100%) | 0 | 1 | 1 | 0 | 1 / 1 | 2 / 0 |
| group C, all d | 2 | 0/2 (0%) | – | 1/2 (50%) | 0/1 (0%) | 0 | 0 | 0 | 1 | 0 / 2 | 0 / 2 |
| groups A and B | 4 | 1/4 (25%) | 1/1 (100%) | 2/4 (50%) | 2/2 (100%) | 1 | 3 | 3 | 2 | 2 / 2 | 3 / 1 |
| all samples | 6 | 1/6 (17%) | 1/1 (100%) | 3/6 (50%) | 2/3 (67%) | 1 | 3 | 3 | 3 | 2 / 4 | 3 / 3 |

### Records

- run records with an error: 0 of 6; analysis records with an exception: 0 of 6; candidate records with an error: 0 of 6
- samples of the trial without a candidate record: 0
- candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula and of the first step against the analysis record): 6 of 6
- samples without an S2 selection (no candidate with a finite score and a finite distance): 0
- samples in which S2 and the original rule select the same candidate: 4 of 6

### Seconds per sample in the trial (run + analysis + candidate records, as recorded)

| d | n | law | run | of which searches | analysis | candidates |
|---|---|---|---|---|---|---|
| 1 | 1,000 | ghump | 427 | 314 | 3 | 2 |
| 2 | 1,000 | loglin | 661 | 471 | 6 | 6 |
| 1 | 1,000 | log | 730 | 611 | 2 | 1 |
| 2 | 1,000 | wave | 323 | 226 | 7 | 9 |
| 3 | 1,000 | wave | 451 | 252 | 9 | 17 |
| 3 | 1,000 | cobb_douglas | 658 | 336 | 7 | 5 |

