# Phase 34: the extended control function behind a test of the control-function condition, on new samples — TRIAL seeds, not evidence

Written by `experiments/phase34.py --part analysis --trial`. Part N: 15 of the 15 samples of the trial have a record. Part F: 6 of the 6 samples of the trial have a candidate record.
Errors: function error RMS(f_hat - f0)/sd(f0) in the sample. Spline: the control-function spline, P's first step. x2: the extended control function. LM2 rejects: its chi-square p-value is below 0.0001. Gated (Part N): x2 where LM2 rejects, the spline elsewhere. S2, V2, R2: the distance rule of `symiv.selection2` (R2: the S2 formula if V2 is positive, otherwise the spline). R3, the rule under test: the S2 formula if V2 is positive, otherwise x2 if LM2 rejects and the spline if not. Q4 (recorded, not the rule under test): R2 where LM2 does not reject; where it rejects, the distance rule with x2 as the first step. Original selection: the formula P selects. Closer and farther: by more than 1e-9. The expectations are in expectations.md; the tables below are not expectations.

## Part N: the first step alone (no formula, no search)

| form | n | d | samples | LM2 rejects | median error: spline | x2 | gated | gated closer / farther than spline | x2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|
| hom | 500 | 1 | 1 | 0/1 (0%) | 0.025 | 0.033 | 0.025 | 0 / 0 | 0 / 1 |
| hom | 500 | all | 1 | 0/1 (0%) | 0.025 | 0.033 | 0.025 | 0 / 0 | 0 / 1 |
| hom | 1,000 | 3 | 1 | 0/1 (0%) | 0.105 | 0.116 | 0.105 | 0 / 0 | 0 / 1 |
| hom | 1,000 | all | 1 | 0/1 (0%) | 0.105 | 0.116 | 0.105 | 0 / 0 | 0 / 1 |
| hom | 2,000 | 2 | 1 | 0/1 (0%) | 0.045 | 0.056 | 0.045 | 0 / 0 | 0 / 1 |
| hom | 2,000 | all | 1 | 0/1 (0%) | 0.045 | 0.056 | 0.045 | 0 / 0 | 0 / 1 |
| hom, group A | all | all | 1 | 0/1 (0%) | 0.025 | 0.033 | 0.025 | 0 / 0 | 0 / 1 |
| hom, group B | all | all | 1 | 0/1 (0%) | 0.045 | 0.056 | 0.045 | 0 / 0 | 0 / 1 |
| hom, group C | all | all | 1 | 0/1 (0%) | 0.105 | 0.116 | 0.105 | 0 / 0 | 0 / 1 |
| **hom** | all | all | 3 | 0/3 (0%) | 0.045 | 0.056 | 0.045 | 0 / 0 | 0 / 3 |
| het25 | 500 | 2 | 1 | 1/1 (100%) | 0.133 | 0.094 | 0.094 | 1 / 0 | 1 / 0 |
| het25 | 500 | all | 1 | 1/1 (100%) | 0.133 | 0.094 | 0.094 | 1 / 0 | 1 / 0 |
| het25 | 1,000 | 1 | 1 | 1/1 (100%) | 0.382 | 0.151 | 0.151 | 1 / 0 | 1 / 0 |
| het25 | 1,000 | all | 1 | 1/1 (100%) | 0.382 | 0.151 | 0.151 | 1 / 0 | 1 / 0 |
| het25 | 2,000 | 3 | 1 | 1/1 (100%) | 0.077 | 0.070 | 0.070 | 1 / 0 | 1 / 0 |
| het25 | 2,000 | all | 1 | 1/1 (100%) | 0.077 | 0.070 | 0.070 | 1 / 0 | 1 / 0 |
| het25, group A | all | all | 1 | 1/1 (100%) | 0.077 | 0.070 | 0.070 | 1 / 0 | 1 / 0 |
| het25, group B | all | all | 1 | 1/1 (100%) | 0.382 | 0.151 | 0.151 | 1 / 0 | 1 / 0 |
| het25, group C | all | all | 1 | 1/1 (100%) | 0.133 | 0.094 | 0.094 | 1 / 0 | 1 / 0 |
| **het25** | all | all | 3 | 3/3 (100%) | 0.133 | 0.094 | 0.094 | 3 / 0 | 3 / 0 |
| het50 | 500 | 3 | 1 | 1/1 (100%) | 0.180 | 0.126 | 0.126 | 1 / 0 | 1 / 0 |
| het50 | 500 | all | 1 | 1/1 (100%) | 0.180 | 0.126 | 0.126 | 1 / 0 | 1 / 0 |
| het50 | 1,000 | 2 | 1 | 1/1 (100%) | 0.142 | 0.058 | 0.058 | 1 / 0 | 1 / 0 |
| het50 | 1,000 | all | 1 | 1/1 (100%) | 0.142 | 0.058 | 0.058 | 1 / 0 | 1 / 0 |
| het50 | 2,000 | 1 | 1 | 1/1 (100%) | 0.210 | 0.123 | 0.123 | 1 / 0 | 1 / 0 |
| het50 | 2,000 | all | 1 | 1/1 (100%) | 0.210 | 0.123 | 0.123 | 1 / 0 | 1 / 0 |
| het50, group A | all | all | 1 | 1/1 (100%) | 0.142 | 0.058 | 0.058 | 1 / 0 | 1 / 0 |
| het50, group B | all | all | 1 | 1/1 (100%) | 0.180 | 0.126 | 0.126 | 1 / 0 | 1 / 0 |
| het50, group C | all | all | 1 | 1/1 (100%) | 0.210 | 0.123 | 0.123 | 1 / 0 | 1 / 0 |
| **het50** | all | all | 3 | 3/3 (100%) | 0.180 | 0.123 | 0.123 | 3 / 0 | 3 / 0 |
| even | 500 | 1 | 1 | 1/1 (100%) | 0.099 | 0.055 | 0.055 | 1 / 0 | 1 / 0 |
| even | 500 | all | 1 | 1/1 (100%) | 0.099 | 0.055 | 0.055 | 1 / 0 | 1 / 0 |
| even | 1,000 | 3 | 1 | 1/1 (100%) | 0.151 | 0.142 | 0.142 | 1 / 0 | 1 / 0 |
| even | 1,000 | all | 1 | 1/1 (100%) | 0.151 | 0.142 | 0.142 | 1 / 0 | 1 / 0 |
| even | 2,000 | 2 | 1 | 1/1 (100%) | 0.133 | 0.101 | 0.101 | 1 / 0 | 1 / 0 |
| even | 2,000 | all | 1 | 1/1 (100%) | 0.133 | 0.101 | 0.101 | 1 / 0 | 1 / 0 |
| even, group A | all | all | 1 | 1/1 (100%) | 0.099 | 0.055 | 0.055 | 1 / 0 | 1 / 0 |
| even, group B | all | all | 1 | 1/1 (100%) | 0.133 | 0.101 | 0.101 | 1 / 0 | 1 / 0 |
| even, group C | all | all | 1 | 1/1 (100%) | 0.151 | 0.142 | 0.142 | 1 / 0 | 1 / 0 |
| **even** | all | all | 3 | 3/3 (100%) | 0.133 | 0.101 | 0.101 | 3 / 0 | 3 / 0 |
| sign | 500 | 2 | 1 | 1/1 (100%) | 0.375 | 0.152 | 0.152 | 1 / 0 | 1 / 0 |
| sign | 500 | all | 1 | 1/1 (100%) | 0.375 | 0.152 | 0.152 | 1 / 0 | 1 / 0 |
| sign | 1,000 | 1 | 1 | 1/1 (100%) | 1.444 | 0.371 | 0.371 | 1 / 0 | 1 / 0 |
| sign | 1,000 | all | 1 | 1/1 (100%) | 1.444 | 0.371 | 0.371 | 1 / 0 | 1 / 0 |
| sign | 2,000 | 3 | 1 | 1/1 (100%) | 0.179 | 0.095 | 0.095 | 1 / 0 | 1 / 0 |
| sign | 2,000 | all | 1 | 1/1 (100%) | 0.179 | 0.095 | 0.095 | 1 / 0 | 1 / 0 |
| sign, group A | all | all | 1 | 1/1 (100%) | 0.179 | 0.095 | 0.095 | 1 / 0 | 1 / 0 |
| sign, group B | all | all | 1 | 1/1 (100%) | 1.444 | 0.371 | 0.371 | 1 / 0 | 1 / 0 |
| sign, group C | all | all | 1 | 1/1 (100%) | 0.375 | 0.152 | 0.152 | 1 / 0 | 1 / 0 |
| **sign** | all | all | 3 | 3/3 (100%) | 0.375 | 0.152 | 0.152 | 3 / 0 | 3 / 0 |

## Part F: the procedure P with its searches, the distance rule and R3

| samples of | samples | V2 positive | of which within 0.2 | LM2 rejects | R3: formula / x2 / spline | median error: R3 | R2 | spline | x2 | original selection | S2 | R3 closer / farther than spline | R3 closer / farther than original | R3 a formula beyond 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A, d = 1 | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 / 0 / 0 | 0.086 | 0.086 | 0.129 | 0.077 | 0.086 | 0.086 | 1 / 0 | 0 / 0 | 0 |
| het50, group A | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 / 0 / 0 | 0.086 | 0.086 | 0.129 | 0.077 | 0.086 | 0.086 | 1 / 0 | 0 / 0 | 0 |
| het50, group C, d = 2 | 1 | 0/1 (0%) | – | 1/1 (100%) | 0 / 1 / 0 | 0.098 | 0.164 | 0.164 | 0.098 | 0.213 | 0.216 | 1 / 0 | 1 / 0 | 0 |
| het50, group C | 1 | 0/1 (0%) | – | 1/1 (100%) | 0 / 1 / 0 | 0.098 | 0.164 | 0.164 | 0.098 | 0.213 | 0.216 | 1 / 0 | 1 / 0 | 0 |
| **het50, all groups** | 2 | 1/2 (50%) | 1/1 (100%) | 2/2 (100%) | 1 / 1 / 0 | 0.092 | 0.125 | 0.147 | 0.088 | 0.149 | 0.151 | 2 / 0 | 1 / 0 | 0 |
| het25, group A, d = 3 | 1 | 0/1 (0%) | – | 1/1 (100%) | 0 / 1 / 0 | 0.119 | 0.118 | 0.118 | 0.119 | 0.076 | 0.076 | 0 / 1 | 0 / 1 | 0 |
| het25, group A | 1 | 0/1 (0%) | – | 1/1 (100%) | 0 / 1 / 0 | 0.119 | 0.118 | 0.118 | 0.119 | 0.076 | 0.076 | 0 / 1 | 0 / 1 | 0 |
| het25, group B, d = 2 | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 / 0 / 0 | 0.080 | 0.080 | 0.110 | 0.078 | 0.078 | 0.080 | 1 / 0 | 0 / 1 | 0 |
| het25, group B | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 / 0 / 0 | 0.080 | 0.080 | 0.110 | 0.078 | 0.078 | 0.080 | 1 / 0 | 0 / 1 | 0 |
| **het25, all groups** | 2 | 1/2 (50%) | 1/1 (100%) | 2/2 (100%) | 1 / 1 / 0 | 0.099 | 0.099 | 0.114 | 0.099 | 0.077 | 0.078 | 1 / 1 | 0 / 2 | 0 |
| hom, group B, d = 1 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1 / 0 / 0 | 0.130 | 0.130 | 0.123 | 0.140 | 0.308 | 0.130 | 0 / 1 | 1 / 0 | 0 |
| hom, group B | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1 / 0 / 0 | 0.130 | 0.130 | 0.123 | 0.140 | 0.308 | 0.130 | 0 / 1 | 1 / 0 | 0 |
| hom, group C, d = 3 | 1 | 0/1 (0%) | – | 0/1 (0%) | 0 / 0 / 1 | 0.088 | 0.088 | 0.088 | 0.093 | 0.302 | 0.302 | 0 / 0 | 1 / 0 | 0 |
| hom, group C | 1 | 0/1 (0%) | – | 0/1 (0%) | 0 / 0 / 1 | 0.088 | 0.088 | 0.088 | 0.093 | 0.302 | 0.302 | 0 / 0 | 1 / 0 | 0 |
| **hom, all groups** | 2 | 1/2 (50%) | 1/1 (100%) | 0/2 (0%) | 1 / 0 / 1 | 0.109 | 0.109 | 0.105 | 0.116 | 0.305 | 0.216 | 0 / 1 | 2 / 0 | 0 |

## Part F: Q4, recorded and not the rule under test (F5, secondary, is about its formulas where LM2 rejects in het50)

| samples of | samples | LM2 rejects | Q4: formula / x2 / spline | formulas where LM2 rejects | of which within 0.2 | median error: Q4 | R3 | spline | Q4 closer / farther than spline | Q4 closer / farther than R3 |
|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A | 1 | 1/1 (100%) | 1 / 0 / 0 | 1 | 1/1 (100%) | 0.086 | 0.086 | 0.129 | 1 / 0 | 0 / 0 |
| het50, group C | 1 | 1/1 (100%) | 0 / 1 / 0 | 0 | – | 0.098 | 0.098 | 0.164 | 1 / 0 | 0 / 0 |
| **het50, all groups** | 2 | 2/2 (100%) | 1 / 1 / 0 | 1 | 1/1 (100%) | 0.092 | 0.092 | 0.147 | 2 / 0 | 0 / 0 |
| het25, group A | 1 | 1/1 (100%) | 0 / 1 / 0 | 0 | – | 0.119 | 0.119 | 0.118 | 0 / 1 | 0 / 0 |
| het25, group B | 1 | 1/1 (100%) | 1 / 0 / 0 | 1 | 1/1 (100%) | 0.080 | 0.080 | 0.110 | 1 / 0 | 0 / 0 |
| **het25, all groups** | 2 | 2/2 (100%) | 1 / 1 / 0 | 1 | 1/1 (100%) | 0.099 | 0.099 | 0.114 | 1 / 1 | 0 / 0 |
| hom, group B | 1 | 0/1 (0%) | 1 / 0 / 0 | 0 | – | 0.130 | 0.130 | 0.123 | 0 / 1 | 0 / 0 |
| hom, group C | 1 | 0/1 (0%) | 0 / 0 / 1 | 0 | – | 0.088 | 0.088 | 0.088 | 0 / 0 | 0 / 0 |
| **hom, all groups** | 2 | 0/2 (0%) | 1 / 0 / 1 | 0 | – | 0.109 | 0.109 | 0.105 | 0 / 1 | 0 / 0 |

## Part F: the distance rule and the verdict of P on the same samples (the tables of Phase 31, by cell)

### het50

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A | 1 | 1/1 (100%) | 1/1 (100%) | 1 / 1 | 0.086 | 0.086 | 0.129 | 0.112 | 0.086 | 0.019 | 0 / 0 | 1 / 0 | 1/1 (100%) |
| het50, group C | 1 | 0/1 (0%) | – | – | 0.216 | 0.213 | 0.164 | 0.207 | 0.164 | – | 0 / 1 | 0 / 0 | 1/1 (100%) |
| het50, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 1 / 1 | 0.151 | 0.149 | 0.147 | 0.160 | 0.125 | 0.019 | 0 / 1 | 1 / 0 | 2/2 (100%) |

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| het50, group A | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | – | 0 | 1 | 1 | 1 | 1 / 0 | 1 / 0 |
| het50, group C | 1 | 0/1 (0%) | – | 0/1 (0%) | – | 0 | 0 | 0 | 1 | 0 / 1 | 0 / 1 |
| het50, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 0/2 (0%) | – | 0 | 1 | 1 | 2 | 1 / 1 | 1 / 1 |

### het25

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| het25, group A | 1 | 0/1 (0%) | – | 0 / 0 | 0.076 | 0.076 | 0.118 | 0.200 | 0.118 | 0.074 | 0 / 0 | 0 / 0 | 1/1 (100%) |
| het25, group B | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.080 | 0.078 | 0.110 | 0.135 | 0.080 | 0.048 | 0 / 1 | 1 / 0 | 1/1 (100%) |
| het25, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 0 / 0 | 0.078 | 0.077 | 0.114 | 0.167 | 0.099 | 0.061 | 0 / 1 | 1 / 0 | 2/2 (100%) |

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| het25, group A | 1 | 0/1 (0%) | – | 1/1 (100%) | 1/1 (100%) | 0 | 1 | 1 | 1 | 1 / 0 | 1 / 0 |
| het25, group B | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 | 1 | 1 | 1 | 1 / 0 | 1 / 0 |
| het25, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 2/2 (100%) | 2/2 (100%) | 1 | 2 | 2 | 2 | 2 / 0 | 2 / 0 |

### hom

| samples of | samples | V2 positive | of which within 0.2 | true form selected: S2 / original | median error: S2 | original | spline | sieve | R2 | oracle | S2 closer / farther than original | R2 closer / farther than spline | R2 no farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hom, group B | 1 | 1/1 (100%) | 1/1 (100%) | 0 / 0 | 0.130 | 0.308 | 0.123 | 0.353 | 0.130 | 0.197 | 1 / 0 | 0 / 1 | 0/1 (0%) |
| hom, group C | 1 | 0/1 (0%) | – | – | 0.302 | 0.302 | 0.088 | 0.313 | 0.088 | – | 0 / 0 | 0 / 0 | 1/1 (100%) |
| hom, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 0 / 0 | 0.216 | 0.305 | 0.105 | 0.333 | 0.109 | 0.197 | 1 / 0 | 0 / 1 | 1/2 (50%) |

| samples of | samples | V2 positive | of which within 0.2 | verdict of P positive | of which original selection within 0.2 | both positive | original selection within 0.2 | S2 within 0.2 | spline within 0.2 | original closer / farther than spline | S2 closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hom, group B | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | – | 0 | 0 | 1 | 1 | 0 / 1 | 0 / 1 |
| hom, group C | 1 | 0/1 (0%) | – | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 0 | 1 | 0 / 1 | 0 / 1 |
| hom, all groups | 2 | 1/2 (50%) | 1/1 (100%) | 1/2 (50%) | 0/1 (0%) | 0 | 0 | 1 | 2 | 0 / 2 | 0 / 2 |

## Records

- Part N: records with an error: 0 of 15; samples of the trial without a record: 0; records in which the regression of `symiv.extcf` reproduces the first step: 15 of 15
- Part F: run records with an error: 0 of 6; analysis records with an exception: 0 of 6; candidate records with an error: 0 of 6
- Part F: samples of the trial without a candidate record: 0
- Part F: candidate records whose checks hold (seed text, the original selection recomputed from the scores, the errors of the selected formula and of the first step against the analysis record): 6 of 6; records in which the first step fitted for LM2 and x2 is that of the record: 6 of 6
- Part F: samples without an S2 selection: 0

### Seconds per sample in the trial, Part N (as recorded)

| form | d | n | law | seconds |
|---|---|---|---|---|
| hom | 1 | 500 | log | 0.12 |
| het25 | 1 | 1,000 | ghump | 0.10 |
| hom | 2 | 2,000 | loglin | 0.59 |
| het25 | 2 | 500 | wave | 0.45 |
| hom | 3 | 1,000 | wave | 0.77 |
| het50 | 1 | 2,000 | wave | 0.12 |
| het50 | 2 | 1,000 | cobb_douglas | 0.48 |
| even | 1 | 500 | log | 0.09 |
| het50 | 3 | 500 | loglin | 0.65 |
| het25 | 3 | 2,000 | cobb_douglas | 0.87 |
| sign | 1 | 1,000 | ghump | 0.11 |
| even | 2 | 2,000 | loglin | 0.58 |
| sign | 2 | 500 | wave | 0.45 |
| even | 3 | 1,000 | wave | 0.75 |
| sign | 3 | 2,000 | cobb_douglas | 0.87 |

### Seconds per sample in the trial, Part F (run + analysis + candidate records + LM2 and x2, as recorded)

| cell | d | law | run | of which searches | analysis | candidates | LM2 and x2 |
|---|---|---|---|---|---|---|---|
| het50 | 2 | wave | 456 | 375 | 6 | 8 | 1.5 |
| het25 | 2 | loglin | 510 | 421 | 5 | 5 | 1.3 |
| het50 | 1 | log | 546 | 441 | 2 | 1 | 0.4 |
| hom | 1 | ghump | 345 | 263 | 2 | 2 | 0.4 |
| hom | 3 | wave | 390 | 237 | 9 | 17 | 1.5 |
| het25 | 3 | cobb_douglas | 630 | 376 | 7 | 5 | 1.2 |

