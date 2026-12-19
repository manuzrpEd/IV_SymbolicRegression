# EXPLORATORY — Phase 36, part B: split-sample confidence intervals for elasticities after the selection of a form

**Exploratory, on used samples.** Every number below is computed on samples of Phases 26 and 27 that had already been analysed (regenerated from their seeds). Nothing here is evidence; it decides what a pre-registered test on new samples should test. The procedure, the variance formulas and the two candidate sets are defined in the docstring of `experiments/phase36_inference.py`.

Samples in `split.jsonl`: 168 (0 with an error, left out): group A 108, group B 27, group C 9, weaker instruments (Phase 27, group A) 24. Seed indices by group: A [0, 3, 6, 9], B [0], C [0], Phase 27 [0, 6].

Reading the tables. An interval is one regressor's elasticity in one direction of the split (single split) or the average of the two directions (cross-fit); a sample with d regressors gives 2 d single-split intervals and d cross-fitted ones. Coverage is of the functional of the LAW f0, in percent, with its Monte Carlo standard error in parentheses (samples as clusters). "Robust": the variance robust to misspecification of the form and heteroskedasticity; "standard": the heteroskedasticity-robust sandwich that assumes the form. Length: of the nominal 95% robust interval, in units of the elasticity. "True form selected": directions (times regressors) in which the form selected on the selection half reproduces the law (`exact_form`). Instrument set of the estimation: "P" is P's basis for the size of the estimation half, "poly" the small polynomial set.

## 0. What the tables say (written for the 168 samples of blocks 1 to 5; exploratory)

1. **The variance formula is right; the interval is an interval for the pseudo-true value of the selected form.** Over new draws the robust standard error is 0.95 to 1.08 of the spread of the estimator for true forms and for a wrong form with one regressor (section 11); for a wrong form with two regressors it is 0.78 of it where the standard sandwich is 0.55. Where a wrong form was selected, the robust interval for the elasticity at the median point covers the pseudo-true value in 93 (2)% of the 312 intervals of the listed candidates and the law in 49 (4)%; for the average elasticity, 93 (2)% and 74 (3)% (section 9).
2. **True and smooth form selected: nominal.** Group A, listed candidates: 94 (2)% at nominal 95% and 90 (2)% at 90% for both functionals (199 intervals; section 2). The true form without selection gives 90 to 97% at one and two regressors (section 3).
3. **Forms with max or min (the Leontief law): the delta method fails.** The elasticity at a point jumps with the constants and its interval has length zero in most cases (covered when the estimated arm is the right one, 91 (3)%); for the average elasticity the numerical gradient misses the movement of the kink and the true form itself covers 71 (8)% at three regressors (section 5).
4. **Wrong form selected: the interval misses the law**, 66 (5)% for the elasticity at the median point and 74 (5)% for the average in group A (section 2). On a half the listed selection is the true form in 317 of 432 intervals, so the unconditional coverage in group A is 86 (2)% for both functionals (cross-fit 83 (3)% and 88 (2)%), and for the elasticity at the median point from 72 to 75% at n = 1,000 with one and three regressors to 88 to 92% at n = 4,000 (section 1).
5. **Off the lists the interval is not valid**: laws of the class on no list 33 (5)% and 64 (7)% (median point, average); laws outside the class 17 (10)% and 72 (6)% (section 6).
6. **Weaker instruments**: 91 (9)% at π = 0.6 and 67 to 73% at π = 0.4, 0.25 and 0.15 for the elasticity at the median point, with intervals two to six times as long; the true form itself covers 90 (3)% at nominal 95% and 85 (3)% at nominal 90% there, and has a constant at the bound in 10 of 96 fits (sections 3 and 6).
7. **The search formulas (flagged set) make it worse**: group A, 63 (4)% and 67 (3)%, with intervals half as long; a search formula is selected in 123 of 216 directions (section 4).
8. **The split costs more than it buys on listed laws.** The same-sample interval of the listed selection of the full sample covers 91 (2)% and 92 (2)% in group A with a median length of 0.052 and 0.058, against 86 (2)% and 0.075, 0.080 for the single split: on the full sample the listed selection is the true form in 197 of 216 intervals, on a half in 317 of 432 (section 7). With all candidates the same-sample interval covers 71 (4)% and 73 (4)%.
9. **A gate on Hansen's J of the estimation half helps and does not restore the level**: 84 (2)% where it does not reject against 49 (4)% where it does, all samples; 88 (2)% against 69 (7)% in group A (section 8). Constants at the bound occurred in 26 intervals of the selected forms (22 in group B, 4 under weaker instruments); nothing can be said from them.
10. **The two variances and the two instrument sets give the same coverage of the law** to within the Monte Carlo error; the small instrument set is not needed for the level (the many-instrument bias is small here: the mean of (estimate − law)/se of the true form is +0.1 to +0.2 with P's basis and 0.0 with the small one at one and two regressors).
11. **Length**: for the elasticity at the median point the split-sample interval is shorter than a pairs-bootstrap interval of the control-function spline on the full sample at two and three regressors (0.075 and 0.058 against 0.214 and 0.209), not at one (0.120 against 0.133); for the average elasticity it is not shorter (0.104, 0.096, 0.123 against 0.087, 0.100, 0.106); nine samples (section 10).

Not run (cut for time): seed indices other than 0, 3, 6, 9 in group A, other than 0 in groups B and C, other than 0 and 6 in Phase 27; n = 250 and 500; the heteroskedastic cells; group C at n = 1,000 and 4,000; groups B and C under weaker instruments; the samples of Phases 30, 31 and 34.

## 1. Listed laws (group A), listed candidates, clean split

**the elasticity at the median point; estimation with the instrument set "P"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 19/24 | 75 (10) | 75 (10) | 75 (10) | 0.123 | 75 (13) | 75 (13) | 0.109 |
| 1 | 2,000 | 12 | 24 | 20/24 | 83 (9) | 83 (9) | 83 (9) | 0.102 | 83 (11) | 83 (11) | 0.079 |
| 1 | 4,000 | 12 | 24 | 23/24 | 88 (7) | 88 (7) | 75 (8) | 0.081 | 75 (13) | 75 (13) | 0.059 |
| 1 | all | 36 | 72 | 62/72 | 82 (5) | 82 (5) | 78 (5) | 0.092 | 78 (7) | 78 (7) | 0.070 |
| 2 | 1,000 | 12 | 48 | 26/48 | 94 (3) | 90 (5) | 90 (5) | 0.106 | 88 (7) | 83 (7) | 0.082 |
| 2 | 2,000 | 12 | 48 | 34/48 | 96 (3) | 96 (3) | 96 (3) | 0.073 | 92 (6) | 88 (7) | 0.056 |
| 2 | 4,000 | 12 | 48 | 42/48 | 90 (5) | 94 (3) | 85 (6) | 0.057 | 88 (9) | 88 (9) | 0.042 |
| 2 | all | 36 | 144 | 102/144 | 93 (2) | 93 (2) | 90 (3) | 0.076 | 89 (4) | 86 (4) | 0.053 |
| 3 | 1,000 | 12 | 72 | 42/72 | 72 (7) | 74 (7) | 67 (6) | 0.073 | 75 (9) | 72 (9) | 0.060 |
| 3 | 2,000 | 12 | 72 | 51/72 | 83 (5) | 81 (7) | 76 (7) | 0.047 | 78 (6) | 72 (6) | 0.033 |
| 3 | 4,000 | 12 | 72 | 60/72 | 92 (4) | 92 (4) | 89 (5) | 0.029 | 89 (6) | 81 (8) | 0.025 |
| 3 | all | 36 | 216 | 153/216 | 82 (3) | 82 (4) | 77 (4) | 0.061 | 81 (4) | 75 (4) | 0.048 |
| all | all | 108 | 432 | 317/432 | 86 (2) | 86 (2) | 82 (2) | 0.075 | 83 (3) | 79 (3) | 0.056 |

**the average elasticity over the interior points; estimation with the instrument set "P"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 19/24 | 96 (4) | 96 (4) | 96 (4) | 0.164 | 100 (0) | 100 (0) | 0.115 |
| 1 | 2,000 | 12 | 24 | 20/24 | 100 (0) | 100 (0) | 100 (0) | 0.105 | 100 (0) | 100 (0) | 0.079 |
| 1 | 4,000 | 12 | 24 | 23/24 | 92 (6) | 92 (6) | 79 (7) | 0.077 | 83 (11) | 75 (13) | 0.057 |
| 1 | all | 36 | 72 | 62/72 | 96 (2) | 96 (2) | 92 (3) | 0.088 | 94 (4) | 92 (5) | 0.067 |
| 2 | 1,000 | 12 | 48 | 26/48 | 100 (0) | 100 (0) | 96 (3) | 0.123 | 100 (0) | 100 (0) | 0.105 |
| 2 | 2,000 | 12 | 48 | 34/48 | 88 (5) | 88 (4) | 81 (7) | 0.083 | 88 (7) | 88 (7) | 0.068 |
| 2 | 4,000 | 12 | 48 | 42/48 | 92 (5) | 96 (3) | 88 (5) | 0.065 | 88 (9) | 88 (9) | 0.045 |
| 2 | all | 36 | 144 | 102/144 | 93 (2) | 94 (2) | 88 (3) | 0.079 | 92 (4) | 92 (4) | 0.063 |
| 3 | 1,000 | 12 | 72 | 42/72 | 67 (8) | 71 (8) | 62 (7) | 0.094 | 83 (9) | 69 (10) | 0.078 |
| 3 | 2,000 | 12 | 72 | 51/72 | 81 (6) | 85 (6) | 71 (7) | 0.088 | 75 (6) | 75 (6) | 0.074 |
| 3 | 4,000 | 12 | 72 | 60/72 | 89 (4) | 92 (4) | 88 (5) | 0.071 | 92 (4) | 83 (6) | 0.053 |
| 3 | all | 36 | 216 | 153/216 | 79 (4) | 82 (4) | 74 (4) | 0.079 | 83 (4) | 76 (5) | 0.066 |
| all | all | 108 | 432 | 317/432 | 86 (2) | 89 (2) | 81 (2) | 0.080 | 88 (2) | 84 (3) | 0.066 |

**the elasticity at the median point; estimation with the instrument set "poly"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 19/24 | 79 (10) | 79 (10) | 75 (10) | 0.131 | 75 (13) | 67 (14) | 0.111 |
| 1 | 2,000 | 12 | 24 | 20/24 | 88 (7) | 83 (9) | 79 (10) | 0.101 | 75 (13) | 67 (14) | 0.079 |
| 1 | 4,000 | 12 | 24 | 23/24 | 88 (7) | 88 (7) | 75 (8) | 0.083 | 83 (11) | 75 (13) | 0.059 |
| 1 | all | 36 | 72 | 62/72 | 85 (4) | 83 (5) | 76 (5) | 0.092 | 78 (7) | 69 (8) | 0.075 |
| 2 | 1,000 | 12 | 48 | 26/48 | 90 (5) | 88 (5) | 85 (5) | 0.109 | 83 (9) | 79 (10) | 0.091 |
| 2 | 2,000 | 12 | 48 | 34/48 | 96 (3) | 96 (3) | 96 (3) | 0.074 | 96 (4) | 92 (6) | 0.055 |
| 2 | 4,000 | 12 | 48 | 42/48 | 92 (4) | 92 (4) | 88 (6) | 0.052 | 92 (6) | 88 (9) | 0.044 |
| 2 | all | 36 | 144 | 102/144 | 92 (2) | 92 (2) | 90 (3) | 0.077 | 90 (4) | 86 (5) | 0.057 |
| 3 | 1,000 | 12 | 72 | 42/72 | 72 (7) | 72 (7) | 68 (8) | 0.076 | 69 (10) | 69 (10) | 0.067 |
| 3 | 2,000 | 12 | 72 | 51/72 | 81 (5) | 82 (6) | 76 (6) | 0.051 | 75 (8) | 75 (8) | 0.037 |
| 3 | 4,000 | 12 | 72 | 60/72 | 89 (4) | 90 (4) | 86 (5) | 0.031 | 83 (8) | 83 (8) | 0.050 |
| 3 | all | 36 | 216 | 153/216 | 81 (3) | 81 (4) | 77 (4) | 0.062 | 76 (5) | 76 (5) | 0.055 |
| all | all | 108 | 432 | 317/432 | 85 (2) | 85 (2) | 81 (2) | 0.076 | 81 (3) | 78 (3) | 0.060 |

**the average elasticity over the interior points; estimation with the instrument set "poly"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 19/24 | 100 (0) | 100 (0) | 96 (4) | 0.164 | 100 (0) | 100 (0) | 0.113 |
| 1 | 2,000 | 12 | 24 | 20/24 | 100 (0) | 100 (0) | 96 (4) | 0.107 | 92 (8) | 75 (13) | 0.078 |
| 1 | 4,000 | 12 | 24 | 23/24 | 92 (6) | 92 (6) | 79 (7) | 0.077 | 92 (8) | 75 (13) | 0.057 |
| 1 | all | 36 | 72 | 62/72 | 97 (2) | 97 (2) | 90 (3) | 0.088 | 94 (4) | 83 (6) | 0.068 |
| 2 | 1,000 | 12 | 48 | 26/48 | 98 (2) | 98 (2) | 98 (2) | 0.140 | 100 (0) | 100 (0) | 0.113 |
| 2 | 2,000 | 12 | 48 | 34/48 | 94 (3) | 94 (3) | 92 (4) | 0.088 | 92 (6) | 88 (7) | 0.066 |
| 2 | 4,000 | 12 | 48 | 42/48 | 94 (3) | 94 (3) | 92 (5) | 0.064 | 92 (6) | 83 (9) | 0.046 |
| 2 | all | 36 | 144 | 102/144 | 95 (2) | 95 (2) | 94 (2) | 0.092 | 94 (3) | 90 (4) | 0.072 |
| 3 | 1,000 | 12 | 72 | 42/72 | 76 (8) | 76 (8) | 68 (8) | 0.118 | 81 (9) | 81 (9) | 0.086 |
| 3 | 2,000 | 12 | 72 | 51/72 | 83 (5) | 86 (5) | 79 (5) | 0.105 | 81 (6) | 81 (6) | 0.086 |
| 3 | 4,000 | 12 | 72 | 60/72 | 96 (3) | 94 (3) | 88 (4) | 0.094 | 92 (4) | 92 (4) | 0.070 |
| 3 | all | 36 | 216 | 153/216 | 85 (3) | 86 (3) | 78 (3) | 0.102 | 84 (4) | 84 (4) | 0.080 |
| all | all | 108 | 432 | 317/432 | 91 (2) | 91 (2) | 85 (2) | 0.098 | 89 (2) | 86 (3) | 0.077 |

## 2. By whether the selected form is the true form (single split, listed candidates, robust variance; standard in brackets)

| samples | functional | instruments | form | intervals | 95% | [standard] | 90% | median length | mean / sd of (estimate − law)/se |
|---|---|---|---|---|---|---|---|---|---|
| group A | med | P | true | 317 | 93 (1) | [94 (1)] | 89 (2) | 0.050 | +0.37 / 3.10 |
| group A | med | P | true, smooth | 199 | 94 (2) | [93 (2)] | 90 (2) | 0.060 | +0.12 / 1.00 |
| group A | med | P | true, with max or min | 118 | 91 (3) | [94 (3)] | 88 (3) | 0.000 | +1.44 / 6.73 |
| group A | med | P | not true | 115 | 66 (5) | [63 (5)] | 61 (5) | 0.115 | -1.14 / 2.81 |
| group A | med | P | not true, smooth | 113 | 65 (5) | [63 (5)] | 60 (5) | 0.115 | -1.14 / 2.82 |
| group A | med | poly | true | 317 | 91 (2) | [92 (2)] | 88 (2) | 0.051 | +0.16 / 1.87 |
| group A | med | poly | true, smooth | 199 | 95 (1) | [95 (1)] | 90 (2) | 0.061 | -0.02 / 0.95 |
| group A | med | poly | true, with max or min | 118 | 85 (4) | [86 (4)] | 84 (4) | 0.000 | +0.94 / 3.73 |
| group A | med | poly | not true | 115 | 69 (5) | [66 (5)] | 62 (5) | 0.115 | -1.12 / 2.47 |
| group A | med | poly | not true, smooth | 113 | 68 (5) | [65 (5)] | 61 (5) | 0.115 | -1.12 / 2.48 |
| group A | avg | P | true | 317 | 91 (2) | [95 (1)] | 86 (2) | 0.075 | +0.14 / 1.25 |
| group A | avg | P | true, smooth | 199 | 94 (2) | [94 (2)] | 90 (2) | 0.058 | +0.12 / 1.00 |
| group A | avg | P | true, with max or min | 118 | 85 (3) | [96 (2)] | 80 (4) | 0.115 | +0.17 / 1.59 |
| group A | avg | P | not true | 115 | 74 (5) | [72 (5)] | 69 (5) | 0.114 | -0.70 / 1.97 |
| group A | avg | P | not true, smooth | 113 | 73 (5) | [72 (5)] | 68 (5) | 0.112 | -0.72 / 1.98 |
| group A | avg | poly | true | 317 | 95 (1) | [96 (1)] | 89 (2) | 0.087 | -0.04 / 1.00 |
| group A | avg | poly | true, smooth | 199 | 96 (1) | [95 (1)] | 90 (2) | 0.061 | -0.02 / 0.95 |
| group A | avg | poly | true, with max or min | 118 | 93 (3) | [97 (2)] | 87 (3) | 0.184 | -0.07 / 1.07 |
| group A | avg | poly | not true | 115 | 78 (5) | [77 (5)] | 75 (5) | 0.115 | -0.70 / 1.69 |
| group A | avg | poly | not true, smooth | 113 | 78 (5) | [76 (5)] | 74 (5) | 0.113 | -0.71 / 1.70 |
| group B | med | P | not true | 103 (+5 undefined) | 33 (5) | [33 (5)] | 30 (5) | 0.081 | -0.88 / 5.27 |
| group B | med | P | not true, smooth | 85 (+5 undefined) | 35 (6) | [34 (6)] | 32 (6) | 0.082 | -1.34 / 5.12 |
| group B | med | poly | not true | 103 (+5 undefined) | 30 (5) | [33 (5)] | 26 (5) | 0.079 | +15.21 / 157.94 |
| group B | med | poly | not true, smooth | 85 (+5 undefined) | 33 (6) | [34 (6)] | 28 (5) | 0.081 | +16.57 / 166.12 |
| group B | avg | P | not true | 103 (+5 undefined) | 64 (7) | [65 (6)] | 54 (7) | 0.104 | +1.11 / 9.69 |
| group B | avg | P | not true, smooth | 85 (+5 undefined) | 66 (7) | [66 (6)] | 54 (7) | 0.103 | -0.37 / 2.22 |
| group B | avg | poly | not true | 103 (+5 undefined) | 63 (7) | [63 (7)] | 58 (7) | 0.100 | +1.66 / 10.33 |
| group B | avg | poly | not true, smooth | 85 (+5 undefined) | 66 (7) | [64 (8)] | 60 (8) | 0.100 | -0.29 / 2.17 |
| Phase 27, group A | med | P | true | 26 | 100 (0) | [92 (8)] | 96 (4) | 0.213 | +0.37 / 0.83 |
| Phase 27, group A | med | P | true, smooth | 24 | 100 (0) | [92 (9)] | 96 (4) | 0.213 | +0.38 / 0.85 |
| Phase 27, group A | med | P | true, with max or min | 2 | 100 | [100] | 100 | 0.391 | – |
| Phase 27, group A | med | P | not true | 58 (+12 undefined) | 64 (9) | [62 (9)] | 59 (10) | 0.461 | +0.62 / 2.32 |
| Phase 27, group A | med | P | not true, smooth | 54 (+12 undefined) | 61 (10) | [59 (10)] | 56 (11) | 0.465 | +0.67 / 2.35 |
| Phase 27, group A | med | poly | true | 26 | 100 (0) | [96 (4)] | 92 (5) | 0.239 | +0.10 / 0.85 |
| Phase 27, group A | med | poly | true, smooth | 24 | 100 (0) | [96 (4)] | 92 (6) | 0.239 | +0.13 / 0.85 |
| Phase 27, group A | med | poly | true, with max or min | 2 | 100 | [100] | 100 | 0.344 | – |
| Phase 27, group A | med | poly | not true | 58 (+12 undefined) | 62 (11) | [64 (10)] | 59 (11) | 0.496 | +0.33 / 2.28 |
| Phase 27, group A | med | poly | not true, smooth | 54 (+12 undefined) | 61 (11) | [61 (11)] | 57 (12) | 0.534 | +0.38 / 2.29 |
| Phase 27, group A | avg | P | true | 26 | 100 (0) | [92 (8)] | 96 (4) | 0.247 | +0.31 / 0.86 |
| Phase 27, group A | avg | P | true, smooth | 24 | 100 (0) | [92 (9)] | 96 (4) | 0.213 | +0.38 / 0.85 |
| Phase 27, group A | avg | P | true, with max or min | 2 | 100 | [100] | 100 | 0.583 | -0.59 / 0.53 |
| Phase 27, group A | avg | P | not true | 58 (+12 undefined) | 95 (4) | [97 (3)] | 91 (4) | 0.454 | +0.64 / 0.80 |
| Phase 27, group A | avg | P | not true, smooth | 54 (+12 undefined) | 96 (4) | [96 (4)] | 93 (4) | 0.460 | +0.59 / 0.78 |
| Phase 27, group A | avg | poly | true | 26 | 100 (0) | [96 (4)] | 92 (5) | 0.283 | +0.07 / 0.85 |
| Phase 27, group A | avg | poly | true, smooth | 24 | 100 (0) | [96 (4)] | 92 (6) | 0.239 | +0.13 / 0.85 |
| Phase 27, group A | avg | poly | true, with max or min | 2 | 100 | [100] | 100 | 0.454 | -0.65 / 0.44 |
| Phase 27, group A | avg | poly | not true | 58 (+12 undefined) | 97 (2) | [100 (0)] | 97 (2) | 0.496 | +0.40 / 0.95 |
| Phase 27, group A | avg | poly | not true, smooth | 54 (+12 undefined) | 100 (0) | [100 (0)] | 100 (0) | 0.525 | +0.31 / 0.80 |

## 3. The true form estimated on a half, no selection (laws of groups A and B): what the variance and the instrument set give by themselves

| group | d | n | functional | instruments | intervals | 95%: robust | 95%: standard | 90%: robust | median length | mean / sd of (estimate − law)/se | constants at the bound |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A | 1 | 1,000 | med | P | 24 | 92 (6) | 92 (6) | 88 (7) | 0.151 | +0.33 / 1.03 | 0/24 |
| A | 1 | 1,000 | med | poly | 24 | 96 (4) | 96 (4) | 88 (7) | 0.155 | +0.21 / 1.01 | 0/24 |
| A | 1 | 1,000 | avg | P | 24 | 92 (6) | 92 (6) | 88 (7) | 0.142 | +0.32 / 1.02 | 0/24 |
| A | 1 | 1,000 | avg | poly | 24 | 96 (4) | 96 (4) | 88 (7) | 0.146 | +0.21 / 1.00 | 0/24 |
| A | 1 | 2,000 | med | P | 24 | 96 (4) | 96 (4) | 92 (6) | 0.116 | +0.06 / 0.95 | 0/24 |
| A | 1 | 2,000 | med | poly | 24 | 100 (0) | 100 (0) | 88 (7) | 0.116 | -0.07 / 0.99 | 0/24 |
| A | 1 | 2,000 | avg | P | 24 | 96 (4) | 96 (4) | 92 (6) | 0.104 | +0.06 / 0.95 | 0/24 |
| A | 1 | 2,000 | avg | poly | 24 | 100 (0) | 100 (0) | 88 (7) | 0.105 | -0.07 / 0.99 | 0/24 |
| A | 1 | 4,000 | med | P | 24 | 92 (6) | 92 (6) | 79 (7) | 0.083 | +0.13 / 1.28 | 0/24 |
| A | 1 | 4,000 | med | poly | 24 | 92 (6) | 92 (6) | 79 (7) | 0.084 | -0.13 / 1.14 | 0/24 |
| A | 1 | 4,000 | avg | P | 24 | 92 (6) | 92 (6) | 79 (7) | 0.077 | +0.13 / 1.27 | 0/24 |
| A | 1 | 4,000 | avg | poly | 24 | 92 (6) | 92 (6) | 79 (7) | 0.077 | -0.13 / 1.14 | 0/24 |
| A | 1 | all | med | P | 72 | 93 (3) | 93 (3) | 86 (4) | 0.099 | +0.17 / 1.08 | 0/72 |
| A | 1 | all | med | poly | 72 | 96 (2) | 96 (2) | 85 (4) | 0.099 | +0.01 / 1.04 | 0/72 |
| A | 1 | all | avg | P | 72 | 93 (3) | 93 (3) | 86 (4) | 0.087 | +0.17 / 1.08 | 0/72 |
| A | 1 | all | avg | poly | 72 | 96 (2) | 96 (2) | 85 (4) | 0.087 | +0.01 / 1.04 | 0/72 |
| A | 2 | 1,000 | med | P | 48 | 100 (0) | 100 (0) | 98 (2) | 0.095 | +0.05 / 0.79 | 2/48 |
| A | 2 | 1,000 | med | poly | 48 | 100 (0) | 100 (0) | 98 (2) | 0.099 | -0.11 / 0.76 | 2/48 |
| A | 2 | 1,000 | avg | P | 48 | 92 (6) | 94 (4) | 92 (6) | 0.103 | +0.03 / 1.17 | 2/48 |
| A | 2 | 1,000 | avg | poly | 48 | 100 (0) | 100 (0) | 98 (2) | 0.117 | -0.09 / 0.72 | 2/48 |
| A | 2 | 2,000 | med | P | 48 | 94 (4) | 94 (4) | 92 (5) | 0.073 | +0.30 / 0.93 | 0/48 |
| A | 2 | 2,000 | med | poly | 48 | 96 (4) | 96 (4) | 92 (5) | 0.071 | +0.16 / 0.91 | 0/48 |
| A | 2 | 2,000 | avg | P | 48 | 85 (8) | 90 (7) | 81 (9) | 0.077 | +0.37 / 1.11 | 0/48 |
| A | 2 | 2,000 | avg | poly | 48 | 90 (7) | 90 (7) | 90 (7) | 0.079 | +0.07 / 1.51 | 0/48 |
| A | 2 | 4,000 | med | P | 48 | 92 (5) | 94 (3) | 88 (6) | 0.050 | +0.20 / 1.03 | 0/48 |
| A | 2 | 4,000 | med | poly | 48 | 96 (3) | 96 (3) | 92 (5) | 0.054 | +0.04 / 1.01 | 0/48 |
| A | 2 | 4,000 | avg | P | 48 | 94 (4) | 96 (3) | 90 (5) | 0.062 | +0.24 / 0.92 | 0/48 |
| A | 2 | 4,000 | avg | poly | 48 | 90 (5) | 92 (5) | 85 (7) | 0.061 | +0.03 / 1.09 | 0/48 |
| A | 2 | all | med | P | 144 | 95 (2) | 96 (2) | 92 (3) | 0.076 | +0.18 / 0.92 | 2/144 |
| A | 2 | all | med | poly | 144 | 97 (2) | 97 (2) | 94 (2) | 0.076 | +0.03 / 0.90 | 2/144 |
| A | 2 | all | avg | P | 144 | 90 (4) | 93 (3) | 88 (4) | 0.073 | +0.22 / 1.08 | 2/144 |
| A | 2 | all | avg | poly | 144 | 93 (3) | 94 (3) | 91 (3) | 0.078 | +0.00 / 1.15 | 2/144 |
| A | 3 | 1,000 | med | P | 72 | 90 (4) | 89 (4) | 88 (4) | 0.073 | +0.84 / 4.23 | 0/72 |
| A | 3 | 1,000 | med | poly | 72 | 88 (4) | 88 (4) | 86 (5) | 0.073 | +0.66 / 4.06 | 0/72 |
| A | 3 | 1,000 | avg | P | 72 | 88 (5) | 83 (5) | 81 (5) | 0.084 | +0.08 / 1.52 | 0/72 |
| A | 3 | 1,000 | avg | poly | 72 | 89 (3) | 86 (3) | 79 (6) | 0.085 | -0.11 / 1.55 | 0/72 |
| A | 3 | 2,000 | med | P | 72 | 93 (2) | 90 (4) | 89 (4) | 0.047 | +0.20 / 1.08 | 0/72 |
| A | 3 | 2,000 | med | poly | 72 | 96 (2) | 94 (2) | 90 (3) | 0.050 | +0.03 / 1.04 | 0/72 |
| A | 3 | 2,000 | avg | P | 72 | 81 (8) | 92 (3) | 76 (9) | 0.069 | +0.02 / 1.93 | 0/72 |
| A | 3 | 2,000 | avg | poly | 72 | 92 (6) | 90 (6) | 86 (6) | 0.115 | -0.01 / 1.23 | 0/72 |
| A | 3 | 4,000 | med | P | 72 | 96 (2) | 96 (2) | 93 (4) | 0.028 | +0.21 / 0.98 | 0/72 |
| A | 3 | 4,000 | med | poly | 72 | 92 (3) | 93 (3) | 90 (4) | 0.030 | +0.79 / 5.20 | 0/72 |
| A | 3 | 4,000 | avg | P | 72 | 93 (3) | 93 (3) | 90 (4) | 0.066 | +0.16 / 1.20 | 0/72 |
| A | 3 | 4,000 | avg | poly | 72 | 89 (6) | 89 (5) | 86 (6) | 0.067 | -0.00 / 1.37 | 0/72 |
| A | 3 | all | med | P | 216 | 93 (2) | 92 (2) | 90 (2) | 0.059 | +0.42 / 2.58 | 0/216 |
| A | 3 | all | med | poly | 216 | 92 (2) | 92 (2) | 89 (2) | 0.060 | +0.50 / 3.85 | 0/216 |
| A | 3 | all | avg | P | 216 | 87 (3) | 89 (2) | 82 (4) | 0.071 | +0.09 / 1.57 | 0/216 |
| A | 3 | all | avg | poly | 216 | 90 (3) | 88 (3) | 84 (3) | 0.078 | -0.04 / 1.38 | 0/216 |
| B | 1 | 1,000 | med | P | 6 | 100 (0) | 100 (0) | 67 (17) | 0.424 | -0.75 / 0.87 | 2/6 |
| B | 1 | 1,000 | med | poly | 6 | 100 (0) | 100 (0) | 67 (17) | 0.477 | -0.78 / 0.96 | 2/6 |
| B | 1 | 1,000 | avg | P | 6 | 83 (17) | 83 (17) | 83 (17) | 0.171 | +0.55 / 1.31 | 2/6 |
| B | 1 | 1,000 | avg | poly | 6 | 83 (17) | 83 (17) | 83 (17) | 0.175 | +0.44 / 1.31 | 2/6 |
| B | 1 | 2,000 | med | P | 6 | 100 (0) | 100 (0) | 83 (17) | 0.285 | -0.42 / 1.24 | 1/6 |
| B | 1 | 2,000 | med | poly | 6 | 100 (0) | 100 (0) | 67 (17) | 0.341 | -0.62 / 1.11 | 1/6 |
| B | 1 | 2,000 | avg | P | 6 | 100 (0) | 100 (0) | 100 (0) | 0.153 | -0.22 / 0.83 | 1/6 |
| B | 1 | 2,000 | avg | poly | 6 | 100 (0) | 100 (0) | 83 (17) | 0.162 | -0.45 / 0.99 | 1/6 |
| B | 1 | 4,000 | med | P | 6 | 100 (0) | 100 (0) | 83 (17) | 0.304 | -0.49 / 0.78 | 2/6 |
| B | 1 | 4,000 | med | poly | 6 | 83 (17) | 100 (0) | 83 (17) | 0.252 | -0.49 / 1.08 | 2/6 |
| B | 1 | 4,000 | avg | P | 6 | 100 (0) | 100 (0) | 100 (0) | 0.095 | -0.00 / 0.95 | 2/6 |
| B | 1 | 4,000 | avg | poly | 6 | 100 (0) | 100 (0) | 83 (17) | 0.094 | -0.12 / 1.13 | 2/6 |
| B | 1 | all | med | P | 18 | 100 (0) | 100 (0) | 78 (9) | 0.308 | -0.55 / 0.94 | 5/18 |
| B | 1 | all | med | poly | 18 | 94 (6) | 100 (0) | 72 (9) | 0.341 | -0.63 / 0.99 | 5/18 |
| B | 1 | all | avg | P | 18 | 94 (6) | 94 (6) | 94 (6) | 0.140 | +0.11 / 1.04 | 5/18 |
| B | 1 | all | avg | poly | 18 | 94 (6) | 94 (6) | 83 (8) | 0.151 | -0.04 / 1.14 | 5/18 |
| B | 2 | 1,000 | med | P | 12 | 100 (0) | 100 (0) | 92 (8) | 0.087 | +0.33 / 0.87 | 0/12 |
| B | 2 | 1,000 | med | poly | 12 | 100 (0) | 100 (0) | 100 (0) | 0.087 | +0.24 / 0.89 | 0/12 |
| B | 2 | 1,000 | avg | P | 12 | 100 (0) | 100 (0) | 92 (8) | 0.066 | +0.16 / 0.93 | 0/12 |
| B | 2 | 1,000 | avg | poly | 12 | 100 (0) | 100 (0) | 100 (0) | 0.071 | +0.03 / 0.92 | 0/12 |
| B | 2 | 2,000 | med | P | 12 | 100 (0) | 100 (0) | 100 (0) | 0.064 | +0.05 / 0.79 | 0/12 |
| B | 2 | 2,000 | med | poly | 12 | 100 (0) | 100 (0) | 100 (0) | 0.065 | +0.05 / 0.85 | 0/12 |
| B | 2 | 2,000 | avg | P | 12 | 92 (8) | 92 (8) | 92 (8) | 0.043 | +0.22 / 0.96 | 0/12 |
| B | 2 | 2,000 | avg | poly | 12 | 92 (8) | 92 (8) | 92 (8) | 0.046 | +0.17 / 0.98 | 0/12 |
| B | 2 | 4,000 | med | P | 12 | 92 (8) | 92 (8) | 83 (17) | 0.041 | +0.16 / 0.99 | 0/12 |
| B | 2 | 4,000 | med | poly | 12 | 92 (8) | 92 (8) | 92 (8) | 0.041 | -0.11 / 0.90 | 0/12 |
| B | 2 | 4,000 | avg | P | 12 | 100 (0) | 100 (0) | 100 (0) | 0.032 | +0.05 / 0.66 | 0/12 |
| B | 2 | 4,000 | avg | poly | 12 | 100 (0) | 100 (0) | 92 (8) | 0.032 | -0.18 / 0.63 | 0/12 |
| B | 2 | all | med | P | 36 | 97 (3) | 97 (3) | 92 (6) | 0.058 | +0.18 / 0.87 | 0/36 |
| B | 2 | all | med | poly | 36 | 97 (3) | 97 (3) | 97 (3) | 0.063 | +0.06 / 0.87 | 0/36 |
| B | 2 | all | avg | P | 36 | 97 (3) | 97 (3) | 94 (4) | 0.043 | +0.14 / 0.84 | 0/36 |
| B | 2 | all | avg | poly | 36 | 97 (3) | 97 (3) | 94 (4) | 0.046 | +0.01 / 0.84 | 0/36 |
| B | 3 | 1,000 | med | P | 18 | 100 (0) | 100 (0) | 100 (0) | 0.066 | +0.21 / 0.82 | 0/18 |
| B | 3 | 1,000 | med | poly | 18 | 100 (0) | 100 (0) | 100 (0) | 0.074 | +0.13 / 0.68 | 0/18 |
| B | 3 | 1,000 | avg | P | 18 | 100 (0) | 100 (0) | 100 (0) | 0.075 | +0.30 / 0.82 | 0/18 |
| B | 3 | 1,000 | avg | poly | 18 | 100 (0) | 100 (0) | 100 (0) | 0.080 | +0.20 / 0.68 | 0/18 |
| B | 3 | 2,000 | med | P | 18 | 100 (0) | 100 (0) | 100 (0) | 0.046 | -0.04 / 0.72 | 0/18 |
| B | 3 | 2,000 | med | poly | 18 | 100 (0) | 100 (0) | 94 (6) | 0.048 | -0.14 / 0.86 | 0/18 |
| B | 3 | 2,000 | avg | P | 18 | 100 (0) | 100 (0) | 100 (0) | 0.047 | -0.00 / 0.73 | 0/18 |
| B | 3 | 2,000 | avg | poly | 18 | 100 (0) | 100 (0) | 89 (11) | 0.049 | -0.10 / 0.84 | 0/18 |
| B | 3 | 4,000 | med | P | 18 | 94 (6) | 78 (15) | 78 (15) | 0.029 | +0.21 / 1.16 | 0/18 |
| B | 3 | 4,000 | med | poly | 18 | 83 (10) | 83 (10) | 72 (15) | 0.031 | +0.06 / 1.24 | 0/18 |
| B | 3 | 4,000 | avg | P | 18 | 94 (6) | 83 (10) | 78 (15) | 0.030 | +0.21 / 1.19 | 0/18 |
| B | 3 | 4,000 | avg | poly | 18 | 89 (6) | 94 (6) | 83 (10) | 0.032 | +0.07 / 1.20 | 0/18 |
| B | 3 | all | med | P | 54 | 98 (2) | 93 (6) | 93 (6) | 0.046 | +0.13 / 0.91 | 0/54 |
| B | 3 | all | med | poly | 54 | 94 (4) | 94 (4) | 89 (6) | 0.048 | +0.01 / 0.95 | 0/54 |
| B | 3 | all | avg | P | 54 | 98 (2) | 94 (4) | 93 (6) | 0.050 | +0.17 / 0.93 | 0/54 |
| B | 3 | all | avg | poly | 54 | 96 (2) | 98 (2) | 91 (5) | 0.052 | +0.06 / 0.92 | 0/54 |
| A, Phase 27 | 2 | 1,000 | med | P | 96 | 90 (3) | 88 (4) | 85 (3) | 0.325 | +0.73 / 2.16 | 10/96 |
| A, Phase 27 | 2 | 1,000 | med | poly | 96 | 89 (5) | 86 (5) | 80 (5) | 0.351 | +0.55 / 2.11 | 14/96 |
| A, Phase 27 | 2 | 1,000 | avg | P | 96 | 85 (4) | 85 (4) | 82 (4) | 0.314 | +0.57 / 1.41 | 10/96 |
| A, Phase 27 | 2 | 1,000 | avg | poly | 96 | 92 (3) | 91 (3) | 83 (4) | 0.390 | +0.29 / 1.24 | 14/96 |

## 4. Listed laws (group A), ALL candidates — FLAGGED: the search formulas were found on the full sample

**the elasticity at the median point; instrument set "P"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 18/24 | 75 (10) | 75 (10) | 75 (10) | 0.117 | 75 (13) | 75 (13) | 0.098 |
| 1 | 2,000 | 12 | 24 | 20/24 | 88 (7) | 88 (7) | 83 (9) | 0.110 | 75 (13) | 75 (13) | 0.082 |
| 1 | 4,000 | 12 | 24 | 17/24 | 71 (13) | 71 (13) | 62 (12) | 0.077 | 83 (11) | 83 (11) | 0.055 |
| 1 | all | 36 | 72 | 55/72 | 78 (6) | 78 (6) | 74 (6) | 0.087 | 78 (7) | 78 (7) | 0.066 |
| 2 | 1,000 | 12 | 48 | 6/48 | 60 (11) | 60 (11) | 60 (11) | 0.079 | 54 (14) | 46 (13) | 0.060 |
| 2 | 2,000 | 12 | 46 (+2 undefined) | 12/48 | 50 (12) | 50 (12) | 50 (12) | 0.039 | 50 (15) | 50 (15) | 0.035 |
| 2 | 4,000 | 12 | 48 | 20/48 | 60 (13) | 60 (13) | 56 (12) | 0.030 | 50 (14) | 50 (14) | 0.022 |
| 2 | all | 36 | 142 (+2 undefined) | 38/144 | 57 (7) | 57 (7) | 56 (7) | 0.039 | 51 (8) | 49 (8) | 0.034 |
| 3 | 1,000 | 12 | 69 (+3 undefined) | 6/72 | 38 (7) | 36 (7) | 33 (6) | 0.030 | 36 (11) | 36 (11) | 0.041 |
| 3 | 2,000 | 12 | 69 (+3 undefined) | 39/72 | 72 (8) | 75 (8) | 67 (9) | 0.038 | 70 (10) | 64 (9) | 0.029 |
| 3 | 4,000 | 12 | 72 | 45/72 | 76 (10) | 76 (10) | 75 (10) | 0.025 | 81 (9) | 75 (8) | 0.020 |
| 3 | all | 36 | 210 (+6 undefined) | 90/216 | 62 (6) | 63 (6) | 59 (6) | 0.030 | 63 (7) | 59 (6) | 0.029 |
| all | all | 108 | 424 (+8 undefined) | 183/432 | 63 (4) | 63 (4) | 60 (4) | 0.039 | 62 (4) | 59 (4) | 0.033 |

**the average elasticity over the interior points; instrument set "P"**

| d | n | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1,000 | 12 | 24 | 18/24 | 96 (4) | 96 (4) | 96 (4) | 0.164 | 100 (0) | 100 (0) | 0.112 |
| 1 | 2,000 | 12 | 24 | 20/24 | 100 (0) | 100 (0) | 100 (0) | 0.105 | 100 (0) | 100 (0) | 0.079 |
| 1 | 4,000 | 12 | 24 | 17/24 | 88 (9) | 88 (9) | 71 (11) | 0.077 | 92 (8) | 83 (11) | 0.058 |
| 1 | all | 36 | 72 | 55/72 | 94 (3) | 94 (3) | 89 (5) | 0.102 | 97 (3) | 94 (4) | 0.079 |
| 2 | 1,000 | 12 | 48 | 6/48 | 50 (8) | 50 (8) | 48 (9) | 0.071 | 42 (8) | 38 (9) | 0.053 |
| 2 | 2,000 | 12 | 46 (+2 undefined) | 12/48 | 61 (10) | 61 (10) | 54 (9) | 0.040 | 64 (12) | 59 (11) | 0.033 |
| 2 | 4,000 | 12 | 48 | 20/48 | 62 (10) | 62 (10) | 58 (10) | 0.033 | 62 (9) | 62 (9) | 0.023 |
| 2 | all | 36 | 142 (+2 undefined) | 38/144 | 58 (5) | 58 (5) | 54 (5) | 0.043 | 56 (6) | 53 (6) | 0.035 |
| 3 | 1,000 | 12 | 69 (+3 undefined) | 6/72 | 41 (6) | 43 (6) | 36 (7) | 0.054 | 48 (12) | 45 (11) | 0.050 |
| 3 | 2,000 | 12 | 69 (+3 undefined) | 39/72 | 71 (7) | 74 (9) | 61 (8) | 0.056 | 61 (12) | 58 (13) | 0.049 |
| 3 | 4,000 | 12 | 72 | 45/72 | 81 (6) | 83 (7) | 79 (7) | 0.039 | 86 (5) | 81 (6) | 0.031 |
| 3 | all | 36 | 210 (+6 undefined) | 90/216 | 64 (5) | 67 (5) | 59 (5) | 0.050 | 66 (6) | 62 (6) | 0.041 |
| all | all | 108 | 424 (+8 undefined) | 183/432 | 67 (3) | 69 (3) | 62 (3) | 0.054 | 68 (4) | 64 (4) | 0.042 |

Where the selection on a half is a search formula (directions): d = 1: 30 of 72; d = 2: 52 of 72; d = 3: 41 of 72.

## 5. Group A by law (listed candidates, instrument set "P", robust variance)

| d | law | n | samples | functional | true form selected | single split 95% | cross-fit 95% | oracle form 95% | median length |
|---|---|---|---|---|---|---|---|---|---|
| 1 | log | 1,000 | 4 | med | 8/8 | 88 (12) | 100 (0) | 88 (12) | 0.164 |
| 1 | log | 1,000 | 4 | avg | 8/8 | 88 (12) | 100 (0) | 88 (12) | 0.160 |
| 1 | log | 2,000 | 4 | med | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.120 |
| 1 | log | 2,000 | 4 | avg | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.117 |
| 1 | log | 4,000 | 4 | med | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.084 |
| 1 | log | 4,000 | 4 | avg | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.084 |
| 1 | log | all | 12 | med | 24/24 | 96 (4) | 100 (0) | 96 (4) | 0.120 |
| 1 | log | all | 12 | avg | 24/24 | 96 (4) | 100 (0) | 96 (4) | 0.117 |
| 1 | power | 1,000 | 4 | med | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.043 |
| 1 | power | 1,000 | 4 | avg | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.043 |
| 1 | power | 2,000 | 4 | med | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.032 |
| 1 | power | 2,000 | 4 | avg | 8/8 | 100 (0) | 100 (0) | 100 (0) | 0.032 |
| 1 | power | 4,000 | 4 | med | 8/8 | 88 (12) | 75 (25) | 88 (12) | 0.019 |
| 1 | power | 4,000 | 4 | avg | 8/8 | 88 (12) | 75 (25) | 88 (12) | 0.019 |
| 1 | power | all | 12 | med | 24/24 | 96 (4) | 92 (8) | 96 (4) | 0.030 |
| 1 | power | all | 12 | avg | 24/24 | 96 (4) | 92 (8) | 96 (4) | 0.030 |
| 1 | saturation | 1,000 | 4 | med | 3/8 | 38 (12) | 25 (25) | 88 (12) | 0.117 |
| 1 | saturation | 1,000 | 4 | avg | 3/8 | 100 (0) | 100 (0) | 88 (12) | 0.266 |
| 1 | saturation | 2,000 | 4 | med | 4/8 | 50 (20) | 50 (29) | 88 (12) | 0.134 |
| 1 | saturation | 2,000 | 4 | avg | 4/8 | 100 (0) | 100 (0) | 88 (12) | 0.165 |
| 1 | saturation | 4,000 | 4 | med | 7/8 | 75 (14) | 50 (29) | 88 (12) | 0.100 |
| 1 | saturation | 4,000 | 4 | avg | 7/8 | 88 (12) | 75 (25) | 88 (12) | 0.081 |
| 1 | saturation | all | 12 | med | 14/24 | 54 (10) | 42 (15) | 88 (7) | 0.111 |
| 1 | saturation | all | 12 | avg | 14/24 | 96 (4) | 92 (8) | 88 (7) | 0.154 |
| 2 | ces | 1,000 | 4 | med | 0/16 | 100 (0) | 100 (0) | 100 (0) | 0.133 |
| 2 | ces | 1,000 | 4 | avg | 0/16 | 100 (0) | 100 (0) | 100 (0) | 0.123 |
| 2 | ces | 2,000 | 4 | med | 6/16 | 88 (7) | 75 (14) | 100 (0) | 0.106 |
| 2 | ces | 2,000 | 4 | avg | 6/16 | 94 (6) | 88 (12) | 100 (0) | 0.087 |
| 2 | ces | 4,000 | 4 | med | 12/16 | 75 (10) | 62 (24) | 88 (12) | 0.078 |
| 2 | ces | 4,000 | 4 | avg | 12/16 | 88 (12) | 75 (25) | 88 (12) | 0.066 |
| 2 | ces | all | 12 | med | 18/48 | 88 (5) | 79 (10) | 96 (4) | 0.096 |
| 2 | ces | all | 12 | avg | 18/48 | 94 (4) | 88 (9) | 96 (4) | 0.083 |
| 2 | cobb_douglas | 1,000 | 4 | med | 12/16 | 88 (7) | 75 (14) | 100 (0) | 0.076 |
| 2 | cobb_douglas | 1,000 | 4 | avg | 12/16 | 100 (0) | 100 (0) | 100 (0) | 0.076 |
| 2 | cobb_douglas | 2,000 | 4 | med | 12/16 | 100 (0) | 100 (0) | 100 (0) | 0.041 |
| 2 | cobb_douglas | 2,000 | 4 | avg | 12/16 | 88 (7) | 88 (12) | 100 (0) | 0.041 |
| 2 | cobb_douglas | 4,000 | 4 | med | 14/16 | 100 (0) | 100 (0) | 100 (0) | 0.033 |
| 2 | cobb_douglas | 4,000 | 4 | avg | 14/16 | 94 (6) | 88 (12) | 100 (0) | 0.033 |
| 2 | cobb_douglas | all | 12 | med | 38/48 | 96 (3) | 92 (6) | 100 (0) | 0.049 |
| 2 | cobb_douglas | all | 12 | avg | 38/48 | 94 (3) | 92 (6) | 100 (0) | 0.045 |
| 2 | leontief | 1,000 | 4 | med | 14/16 | 94 (6) | 88 (12) | 100 (0) | 0.095 |
| 2 | leontief | 1,000 | 4 | avg | 14/16 | 100 (0) | 100 (0) | 75 (18) | 0.211 |
| 2 | leontief | 2,000 | 4 | med | 16/16 | 100 (0) | 100 (0) | 81 (12) | 0.073 |
| 2 | leontief | 2,000 | 4 | avg | 16/16 | 81 (12) | 88 (12) | 56 (16) | 0.133 |
| 2 | leontief | 4,000 | 4 | med | 16/16 | 94 (6) | 100 (0) | 88 (7) | 0.050 |
| 2 | leontief | 4,000 | 4 | avg | 16/16 | 94 (6) | 100 (0) | 94 (6) | 0.098 |
| 2 | leontief | all | 12 | med | 46/48 | 96 (3) | 96 (4) | 90 (5) | 0.050 |
| 2 | leontief | all | 12 | avg | 46/48 | 92 (5) | 96 (4) | 75 (9) | 0.124 |
| 3 | ces | 1,000 | 4 | med | 0/24 | 46 (10) | 58 (21) | 96 (4) | 0.128 |
| 3 | ces | 1,000 | 4 | avg | 0/24 | 38 (8) | 58 (21) | 100 (0) | 0.122 |
| 3 | ces | 2,000 | 4 | med | 6/24 | 71 (14) | 67 (14) | 92 (5) | 0.124 |
| 3 | ces | 2,000 | 4 | avg | 6/24 | 71 (14) | 67 (14) | 92 (5) | 0.108 |
| 3 | ces | 4,000 | 4 | med | 15/24 | 88 (8) | 83 (10) | 100 (0) | 0.097 |
| 3 | ces | 4,000 | 4 | avg | 15/24 | 92 (8) | 92 (8) | 100 (0) | 0.078 |
| 3 | ces | all | 12 | med | 21/72 | 68 (8) | 69 (9) | 96 (2) | 0.121 |
| 3 | ces | all | 12 | avg | 21/72 | 67 (9) | 72 (9) | 97 (2) | 0.106 |
| 3 | cobb_douglas | 1,000 | 4 | med | 18/24 | 92 (5) | 100 (0) | 92 (5) | 0.063 |
| 3 | cobb_douglas | 1,000 | 4 | avg | 18/24 | 88 (8) | 92 (8) | 92 (5) | 0.063 |
| 3 | cobb_douglas | 2,000 | 4 | med | 21/24 | 88 (4) | 75 (8) | 92 (5) | 0.041 |
| 3 | cobb_douglas | 2,000 | 4 | avg | 21/24 | 88 (4) | 75 (8) | 92 (5) | 0.041 |
| 3 | cobb_douglas | 4,000 | 4 | med | 21/24 | 96 (4) | 100 (0) | 96 (4) | 0.025 |
| 3 | cobb_douglas | 4,000 | 4 | avg | 21/24 | 92 (8) | 92 (8) | 96 (4) | 0.025 |
| 3 | cobb_douglas | all | 12 | med | 60/72 | 92 (3) | 92 (4) | 93 (2) | 0.039 |
| 3 | cobb_douglas | all | 12 | avg | 60/72 | 89 (4) | 86 (5) | 93 (2) | 0.039 |
| 3 | leontief | 1,000 | 4 | med | 24/24 | 79 (8) | 67 (14) | 83 (10) | 0.000 |
| 3 | leontief | 1,000 | 4 | avg | 24/24 | 75 (8) | 100 (0) | 71 (8) | 0.104 |
| 3 | leontief | 2,000 | 4 | med | 24/24 | 92 (5) | 92 (8) | 96 (4) | 0.000 |
| 3 | leontief | 2,000 | 4 | avg | 24/24 | 83 (10) | 83 (10) | 58 (22) | 0.128 |
| 3 | leontief | 4,000 | 4 | med | 24/24 | 92 (8) | 83 (17) | 92 (5) | 0.000 |
| 3 | leontief | 4,000 | 4 | avg | 24/24 | 83 (7) | 92 (8) | 83 (7) | 0.085 |
| 3 | leontief | all | 12 | med | 72/72 | 88 (4) | 81 (8) | 90 (4) | 0.000 |
| 3 | leontief | all | 12 | avg | 72/72 | 81 (5) | 92 (4) | 71 (8) | 0.104 |

## 6. Laws of the class on no list (group B), weaker instruments (Phase 27, group A), laws outside the class (group C)

**the elasticity at the median point; listed candidates; instrument set "P"**

| samples of | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|
| B, d = 1, n = 1,000 | 3 | 6 | 0/6 | 17 (17) | 17 (17) | 17 (17) | 0.429 | 0 (0) | 0 (0) | 0.240 |
| B, d = 1, n = 2,000 | 3 | 6 | 0/6 | 33 (17) | 33 (17) | 33 (17) | 0.490 | 33 (33) | 33 (33) | 0.438 |
| B, d = 1, n = 4,000 | 3 | 6 | 0/6 | 33 (17) | 33 (17) | 17 (17) | 0.611 | 67 (33) | 33 (33) | 0.433 |
| B, d = 1, all n | 9 | 18 | 0/18 | 28 (9) | 28 (9) | 22 (9) | 0.530 | 33 (17) | 22 (15) | 0.433 |
| B, d = 2, n = 1,000 | 3 | 12 | 0/12 | 33 (8) | 33 (8) | 33 (8) | 0.085 | 17 (17) | 17 (17) | 0.066 |
| B, d = 2, n = 2,000 | 3 | 12 | 0/12 | 17 (17) | 17 (17) | 17 (17) | 0.060 | 17 (17) | 17 (17) | 0.039 |
| B, d = 2, n = 4,000 | 3 | 10 (+2 undefined) | 0/12 | 0 (0) | 10 (9) | 0 (0) | 0.074 | 0 (0) | 0 (0) | 0.042 |
| B, d = 2, all n | 9 | 34 (+2 undefined) | 0/36 | 18 (7) | 21 (7) | 18 (7) | 0.068 | 12 (8) | 12 (8) | 0.054 |
| B, d = 3, n = 1,000 | 3 | 18 | 0/18 | 44 (15) | 44 (15) | 39 (15) | 0.077 | 44 (29) | 33 (19) | 0.058 |
| B, d = 3, n = 2,000 | 3 | 15 (+3 undefined) | 0/18 | 33 (12) | 33 (12) | 33 (12) | 0.079 | 50 (17) | 50 (17) | 0.095 |
| B, d = 3, n = 4,000 | 3 | 18 | 0/18 | 56 (15) | 50 (19) | 50 (19) | 0.044 | 33 (19) | 33 (19) | 0.032 |
| B, d = 3, all n | 9 | 51 (+3 undefined) | 0/54 | 45 (7) | 43 (8) | 41 (8) | 0.068 | 42 (12) | 38 (10) | 0.052 |
| B, all | 27 | 103 (+5 undefined) | 0/108 | 33 (5) | 33 (5) | 30 (5) | 0.081 | 31 (7) | 27 (6) | 0.065 |
| A, d = 2, n = 1,000, π = 0.6 | 6 | 22 (+2 undefined) | 10/24 | 91 (9) | 91 (9) | 91 (9) | 0.193 | 80 (20) | 80 (20) | 0.133 |
| A, d = 2, n = 1,000, π = 0.4 | 6 | 22 (+2 undefined) | 6/24 | 68 (20) | 68 (20) | 64 (22) | 0.389 | 60 (24) | 60 (24) | 0.278 |
| A, d = 2, n = 1,000, π = 0.25 | 6 | 18 (+6 undefined) | 4/24 | 67 (18) | 67 (18) | 61 (21) | 0.496 | 33 (33) | 33 (33) | 0.428 |
| A, d = 2, n = 1,000, π = 0.15 | 6 | 22 (+2 undefined) | 6/24 | 73 (11) | 59 (12) | 64 (12) | 0.621 | 70 (12) | 60 (19) | 0.444 |
| C, d = 1, n = 2,000 | 3 | 6 | 0/6 | 17 (17) | 17 (17) | 0 (0) | 0.157 | 0 (0) | 0 (0) | 0.111 |
| C, d = 2, n = 2,000 | 3 | 12 | 0/12 | 0 (0) | 0 (0) | 0 (0) | 0.141 | 0 (0) | 0 (0) | 0.100 |
| C, d = 3, n = 2,000 | 3 | 18 | 0/18 | 28 (20) | 28 (20) | 28 (20) | 0.153 | 22 (22) | 22 (22) | 0.108 |
| C, all | 9 | 36 | 0/36 | 17 (10) | 17 (10) | 14 (10) | 0.150 | 11 (11) | 11 (11) | 0.104 |

**the average elasticity over the interior points; listed candidates; instrument set "P"**

| samples of | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|
| B, d = 1, n = 1,000 | 3 | 6 | 0/6 | 67 (17) | 83 (17) | 33 (33) | 0.177 | 67 (33) | 67 (33) | 0.146 |
| B, d = 1, n = 2,000 | 3 | 6 | 0/6 | 100 (0) | 100 (0) | 83 (17) | 0.162 | 100 (0) | 100 (0) | 0.130 |
| B, d = 1, n = 4,000 | 3 | 6 | 0/6 | 100 (0) | 100 (0) | 83 (17) | 0.099 | 100 (0) | 100 (0) | 0.071 |
| B, d = 1, all n | 9 | 18 | 0/18 | 89 (7) | 94 (6) | 67 (14) | 0.138 | 89 (11) | 89 (11) | 0.104 |
| B, d = 2, n = 1,000 | 3 | 12 | 0/12 | 67 (8) | 67 (8) | 67 (8) | 0.128 | 83 (17) | 67 (17) | 0.102 |
| B, d = 2, n = 2,000 | 3 | 12 | 0/12 | 42 (30) | 33 (33) | 42 (30) | 0.076 | 33 (33) | 33 (33) | 0.053 |
| B, d = 2, n = 4,000 | 3 | 10 (+2 undefined) | 0/12 | 50 (35) | 70 (18) | 40 (37) | 0.109 | 50 (50) | 50 (50) | 0.106 |
| B, d = 2, all n | 9 | 34 (+2 undefined) | 0/36 | 53 (14) | 56 (13) | 50 (14) | 0.106 | 56 (18) | 50 (16) | 0.084 |
| B, d = 3, n = 1,000 | 3 | 18 | 0/18 | 72 (15) | 67 (17) | 61 (20) | 0.100 | 78 (22) | 67 (19) | 0.076 |
| B, d = 3, n = 2,000 | 3 | 15 (+3 undefined) | 0/18 | 53 (20) | 53 (20) | 40 (17) | 0.085 | 67 (33) | 50 (17) | 0.087 |
| B, d = 3, n = 4,000 | 3 | 18 | 0/18 | 61 (20) | 61 (11) | 56 (15) | 0.061 | 44 (22) | 22 (22) | 0.043 |
| B, d = 3, all n | 9 | 51 (+3 undefined) | 0/54 | 63 (9) | 61 (8) | 53 (9) | 0.081 | 62 (13) | 46 (12) | 0.066 |
| B, all | 27 | 103 (+5 undefined) | 0/108 | 64 (7) | 65 (6) | 54 (7) | 0.104 | 65 (9) | 55 (8) | 0.079 |
| A, d = 2, n = 1,000, π = 0.6 | 6 | 22 (+2 undefined) | 10/24 | 95 (4) | 100 (0) | 95 (4) | 0.215 | 100 (0) | 100 (0) | 0.173 |
| A, d = 2, n = 1,000, π = 0.4 | 6 | 22 (+2 undefined) | 6/24 | 100 (0) | 100 (0) | 100 (0) | 0.369 | 90 (10) | 90 (10) | 0.270 |
| A, d = 2, n = 1,000, π = 0.25 | 6 | 18 (+6 undefined) | 4/24 | 100 (0) | 100 (0) | 94 (5) | 0.477 | 83 (17) | 83 (17) | 0.428 |
| A, d = 2, n = 1,000, π = 0.15 | 6 | 22 (+2 undefined) | 6/24 | 91 (9) | 82 (11) | 82 (9) | 0.621 | 90 (10) | 90 (10) | 0.444 |
| C, d = 1, n = 2,000 | 3 | 6 | 0/6 | 50 (0) | 50 (0) | 50 (0) | 0.133 | 33 (33) | 33 (33) | 0.091 |
| C, d = 2, n = 2,000 | 3 | 12 | 0/12 | 83 (8) | 83 (8) | 83 (8) | 0.133 | 67 (17) | 67 (17) | 0.095 |
| C, d = 3, n = 2,000 | 3 | 18 | 0/18 | 72 (11) | 72 (11) | 61 (15) | 0.153 | 78 (22) | 56 (11) | 0.108 |
| C, all | 9 | 36 | 0/36 | 72 (6) | 72 (6) | 67 (8) | 0.147 | 67 (13) | 56 (9) | 0.101 |

**the elasticity at the median point; listed candidates; instrument set "poly"**

| samples of | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|
| B, d = 1, n = 1,000 | 3 | 6 | 0/6 | 17 (17) | 33 (17) | 17 (17) | 0.578 | 33 (33) | 0 (0) | 0.315 |
| B, d = 1, n = 2,000 | 3 | 6 | 0/6 | 33 (17) | 33 (17) | 33 (17) | 0.556 | 33 (33) | 33 (33) | 0.441 |
| B, d = 1, n = 4,000 | 3 | 6 | 0/6 | 33 (17) | 33 (17) | 33 (17) | 0.592 | 33 (33) | 33 (33) | 0.424 |
| B, d = 1, all n | 9 | 18 | 0/18 | 28 (9) | 33 (8) | 28 (9) | 0.592 | 33 (17) | 22 (15) | 0.424 |
| B, d = 2, n = 1,000 | 3 | 12 | 0/12 | 25 (14) | 25 (14) | 25 (14) | 0.078 | 33 (17) | 33 (17) | 0.058 |
| B, d = 2, n = 2,000 | 3 | 12 | 0/12 | 17 (8) | 25 (14) | 8 (8) | 0.056 | 17 (17) | 0 (0) | 0.035 |
| B, d = 2, n = 4,000 | 3 | 10 (+2 undefined) | 0/12 | 0 (0) | 10 (9) | 0 (0) | 0.079 | 25 (25) | 25 (25) | 0.046 |
| B, d = 2, all n | 9 | 34 (+2 undefined) | 0/36 | 15 (6) | 21 (7) | 12 (6) | 0.062 | 25 (9) | 19 (9) | 0.039 |
| B, d = 3, n = 1,000 | 3 | 18 | 0/18 | 44 (15) | 44 (15) | 33 (10) | 0.081 | 44 (29) | 33 (19) | 0.062 |
| B, d = 3, n = 2,000 | 3 | 15 (+3 undefined) | 0/18 | 33 (20) | 33 (20) | 33 (20) | 0.071 | 67 (33) | 67 (33) | 0.081 |
| B, d = 3, n = 4,000 | 3 | 18 | 0/18 | 44 (15) | 44 (15) | 39 (15) | 0.045 | 44 (11) | 33 (19) | 0.035 |
| B, d = 3, all n | 9 | 51 (+3 undefined) | 0/54 | 41 (8) | 41 (8) | 35 (7) | 0.067 | 50 (13) | 42 (12) | 0.058 |
| B, all | 27 | 103 (+5 undefined) | 0/108 | 30 (5) | 33 (5) | 26 (5) | 0.079 | 39 (8) | 31 (7) | 0.074 |
| A, d = 2, n = 1,000, π = 0.6 | 6 | 22 (+2 undefined) | 10/24 | 86 (13) | 91 (9) | 82 (13) | 0.197 | 80 (20) | 80 (20) | 0.136 |
| A, d = 2, n = 1,000, π = 0.4 | 6 | 22 (+2 undefined) | 6/24 | 64 (22) | 64 (22) | 64 (22) | 0.415 | 60 (24) | 60 (24) | 0.309 |
| A, d = 2, n = 1,000, π = 0.25 | 6 | 18 (+6 undefined) | 4/24 | 61 (21) | 61 (21) | 56 (24) | 0.547 | 33 (33) | 33 (33) | 0.478 |
| A, d = 2, n = 1,000, π = 0.15 | 6 | 22 (+2 undefined) | 6/24 | 82 (11) | 77 (10) | 73 (13) | 0.787 | 80 (12) | 60 (19) | 0.565 |
| C, d = 1, n = 2,000 | 3 | 6 | 0/6 | 17 (17) | 17 (17) | 0 (0) | 0.157 | 0 (0) | 0 (0) | 0.113 |
| C, d = 2, n = 2,000 | 3 | 12 | 0/12 | 0 (0) | 0 (0) | 0 (0) | 0.142 | 0 (0) | 0 (0) | 0.100 |
| C, d = 3, n = 2,000 | 3 | 18 | 0/18 | 33 (19) | 33 (19) | 33 (19) | 0.153 | 22 (22) | 22 (22) | 0.109 |
| C, all | 9 | 36 | 0/36 | 19 (10) | 19 (10) | 17 (10) | 0.151 | 11 (11) | 11 (11) | 0.104 |

**the average elasticity over the interior points; listed candidates; instrument set "poly"**

| samples of | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|
| B, d = 1, n = 1,000 | 3 | 6 | 0/6 | 67 (17) | 67 (17) | 33 (17) | 0.185 | 67 (33) | 67 (33) | 0.155 |
| B, d = 1, n = 2,000 | 3 | 6 | 0/6 | 100 (0) | 100 (0) | 100 (0) | 0.171 | 100 (0) | 100 (0) | 0.176 |
| B, d = 1, n = 4,000 | 3 | 6 | 0/6 | 100 (0) | 100 (0) | 100 (0) | 0.099 | 100 (0) | 67 (33) | 0.077 |
| B, d = 1, all n | 9 | 18 | 0/18 | 89 (7) | 89 (7) | 78 (12) | 0.137 | 89 (11) | 78 (15) | 0.105 |
| B, d = 2, n = 1,000 | 3 | 12 | 0/12 | 50 (14) | 50 (14) | 50 (14) | 0.133 | 83 (17) | 67 (17) | 0.101 |
| B, d = 2, n = 2,000 | 3 | 12 | 0/12 | 33 (33) | 33 (33) | 33 (33) | 0.087 | 33 (33) | 33 (33) | 0.067 |
| B, d = 2, n = 4,000 | 3 | 10 (+2 undefined) | 0/12 | 50 (35) | 70 (18) | 50 (35) | 0.089 | 50 (50) | 50 (50) | 0.053 |
| B, d = 2, all n | 9 | 34 (+2 undefined) | 0/36 | 44 (14) | 50 (13) | 44 (14) | 0.094 | 56 (18) | 50 (16) | 0.075 |
| B, d = 3, n = 1,000 | 3 | 18 | 0/18 | 67 (17) | 67 (17) | 61 (20) | 0.113 | 67 (19) | 67 (19) | 0.093 |
| B, d = 3, n = 2,000 | 3 | 15 (+3 undefined) | 0/18 | 67 (23) | 60 (25) | 60 (25) | 0.098 | 67 (33) | 67 (33) | 0.078 |
| B, d = 3, n = 4,000 | 3 | 18 | 0/18 | 67 (19) | 61 (20) | 61 (20) | 0.059 | 56 (29) | 44 (22) | 0.040 |
| B, d = 3, all n | 9 | 51 (+3 undefined) | 0/54 | 67 (10) | 63 (10) | 61 (11) | 0.086 | 62 (13) | 58 (12) | 0.073 |
| B, all | 27 | 103 (+5 undefined) | 0/108 | 63 (7) | 63 (7) | 58 (7) | 0.100 | 65 (9) | 59 (8) | 0.081 |
| A, d = 2, n = 1,000, π = 0.6 | 6 | 22 (+2 undefined) | 10/24 | 91 (6) | 100 (0) | 86 (6) | 0.211 | 90 (10) | 90 (10) | 0.174 |
| A, d = 2, n = 1,000, π = 0.4 | 6 | 22 (+2 undefined) | 6/24 | 100 (0) | 100 (0) | 100 (0) | 0.395 | 100 (0) | 100 (0) | 0.303 |
| A, d = 2, n = 1,000, π = 0.25 | 6 | 18 (+6 undefined) | 4/24 | 100 (0) | 100 (0) | 100 (0) | 0.545 | 83 (17) | 83 (17) | 0.478 |
| A, d = 2, n = 1,000, π = 0.15 | 6 | 22 (+2 undefined) | 6/24 | 100 (0) | 95 (4) | 95 (4) | 0.787 | 100 (0) | 90 (10) | 0.565 |
| C, d = 1, n = 2,000 | 3 | 6 | 0/6 | 50 (0) | 50 (0) | 33 (17) | 0.133 | 33 (33) | 33 (33) | 0.091 |
| C, d = 2, n = 2,000 | 3 | 12 | 0/12 | 92 (8) | 92 (8) | 75 (14) | 0.136 | 67 (17) | 50 (0) | 0.096 |
| C, d = 3, n = 2,000 | 3 | 18 | 0/18 | 67 (10) | 67 (10) | 67 (10) | 0.153 | 67 (19) | 44 (11) | 0.110 |
| C, all | 9 | 36 | 0/36 | 72 (7) | 72 (7) | 64 (7) | 0.147 | 61 (11) | 44 (7) | 0.101 |

**All candidates (FLAGGED), instrument set "P", the elasticity at the median point**

| samples of | samples | intervals | true form selected | 95%: robust | 95%: standard | 90%: robust | median length | cross-fit 95%: robust | cross-fit 90% | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|---|
| B, all | 27 | 108 | 38/108 | 49 (8) | 46 (7) | 42 (8) | 0.034 | 48 (10) | 41 (9) | 0.027 |
| Phase 27, π = 0.6 and 0.4 | 12 | 48 | 0/48 | 50 (13) | 50 (13) | 40 (10) | 0.074 | 46 (13) | 38 (11) | 0.059 |
| Phase 27, π = 0.25 and 0.15 | 12 | 32 (+16 undefined) | 0/48 | 9 (5) | 9 (5) | 9 (5) | 0.074 | 8 (8) | 8 (8) | 0.060 |
| C, all | 9 | 35 (+1 undefined) | 0/36 | 11 (11) | 11 (11) | 11 (11) | 0.102 | 18 (11) | 18 (11) | 0.081 |

## 7. No split: the form selected on the full sample by the record, estimated on the same full sample (instrument set "P", robust variance)

LT: the selection among the listed candidates of the record; P: among all its candidates; oracle: the true form. The last columns repeat the split-sample lengths of the listed candidates for the same samples.

| samples of | functional | selection | intervals | true form | 95% | 90% | median length | single-split median length | cross-fit median length |
|---|---|---|---|---|---|---|---|---|---|
| A, d = 1 | med | LT | 36 | 33/36 | 86 (6) | 83 (6) | 0.067 | 0.092 | 0.070 |
| A, d = 1 | med | P | 36 | 32/36 | 83 (6) | 81 (7) | 0.063 | 0.092 | 0.070 |
| A, d = 1 | med | oracle | 36 | 36/36 | 94 (4) | 92 (5) | 0.072 | 0.092 | 0.070 |
| A, d = 1 | avg | LT | 36 | 33/36 | 94 (4) | 92 (5) | 0.060 | 0.088 | 0.067 |
| A, d = 1 | avg | P | 36 | 32/36 | 92 (5) | 89 (5) | 0.059 | 0.088 | 0.067 |
| A, d = 1 | avg | oracle | 36 | 36/36 | 94 (4) | 92 (5) | 0.060 | 0.088 | 0.067 |
| A, d = 2 | med | LT | 72 | 62/72 | 93 (4) | 90 (4) | 0.053 | 0.076 | 0.053 |
| A, d = 2 | med | P | 72 | 28/72 | 64 (8) | 61 (8) | 0.030 | 0.076 | 0.053 |
| A, d = 2 | med | oracle | 72 | 72/72 | 94 (3) | 93 (4) | 0.051 | 0.076 | 0.053 |
| A, d = 2 | avg | LT | 72 | 62/72 | 92 (4) | 92 (4) | 0.059 | 0.079 | 0.063 |
| A, d = 2 | avg | P | 72 | 28/72 | 60 (7) | 57 (7) | 0.034 | 0.079 | 0.063 |
| A, d = 2 | avg | oracle | 72 | 72/72 | 94 (3) | 92 (4) | 0.051 | 0.079 | 0.063 |
| A, d = 3 | med | LT | 108 | 102/108 | 92 (4) | 89 (4) | 0.038 | 0.061 | 0.048 |
| A, d = 3 | med | P | 108 | 66/108 | 72 (6) | 69 (6) | 0.027 | 0.061 | 0.048 |
| A, d = 3 | med | oracle | 108 | 108/108 | 97 (2) | 95 (2) | 0.038 | 0.061 | 0.048 |
| A, d = 3 | avg | LT | 108 | 102/108 | 91 (3) | 86 (4) | 0.053 | 0.079 | 0.066 |
| A, d = 3 | avg | P | 108 | 66/108 | 75 (6) | 70 (6) | 0.044 | 0.079 | 0.066 |
| A, d = 3 | avg | oracle | 108 | 108/108 | 94 (3) | 91 (3) | 0.045 | 0.079 | 0.066 |
| A, all | med | LT | 216 | 197/216 | 91 (2) | 88 (2) | 0.052 | 0.075 | 0.056 |
| A, all | med | P | 216 | 126/216 | 71 (4) | 69 (4) | 0.032 | 0.075 | 0.056 |
| A, all | med | oracle | 216 | 216/216 | 96 (2) | 94 (2) | 0.051 | 0.075 | 0.056 |
| A, all | avg | LT | 216 | 197/216 | 92 (2) | 89 (2) | 0.058 | 0.080 | 0.066 |
| A, all | avg | P | 216 | 126/216 | 73 (4) | 69 (4) | 0.043 | 0.080 | 0.066 |
| A, all | avg | oracle | 216 | 216/216 | 94 (2) | 91 (2) | 0.051 | 0.080 | 0.066 |
| B, all | med | LT | 54 | 0/54 | 26 (7) | 24 (7) | 0.053 | 0.081 | 0.065 |
| B, all | med | P | 54 | 23/54 | 63 (10) | 57 (10) | 0.024 | 0.081 | 0.065 |
| B, all | med | oracle | 54 | 54/54 | 98 (2) | 96 (3) | 0.037 | 0.081 | 0.065 |
| B, all | avg | LT | 54 | 0/54 | 57 (8) | 50 (9) | 0.073 | 0.104 | 0.079 |
| B, all | avg | P | 54 | 23/54 | 85 (6) | 83 (7) | 0.034 | 0.104 | 0.079 |
| B, all | avg | oracle | 54 | 54/54 | 98 (2) | 96 (3) | 0.038 | 0.104 | 0.079 |
| Phase 27, all | med | LT | 44 (+4 undefined) | 14/48 | 59 (10) | 57 (10) | 0.242 | 0.402 | 0.307 |
| Phase 27, all | med | P | 44 (+4 undefined) | 0/48 | 32 (8) | 25 (6) | 0.059 | 0.402 | 0.307 |
| Phase 27, all | med | oracle | 48 | 48/48 | 90 (4) | 81 (6) | 0.231 | 0.402 | 0.307 |
| Phase 27, all | avg | LT | 44 (+4 undefined) | 14/48 | 91 (4) | 84 (6) | 0.242 | 0.405 | 0.305 |
| Phase 27, all | avg | P | 44 (+4 undefined) | 0/48 | 30 (5) | 30 (5) | 0.054 | 0.405 | 0.305 |
| Phase 27, all | avg | oracle | 48 | 48/48 | 90 (4) | 77 (7) | 0.255 | 0.405 | 0.305 |
| C, all | med | LT | 18 | 0/18 | 17 (11) | 17 (11) | 0.110 | 0.150 | 0.104 |
| C, all | med | P | 18 | 0/18 | 11 (11) | 11 (11) | 0.088 | 0.150 | 0.104 |
| C, all | avg | LT | 18 | 0/18 | 61 (12) | 56 (11) | 0.100 | 0.147 | 0.101 |
| C, all | avg | P | 18 | 0/18 | 56 (12) | 39 (13) | 0.091 | 0.147 | 0.101 |

## 8. Two things a user can see: Hansen's J of the selected form on the estimation half, and constants at the bound

Single split, listed candidates, instrument set "P", robust variance, both functionals pooled. J: two-step GMM on the estimation half, 5% level.

| samples of | condition | intervals | true form | 95% | 90% | median length |
|---|---|---|---|---|---|---|
| A | all | 864 | 634/864 | 86 (2) | 82 (2) | 0.079 |
| A | J does not reject | 770 | 608/770 | 88 (2) | 84 (2) | 0.078 |
| A | J rejects | 94 | 26/94 | 69 (7) | 63 (6) | 0.090 |
| A | no constant at the bound | 864 | 634/864 | 86 (2) | 82 (2) | 0.079 |
| A | J does not reject and no constant at the bound | 770 | 608/770 | 88 (2) | 84 (2) | 0.078 |
| B | all | 206 (+10 undefined) | 0/216 | 49 (5) | 42 (5) | 0.096 |
| B | J does not reject | 92 | 0/92 | 67 (6) | 58 (7) | 0.089 |
| B | J rejects | 114 | 0/114 | 33 (5) | 30 (5) | 0.098 |
| B | no constant at the bound | 184 (+10 undefined) | 0/194 | 46 (6) | 40 (6) | 0.094 |
| B | a constant at the bound | 22 | 0/22 | 73 (7) | 64 (10) | 0.162 |
| B | J does not reject and no constant at the bound | 84 | 0/84 | 65 (6) | 57 (7) | 0.081 |
| Phase 27, π = 0.6 and 0.4 | all | 88 (+8 undefined) | 32/96 | 89 (5) | 88 (6) | 0.267 |
| Phase 27, π = 0.6 and 0.4 | J does not reject | 84 (+4 undefined) | 32/88 | 89 (6) | 88 (6) | 0.270 |
| Phase 27, π = 0.6 and 0.4 | J rejects | 4 (+4 undefined) | 0/8 | 75 | 75 | 0.172 |
| Phase 27, π = 0.6 and 0.4 | no constant at the bound | 84 (+8 undefined) | 32/92 | 88 (6) | 87 (6) | 0.261 |
| Phase 27, π = 0.6 and 0.4 | a constant at the bound | 4 | 0/4 | 100 | 100 | 0.422 |
| Phase 27, π = 0.6 and 0.4 | J does not reject and no constant at the bound | 80 (+4 undefined) | 32/84 | 89 (6) | 88 (7) | 0.267 |
| Phase 27, π = 0.25 and 0.15 | all | 80 (+16 undefined) | 20/96 | 82 (6) | 75 (7) | 0.540 |
| Phase 27, π = 0.25 and 0.15 | J does not reject | 80 (+16 undefined) | 20/96 | 82 (6) | 75 (7) | 0.540 |
| Phase 27, π = 0.25 and 0.15 | no constant at the bound | 80 (+16 undefined) | 20/96 | 82 (6) | 75 (7) | 0.540 |
| Phase 27, π = 0.25 and 0.15 | J does not reject and no constant at the bound | 80 (+16 undefined) | 20/96 | 82 (6) | 75 (7) | 0.540 |
| C | all | 72 | 0/72 | 44 (3) | 40 (3) | 0.148 |
| C | J does not reject | 48 | 0/48 | 46 (5) | 42 (4) | 0.150 |
| C | J rejects | 24 | 0/24 | 42 (5) | 38 (8) | 0.148 |
| C | no constant at the bound | 72 | 0/72 | 44 (3) | 40 (3) | 0.148 |
| C | J does not reject and no constant at the bound | 48 | 0/48 | 46 (5) | 42 (4) | 0.150 |
| all | all | 1310 (+34 undefined) | 686/1344 | 78 (2) | 73 (2) | 0.100 |
| all | J does not reject | 1074 (+20 undefined) | 660/1094 | 84 (2) | 79 (2) | 0.099 |
| all | J rejects | 236 (+4 undefined) | 26/240 | 49 (4) | 44 (4) | 0.105 |
| all | no constant at the bound | 1284 (+34 undefined) | 686/1318 | 78 (2) | 73 (2) | 0.100 |
| all | a constant at the bound | 26 | 0/26 | 77 (7) | 69 (10) | 0.184 |
| all | J does not reject and no constant at the bound | 1062 (+20 undefined) | 660/1082 | 84 (2) | 79 (2) | 0.098 |

The J test of the true form on the estimation half rejects at 5% in 13 of 318 directions (4.1%).

## 9. Coverage of the pseudo-true value where the selected form is not the true form

The pseudo-true constants of the selected form minimise the population criterion of the instrument set (approximated on a noise-free sample of 60,000 draws; `--part pseudo`). Single split.

| samples of | candidates | instruments | functional | intervals | pseudo-true value: 95% robust | 95% standard | the law: 95% robust | median abs(pseudo-true − law) | median length |
|---|---|---|---|---|---|---|---|---|---|
| A | L | P | med | 115 | 94 (2) | 92 (2) | 66 (5) | 0.029 | 0.115 |
| A | L | P | avg | 115 | 94 (2) | 91 (3) | 74 (5) | 0.025 | 0.114 |
| A | L | poly | med | 115 | 97 (2) | 94 (2) | 69 (5) | 0.026 | 0.115 |
| A | L | poly | avg | 115 | 97 (1) | 94 (2) | 78 (5) | 0.025 | 0.115 |
| A | A | P | med | 212 | 92 (2) | 93 (2) | 36 (5) | 0.035 | 0.039 |
| A | A | P | avg | 212 | 89 (3) | 91 (3) | 45 (4) | 0.024 | 0.044 |
| A | A | poly | med | 212 | 92 (2) | 91 (2) | 38 (5) | 0.034 | 0.042 |
| A | A | poly | avg | 212 | 91 (3) | 89 (3) | 45 (4) | 0.024 | 0.045 |
| B | L | P | med | 103 | 89 (3) | 90 (3) | 33 (5) | 0.069 | 0.081 |
| B | L | P | avg | 103 | 89 (3) | 88 (4) | 64 (7) | 0.028 | 0.104 |
| B | L | poly | med | 97 | 91 (3) | 91 (3) | 28 (6) | 0.068 | 0.079 |
| B | L | poly | avg | 97 | 91 (3) | 92 (3) | 63 (8) | 0.027 | 0.100 |
| B | A | P | med | 68 | 99 (1) | 99 (1) | 26 (8) | 0.049 | 0.043 |
| B | A | P | avg | 68 | 94 (3) | 96 (3) | 60 (7) | 0.016 | 0.044 |
| B | A | poly | med | 68 | 100 (0) | 100 (0) | 29 (8) | 0.049 | 0.044 |
| B | A | poly | avg | 68 | 97 (2) | 99 (1) | 65 (7) | 0.017 | 0.048 |
| Phase 27 | L | P | med | 58 | 95 (4) | 95 (4) | 64 (9) | 0.075 | 0.461 |
| Phase 27 | L | P | avg | 58 | 95 (4) | 95 (4) | 95 (4) | 0.019 | 0.454 |
| Phase 27 | L | poly | med | 58 | 100 (0) | 100 (0) | 62 (11) | 0.070 | 0.496 |
| Phase 27 | L | poly | avg | 58 | 98 (2) | 100 (0) | 97 (2) | 0.019 | 0.496 |
| Phase 27 | A | P | med | 80 | 88 (4) | 88 (4) | 34 (9) | 0.094 | 0.074 |
| Phase 27 | A | P | avg | 80 | 89 (4) | 89 (4) | 39 (8) | 0.074 | 0.074 |
| Phase 27 | A | poly | med | 82 | 90 (4) | 88 (4) | 33 (8) | 0.094 | 0.074 |
| Phase 27 | A | poly | avg | 82 | 93 (4) | 90 (4) | 39 (7) | 0.074 | 0.074 |
| C | L | P | med | 36 | 97 (3) | 97 (3) | 17 (10) | 0.328 | 0.150 |
| C | L | P | avg | 36 | 97 (3) | 97 (3) | 72 (6) | 0.044 | 0.147 |
| C | L | poly | med | 36 | 97 (3) | 97 (3) | 19 (10) | 0.293 | 0.151 |
| C | L | poly | avg | 36 | 97 (3) | 97 (3) | 72 (7) | 0.047 | 0.147 |
| C | A | P | med | 28 | 93 (7) | 93 (7) | 14 (13) | 0.299 | 0.081 |
| C | A | P | avg | 28 | 96 (4) | 96 (4) | 39 (6) | 0.029 | 0.086 |
| C | A | poly | med | 29 | 93 (7) | 93 (7) | 14 (13) | 0.274 | 0.088 |
| C | A | poly | avg | 29 | 97 (4) | 97 (4) | 41 (6) | 0.028 | 0.088 |
| all | L | P | med | 312 | 93 (2) | 93 (2) | 49 (4) | 0.056 | 0.133 |
| all | L | P | avg | 312 | 93 (2) | 92 (2) | 74 (3) | 0.028 | 0.132 |
| all | L | poly | med | 306 | 95 (1) | 94 (1) | 49 (4) | 0.056 | 0.137 |
| all | L | poly | avg | 306 | 95 (1) | 95 (1) | 76 (3) | 0.026 | 0.132 |
| all | A | P | med | 388 | 93 (2) | 93 (2) | 32 (3) | 0.050 | 0.056 |
| all | A | P | avg | 388 | 90 (2) | 91 (2) | 46 (3) | 0.026 | 0.057 |
| all | A | poly | med | 391 | 93 (2) | 92 (2) | 34 (3) | 0.051 | 0.056 |
| all | A | poly | avg | 391 | 93 (2) | 92 (2) | 47 (3) | 0.027 | 0.059 |

## 10. A nonparametric benchmark: pairs bootstrap of the control-function spline on the full sample

Group A, n = 2,000, seed index 0, 9 samples; the spline is re-tuned on every resample (60 resamples). Lengths of nominal 95% intervals for the elasticity at the median point and the average elasticity, medians over the regressors and samples of the row. The bootstrap intervals are not known to be valid; the column is a yardstick of length only.

| d | samples | functional | spline: percentile length | spline: 2 × 1.96 × bootstrap sd | spline percentile covers the law | split, listed, single | split, listed, cross-fit | no split, true form |
|---|---|---|---|---|---|---|---|---|
| 1 | 3 | med | 0.133 | 0.128 | 3/3 | 0.120 | 0.085 | 0.077 |
| 1 | 3 | avg | 0.087 | 0.101 | 3/3 | 0.104 | 0.074 | 0.074 |
| 2 | 3 | med | 0.214 | 0.208 | 4/6 | 0.075 | 0.058 | 0.059 |
| 2 | 3 | avg | 0.100 | 0.106 | 6/6 | 0.096 | 0.071 | 0.050 |
| 3 | 3 | med | 0.209 | 0.225 | 5/9 | 0.058 | 0.040 | 0.029 |
| 3 | 3 | avg | 0.106 | 0.113 | 9/9 | 0.123 | 0.082 | 0.078 |

## 11. The variance formulas against the spread of the estimator over new draws

For a fixed form, new samples of n = 1,000 (tag `phase36-verify`; not samples of any evaluation), the functionals at fixed points. sd: the standard deviation of the estimate over the samples; the ratios are the mean standard error over that sd. "Centre": the Monte Carlo mean of the estimates, a stand-in for the pseudo-true value.

| form | instruments (K, p) | samples | functional | law | mean estimate | sd | robust se / sd | standard se / sd | covers the law: robust | standard | covers the centre: robust | standard | J rejects at 5% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d = 1, law power, true form | P (10, 2) | 200 | med | 0.700 | 0.7007 | 0.0073 | 1.01 | 1.00 | 92.5 | 92.5 | 95.5 | 94.0 | 5.0% |
| d = 1, law power, true form | P (10, 2) | 200 | avg | 0.700 | 0.7007 | 0.0073 | 1.01 | 1.00 | 92.5 | 92.5 | 95.5 | 94.0 | 5.0% |
| d = 1, law power, true form | poly (4, 2) | 200 | med | 0.700 | 0.6994 | 0.0079 | 0.98 | 0.98 | 95.0 | 95.0 | 92.5 | 93.5 | – |
| d = 1, law power, true form | poly (4, 2) | 200 | avg | 0.700 | 0.6994 | 0.0079 | 0.98 | 0.98 | 95.0 | 95.0 | 92.5 | 93.5 | – |
| d = 1, law saturation, form a x^b (wrong) | P (10, 2) | 200 | med | 0.492 | 0.3245 | 0.0196 | 0.98 | 1.04 | 0.0 | 0.0 | 94.5 | 95.0 | 95.0% |
| d = 1, law saturation, form a x^b (wrong) | P (10, 2) | 200 | avg | 0.493 | 0.3245 | 0.0196 | 0.98 | 1.04 | 0.0 | 0.0 | 94.5 | 95.0 | 95.0% |
| d = 1, law saturation, form a x^b (wrong) | poly (4, 2) | 200 | med | 0.492 | 0.3236 | 0.0196 | 0.99 | 1.04 | 0.0 | 0.0 | 94.0 | 95.5 | – |
| d = 1, law saturation, form a x^b (wrong) | poly (4, 2) | 200 | avg | 0.493 | 0.3236 | 0.0196 | 0.99 | 1.04 | 0.0 | 0.0 | 94.0 | 95.5 | – |
| d = 2, law ces, true form | P (16, 5) | 200 | med | 0.480 | 0.4797 | 0.0311 | 1.07 | 1.05 | 96.5 | 96.5 | 96.5 | 96.5 | 2.5% |
| d = 2, law ces, true form | P (16, 5) | 200 | avg | 0.472 | 0.4718 | 0.0261 | 1.08 | 1.06 | 97.0 | 96.0 | 97.0 | 96.0 | 2.5% |
| d = 2, law ces, true form | poly (10, 5) | 200 | med | 0.480 | 0.4792 | 0.0326 | 1.06 | 1.06 | 96.5 | 97.0 | 97.0 | 96.5 | – |
| d = 2, law ces, true form | poly (10, 5) | 200 | avg | 0.472 | 0.4711 | 0.0272 | 1.07 | 1.07 | 97.0 | 96.5 | 97.0 | 96.5 | – |
| d = 2, law ces, form Cobb-Douglas (wrong) | P (16, 3) | 200 | med | 0.480 | 0.4995 | 0.0476 | 0.78 | 0.55 | 85.0 | 69.5 | 86.5 | 74.0 | 60.0% |
| d = 2, law ces, form Cobb-Douglas (wrong) | P (16, 3) | 200 | avg | 0.472 | 0.4995 | 0.0476 | 0.78 | 0.55 | 79.0 | 65.5 | 86.5 | 74.0 | 60.0% |
| d = 2, law ces, form Cobb-Douglas (wrong) | poly (6, 3) | 200 | med | 0.480 | 0.4952 | 0.0367 | 0.86 | 0.69 | 87.0 | 78.5 | 89.5 | 82.5 | – |
| d = 2, law ces, form Cobb-Douglas (wrong) | poly (6, 3) | 200 | avg | 0.472 | 0.4952 | 0.0367 | 0.86 | 0.69 | 83.0 | 74.0 | 89.5 | 82.5 | – |
| d = 3, law cobb_douglas, true form | P (26, 4) | 200 | med | 0.300 | 0.3005 | 0.0100 | 0.95 | 0.92 | 93.0 | 91.5 | 92.5 | 92.5 | 4.5% |
| d = 3, law cobb_douglas, true form | P (26, 4) | 200 | avg | 0.300 | 0.3005 | 0.0100 | 0.95 | 0.92 | 93.0 | 91.5 | 92.5 | 92.5 | 4.5% |
| d = 3, law cobb_douglas, true form | poly (10, 4) | 200 | med | 0.300 | 0.2989 | 0.0107 | 0.97 | 0.97 | 94.0 | 93.5 | 94.0 | 93.5 | – |
| d = 3, law cobb_douglas, true form | poly (10, 4) | 200 | avg | 0.300 | 0.2989 | 0.0107 | 0.97 | 0.97 | 94.0 | 93.5 | 94.0 | 93.5 | – |

## 12. Selections, failures and time

Undefined intervals (directions): A / P / a law in levels not positive at a point: 10; A / P / derivatives not finite: 2; A / poly / a law in levels not positive at a point: 9; A / poly / derivatives not finite: 1; L / P / a law in levels not positive at a point: 6; L / P / derivatives not finite: 1; L / P / no finite fit: 1; L / poly / a law in levels not positive at a point: 6; L / poly / derivatives not finite: 1; L / poly / no finite fit: 1; oracle / no selection: 18.

Worker-seconds per sample: median 74, total 4.10 worker-hours over 168 samples; by d: d = 1: median 44 s, d = 2: median 74 s, d = 3: median 138 s.

