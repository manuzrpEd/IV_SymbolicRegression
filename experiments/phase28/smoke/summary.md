# Phase 28: Engel curves with two regressors on ENIGH 2022 — SMOKE TEST on a seeded subsample of 3,000 households: a test of the code, not evidence

Written by `experiments/phase28_enigh2.py --part report` from 3 run records and 2 analysis records (shares: food_home). The specification is the docstring of the script. Model: budget share w = f(x0, x1) + u, x0 = per-capita quarterly monetary expenditure in hundreds of pesos (endogenous), x1 = household size (exogenous); instruments: log per-capita wages and salaries and log household size; every moment variance clustered by primary sampling unit. Elasticity: 1 + (dw/dlog x0)/w, the expenditure elasticity at fixed household size; dw/dlog x1: the effect of household size at fixed per-capita expenditure.

## 0. Samples

| Share | Sample | Households | Sampling units | K | First step (J, q) | Median point (x0, x1) | Interior households |
|---|---|---|---|---|---|---|---|
| food_home | full | 3,000 | 2,443 | 20 | (4, 0) | (96.33, 4) | 2,674 |
| food_home | half1 | 1,506 | 1,221 | 18 | (6, 2) | – | – |
| food_home | half2 | 1,494 | 1,222 | 17 | (4, 0) | – | – |

## 1. The procedure P on the whole sample

| Share | Selected formula (sources) | p | nodes | S (5% critical value) | Verdict | Candidates (finite) | Forms not rejected | Farthest not rejected (sd) | First-stage R² of log x0 |
|---|---|---|---|---|---|---|---|---|---|
| food_home | `-0.177*log(x0) - 0.08979*log(x1) + 1.274` (T) | 3 | 10 | 22.8 (31.4) | identified | 75 (75) | 40 | 0.128 | 0.482 |

"Forms not rejected" counts the selected form when its S test does not reject it. Each form at the constants that minimise its S statistic, with its S, its distance from the selected formula (sd of the selected function) and, at the median point, the share, the elasticity and dw/dlog x1:

- food_home:
  - `-0.1785*log(x0) - 0.09047*log(x1) + 1.281` (S 22.8, the selected form; w 0.3406, elasticity 0.476, dw/dlog x1 -0.0905)
  - `exp(-0.1644*x0**0.4427 + x1**(-1.395))` (S 27.7, 0.072 sd away; w 0.3338, elasticity 0.450, dw/dlog x1 -0.0673)
  - `exp(x1**(-0.512) - 0.2591*(x0 + 10.0)**0.3876)` (S 26.6, 0.070 sd away; w 0.3363, elasticity 0.445, dw/dlog x1 -0.0847)
  - `exp(-1/x0**0.5224 - 0.2363*x0**0.4037 + x1**(-0.4975))` (S 26.3, 0.073 sd away; w 0.3380, elasticity 0.445, dw/dlog x1 -0.0844)
  - `0.2142**x1 + 10.0/(x0 + 5.596*x1)**0.7166` (S 31.3, 0.128 sd away; w 0.3282, elasticity 0.422, dw/dlog x1 -0.0570)
  - `0.2147**x1 + 10.0/(x0 + 5.505*x1 + 0.6551)**0.7162` (S 31.3, 0.126 sd away; w 0.3283, elasticity 0.424, dw/dlog x1 -0.0563)
  - `(0.3121*exp(-0.542*x1) + 0.5691*exp(-0.007427*x0))**0.9166` (S 19.5, 0.093 sd away; w 0.3458, elasticity 0.419, dw/dlog x1 -0.0781)
  - `-0.09236*log(x1) + 0.1917 + 0.5869*exp(-0.00757*x0)` (S 21.7, 0.094 sd away; w 0.3467, elasticity 0.405, dw/dlog x1 -0.0924)
  - `3.005/(x0 + 10.0)**0.1145 - 0.09085*log(x1) - 1.295` (S 22.0, 0.017 sd away; w 0.3404, elasticity 0.463, dw/dlog x1 -0.0908)
  - `3.315/(x0 + 10.0)**0.09358 - 0.0554*log(x1 - 1.18) - 1.745` (S 20.7, 0.027 sd away; w 0.3396, elasticity 0.465, dw/dlog x1 -0.0786)
  - `-0.54*x1/(x1 + 0.8952) + 3.48/(x0 + 10.0)**0.08576 - 1.551` (S 21.1, 0.025 sd away; w 0.3395, elasticity 0.466, dw/dlog x1 -0.0807)
  - `3.526/(x0 + 10.0)**0.08374 - 2.094 + 0.2786*exp(-0.4398*x1)` (S 21.7, 0.021 sd away; w 0.3393, elasticity 0.467, dw/dlog x1 -0.0844)
  - `0.3173/x1**0.5381 + 3.285/(x0 + 10.0)**0.09514 - 1.919` (S 21.0, 0.024 sd away; w 0.3394, elasticity 0.465, dw/dlog x1 -0.0810)
  - `3.316/(x0 + 10.0)**0.09355 + 8.255/(x1 - 1.167)**0.00679 - 10.0` (S 20.7, 0.027 sd away; w 0.3396, elasticity 0.465, dw/dlog x1 -0.0786)
  - `-0.02646*x1 + 2.578/(x0 - 5.592)**0.1068 - 1.15` (S 28.8, 0.071 sd away; w 0.3366, elasticity 0.463, dw/dlog x1 -0.1058)
  - `10.0/x0**0.01961 - 0.09078*log(x1) - 8.678` (S 22.8, 0.010 sd away; w 0.3398, elasticity 0.472, dw/dlog x1 -0.0908)
  - `10.0/x0**0.01957 - 0.4834*x1/(x1 + 1.117) - 8.429` (S 22.2, 0.023 sd away; w 0.3381, elasticity 0.471, dw/dlog x1 -0.0825)
  - `10.0/x0**0.01959 - 0.0585*log(x1 - 1.087) - 8.743` (S 21.8, 0.025 sd away; w 0.3384, elasticity 0.471, dw/dlog x1 -0.0803)
  - `10.0/x0**0.01958 + 1.263/(x1 - 0.9864)**0.05073 - 10.0` (S 21.8, 0.025 sd away; w 0.3384, elasticity 0.471, dw/dlog x1 -0.0804)
  - `10.0/x0**0.01958 + 0.3433/x1**0.4497 - 8.99` (S 22.0, 0.021 sd away; w 0.3383, elasticity 0.471, dw/dlog x1 -0.0828)
  - `10.0/x0**0.01956 - 8.86 + 0.271*exp(-0.4074*x1)` (S 22.7, 0.019 sd away; w 0.3380, elasticity 0.471, dw/dlog x1 -0.0866)
  - `4.105/x0**0.0567 - 0.02478*x1 - 2.727` (S 30.4, 0.047 sd away; w 0.3426, elasticity 0.476, dw/dlog x1 -0.0991)
  - `-0.1785*log(x0) - 0.09047*log(x1) + 1.281` (S 22.8, 0.007 sd away; w 0.3406, elasticity 0.476, dw/dlog x1 -0.0905)
  - `-0.1783*log(x0) - 0.05715*log(x1 - 1.124) + 1.214` (S 21.6, 0.023 sd away; w 0.3391, elasticity 0.474, dw/dlog x1 -0.0795)
  - `0.3321/x1**0.4802 - 0.1783*log(x0) + 0.9826` (S 21.9, 0.020 sd away; w 0.3390, elasticity 0.474, dw/dlog x1 -0.0820)
  - `-0.09006*log(x1) - 0.1834*log(x0 + 2.693) + 1.309` (S 22.7, 0.011 sd away; w 0.3418, elasticity 0.478, dw/dlog x1 -0.0901)
  - `-0.1905*log(x0 + 6.812) - 0.05218*log(x1 - 1.262) + 1.277` (S 21.2, 0.033 sd away; w 0.3416, elasticity 0.479, dw/dlog x1 -0.0762)
  - `-0.1365*(x1 - 1.606)**0.273 - 0.1782*log(x0) + 1.327` (S 21.5, 0.023 sd away; w 0.3396, elasticity 0.475, dw/dlog x1 -0.0790)
  - `0.3012/x1**0.6092 - 0.1901*log(x0 + 6.616) + 1.093` (S 21.5, 0.031 sd away; w 0.3413, elasticity 0.479, dw/dlog x1 -0.0789)
  - `-0.4958*x1/(x1 + 1.054) - 0.1782*log(x0) + 1.545` (S 22.0, 0.020 sd away; w 0.3388, elasticity 0.474, dw/dlog x1 -0.0818)
  - `10.0/(x1 - 1.253)**0.005264 - 0.1905*log(x0 + 6.816) - 8.722` (S 21.2, 0.033 sd away; w 0.3416, elasticity 0.479, dw/dlog x1 -0.0762)
  - `-0.627*x1/(x1 + 0.6857) - 0.1906*log(x0 + 6.946) + 1.76` (S 21.6, 0.032 sd away; w 0.3412, elasticity 0.479, dw/dlog x1 -0.0783)
  - `-0.1781*log(x0) + 1.101 + 0.2727*exp(-0.4176*x1)` (S 22.6, 0.016 sd away; w 0.3387, elasticity 0.474, dw/dlog x1 -0.0857)
  - `-0.1684*log(x0 - 5.609) + 1.011 + 0.2624*exp(-0.2807*x1)` (S 21.3, 0.025 sd away; w 0.3369, elasticity 0.469, dw/dlog x1 -0.0958)
  - `-0.0261*x1 - 0.1655*log(x0 - 5.609) + 1.191` (S 25.6, 0.043 sd away; w 0.3408, elasticity 0.485, dw/dlog x1 -0.1044)
  - `-0.02438*x1 - 0.1772*log(x0) + 1.252` (S 30.7, 0.044 sd away; w 0.3449, elasticity 0.486, dw/dlog x1 -0.0975)
  - `10.0/x0**0.01961 - 10.0*x1**0.008978 + 1.322` (S 22.8, 0.010 sd away; w 0.3398, elasticity 0.473, dw/dlog x1 -0.0909)
  - `-0.001573*log(x0)**2 - 0.1632*log(x0) + 0.01989*log(x1)**2 - 0.138*log(x1) + 1.271` (S 22.0, 0.018 sd away; w 0.3398, elasticity 0.477, dw/dlog x1 -0.0828)
  - `-0.008621*log(x0)*log(x1) - 0.1677*log(x0) - 0.04982*log(x1) + 1.23` (S 22.5, 0.015 sd away; w 0.3401, elasticity 0.472, dw/dlog x1 -0.0892)
  - `-0.001836*log(x0)**2 - 0.001166*log(x0)*log(x1) - 0.1592*log(x0) + 0.01914*log(x1)**2 - 0.1306*log(x1) + 1.257` (S 22.0, 0.018 sd away; w 0.3399, elasticity 0.478, dw/dlog x1 -0.0829)

Arms (selection only; their candidates are refitted once, with P's):

| Share | T: templates | LT: library + templates | ST: searches + templates |
|---|---|---|---|
| food_home | `-0.177*log(x0) - 0.08979*log(x1) + 1.274` (T) | `-0.177*log(x0) - 0.08979*log(x1) + 1.274` (T) | `-0.177*log(x0) - 0.08979*log(x1) + 1.274` (T) |

Details: the AR intervals of the selected formula's constants and the first reasons of the report; the reduced-form check (recorded only: its residual spline for household size is built on rounding noise).

- **food_home**: AR intervals [1.17, 1.39]; [-0.198, -0.16]; [-0.118, -0.0637]; check deviation 0.072; 0 reasons.

## 2. Functionals at the median point

"P: forms not rejected": minimum to maximum over the forms the report does not reject, each at its S minimizer.

| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |
|---|---|---|---|---|---|
| food_home | P: library + 3 searches on the first step + templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | P: forms not rejected (40) | 0.3282 to 0.3467 | -0.2064 to -0.1757 | 0.405 to 0.486 | -0.1058 to -0.0563 |
| food_home | T: templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | LT: library + templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | ST: 3 searches + templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | tensor sieve (CV) | 0.3434 | -0.2025 | 0.410 | -0.0722 |
| food_home | penalized P-spline sieve | 0.3407 | -0.1739 | 0.490 | -0.0890 |
| food_home | kernel IV (tuned) | 0.3445 | -0.1502 | 0.564 | -0.0547 |
| food_home | RKHS minimax | 0.3365 | -0.2232 | 0.337 | -0.0680 |
| food_home | control-function spline (P's first step) | 0.3385 | -0.1966 | 0.419 | -0.0801 |
| food_home | Working-Leser + size shift (2SLS) | 0.3407 | -0.1739 | 0.490 | -0.0890 |
| food_home | quadratic in logs (2SLS translog) | 0.3402 | -0.1726 | 0.493 | -0.0822 |

## 3. Functionals averaged over the interior points

Means over the households whose two regressors are both between their 5th and 95th percentiles; the elasticity's mean leaves out the points where the fitted share is not above 5% of the share's sd (their percentage in brackets).

| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |
|---|---|---|---|---|---|
| food_home | P: library + 3 searches on the first step + templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | T: templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | LT: library + templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | ST: 3 searches + templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | tensor sieve (CV) | 0.3513 | -0.1865 | 0.417 | -0.0876 |
| food_home | penalized P-spline sieve | 0.3498 | -0.1739 | 0.467 | -0.0890 |
| food_home | kernel IV (tuned) | 0.3496 | -0.1363 | 0.595 | -0.0504 |
| food_home | RKHS minimax | 0.3510 | -0.1934 | 0.411 | -0.0932 |
| food_home | control-function spline (P's first step) | 0.3492 | -0.1879 | 0.421 | -0.0946 |
| food_home | Working-Leser + size shift (2SLS) | 0.3498 | -0.1739 | 0.467 | -0.0890 |
| food_home | quadratic in logs (2SLS translog) | 0.3500 | -0.1733 | 0.468 | -0.0872 |

## 4. Hold-out: each estimator fitted on one half of the sampling units, tested on the other

Anderson–Rubin statistic of the estimator's moment conditions on the other half, clustered by sampling unit; **bold** when above the 5% critical value of chi-squared with that half's K. P and the arms: the selected formula of the run on the fitting half, with its constants from there.

### food_home

half1 → half2: fitted on 1,506 households (1,221 units), tested on 1,494 (1,222 units), K = 17, critical value 27.6. half2 → half1: K = 18, critical value 28.9.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | 27.4 | **36.4** |
| T: templates | 27.4 | **33.3** |
| LT: library + templates | 27.4 | **38.2** |
| ST: 3 searches + templates | 27.4 | **36.4** |
| tensor sieve (CV) | **31.3** | **31.5** |
| penalized P-spline sieve | **29.5** | 23.3 |
| kernel IV (tuned) | **61.5** | **33.7** |
| RKHS minimax | **28.1** | 21.5 |
| control-function spline (P's first step) | **34.4** | 27.5 |
| Working-Leser + size shift (2SLS) | **29.1** | 17.0 |
| quadratic in logs (2SLS translog) | **32.5** | 27.1 |

Selected by P on half1: `-0.167*log(x0) - 0.0865*log(x1) + 1.221` (lib); on half2: `exp(2*x1 + Max(x0**0.6831, x1))**(-0.03379)` (c1).

## 5. Worker-seconds

Run units: the whole run, and its parts (pilot weight, first step, library, each search — `*` marks the first search of a worker process, which includes Julia's compilation —, the refits of all candidates, the report and the check). Analysis units: the whole unit and each baseline fit (for the hold-out, the sum of the two halves).

| Share | Sample | Run | Pilot | First step | Library | Searches | Refits (candidates) | Report | Check |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 723 | 0.2 | 0.7 | 36 | 222*, 51, 61 | 126 (75) | 223.3 | 0.0 |
| food_home | half1 | 377 | 0.2 | 0.8 | 60 | 101, 66, 89 | 59 (75) | – | – |
| food_home | half2 | 397 | 0.2 | 1.0 | 58 | 86, 90, 63 | 98 (76) | – | – |

| Share | Analysis unit | Seconds | sieve_tensor | pen | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 15 | 0.8 | 2.6 | 2.8 | 2.6 | 1.0 | 0.0 | 0.0 |
| food_home | holdout | 14 | 1.0 | 4.0 | 3.4 | 3.6 | 1.6 | 0.0 | 0.0 |

## 6. Failures

- run records with an error: 0 of 3; units never run successfully: 0
- analysis records with an exception: 0 of 2
- estimators that raised: none
- identification reports that raised: none

