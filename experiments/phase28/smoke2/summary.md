# Phase 28: Engel curves with two regressors on ENIGH 2022 — SMOKE TEST on a seeded subsample of 3,000 households: a test of the code, not evidence

Written by `experiments/phase28_enigh2.py --part report` from 3 run records and 2 analysis records (shares: food_home). The specification is the docstring of the script. Model: budget share w = f(x0, x1) + u, x0 = per-capita quarterly monetary expenditure in tens of thousands of pesos (endogenous), x1 = household size (exogenous); instruments: log per-capita wages and salaries and log household size; every moment variance clustered by primary sampling unit. Elasticity: 1 + (dw/dlog x0)/w, the expenditure elasticity at fixed household size; dw/dlog x1: the effect of household size at fixed per-capita expenditure.

## 0. Samples

| Share | Sample | Households | Sampling units | K | First step (J, q) | Median point (x0, x1) | Interior households |
|---|---|---|---|---|---|---|---|
| food_home | full | 3,000 | 2,443 | 20 | (4, 0) | (0.9633, 4) | 2,674 |
| food_home | half1 | 1,506 | 1,221 | 18 | (6, 2) | – | – |
| food_home | half2 | 1,494 | 1,222 | 17 | (4, 0) | – | – |

## 1. The procedure P on the whole sample

| Share | Selected formula (sources) | p | nodes | S (5% critical value) | Verdict | Candidates (finite) | Forms not rejected | Distinct functions in the set | Farthest not rejected (sd) | First-stage R² of log x0 |
|---|---|---|---|---|---|---|---|---|---|---|
| food_home | `1/(x1**0.4343*(x0 + x1**(-0.2851)))` (c1) | 2 | 11 | 27.5 (31.4) | identified | 79 (79) | 55 | 31 | 0.109 | 0.482 |

"Forms not rejected" counts the selected form when its S test does not reject it. "Distinct functions in the set" merges forms greedily: in increasing order of S, a form is counted unless its fit is within 0.01 of a form already counted (root mean square of the difference over the sample, in sd of the share). The forms, in increasing order of S, each at the constants that minimise its S statistic, with its S, its distance from the selected formula (the identification report's: sd of the selected function, the 5% largest differences left out), at the median point the share, the elasticity and dw/dlog x1, and, for a merged form, the counted form it is merged into:

- food_home:
  - [1] `0.8018/Max(1.556, log((x1 + 1.017)**x0) + 0.844)` (S 18.1, 0.083 sd away; w 0.3344, elasticity 0.352, dw/dlog x1 -0.1071)
  - [2] `6.788/(x0 + 2.826)**2.221 - 0.04951*log(x1 - 1.378) + 0.0389` (S 18.2, 0.088 sd away; w 0.3433, elasticity 0.421, dw/dlog x1 -0.0755)
  - [3] `6.873/(x0 + 2.835)**2.227 + 9.458/(x1 - 1.369)**0.005278 - 9.418` (S 18.2, 0.088 sd away; w 0.3433, elasticity 0.421, dw/dlog x1 -0.0755; the same function as [2], 0.0001 sd of the share away)
  - [4] `-0.7885*x0/(x0 + 1.21) - 0.05093*log(x1 - 1.331) + 0.7415` (S 18.4, 0.082 sd away; w 0.3420, elasticity 0.431, dw/dlog x1 -0.0763)
  - [5] `-0.7884*x0/(x0 + 1.21) + 10.0/(x1 - 1.323)**0.005135 - 9.258` (S 18.4, 0.082 sd away; w 0.3420, elasticity 0.431, dw/dlog x1 -0.0763; the same function as [4], 0.0000 sd of the share away)
  - [6] `0.2941/x1**0.7568 + 8.197/(x0 + 2.951)**2.312 - 0.1094` (S 18.5, 0.087 sd away; w 0.3430, elasticity 0.420, dw/dlog x1 -0.0780; the same function as [2], 0.0041 sd of the share away)
  - [7] `-1.007*x1/(x1 + 0.3659) + 10.0/(x0 + 3.085)**2.402 + 0.9178` (S 18.6, 0.088 sd away; w 0.3430, elasticity 0.421, dw/dlog x1 -0.0773; the same function as [2], 0.0047 sd of the share away)
  - [8] `0.5267*0.4287**x0 + 10.0*0.9988**x0 - 9.95 + 0.2895/x1` (S 18.6, 0.094 sd away; w 0.3432, elasticity 0.412, dw/dlog x1 -0.0724)
  - [9] `-0.7881*x0/(x0 + 1.208) + 0.2975/x1**0.6927 + 0.5775` (S 18.7, 0.081 sd away; w 0.3417, elasticity 0.431, dw/dlog x1 -0.0789; the same function as [4], 0.0039 sd of the share away)
  - [10] `-0.7878*x0/(x0 + 1.215) - 0.792*x1/(x1 + 0.5008) + 1.394` (S 18.8, 0.082 sd away; w 0.3416, elasticity 0.431, dw/dlog x1 -0.0783; the same function as [4], 0.0043 sd of the share away)
  - [11] `0.2913/x1**0.8575 - 0.0372 + 0.5844*exp(-0.7127*x0)` (S 19.0, 0.104 sd away; w 0.3457, elasticity 0.416, dw/dlog x1 -0.0761)
  - [12] `10.0/(x0 + 3.087)**2.402 - 0.04441 + 0.3085*exp(-0.5134*x1)` (S 19.2, 0.087 sd away; w 0.3426, elasticity 0.421, dw/dlog x1 -0.0813; the same function as [2], 0.0098 sd of the share away)
  - [13] `-0.7871*x0/(x0 + 1.214) + 0.6475 + 0.2987*exp(-0.4908*x1)` (S 19.4, 0.081 sd away; w 0.3412, elasticity 0.431, dw/dlog x1 -0.0823; the same function as [4], 0.0093 sd of the share away)
  - [14] `0.5791*0.4837**x0 + 0.2951*(1/x1)**1.186` (S 19.4, 0.106 sd away; w 0.3447, elasticity 0.416, dw/dlog x1 -0.0676)
  - [15] `(0.3121*exp(-0.542*x1) + 0.5691*exp(-0.7427*x0))**0.9166` (S 19.5, 0.109 sd away; w 0.3458, elasticity 0.419, dw/dlog x1 -0.0781; the same function as [11], 0.0094 sd of the share away)
  - [16] `0.8671/(Max(0.3856*log(x1), log((x1 + 1.166)**x0)) + 1.011)` (S 19.5, 0.044 sd away; w 0.3344, elasticity 0.390, dw/dlog x1 -0.0962)
  - [17] `(10.0/(x0 + 3.249)**2.274 + 10.0/(x1 + 3.095)**2.701)**1.279` (S 19.6, 0.073 sd away; w 0.3405, elasticity 0.413, dw/dlog x1 -0.0775)
  - [18] `(10.0/(x0 + 3.181)**2.319 + 0.3246*exp(-0.5439*x1))**1.197` (S 19.8, 0.075 sd away; w 0.3405, elasticity 0.413, dw/dlog x1 -0.0804; the same function as [17], 0.0049 sd of the share away)
  - [19] `(-0.8141*x0/(x0 + 1.548) + 0.6833*x1/(x1 - 0.3332))**1.288` (S 19.9, 0.083 sd away; w 0.3404, elasticity 0.428, dw/dlog x1 -0.0686)
  - [20] `0.5754*0.4628**x0 + 0.279/x1` (S 19.9, 0.097 sd away; w 0.3437, elasticity 0.408, dw/dlog x1 -0.0697)
  - [21] `0.5754*0.4628**x0 + 0.279/x1` (S 19.9, 0.097 sd away; w 0.3437, elasticity 0.408, dw/dlog x1 -0.0697; the same function as [20], 0.0000 sd of the share away)
  - [22] `(-0.7914*x0/(x0 + 1.098) + 0.8673/x1**0.1209)**1.065` (S 20.4, 0.059 sd away; w 0.3407, elasticity 0.423, dw/dlog x1 -0.0884)
  - [23] `1.051/(x0 + 1.316)**1.176 - 0.09208*log(x1) + 0.07144` (S 20.5, 0.065 sd away; w 0.3425, elasticity 0.421, dw/dlog x1 -0.0921)
  - [24] `-0.7914*x0/(x0 + 1.104) - 0.09197*log(x1) + 0.8385` (S 20.5, 0.064 sd away; w 0.3423, elasticity 0.425, dw/dlog x1 -0.0920; the same function as [23], 0.0042 sd of the share away)
  - [25] `-0.1905*log(x0 + 0.06812) - 0.05218*log(x1 - 1.262) + 0.4001` (S 21.2, 0.094 sd away; w 0.3416, elasticity 0.479, dw/dlog x1 -0.0762)
  - [26] `-0.04379*(x1 - 2.0)**0.5941 - 0.1782*log(x0) + 0.3997` (S 21.2, 0.082 sd away; w 0.3403, elasticity 0.476, dw/dlog x1 -0.0785)
  - [27] `-0.1783*log(x0) - 0.05715*log(x1 - 1.124) + 0.3928` (S 21.6, 0.083 sd away; w 0.3391, elasticity 0.474, dw/dlog x1 -0.0795; the same function as [26], 0.0082 sd of the share away)
  - [28] `-0.09236*log(x1) + 0.1917 + 0.5869*exp(-0.757*x0)` (S 21.7, 0.090 sd away; w 0.3467, elasticity 0.405, dw/dlog x1 -0.0924)
  - [29] `10.0/x0**0.01789 - 0.05837*log(x1 - 1.09) - 9.606` (S 21.8, 0.080 sd away; w 0.3385, elasticity 0.471, dw/dlog x1 -0.0802)
  - [30] `8.939/x0**0.02002 + 1.461/(x1 - 1.0)**0.04329 - 10.0` (S 21.8, 0.080 sd away; w 0.3384, elasticity 0.471, dw/dlog x1 -0.0804; the same function as [29], 0.0009 sd of the share away)
  - [31] `-9.827*x0**0.01807 + 0.3231/x1**0.5089 + 10.0` (S 21.9, 0.085 sd away; w 0.3397, elasticity 0.477, dw/dlog x1 -0.0812)
  - [32] `0.3321/x1**0.4802 - 0.1783*log(x0) + 0.1617` (S 21.9, 0.082 sd away; w 0.3390, elasticity 0.474, dw/dlog x1 -0.0820; the same function as [31], 0.0074 sd of the share away)
  - [33] `-0.001836*log(x0)**2 - 0.001166*log(x0)*log(x1) - 0.1761*log(x0) + 0.01914*log(x1)**2 - 0.136*log(x1) + 0.485` (S 22.0, 0.085 sd away; w 0.3399, elasticity 0.478, dw/dlog x1 -0.0829; the same function as [31], 0.0024 sd of the share away)
  - [34] `-0.001573*log(x0)**2 - 0.1777*log(x0) + 0.01989*log(x1)**2 - 0.138*log(x1) + 0.4862` (S 22.0, 0.084 sd away; w 0.3398, elasticity 0.477, dw/dlog x1 -0.0828; the same function as [31], 0.0020 sd of the share away)
  - [35] `10.0/x0**0.01789 + 0.3423/x1**0.4523 - 9.851` (S 22.0, 0.079 sd away; w 0.3384, elasticity 0.471, dw/dlog x1 -0.0827; the same function as [29], 0.0031 sd of the share away)
  - [36] `10.0/x0**0.01788 - 0.4786*x1/(x1 + 1.14) - 9.296` (S 22.1, 0.080 sd away; w 0.3382, elasticity 0.471, dw/dlog x1 -0.0826; the same function as [29], 0.0037 sd of the share away)
  - [37] `-0.008621*log(x0)*log(x1) - 0.1677*log(x0) - 0.08952*log(x1) + 0.4574` (S 22.5, 0.079 sd away; w 0.3401, elasticity 0.472, dw/dlog x1 -0.0892)
  - [38] `10.0/x0**0.01787 - 9.722 + 0.2711*exp(-0.4083*x1)` (S 22.7, 0.079 sd away; w 0.3381, elasticity 0.471, dw/dlog x1 -0.0865; the same function as [29], 0.0080 sd of the share away)
  - [39] `-0.09006*log(x1) - 0.1834*log(x0 + 0.02693) + 0.4648` (S 22.7, 0.078 sd away; w 0.3418, elasticity 0.478, dw/dlog x1 -0.0901)
  - [40] `-0.1785*log(x0) - 0.09047*log(x1) + 0.4594` (S 22.8, 0.075 sd away; w 0.3406, elasticity 0.476, dw/dlog x1 -0.0905)
  - [41] `-0.1785*log(x0) - 0.09047*log(x1) + 0.4594` (S 22.8, 0.075 sd away; w 0.3406, elasticity 0.476, dw/dlog x1 -0.0905; the same function as [40], 0.0000 sd of the share away)
  - [42] `10.0/x0**0.01791 - 0.09075*log(x1) - 9.541` (S 22.8, 0.072 sd away; w 0.3399, elasticity 0.473, dw/dlog x1 -0.0908; the same function as [40], 0.0075 sd of the share away)
  - [43] `(0.4658 + 0.5032/x1)/Max(x0*log(x1), x0 + 0.7839)` (S 23.7, 0.055 sd away; w 0.3386, elasticity 0.449, dw/dlog x1 -0.0720)
  - [44] `1.205/(x0*(log(x1) + 0.804) + 1.506)` (S 24.1, 0.044 sd away; w 0.3333, elasticity 0.417, dw/dlog x1 -0.0888)
  - [45] `0.8933/(x0*log(x1 + 1.064) + 1.114)` (S 24.5, 0.037 sd away; w 0.3338, elasticity 0.416, dw/dlog x1 -0.0949; the same function as [44], 0.0079 sd of the share away)
  - [46] `0.8933/(log((x1 + 1.064)**x0) + 1.114)` (S 24.5, 0.037 sd away; w 0.3338, elasticity 0.416, dw/dlog x1 -0.0949; the same function as [44], 0.0079 sd of the share away)
  - [47] `0.9473/((x0 + 1.137)**1.234*(x1 - 1.568)**0.1266)` (S 24.6, 0.064 sd away; w 0.3386, elasticity 0.434, dw/dlog x1 -0.0705)
  - [48] `0.777*x1/((x0 + 1.238)**1.284*(x1 - 0.6656))` (S 25.1, 0.071 sd away; w 0.3384, elasticity 0.438, dw/dlog x1 -0.0676)
  - [49] `(0.4338 + 0.532/x1)/(x0 + 0.7283)` (S 25.9, 0.042 sd away; w 0.3350, elasticity 0.431, dw/dlog x1 -0.0786)
  - [50] `1/(x1**0.4388*(x0 + x1**(-0.2947)))` (S 27.5, the selected form; w 0.3344, elasticity 0.408, dw/dlog x1 -0.1065)
  - [51] `(-0.7841*x0/(x0 + 0.7929) + 0.8401*exp(-0.03292*x1))**0.9064` (S 28.0, 0.061 sd away; w 0.3422, elasticity 0.425, dw/dlog x1 -0.0982)
  - [52] `0.9062/(x1**0.2663*(x0 + 0.8232)**1.061)` (S 28.7, 0.047 sd away; w 0.3385, elasticity 0.428, dw/dlog x1 -0.0901)
  - [53] `-0.02478*x1 + 0.6495/(x0 + 0.4649)**0.5299 - 0.09493` (S 29.7, 0.065 sd away; w 0.3436, elasticity 0.441, dw/dlog x1 -0.0991)
  - [54] `-0.7922*x0/(x0 + 0.9696) - 0.02483*x1 + 0.8385` (S 29.9, 0.069 sd away; w 0.3443, elasticity 0.425, dw/dlog x1 -0.0993)
  - [55] `3.162/x0**0.0567 - 0.02478*x1 - 2.727` (S 30.4, 0.073 sd away; w 0.3426, elasticity 0.476, dw/dlog x1 -0.0991)

Arms (selection only; their candidates are refitted once, with P's):

| Share | T: templates | LT: library + templates | ST: searches + templates |
|---|---|---|---|
| food_home | `-0.177*log(x0) - 0.08979*log(x1) + 0.4584` (T) | `-0.177*log(x0) - 0.08979*log(x1) + 0.4584` (lib) | `1/(x1**0.4343*(x0 + x1**(-0.2851)))` (c1) |

Details: the constants at the bound |c| = 10 (a refitted candidate with one of its constants from the refit at the bound; a form not rejected with one at its S minimizer); the AR intervals of the selected formula's constants and the first reasons of the report; the reduced-form check (recorded only: its residual spline for household size is built on rounding noise).

- **food_home**: constants at the bound: 8 of 79 refitted candidates, 13 of 55 forms not rejected; AR intervals [-0.505, -0.373]; [-0.436, -0.165]; check deviation 0.017; 0 reasons.

## 2. Functionals at the median point

"P: forms not rejected": minimum to maximum over the forms the report does not reject, each at its S minimizer.

| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |
|---|---|---|---|---|---|
| food_home | P: library + 3 searches on the first step + templates | 0.3346 | -0.1969 | 0.411 | -0.1061 |
| food_home | P: forms not rejected (55 forms, 31 distinct functions) | 0.3333 to 0.3467 | -0.2167 to -0.1775 | 0.352 to 0.479 | -0.1071 to -0.0676 |
| food_home | T: templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | LT: library + templates | 0.3406 | -0.1770 | 0.480 | -0.0898 |
| food_home | ST: 3 searches + templates | 0.3346 | -0.1969 | 0.411 | -0.1061 |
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
| food_home | P: library + 3 searches on the first step + templates | 0.3494 | -0.1916 | 0.422 | -0.1068 |
| food_home | T: templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | LT: library + templates | 0.3498 | -0.1770 | 0.456 | -0.0898 |
| food_home | ST: 3 searches + templates | 0.3494 | -0.1916 | 0.422 | -0.1068 |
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
| P: library + 3 searches on the first step + templates | **30.5** | **40.7** |
| T: templates | 27.4 | **33.3** |
| LT: library + templates | 27.4 | **30.4** |
| ST: 3 searches + templates | **30.5** | **40.7** |
| tensor sieve (CV) | **31.3** | **31.5** |
| penalized P-spline sieve | **29.5** | 23.3 |
| kernel IV (tuned) | **61.5** | **33.7** |
| RKHS minimax | **28.1** | 21.5 |
| control-function spline (P's first step) | **34.4** | 27.5 |
| Working-Leser + size shift (2SLS) | **29.1** | 17.0 |
| quadratic in logs (2SLS translog) | **32.5** | 27.1 |

Selected by P on half1: `(x0*x1**0.5277 + 1.278)**(-0.9296)` (c1); on half2: `(1.075**x1 + x0)**(-1.246)` (c3).

## 5. Worker-seconds

Run units: the whole run, and its parts (pilot weight, first step, library, each search — `*` marks the first search of a worker process, which includes Julia's compilation —, the refits of all candidates, the report and the check). Analysis units: the whole unit and each baseline fit (for the hold-out, the sum of the two halves).

| Share | Sample | Run | Pilot | First step | Library | Searches | Refits (candidates) | Report | Check |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 694 | 0.3 | 1.0 | 67 | 236*, 34, 25 | 131 (79) | 197.6 | 0.1 |
| food_home | half1 | 165 | 0.2 | 0.9 | 53 | 29, 30, 18 | 32 (74) | – | – |
| food_home | half2 | 210 | 0.1 | 0.7 | 47 | 26, 29, 24 | 83 (78) | – | – |

| Share | Analysis unit | Seconds | sieve_tensor | pen | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 14 | 0.7 | 2.3 | 2.6 | 2.3 | 1.0 | 0.0 | 0.0 |
| food_home | holdout | 13 | 0.9 | 3.1 | 3.5 | 3.0 | 1.6 | 0.0 | 0.0 |

## 6. Failures

- run records with an error: 0 of 3; units never run successfully: 0
- analysis records with an exception: 0 of 2
- estimators that raised: none
- identification reports that raised: none

