# Phase 23: diagnosis of the selection misses of Phase 18 — exploratory, not pre-specified

Written by `experiments/phase23_diagnosis.py --part report` from `experiments/phase18/arms.jsonl`, `analysis.jsonl`, `laws.json` and `experiments/phase23/cand_errors.jsonl`. **Everything in this file is exploratory and not pre-specified**: the questions, the classifications, the thresholds and every counterfactual rule were chosen after the data of Phase 18 had been seen. No search was run and no candidate was refitted; the per-candidate J, constants, nodes and fitted formulas are those of the records, and the error of each candidate was computed by regenerating the sample from its seed and evaluating the saved fitted formula.

Definitions. *Error*: RMS(f_hat − f0)/sd(f0) in the sample, as in the records. *True form*: the test of `symiv.recovery.form_recovered` without the bound on the number of constants (`exact` in the records), as in the summary of Phase 18; *with the bound* adds that the candidate has no more constants than the law (`recovered`). *Score*: J − (K − p) ln n + 0.5 · nodes · ln 10; below, the BIC term is written p ln n (the constant −K ln n is common to all candidates) and the structure term is 1.151 per node. ln n = 7.60 at n = 2,000 and 8.99 at n = 8,000. K is 13 at n = 2,000 and 20 at n = 8,000.

## 0. Checks of the reconstruction (exploratory, not pre-specified)

- Candidate sets in the records: 4800. The minimum of the saved scores over the members reproduces the selected formula in 4800 of 4800; the score rebuilt from J, p and nodes equals the saved score in 4800 of 4800.
- The error of the selected candidate recomputed here equals the error of `analysis.jsonl` (to 1e-6) in 4800 of 4800 sets; largest difference 0.00e+00.
- J of the fitted inserted true form, recomputed here from the saved formula with the pilot weight, against the saved J: largest absolute difference 4.62e-14 over 192 runs (so J at the law's own constants, computed with the same code, is comparable with the saved J).
- Candidates with a non-finite J: 0 of 25651. Candidates whose fitted formula could not be evaluated here: 0.

## 1. Set o on the eight random laws: what is selected when the true form is not (exploratory, not pre-specified)

Runs: 128. Set o holds a candidate with the true form in 128. The selected formula has the true form in 64 and not in 64 (with the bound on the constants: not in 64). The inserted true form is a candidate of its own (not merged with a formula of the fronts) in 128 runs.

### 1.1 How far the selected function is from the law and from the fitted true form

Over the 64 runs of set o in which the selected formula does not have the true form. "Fitted true form" is the candidate with the true form that has the lowest score in the run (the inserted formula in 64 of 64; otherwise an equivalent formula of a front). The distance of the selected function from the fitted true form is RMS(f_sel − f_true-fit)/sd(f0), computed against the fit of the inserted formula.

| Quantity | Min | Q1 | Median | Q3 | Max |
|---|---|---|---|---|---|
| error of the selected formula | 0.007 | 0.064 | 0.133 | 0.249 | 0.562 |
| error of the fitted true form (not selected) | 0.001 | 0.018 | 0.044 | 0.074 | 0.305 |
| distance selected – fitted true form | 0.007 | 0.069 | 0.138 | 0.242 | 0.615 |
| error selected − error fitted true form | -0.008 | 0.048 | 0.095 | 0.191 | 0.453 |

| Count over the misses | Runs |
|---|---|
| selected within 0.1 of the law | 18/64 (28%) |
| selected within 0.2 of the law | 41/64 (64%) |
| fitted true form within 0.1 of the law | 52/64 (81%) |
| fitted true form within 0.2 of the law | 61/64 (95%) |
| selected closer to the law than the fitted true form | 2/64 (3%) |
| selected within 0.1 of the fitted true form (distance) | 23/64 (36%) |
| selected within 0.2 of the fitted true form (distance) | 43/64 (67%) |
| selected farther than the fitted true form by more than 0.05 | 47/64 (73%) |
| selected farther than the fitted true form by more than 0.1 | 29/64 (45%) |

A partition of the misses (each run in one line):

| Class | Runs |
|---|---|
| selected closer to the law than the fitted true form | 2/64 (3%) |
| selected farther than the true form, within 0.1 | 16/64 (25%) |
| selected farther than the true form, within 0.2 | 23/64 (36%) |
| selected farther and above 0.2; the fitted true form also above 0.2 | 3/64 (5%) |
| HARMFUL: selected above 0.2, the fitted true form within 0.2 | 20/64 (31%) |

For reference, the 64 runs in which the true form is selected: median error 0.029, within 0.1 56/64 (88%), within 0.2 61/64 (95%). Over the 64 misses: median error of the selected 0.133, of the fitted true form 0.044.

Set o over the 128 runs as selected: median error 0.065, within 0.2 102/128 (80%). If the best-scoring candidate with the true form were selected in every run: median 0.032, within 0.2 122/128 (95%), within 0.1 108/128 (84%) (against 74/128 (58%) as selected).

### 1.2 What is selected instead

| Origin of the selected formula | Runs | Median error | within 0.2 | closer than the fitted true form |
|---|---|---|---|---|
| templates | 29/64 (45%) | 0.248 | 13/29 (45%) | 0/29 (0%) |
| search | 35/64 (55%) | 0.128 | 28/35 (80%) | 2/35 (6%) |

Constants of the selected formula minus constants of the true form: -2: 10, -1: 28, +0: 24, +1: 1, +2: 1. Nodes: fewer in 54, equal in 2, more in 8 of 64.

### 1.3 By law, cell and seed

The laws:

| Law | Expression | Constants | Nodes of the inserted formula |
|---|---|---|---|
| p18_g01 | `x0**0.4 - x0 + 2.2` | 2 | 8 |
| p18_g02 | `exp((x0 - 2.6)/(x0 + 1.7))` | 2 | 10 |
| p18_g03 | `2.5 + 1.06471073699243/x0**x0` | 2 | 9 |
| p18_g04 | `log((x0 + 1.7)**(-2.9))` | 2 | 6 |
| p18_g05 | `(x0 + 0.693147180559945)**(0.434782608695652/x0**1.2)` | 3 | 9 |
| p18_g06 | `1.49182469764127/(x0*(2.6**x0 + 2.22554092849247))` | 3 | 12 |
| p18_g07 | `-1.4*(x0 + 2.2)**(1.1 - x0)` | 3 | 11 |
| p18_g08 | `0.8**x0*(1.9 - x0) - 1.4` | 3 | 11 |

| Law | Runs | Misses | Median error selected (misses) | Median error fitted true form (misses) | Misses within 0.2 | Misses closer than the true form | Harmful | Both above 0.2 | Median error of o (all runs) |
|---|---|---|---|---|---|---|---|---|---|
| p18_g01 | 16 | 2/16 (12%) | 0.027 | 0.007 | 2/2 (100%) | 0/2 (0%) | 0 | 0 | 0.005 |
| p18_g02 | 16 | 13/16 (81%) | 0.244 | 0.056 | 4/13 (31%) | 0/13 (0%) | 9 | 0 | 0.230 |
| p18_g03 | 16 | 1/16 (6%) | 0.355 | 0.083 | 0/1 (0%) | 0/1 (0%) | 1 | 0 | 0.039 |
| p18_g04 | 16 | 1/16 (6%) | 0.083 | 0.032 | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 0.015 |
| p18_g05 | 16 | 7/16 (44%) | 0.514 | 0.190 | 0/7 (0%) | 0/7 (0%) | 4 | 3 | 0.330 |
| p18_g06 | 16 | 16/16 (100%) | 0.044 | 0.013 | 16/16 (100%) | 2/16 (12%) | 0 | 0 | 0.044 |
| p18_g07 | 16 | 15/16 (94%) | 0.124 | 0.041 | 15/15 (100%) | 0/15 (0%) | 0 | 0 | 0.124 |
| p18_g08 | 16 | 9/16 (56%) | 0.204 | 0.083 | 3/9 (33%) | 0/9 (0%) | 6 | 0 | 0.177 |

| Cell | Runs | Misses | Median error selected (misses) | Median error fitted true form (misses) | Misses within 0.2 | Misses closer than the true form | Harmful | Both above 0.2 | Median error of o (all runs) |
|---|---|---|---|---|---|---|---|---|---|
| strong | 32 | 20/32 (62%) | 0.133 | 0.049 | 12/20 (60%) | 0/20 (0%) | 6 | 2 | 0.099 |
| D9 | 32 | 16/32 (50%) | 0.156 | 0.058 | 10/16 (62%) | 0/16 (0%) | 5 | 1 | 0.084 |
| het | 32 | 17/32 (53%) | 0.192 | 0.029 | 9/17 (53%) | 0/17 (0%) | 8 | 0 | 0.063 |
| strong8 | 32 | 11/32 (34%) | 0.105 | 0.018 | 10/11 (91%) | 2/11 (18%) | 1 | 0 | 0.030 |

| Seed | Runs | Misses | Median error selected (misses) | Median error fitted true form (misses) | Misses within 0.2 | Misses closer than the true form | Harmful | Both above 0.2 | Median error of o (all runs) |
|---|---|---|---|---|---|---|---|---|---|
| 600 | 32 | 20/32 (62%) | 0.155 | 0.051 | 13/20 (65%) | 0/20 (0%) | 6 | 1 | 0.103 |
| 601 | 32 | 17/32 (53%) | 0.166 | 0.048 | 9/17 (53%) | 1/17 (6%) | 6 | 2 | 0.063 |
| 602 | 32 | 15/32 (47%) | 0.135 | 0.029 | 10/15 (67%) | 0/15 (0%) | 5 | 0 | 0.063 |
| 603 | 32 | 12/32 (38%) | 0.123 | 0.038 | 9/12 (75%) | 1/12 (8%) | 3 | 0 | 0.048 |

Misses by law and cell (of 4 seeds each):

| Law | strong | D9 | het | strong8 |
|---|---|---|---|---|
| p18_g01 | 2 | 0 | 0 | 0 |
| p18_g02 | 3 | 4 | 4 | 2 |
| p18_g03 | 1 | 0 | 0 | 0 |
| p18_g04 | 1 | 0 | 0 | 0 |
| p18_g05 | 2 | 2 | 2 | 1 |
| p18_g06 | 4 | 4 | 4 | 4 |
| p18_g07 | 4 | 4 | 4 | 3 |
| p18_g08 | 3 | 2 | 3 | 1 |

## 2. Which term of the score decides the miss (exploratory, not pre-specified)

For each of the misses: differences selected − true form (the best-scoring candidate with the true form) in J, in the BIC term p ln n and in the structure term. The sum is negative or zero by construction (the selected candidate has the lower score).

| Difference selected − true form | Min | Q1 | Median | Q3 | Max | Negative (favours the selected) |
|---|---|---|---|---|---|---|
| J | -22.25 | -1.28 | 2.13 | 6.11 | 11.09 | 19/64 (30%) |
| BIC term | -15.20 | -7.60 | -7.60 | 0.00 | 15.20 | 38/64 (59%) |
| structure term | -8.06 | -5.76 | -5.76 | -2.01 | 4.61 | 54/64 (84%) |
| score | -22.25 | -11.58 | -6.63 | -4.61 | -0.11 | 64/64 (100%) |

| What decides | Runs | of which harmful | of which selected closer than the true form |
|---|---|---|---|
| BIC term decides: the true form has the lower J, loses on J + BIC already (more constants) | 31/64 (48%) | 6 | 0 |
| structure term decides: the true form wins on J + BIC, loses with the structure term | 14/64 (22%) | 8 | 0 |
| J and penalty both favour the selected candidate | 12/64 (19%) | 3 | 2 |
| J alone: the selected candidate has the lower J and no smaller penalty | 7/64 (11%) | 3 | 0 |

Near-ties: the score difference is below 1 in absolute value in 2/64 (3%) of the misses, below 2 in 4/64 (6%), below 5 in 20/64 (31%).

The same counts in other words: the true form would be selected over the selected candidate (pairwise; other candidates may still beat it)

| Pairwise comparison with the selected candidate | True form wins |
|---|---|
| on J alone | 45/64 (70%) |
| on J + BIC (no structure term) | 14/64 (22%) |
| on J + structure term (no BIC) | 21/64 (33%) |
| on J + BIC + half the structure term | 4/64 (6%) |

### 2.1 The fit of the true form: is its J too high?

J of the fitted true form against J at the law's own constants (one evaluation, same pilot weight) and against the 95% critical value of chi2(K − p). A refit that ends above the J of the law's constants has not reached the global minimum. Over all 128 runs of the random laws (the inserted formula), and over the misses.

| Runs | N | J not finite | A constant at the bound (|c| = 10) | J of the fit above J at the law's constants | median excess where above | J of the fit above chi2(K − p, 0.95) | J at the law's constants above chi2(K, 0.95) | Median J of the fit | Median J at the law's constants | Median error of the fit | Error of the fit above 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all runs, random laws | 128 | 0/128 (0%) | 3/128 (2%) | 0/128 (0%) | – | 11/128 (9%) | 14/128 (11%) | 8.14 | 9.73 | 0.032 | 6/128 (5%) |
| misses | 64 | 0/64 (0%) | 3/64 (5%) | 0/64 (0%) | – | 9/64 (14%) | 10/64 (16%) | 7.92 | 9.75 | 0.044 | 3/64 (5%) |
| true form selected | 64 | 0/64 (0%) | 0/64 (0%) | 0/64 (0%) | – | 2/64 (3%) | 4/64 (6%) | 8.24 | 9.61 | 0.029 | 3/64 (5%) |
| p18_g01 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 1/16 (6%) | 1/16 (6%) | 7.74 | 8.75 | 0.005 | 0/16 (0%) |
| p18_g02 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 2/16 (12%) | 2/16 (12%) | 8.86 | 10.66 | 0.052 | 0/16 (0%) |
| p18_g03 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 2/16 (12%) | 2/16 (12%) | 8.96 | 10.61 | 0.039 | 0/16 (0%) |
| p18_g04 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 2/16 (12%) | 2/16 (12%) | 8.79 | 10.29 | 0.015 | 0/16 (0%) |
| p18_g05 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 2/16 (12%) | 3/16 (19%) | 8.06 | 10.70 | 0.169 | 6/16 (38%) |
| p18_g06 | 16 | 0/16 (0%) | 3/16 (19%) | 0/16 (0%) | – | 0/16 (0%) | 0/16 (0%) | 5.50 | 6.82 | 0.013 | 0/16 (0%) |
| p18_g07 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 1/16 (6%) | 2/16 (12%) | 7.92 | 9.92 | 0.042 | 0/16 (0%) |
| p18_g08 | 16 | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | – | 1/16 (6%) | 2/16 (12%) | 8.18 | 9.97 | 0.069 | 0/16 (0%) |

In the misses the selected candidate has a J below the J of the law's own constants in 30/64 (47%); a constant of the selected formula is at the bound in 0/64 (0%); a constant of the fitted true form is at the bound in 3/64 (5%).

Copies of the true form. In 22 of 128 runs set o holds more than one candidate with the true form and no more constants than the law (the inserted formula and equivalents of the fronts, each refitted from its own starting constants). The J of these copies differ by more than 0.01 in 0 of those runs and by more than 1 in 0; their errors differ by more than 0.02 in 0. A difference means that the refit of the same form from different starts ends at different local minima.

### 2.2 Every miss

One line per miss. dJ, dBIC, dStr: selected − true form. `Jlaw`: J at the law's constants.

| Law | Cell | Seed | Selected (fitted) | Origin | p/nodes sel | p/nodes true | J sel | J true | Jlaw | dJ | dBIC | dStr | Error sel | Error true fit | Distance | True fit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| g01 | strong | 600 | `3.26535905957967*x0**0.144525449700069 - x0` | search | 2/9 | 2/8 | 12.48 | 22.09 | 25.59 | -9.61 | 0.00 | 1.15 | 0.038 | 0.009 | 0.040 |  |
| g01 | strong | 601 | `-x0 + log(x0 + 1.22005876969949) + 2.38001099570485` | search | 2/9 | 2/8 | 7.03 | 8.30 | 8.71 | -1.26 | 0.00 | 1.15 | 0.016 | 0.005 | 0.017 |  |
| g02 | strong | 600 | `0.353300989932183*log(x0) + 0.706935310676992` | templates | 2/6 | 2/10 | 16.89 | 28.80 | 34.37 | -11.90 | 0.00 | -4.61 | 0.423 | 0.113 | 0.437 |  |
| g02 | strong | 601 | `log(x0 + 2.22847493189028) - 0.598942832556884` | search | 2/6 | 2/10 | 9.96 | 8.82 | 9.26 | 1.14 | 0.00 | -4.61 | 0.166 | 0.036 | 0.169 |  |
| g02 | strong | 602 | `0.585893415217294*x0**0.463451456907755` | templates | 2/5 | 2/10 | 5.63 | 7.16 | 8.42 | -1.53 | 0.00 | -5.76 | 0.253 | 0.047 | 0.246 |  |
| g02 | D9 | 600 | `2.29781939769948*x0/(x0 + 3.21896769057569)` | templates | 2/8 | 2/10 | 6.07 | 8.90 | 19.99 | -2.83 | 0.00 | -2.30 | 0.198 | 0.129 | 0.163 |  |
| g02 | D9 | 601 | `x0**0.349423866461526 - 0.368501860496247` | search | 2/5 | 2/10 | 13.11 | 9.12 | 12.28 | 4.00 | 0.00 | -5.76 | 0.234 | 0.116 | 0.230 |  |
| g02 | D9 | 602 | `0.591234799945866*x0**0.456421315969085` | templates | 2/5 | 2/10 | 11.32 | 11.04 | 12.63 | 0.28 | 0.00 | -5.76 | 0.248 | 0.059 | 0.226 |  |
| g02 | D9 | 603 | `x0**0.310135523893989 - 0.348975918164444` | search | 2/5 | 2/10 | 11.85 | 8.91 | 9.97 | 2.93 | 0.00 | -5.76 | 0.226 | 0.057 | 0.247 |  |
| g02 | het | 600 | `0.575794900141227*x0**0.493193228481638` | templates | 2/5 | 2/10 | 6.26 | 4.82 | 9.84 | 1.43 | 0.00 | -5.76 | 0.266 | 0.056 | 0.277 |  |
| g02 | het | 601 | `0.600974285093706*x0**0.476411278607396` | templates | 2/5 | 2/10 | 4.31 | 3.45 | 3.65 | 0.86 | 0.00 | -5.76 | 0.255 | 0.024 | 0.252 |  |
| g02 | het | 602 | `0.596410426046392*x0**0.443012364129519` | templates | 2/5 | 2/10 | 10.20 | 7.42 | 8.64 | 2.78 | 0.00 | -5.76 | 0.244 | 0.047 | 0.227 |  |
| g02 | het | 603 | `0.607699633029635*x0**0.480419228109797` | templates | 2/5 | 2/10 | 2.07 | 4.82 | 5.88 | -2.75 | 0.00 | -5.76 | 0.376 | 0.064 | 0.384 |  |
| g02 | strong8 | 600 | `log(x0 + 2.36465845780416) - 0.651529846987245` | search | 2/6 | 2/10 | 29.51 | 35.02 | 36.28 | -5.51 | 0.00 | -4.61 | 0.180 | 0.034 | 0.189 |  |
| g02 | strong8 | 602 | `log(0.499839734114514*x0 + 1.25318966640566)` | search | 2/6 | 2/10 | 20.45 | 22.28 | 22.67 | -1.83 | 0.00 | -4.61 | 0.193 | 0.018 | 0.199 |  |
| g03 | strong | 600 | `x0/(x0**1.87630837916161 + 0.0553893943752532) + 2.33871640545415` | search | 3/11 | 2/9 | 9.32 | 24.94 | 29.62 | -15.62 | 7.60 | 2.30 | 0.355 | 0.083 | 0.344 |  |
| g04 | strong | 600 | `-2.98272543460425*Max(0.622477844963905, 1.81525452405245e-7**x0, x0**0.369095807615508)` | search | 4/10 | 2/6 | 6.38 | 27.75 | 33.55 | -21.37 | 15.20 | 4.61 | 0.083 | 0.032 | 0.081 |  |
| g05 | strong | 600 | `1.23629313846395 - 0.103155411692897/(x0 + 0.02654077747054)` | search | 3/9 | 3/9 | 8.05 | 30.30 | 34.49 | -22.25 | 0.00 | 0.00 | 0.513 | 0.215 | 0.615 |  |
| g05 | strong | 601 | `1.27182149378582*x0/(x0 + 0.112057837562679)` | templates | 2/8 | 3/9 | 10.01 | 7.80 | 9.75 | 2.21 | -7.60 | -1.15 | 0.512 | 0.292 | 0.248 |  |
| g05 | D9 | 601 | `1.34117091207786*x0/(x0 + 0.157264536907417)` | templates | 2/8 | 3/9 | 11.95 | 8.39 | 12.77 | 3.56 | -7.60 | -1.15 | 0.525 | 0.305 | 0.308 |  |
| g05 | D9 | 602 | `1.21316248552415*x0/(x0 + 0.098012088071523)` | templates | 2/8 | 3/9 | 17.24 | 11.18 | 13.54 | 6.06 | -7.60 | -1.15 | 0.514 | 0.190 | 0.378 |  |
| g05 | het | 601 | `1.39642131944866*x0/(x0 + 0.176171889721368)` | templates | 2/8 | 3/9 | 6.34 | 3.24 | 3.65 | 3.10 | -7.60 | -1.15 | 0.562 | 0.109 | 0.476 |  |
| g05 | het | 603 | `1.37306296666797*x0/(x0 + 0.166515428667728)` | templates | 2/8 | 3/9 | 10.85 | 5.10 | 5.90 | 5.75 | -7.60 | -1.15 | 0.527 | 0.096 | 0.507 |  |
| g05 | strong8 | 600 | `3.24307340612781*x0 - 3.23961475803849*Max(0, x0 - 0.36101666371016)` | templates | 3/11 | 3/9 | 28.89 | 34.47 | 35.89 | -5.59 | 0.00 | 2.30 | 0.270 | 0.123 | 0.241 |  |
| g06 | strong | 600 | `0.460516504643817/x0` | search | 1/5 | 3/12 | 10.84 | 1.49 | 4.03 | 9.35 | -15.20 | -8.06 | 0.010 | 0.005 | 0.012 |  |
| g06 | strong | 601 | `0.340752242016049/x0**1.10831538764277` | templates | 2/5 | 3/12 | 7.05 | 6.27 | 7.79 | 0.78 | -7.60 | -8.06 | 0.102 | 0.056 | 0.057 |  |
| g06 | strong | 602 | `0.363588569889796/x0**1.05612369876678` | templates | 2/5 | 3/12 | 11.40 | 4.98 | 6.34 | 6.42 | -7.60 | -8.06 | 0.059 | 0.017 | 0.070 | at bound |
| g06 | strong | 603 | `0.372554295041019/x0**1.06052979130637` | templates | 2/5 | 3/12 | 6.75 | 5.51 | 6.94 | 1.24 | -7.60 | -8.06 | 0.046 | 0.015 | 0.040 |  |
| g06 | D9 | 600 | `0.463471051157651*exp(-x0)/x0` | search | 1/9 | 3/12 | 5.15 | 1.44 | 3.34 | 3.72 | -15.20 | -3.45 | 0.012 | 0.005 | 0.008 |  |
| g06 | D9 | 601 | `0.435850047633665/x0` | search | 1/5 | 3/12 | 12.45 | 5.29 | 5.82 | 7.16 | -15.20 | -8.06 | 0.065 | 0.031 | 0.079 |  |
| g06 | D9 | 602 | `0.367391730613241/x0**1.05465844758652` | templates | 2/5 | 3/12 | 20.23 | 9.66 | 11.74 | 10.57 | -7.60 | -8.06 | 0.059 | 0.011 | 0.066 | at bound |
| g06 | D9 | 603 | `0.375911132788687/x0**1.05607130145797` | templates | 2/5 | 3/12 | 8.70 | 5.49 | 6.70 | 3.21 | -7.60 | -8.06 | 0.042 | 0.022 | 0.052 | at bound |
| g06 | het | 600 | `0.462259221422869/x0` | search | 1/5 | 3/12 | 10.27 | 1.27 | 1.40 | 9.00 | -15.20 | -8.06 | 0.010 | 0.001 | 0.011 |  |
| g06 | het | 601 | `0.368077032746928/x0**1.07450809613676` | templates | 2/5 | 3/12 | 4.72 | 3.19 | 3.56 | 1.54 | -7.60 | -8.06 | 0.060 | 0.014 | 0.051 |  |
| g06 | het | 602 | `0.372629500692784/x0**1.05279018249626` | templates | 2/5 | 3/12 | 12.87 | 6.63 | 7.09 | 6.25 | -7.60 | -8.06 | 0.061 | 0.008 | 0.066 |  |
| g06 | het | 603 | `0.3755022412716/x0**1.05952610122355` | templates | 2/5 | 3/12 | 6.54 | 5.09 | 5.68 | 1.45 | -7.60 | -8.06 | 0.047 | 0.012 | 0.040 |  |
| g06 | strong8 | 600 | `Max(0.211432344845891, 0.462667832817207/x0) - 0.160086034118777` | search | 3/9 | 3/12 | 23.18 | 24.89 | 25.23 | -1.70 | 0.00 | -3.45 | 0.008 | 0.004 | 0.007 |  |
| g06 | strong8 | 601 | `Max(0.0396260351428347, -0.17374514205236 + 0.468385497138898/x0)` | search | 3/9 | 3/12 | 6.14 | 6.23 | 7.30 | -0.09 | 0.00 | -3.45 | 0.013 | 0.017 | 0.009 |  |
| g06 | strong8 | 602 | `Max(0.0411050472830168, -0.165588829919659 + 0.464698155851668/x0)` | search | 3/9 | 3/12 | 18.27 | 19.60 | 19.67 | -1.33 | 0.00 | -3.45 | 0.007 | 0.001 | 0.007 |  |
| g06 | strong8 | 603 | `Max(-0.0276009341003128, -0.17007292737223 + 0.470438731413263/x0)` | search | 3/9 | 3/12 | 11.73 | 12.08 | 14.07 | -0.35 | 0.00 | -3.45 | 0.017 | 0.025 | 0.011 |  |
| g07 | strong | 600 | `-3.92934028977753*exp(-x0)` | search | 1/6 | 3/11 | 15.57 | 14.22 | 22.06 | 1.35 | -15.20 | -5.76 | 0.132 | 0.066 | 0.078 |  |
| g07 | strong | 601 | `-3.85276304564729*exp(-x0)` | search | 1/6 | 3/11 | 17.49 | 7.81 | 9.08 | 9.67 | -15.20 | -5.76 | 0.124 | 0.048 | 0.169 |  |
| g07 | strong | 602 | `-3.90379714310415*exp(-x0)` | search | 1/6 | 3/11 | 10.07 | 5.99 | 7.83 | 4.08 | -15.20 | -5.76 | 0.133 | 0.041 | 0.109 |  |
| g07 | strong | 603 | `-3.83892236638347*exp(-x0)` | search | 1/6 | 3/11 | 11.78 | 8.03 | 10.76 | 3.75 | -15.20 | -5.76 | 0.128 | 0.051 | 0.106 |  |
| g07 | D9 | 600 | `-3.79003542409781*0.408476751988921**x0` | search | 2/5 | 3/11 | 19.58 | 11.98 | 22.57 | 7.60 | -7.60 | -6.91 | 0.122 | 0.061 | 0.139 |  |
| g07 | D9 | 601 | `-3.90397754127375*exp(-1.00635480936315*x0)` | templates | 2/6 | 3/11 | 19.35 | 9.52 | 11.62 | 9.83 | -7.60 | -5.76 | 0.126 | 0.044 | 0.147 |  |
| g07 | D9 | 602 | `-3.92830535659063*exp(-x0)` | search | 1/6 | 3/11 | 17.29 | 9.12 | 11.19 | 8.17 | -15.20 | -5.76 | 0.135 | 0.048 | 0.138 |  |
| g07 | D9 | 603 | `-3.83853470356287*exp(-x0)` | search | 1/6 | 3/11 | 7.27 | 5.86 | 8.95 | 1.41 | -15.20 | -5.76 | 0.128 | 0.061 | 0.071 |  |
| g07 | het | 600 | `-3.6254957623274*0.430114255472177**x0` | search | 2/5 | 3/11 | 11.94 | 2.14 | 5.46 | 9.81 | -7.60 | -6.91 | 0.124 | 0.021 | 0.110 |  |
| g07 | het | 601 | `-3.60201423016226*exp(-0.839652609390238*x0)` | templates | 2/6 | 3/11 | 6.34 | 3.25 | 3.66 | 3.09 | -7.60 | -5.76 | 0.124 | 0.022 | 0.141 |  |
| g07 | het | 602 | `-3.61382269189468*exp(-0.840493242977783*x0)` | templates | 2/6 | 3/11 | 9.67 | 7.04 | 8.18 | 2.64 | -7.60 | -5.76 | 0.124 | 0.029 | 0.101 |  |
| g07 | het | 603 | `-3.73004352229248*exp(-0.933504605185341*x0)` | templates | 2/6 | 3/11 | 9.01 | 5.23 | 5.84 | 3.78 | -7.60 | -5.76 | 0.118 | 0.022 | 0.105 |  |
| g07 | strong8 | 600 | `(-x0 - 3.7605457608007)*exp(-x0) + 0.173975528279791` | search | 2/12 | 3/11 | 31.90 | 33.83 | 34.10 | -1.93 | -8.99 | 1.15 | 0.103 | 0.011 | 0.111 |  |
| g07 | strong8 | 602 | `(-x0 - 3.71753193308495)*exp(-x0) + 0.154102635021594` | search | 2/12 | 3/11 | 20.16 | 21.82 | 21.90 | -1.66 | -8.99 | 1.15 | 0.105 | 0.005 | 0.101 |  |
| g07 | strong8 | 603 | `-3.64910205611278*0.41352789580038**x0` | search | 2/5 | 3/11 | 27.44 | 16.35 | 17.42 | 11.09 | -8.99 | -6.91 | 0.117 | 0.020 | 0.107 |  |
| g08 | strong | 600 | `-1/x0**0.104673506546087 + Max(-1.40109046698349, 1.45105053037882 - x0)` | search | 3/13 | 3/11 | 10.50 | 22.73 | 28.03 | -12.23 | 0.00 | 2.30 | 0.204 | 0.071 | 0.216 |  |
| g08 | strong | 601 | `-0.637165606658846*log(x0) - 0.836952214659761` | templates | 2/6 | 3/11 | 14.15 | 6.55 | 9.40 | 7.59 | -7.60 | -5.76 | 0.412 | 0.155 | 0.348 |  |
| g08 | strong | 602 | `(0.309788527490145 - x0)/1.13123026675943**x0` | search | 2/11 | 3/11 | 6.89 | 6.17 | 8.45 | 0.72 | -7.60 | 0.00 | 0.204 | 0.109 | 0.100 |  |
| g08 | D9 | 601 | `-0.603117035183845*log(x0) - 0.825442861700649` | templates | 2/6 | 3/11 | 16.28 | 8.77 | 12.13 | 7.51 | -7.60 | -5.76 | 0.410 | 0.113 | 0.364 |  |
| g08 | D9 | 602 | `Max(-2.11827588267837, 0.360351959466389 - x0)` | search | 2/7 | 3/11 | 17.70 | 11.03 | 12.21 | 6.67 | -7.60 | -4.61 | 0.177 | 0.027 | 0.181 |  |
| g08 | het | 600 | `-1.22504556462177*0.868787091761977**x0*x0 + 0.422643412129133` | search | 3/8 | 3/11 | 5.92 | 3.13 | 9.74 | 2.80 | 0.00 | -3.45 | 0.203 | 0.045 | 0.172 |  |
| g08 | het | 601 | `-0.610966035357397*log(x0) - 0.803741400445704` | templates | 2/6 | 3/11 | 13.94 | 3.22 | 3.80 | 10.72 | -7.60 | -5.76 | 0.412 | 0.083 | 0.373 |  |
| g08 | het | 603 | `(0.330169526766448 - x0)*exp(-0.128671648025286*x0)` | search | 2/10 | 3/11 | 6.20 | 4.16 | 6.19 | 2.04 | -7.60 | -1.15 | 0.192 | 0.061 | 0.153 |  |
| g08 | strong8 | 600 | `0.868468945790605**x0*(0.408723083648241 - 1.11765918040663*x0)` | search | 3/9 | 3/11 | 23.92 | 23.79 | 30.82 | 0.13 | 0.00 | -2.30 | 0.178 | 0.099 | 0.093 |  |

## 3. Counterfactual selection rules from the saved scores (exploratory, not pre-specified)

Each rule re-ranks the saved candidates of a set from their saved J, p and nodes; no candidate is refitted, and the error of the candidate a rule selects is that of its saved fit. **The rules were chosen after seeing these data, and are compared on the data they were chosen on.** The records do not keep the S statistic of each candidate, so the screened set of the report (S ≤ chi2(K, 0.95)) cannot be rebuilt without new fits; rules (c1) to (c3) use a proxy computed from the saved J (pilot robust weight): J ≤ chi2(K − p, 0.95), or J ≤ chi2(K, 0.95). Where the screened set is empty the rule selects from the whole set. The verdict (report and check) of a counterfactual selection is not recomputed.

Check: the base rule applied here selects the formula of the records for p3 in 448 of 512 runs, and a formula with the error of the records (to 1e-6) in 512 of 512 (copies of one formula with constants that differ in the last digits are separate candidates).

### 3.1 Set p3 (the final procedure), all 512 runs

| Rule | N | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 512 | 0.201 | 0.275 | 128/512 (25%) | 249/512 (49%) | 83/512 (16%) | 0.493 | 0 / 0 | 2 / 8 |
| (a) J + BIC, no structure term | 512 | 0.197 | 0.262 | 135/512 (26%) | 260/512 (51%) | 71/512 (14%) | 0.488 | 84 / 43 | 2 / 10 |
| (b) J + BIC + 0.25 structure (half weight) | 512 | 0.201 | 0.270 | 133/512 (26%) | 251/512 (49%) | 78/512 (15%) | 0.495 | 30 / 21 | 2 / 8 |
| (d1) J + BIC + 0.75 structure | 512 | 0.202 | 0.277 | 124/512 (24%) | 247/512 (48%) | 85/512 (17%) | 0.493 | 15 / 25 | 2 / 8 |
| (d2) J + BIC + 1.0 structure | 512 | 0.203 | 0.285 | 120/512 (23%) | 245/512 (48%) | 89/512 (17%) | 0.500 | 21 / 49 | 2 / 7 |
| (d3) J + HQIC + 0.5 structure | 512 | 0.201 | 0.268 | 134/512 (26%) | 251/512 (49%) | 70/512 (14%) | 0.501 | 53 / 26 | 2 / 8 |
| (d4) J + AIC + 0.5 structure | 512 | 0.200 | 0.255 | 137/512 (27%) | 255/512 (50%) | 67/512 (13%) | 0.495 | 96 / 55 | 3 / 9 |
| (d5) J + 0.5 structure, no BIC term | 512 | 0.198 | 0.253 | 140/512 (27%) | 262/512 (51%) | 65/512 (13%) | 0.487 | 156 / 91 | 3 / 9 |
| (d6) J alone | 512 | 0.190 | 0.249 | 143/512 (28%) | 267/512 (52%) | 60/512 (12%) | 0.501 | 255 / 199 | 4 / 14 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 512 | 0.196 | 0.260 | 137/512 (27%) | 262/512 (51%) | 71/512 (14%) | 0.487 | 96 / 45 | 2 / 10 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 512 | 0.197 | 0.261 | 138/512 (27%) | 261/512 (51%) | 71/512 (14%) | 0.488 | 91 / 45 | 2 / 10 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 512 | 0.200 | 0.270 | 130/512 (25%) | 254/512 (50%) | 79/512 (15%) | 0.493 | 30 / 14 | 2 / 8 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 512 | 0.200 | 0.266 | 132/512 (26%) | 254/512 (50%) | 75/512 (15%) | 0.493 | 40 / 28 | 2 / 9 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 512 | 0.201 | 0.274 | 132/512 (26%) | 250/512 (49%) | 78/512 (15%) | 0.494 | 42 / 43 | 2 / 8 |

### 3.2 Set p3, the 320 runs outside the class

| Rule | N | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 320 | 0.295 | 0.353 | 26/320 (8%) | 108/320 (34%) | 71/320 (22%) | 0.755 | 0 / 0 | 2 / 9 |
| (a) J + BIC, no structure term | 320 | 0.288 | 0.338 | 28/320 (9%) | 114/320 (36%) | 60/320 (19%) | 0.754 | 65 / 24 | 3 / 10 |
| (b) J + BIC + 0.25 structure (half weight) | 320 | 0.290 | 0.347 | 26/320 (8%) | 108/320 (34%) | 66/320 (21%) | 0.761 | 22 / 14 | 2 / 10 |
| (d1) J + BIC + 0.75 structure | 320 | 0.296 | 0.353 | 26/320 (8%) | 108/320 (34%) | 73/320 (23%) | 0.747 | 12 / 17 | 2 / 8 |
| (d2) J + BIC + 1.0 structure | 320 | 0.296 | 0.358 | 25/320 (8%) | 108/320 (34%) | 76/320 (24%) | 0.757 | 17 / 29 | 2 / 8 |
| (d3) J + HQIC + 0.5 structure | 320 | 0.291 | 0.345 | 29/320 (9%) | 108/320 (34%) | 58/320 (18%) | 0.744 | 44 / 17 | 3 / 9 |
| (d4) J + AIC + 0.5 structure | 320 | 0.289 | 0.329 | 31/320 (10%) | 110/320 (34%) | 58/320 (18%) | 0.744 | 75 / 33 | 3 / 10 |
| (d5) J + 0.5 structure, no BIC term | 320 | 0.289 | 0.324 | 38/320 (12%) | 115/320 (36%) | 58/320 (18%) | 0.741 | 117 / 52 | 3 / 10 |
| (d6) J alone | 320 | 0.263 | 0.305 | 44/320 (14%) | 123/320 (38%) | 52/320 (16%) | 0.754 | 188 / 93 | 4 / 14 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 320 | 0.273 | 0.336 | 30/320 (9%) | 116/320 (36%) | 60/320 (19%) | 0.744 | 75 / 26 | 3 / 10.5 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 320 | 0.279 | 0.336 | 31/320 (10%) | 115/320 (36%) | 60/320 (19%) | 0.752 | 72 / 26 | 3 / 11 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 320 | 0.290 | 0.347 | 28/320 (9%) | 112/320 (35%) | 67/320 (21%) | 0.739 | 26 / 10 | 2 / 10 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 320 | 0.290 | 0.340 | 26/320 (8%) | 110/320 (34%) | 63/320 (20%) | 0.756 | 30 / 17 | 2 / 10 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 320 | 0.296 | 0.352 | 26/320 (8%) | 109/320 (34%) | 66/320 (21%) | 0.761 | 30 / 27 | 2 / 9.5 |

### 3.3 Set p3, the 192 runs inside the class

| Rule | N | True form selected | with the bound | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 192 | 71/192 (37%) | 69/192 (36%) | 0.068 | 0.145 | 102/192 (53%) | 141/192 (73%) | 12/192 (6%) | 0.079 | 0 / 0 | 2 / 6 |
| (a) J + BIC, no structure term | 192 | 76/192 (40%) | 71/192 (37%) | 0.062 | 0.136 | 107/192 (56%) | 146/192 (76%) | 11/192 (6%) | 0.076 | 19 / 19 | 2 / 8 |
| (b) J + BIC + 0.25 structure (half weight) | 192 | 75/192 (39%) | 73/192 (38%) | 0.062 | 0.142 | 107/192 (56%) | 143/192 (74%) | 12/192 (6%) | 0.067 | 8 / 7 | 2 / 8 |
| (d1) J + BIC + 0.75 structure | 192 | 69/192 (36%) | 67/192 (35%) | 0.081 | 0.151 | 98/192 (51%) | 139/192 (72%) | 12/192 (6%) | 0.091 | 3 / 8 | 2 / 6 |
| (d2) J + BIC + 1.0 structure | 192 | 70/192 (36%) | 68/192 (35%) | 0.102 | 0.162 | 95/192 (49%) | 137/192 (71%) | 13/192 (7%) | 0.121 | 4 / 20 | 2 / 6 |
| (d3) J + HQIC + 0.5 structure | 192 | 74/192 (39%) | 71/192 (37%) | 0.061 | 0.140 | 105/192 (55%) | 143/192 (74%) | 12/192 (6%) | 0.079 | 9 / 9 | 2 / 7 |
| (d4) J + AIC + 0.5 structure | 192 | 75/192 (39%) | 68/192 (35%) | 0.061 | 0.133 | 106/192 (55%) | 145/192 (76%) | 9/192 (5%) | 0.084 | 21 / 22 | 2 / 8 |
| (d5) J + 0.5 structure, no BIC term | 192 | 71/192 (37%) | 56/192 (29%) | 0.083 | 0.135 | 102/192 (53%) | 147/192 (77%) | 7/192 (4%) | 0.120 | 39 / 39 | 3 / 8 |
| (d6) J alone | 192 | 62/192 (32%) | 7/192 (4%) | 0.091 | 0.156 | 99/192 (52%) | 144/192 (75%) | 8/192 (4%) | 0.190 | 67 / 106 | 4 / 13 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 192 | 76/192 (40%) | 70/192 (36%) | 0.062 | 0.135 | 107/192 (56%) | 146/192 (76%) | 11/192 (6%) | 0.076 | 21 / 19 | 2 / 8 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 192 | 76/192 (40%) | 71/192 (37%) | 0.062 | 0.136 | 107/192 (56%) | 146/192 (76%) | 11/192 (6%) | 0.076 | 19 / 19 | 2 / 8 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 192 | 71/192 (37%) | 68/192 (35%) | 0.076 | 0.143 | 102/192 (53%) | 142/192 (74%) | 12/192 (6%) | 0.078 | 4 / 4 | 2 / 7 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 192 | 73/192 (38%) | 70/192 (36%) | 0.067 | 0.143 | 106/192 (55%) | 144/192 (75%) | 12/192 (6%) | 0.078 | 10 / 11 | 2 / 8 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 192 | 74/192 (39%) | 71/192 (37%) | 0.065 | 0.144 | 106/192 (55%) | 141/192 (73%) | 12/192 (6%) | 0.082 | 12 / 16 | 2 / 8 |

### 3.4 Set p3, the 128 runs of the random laws inside the class

The set holds a candidate with the true form in 39 of 128 runs (with the bound: 22).

| Rule | N | True form selected | with the bound | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 128 | 22/128 (17%) | 20/128 (16%) | 0.125 | 0.187 | 52/128 (41%) | 83/128 (65%) | 12/128 (9%) | 0.225 | 0 / 0 | 2 / 8 |
| (a) J + BIC, no structure term | 128 | 24/128 (19%) | 20/128 (16%) | 0.128 | 0.183 | 51/128 (40%) | 85/128 (66%) | 11/128 (9%) | 0.217 | 11 / 11 | 2 / 9 |
| (b) J + BIC + 0.25 structure (half weight) | 128 | 22/128 (17%) | 20/128 (16%) | 0.128 | 0.191 | 52/128 (41%) | 83/128 (65%) | 12/128 (9%) | 0.225 | 3 / 6 | 2 / 8 |
| (d1) J + BIC + 0.75 structure | 128 | 22/128 (17%) | 20/128 (16%) | 0.125 | 0.194 | 50/128 (39%) | 81/128 (63%) | 12/128 (9%) | 0.232 | 3 / 6 | 2 / 7.5 |
| (d2) J + BIC + 1.0 structure | 128 | 22/128 (17%) | 20/128 (16%) | 0.128 | 0.210 | 47/128 (37%) | 79/128 (62%) | 13/128 (10%) | 0.233 | 4 / 17 | 2 / 7 |
| (d3) J + HQIC + 0.5 structure | 128 | 22/128 (17%) | 20/128 (16%) | 0.124 | 0.185 | 52/128 (41%) | 84/128 (66%) | 12/128 (9%) | 0.217 | 6 / 6 | 2 / 8 |
| (d4) J + AIC + 0.5 structure | 128 | 23/128 (18%) | 19/128 (15%) | 0.128 | 0.175 | 53/128 (41%) | 85/128 (66%) | 9/128 (7%) | 0.217 | 15 / 16 | 2 / 8 |
| (d5) J + 0.5 structure, no BIC term | 128 | 23/128 (18%) | 13/128 (10%) | 0.126 | 0.175 | 51/128 (40%) | 87/128 (68%) | 7/128 (5%) | 0.233 | 33 / 27 | 3 / 9 |
| (d6) J alone | 128 | 20/128 (16%) | 0/128 (0%) | 0.145 | 0.191 | 53/128 (41%) | 86/128 (67%) | 8/128 (6%) | 0.239 | 58 / 56 | 4 / 13 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 128 | 24/128 (19%) | 19/128 (15%) | 0.126 | 0.181 | 51/128 (40%) | 85/128 (66%) | 11/128 (9%) | 0.222 | 13 / 11 | 2 / 9 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 128 | 24/128 (19%) | 20/128 (16%) | 0.128 | 0.183 | 51/128 (40%) | 85/128 (66%) | 11/128 (9%) | 0.217 | 11 / 11 | 2 / 9 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 128 | 22/128 (17%) | 19/128 (15%) | 0.125 | 0.185 | 51/128 (40%) | 84/128 (66%) | 12/128 (9%) | 0.232 | 3 / 3 | 2 / 8 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 128 | 21/128 (16%) | 19/128 (15%) | 0.124 | 0.190 | 52/128 (41%) | 84/128 (66%) | 12/128 (9%) | 0.222 | 6 / 8 | 2 / 8 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 128 | 22/128 (17%) | 20/128 (16%) | 0.124 | 0.190 | 52/128 (41%) | 83/128 (65%) | 12/128 (9%) | 0.225 | 6 / 12 | 2 / 8 |

### 3.5 Set p3, the 64 runs of the textbook laws

| Rule | N | True form selected | with the bound | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 64 | 49/64 (77%) | 49/64 (77%) | 0.019 | 0.060 | 50/64 (78%) | 58/64 (91%) | 0/64 (0%) | 0.019 | 0 / 0 | 2 / 6 |
| (a) J + BIC, no structure term | 64 | 52/64 (81%) | 51/64 (80%) | 0.022 | 0.043 | 56/64 (88%) | 61/64 (95%) | 0/64 (0%) | 0.019 | 8 / 8 | 2 / 8 |
| (b) J + BIC + 0.25 structure (half weight) | 64 | 53/64 (83%) | 53/64 (83%) | 0.019 | 0.045 | 55/64 (86%) | 60/64 (94%) | 0/64 (0%) | 0.019 | 5 / 1 | 2 / 6 |
| (d1) J + BIC + 0.75 structure | 64 | 47/64 (73%) | 47/64 (73%) | 0.022 | 0.066 | 48/64 (75%) | 58/64 (91%) | 0/64 (0%) | 0.020 | 0 / 2 | 2 / 6 |
| (d2) J + BIC + 1.0 structure | 64 | 48/64 (75%) | 48/64 (75%) | 0.022 | 0.066 | 48/64 (75%) | 58/64 (91%) | 0/64 (0%) | 0.020 | 0 / 3 | 2 / 6 |
| (d3) J + HQIC + 0.5 structure | 64 | 52/64 (81%) | 51/64 (80%) | 0.019 | 0.051 | 53/64 (83%) | 59/64 (92%) | 0/64 (0%) | 0.019 | 3 / 3 | 2 / 6 |
| (d4) J + AIC + 0.5 structure | 64 | 52/64 (81%) | 49/64 (77%) | 0.020 | 0.049 | 53/64 (83%) | 60/64 (94%) | 0/64 (0%) | 0.019 | 6 / 6 | 2 / 6 |
| (d5) J + 0.5 structure, no BIC term | 64 | 48/64 (75%) | 43/64 (67%) | 0.023 | 0.056 | 51/64 (80%) | 60/64 (94%) | 0/64 (0%) | 0.021 | 6 / 12 | 2 / 6 |
| (d6) J alone | 64 | 42/64 (66%) | 7/64 (11%) | 0.045 | 0.086 | 46/64 (72%) | 58/64 (91%) | 0/64 (0%) | 0.063 | 9 / 50 | 4 / 12.5 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 64 | 52/64 (81%) | 51/64 (80%) | 0.022 | 0.043 | 56/64 (88%) | 61/64 (95%) | 0/64 (0%) | 0.019 | 8 / 8 | 2 / 8 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 64 | 52/64 (81%) | 51/64 (80%) | 0.022 | 0.043 | 56/64 (88%) | 61/64 (95%) | 0/64 (0%) | 0.019 | 8 / 8 | 2 / 8 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 64 | 49/64 (77%) | 49/64 (77%) | 0.020 | 0.059 | 51/64 (80%) | 58/64 (91%) | 0/64 (0%) | 0.019 | 1 / 1 | 2 / 6 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 64 | 52/64 (81%) | 51/64 (80%) | 0.019 | 0.048 | 54/64 (84%) | 60/64 (94%) | 0/64 (0%) | 0.019 | 4 / 3 | 2 / 6 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 64 | 52/64 (81%) | 51/64 (80%) | 0.021 | 0.051 | 54/64 (84%) | 58/64 (91%) | 0/64 (0%) | 0.019 | 6 / 4 | 2 / 6 |

### 3.6 Set o (p3 and the true form), the 128 runs of the random laws

| Rule | N | True form selected | with the bound | Median error | Mean error (capped at 5) | within 0.1 | within 0.2 | above 0.5 | Median derivative error | Closer / farther than base | Median p / nodes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 128 | 64/128 (50%) | 64/128 (50%) | 0.065 | 0.121 | 74/128 (58%) | 102/128 (80%) | 6/128 (5%) | 0.080 | 0 / 0 | 2 / 8 |
| (a) J + BIC, no structure term | 128 | 72/128 (56%) | 72/128 (56%) | 0.059 | 0.108 | 81/128 (63%) | 108/128 (84%) | 6/128 (5%) | 0.055 | 14 / 9 | 2 / 9 |
| (b) J + BIC + 0.25 structure (half weight) | 128 | 67/128 (52%) | 67/128 (52%) | 0.065 | 0.118 | 75/128 (59%) | 105/128 (82%) | 6/128 (5%) | 0.077 | 5 / 4 | 2 / 8 |
| (d1) J + BIC + 0.75 structure | 128 | 62/128 (48%) | 62/128 (48%) | 0.071 | 0.127 | 70/128 (55%) | 100/128 (78%) | 7/128 (5%) | 0.096 | 2 / 4 | 2 / 8 |
| (d2) J + BIC + 1.0 structure | 128 | 60/128 (47%) | 60/128 (47%) | 0.078 | 0.138 | 67/128 (52%) | 97/128 (76%) | 8/128 (6%) | 0.105 | 2 / 11 | 2 / 7 |
| (d3) J + HQIC + 0.5 structure | 128 | 67/128 (52%) | 67/128 (52%) | 0.063 | 0.112 | 76/128 (59%) | 105/128 (82%) | 4/128 (3%) | 0.083 | 7 / 5 | 2 / 8 |
| (d4) J + AIC + 0.5 structure | 128 | 67/128 (52%) | 66/128 (52%) | 0.063 | 0.112 | 75/128 (59%) | 103/128 (80%) | 3/128 (2%) | 0.085 | 10 / 14 | 2 / 8 |
| (d5) J + 0.5 structure, no BIC term | 128 | 63/128 (49%) | 58/128 (45%) | 0.081 | 0.108 | 72/128 (56%) | 107/128 (84%) | 2/128 (2%) | 0.096 | 26 / 27 | 3 / 9 |
| (d6) J alone | 128 | 39/128 (30%) | 20/128 (16%) | 0.097 | 0.157 | 65/128 (51%) | 95/128 (74%) | 6/128 (5%) | 0.161 | 36 / 72 | 4 / 12 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 128 | 72/128 (56%) | 71/128 (55%) | 0.059 | 0.108 | 81/128 (63%) | 108/128 (84%) | 6/128 (5%) | 0.055 | 15 / 9 | 2 / 9 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 128 | 72/128 (56%) | 72/128 (56%) | 0.059 | 0.108 | 81/128 (63%) | 108/128 (84%) | 6/128 (5%) | 0.055 | 14 / 9 | 2 / 9 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 128 | 64/128 (50%) | 63/128 (49%) | 0.067 | 0.121 | 73/128 (57%) | 102/128 (80%) | 6/128 (5%) | 0.078 | 1 / 2 | 2 / 8 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 128 | 68/128 (53%) | 68/128 (53%) | 0.063 | 0.116 | 77/128 (60%) | 106/128 (83%) | 6/128 (5%) | 0.076 | 9 / 5 | 2 / 8 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 128 | 65/128 (51%) | 65/128 (51%) | 0.063 | 0.121 | 74/128 (58%) | 103/128 (80%) | 6/128 (5%) | 0.082 | 6 / 10 | 2 / 8 |

### 3.7 Set p3 outside the class, by cell: median error (within 0.2 of 80)

| Rule | strong | D9 | het | strong8 |
|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 0.317 (23) | 0.282 (28) | 0.300 (23) | 0.265 (34) |
| (a) J + BIC, no structure term | 0.308 (24) | 0.268 (29) | 0.300 (26) | 0.240 (35) |
| (b) J + BIC + 0.25 structure (half weight) | 0.315 (22) | 0.275 (28) | 0.297 (23) | 0.256 (35) |
| (d1) J + BIC + 0.75 structure | 0.317 (24) | 0.282 (28) | 0.300 (23) | 0.269 (33) |
| (d2) J + BIC + 1.0 structure | 0.326 (24) | 0.282 (28) | 0.300 (23) | 0.269 (33) |
| (d3) J + HQIC + 0.5 structure | 0.315 (21) | 0.282 (29) | 0.299 (24) | 0.223 (34) |
| (d4) J + AIC + 0.5 structure | 0.303 (23) | 0.282 (28) | 0.302 (24) | 0.213 (35) |
| (d5) J + 0.5 structure, no BIC term | 0.301 (24) | 0.299 (31) | 0.299 (24) | 0.207 (36) |
| (d6) J alone | 0.266 (30) | 0.271 (31) | 0.293 (26) | 0.205 (36) |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 0.303 (24) | 0.266 (30) | 0.310 (26) | 0.209 (36) |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 0.308 (24) | 0.268 (29) | 0.300 (26) | 0.221 (36) |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 0.308 (23) | 0.297 (29) | 0.300 (25) | 0.223 (35) |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 0.315 (22) | 0.275 (27) | 0.297 (26) | 0.256 (35) |
| (d8) base score; among candidates within 2 of the best, the lowest J | 0.317 (23) | 0.289 (29) | 0.310 (22) | 0.256 (35) |

### 3.8 Set p3 outside the class, by family: median error (within 0.2 of 64)

| Rule | wave | step | level | bump | xwave |
|---|---|---|---|---|---|
| base: J + BIC + 0.5 structure (the records) | 0.118 (56) | 0.264 (23) | 0.331 (7) | 0.247 (22) | 0.598 (0) |
| (a) J + BIC, no structure term | 0.118 (59) | 0.249 (22) | 0.328 (7) | 0.247 (26) | 0.556 (0) |
| (b) J + BIC + 0.25 structure (half weight) | 0.117 (55) | 0.254 (23) | 0.331 (7) | 0.247 (23) | 0.595 (0) |
| (d1) J + BIC + 0.75 structure | 0.118 (57) | 0.266 (23) | 0.331 (8) | 0.247 (20) | 0.599 (0) |
| (d2) J + BIC + 1.0 structure | 0.120 (57) | 0.270 (23) | 0.342 (8) | 0.247 (20) | 0.599 (0) |
| (d3) J + HQIC + 0.5 structure | 0.117 (55) | 0.255 (23) | 0.328 (7) | 0.247 (23) | 0.564 (0) |
| (d4) J + AIC + 0.5 structure | 0.113 (58) | 0.250 (24) | 0.327 (7) | 0.292 (21) | 0.543 (0) |
| (d5) J + 0.5 structure, no BIC term | 0.107 (58) | 0.245 (27) | 0.320 (8) | 0.292 (22) | 0.543 (0) |
| (d6) J alone | 0.102 (60) | 0.246 (26) | 0.291 (11) | 0.242 (26) | 0.491 (0) |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 0.117 (59) | 0.246 (24) | 0.320 (7) | 0.237 (26) | 0.556 (0) |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 0.118 (59) | 0.249 (22) | 0.325 (8) | 0.237 (26) | 0.556 (0) |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 0.116 (57) | 0.258 (25) | 0.328 (7) | 0.237 (23) | 0.595 (0) |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 0.117 (58) | 0.258 (22) | 0.331 (7) | 0.247 (23) | 0.575 (0) |
| (d8) base score; among candidates within 2 of the best, the lowest J | 0.117 (55) | 0.263 (23) | 0.331 (8) | 0.247 (23) | 0.587 (0) |

### 3.9 Laws on which a rule has the lower median error than the base rule (set p3; 16 runs per law)

| Rule | Outside (20 laws) | Random laws (8) | Textbook laws (4) |
|---|---|---|---|
| (a) J + BIC, no structure term | 13 lower, 2 higher of 20 | 3 lower, 0 higher of 8 | 2 lower, 2 higher of 4 |
| (b) J + BIC + 0.25 structure (half weight) | 8 lower, 1 higher of 20 | 1 lower, 3 higher of 8 | 2 lower, 1 higher of 4 |
| (d1) J + BIC + 0.75 structure | 4 lower, 3 higher of 20 | 1 lower, 4 higher of 8 | 0 lower, 1 higher of 4 |
| (d2) J + BIC + 1.0 structure | 4 lower, 5 higher of 20 | 1 lower, 6 higher of 8 | 0 lower, 1 higher of 4 |
| (d3) J + HQIC + 0.5 structure | 15 lower, 0 higher of 20 | 2 lower, 0 higher of 8 | 1 lower, 1 higher of 4 |
| (d4) J + AIC + 0.5 structure | 17 lower, 2 higher of 20 | 4 lower, 1 higher of 8 | 2 lower, 1 higher of 4 |
| (d5) J + 0.5 structure, no BIC term | 15 lower, 5 higher of 20 | 7 lower, 1 higher of 8 | 2 lower, 2 higher of 4 |
| (d6) J alone | 17 lower, 3 higher of 20 | 7 lower, 1 higher of 8 | 1 lower, 3 higher of 4 |
| (c1) J + BIC among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 15 lower, 2 higher of 20 | 4 lower, 0 higher of 8 | 2 lower, 2 higher of 4 |
| (c2) J + BIC among candidates with J <= chi2(K, 0.95) [proxy screen] | 14 lower, 1 higher of 20 | 4 lower, 0 higher of 8 | 2 lower, 2 higher of 4 |
| (c3) base score among candidates with J <= chi2(K - p, 0.95) [proxy screen] | 10 lower, 1 higher of 20 | 1 lower, 0 higher of 8 | 1 lower, 1 higher of 4 |
| (d7) J + BIC; among candidates within 2 of the best, the fewest nodes | 9 lower, 2 higher of 20 | 3 lower, 3 higher of 8 | 1 lower, 1 higher of 4 |
| (d8) base score; among candidates within 2 of the best, the lowest J | 12 lower, 0 higher of 20 | 3 lower, 3 higher of 8 | 2 lower, 1 higher of 4 |

For scale, the candidate of p3 closest to the law in each run (an oracle no rule can reach): median error 0.139 over 512, 0.205 outside, 0.060 on the random laws; within 0.2 326/512 (64%), 155/320 (48%) and 107/128 (84%).

## 4. Derivative accuracy (exploratory tabulation, not pre-specified)

Median over runs of the error of the derivative with respect to log x (RMS over a grid between the 5th and 95th percentiles of x, divided by the RMS of the true derivative), from `analysis.jsonl`. In brackets: runs with a derivative error at most 0.2.

| Runs | N | p3 (final procedure) | c1 (one search) | b (templates) | penalized sieve | cross-validated sieve | control-function spline | kernel IV, tuned | RKHS minimax | p3 closer than pen | p3 closer than cf |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside, all cells | 320 | 0.755 [16] | 0.784 [16] | 0.851 [16] | 0.588 [3] | 0.757 [13] | 0.438 [58] | 0.628 [19] | 0.665 [15] | 138/320 | 26/320 |
| outside, strong | 80 | 0.818 [4] | 0.835 [4] | 0.851 [4] | 0.584 [1] | 0.742 [3] | 0.411 [18] | 0.676 [4] | 0.605 [4] | 27/80 | 4/80 |
| outside, D9 | 80 | 0.731 [4] | 0.745 [4] | 0.855 [4] | 0.567 [0] | 0.784 [3] | 0.411 [18] | 0.597 [4] | 0.776 [1] | 28/80 | 2/80 |
| outside, het | 80 | 0.835 [4] | 0.797 [4] | 0.876 [4] | 0.694 [0] | 0.916 [2] | 0.497 [4] | 0.602 [5] | 0.622 [7] | 45/80 | 12/80 |
| outside, strong8 | 80 | 0.699 [4] | 0.809 [4] | 0.840 [4] | 0.552 [2] | 0.529 [5] | 0.409 [18] | 0.626 [6] | 0.658 [3] | 38/80 | 8/80 |
| inside, all cells | 192 | 0.079 [110] | 0.082 [108] | 0.169 [100] | 0.547 [20] | 0.366 [55] | 0.177 [117] | 0.326 [58] | 0.373 [47] | 161/192 | 112/192 |
| inside, strong | 48 | 0.142 [26] | 0.142 [26] | 0.204 [24] | 0.600 [4] | 0.377 [15] | 0.136 [37] | 0.333 [15] | 0.359 [14] | 42/48 | 22/48 |
| inside, D9 | 48 | 0.099 [25] | 0.139 [25] | 0.200 [24] | 0.550 [4] | 0.365 [14] | 0.137 [36] | 0.351 [13] | 0.612 [6] | 38/48 | 22/48 |
| inside, het | 48 | 0.072 [26] | 0.087 [25] | 0.244 [20] | 0.559 [3] | 0.606 [5] | 0.376 [12] | 0.399 [11] | 0.347 [12] | 43/48 | 41/48 |
| inside, strong8 | 48 | 0.031 [33] | 0.031 [32] | 0.089 [32] | 0.432 [9] | 0.287 [21] | 0.166 [32] | 0.277 [19] | 0.336 [15] | 38/48 | 27/48 |
| inside, random laws | 128 | 0.225 [60] | 0.233 [58] | 0.270 [50] | 0.569 [11] | 0.423 [27] | 0.194 [71] | 0.401 [22] | 0.431 [24] | 99/128 | 65/128 |
| inside, random laws, strong | 32 | 0.243 [15] | 0.255 [15] | 0.270 [13] | 0.623 [3] | 0.377 [8] | 0.161 [24] | 0.363 [6] | 0.386 [8] | 27/32 | 12/32 |
| inside, random laws, D9 | 32 | 0.253 [13] | 0.253 [13] | 0.256 [12] | 0.550 [2] | 0.437 [7] | 0.163 [23] | 0.447 [4] | 0.652 [3] | 22/32 | 11/32 |
| inside, random laws, het | 32 | 0.211 [15] | 0.217 [14] | 0.279 [9] | 0.578 [1] | 0.658 [2] | 0.415 [4] | 0.460 [2] | 0.360 [6] | 28/32 | 29/32 |
| inside, random laws, strong8 | 32 | 0.155 [17] | 0.201 [16] | 0.211 [16] | 0.432 [5] | 0.352 [10] | 0.182 [20] | 0.316 [10] | 0.429 [7] | 22/32 | 13/32 |
| inside, textbook laws | 64 | 0.019 [50] | 0.019 [50] | 0.019 [50] | 0.408 [9] | 0.249 [28] | 0.076 [46] | 0.166 [36] | 0.324 [23] | 62/64 | 47/64 |
| inside, textbook laws, strong | 16 | 0.022 [11] | 0.030 [11] | 0.030 [11] | 0.385 [1] | 0.294 [7] | 0.059 [13] | 0.180 [9] | 0.294 [6] | 15/16 | 10/16 |
| inside, textbook laws, D9 | 16 | 0.019 [12] | 0.019 [12] | 0.021 [12] | 0.579 [2] | 0.224 [7] | 0.072 [13] | 0.142 [9] | 0.469 [3] | 16/16 | 11/16 |
| inside, textbook laws, het | 16 | 0.016 [11] | 0.016 [11] | 0.016 [11] | 0.408 [2] | 0.417 [3] | 0.261 [8] | 0.165 [9] | 0.293 [6] | 15/16 | 12/16 |
| inside, textbook laws, strong8 | 16 | 0.010 [16] | 0.010 [16] | 0.010 [16] | 0.460 [4] | 0.118 [11] | 0.053 [12] | 0.146 [9] | 0.250 [8] | 16/16 | 14/16 |

The same for the error of the level (error in the sample), for comparison:

| Runs | N | p3 (final procedure) | c1 (one search) | b (templates) | penalized sieve | cross-validated sieve | control-function spline | kernel IV, tuned | RKHS minimax |
|---|---|---|---|---|---|---|---|---|---|
| outside, all cells | 320 | 0.295 [108] | 0.303 [102] | 0.512 [76] | 0.251 [132] | 0.385 [90] | 0.181 [178] | 0.304 [115] | 0.299 [91] |
| outside, strong | 80 | 0.317 [23] | 0.331 [24] | 0.519 [20] | 0.260 [35] | 0.384 [22] | 0.141 [53] | 0.320 [28] | 0.278 [25] |
| outside, D9 | 80 | 0.282 [28] | 0.297 [27] | 0.516 [20] | 0.254 [32] | 0.406 [22] | 0.142 [54] | 0.308 [28] | 0.335 [17] |
| outside, het | 80 | 0.300 [23] | 0.321 [22] | 0.514 [12] | 0.326 [23] | 0.513 [9] | 0.323 [15] | 0.363 [28] | 0.284 [24] |
| outside, strong8 | 80 | 0.265 [34] | 0.295 [29] | 0.504 [24] | 0.195 [42] | 0.241 [37] | 0.130 [56] | 0.265 [31] | 0.274 [25] |
| inside, all cells | 192 | 0.068 [141] | 0.081 [139] | 0.122 [124] | 0.211 [91] | 0.181 [103] | 0.071 [161] | 0.229 [86] | 0.169 [109] |
| inside, strong | 48 | 0.118 [34] | 0.118 [33] | 0.120 [31] | 0.215 [22] | 0.197 [25] | 0.059 [46] | 0.245 [21] | 0.158 [31] |
| inside, D9 | 48 | 0.095 [33] | 0.107 [32] | 0.123 [32] | 0.216 [21] | 0.197 [24] | 0.058 [47] | 0.267 [20] | 0.225 [20] |
| inside, het | 48 | 0.061 [34] | 0.072 [35] | 0.195 [25] | 0.242 [19] | 0.330 [14] | 0.260 [20] | 0.299 [17] | 0.149 [30] |
| inside, strong8 | 48 | 0.023 [40] | 0.023 [39] | 0.065 [36] | 0.136 [29] | 0.104 [40] | 0.050 [48] | 0.165 [28] | 0.140 [28] |
| inside, random laws | 128 | 0.125 [83] | 0.127 [81] | 0.197 [67] | 0.247 [52] | 0.225 [56] | 0.081 [104] | 0.320 [41] | 0.206 [61] |
| inside, random laws, strong | 32 | 0.133 [20] | 0.133 [19] | 0.163 [17] | 0.241 [12] | 0.223 [13] | 0.070 [30] | 0.312 [11] | 0.174 [18] |
| inside, random laws, D9 | 32 | 0.131 [19] | 0.127 [18] | 0.194 [18] | 0.249 [11] | 0.227 [13] | 0.072 [31] | 0.388 [9] | 0.291 [9] |
| inside, random laws, het | 32 | 0.121 [20] | 0.124 [21] | 0.261 [12] | 0.309 [10] | 0.374 [6] | 0.304 [11] | 0.400 [6] | 0.188 [18] |
| inside, random laws, strong8 | 32 | 0.111 [24] | 0.147 [23] | 0.141 [20] | 0.136 [19] | 0.134 [24] | 0.056 [32] | 0.212 [15] | 0.201 [16] |
| inside, textbook laws | 64 | 0.019 [58] | 0.019 [58] | 0.019 [57] | 0.136 [39] | 0.104 [47] | 0.045 [57] | 0.117 [45] | 0.134 [48] |
| inside, textbook laws, strong | 16 | 0.024 [14] | 0.029 [14] | 0.029 [14] | 0.127 [10] | 0.108 [12] | 0.039 [16] | 0.126 [10] | 0.127 [13] |
| inside, textbook laws, D9 | 16 | 0.022 [14] | 0.022 [14] | 0.024 [14] | 0.145 [10] | 0.103 [11] | 0.040 [16] | 0.117 [11] | 0.166 [11] |
| inside, textbook laws, het | 16 | 0.020 [14] | 0.020 [14] | 0.020 [13] | 0.136 [9] | 0.218 [8] | 0.157 [9] | 0.152 [11] | 0.136 [12] |
| inside, textbook laws, strong8 | 16 | 0.009 [16] | 0.009 [16] | 0.009 [16] | 0.129 [10] | 0.063 [16] | 0.025 [16] | 0.085 [13] | 0.111 [12] |

Derivative of p3 inside the class by whether the selected formula has the true form:

| Laws | p3 | N | Median derivative error p3 | pen | cf | Median level error p3 |
|---|---|---|---|---|---|---|
| random laws | true form selected | 22 | 0.008 | 0.425 | 0.137 | 0.013 |
| random laws | not selected | 106 | 0.273 | 0.585 | 0.198 | 0.179 |
| textbook laws | true form selected | 49 | 0.011 | 0.350 | 0.063 | 0.012 |
| textbook laws | not selected | 15 | 0.423 | 0.813 | 0.236 | 0.200 |

## 5. Where accuracy is lost inside the class (exploratory, not pre-specified)

### 5.1 Set p3 on the random laws: generation, selection, estimation

| Stage | Runs | Median error p3 | within 0.2 | within 0.1 | Median error of the closest candidate of p3 | Median error of o | Median error of the fitted true form (from o) | Fitted true form within 0.2 |
|---|---|---|---|---|---|---|---|---|
| true form not in the set | 89/128 (70%) | 0.187 | 49/89 (55%) | 20/89 (22%) | 0.115 | 0.117 | 0.047 | 83/89 (93%) |
| true form in the set, not selected | 17/128 (13%) | 0.051 | 12/17 (71%) | 11/17 (65%) | 0.030 | 0.032 | 0.011 | 17/17 (100%) |
| true form selected | 22/128 (17%) | 0.013 | 22/22 (100%) | 21/22 (95%) | 0.013 | 0.013 | 0.013 | 22/22 (100%) |

Over the 128 runs: median error of p3 0.125 (within 0.2: 83/128 (65%)); of o 0.065 (102/128 (80%)); of the fitted true form in every run 0.032 (122/128 (95%)); of the penalized sieve 0.247 (52/128 (41%)); of the control-function spline 0.081 (104/128 (81%)).

### 5.2 The fitted true form by law and cell: the estimation floor

Error of the inserted true form after its GMM refit (whether or not it is selected), 16 runs per law, 32 per cell and law group. "Refit above the law": J of the refit exceeds J at the law's own constants (a local minimum or a bound).

| Law | Expression | Median error of the fitted true form | Max | within 0.2 | within 0.1 | Refit above the law | At the bound | o selects the true form | p3 holds the true form | p3 selects it | Median error p3 | Median error o |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| g01 | `x0**0.4 - x0 + 2.2` | 0.005 | 0.013 | 16/16 (100%) | 16/16 (100%) | 0/16 (0%) | 0/16 (0%) | 14/16 (88%) | 14/16 (88%) | 6/16 (38%) | 0.016 | 0.005 |
| g02 | `exp((x0 - 2.6)/(x0 + 1.7))` | 0.052 | 0.129 | 16/16 (100%) | 13/16 (81%) | 0/16 (0%) | 0/16 (0%) | 3/16 (19%) | 0/16 (0%) | 0/16 (0%) | 0.230 | 0.230 |
| g03 | `2.5 + 1.06471073699243/x0**x0` | 0.039 | 0.104 | 16/16 (100%) | 15/16 (94%) | 0/16 (0%) | 0/16 (0%) | 15/16 (94%) | 5/16 (31%) | 2/16 (12%) | 0.337 | 0.039 |
| g04 | `log((x0 + 1.7)**(-2.9))` | 0.015 | 0.036 | 16/16 (100%) | 16/16 (100%) | 0/16 (0%) | 0/16 (0%) | 15/16 (94%) | 16/16 (100%) | 14/16 (88%) | 0.015 | 0.015 |
| g05 | `(x0 + 0.693147180559945)**(0.434782608695652/x0**1.2)` | 0.169 | 0.379 | 10/16 (62%) | 3/16 (19%) | 0/16 (0%) | 0/16 (0%) | 9/16 (56%) | 0/16 (0%) | 0/16 (0%) | 0.446 | 0.330 |
| g06 | `1.49182469764127/(x0*(2.6**x0 + 2.22554092849247))` | 0.013 | 0.056 | 16/16 (100%) | 16/16 (100%) | 0/16 (0%) | 3/16 (19%) | 0/16 (0%) | 0/16 (0%) | 0/16 (0%) | 0.044 | 0.044 |
| g07 | `-1.4*(x0 + 2.2)**(1.1 - x0)` | 0.042 | 0.066 | 16/16 (100%) | 16/16 (100%) | 0/16 (0%) | 0/16 (0%) | 1/16 (6%) | 0/16 (0%) | 0/16 (0%) | 0.124 | 0.124 |
| g08 | `0.8**x0*(1.9 - x0) - 1.4` | 0.069 | 0.155 | 16/16 (100%) | 13/16 (81%) | 0/16 (0%) | 0/16 (0%) | 7/16 (44%) | 4/16 (25%) | 0/16 (0%) | 0.221 | 0.177 |

| Cell | Median error of the fitted true form | within 0.2 | within 0.1 | Refit above the law | o selects the true form | p3 holds the true form | p3 selects it |
|---|---|---|---|---|---|---|---|
| strong | 0.048 | 29/32 (91%) | 25/32 (78%) | 0/32 (0%) | 12/32 (38%) | 8/32 (25%) | 3/32 (9%) |
| D9 | 0.046 | 29/32 (91%) | 24/32 (75%) | 0/32 (0%) | 16/32 (50%) | 11/32 (34%) | 8/32 (25%) |
| het | 0.025 | 32/32 (100%) | 29/32 (91%) | 0/32 (0%) | 15/32 (47%) | 12/32 (38%) | 7/32 (22%) |
| strong8 | 0.019 | 32/32 (100%) | 30/32 (94%) | 0/32 (0%) | 21/32 (66%) | 8/32 (25%) | 4/32 (12%) |

### 5.3 Equivalent or nearly equivalent forms not counted as the true form

Set p3, random laws: the selected formula does not have the true form in 106 of 128 runs. Among those its error is at most 0.02 in 16, at most 0.05 in 21, at most 0.1 in 31, at most 0.2 in 61; above 0.2 in 45.
Candidates of p3 that reproduce the law exactly with more constants than the law (true form without the bound, not with it): 138 candidates in 37 runs; selected in 2 runs.
Runs in which p3 holds a candidate without the true form whose fit is within 0.05 of the law: 44 of 128. The test of form refits a candidate to the noise-free law and asks for a relative error below 1e-4, so a form that approximates the law closely over the sample without being algebraically equal to it is not the true form; the counts above say how often such a form is what the procedure returns.

| Law | p3 does not select the true form | Median error of those | within 0.1 | within 0.2 | selected from the templates | from a search |
|---|---|---|---|---|---|---|
| g01 | 10/16 (62%) | 0.016 | 10/10 (100%) | 10/10 (100%) | 0 | 10 |
| g02 | 16/16 (100%) | 0.230 | 0/16 (0%) | 7/16 (44%) | 10 | 6 |
| g03 | 14/16 (88%) | 0.374 | 3/14 (21%) | 4/14 (29%) | 4 | 10 |
| g04 | 2/16 (12%) | 0.084 | 2/2 (100%) | 2/2 (100%) | 0 | 2 |
| g05 | 16/16 (100%) | 0.446 | 0/16 (0%) | 1/16 (6%) | 14 | 2 |
| g06 | 16/16 (100%) | 0.044 | 15/16 (94%) | 16/16 (100%) | 8 | 8 |
| g07 | 16/16 (100%) | 0.124 | 1/16 (6%) | 16/16 (100%) | 5 | 11 |
| g08 | 16/16 (100%) | 0.221 | 0/16 (0%) | 5/16 (31%) | 4 | 12 |

### 5.4 Set o on the textbook laws

The selected formula of o does not have the true form in 15 of 64 runs of the textbook laws (by law: {'kink': 11, 'log': 1, 'saturation': 3}; by cell: {'strong': 6, 'D9': 4, 'het': 5}). Median error of the selected formula in those runs 0.200; within 0.2 in 9.

## 6. Reading (exploratory, not pre-specified; written into the script after its tables had been seen)

- The misses of set o are not failures of the refit. The J of the fitted true form is never above the J at the law's own constants (0 of 128), no J is non-finite, a constant of the fitted true form is at the bound in 3 of 128 runs (one law), and copies of the true form refitted from different starts agree. The fitted true form is within 0.2 of the law in 122 of 128 runs.
- In 45 of the 64 misses the true form has the lower J and loses on the penalties: on J + BIC already in 31 (the selected formula has fewer constants and a J higher by less than ln n per constant saved), and only with the structure term in 14. In the other 19 another form has the lower J in the sample. Near-ties are rare.
- Harm: 20 of the 64 misses return a function above 0.2 where the fitted true form is within 0.2 (by law: {'g02': 9, 'g03': 1, 'g08': 6, 'g05': 4}); 41 are within 0.2 and 18 within 0.1; the selected function is closer than the fitted true form in 2. Two laws (g06, g07) account for 31 misses, all within 0.2: in most of them a formula with one or two constants approximates a law with three.
- Counterfactual rules (median error, runs within 0.2). Set p3, all 512 runs: base 0.201, 249/512; without the structure term 0.197, 260/512; J alone 0.190, 267/512. Outside the class (320): base 0.295, 108/320; without the structure term 0.288, 114/320; J alone 0.263, 123/320. Inside (192): base 0.068, 141/192; without the structure term 0.062, 146/192; J alone 0.091, 144/192. Set o, random laws (128), true form selected: base 64, without the structure term 72, J alone 39. Dropping the structure term lowers the median error and raises the count within 0.2 over all runs, outside and inside, by a few runs (on the random laws alone the median does not fall: sections 3.4 and 3.5); dropping every penalty helps outside and hurts inside (the derivative most). No rule built from the saved scores brings the selection of the true form in o near 80%: the limit is the BIC term at these sample sizes, not the structure term.
- For p3 on the random laws the larger loss is upstream of the selection: the true form is absent from the set in 89 of 128 runs, and where it is absent the closest candidate of the set is itself farther from the law than the fitted true form would be (section 5.1).
