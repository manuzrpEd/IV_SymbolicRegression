# Phase 20: the food-at-home application with coherent survey weighting (not pre-specified)

Written by `experiments/phase20_weighted.py`, whose docstring is the specification. All 32,007 households. Cells are named by (search, moments): U unweighted, W with the expansion factors. UU and UW are the saved analyses of Phase 17; WW is the coherent weighted procedure.

Weighted search: 8 formulas on the front in 385 s; the unweighted front has 9; 4 forms are on both.

- Weighted front: `0.3555`; `0.8376**x0`; `2.119 - log(x0)`; `1.12 - 0.1304*x0`; `-320.5/(-exp(x0) - 536.6)`; `-320.4/(-exp(Max(2.718281828459045, x0)) - 536.6)`; `-329.6/(-exp(x0) - 520.0) - 0.1017/x0`; `-1.521*exp(-x0) - 321.2/(-exp(x0) - 526.7)`
- Unweighted front (saved): `0.3547`; `0.8363**x0`; `2.111 - log(x0)`; `1.087 - 0.1257*x0`; `2.124 - log(Max(5.328304733712185, x0))`; `-0.2998*x0 + log(x0) + 0.3444`; `Max(0.1157, -0.3095*x0 + log(x0) + 0.4006)`; `Max(0.1096, -0.3095*x0 + log(x0) + 0.4006)`; `Max(0.1183, -0.3715*x0 + 1.434*log(x0))`

## Selection, report and check

| Cell (search, moments) | Selected formula | S (critical) | Verdict | Forms not rejected | Check, unweighted: deviation (Wald statistic, p; not clustered) | Check, weighted: deviation (Wald statistic, p; clustered by sampling unit) | Verdict after the check of the cell |
|---|---|---|---|---|---|---|---|
| UU | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 (46.2) | concordant | 1 of 18 | 0.026 (23.3, 0.0001) | 0.032 (16.9, 0.0020) | concordant |
| UW | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` | 41.3 (46.2) | concordant | 2 of 18 | 0.029 (29.7, <0.0001) | 0.036 (21.4, 0.0003) | concordant |
| WU | `2.111 - log(x0)` | 62.9 (46.2) | rejected | 0 of 18 | 0.026 (54.1, <0.0001) | 0.028 (30.0, <0.0001) | rejected |
| WW | `2.118 - log(x0)` | 69.7 (46.2) | rejected | 0 of 18 | 0.026 (54.1, <0.0001) | 0.028 (30.0, <0.0001) | rejected |

The deviation is the root mean square of what a spline in log expenditure still explains of the residual, in standard deviations of the fitted function; the Wald statistic tests that it is zero (chi-squared with 4 degrees of freedom). With 32,007 households the Wald test rejects deviations of about 0.03 standard deviations with and without weights (p below 0.01 in every row, for both versions): the small p-values are not particular to the weighted check. The rule of the method does not use the Wald test; it withholds a positive verdict when the deviation exceeds 0.10, the threshold of the simulations, and no deviation here is above 0.04. A deviation that is statistically distinguishable from zero and far below the threshold is what the rule is meant to let pass at this sample size; it also means that none of these formulas is the conditional mean exactly under the control-function condition.

- UU, forms not rejected at their S minimizers: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9)
- UW, forms not rejected at their S minimizers: `Max(0.1102, -0.3565*x0 + log(x0) + 0.6796)` (S 41.3); `Max(0.135, -0.5304*x0 + 1.963*log(x0))` (S 42.4)
- WU, forms not rejected at their S minimizers: none
- WW, forms not rejected at their S minimizers: none

## Functionals of the selected formula and of the non-rejected forms

Brackets: 2.5th and 97.5th percentiles of the bootstrap of the scheme, conditional on the selected form.

| Cell | Share at the median | psu bootstrap | stratified bootstrap | range over the non-rejected forms | Elasticity at the median | psu bootstrap | stratified bootstrap | range over the non-rejected forms | f'' at p25, p50, p75 (selected) | Sieve: share, elasticity |
|---|---|---|---|---|---|---|---|---|---|---|
| UU | 0.361 | – | – | 0.361 to 0.361 | 0.495 | – | – | 0.494 to 0.494 | -, -, - | 0.350, 0.373 |
| UW | 0.363 | [0.358, 0.367] (200) | [0.359, 0.366] (200) | 0.363 to 0.366 | 0.496 | [0.469, 0.522] (200) | [0.467, 0.527] (200) | 0.469 to 0.490 | -, -, - | 0.360, 0.208 |
| WU | 0.352 | – | – | – | 0.510 | – | – | – | +, +, + | 0.350, 0.373 |
| WW | 0.354 | – | – | – | 0.516 | – | – | – | +, +, + | 0.360, 0.208 |

The number in parentheses is the number of replications used.

Two bootstraps of the cell UW with the same scheme (sampling units drawn from the whole sample, the constants of the selected form refitted) exist and differ only in their random draws: that of `phase17_enigh.py` (generator seed 20261209, 200 replications; the one that `uncertainty.md` and the tables of the functionals quote) gives the share [0.359, 0.367] and the elasticity [0.470, 0.526]; the psu bootstrap of this script (seed 20261219, 200 replications; drawn so that the stratified scheme has a comparison made by the same code) gives [0.358, 0.367] and [0.469, 0.522]. The Monte Carlo standard deviation of an end of a percentile interval from 200 replications is 0.0006 and 0.0003 for the share and 0.003 and 0.004 for the elasticity (lower and upper end), so the two intervals agree to within the noise of 200 draws.

Design in the sample: 9003 sampling units in 558 strata; units per stratum: median 8, maximum 138; 12 strata have one unit (36 households; kept fixed by the stratified scheme) and 57 have two.

Ratio of the bootstrap standard deviations, stratified / psu:

- UW: share at the median 0.89, elasticity at the median 1.04, p75 − p25 1.05 (200 and 200 replications).

## Weighted search against unweighted search (both with weighted moments)

- Same selected form: False; verdicts: concordant (UW), rejected (WW); after the weighted check: concordant (UW), rejected (WW).
- share at the median: 0.363 (UW), 0.354 (WW), difference -0.010.
- elasticity at the median: 0.496 (UW), 0.516 (WW), difference +0.020.
- p75 − p25: -0.145 (UW), -0.136 (WW), difference +0.010.

## Timings

- analyse:UU: 14 s
- analyse:UW: 3 s
- boot:UW:psu:B6: 41 s (6 replications)
- boot:UW:stratified:B6: 35 s (6 replications)
- analyse:WU: 321 s
- analyse:WW: 322 s
- boot:UW:psu: 831 s (200 replications)
- boot:UW:stratified: 838 s (200 replications)
