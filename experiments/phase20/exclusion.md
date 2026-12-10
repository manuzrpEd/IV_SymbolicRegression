# Phase 20: the food-at-home application under a bounded violation of the exclusion restriction (not pre-specified)

Written by `experiments/phase20_exclusion.py`, whose docstring fixes the directions and the grid. E[u | Z] = γ ψ(Z); each row is the unchanged procedure applied to y − γ ψ(Z), with the same candidates (the saved front and the templates; no new search). All 32,007 households, unweighted, clustered by sampling unit. γ is in percentage points of the budget share per standard deviation of ψ.

Units run: 17 of 17. The unit γ = 0 reproduces the saved analysis of `phase17/enigh_use.json` (same form, verdict and S): True.

## Direction lin: ψ = standardized log earnings

Reduced-form slope of the share on ψ: -5.39 percentage points per standard deviation.

| γ (pp) | γ / reduced-form slope | Selected formula | S (critical) | Verdict | Check | After the check | Forms not rejected | Share at the median | Elasticity at the median | f'' at p25, p50, p75: selected | among the non-rejected forms | WL S | Quadratic S | Sieve: share, elasticity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| -2 | +0.37 | `Max(0.1658, -0.4183*x0 + 1.589*log(x0))` | 144.6 (46.2) | rejected | 0.030 | rejected | 0 of 18 | 0.366 | 0.604 | -, -, - | –, –, – | 192.8 (rejected) | 192.8 (rejected) | 0.349, 0.450 |
| -1 | +0.19 | `Max(0.1444, -0.4632*x0 + 1.737*log(x0))` | 66.8 (46.2) | rejected | 0.033 | rejected | 0 of 18 | 0.365 | 0.550 | -, -, - | –, –, – | 106.3 (rejected) | 103.2 (rejected) | 0.349, 0.412 |
| -0.5 | +0.09 | `Max(0.1245, -0.3435*x0 + log(x0) + 0.5968)` | 45.8 (46.2) | concordant | 0.028 | concordant | 1 of 18 | 0.362 | 0.526 | -, -, - | -, -, - | 80.1 (rejected) | 72.1 (rejected) | 0.350, 0.392 |
| -0.25 | +0.05 | `Max(0.1196, -0.3492*x0 + log(x0) + 0.6301)` | 40.0 (46.2) | concordant | 0.027 | concordant | 1 of 18 | 0.361 | 0.510 | -, -, - | -, -, - | 73.1 (rejected) | 61.5 (rejected) | 0.350, 0.383 |
| +0 | 0 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 (46.2) | concordant | 0.026 | concordant | 1 of 18 | 0.361 | 0.495 | -, -, - | -, -, - | 70.5 (rejected) | 54.2 (rejected) | 0.350, 0.373 |
| +0.25 | -0.05 | `Max(0.1097, -0.3604*x0 + log(x0) + 0.6949)` | 42.0 (46.2) | concordant | 0.024 | concordant | 1 of 18 | 0.361 | 0.479 | -, -, - | -, -, - | 72.1 (rejected) | 50.1 (rejected) | 0.350, 0.364 |
| +0.5 | -0.09 | `Max(0.1059, -0.3666*x0 + log(x0) + 0.7309)` | 49.2 (46.2) | rejected | 0.023 | rejected | 0 of 18 | 0.361 | 0.462 | -, -, - | –, –, – | 77.6 (rejected) | 49.0 (rejected) | 0.356, 0.439 |
| +1 | -0.19 | `0.02446*x0**2 - 0.486*x0 + 2.345` | 53.8 (46.2) | rejected | 0.017 | rejected | 0 of 18 | 0.348 | 0.420 | +, +, + | –, –, – | 98.1 (rejected) | 53.2 (rejected) | 0.355, 0.421 |
| +2 | -0.37 | `0.02963*x0**2 - 0.5675*x0 + 2.642` | 77.9 (46.2) | rejected | 0.015 | rejected | 0 of 18 | 0.346 | 0.355 | +, +, + | –, –, – | 161.3 (rejected) | 76.3 (rejected) | 0.353, 0.385 |

Non-rejected forms at their S minimizers:

- γ = -2: none
- γ = -1: none
- γ = -0.5: `Max(0.1235, -0.3436*x0 + log(x0) + 0.5973)` (S 45.8, elasticity at the median 0.526)
- γ = -0.25: `Max(0.1188, -0.3493*x0 + log(x0) + 0.6304)` (S 40.0, elasticity at the median 0.510)
- γ = +0: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, elasticity at the median 0.494)
- γ = +0.25: `Max(0.1098, -0.361*x0 + log(x0) + 0.6985)` (S 42.0, elasticity at the median 0.477)
- γ = +0.5: none
- γ = +1: none
- γ = +2: none

## Direction sq: ψ = its square, standardized

Reduced-form slope of the share on ψ: +0.17 percentage points per standard deviation.

| γ (pp) | γ / reduced-form slope | Selected formula | S (critical) | Verdict | Check | After the check | Forms not rejected | Share at the median | Elasticity at the median | f'' at p25, p50, p75: selected | among the non-rejected forms | WL S | Quadratic S | Sieve: share, elasticity |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| -2 | -11.92 | `3.353*x0*exp(-0.696955647652166*x0)` | 151.8 (46.2) | rejected | 0.031 | rejected | 0 of 18 | 0.340 | 0.475 | +, +, + | –, –, – | 274.1 (rejected) | 144.4 (rejected) | 0.352, 0.512 |
| -1 | -5.96 | `0.02585*x0**2 - 0.4816*x0 + 2.272` | 93.3 (46.2) | rejected | 0.019 | rejected | 0 of 18 | 0.347 | 0.478 | +, +, + | –, –, – | 155.4 (rejected) | 92.2 (rejected) | 0.355, 0.484 |
| -0.5 | -2.98 | `Max(0.1289, -0.357*x0 + log(x0) + 0.6741)` | 66.7 (46.2) | rejected | 0.026 | rejected | 0 of 18 | 0.360 | 0.487 | -, -, - | –, –, – | 101.2 (rejected) | 65.9 (rejected) | 0.349, 0.370 |
| -0.25 | -1.49 | `Max(0.122, -0.356*x0 + log(x0) + 0.6691)` | 48.3 (46.2) | rejected | 0.026 | rejected | 0 of 18 | 0.361 | 0.491 | -, -, - | –, –, – | 81.2 (rejected) | 56.7 (rejected) | 0.349, 0.372 |
| +0 | 0 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 (46.2) | concordant | 0.026 | concordant | 1 of 18 | 0.361 | 0.495 | -, -, - | -, -, - | 70.5 (rejected) | 54.2 (rejected) | 0.350, 0.373 |
| +0.25 | +1.49 | `Max(0.1063, -0.3534*x0 + log(x0) + 0.6545)` | 42.1 (46.2) | concordant | 0.029 | concordant | 1 of 18 | 0.362 | 0.499 | -, -, - | -, -, - | 72.4 (rejected) | 62.0 (rejected) | 0.351, 0.375 |
| +0.5 | +2.98 | `Max(0.09764, -0.3521*x0 + log(x0) + 0.6475)` | 57.5 (46.2) | rejected | 0.031 | rejected | 0 of 18 | 0.362 | 0.503 | -, -, - | –, –, – | 86.5 (rejected) | 80.1 (rejected) | 0.351, 0.376 |
| +1 | +5.96 | `Max(0.08225, -0.3521*x0 + log(x0) + 0.6489)` | 106.1 (46.2) | rejected | 0.028 | rejected | 0 of 18 | 0.363 | 0.505 | -, -, - | –, –, – | 132.3 (rejected) | 130.0 (rejected) | 0.353, 0.379 |
| +2 | +11.92 | `Max(0.04792, -0.3542*x0 + log(x0) + 0.6633)` | 208.4 (46.2) | rejected | 0.033 | rejected | 0 of 18 | 0.366 | 0.502 | -, -, - | –, –, – | 227.8 (rejected) | 227.8 (rejected) | 0.356, 0.385 |

Non-rejected forms at their S minimizers:

- γ = -2: none
- γ = -1: none
- γ = -0.5: none
- γ = -0.25: none
- γ = +0: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, elasticity at the median 0.494)
- γ = +0.25: `Max(0.1058, -0.3536*x0 + log(x0) + 0.6561)` (S 42.1, elasticity at the median 0.499)
- γ = +0.5: none
- γ = +1: none
- γ = +2: none

## The quadratic against the Working–Leser line

In two rows above the S statistic of the quadratic equals that of the line to the digit printed (lin γ = -2; sq γ = +2). The line is nested in the quadratic, so the minima coincide only where the S-minimizing coefficient of the squared term is zero. The table repeats the two tests of each unit and keeps the constants at the S minimizers (written by `--part quad`). "S, longer search": the statistic of the quadratic minimized again with tight tolerances from its own minimizer and from the line's minimizer with a zero squared term.

| Unit | S, line | S, quadratic | reproduce the analysis | S, longer search | Line minus quadratic | Coefficient of x0² at the S minimizer | at the two-step fit |
|---|---|---|---|---|---|---|---|
| lin:-2 | 192.757 | 192.757 | yes | 192.757 | 0.000 | -0.00003 | -0.00341 |
| lin:-1 | 106.321 | 103.246 | yes | 103.246 | 3.075 | +0.00694 | +0.00649 |
| sq:+1 | 132.294 | 130.000 | yes | 130.000 | 2.294 | +0.00631 | +0.00287 |
| sq:+2 | 227.815 | 227.794 | yes | 227.794 | 0.022 | +0.00066 | -0.01049 |

Line minus quadratic in the analyses of all 17 units: lin:-2 0.00, sq:+2 0.02, sq:+1 2.29, lin:-1 3.08, sq:+0.5 6.44, lin:-0.5 7.98, sq:+0.25 10.45, lin:-0.25 11.67, lin:+0 16.31, lin:+0.25 21.97, sq:-0.25 24.52, lin:+0.5 28.66, sq:-0.5 35.36, lin:+1 44.89, sq:-1 63.23, lin:+2 84.94, sq:-2 129.72.

Reading. The S-minimizing coefficient of the squared term falls towards zero as γ moves to -2 in the linear direction and to +2 in the square direction (the last two columns; the two-step estimate of the same coefficient changes sign there), and at those two grid points the S-minimizing quadratic is, to the precision of the statistic, the line: the quadratic adds nothing to it (lin:-2: a difference of 0.000, sq:+2: a difference of 0.022). The equality is a property of the two nested tests at those values of γ and not a failure of the minimization or a constant at a bound: the values of the analysis are reproduced, the constants are interior, and the longer search from two starts does not lower the statistic of the quadratic. No other row is affected: in the other 15 units the statistic of the quadratic is below that of the line by at least 2.3. Both forms are rejected in every row either way.

## At which |γ| each conclusion first changes

Smallest |γ| of the grid (0.25, 0.5, 1, 2 percentage points) at which the statement becomes true; "never": at none of the four.

| Change | lin + | lin - | sq + | sq - |
|---|---|---|---|---|
| (a) the selected form differs from that at γ = 0 | 1 | 1 | never | 1 |
| (b) the verdict after the check is not "concordant" | 0.5 | 1 | 0.5 | 0.25 |
| (c) the Working–Leser line is no longer rejected | never | never | never | never |
| (d) the quadratic is no longer rejected | never | never | never | never |
| (e) the selected formula's share at the median moves by more than 0.01 from 0.361 | 1 | never | never | 1 |
| (e') it leaves the conditional interval [0.359, 0.364] | 1 | 1 | 2 | 1 |
| (f) its elasticity at the median moves by more than 0.05 from 0.495 | 1 | 1 | never | never |
| (f') it leaves the conditional interval [0.478, 0.514] | 0.5 | 0.5 | never | 1 |
| (g) the sign of f'' at the median of the selected formula is not "-" | 1 | never | never | 1 |
| (h) the signs of f'' at the quartiles among the non-rejected forms differ from those at γ = 0 | 0.5 | 1 | 0.5 | 0.25 |
| (i) the selected formula fails its own S test | 0.5 | 1 | 0.5 | 0.25 |

Over the 17 units run, the selected formula's share at the median ranges from 0.340 to 0.366 and its elasticity at the median from 0.355 (lin:+2) to 0.604 (lin:-2).
Restricted to |γ| ≤ 0.5: elasticity 0.462 to 0.526 over 9 units.
Restricted to |γ| ≤ 1: elasticity 0.420 to 0.550 over 13 units.

Seconds per unit: median 347, maximum 873; total 117 minutes for 17 units.
