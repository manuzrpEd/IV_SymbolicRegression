# Phase 20: search stability in the food-at-home application (not pre-specified)

Written by `experiments/phase20_stability.py`, whose docstring is the protocol: five independent unseeded searches on all 32,007 households, each analysed with the templates, and the five fronts pooled with the templates. Unweighted, clustered by sampling unit.

Searches run: 5 of 5: 1: 350 s, 8 formulas, 2: 53 s, 8 formulas, 3: 28 s, 8 formulas, 4: 31 s, 11 formulas, 5: 33 s, 9 formulas.

| Candidates | Selected formula | S (critical) | Verdict | Check | After the check | Forms not rejected | Share at the median | range over the non-rejected | Elasticity at the median | range over the non-rejected | f'' at p25, p50, p75: selected | non-rejected forms |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| saved search (reference) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 (46.2) | concordant | 0.026 | concordant | 1 of 18 | 0.361 | 0.361 to 0.361 | 0.495 | 0.494 to 0.494 | - (median only) | – |
| search 1 | `x0/(0.03593*exp(x0) + 4.464)` | 29.7 (46.2) | concordant | 0.031 | concordant | 4 of 18 | 0.354 | 0.354 to 0.356 | 0.444 | 0.355 to 0.444 | -, +, + | -, +, + |
| search 2 | `Max(0.1075, log(0.739609429465532**x0*(x0 + 2.44511521759518)))` | 36.6 (46.2) | concordant | 0.000 | concordant | 1 of 19 | 0.359 | 0.359 to 0.359 | 0.497 | 0.497 to 0.497 | -, -, - | -, -, - |
| search 3 | `Max(0.1267, -0.5178*x0 + 1.917*log(x0))` | 49.0 (46.2) | rejected | 0.013 | rejected | 0 of 18 | 0.365 | – | 0.486 | – | -, -, - | – |
| search 4 | `2.111 - log(x0)` | 62.9 (46.2) | rejected | 0.026 | rejected | 1 of 20 | 0.352 | 0.354 to 0.354 | 0.510 | 0.487 to 0.487 | +, +, + | +, +, + |
| search 5 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 (46.2) | concordant | 0.026 | concordant | 2 of 19 | 0.361 | 0.358 to 0.361 | 0.495 | 0.494 to 0.500 | -, -, - | -, -, - |
| five fronts pooled | `x0/(0.03593*exp(x0) + 4.464)` | 29.7 (46.2) | concordant | 0.031 | concordant | 8 of 36 | 0.354 | 0.354 to 0.361 | 0.444 | 0.355 to 0.500 | -, +, + | +/-, +/-, +/- |

- saved search (reference), forms not rejected: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, elasticity 0.494)
- search 1, forms not rejected: `x0/(0.03598*exp(x0) + 4.452)` (S 29.7, elasticity 0.444); `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` (S 25.8, elasticity 0.427); `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` (S 27.3, elasticity 0.403); `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` (S 26.0, elasticity 0.355)
- search 2, forms not rejected: `Max(0.1068, log(0.739551591588788**x0*(x0 + 2.44851547331046)))` (S 36.6, elasticity 0.497)
- search 3, forms not rejected: none
- search 4, forms not rejected: `2.212 - 1.056*log(Max(4.73272019918672, x0))` (S 42.9, elasticity 0.487)
- search 5, forms not rejected: `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, elasticity 0.494); `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` (S 37.3, elasticity 0.500)
- five fronts pooled, forms not rejected: `x0/(0.03598*exp(x0) + 4.452)` (S 29.7, elasticity 0.444); `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` (S 25.8, elasticity 0.427); `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` (S 27.3, elasticity 0.403); `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` (S 26.0, elasticity 0.355); `Max(0.1068, log(0.739551591586512**x0*(x0 + 2.44851547345486)))` (S 36.6, elasticity 0.497); `2.212 - 1.056*log(Max(4.73272019842707, x0))` (S 42.9, elasticity 0.487); `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` (S 38.9, elasticity 0.494); `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` (S 37.3, elasticity 0.500)

## Agreement

- Distinct selected forms among the 5 single searches: 5; verdicts after the check: concordant: 3, rejected: 2.
- Selected formula's share at the median over the single searches: 0.352 to 0.365; elasticity at the median: 0.444 to 0.510; signs of f'' at the median: +, -.
- Same form as the saved search's selection: 1 of 5.
- Same form as the pooled selection: 1 of 5; same verdict after the check: 3 of 5.
- Distance from the pooled selection (root mean square over the sample, in standard deviations of its fitted values): search 1 0.000, search 2 0.106, search 3 0.129, search 4 0.183, search 5 0.099, saved search 0.099; within 0.1: 2 of 5.
- Largest absolute difference of the share between two selections between the 1st and 99th percentiles of expenditure: 0.077.

## Timings

- analyse:1: 845 s (8 front members)
- analyse:2: 977 s (8 front members)
- analyse:3: 313 s (8 front members)
- analyse:4: 295 s (11 front members)
- analyse:5: 287 s (9 front members)
- analyse:pooled: 680 s (44 front members)
- compare: 2 s
