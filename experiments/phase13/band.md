# Phase 13: a uniform confidence band for the sieve-2SLS curve, against the law and the selected formula

688 one-regressor runs of Phase 12 (0 errors). Written by `experiments/phase13_band.py --report` from `phase13/band.jsonl`.

## What was computed

- Data: each run's sample drawn again by `symiv.dgp.simulate` with the run's design, law, seed and n = 2,000.
- Estimate: the sieve 2SLS of Phase 12, by the same call (`fit_sieve_iv(X, y, default_criterion(sample))`): J cubic B-splines in log x with knots at quantiles, the instruments of the run's criterion (the orthonormalised matrix A, K columns), beta = argmin ||A'(y − Psi beta)||², J chosen in 4–10 (J ≤ K) by the moment criterion on 5 held-out folds (fold seed 0).
- Check: the in-sample error of the curve, RMS(f_hat − f0)/sd(f0), computed again, differs from `sieve.rel_error` of `phase12/runs.jsonl` by at most 0.0e+00 over the 688 runs (median 0.0e+00); J equals the stored J in 688/688 runs.
- Variance: Var(beta) = (M'M)⁻¹ M' Ω M (M'M)⁻¹ with M = A'Psi and Ω = A' diag(û²) A, û = y − Psi beta (heteroskedasticity-robust, HC0, no degrees-of-freedom correction). Pointwise standard error s(x) = sqrt(psi(x)' Var(beta) psi(x)).
- Grid: 100 points equally spaced in x (not in log x) between the 5th and 95th sample percentiles of x.
- Uniform band: f_hat(x) ± c·s(x), c = the 0.95 quantile over 2000 draws Z ~ N(0, Var(beta)) of max over the grid of |psi(x)'Z|/s(x) (the sup-t construction of Chen and Christensen 2018). Pointwise band: f_hat(x) ± 1.96·s(x).
- Draws: `numpy.random.default_rng([20261213, crc32('grid|design|law'), seed])`, so a run's draws depend only on its identity.
- J is the cross-validated J and is treated as fixed: no undersmoothing, no bias correction, no allowance for the choice of J. The band is therefore a band for the sieve's pseudo-truth at that J; its coverage of the law is not guaranteed at 95%.
- Scale: half-widths and RMS errors are divided by sd(f0(X)) in the sample, the scale of `rel_error` in Phase 12 (`band.jsonl` also holds them divided by sd(y)). RMS errors in this report are on the grid above, not on the sample points.
- "Covers" / "inside": at every one of the grid points. A formula that is not finite at a grid point is outside there.
- "Within 0.2 sd": the selected formula's `rel_error` stored by Phase 12 (RMS(f_hat − f0)/sd(f0) on the sample points) is below 0.2, the definition of the column of `phase12_tables.py`.
- The selected formulas are those of `phase12/arms.jsonl` with their fitted constants: arm c (plain front + templates, the method) and arm a (the four sources). The verdict is that of the identification report of arm c.
- Strong / weak instruments: D5 is the weak-instrument design; every other design counts as strong.

## 1. Coverage of the law by the 95% uniform band

| Runs | n | Uniform band covers f0 on the whole grid | Mean share of grid points covered, uniform | Mean share of grid points covered, pointwise | Median critical value | Median J |
|---|---|---|---|---|---|---|
| All | 688 | 413/688 (60.0%) | 86.9% | 77.5% | 2.644 | 5.000 |
| Design D1 | 304 | 185/304 (60.9%) | 87.2% | 78.0% | 2.654 | 5.000 |
| Design D2 | 80 | 45/80 (56.2%) | 88.0% | 77.9% | 2.654 | 7.000 |
| Design D3 | 80 | 68/80 (85.0%) | 96.1% | 87.7% | 2.646 | 4.000 |
| Design D5 | 80 | 48/80 (60.0%) | 87.2% | 75.6% | 2.564 | 4.000 |
| Design D9 | 144 | 67/144 (46.5%) | 80.7% | 71.5% | 2.647 | 5.000 |
| Grid fresh | 320 | 218/320 (68.1%) | 90.7% | 80.9% | 2.631 | 4.000 |
| Grid held | 80 | 51/80 (63.8%) | 93.6% | 86.5% | 2.652 | 5.000 |
| Grid random | 288 | 144/288 (50.0%) | 80.9% | 71.2% | 2.652 | 5.000 |
| Strong instruments (all but D5) | 608 | 365/608 (60.0%) | 86.9% | 77.7% | 2.651 | 5.000 |
| Weak instrument (D5) | 80 | 48/80 (60.0%) | 87.2% | 75.6% | 2.564 | 4.000 |

Coverage by the cross-validated J:

| J | n | Uniform band covers f0 on the whole grid |
|---|---|---|
| 4 | 280 | 151/280 (53.9%) |
| 5 | 126 | 72/126 (57.1%) |
| 6 | 137 | 83/137 (60.6%) |
| 7 | 38 | 26/38 (68.4%) |
| 8 | 34 | 32/34 (94.1%) |
| 9 | 42 | 31/42 (73.8%) |
| 10 | 31 | 18/31 (58.1%) |

## 2. Width of the band and errors on the grid, in units of sd(f0)

| Runs | n | Median mean half-width, uniform | Median max half-width, uniform | Median mean half-width, pointwise | Median RMS error, sieve | Median RMS error, formula of arm c | Median RMS error, formula of arm a |
|---|---|---|---|---|---|---|---|
| All | 688 | 0.224 | 0.343 | 0.165 | 0.119 | 0.057 | 0.053 |
| Design D1 | 304 | 0.206 | 0.308 | 0.152 | 0.114 | 0.044 | 0.048 |
| Design D2 | 80 | 0.219 | 0.300 | 0.166 | 0.095 | 0.011 | 0.013 |
| Design D3 | 80 | 0.138 | 0.209 | 0.103 | 0.062 | 0.028 | 0.033 |
| Design D5 | 80 | 0.622 | 1.045 | 0.485 | 0.363 | 0.394 | 0.475 |
| Design D9 | 144 | 0.225 | 0.333 | 0.167 | 0.123 | 0.105 | 0.079 |
| Grid fresh | 320 | 0.226 | 0.362 | 0.168 | 0.112 | 0.039 | 0.047 |
| Grid held | 80 | 0.163 | 0.245 | 0.121 | 0.073 | 0.043 | 0.043 |
| Grid random | 288 | 0.245 | 0.344 | 0.181 | 0.138 | 0.089 | 0.073 |
| Strong instruments (all but D5) | 608 | 0.198 | 0.297 | 0.147 | 0.105 | 0.046 | 0.045 |
| Weak instrument (D5) | 80 | 0.622 | 1.045 | 0.485 | 0.363 | 0.394 | 0.475 |

The same in units of sd(y):

| Runs | n | Median mean half-width, uniform | Median max half-width, uniform | Median RMS error, sieve | Median RMS error, formula of arm c |
|---|---|---|---|---|---|
| All | 688 | 0.165 | 0.250 | 0.083 | 0.043 |
| Design D1 | 304 | 0.145 | 0.223 | 0.073 | 0.033 |
| Design D2 | 80 | 0.129 | 0.192 | 0.071 | 0.010 |
| Design D3 | 80 | 0.120 | 0.184 | 0.058 | 0.027 |
| Design D5 | 80 | 0.344 | 0.581 | 0.200 | 0.218 |
| Design D9 | 144 | 0.169 | 0.249 | 0.093 | 0.068 |
| Grid fresh | 320 | 0.163 | 0.276 | 0.084 | 0.027 |
| Grid held | 80 | 0.109 | 0.182 | 0.057 | 0.030 |
| Grid random | 288 | 0.174 | 0.254 | 0.097 | 0.062 |
| Strong instruments (all but D5) | 608 | 0.144 | 0.221 | 0.074 | 0.035 |
| Weak instrument (D5) | 80 | 0.344 | 0.581 | 0.200 | 0.218 |

## 3. The formula selected by the method (arm c) and the band

| Runs | n | Formula inside the uniform band on the whole grid | Mean share of grid points inside | Form recovered | Within 0.2 sd of f0 |
|---|---|---|---|---|---|
| All | 688 | 450/688 (65.4%) | 87.5% | 253/688 (36.8%) | 523/688 (76.0%) |
| Design D1 | 304 | 182/304 (59.9%) | 85.3% | 115/304 (37.8%) | 255/304 (83.9%) |
| Design D2 | 80 | 46/80 (57.5%) | 88.2% | 62/80 (77.5%) | 74/80 (92.5%) |
| Design D3 | 80 | 76/80 (95.0%) | 99.4% | 47/80 (58.8%) | 79/80 (98.8%) |
| Design D5 | 80 | 78/80 (97.5%) | 98.7% | 27/80 (33.8%) | 19/80 (23.8%) |
| Design D9 | 144 | 68/144 (47.2%) | 78.8% | 2/144 (1.4%) | 96/144 (66.7%) |
| Grid fresh | 320 | 263/320 (82.2%) | 94.7% | 198/320 (61.9%) | 249/320 (77.8%) |
| Grid held | 80 | 52/80 (65.0%) | 93.8% | 39/80 (48.8%) | 78/80 (97.5%) |
| Grid random | 288 | 135/288 (46.9%) | 77.6% | 16/288 (5.6%) | 196/288 (68.1%) |
| Strong instruments (all but D5) | 608 | 372/608 (61.2%) | 86.0% | 226/608 (37.2%) | 504/608 (82.9%) |
| Weak instrument (D5) | 80 | 78/80 (97.5%) | 98.7% | 27/80 (33.8%) | 19/80 (23.8%) |

### Inside the band × within 0.2 sd of the law, overall and by verdict of the identification report

Percentages in the four cells are of the row's runs.

| Runs | n | Inside, within 0.2 sd | Inside, not within | Outside, within 0.2 sd | Outside, not within | Within 0.2 sd among inside | Within 0.2 sd among outside | Within 0.2 sd, all |
|---|---|---|---|---|---|---|---|---|
| All | 688 | 357 (51.9%) | 93 (13.5%) | 166 (24.1%) | 72 (10.5%) | 357/450 (79.3%) | 166/238 (69.7%) | 523/688 (76.0%) |
| Strong instruments | 608 | 338 (55.6%) | 34 (5.6%) | 166 (27.3%) | 70 (11.5%) | 338/372 (90.9%) | 166/236 (70.3%) | 504/608 (82.9%) |
| Weak instrument (D5) | 80 | 19 (23.8%) | 59 (73.8%) | 0 (0.0%) | 2 (2.5%) | 19/78 (24.4%) | 0/2 (0.0%) | 19/80 (23.8%) |
| Verdict concordant | 371 | 247 (66.6%) | 11 (3.0%) | 105 (28.3%) | 8 (2.2%) | 247/258 (95.7%) | 105/113 (92.9%) | 352/371 (94.9%) |
| Verdict discordant | 248 | 98 (39.5%) | 69 (27.8%) | 44 (17.7%) | 37 (14.9%) | 98/167 (58.7%) | 44/81 (54.3%) | 142/248 (57.3%) |
| Verdict rejected | 69 | 12 (17.4%) | 13 (18.8%) | 17 (24.6%) | 27 (39.1%) | 12/25 (48.0%) | 17/44 (38.6%) | 29/69 (42.0%) |
| Strong instruments, verdict concordant | 371 | 247 (66.6%) | 11 (3.0%) | 105 (28.3%) | 8 (2.2%) | 247/258 (95.7%) | 105/113 (92.9%) | 352/371 (94.9%) |
| Strong instruments, verdict discordant | 176 | 79 (44.9%) | 18 (10.2%) | 44 (25.0%) | 35 (19.9%) | 79/97 (81.4%) | 44/79 (55.7%) | 123/176 (69.9%) |
| Strong instruments, verdict rejected | 61 | 12 (19.7%) | 5 (8.2%) | 17 (27.9%) | 27 (44.3%) | 12/17 (70.6%) | 17/44 (38.6%) | 29/61 (47.5%) |

### The same with the form recovered in place of within 0.2 sd

| Runs | n | Inside, recovered | Inside, not recovered | Outside, recovered | Outside, not recovered |
|---|---|---|---|---|---|
| All | 688 | 201 (29.2%) | 249 (36.2%) | 52 (7.6%) | 186 (27.0%) |
| Verdict concordant | 371 | 151 (40.7%) | 107 (28.8%) | 46 (12.4%) | 67 (18.1%) |
| Verdict discordant | 248 | 49 (19.8%) | 118 (47.6%) | 5 (2.0%) | 76 (30.6%) |
| Verdict rejected | 69 | 1 (1.4%) | 24 (34.8%) | 1 (1.4%) | 43 (62.3%) |

## 4. The formula selected from the four sources (arm a) and the band

The verdict in the rows is that of arm c's report (no report was computed for arm a).

| Runs | n | Inside, within 0.2 sd | Inside, not within | Outside, within 0.2 sd | Outside, not within | Within 0.2 sd among inside | Within 0.2 sd among outside | Within 0.2 sd, all |
|---|---|---|---|---|---|---|---|---|
| All | 688 | 385 (56.0%) | 115 (16.7%) | 139 (20.2%) | 49 (7.1%) | 385/500 (77.0%) | 139/188 (73.9%) | 524/688 (76.2%) |
| Strong instruments | 608 | 368 (60.5%) | 55 (9.0%) | 139 (22.9%) | 46 (7.6%) | 368/423 (87.0%) | 139/185 (75.1%) | 507/608 (83.4%) |
| Weak instrument (D5) | 80 | 17 (21.2%) | 60 (75.0%) | 0 (0.0%) | 3 (3.8%) | 17/77 (22.1%) | 0/3 (0.0%) | 17/80 (21.2%) |
| Verdict concordant | 371 | 261 (70.4%) | 14 (3.8%) | 91 (24.5%) | 5 (1.3%) | 261/275 (94.9%) | 91/96 (94.8%) | 352/371 (94.9%) |
| Verdict discordant | 248 | 107 (43.1%) | 84 (33.9%) | 31 (12.5%) | 26 (10.5%) | 107/191 (56.0%) | 31/57 (54.4%) | 138/248 (55.6%) |
| Verdict rejected | 69 | 17 (24.6%) | 17 (24.6%) | 17 (24.6%) | 18 (26.1%) | 17/34 (50.0%) | 17/35 (48.6%) | 34/69 (49.3%) |

## 5. The band at a larger J

Added after the tables above were read. The band is built in the same way (same grid, same draws) with a sieve of larger dimension: J = min(J_cv + 2, 10), where J_cv is the cross-validated J, and J = 10 in every run. In these two variants the variance is multiplied by n/(n − J) (HC1; at n = 2,000 and J ≤ 10 this widens the band by at most 0.25%); the original is as in sections 1–4 (HC0). J is still treated as fixed. "Inside" is the formula of arm c inside the uniform band on the whole grid; half-widths and errors in units of sd(f0), on the grid.

| Band | n | Median J | Covers f0: all | strong | weak (D5) | fresh | held | random | Median mean half-width | Median RMS error, sieve | Formula inside: all | Formula inside, among formulas within 0.2 sd |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Original: cross-validated J, HC0 | 688 | 5.000 | 413/688 (60.0%) | 365/608 (60.0%) | 48/80 (60.0%) | 218/320 (68.1%) | 51/80 (63.8%) | 144/288 (50.0%) | 0.224 | 0.119 | 450/688 (65.4%) | 357/523 (68.3%) |
| J = min(J_cv + 2, 10), HC1 | 688 | 7.000 | 613/688 (89.1%) | 541/608 (89.0%) | 72/80 (90.0%) | 282/320 (88.1%) | 75/80 (93.8%) | 256/288 (88.9%) | 0.560 | 0.177 | 605/688 (87.9%) | 471/523 (90.1%) |
| J = 10, HC1 | 688 | 10.000 | 666/688 (96.8%) | 590/608 (97.0%) | 76/80 (95.0%) | 300/320 (93.8%) | 78/80 (97.5%) | 288/288 (100.0%) | 2.447 | 0.527 | 670/688 (97.4%) | 506/523 (96.7%) |

Strong instruments only (all designs but D5):

| Band | n | Formula inside | Within 0.2 sd among inside | Within 0.2 sd among outside | Mean share of grid points where the pointwise band covers f0 |
|---|---|---|---|---|---|
| Original: cross-validated J, HC0 | 608 | 372/608 (61.2%) | 338/372 (90.9%) | 166/236 (70.3%) | 77.7% |
| J = min(J_cv + 2, 10), HC1 | 608 | 525/608 (86.3%) | 452/525 (86.1%) | 52/83 (62.7%) | 94.5% |
| J = 10, HC1 | 608 | 590/608 (97.0%) | 487/590 (82.5%) | 17/18 (94.4%) | 98.7% |

