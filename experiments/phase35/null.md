# Phase 35: the adapted LM2 where the control-function condition holds — null calibration

Written by `experiments/phase35_enigh2_extcf.py` (`--part null`, `--part toy`, `--part nullreport`) from `null.jsonl` and `toy.jsonl` and from nothing else. The design, the schemes and the reading rule are in the docstring of the script and were written before the null part was run and before any statistic of the adapted test on the survey outcomes was computed. Outcomes here are generated; no survey outcome enters a test of this file except through the first-step fit and its residuals, which define the truth and the errors.

## The reading rule (fixed before the null part was run)

> If under scheme A at the application's sample size (the whole sample, main variant) the adapted LM2 rejects at 1e-4 in more than 10% of draws pooled over shares, a rejection on the survey data cannot be read as a failure of the control-function condition: R3 is then not reported as the rule's estimate for the application, and x2 is shown as a description only. If the rate is at most 10%, the application is read with R3 as the rule defines it. Either way the analysis is post hoc.

Under scheme A on the whole sample (main variant) the adapted LM2 rejects at 1e-4 in 0 of 200 draws (0.0%) pooled over 8 shares (on half1, for information: 1 of 200, 0.5%): at most 10%. **The second branch applies: the application is read with R3 as the rule defines it.** The analysis is post hoc either way.

## 1. Design as run

- draws: 1200 records, 0 with an error; shares 8; first step reproduced inside the adapted function in 1200 of 1200 draws
- scheme A, full: 200 draws (25 per share), n = 32,007, 9,003 clusters, 3.4 s per draw
- scheme B, full: 200 draws (25 per share), n = 32,007, 9,003 clusters, 3.2 s per draw
- scheme C, full: 200 draws (25 per share), n = 32,007, 9,003 clusters, 3.3 s per draw
- scheme A, half1: 200 draws (25 per share), n = 16,087, 4,501 clusters, 1.8 s per draw
- scheme B, half1: 200 draws (25 per share), n = 16,087, 4,501 clusters, 1.7 s per draw
- scheme C, half1: 200 draws (25 per share), n = 16,087, 4,501 clusters, 1.7 s per draw
- worker-seconds in all: 3010

Scheme A: y* = b(t) + g(v_0) + r w_c, a sign per primary sampling unit. Scheme B: the residuals permuted across households. Scheme C (added after the toy diagnosis of Section 6; not part of the reading rule): log x0 redrawn as its first-stage fitted value plus a permuted residual, the outcome generated with that shock, the first stage re-estimated. Main variant: the first step re-cross-validated on each draw, as the rule does; fixed variant: the (J, q) of the run imposed. The reference distribution of LM2 is chi-squared with 4 degrees of freedom: median 3.36, mean 4, rejection at 1e-4 above 23.5.

## 2. Rejection rates, main variant (first step re-cross-validated)

Pooled over shares. Rates with their binomial standard errors. The Wald tests and the wages-only LM2 are not the rule.

| Scheme | Sample | Draws | LM2 rejects at 1e-4 | at 1% | at 5% | Median LM2 | Mean LM2 | Clustered Wald: p < 5% | p < 1e-4 | Het.-robust Wald: p < 5% | Wages-only LM2 (2 df): p < 1e-4 | p < 5% | Draws with another (J, q) than the run |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A: wild by PSU (main) | full | 200 | 0: 0.0% (< 1.5% at 95%) | 0.0% (< 1.5% at 95%) | 9.0% (se 2.0) | 3.77 | 4.43 | 4.5% (se 1.5) | 0.0% (< 1.5% at 95%) | 5.0% (se 1.5) | 0.0% (< 1.5% at 95%) | 8.0% (se 1.9) | 52 |
| B: permuted residuals | full | 200 | 0: 0.0% (< 1.5% at 95%) | 1.0% (se 0.7) | 6.0% (se 1.7) | 3.78 | 4.34 | 6.0% (se 1.7) | 0.0% (< 1.5% at 95%) | 5.5% (se 1.6) | 0.5% (se 0.5) | 5.0% (se 1.5) | 51 |
| C: regressor redrawn, wild by PSU (not in the reading rule) | full | 200 | 0: 0.0% (< 1.5% at 95%) | 3.0% (se 1.2) | 8.0% (se 1.9) | 3.34 | 4.39 | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 6.0% (se 1.7) | 0.0% (< 1.5% at 95%) | 6.5% (se 1.7) | 49 |
| A: wild by PSU (main) | half1 | 200 | 1: 0.5% (se 0.5) | 2.5% (se 1.1) | 7.0% (se 1.8) | 4.25 | 4.75 | 6.0% (se 1.7) | 0.5% (se 0.5) | 7.0% (se 1.8) | 0.5% (se 0.5) | 10.5% (se 2.2) | 72 |
| B: permuted residuals | half1 | 200 | 0: 0.0% (< 1.5% at 95%) | 1.0% (se 0.7) | 4.0% (se 1.4) | 3.37 | 3.83 | 5.0% (se 1.5) | 0.0% (< 1.5% at 95%) | 4.5% (se 1.5) | 0.0% (< 1.5% at 95%) | 5.5% (se 1.6) | 73 |
| C: regressor redrawn, wild by PSU (not in the reading rule) | half1 | 200 | 0: 0.0% (< 1.5% at 95%) | 2.0% (se 1.0) | 8.5% (se 2.0) | 3.84 | 4.51 | 6.5% (se 1.7) | 0.0% (< 1.5% at 95%) | 6.0% (se 1.7) | 0.0% (< 1.5% at 95%) | 9.5% (se 2.1) | 77 |

## 3. Rejection rates, fixed variant (the (J, q) of the run imposed)

Pooled over shares. Rates with their binomial standard errors. The Wald tests and the wages-only LM2 are not the rule.

| Scheme | Sample | Draws | LM2 rejects at 1e-4 | at 1% | at 5% | Median LM2 | Mean LM2 | Clustered Wald: p < 5% | p < 1e-4 | Het.-robust Wald: p < 5% | Wages-only LM2 (2 df): p < 1e-4 | p < 5% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A: wild by PSU (main) | full | 200 | 0: 0.0% (< 1.5% at 95%) | 0.5% (se 0.5) | 9.0% (se 2.0) | 3.76 | 4.44 | 5.0% (se 1.5) | 0.0% (< 1.5% at 95%) | 6.0% (se 1.7) | 0.0% (< 1.5% at 95%) | 7.5% (se 1.9) |
| B: permuted residuals | full | 200 | 0: 0.0% (< 1.5% at 95%) | 1.0% (se 0.7) | 5.0% (se 1.5) | 3.67 | 4.26 | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 5.0% (se 1.5) | 0.0% (< 1.5% at 95%) | 3.5% (se 1.3) |
| C: regressor redrawn, wild by PSU (not in the reading rule) | full | 200 | 0: 0.0% (< 1.5% at 95%) | 3.0% (se 1.2) | 7.0% (se 1.8) | 3.31 | 4.44 | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 6.0% (se 1.7) |
| A: wild by PSU (main) | half1 | 200 | 1: 0.5% (se 0.5) | 4.0% (se 1.4) | 7.5% (se 1.9) | 4.20 | 4.80 | 5.5% (se 1.6) | 0.5% (se 0.5) | 5.5% (se 1.6) | 0.5% (se 0.5) | 9.5% (se 2.1) |
| B: permuted residuals | half1 | 200 | 0: 0.0% (< 1.5% at 95%) | 1.5% (se 0.9) | 4.5% (se 1.5) | 3.36 | 3.96 | 6.5% (se 1.7) | 0.0% (< 1.5% at 95%) | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 5.5% (se 1.6) |
| C: regressor redrawn, wild by PSU (not in the reading rule) | half1 | 200 | 0: 0.0% (< 1.5% at 95%) | 3.5% (se 1.3) | 8.0% (se 1.9) | 4.01 | 4.66 | 5.5% (se 1.6) | 0.0% (< 1.5% at 95%) | 5.0% (se 1.5) | 0.0% (< 1.5% at 95%) | 9.5% (se 2.1) |

## 4. By share (main variant)

Per cell: rejections at 1e-4 / draws; rejections at 5%; median LM2.

| Share | (J, q) of the run: full, half1 | A, full | B, full | C, full | A, half1 | B, half1 | C, half1 |
|---|---|---|---|---|---|---|---|
| food_home | (8, 2), (8, 2) | 0/25; 3; 5.21 | 0/25; 3; 4.43 | 0/25; 2; 3.87 | 0/25; 1; 4.61 | 0/25; 1; 3.93 | 0/25; 2; 4.72 |
| food_away | (8, 1), (8, 1) | 0/25; 5; 3.56 | 0/25; 1; 2.96 | 0/25; 0; 2.95 | 0/25; 2; 4.46 | 0/25; 1; 3.19 | 0/25; 1; 3.20 |
| clothing | (8, 2), (4, 0) | 0/25; 1; 4.56 | 0/25; 2; 3.67 | 0/25; 2; 3.15 | 1/25; 3; 4.25 | 0/25; 1; 2.42 | 0/25; 7; 3.72 |
| energy | (8, 2), (4, 2) | 0/25; 2; 4.12 | 0/25; 1; 3.26 | 0/25; 4; 4.71 | 0/25; 0; 3.45 | 0/25; 1; 2.83 | 0/25; 2; 5.31 |
| public_transport | (8, 2), (8, 0) | 0/25; 1; 2.69 | 0/25; 0; 4.52 | 0/25; 0; 2.33 | 0/25; 1; 3.70 | 0/25; 0; 3.63 | 0/25; 1; 2.12 |
| vehicle_fuel | (8, 2), (8, 2) | 0/25; 1; 3.68 | 0/25; 0; 3.82 | 0/25; 1; 2.60 | 0/25; 1; 2.77 | 0/25; 3; 3.46 | 0/25; 0; 2.23 |
| communications | (6, 1), (6, 1) | 0/25; 3; 3.00 | 0/25; 2; 3.61 | 0/25; 1; 3.11 | 0/25; 4; 5.53 | 0/25; 0; 4.76 | 0/25; 3; 4.49 |
| leisure | (6, 2), (6, 0) | 0/25; 2; 5.18 | 0/25; 3; 3.39 | 0/25; 6; 4.14 | 0/25; 2; 5.65 | 0/25; 1; 2.82 | 0/25; 1; 4.02 |

## 5. What the extended regression costs when the condition holds (main variant)

Distances from the truth b (the part in t of the regression the outcomes were generated from): root mean square over the sample, in sd of b. x2 − spline: in sd of the spline fit of the draw. "Farther": x2 is farther from the truth than the spline of the same draw.

| Scheme | Sample | Draws | Median spline − truth | Median x2 − truth | x2 farther, all draws | Median x2 − spline | Maximum x2 − spline | Draws rejecting at 1e-4 | x2 farther among them | Draws rejecting at 5% | x2 farther among them | Median x2 − truth among them | Median spline − truth among them |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A: wild by PSU (main) | full | 200 | 0.0981 | 0.1095 | 153 of 200 | 0.0496 | 0.2487 | 0 | – | 18 | 14 of 18 | 0.1053 | 0.0874 |
| B: permuted residuals | full | 200 | 0.0897 | 0.1071 | 161 of 200 | 0.0491 | 0.2279 | 0 | – | 12 | 11 of 12 | 0.1153 | 0.0831 |
| C: regressor redrawn, wild by PSU (not in the reading rule) | full | 200 | 0.0911 | 0.1081 | 154 of 200 | 0.0434 | 0.3392 | 0 | – | 16 | 13 of 16 | 0.1446 | 0.0998 |
| A: wild by PSU (main) | half1 | 200 | 0.1235 | 0.1398 | 145 of 200 | 0.0594 | 0.6179 | 1 | 1 of 1 | 14 | 14 of 14 | 0.1665 | 0.1189 |
| B: permuted residuals | half1 | 200 | 0.1139 | 0.1296 | 144 of 200 | 0.0536 | 0.4110 | 0 | – | 8 | 7 of 8 | 0.1166 | 0.0777 |
| C: regressor redrawn, wild by PSU (not in the reading rule) | half1 | 200 | 0.1245 | 0.1415 | 152 of 200 | 0.0493 | 0.5095 | 0 | – | 17 | 16 of 17 | 0.3072 | 0.1617 |

Scheme C, the same draws with the true shock in the place of its first-stage estimate (same (J, q)): full: median LM2 3.38 against 3.34 with the estimate, above 23.5 in 0 and 0 of 200 draws; half1: median LM2 3.87 against 3.84 with the estimate, above 23.5 in 0 and 0 of 200 draws.

## 6. The toy design: what the test detects when the structural noise is small

The design of `tests/test_multi_exog.py` (x0 endogenous, x1 discrete, exogenous and its own instrument; E[u | X, Z] = 0.6 v, so the control-function condition holds exactly), with the sd of the structural noise varied (0.03 in the test file); seeds 0 to 39. Rejections at 1e-4 of the adapted LM2 (4 df) and of the frozen `symiv.extcf.fit_extended` given the same first step (8 df, 4 of them products with rounding noise), over the first 20 seeds and over all; medians over all seeds.

| n | Noise sd | K | Adapted: rejects (seeds 0–19) | Adapted: rejects (all) | Frozen 8 df: rejects (seeds 0–19) | Frozen: rejects (all) | Median adapted LM2 | sd of the first-step residual | sd of 0.6 (v − v̂) |
|---|---|---|---|---|---|---|---|---|---|
| 1,000 | 0.03 | 15 | 19 of 20 | 38 of 40 | 20 of 20 | 40 of 40 | 79.6 | 0.0362 | 0.0355 |
| 1,000 | 0.06 | 15 | 11 of 20 | 28 of 40 | 11 of 20 | 30 of 40 | 27.7 | 0.0635 | 0.0355 |
| 1,000 | 0.1 | 15 | 0 of 20 | 3 of 40 | 1 of 20 | 5 of 40 | 13.2 | 0.1022 | 0.0355 |
| 1,000 | 0.3 | 15 | 0 of 20 | 0 of 40 | 0 of 20 | 0 of 40 | 4.0 | 0.3002 | 0.0355 |
| 3,000 | 0.03 | 18 | 20 of 20 | 40 of 40 | 20 of 20 | 40 of 40 | 119.3 | 0.0333 | 0.0223 |
| 3,000 | 0.06 | 18 | 14 of 20 | 28 of 40 | 18 of 20 | 33 of 40 | 35.3 | 0.0618 | 0.0223 |
| 3,000 | 0.1 | 18 | 8 of 20 | 12 of 40 | 6 of 20 | 9 of 40 | 14.6 | 0.1012 | 0.0223 |
| 3,000 | 0.3 | 18 | 0 of 20 | 0 of 40 | 0 of 20 | 0 of 40 | 3.4 | 0.3011 | 0.0223 |

Diagnosis. The adapted LM2 recomputed with one thing changed; median over the seeds and rejections at 1e-4 (LM2 above 23.5). True shock: v in the place of the first-stage residual v̂ of the instrument sieve (K columns). Least-squares first stage: the residual of log x0 on (1, z, log x1), 3 columns, in the place of v̂. J + 4, q = 2: a richer basis in t. 10 columns: a richer residual spline.

| n | Noise sd | As the rule | True shock | Least-squares first stage | J + 4 | q = 2 | Residual spline of 10 columns |
|---|---|---|---|---|---|---|---|
| 1,000 | 0.03 | 79.6; 38 of 40 | 3.7; 0 of 40 | 3.7; 0 of 40 | 78.8; 38 of 40 | 82.5; 38 of 40 | 80.8; 38 of 40 |
| 1,000 | 0.06 | 27.7; 28 of 40 | 3.7; 0 of 40 | 3.7; 0 of 40 | 27.3; 28 of 40 | 30.1; 29 of 40 | 28.0; 29 of 40 |
| 1,000 | 0.1 | 13.2; 3 of 40 | 3.4; 0 of 40 | 3.6; 0 of 40 | 13.3; 3 of 40 | 14.7; 4 of 40 | 13.0; 3 of 40 |
| 1,000 | 0.3 | 4.0; 0 of 40 | 3.8; 0 of 40 | 3.7; 0 of 40 | 3.9; 0 of 40 | 4.4; 0 of 40 | 3.9; 0 of 40 |
| 3,000 | 0.03 | 119.3; 40 of 40 | 3.0; 0 of 40 | 3.0; 0 of 40 | 121.3; 39 of 40 | 119.3; 39 of 40 | 119.6; 40 of 40 |
| 3,000 | 0.06 | 35.3; 28 of 40 | 3.1; 0 of 40 | 3.1; 0 of 40 | 35.2; 28 of 40 | 36.2; 29 of 40 | 35.5; 28 of 40 |
| 3,000 | 0.1 | 14.6; 12 of 40 | 3.1; 0 of 40 | 3.1; 0 of 40 | 14.8; 13 of 40 | 16.0; 12 of 40 | 15.2; 12 of 40 |
| 3,000 | 0.3 | 3.4; 0 of 40 | 3.1; 0 of 40 | 3.0; 0 of 40 | 4.0; 0 of 40 | 3.6; 0 of 40 | 3.3; 0 of 40 |

Reading. A richer basis in t or in the residual does not remove the rejections; putting the true shock, or the residual of a first stage with 3 columns, in the place of the residual of the K-column instrument sieve does. What the test detects at small noise is therefore not a failure of the condition and not approximation error of the bases: it is the estimation of the first-stage residual. The sieve first stage absorbs a part of the shock, P_A v, of variance about sd(v)² K / n; the outcome contains 0.6 v, the regression controls for v̂ = v − P_A v, and 0.6 P_A v stays in the residual (last column of the first table). When the structural noise is as small as that term the test, which treats v̂ as known, rejects; when the noise is ten times larger the term is negligible. Schemes A and B of the null calibration hold v̂ fixed and cannot show this; scheme C redraws the regressor and re-estimates the first stage for that reason.

## Limits of this calibration

- The truth of every draw is the application's own first-step fit, which lies in the span of the basis the test works with. The draws therefore measure what heteroskedasticity, clustering, the cross-validated choice of the basis and (scheme C) the estimation of the first-stage residual do to the test when the condition holds; they do not measure what a share function outside the span of the basis (sieve approximation error at this n) does to it. A rejection on the survey data that passes the reading rule can still come from such a misfit and not from the control-function condition.
- Scheme C permutes the first-stage residuals across households: its shock is independent of the instruments and homoskedastic in them, which the survey's need not be.
- 200 draws per cell: a rejection rate of 0 at 1e-4 is bounded by 1.5% at 95%, not by 1e-4. At 5% the test is somewhat oversized under scheme A (Section 2).
- The rule was fixed for the whole sample; the rate on half1 is shown beside it and the half-sample runs of the application are read with the same branch.

