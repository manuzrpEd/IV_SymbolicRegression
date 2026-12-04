# Phase 8: common-scale statistic against the two-step statistic

1050 saved Phase 4 runs with n ≤ 10000, rescored; no new searches. Statistics: `ts` = Two-step, robust weight per candidate; `cso` = Common scale, true error variance; `css` = Common scale, sieve-2SLS residual variance; `own` = Own scale, candidate's residual variance; `prw` = Pilot robust weight, one for all candidates (the paper's statistic). `bic` is the BIC penalty per constant, `s05` adds the structure term (w = 0.5).

## 1. Check against Phase 4

`phase4/analysis.jsonl` selects with the pilot robust weight. Its recovery agrees with the `prw` column here, computed separately from the same fronts, in 9992 of 9992 (run, candidate set, rule) comparisons, and with the two-step column in 9153. (When Phase 4 was analysed with the two-step statistic, the `ts` column reproduced it in all 9992 comparisons.) The two computations of the pilot statistic differ only in where the second-step minimization starts.

## 2. Pooled recovery

### Balanced grid: 12 seeds per cell, n ≤ 5000 (456 runs, pooled candidates)

| Statistic | BIC | BIC + structure | Recovery given coverage (BIC + structure) | Wrong formulas that outscore the truth, per run | Median error of the pick (BIC + structure) |
|---|---|---|---|---|---|
| Two-step, robust weight per candidate | 51% | 60% | 79% | 3.31 | 0.030 |
| Common scale, true error variance | 56% | 65% | 86% | 2.71 | 0.027 |
| Common scale, sieve-2SLS residual variance | 54% | 64% | 85% | 2.86 | 0.030 |
| Own scale, candidate's residual variance | 48% | 56% | 75% | 3.46 | 0.039 |
| Pilot robust weight, one for all candidates (the paper's statistic) | 55% | 64% | 85% | 3.04 | 0.031 |

`cso_bic` against `ts_bic`: 25 runs won, 5 lost (exact McNemar p = 0.000325).

`cso_s05` against `ts_s05`: 32 runs won, 7 lost (exact McNemar p = 7.03e-05).

`css_bic` against `ts_bic`: 22 runs won, 9 lost (exact McNemar p = 0.0294).

`css_s05` against `ts_s05`: 34 runs won, 14 lost (exact McNemar p = 0.00552).

`own_bic` against `ts_bic`: 9 runs won, 26 lost (exact McNemar p = 0.00599).

`own_s05` against `ts_s05`: 15 runs won, 30 lost (exact McNemar p = 0.0357).

`prw_bic` against `ts_bic`: 25 runs won, 10 lost (exact McNemar p = 0.0167).

`prw_s05` against `ts_s05`: 34 runs won, 14 lost (exact McNemar p = 0.00552).

### Strong instruments (D1-D4), all seeds, breadth grid (380 runs, pooled candidates)

| Statistic | BIC | BIC + structure | Recovery given coverage (BIC + structure) | Wrong formulas that outscore the truth, per run | Median error of the pick (BIC + structure) |
|---|---|---|---|---|---|
| Two-step, robust weight per candidate | 56% | 68% | 86% | 1.98 | 0.025 |
| Common scale, true error variance | 57% | 69% | 87% | 1.78 | 0.024 |
| Common scale, sieve-2SLS residual variance | 57% | 69% | 87% | 1.91 | 0.024 |
| Own scale, candidate's residual variance | 53% | 65% | 82% | 2.07 | 0.026 |
| Pilot robust weight, one for all candidates (the paper's statistic) | 57% | 68% | 86% | 2.05 | 0.027 |

`cso_bic` against `ts_bic`: 8 runs won, 4 lost (exact McNemar p = 0.388).

`cso_s05` against `ts_s05`: 10 runs won, 6 lost (exact McNemar p = 0.454).

`css_bic` against `ts_bic`: 9 runs won, 4 lost (exact McNemar p = 0.267).

`css_s05` against `ts_s05`: 10 runs won, 5 lost (exact McNemar p = 0.302).

`own_bic` against `ts_bic`: 4 runs won, 17 lost (exact McNemar p = 0.0072).

`own_s05` against `ts_s05`: 7 runs won, 18 lost (exact McNemar p = 0.0433).

`prw_bic` against `ts_bic`: 14 runs won, 10 lost (exact McNemar p = 0.541).

`prw_s05` against `ts_s05`: 12 runs won, 11 lost (exact McNemar p = 1).

### Weak instrument (D5), all seeds (250 runs, pooled candidates)

| Statistic | BIC | BIC + structure | Recovery given coverage (BIC + structure) | Wrong formulas that outscore the truth, per run | Median error of the pick (BIC + structure) |
|---|---|---|---|---|---|
| Two-step, robust weight per candidate | 0% | 0% | 1% | 12.30 | 1.000 |
| Common scale, true error variance | 9% | 17% | 41% | 10.11 | 0.527 |
| Common scale, sieve-2SLS residual variance | 9% | 16% | 39% | 10.06 | 0.518 |
| Own scale, candidate's residual variance | 0% | 0% | 1% | 13.06 | 1.000 |
| Pilot robust weight, one for all candidates (the paper's statistic) | 9% | 18% | 43% | 10.08 | 0.520 |

`cso_bic` against `ts_bic`: 22 runs won, 0 lost (exact McNemar p = 4.77e-07).

`cso_s05` against `ts_s05`: 42 runs won, 0 lost (exact McNemar p = 4.55e-13).

`css_bic` against `ts_bic`: 22 runs won, 0 lost (exact McNemar p = 4.77e-07).

`css_s05` against `ts_s05`: 40 runs won, 0 lost (exact McNemar p = 1.82e-12).

`own_bic` against `ts_bic`: 0 runs won, 0 lost (exact McNemar p = 1).

`own_s05` against `ts_s05`: 0 runs won, 0 lost (exact McNemar p = 1).

`prw_bic` against `ts_bic`: 22 runs won, 0 lost (exact McNemar p = 4.77e-07).

`prw_s05` against `ts_s05`: 44 runs won, 0 lost (exact McNemar p = 1.14e-13).

### n-scaling cells (D1 strong setting), all seeds (324 runs, pooled candidates)

| Statistic | BIC | BIC + structure | Recovery given coverage (BIC + structure) | Wrong formulas that outscore the truth, per run | Median error of the pick (BIC + structure) |
|---|---|---|---|---|---|
| Two-step, robust weight per candidate | 72% | 85% | 85% | 0.60 | 0.022 |
| Common scale, true error variance | 77% | 94% | 94% | 0.39 | 0.021 |
| Common scale, sieve-2SLS residual variance | 77% | 94% | 94% | 0.38 | 0.021 |
| Own scale, candidate's residual variance | 72% | 89% | 89% | 0.56 | 0.022 |
| Pilot robust weight, one for all candidates (the paper's statistic) | 74% | 89% | 89% | 0.64 | 0.023 |

`cso_bic` against `ts_bic`: 21 runs won, 5 lost (exact McNemar p = 0.00249).

`cso_s05` against `ts_s05`: 31 runs won, 4 lost (exact McNemar p = 3.47e-06).

`css_bic` against `ts_bic`: 21 runs won, 5 lost (exact McNemar p = 0.00249).

`css_s05` against `ts_s05`: 31 runs won, 3 lost (exact McNemar p = 7.66e-07).

`own_bic` against `ts_bic`: 12 runs won, 11 lost (exact McNemar p = 1).

`own_s05` against `ts_s05`: 22 runs won, 11 lost (exact McNemar p = 0.0801).

`prw_bic` against `ts_bic`: 18 runs won, 10 lost (exact McNemar p = 0.185).

`prw_s05` against `ts_s05`: 28 runs won, 16 lost (exact McNemar p = 0.0961).

## 3. By candidate set (balanced grid, BIC + structure)

| Statistic | plain | onestep | distill | library | pooled |
|---|---|---|---|---|---|
| Two-step, robust weight per candidate | 51% (360) | 54% (408) | 63% (456) | 32% (408) | 60% (456) |
| Common scale, true error variance | 58% (360) | 60% (408) | 66% (456) | 32% (408) | 65% (456) |
| Common scale, sieve-2SLS residual variance | 58% (360) | 61% (408) | 64% (456) | 32% (408) | 64% (456) |
| Own scale, candidate's residual variance | 52% (360) | 53% (408) | 60% (456) | 32% (408) | 56% (456) |
| Pilot robust weight, one for all candidates (the paper's statistic) | 57% (360) | 60% (408) | 64% (456) | 31% (408) | 64% (456) |

## 4. By cell (breadth grid, pooled, BIC + structure): recovery under each statistic

| Design | Law | Runs | ts | cso | css | own | prw |
|---|---|---|---|---|---|---|---|
| D1 | cobb_douglas | 12 | 100% | 100% | 100% | 92% | 100% |
| D1 | kink | 12 | 0% | 0% | 0% | 0% | 8% |
| D1 | log | 50 | 100% | 100% | 100% | 98% | 98% |
| D1 | power | 50 | 100% | 98% | 100% | 90% | 98% |
| D1 | saturation | 12 | 25% | 42% | 42% | 33% | 25% |
| D2 | cobb_douglas | 12 | 92% | 92% | 92% | 92% | 92% |
| D2 | kink | 12 | 0% | 0% | 0% | 0% | 0% |
| D2 | log | 12 | 100% | 100% | 100% | 100% | 100% |
| D2 | power | 12 | 100% | 100% | 100% | 58% | 100% |
| D2 | saturation | 12 | 25% | 25% | 25% | 25% | 25% |
| D3 | kink | 12 | 0% | 0% | 0% | 0% | 0% |
| D3 | log | 50 | 88% | 86% | 86% | 86% | 86% |
| D3 | power | 50 | 60% | 60% | 60% | 60% | 56% |
| D3 | saturation | 12 | 8% | 8% | 8% | 8% | 17% |
| D4 | cobb_douglas | 12 | 83% | 92% | 92% | 92% | 92% |
| D4 | kink | 12 | 0% | 0% | 0% | 0% | 0% |
| D4 | log | 12 | 92% | 92% | 92% | 92% | 92% |
| D4 | power | 12 | 67% | 92% | 92% | 67% | 92% |
| D4 | saturation | 12 | 0% | 0% | 0% | 0% | 0% |
| D5 | cobb_douglas | 50 | 0% | 0% | 0% | 0% | 0% |
| D5 | kink | 50 | 0% | 0% | 0% | 0% | 0% |
| D5 | log | 50 | 2% | 66% | 64% | 2% | 66% |
| D5 | power | 50 | 0% | 20% | 18% | 0% | 24% |
| D5 | saturation | 50 | 0% | 0% | 0% | 0% | 0% |

## 5. n-scaling cells (pooled, BIC and BIC + structure): recovery under each statistic

| Law | n | Runs | ts: bic / s05 | cso: bic / s05 | css: bic / s05 | own: bic / s05 | prw: bic / s05 |
|---|---|---|---|---|---|---|---|
| log | 1000 | 50 | 78% / 90% | 80% / 92% | 78% / 92% | 76% / 90% | 76% / 86% |
| log | 2000 | 50 | 82% / 94% | 78% / 92% | 80% / 94% | 74% / 88% | 78% / 90% |
| log | 5000 | 50 | 92% / 100% | 96% / 100% | 96% / 100% | 92% / 100% | 92% / 98% |
| log | 10000 | 12 | 100% / 100% | 100% / 100% | 100% / 100% | 92% / 100% | 92% / 92% |
| power | 1000 | 50 | 38% / 50% | 54% / 80% | 54% / 80% | 50% / 66% | 52% / 76% |
| power | 2000 | 50 | 46% / 74% | 58% / 96% | 60% / 96% | 50% / 88% | 60% / 88% |
| power | 5000 | 50 | 86% / 98% | 84% / 100% | 84% / 100% | 82% / 96% | 82% / 98% |
| power | 10000 | 12 | 75% / 100% | 92% / 100% | 83% / 100% | 83% / 100% | 75% / 83% |

## 6. The feasible scale

Sieve-2SLS residual variance over the true error variance: median 1.02, 5%–95% range 0.57–2.26.
