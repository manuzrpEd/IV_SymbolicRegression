# Phase 8, part 2: conditionally heteroskedastic errors

D1, strong-endogeneity setting, errors scaled by exp(het Z - het^2). Pooled candidates (plain PySR, distilled PySR,
library path). Share of runs whose selected formula has the true form. Statistics:

- `ts`: Two-step, robust weight per candidate
- `cso`: Common scale, true error variance
- `css`: Common scale, sieve-2SLS residual variance
- `own`: Own scale, candidate's residual variance
- `prw`: Pilot robust weight, one for all candidates (the paper's statistic)

## BIC + structure (w = 0.5)

| het | Law | n | Runs | True form a candidate | ts | cso | css | own | prw |
|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 100% | 80% | 92% | 92% | 87% | 85% |
| 0.5 | all | all | 120 | 100% | 87% | 70% | 73% | 61% | 88% |
| 1 | all | all | 120 | 98% | 89% | 41% | 43% | 28% | 82% |
| 0 | power | 1000 | 30 | 100% | 47% | 80% | 80% | 67% | 70% |
| 0 | power | 2000 | 30 | 100% | 80% | 100% | 100% | 93% | 90% |
| 0 | log | 1000 | 30 | 100% | 97% | 97% | 97% | 97% | 90% |
| 0 | log | 2000 | 30 | 100% | 97% | 93% | 93% | 90% | 90% |
| 0.5 | power | 1000 | 30 | 100% | 77% | 60% | 57% | 43% | 80% |
| 0.5 | power | 2000 | 30 | 100% | 87% | 80% | 87% | 60% | 93% |
| 0.5 | log | 1000 | 30 | 100% | 100% | 77% | 80% | 80% | 93% |
| 0.5 | log | 2000 | 30 | 100% | 83% | 63% | 70% | 60% | 87% |
| 1 | power | 1000 | 30 | 97% | 87% | 53% | 53% | 20% | 77% |
| 1 | power | 2000 | 30 | 100% | 87% | 30% | 40% | 10% | 83% |
| 1 | log | 1000 | 30 | 97% | 90% | 47% | 50% | 53% | 87% |
| 1 | log | 2000 | 30 | 100% | 93% | 33% | 30% | 30% | 83% |

## BIC without the structure term

| het | Law | n | Runs | True form a candidate | ts | cso | css | own | prw |
|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 100% | 71% | 81% | 82% | 71% | 74% |
| 0.5 | all | all | 120 | 100% | 83% | 57% | 62% | 42% | 78% |
| 1 | all | all | 120 | 98% | 74% | 29% | 33% | 22% | 78% |
| 0 | power | 1000 | 30 | 100% | 37% | 63% | 63% | 50% | 60% |
| 0 | power | 2000 | 30 | 100% | 67% | 83% | 83% | 70% | 73% |
| 0 | log | 1000 | 30 | 100% | 90% | 87% | 87% | 80% | 80% |
| 0 | log | 2000 | 30 | 100% | 90% | 90% | 93% | 83% | 83% |
| 0.5 | power | 1000 | 30 | 100% | 80% | 50% | 50% | 30% | 67% |
| 0.5 | power | 2000 | 30 | 100% | 83% | 63% | 70% | 37% | 87% |
| 0.5 | log | 1000 | 30 | 100% | 90% | 60% | 67% | 53% | 87% |
| 0.5 | log | 2000 | 30 | 100% | 80% | 57% | 60% | 47% | 70% |
| 1 | power | 1000 | 30 | 97% | 73% | 37% | 40% | 13% | 70% |
| 1 | power | 2000 | 30 | 100% | 77% | 20% | 23% | 10% | 80% |
| 1 | log | 1000 | 30 | 97% | 83% | 40% | 47% | 43% | 83% |
| 1 | log | 2000 | 30 | 100% | 63% | 20% | 23% | 20% | 80% |

## Wrong candidates that beat the true form under BIC, mean per run

| het | ts | cso | css | own | prw |
|---|---|---|---|---|---|
| 0 | 0.53 | 0.28 | 0.27 | 0.47 | 0.62 |
| 0.5 | 0.49 | 1.57 | 1.18 | 2.29 | 0.62 |
| 1 | 0.54 | 5.24 | 4.17 | 6.73 | 1.15 |

## Error of the selected formula (median relative RMSE, BIC + structure)

| het | ts | cso | css | own | prw |
|---|---|---|---|---|---|
| 0 | 0.031 | 0.027 | 0.027 | 0.028 | 0.030 |
| 0.5 | 0.029 | 0.042 | 0.036 | 0.051 | 0.032 |
| 1 | 0.012 | 0.211 | 0.197 | 0.313 | 0.020 |
