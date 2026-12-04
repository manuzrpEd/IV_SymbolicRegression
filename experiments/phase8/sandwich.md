# Phase 8, part 3: the pilot weight against its limit

The 360 runs of the heteroskedastic design (30 seeds per cell). λ₋ and λ₊ are the extreme eigenvalues of
Ω\*^{1/2} Ω̂^{-1} Ω\*^{1/2}: the tightest constants for which the sandwich λ₋Ω\*^{-1} ⪯ Ω̂^{-1} ⪯ λ₊Ω\*^{-1} of the reading
of Theorem 2 holds in that run. Ω̂ uses the run's own pilot residuals and a fixed, bounded instrument basis (population
knots); see the docstring of `experiments/phase8_sandwich.py` for what is idealized.

## Against the limit of the pilot weight (Remark 5 to Theorem 1)

Ω\* = E[bb'(y − f_J(X))²], with f_J the population sieve-2SLS curve with the run's number of terms.

| h | Law | n | Runs | λ₋, median | λ₊, median | λ₊/λ₋, median | λ₊/λ₋, 90th percentile | Runs inside [0.50, 2.00] | Runs inside [0.67, 1.50] | Runs inside [0.80, 1.25] |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 0.63 | 5.34 | 9.7 | 49.2 | 6% | 0% | 0% |
| 0.5 | all | all | 120 | 0.27 | 6.21 | 25.1 | 222.4 | 1% | 0% | 0% |
| 1 | all | all | 120 | 0.12 | 13.90 | 161.0 | 2462.3 | 0% | 0% | 0% |
| 0 | power | 1000 | 30 | 0.61 | 9.17 | 15.1 | 107.0 | 3% | 0% | 0% |
| 0 | power | 2000 | 30 | 0.57 | 8.98 | 20.2 | 49.7 | 0% | 0% | 0% |
| 0 | log | 1000 | 30 | 0.69 | 3.76 | 5.8 | 28.4 | 7% | 0% | 0% |
| 0 | log | 2000 | 30 | 0.66 | 2.56 | 5.8 | 24.5 | 13% | 0% | 0% |
| 0.5 | power | 1000 | 30 | 0.44 | 8.05 | 24.3 | 130.6 | 0% | 0% | 0% |
| 0.5 | power | 2000 | 30 | 0.30 | 9.39 | 35.0 | 282.5 | 0% | 0% | 0% |
| 0.5 | log | 1000 | 30 | 0.26 | 3.86 | 23.5 | 125.9 | 0% | 0% | 0% |
| 0.5 | log | 2000 | 30 | 0.18 | 3.87 | 17.8 | 243.8 | 3% | 0% | 0% |
| 1 | power | 1000 | 30 | 0.21 | 13.43 | 106.0 | 838.2 | 0% | 0% | 0% |
| 1 | power | 2000 | 30 | 0.31 | 27.43 | 151.4 | 667.4 | 0% | 0% | 0% |
| 1 | log | 1000 | 30 | 0.02 | 5.90 | 243.1 | 4654.7 | 0% | 0% | 0% |
| 1 | log | 2000 | 30 | 0.04 | 11.48 | 232.0 | 3865.3 | 0% | 0% | 0% |

## Against the efficient weight

Ω\* = E[bb'u²], which the pilot weight estimates only if the pilot is consistent.

| h | Law | n | Runs | λ₋, median | λ₊, median | λ₊/λ₋, median | λ₊/λ₋, 90th percentile | Runs inside [0.50, 2.00] | Runs inside [0.67, 1.50] | Runs inside [0.80, 1.25] |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 0.62 | 3.18 | 6.3 | 27.2 | 10% | 0% | 0% |
| 0.5 | all | all | 120 | 0.20 | 4.14 | 28.7 | 382.5 | 2% | 0% | 0% |
| 1 | all | all | 120 | 0.00 | 6.30 | 4143.5 | 55251.2 | 0% | 0% | 0% |
| 0 | power | 1000 | 30 | 0.56 | 3.34 | 7.0 | 19.7 | 13% | 0% | 0% |
| 0 | power | 2000 | 30 | 0.48 | 3.07 | 7.6 | 26.0 | 13% | 0% | 0% |
| 0 | log | 1000 | 30 | 0.71 | 3.91 | 5.8 | 29.4 | 7% | 0% | 0% |
| 0 | log | 2000 | 30 | 0.66 | 2.68 | 5.9 | 24.6 | 7% | 0% | 0% |
| 0.5 | power | 1000 | 30 | 0.20 | 3.90 | 29.8 | 183.0 | 0% | 0% | 0% |
| 0.5 | power | 2000 | 30 | 0.12 | 4.33 | 47.5 | 729.7 | 3% | 0% | 0% |
| 0.5 | log | 1000 | 30 | 0.30 | 3.97 | 19.5 | 126.6 | 0% | 0% | 0% |
| 0.5 | log | 2000 | 30 | 0.18 | 4.26 | 21.1 | 392.1 | 3% | 0% | 0% |
| 1 | power | 1000 | 30 | 0.00 | 5.73 | 5525.0 | 47694.7 | 0% | 0% | 0% |
| 1 | power | 2000 | 30 | 0.00 | 8.47 | 2997.8 | 87088.9 | 0% | 0% | 0% |
| 1 | log | 1000 | 30 | 0.00 | 6.05 | 2687.6 | 35581.1 | 0% | 0% | 0% |
| 1 | log | 2000 | 30 | 0.00 | 6.92 | 3368.0 | 107177.8 | 0% | 0% | 0% |

## With the true errors in place of the pilot residuals

Ω̂ computed with u, against E[bb'u²]: the sampling error of a robust weight matrix with no pilot in it.

| h | Law | n | Runs | λ₋, median | λ₊, median | λ₊/λ₋, median | λ₊/λ₋, 90th percentile | Runs inside [0.50, 2.00] | Runs inside [0.67, 1.50] | Runs inside [0.80, 1.25] |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 0.73 | 2.62 | 3.7 | 15.6 | 22% | 7% | 0% |
| 0.5 | all | all | 120 | 0.71 | 3.19 | 4.7 | 25.9 | 25% | 8% | 0% |
| 1 | all | all | 120 | 0.73 | 3.42 | 5.5 | 62.5 | 27% | 3% | 0% |
| 0 | power | 1000 | 30 | 0.71 | 2.69 | 4.3 | 17.2 | 17% | 7% | 0% |
| 0 | power | 2000 | 30 | 0.73 | 2.60 | 3.5 | 9.2 | 27% | 7% | 0% |
| 0 | log | 1000 | 30 | 0.71 | 2.69 | 4.3 | 17.2 | 17% | 7% | 0% |
| 0 | log | 2000 | 30 | 0.73 | 2.60 | 3.5 | 9.2 | 27% | 7% | 0% |
| 0.5 | power | 1000 | 30 | 0.70 | 3.62 | 5.2 | 30.5 | 17% | 7% | 0% |
| 0.5 | power | 2000 | 30 | 0.73 | 2.30 | 4.3 | 20.7 | 33% | 10% | 0% |
| 0.5 | log | 1000 | 30 | 0.70 | 3.62 | 5.2 | 30.5 | 17% | 7% | 0% |
| 0.5 | log | 2000 | 30 | 0.73 | 2.30 | 4.3 | 20.7 | 33% | 10% | 0% |
| 1 | power | 1000 | 30 | 0.73 | 3.75 | 5.0 | 71.3 | 17% | 0% | 0% |
| 1 | power | 2000 | 30 | 0.73 | 3.24 | 6.0 | 55.9 | 37% | 7% | 0% |
| 1 | log | 1000 | 30 | 0.73 | 3.75 | 5.0 | 71.3 | 17% | 0% | 0% |
| 1 | log | 2000 | 30 | 0.73 | 3.24 | 6.0 | 55.9 | 37% | 7% | 0% |

## The second moment of the instruments (the sandwich of Corollary 2.5)

Σ̂ = n⁻¹Σ b bᵀ against the identity: no residuals at all.

| h | Law | n | Runs | λ₋, median | λ₊, median | λ₊/λ₋, median | λ₊/λ₋, 90th percentile | Runs inside [0.50, 2.00] | Runs inside [0.67, 1.50] | Runs inside [0.80, 1.25] |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | all | all | 120 | 0.78 | 1.85 | 2.4 | 6.2 | 53% | 27% | 2% |
| 0.5 | all | all | 120 | 0.78 | 1.85 | 2.4 | 6.2 | 53% | 27% | 2% |
| 1 | all | all | 120 | 0.78 | 1.85 | 2.4 | 6.2 | 53% | 27% | 2% |
| 0 | power | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 0 | power | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |
| 0 | log | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 0 | log | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |
| 0.5 | power | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 0.5 | power | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |
| 0.5 | log | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 0.5 | log | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |
| 1 | power | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 1 | power | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |
| 1 | log | 1000 | 30 | 0.75 | 1.96 | 2.6 | 7.2 | 43% | 30% | 0% |
| 1 | log | 2000 | 30 | 0.81 | 1.85 | 2.3 | 4.8 | 63% | 23% | 3% |

## The limit itself against the efficient weight

Extreme eigenvalues of Ω^{1/2} Ω\*_J^{-1} Ω^{1/2}, population quantities (no sampling error of the run): how far the
pseudo-true pilot is from the truth, by cell (range over the J chosen in that cell).

| h | Law | n | λ₋, range | λ₊, range |
|---|---|---|---|---|
| 0 | power | 1000 | 0.17–0.74 | 1.02–1.35 |
| 0 | power | 2000 | 0.13–0.88 | 1.03–1.34 |
| 0 | log | 1000 | 1.00–1.00 | 1.04–1.07 |
| 0 | log | 2000 | 1.00–1.00 | 1.05–1.09 |
| 0.5 | power | 1000 | 0.06–0.70 | 1.03–1.09 |
| 0.5 | power | 2000 | 0.03–0.51 | 1.03–1.15 |
| 0.5 | log | 1000 | 0.49–0.99 | 1.06–1.30 |
| 0.5 | log | 2000 | 0.05–0.99 | 1.08–1.41 |
| 1 | power | 1000 | 0.00–0.01 | 1.05–1.13 |
| 1 | power | 2000 | 0.00–0.00 | 1.06–1.18 |
| 1 | log | 1000 | 0.00–0.08 | 1.03–1.12 |
| 1 | log | 2000 | 0.00–0.03 | 1.04–1.17 |

Number of sieve terms chosen by cross-validation: J = 4 in 228 runs, J = 5 in 76 runs, J = 6 in 22 runs, J = 7 in 11 runs, J = 8 in 11 runs, J = 9 in 4 runs, J = 10 in 8 runs.
