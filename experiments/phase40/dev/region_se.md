# The operating region: uncertainty with the laws as clusters

Written by `experiments/phase40_region_se.py` from the records of the two earlier simulation studies (2000 draws of laws, seed 20261226). Ratio: median error of the procedure over that of the control-function spline; in brackets the 5th and 95th percentiles over draws of laws. Coverage: of the interval of the procedure for the elasticity at the median point; the standard error is over draws of laws, in percentage points.

## First study: ratios of median errors

| laws | subset | laws | samples | function | elasticity |
|---|---|---:|---:|---|---|
| listed | all designs in which the condition holds | 18 | 270 | 0.58 [0.37, 0.78] | 0.45 [0.29, 0.63] |
| listed | d = 1 | 6 | 90 | 0.62 [0.50, 0.90] | 0.59 [0.47, 0.80] |
| listed | d = 2 | 6 | 90 | 0.54 [0.24, 0.80] | 0.44 [0.14, 0.75] |
| listed | d = 3 | 6 | 90 | 0.51 [0.33, 0.79] | 0.26 [0.14, 0.72] |
| listed | base500 | 18 | 54 | 0.59 [0.44, 0.83] | 0.49 [0.30, 0.75] |
| listed | base1000 | 18 | 54 | 0.46 [0.31, 0.90] | 0.47 [0.25, 0.75] |
| listed | base2000 | 18 | 54 | 0.40 [0.19, 0.67] | 0.36 [0.17, 0.49] |
| listed | weak | 18 | 54 | 0.74 [0.58, 0.90] | 0.61 [0.46, 0.95] |
| listed | skew | 18 | 54 | 0.38 [0.27, 0.75] | 0.41 [0.20, 0.76] |
| no list | all designs in which the condition holds | 18 | 270 | 0.36 [0.29, 0.52] | 0.30 [0.21, 0.50] |
| no list | d = 1 | 6 | 90 | 0.51 [0.38, 0.82] | 0.46 [0.24, 0.70] |
| no list | d = 2 | 6 | 90 | 0.26 [0.19, 0.32] | 0.20 [0.12, 0.27] |
| no list | d = 3 | 6 | 90 | 0.77 [0.50, 0.98] | 0.84 [0.60, 0.97] |
| no list | base500 | 18 | 54 | 0.38 [0.32, 0.60] | 0.34 [0.22, 0.58] |
| no list | base1000 | 18 | 54 | 0.29 [0.20, 0.47] | 0.17 [0.09, 0.42] |
| no list | base2000 | 18 | 54 | 0.24 [0.17, 0.51] | 0.20 [0.11, 0.36] |
| no list | weak | 18 | 54 | 0.65 [0.49, 0.82] | 0.54 [0.44, 0.81] |
| no list | skew | 18 | 54 | 0.24 [0.17, 0.66] | 0.25 [0.14, 0.53] |
| outside | all designs in which the condition holds | 18 | 270 | 1.00 [1.00, 1.03] | 1.00 [1.00, 1.00] |
| outside | d = 1 | 6 | 90 | 1.00 [0.99, 1.09] | 1.00 [0.96, 1.04] |
| outside | d = 2 | 6 | 90 | 1.01 [1.00, 1.01] | 1.00 [1.00, 1.00] |
| outside | d = 3 | 6 | 90 | 1.00 [1.00, 1.05] | 1.00 [1.00, 1.00] |
| outside | base500 | 18 | 54 | 1.00 [1.00, 1.05] | 1.00 [1.00, 1.01] |
| outside | base1000 | 18 | 54 | 1.00 [1.00, 1.00] | 1.00 [1.00, 1.00] |
| outside | base2000 | 18 | 54 | 1.00 [1.00, 1.00] | 1.00 [1.00, 1.00] |
| outside | weak | 18 | 54 | 1.00 [1.00, 1.00] | 1.00 [1.00, 1.00] |
| outside | skew | 18 | 54 | 1.04 [1.00, 1.12] | 1.00 [1.00, 1.00] |

## First study: coverage

| laws | subset | laws | intervals | coverage | s.e. over laws | binomial s.e. |
|---|---|---:|---:|---:|---:|---:|
| listed and no list | all designs in which the condition holds | 36 | 341 | 94.7% | 1.1 | 1.2 |
| listed | all designs in which the condition holds | 18 | 167 | 95.8% | 1.3 | 1.6 |
| listed | base500 | 18 | 34 | 94.1% | 3.7 | 4.0 |
| listed | base1000 | 18 | 34 | 97.1% | 2.8 | 2.9 |
| listed | base2000 | 18 | 34 | 97.1% | 2.8 | 2.9 |
| listed | weak | 18 | 31 | 96.8% | 3.2 | 3.2 |
| listed | skew | 18 | 34 | 94.1% | 3.6 | 4.0 |
| no list | all designs in which the condition holds | 18 | 174 | 93.7% | 1.6 | 1.8 |
| no list | base500 | 18 | 36 | 94.4% | 3.5 | 3.8 |
| no list | base1000 | 18 | 36 | 94.4% | 3.8 | 3.8 |
| no list | base2000 | 18 | 33 | 87.9% | 6.5 | 5.7 |
| no list | weak | 18 | 36 | 94.4% | 3.6 | 3.8 |
| no list | skew | 18 | 33 | 97.0% | 2.8 | 3.0 |
| outside | all designs in which the condition holds | 18 | 180 | 57.2% | 6.5 | 3.7 |
| outside | base500 | 18 | 36 | 61.1% | 8.7 | 8.1 |
| outside | base1000 | 18 | 36 | 41.7% | 9.6 | 8.2 |
| outside | base2000 | 18 | 36 | 50.0% | 10.8 | 8.3 |
| outside | weak | 18 | 36 | 80.6% | 8.1 | 6.6 |
| outside | skew | 18 | 36 | 52.8% | 10.7 | 8.3 |

## Second study: ratios of median errors

| laws | subset | laws | samples | function | elasticity |
|---|---|---:|---:|---|---|
| listed | all designs in which the condition holds | 18 | 108 | 0.81 [0.70, 0.94] | 0.60 [0.51, 0.80] |
| listed | d = 1 | 6 | 36 | 0.92 [0.65, 1.14] | 0.65 [0.30, 0.89] |
| listed | d = 2 | 6 | 36 | 0.78 [0.60, 1.01] | 0.68 [0.55, 0.97] |
| listed | d = 3 | 6 | 36 | 0.90 [0.68, 1.02] | 0.64 [0.37, 1.05] |
| listed | base | 18 | 36 | 0.53 [0.42, 0.89] | 0.51 [0.29, 0.78] |
| listed | noisy | 18 | 36 | 0.83 [0.74, 1.07] | 0.52 [0.42, 0.80] |
| listed | weak | 18 | 36 | 0.93 [0.77, 1.05] | 0.82 [0.73, 0.93] |
| no list | all designs in which the condition holds | 18 | 108 | 0.47 [0.32, 0.61] | 0.49 [0.38, 0.67] |
| no list | d = 1 | 6 | 36 | 0.67 [0.62, 1.16] | 0.91 [0.70, 1.16] |
| no list | d = 2 | 6 | 36 | 0.55 [0.40, 0.89] | 0.40 [0.26, 0.77] |
| no list | d = 3 | 6 | 36 | 0.31 [0.12, 0.50] | 0.36 [0.21, 0.49] |
| no list | base | 18 | 36 | 0.35 [0.18, 0.63] | 0.37 [0.21, 0.71] |
| no list | noisy | 18 | 36 | 0.41 [0.27, 0.60] | 0.47 [0.32, 0.76] |
| no list | weak | 18 | 36 | 0.52 [0.37, 0.72] | 0.63 [0.49, 0.93] |
| outside | all designs in which the condition holds | 18 | 108 | 0.95 [0.92, 1.08] | 1.03 [0.96, 1.14] |
| outside | d = 1 | 6 | 36 | 1.04 [0.98, 1.18] | 1.23 [0.97, 1.50] |
| outside | d = 2 | 6 | 36 | 0.93 [0.87, 1.04] | 0.93 [0.90, 1.00] |
| outside | d = 3 | 6 | 36 | 1.00 [0.99, 1.00] | 1.00 [1.00, 1.00] |
| outside | base | 18 | 36 | 1.00 [1.00, 1.00] | 1.08 [1.00, 1.10] |
| outside | noisy | 18 | 36 | 1.00 [0.91, 1.04] | 0.99 [0.88, 1.27] |
| outside | weak | 18 | 36 | 1.00 [0.91, 1.00] | 1.00 [0.92, 1.09] |
| near | all designs in which the condition holds | 18 | 72 | 0.92 [0.87, 1.06] | 1.05 [0.97, 1.29] |
| near | d = 1 | 6 | 24 | 1.04 [0.68, 1.17] | 1.27 [0.87, 1.87] |
| near | d = 2 | 6 | 24 | 0.93 [0.89, 1.07] | 0.92 [0.85, 1.43] |
| near | d = 3 | 6 | 24 | 0.94 [0.81, 1.07] | 1.02 [0.84, 1.16] |
| near | base | 18 | 36 | 1.01 [0.77, 1.08] | 1.27 [0.96, 1.61] |
| near | noisy | 18 | 36 | 1.03 [0.76, 1.11] | 1.00 [0.85, 1.21] |

## Second study: coverage

| laws | subset | laws | intervals | coverage | s.e. over laws | binomial s.e. |
|---|---|---:|---:|---:|---:|---:|
| listed and no list | all designs in which the condition holds | 36 | 202 | 91.6% | 2.1 | 2.0 |
| listed | all designs in which the condition holds | 18 | 94 | 93.6% | 2.8 | 2.5 |
| listed | base | 18 | 36 | 100.0% | 0.0 | 0.0 |
| listed | noisy | 18 | 33 | 93.9% | 3.8 | 4.2 |
| listed | weak | 18 | 25 | 84.0% | 6.4 | 7.3 |
| no list | all designs in which the condition holds | 18 | 108 | 89.8% | 3.3 | 2.9 |
| no list | base | 18 | 36 | 86.1% | 7.2 | 5.8 |
| no list | noisy | 18 | 36 | 97.2% | 2.8 | 2.7 |
| no list | weak | 18 | 36 | 86.1% | 4.8 | 5.8 |
| outside | all designs in which the condition holds | 18 | 108 | 68.5% | 7.9 | 4.5 |
| outside | base | 18 | 36 | 61.1% | 8.9 | 8.1 |
| outside | noisy | 18 | 36 | 66.7% | 9.0 | 7.9 |
| outside | weak | 18 | 36 | 77.8% | 9.3 | 6.9 |
| near | all designs in which the condition holds | 18 | 67 | 85.1% | 4.0 | 4.4 |
| near | base | 18 | 36 | 86.1% | 5.1 | 5.8 |
| near | noisy | 18 | 31 | 83.9% | 6.0 | 6.6 |
