# Phase 17: rejection of the true form by the statistic of the report

Share of samples, in percent, in which the statistic exceeds the 95% point of chi-square(K), for the form of the law. AR: the Anderson-Rubin statistic at the true constants (nominal 5%). S: its minimum over the constants, which is what the report compares with the same critical value (the rate at which the true form is left out of the confidence set). Variants: both guards (the statistic as run), the cap alone, the envelope alone, neither. Written by `experiments/phase17_size.py --part report`; the design is in the docstring of that file.

## By design, the four laws pooled

| Samples | N | K | AR: both | cap | envelope | neither | S: both | cap | envelope | neither |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.9 | 1.9 | 1.9 | 1.9 |
| het | 2000 | 13 | 7.4 | 7.4 | 3.6 | 3.6 | 3.0 | 3.0 | 1.8 | 1.8 |
| D2 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 1.9 | 1.9 |
| D5 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.3 | 1.3 | 1.1 | 1.1 |
| D7 | 2000 | 13 | 4.5 | 4.5 | 4.2 | 4.2 | 1.1 | 1.1 | 0.9 | 0.9 |
| D9 | 2000 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 2.9 | 2.9 | 2.2 | 2.2 |
| D1, n = 8,000 | 2000 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 2.5 | 2.5 | 2.5 | 2.4 |
| D7, n = 8,000 | 2000 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 3.8 | 3.8 | 2.8 | 2.7 |

## By design and law

| Samples | N | K | AR: both | cap | envelope | neither | S: both | cap | envelope | neither |
|---|---|---|---|---|---|---|---|---|---|---|
| D1, log | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.2 | 2.2 | 2.2 | 2.2 |
| D1, power | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 2.0 | 2.0 |
| D1, kink | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.2 | 1.2 | 1.2 | 1.2 |
| D1, saturation | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.2 | 2.2 | 2.2 | 2.2 |
| het, log | 500 | 13 | 7.2 | 7.2 | 3.6 | 3.6 | 3.0 | 3.0 | 1.8 | 1.8 |
| het, power | 500 | 13 | 7.8 | 7.8 | 3.6 | 3.6 | 3.0 | 3.0 | 2.2 | 2.2 |
| het, kink | 500 | 13 | 7.4 | 7.4 | 3.6 | 3.6 | 2.4 | 2.4 | 1.0 | 1.0 |
| het, saturation | 500 | 13 | 7.2 | 7.2 | 3.6 | 3.6 | 3.4 | 3.4 | 2.0 | 2.0 |
| D2, log | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.2 | 2.2 | 2.2 | 2.2 |
| D2, power | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.4 | 2.4 | 2.2 | 2.2 |
| D2, kink | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.4 | 1.4 | 1.0 | 1.0 |
| D2, saturation | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.2 | 2.2 | 2.2 | 2.2 |
| D5, log | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 2.0 | 2.0 |
| D5, power | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.0 | 1.0 | 0.4 | 0.4 |
| D5, kink | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 0.2 | 0.2 | 0.0 | 0.0 |
| D5, saturation | 500 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 2.0 | 1.8 |
| D7, log | 500 | 13 | 4.6 | 4.6 | 4.2 | 4.2 | 1.4 | 1.4 | 1.0 | 1.0 |
| D7, power | 500 | 13 | 4.4 | 4.4 | 4.2 | 4.2 | 1.2 | 1.2 | 1.2 | 1.2 |
| D7, kink | 500 | 13 | 4.4 | 4.4 | 4.2 | 4.2 | 0.6 | 0.6 | 0.2 | 0.2 |
| D7, saturation | 500 | 13 | 4.6 | 4.6 | 4.2 | 4.2 | 1.4 | 1.4 | 1.4 | 1.4 |
| D9, log | 500 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 3.0 | 3.0 | 2.6 | 2.6 |
| D9, power | 500 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 3.0 | 3.0 | 2.4 | 2.4 |
| D9, kink | 500 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 2.4 | 2.4 | 1.8 | 1.8 |
| D9, saturation | 500 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 3.0 | 3.0 | 2.2 | 2.2 |
| D1, n = 8,000, log | 500 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 2.8 | 2.8 | 2.8 | 2.8 |
| D1, n = 8,000, power | 500 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 3.2 | 3.2 | 3.2 | 2.8 |
| D1, n = 8,000, kink | 500 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 1.6 | 1.6 | 1.6 | 1.6 |
| D1, n = 8,000, saturation | 500 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 2.4 | 2.4 | 2.4 | 2.4 |
| D7, n = 8,000, log | 500 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 4.0 | 4.0 | 3.8 | 3.8 |
| D7, n = 8,000, power | 500 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 4.2 | 4.2 | 2.8 | 2.4 |
| D7, n = 8,000, kink | 500 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 3.0 | 3.0 | 1.2 | 1.2 |
| D7, n = 8,000, saturation | 500 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 3.8 | 3.8 | 3.4 | 3.4 |

16000 samples of 16000 in the design. With 2,000 samples a rate of 5% has a standard error of 0.5 percentage points, and with 500 of 1.0.

