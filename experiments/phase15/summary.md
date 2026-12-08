# Phase 15: the report with a reduced-form check

512 runs analysed of 512 in the design (0 records with an error). Written by `experiments/phase15.py --part report`; the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample. The amended verdict is concordant when the report is concordant and the control-function deviation of the selected formula is at most 0.1.

## 1. Laws outside the class: the primary outcomes

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 101 | 35/101 (35%) | 98/101 (97%) | 57 | 43 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 38 | 15/38 (39%) | 38/38 (100%) | 3 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 7 | 6/7 (86%) | 7/7 (100%) | 26 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 38 | 13/38 (34%) | 37/38 (97%) | 4 | 9 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 18 | 1/18 (6%) | 16/18 (89%) | 24 | 16 |

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 32 | 17 | 0/17 (0%) | 16/17 (94%) | 10 | 0/10 (0%) | 10/10 (100%) | 6 | 1 |
| fastwave | 32 | 31 | 0/31 (0%) | 31/31 (100%) | 15 | 0/15 (0%) | 15/15 (100%) | 16 | 0 |
| ratiowave | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| twokinks | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| wave_025a (lam = 0.25) | 32 | 26 | 18/26 (69%) | 26/26 (100%) | 24 | 18/24 (75%) | 24/24 (100%) | 2 | 0 |
| wave_025b (lam = 0.25) | 32 | 28 | 28/28 (100%) | 28/28 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 12 | 0 |
| wave_050a (lam = 0.5) | 32 | 24 | 1/24 (4%) | 24/24 (100%) | 20 | 1/20 (5%) | 20/20 (100%) | 4 | 0 |
| wave_050b (lam = 0.5) | 32 | 29 | 0/29 (0%) | 29/29 (100%) | 13 | 0/13 (0%) | 13/13 (100%) | 16 | 0 |
| wave_100a (lam = 1.0) | 32 | 7 | 0/7 (0%) | 1/7 (14%) | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 4 |
| wave_100b (lam = 1.0) | 32 | 24 | 0/24 (0%) | 0/24 (0%) | 0 | – | – | 0 | 24 |
| wave_150a (lam = 1.5) | 32 | 9 | 0/9 (0%) | 0/9 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 8 |
| wave_150b (lam = 1.5) | 32 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

## 2. The textbook laws

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 67 | 65/67 (97%) | 67/67 (100%) | 10 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 19 | 18/19 (95%) | 19/19 (100%) | 1 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 10 | 9/10 (90%) | 10/10 (100%) | 9 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 0 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 21 | 21/21 (100%) | 21/21 (100%) | 0 | 0 |

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| log | 32 | 31 | 31/31 (100%) | 31/31 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 7 | 0 |
| power | 32 | 29 | 29/29 (100%) | 29/29 (100%) | 29 | 29/29 (100%) | 29/29 (100%) | 0 | 0 |
| kink | 32 | 18 | 13/18 (72%) | 17/18 (94%) | 14 | 12/14 (86%) | 14/14 (100%) | 3 | 1 |
| saturation | 32 | 0 | – | – | 0 | – | – | 0 | 0 |

Runs in which the form is recovered, and how many of them the amendment withholds among those the report calls concordant:

| Setting | Form recovered | of which concordant, report alone | of which withheld by the amendment |
|---|---|---|---|
| Setting strong | 26 | 18 | 0 |
| Setting het | 24 | 17 | 8 |
| Setting D9 | 27 | 17 | 0 |
| Setting D2 | 28 | 20 | 0 |

## 3. The method against the sieve

| Runs | N | Method closer than sieve | Laws with a majority of runs | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 181/384 (47%) | 4 of 12 | 0.284 | 0.242 | 0.235 |
| Textbook laws | 128 | 120/128 (94%) | 4 of 4 | 8.99e-27 | 0.021 | 0.107 |

## 4. The amendment with the Wald test at 5% in place of the threshold

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 14 | 0/14 (0%) | 14/14 (100%) | 141 | 46 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 8 | 0/8 (0%) | 8/8 (100%) | 33 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 0 | – | – | 33 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 6 | 0/6 (0%) | 6/6 (100%) | 35 | 10 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 0 | – | – | 40 | 18 |
| Textbook laws | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 33 | 33/33 (100%) | 33/33 (100%) | 44 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 3 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 2 | 2/2 (100%) | 2/2 (100%) | 17 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 14 | 14/14 (100%) | 14/14 (100%) | 3 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 0 | – | – | 21 | 0 |

## 5. The laws outside the class

| Name | Formula |
|---|---|
| atanlog | `1.5*atan(2*log(x0))` |
| fastwave | `log(x0) + 0.3*sin(4*log(x0))` |
| ratiowave | `2*x0/(1 + x0) + 0.3*cos(2*log(x0))` |
| twokinks | `0.8*log(x0) + 0.6*Max(log(x0) - 0.5, 0) - 0.9*Max(log(x0) + 1, 0)` |
| wave_025a | `0.842*log(x0) + -0.576*sin(0.8*log(x0) + 2.421) + 0.075*sin(1.6*log(x0) + 2.914) + -0.056*sin(2.4*log(x0) + 1.797)` |
| wave_025b | `1.290*log(x0) + -0.159*sin(0.8*log(x0) + 3.050) + 0.038*sin(1.6*log(x0) + 0.156) + 0.194*sin(2.4*log(x0) + 0.310)` |
| wave_050a | `1.422*log(x0) + 0.084*sin(0.8*log(x0) + 5.538) + -0.234*sin(1.6*log(x0) + 1.746) + 0.182*sin(2.4*log(x0) + 3.969)` |
| wave_050b | `0.512*log(x0) + -0.053*sin(0.8*log(x0) + 4.730) + -0.053*sin(1.6*log(x0) + 2.043) + -0.111*sin(2.4*log(x0) + 1.916)` |
| wave_100a | `0.717*log(x0) + 0.080*sin(0.8*log(x0) + 6.150) + 0.773*sin(1.6*log(x0) + 3.060) + -0.107*sin(2.4*log(x0) + 2.643)` |
| wave_100b | `0.640*log(x0) + -0.054*sin(0.8*log(x0) + 0.013) + -0.198*sin(1.6*log(x0) + 2.256) + -0.324*sin(2.4*log(x0) + 4.069)` |
| wave_150a | `0.590*log(x0) + -0.756*sin(0.8*log(x0) + 4.131) + 0.790*sin(1.6*log(x0) + 1.874) + 0.674*sin(2.4*log(x0) + 0.756)` |
| wave_150b | `1.104*log(x0) + -0.686*sin(0.8*log(x0) + 5.127) + -0.634*sin(1.6*log(x0) + 2.988) + 0.927*sin(2.4*log(x0) + 0.998)` |
