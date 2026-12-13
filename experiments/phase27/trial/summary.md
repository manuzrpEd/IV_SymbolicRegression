# Phase 27: accuracy against instrument strength (d = 2, n = 1,000) — TRIAL seeds, not evidence

Written by `experiments/phase27.py --part report --trial` from 2 analysed samples of this phase (2 in the trial). Errors: function RMS(f_hat - f0)/sd(f0); derivatives in log x, pooled, relative; elasticities in absolute units. "P closer": samples in which P's error is below the baseline's by more than 1e-9, out of the samples with both. The estimators are those of Phase 26.

## 0. The levels

| pi | first-stage R^2 (design) | n pi^2 | samples analysed | K | first-stage F, x0: median (min-max) | first-stage F, x1: median (min-max) |
|---|---|---|---|---|---|---|
| 0.15 | 0.022 | 22.5 | 1 | 16 | 1.774 (1.774-1.774) | 2.191 (2.191-2.191) |
| 0.6 | 0.265 | 360.0 | 1 | 16 | 30.286 (30.286-30.286) | 30.071 (30.071-30.071) |

## 1. Function error in the sample

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.214 | 0.194 | 0.456 (1/1) | 0.360 (1/1) | 0.312 (1/1) | – | 0.686 (1/1) | 0.303 (1/1) | 0.150 (0/1) | 0.456 (1/1) | 0.328 (1/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.185 | 0.207 (1/1) | 0.210 (1/1) | 0.207 (1/1) | – | 0.164 (0/1) | 0.202 (1/1) | 0.042 (0/1) | 0.207 (1/1) | 0.217 (1/1) |

## 2. Function error on a fresh sample

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.230 | 0.209 | 0.459 (1/1) | 0.351 (1/1) | 0.298 (1/1) | – | 0.697 (1/1) | 0.319 (1/1) | 0.157 (0/1) | 0.459 (1/1) | 0.332 (1/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.182 | 0.207 (1/1) | 0.214 (1/1) | 0.207 (1/1) | – | 0.167 (0/1) | 0.203 (1/1) | 0.049 (0/1) | 0.207 (1/1) | 0.217 (1/1) |

## 3. Derivative error in log x, pooled

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.276 | 0.250 | 0.476 (1/1) | 0.460 (1/1) | 0.379 (1/1) | – | 0.746 (1/1) | 0.352 (1/1) | 0.227 (0/1) | 0.476 (1/1) | 0.382 (1/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.347 | 0.395 (1/1) | 0.399 (1/1) | 0.395 (1/1) | – | 0.326 (0/1) | 0.384 (1/1) | 0.096 (0/1) | 0.395 (1/1) | 0.393 (1/1) |

## 4. Elasticity error at the median point

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.100 | 0.090 | 0.044 (0/1) | 0.047 (0/1) | 0.040 (0/1) | – | 0.348 (1/1) | 0.139 (1/1) | 0.122 (1/1) | 0.044 (0/1) | 0.098 (0/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.381 | 0.426 (1/1) | 0.423 (1/1) | 0.426 (1/1) | – | 0.326 (0/1) | 0.393 (1/1) | 0.154 (0/1) | 0.426 (1/1) | 0.425 (1/1) |

## 5. Elasticity error, RMS over the interior points

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.104 | 0.094 | 1.031 (1/1) | 0.724 (1/1) | 0.696 (1/1) | – | 0.297 (1/1) | 0.495 (1/1) | 0.347 (1/1) | 1.031 (1/1) | 0.764 (1/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.371 | 0.423 (1/1) | 0.426 (1/1) | 0.423 (1/1) | – | 0.348 (0/1) | 0.411 (1/1) | 0.103 (0/1) | 0.423 (1/1) | 0.420 (1/1) |

## 6. Returns-to-scale error at the median point (d >= 2)

### A: listed: curve over pi

| x | samples | P | oracle | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 0.058 | 0.056 | 0.002 (0/1) | 0.093 (1/1) | 0.081 (1/1) | – | 0.696 (1/1) | 0.278 (1/1) | 0.245 (1/1) | 0.002 (0/1) | 0.195 (1/1) |

### B: in the class, on no list: curve over pi

(no samples)

### C: outside the class: curve over pi

| x | samples | P | sieve_add: median (P closer) | sieve: median (P closer) | pen: median (P closer) | pen_paper: median (P closer) | kiv: median (P closer) | rkhs: median (P closer) | cf: median (P closer) | loglin: median (P closer) | translog: median (P closer) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.6 | 1 | 0.762 | 0.851 (1/1) | 0.846 (1/1) | 0.851 (1/1) | – | 0.652 (0/1) | 0.786 (1/1) | 0.308 (0/1) | 0.851 (1/1) | 0.851 (1/1) |

## 7. Share within 0.2 (function error in the sample)

| pi | group | samples | P | T | LT | ST | oracle | sieve_add | sieve | pen | pen_paper | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | A | 1 | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 0.6 | C | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | – | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | – | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |

## 8. The arms: median function error and median derivative error

best: the smallest error in the sample among P's candidates (not an estimator: what P could select).

| pi | group | samples | P | T | LT | ST | oracle | best | derivative: P | T | LT | ST | oracle |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | A | 1 | 0.214 | 0.194 | 0.194 | 0.214 | 0.194 | 0.105 | 0.276 | 0.250 | 0.250 | 0.276 | 0.250 |
| 0.6 | C | 1 | 0.185 | 0.206 | 0.206 | 0.185 | – | 0.115 | 0.347 | 0.396 | 0.396 | 0.347 | – |

## 9. The true form: among the candidates of an arm / selected by it (groups A and B)

| pi | group | samples | P: among / selected | T: among / selected | LT: among / selected | ST: among / selected |
|---|---|---|---|---|---|---|
| 0.15 | A | 1 | 1 / 0 of 1 | 1 / 1 of 1 | 1 / 1 of 1 | 1 / 0 of 1 |

## 10. Verdicts of P

positive: the report identified (d = 2). The control-function check is recorded (amended) but is not part of the verdict at d = 2.

| pi | group | samples | identified (report) | amended | positive | positive and within 0.2 | not positive and within 0.2 |
|---|---|---|---|---|---|---|---|
| 0.15 | A | 1 | 0 | 0 | 0 | – | 0/1 (0%) |
| 0.6 | C | 1 | 0 | 0 | 0 | – | 1/1 (100%) |

## 11. Worker-seconds per sample (medians)

As in Phase 26: an arm is charged its first step, library, searches, the refits of its candidates and its report and check; the first search of each worker process includes Julia's compilation. Baselines: their fit in the analysis.

| pi | samples | P | T | LT | ST | library | one search (not first) | sieve_add | sieve_tensor | pen | kiv | rkhs | cf | loglin | translog | run | analysis |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 1 | 922.277 | 8.749 | 83.807 | 766.352 | 46.744 | 196.394 | 0.261 | 0.372 | 1.383 | 1.567 | 1.705 | 0.875 | 0.000 | 0.000 | 966.029 | 9.131 |
| 0.6 | 1 | 411.743 | 6.796 | 61.519 | 286.157 | 35.560 | 93.015 | 0.430 | 0.366 | 1.495 | 1.639 | 1.852 | 0.860 | 0.000 | 0.000 | 413.901 | 11.526 |

## 12. Failures (this phase)

- run records with an error: 0 of 2 (samples never run successfully: 0)
- analysis records with an exception: 0 of 2
- estimators that raised: none

