# Phase 41 (draft): the Monte Carlo calibrated to the Engel samples

Written by `experiments/phase41.py --part report` from 3 replications of the TRIAL (replication numbers outside the design; a test of the code).

## Arm ns: median function error | median elasticity error | reported | coverage of the elasticity at the median (intervals) | median length

### E95 wl base (2 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.093 | 0.004 | 0.00 | - | - |
| cf_u2 | 0.174 | 0.063 | - | 1.00 (2) | 0.381 |
| F_cv | 0.160 | 0.037 | 1.00 | 1.00 (2) | 0.219 |
| F_u2 | 0.160 | 0.037 | 1.00 | - | - |
| G5_u2 | 0.143 | 0.030 | 1.00 | 1.00 (2) | 0.215 |
| GL5_u2 | 0.143 | 0.030 | 1.00 | 1.00 (2) | 0.215 |
| G10_u2 | 0.143 | 0.030 | 1.00 | 1.00 (2) | 0.216 |
| A5 | 0.143 | 0.030 | - | - | - |
| wl | 0.093 | 0.004 | - | 1.00 (2) | 0.195 |
| quad | 0.152 | 0.035 | - | 1.00 (2) | 0.222 |
| pl | 0.093 | 0.004 | - | 1.00 (2) | 0.216 |
| fp | 0.143 | 0.028 | - | 1.00 (2) | 0.225 |
| sw | 0.157 | 0.036 | - | - | - |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 0.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.50

### SHIW quad cov (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.098 | 0.063 | 0.00 | - | - |
| cf_u2 | 0.135 | 0.152 | - | 1.00 (1) | 0.587 |
| F_cv | 0.132 | 0.076 | 1.00 | 1.00 (1) | 0.384 |
| F_u2 | 0.132 | 0.076 | 1.00 | - | - |
| G5_u2 | 0.101 | 0.064 | 1.00 | 1.00 (1) | 0.350 |
| GL5_u2 | 0.101 | 0.064 | 1.00 | 1.00 (1) | 0.350 |
| G10_u2 | 0.098 | 0.064 | 1.00 | 1.00 (1) | 0.343 |
| A5 | 0.101 | 0.064 | - | - | - |
| wl | 0.154 | 0.169 | - | 1.00 (1) | 0.268 |
| quad | 0.074 | 0.073 | - | 1.00 (1) | 0.296 |
| pl | 0.074 | 0.073 | - | 1.00 (1) | 0.287 |
| fp | 0.097 | 0.050 | - | 1.00 (1) | 0.290 |
| sw | 0.097 | 0.050 | - | - | - |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 1.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

## Arm s: median function error | median elasticity error | reported | coverage of the elasticity at the median (intervals) | median length

### E95 wl base (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.111 | 0.001 | 0.00 | - | - |
| cf_u2 | 0.154 | 0.057 | - | 1.00 (1) | 0.416 |
| F_cv | 0.111 | 0.003 | 1.00 | 1.00 (1) | 0.197 |
| F_u2 | 0.111 | 0.003 | 1.00 | - | - |
| G5_u2 | 0.111 | 0.001 | 1.00 | 1.00 (1) | 0.233 |
| GL5_u2 | 0.113 | 0.005 | 1.00 | 1.00 (1) | 0.250 |
| G10_u2 | 0.112 | 0.003 | 1.00 | 1.00 (1) | 0.238 |
| A5 | 0.111 | 0.001 | - | - | - |
| wl | 0.111 | 0.001 | - | 1.00 (1) | 0.225 |
| quad | 0.112 | 0.007 | - | 1.00 (1) | 0.242 |
| pl | 0.111 | 0.001 | - | 1.00 (1) | 0.225 |
| fp | 0.111 | 0.001 | - | 1.00 (1) | 0.242 |
| sw | 0.111 | 0.001 | - | - | - |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 0.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

## The application again

| sample | units | cov | verdict (Phase 39 rule) | selected | elasticity at the median: formula [bootstrap] | wl [delta] [pairs] | quad [pairs] | G5_u2 [W5_u2] |
|---|---|---|---|---|---|---|---|---|
| GAS | file | False | formula | `-10.0*log(x0)**2 + 5.01169629853688*log(x0) + 6.58` | 0.922 [0.786, 0.952] | 0.901 [0.801, 1.001] [0.703, 0.984] | 0.927 [0.628, 0.982] | 0.909 [0.704, 0.975] |

