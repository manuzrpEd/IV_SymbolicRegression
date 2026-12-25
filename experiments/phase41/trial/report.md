# Phase 41: the Monte Carlo calibrated to the Engel samples

Written by `experiments/phase41.py --part report` from 7 replications of the TRIAL (replication numbers outside the design; a test of the code).

## Arm ns: median function error | median elasticity error | reported | coverage of the elasticity at the median (intervals) | median length

### BDP wl cov (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.174 | 0.076 | 0.00 | - | - |
| cf_u2 | 0.190 | 0.116 | - | 1.00 (1) | 0.592 |
| F_cv | 0.092 | 0.036 | 1.00 | 1.00 (1) | 0.158 |
| F_u2 | 0.092 | 0.036 | 1.00 | - | - |
| G5_u2 | 0.112 | 0.047 | 1.00 | 1.00 (1) | 0.135 |
| GL5_u2 | 0.112 | 0.047 | 1.00 | 1.00 (1) | 0.135 |
| G10_u2 | 0.112 | 0.047 | 1.00 | - | - |
| A5 | 0.112 | 0.047 | - | - | - |
| wl | 0.071 | 0.028 | - | 1.00 (1) | 0.135 |
| quad | 0.119 | 0.048 | - | 1.00 (1) | 0.125 |
| pl | 0.071 | 0.028 | - | 1.00 (1) | 0.201 |
| fp | 0.164 | 0.065 | - | 1.00 (1) | 0.226 |
| sw | 0.075 | 0.027 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (1) | 0.153 |
| interval Bu5_u2 | - | - | - | 1.00 (1) | 0.592 |
| interval WL5_u2 | - | - | - | 1.00 (1) | 0.153 |
| interval wl_delta | - | - | - | 1.00 (1) | 0.114 |
| interval quad_delta | - | - | - | 1.00 (1) | 0.118 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 0.00, 0.00, 0.00; quad 1.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

### E95 kink base (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.659 | 0.099 | 0.00 | - | - |
| cf_u2 | 0.691 | 0.280 | - | 1.00 (1) | 2.250 |
| F_cv | 0.703 | 0.088 | 1.00 | 1.00 (1) | 0.188 |
| F_u2 | 0.703 | 0.088 | 1.00 | - | - |
| G5_u2 | 0.700 | 0.085 | 1.00 | 1.00 (1) | 0.528 |
| GL5_u2 | 0.700 | 0.085 | 1.00 | 1.00 (1) | 0.528 |
| G10_u2 | 0.699 | 0.085 | 1.00 | - | - |
| A5 | 0.700 | 0.085 | - | - | - |
| wl | 0.379 | 0.106 | - | 1.00 (1) | 0.195 |
| quad | 0.458 | 0.090 | - | 1.00 (1) | 0.218 |
| pl | 0.589 | 0.110 | - | 1.00 (1) | 0.354 |
| fp | 0.612 | 0.092 | - | 1.00 (1) | 0.240 |
| sw | 0.426 | 0.088 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (1) | 0.158 |
| interval Bu5_u2 | - | - | - | 1.00 (1) | 1.667 |
| interval WL5_u2 | - | - | - | 1.00 (1) | 0.158 |
| interval wl_delta | - | - | - | 1.00 (1) | 0.180 |
| interval quad_delta | - | - | - | 1.00 (1) | 0.210 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 1.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

### E95 wl base (2 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.093 | 0.004 | 0.00 | - | - |
| cf_u2 | 0.174 | 0.063 | - | 1.00 (2) | 0.381 |
| F_cv | 0.160 | 0.037 | 1.00 | 1.00 (2) | 0.219 |
| F_u2 | 0.160 | 0.037 | 1.00 | - | - |
| G5_u2 | 0.143 | 0.030 | 1.00 | - | - |
| GL5_u2 | 0.143 | 0.030 | 1.00 | - | - |
| G10_u2 | 0.143 | 0.030 | 1.00 | - | - |
| A5 | 0.143 | 0.030 | - | - | - |
| wl | 0.093 | 0.004 | - | 1.00 (2) | 0.195 |
| quad | 0.152 | 0.035 | - | 1.00 (2) | 0.222 |
| pl | 0.093 | 0.004 | - | 1.00 (2) | 0.216 |
| fp | 0.143 | 0.028 | - | 1.00 (2) | 0.225 |
| sw | 0.157 | 0.036 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (2) | 0.215 |
| interval Bu5_u2 | - | - | - | - | - |
| interval WL5_u2 | - | - | - | 1.00 (2) | 0.215 |
| interval wl_delta | - | - | - | 1.00 (2) | 0.175 |
| interval quad_delta | - | - | - | 1.00 (2) | 0.204 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 0.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.50

### SHIW lib base (2 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.092 | 0.098 | 0.00 | - | - |
| cf_u2 | 0.109 | 0.157 | - | 1.00 (2) | 1.016 |
| F_cv | 0.088 | 0.103 | 1.00 | 1.00 (2) | 0.662 |
| F_u2 | 0.053 | 0.043 | 0.50 | - | - |
| G5_u2 | 0.060 | 0.044 | 1.00 | 1.00 (2) | 0.554 |
| GL5_u2 | 0.060 | 0.044 | 1.00 | 1.00 (2) | 0.554 |
| G10_u2 | 0.058 | 0.042 | 1.00 | - | - |
| A5 | 0.069 | 0.063 | - | - | - |
| wl | 0.122 | 0.130 | - | 1.00 (2) | 0.514 |
| quad | 0.062 | 0.049 | - | 1.00 (2) | 0.516 |
| pl | 0.102 | 0.092 | - | 1.00 (2) | 0.537 |
| fp | 0.121 | 0.121 | - | 1.00 (2) | 0.557 |
| sw | 0.094 | 0.090 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (2) | 0.568 |
| interval Bu5_u2 | - | - | - | 1.00 (2) | 0.946 |
| interval WL5_u2 | - | - | - | 1.00 (2) | 0.568 |
| interval wl_delta | - | - | - | 1.00 (2) | 0.499 |
| interval quad_delta | - | - | - | 1.00 (2) | 0.515 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.50, 0.00; wl 0.50, 0.50, 0.50; quad 0.00, 0.00, 0.00; check 0.50; lack of fit against cv without degrees of freedom 0.00

### SHIW quad cov (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.098 | 0.063 | 0.00 | - | - |
| cf_u2 | 0.135 | 0.152 | - | 1.00 (1) | 0.587 |
| F_cv | 0.132 | 0.076 | 1.00 | 1.00 (1) | 0.384 |
| F_u2 | 0.132 | 0.076 | 1.00 | - | - |
| G5_u2 | 0.101 | 0.064 | 1.00 | - | - |
| GL5_u2 | 0.101 | 0.064 | 1.00 | - | - |
| G10_u2 | 0.098 | 0.064 | 1.00 | - | - |
| A5 | 0.101 | 0.064 | - | - | - |
| wl | 0.154 | 0.169 | - | 1.00 (1) | 0.268 |
| quad | 0.074 | 0.073 | - | 1.00 (1) | 0.296 |
| pl | 0.074 | 0.073 | - | 1.00 (1) | 0.287 |
| fp | 0.097 | 0.050 | - | 1.00 (1) | 0.290 |
| sw | 0.097 | 0.050 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (1) | 0.350 |
| interval Bu5_u2 | - | - | - | - | - |
| interval WL5_u2 | - | - | - | 1.00 (1) | 0.350 |
| interval wl_delta | - | - | - | 1.00 (1) | 0.284 |
| interval quad_delta | - | - | - | 1.00 (1) | 0.309 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 1.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

## Arm s: median function error | median elasticity error | reported | coverage of the elasticity at the median (intervals) | median length

### E95 kink base (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.659 | 0.099 | 0.00 | - | - |
| cf_u2 | 0.691 | 0.280 | - | 1.00 (1) | 2.250 |
| F_cv | 0.703 | 0.088 | 1.00 | 1.00 (1) | 0.190 |
| F_u2 | 0.703 | 0.088 | 1.00 | - | - |
| G5_u2 | 0.690 | 0.083 | 1.00 | 1.00 (1) | 0.477 |
| GL5_u2 | 0.700 | 0.085 | 1.00 | 1.00 (1) | 0.528 |
| G10_u2 | 0.688 | 0.083 | 1.00 | - | - |
| A5 | 0.690 | 0.083 | - | - | - |
| wl | 0.379 | 0.106 | - | 1.00 (1) | 0.195 |
| quad | 0.458 | 0.090 | - | 1.00 (1) | 0.218 |
| pl | 0.589 | 0.110 | - | 1.00 (1) | 0.354 |
| fp | 0.612 | 0.092 | - | 1.00 (1) | 0.240 |
| sw | 0.426 | 0.088 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (1) | 0.197 |
| interval Bu5_u2 | - | - | - | 1.00 (1) | 1.667 |
| interval WL5_u2 | - | - | - | 1.00 (1) | 0.158 |
| interval wl_delta | - | - | - | 1.00 (1) | 0.180 |
| interval quad_delta | - | - | - | 1.00 (1) | 0.210 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 1.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

### E95 wl base (1 replications)

| estimator | function | elasticity | reported | coverage | length |
|---|---:|---:|---:|---:|---:|
| cf | 0.111 | 0.001 | 0.00 | - | - |
| cf_u2 | 0.154 | 0.057 | - | 1.00 (1) | 0.416 |
| F_cv | 0.111 | 0.003 | 1.00 | 1.00 (1) | 0.197 |
| F_u2 | 0.111 | 0.003 | 1.00 | - | - |
| G5_u2 | 0.111 | 0.001 | 1.00 | - | - |
| GL5_u2 | 0.113 | 0.005 | 1.00 | - | - |
| G10_u2 | 0.112 | 0.003 | 1.00 | - | - |
| A5 | 0.111 | 0.001 | - | - | - |
| wl | 0.111 | 0.001 | - | 1.00 (1) | 0.225 |
| quad | 0.112 | 0.007 | - | 1.00 (1) | 0.242 |
| pl | 0.111 | 0.001 | - | 1.00 (1) | 0.225 |
| fp | 0.111 | 0.001 | - | 1.00 (1) | 0.242 |
| sw | 0.111 | 0.001 | - | - | - |
| interval W5_u2 | - | - | - | 1.00 (1) | 0.233 |
| interval Bu5_u2 | - | - | - | - | - |
| interval WL5_u2 | - | - | - | 1.00 (1) | 0.250 |
| interval wl_delta | - | - | - | 1.00 (1) | 0.180 |
| interval quad_delta | - | - | - | 1.00 (1) | 0.215 |

Rejection at 5% (cv, u2, J): selected formula 0.00, 0.00, 0.00; wl 0.00, 0.00, 0.00; quad 0.00, 0.00, 0.00; check 0.00; lack of fit against cv without degrees of freedom 0.00

## The application again

| sample | units | cov | verdict (Phase 39 rule) | selected | elasticity at the median: formula [bootstrap] | wl [delta] [pairs] | quad [pairs] | G5_u2 [B5_u2] | cf_u2 [interval] |
|---|---|---|---|---|---|---|---|---|---|
| GAS | file | False | formula | `-10.0*log(x0)**2 + 5.01169629853688*log(x0) + 6.58` | 0.922 [0.786, 0.952] | 0.901 [0.801, 1.001] [0.703, 0.984] | 0.927 [0.628, 0.982] | 0.909 - | 0.933 [-0.101, 8.948] |

