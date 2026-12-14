# Phase 28: Engel curves with two regressors on ENIGH 2022

Written by `experiments/phase28_enigh2.py --part report` from 24 run records and 16 analysis records (shares: food_home, food_away, clothing, energy, public_transport, vehicle_fuel, communications, leisure). The specification is the docstring of the script. Model: budget share w = f(x0, x1) + u, x0 = per-capita quarterly monetary expenditure in tens of thousands of pesos (endogenous), x1 = household size (exogenous); instruments: log per-capita wages and salaries and log household size; every moment variance clustered by primary sampling unit. Elasticity: 1 + (dw/dlog x0)/w, the expenditure elasticity at fixed household size; dw/dlog x1: the effect of household size at fixed per-capita expenditure.

## 0. Samples

| Share | Sample | Households | Sampling units | K | First step (J, q) | Median point (x0, x1) | Interior households |
|---|---|---|---|---|---|---|---|
| food_home | full | 32,007 | 9,003 | 36 | (8, 2) | (0.9268, 4) | 28,458 |
| food_home | half1 | 16,087 | 4,501 | 31 | (8, 2) | – | – |
| food_home | half2 | 15,920 | 4,502 | 31 | (4, 2) | – | – |
| food_away | full | 32,007 | 9,003 | 36 | (8, 1) | (0.9268, 4) | 28,458 |
| food_away | half1 | 16,087 | 4,501 | 31 | (8, 1) | – | – |
| food_away | half2 | 15,920 | 4,502 | 31 | (8, 1) | – | – |
| clothing | full | 32,007 | 9,003 | 36 | (8, 2) | (0.9268, 4) | 28,458 |
| clothing | half1 | 16,087 | 4,501 | 31 | (4, 0) | – | – |
| clothing | half2 | 15,920 | 4,502 | 31 | (8, 2) | – | – |
| energy | full | 32,007 | 9,003 | 36 | (8, 2) | (0.9268, 4) | 28,458 |
| energy | half1 | 16,087 | 4,501 | 31 | (4, 2) | – | – |
| energy | half2 | 15,920 | 4,502 | 31 | (8, 0) | – | – |
| public_transport | full | 32,007 | 9,003 | 36 | (8, 2) | (0.9268, 4) | 28,458 |
| public_transport | half1 | 16,087 | 4,501 | 31 | (8, 0) | – | – |
| public_transport | half2 | 15,920 | 4,502 | 31 | (8, 2) | – | – |
| vehicle_fuel | full | 32,007 | 9,003 | 36 | (8, 2) | (0.9268, 4) | 28,458 |
| vehicle_fuel | half1 | 16,087 | 4,501 | 31 | (8, 2) | – | – |
| vehicle_fuel | half2 | 15,920 | 4,502 | 31 | (6, 2) | – | – |
| communications | full | 32,007 | 9,003 | 36 | (6, 1) | (0.9268, 4) | 28,458 |
| communications | half1 | 16,087 | 4,501 | 31 | (6, 1) | – | – |
| communications | half2 | 15,920 | 4,502 | 31 | (6, 2) | – | – |
| leisure | full | 32,007 | 9,003 | 36 | (6, 2) | (0.9268, 4) | 28,458 |
| leisure | half1 | 16,087 | 4,501 | 31 | (6, 0) | – | – |
| leisure | half2 | 15,920 | 4,502 | 31 | (6, 0) | – | – |

## 1. The procedure P on the whole sample

| Share | Selected formula (sources) | p | nodes | S (5% critical value) | Verdict | Candidates (finite) | Forms not rejected | Distinct functions in the set | Farthest not rejected (sd) | First-stage R² of log x0 |
|---|---|---|---|---|---|---|---|---|---|---|
| food_home | `Max(0.4762, x1**(-0.3953))/(x0 + x1**(-0.2072))` (c3) | 3 | 13 | 32.0 (51.0) | weakly identified | 78 (77) | 38 | 18 | 0.085 | 0.482 |
| food_away | `0.1385*x0/Max(2.766, x0 + log(x1))` (c2) | 2 | 11 | 49.8 (51.0) | identified | 81 (81) | 37 | 11 | 0.096 | 0.482 |
| clothing | `0.05304 - 0.09136/(x1 + x1**x0)` (c2) | 2 | 11 | 58.4 (51.0) | rejected | 76 (76) | 3 | 1 | 0.054 | 0.482 |
| energy | `0.05557/Max(x0, log(x1))**0.3735` (c2) | 2 | 8 | 68.7 (51.0) | rejected | 76 (71) | 0 | 0 | 0.000 | 0.482 |
| public_transport | `0.4312/(x0**x0*x1 + 4.939)` (c1) | 2 | 11 | 100.3 (51.0) | rejected | 76 (76) | 0 | 0 | 0.000 | 0.482 |
| vehicle_fuel | `0.1251*exp(-7.091/(x0*x1*(x1 + 1.314)**x0))` (c3) | 3 | 18 | 88.8 (51.0) | rejected | 72 (72) | 0 | 0 | 0.000 | 0.482 |
| communications | `0.1133/Max(exp(Max(0.6168, 1/(x0*x1**0.4338))), log(x0*x1))` (c2) | 3 | 19 | 78.2 (51.0) | rejected | 73 (69) | 0 | 0 | 0.000 | 0.482 |
| leisure | `0.0008016*x1 + 0.0449 - 0.04734*exp(-0.3416*x0)` (lib) | 4 | 11 | 55.6 (51.0) | rejected | 69 (69) | 1 | 1 | 0.162 | 0.482 |

"Forms not rejected" counts the selected form when its S test does not reject it. "Distinct functions in the set" merges forms greedily: in increasing order of S, a form is counted unless its fit is within 0.01 of a form already counted (root mean square of the difference over the sample, in sd of the share). The forms, in increasing order of S, each at the constants that minimise its S statistic, with its S, its distance from the selected formula (the identification report's: sd of the selected function, the 5% largest differences left out), at the median point the share, the elasticity and dw/dlog x1, and, for a merged form, the counted form it is merged into:

- food_home:
  - [1] `(4.427/(x0 + 2.66)**1.899 + 0.277*exp(-0.3139*x1))**1.395` (S 22.5, 0.045 sd away; w 0.3492, elasticity 0.430, dw/dlog x1 -0.1026)
  - [2] `(10.0/(x0 + 3.293)**2.272 + 10.0/(x1 + 5.532)**1.981)**1.493` (S 22.8, 0.045 sd away; w 0.3493, elasticity 0.428, dw/dlog x1 -0.1007; the same function as [1], 0.0051 sd of the share away)
  - [3] `(0.3847/x1**0.3116 + 10.0/(x0 + 3.652)**2.171)**2.191` (S 24.9, 0.039 sd away; w 0.3479, elasticity 0.427, dw/dlog x1 -0.0960)
  - [4] `(0.4737/(x1 + 0.8221)**0.531 + 0.5725*exp(-0.6313*x0))**1.619` (S 26.1, 0.064 sd away; w 0.3515, elasticity 0.424, dw/dlog x1 -0.0982)
  - [5] `(0.4089/x1**0.3137 + 0.5465*exp(-0.6012*x0))**1.91` (S 26.5, 0.061 sd away; w 0.3507, elasticity 0.423, dw/dlog x1 -0.0963; the same function as [4], 0.0068 sd of the share away)
  - [6] `(-0.7398*x0/(x0 + 1.558) + 0.9726/x1**0.1038)**1.861` (S 27.5, 0.028 sd away; w 0.3472, elasticity 0.432, dw/dlog x1 -0.0997)
  - [7] `(0.2824*exp(-0.2984*x1) + 0.5908*exp(-0.7107*x0))**1.106` (S 29.3, 0.080 sd away; w 0.3542, elasticity 0.431, dw/dlog x1 -0.1023)
  - [8] `10.0/(x0 + 2.96)**2.509 - 0.06708 + 0.2763*exp(-0.289*x1)` (S 30.5, 0.063 sd away; w 0.3514, elasticity 0.436, dw/dlog x1 -0.1005)
  - [9] `1/(x1**0.4227*Max(x0 + x1**(-0.2698), x1**(-0.6236) + 0.5517))` (S 31.2, 0.031 sd away; w 0.3447, elasticity 0.426, dw/dlog x1 -0.1061)
  - [10] `10.0/(x0 + 2.958)**2.511 + 9.978/(x1 + 6.071)**1.869 - 0.1131` (S 31.9, 0.063 sd away; w 0.3514, elasticity 0.435, dw/dlog x1 -0.0989; the same function as [8], 0.0021 sd of the share away)
  - [11] `Max(0.4738, x1**(-0.398))/(x0 + x1**(-0.2126))` (S 32.0, the selected form; w 0.3446, elasticity 0.446, dw/dlog x1 -0.1045)
  - [12] `-0.3987*x1/(x1 + 3.29) + 10.0/(x0 + 2.955)**2.513 + 0.2393` (S 32.4, 0.063 sd away; w 0.3515, elasticity 0.435, dw/dlog x1 -0.0987; the same function as [8], 0.0030 sd of the share away)
  - [13] `1/((log(x1)**(-0.5813) + Max(0.2784, x0))**1.101*log(x1 + 0.7656))` (S 32.5, 0.042 sd away; w 0.3450, elasticity 0.418, dw/dlog x1 -0.1104)
  - [14] `-0.0153 + 0.2772*exp(-0.3137*x1) + 0.5799*exp(-0.7442*x0)` (S 32.7, 0.085 sd away; w 0.3547, elasticity 0.434, dw/dlog x1 -0.0992; the same function as [7], 0.0087 sd of the share away)
  - [15] `2.137/x1**0.04845 + 10.0/(x0 + 2.956)**2.512 - 1.978` (S 34.1, 0.064 sd away; w 0.3517, elasticity 0.435, dw/dlog x1 -0.0968; the same function as [8], 0.0052 sd of the share away)
  - [16] `10.0/(x0 + 2.95)**2.517 - 0.09618*log(x1 - 0.04981) + 0.1535` (S 34.2, 0.063 sd away; w 0.3517, elasticity 0.435, dw/dlog x1 -0.0974; the same function as [8], 0.0056 sd of the share away)
  - [17] `10.0/(x0 + 2.948)**2.518 - 0.09771*log(x1) + 0.1571` (S 34.2, 0.063 sd away; w 0.3517, elasticity 0.435, dw/dlog x1 -0.0977; the same function as [8], 0.0058 sd of the share away)
  - [18] `10.0/(x1 + 5.7)**1.939 - 0.05814 + 0.5799*exp(-0.7452*x0)` (S 34.5, 0.085 sd away; w 0.3548, elasticity 0.434, dw/dlog x1 -0.0977; the same function as [7], 0.0087 sd of the share away)
  - [19] `1/(x1**0.4235*(x1**(-0.27) + Max(0.2566, x0)))` (S 35.0, 0.030 sd away; w 0.3443, elasticity 0.426, dw/dlog x1 -0.1062)
  - [20] `-0.4016*x1/(x1 + 2.8) + 0.3006 + 0.58*exp(-0.7462*x0)` (S 35.2, 0.085 sd away; w 0.3548, elasticity 0.434, dw/dlog x1 -0.0973; the same function as [7], 0.0087 sd of the share away)
  - [21] `0.836/log(2.606*Max(1.886, (x1 + 0.9031)**x0))` (S 36.7, 0.076 sd away; w 0.3438, elasticity 0.394, dw/dlog x1 -0.1069)
  - [22] `-0.08957*log(x1 - 0.2654) + 0.183 + 0.5801*exp(-0.7481*x0)` (S 37.6, 0.085 sd away; w 0.3550, elasticity 0.434, dw/dlog x1 -0.0959; the same function as [7], 0.0097 sd of the share away)
  - [23] `-0.09774*log(x1) + 0.2018 + 0.5804*exp(-0.7532*x0)` (S 37.9, 0.085 sd away; w 0.3551, elasticity 0.432, dw/dlog x1 -0.0977; the same function as [7], 0.0094 sd of the share away)
  - [24] `1/(x1**0.4078*(x0 + x1**(-0.2338)))` (S 38.0, 0.012 sd away; w 0.3443, elasticity 0.438, dw/dlog x1 -0.1051)
  - [25] `1/(x1**0.4078*(x0 + x1**(-0.2338)))` (S 38.0, 0.012 sd away; w 0.3443, elasticity 0.438, dw/dlog x1 -0.1051; the same function as [24], 0.0000 sd of the share away)
  - [26] `1/(x1**0.4078*(x0 + x1**(-0.2338)))` (S 38.0, 0.012 sd away; w 0.3443, elasticity 0.438, dw/dlog x1 -0.1051; the same function as [24], 0.0000 sd of the share away)
  - [27] `-9.799*x1**0.009856 + 10.0 + 0.5805*exp(-0.7538*x0)` (S 38.1, 0.085 sd away; w 0.3551, elasticity 0.432, dw/dlog x1 -0.0979; the same function as [7], 0.0095 sd of the share away)
  - [28] `1/((x0 + log(x1)**(-0.5535))**1.081*log(x1 + 0.8334))` (S 38.2, 0.027 sd away; w 0.3443, elasticity 0.431, dw/dlog x1 -0.1105)
  - [29] `-0.7774*x0/(x0 + 1.033) + 0.622 + 0.2771*exp(-0.2684*x1)` (S 38.2, 0.049 sd away; w 0.3490, elasticity 0.445, dw/dlog x1 -0.1017)
  - [30] `-0.7776*x0/(x0 + 1.03) + 10.0/(x1 + 6.602)**1.781 + 0.568` (S 39.2, 0.050 sd away; w 0.3491, elasticity 0.445, dw/dlog x1 -0.1003; the same function as [29], 0.0020 sd of the share away)
  - [31] `-0.7778*x0/(x0 + 1.028) - 0.4003*x1/(x1 + 3.772) + 0.9239` (S 39.6, 0.049 sd away; w 0.3491, elasticity 0.444, dw/dlog x1 -0.1000; the same function as [29], 0.0028 sd of the share away)
  - [32] `-0.7782*x0/(x0 + 1.023) - 0.1028*log(x1 + 0.1646) + 0.8657` (S 40.9, 0.050 sd away; w 0.3492, elasticity 0.444, dw/dlog x1 -0.0987; the same function as [29], 0.0051 sd of the share away)
  - [33] `-0.7777*x0/(x0 + 1.03) - 0.09774*log(x1) + 0.853` (S 41.0, 0.050 sd away; w 0.3492, elasticity 0.445, dw/dlog x1 -0.0977; the same function as [29], 0.0050 sd of the share away)
  - [34] `-0.7776*x0/(x0 + 1.032) + 10.0/x1**0.00989 - 9.147` (S 41.1, 0.051 sd away; w 0.3491, elasticity 0.445, dw/dlog x1 -0.0976; the same function as [29], 0.0050 sd of the share away)
  - [35] `1/(x1**0.435*(x0 + (x0 + x1 - 0.9458)**(-0.3001)))` (S 41.7, 0.025 sd away; w 0.3447, elasticity 0.445, dw/dlog x1 -0.1067)
  - [36] `1/(x1**0.3757*(0.9449**x1 + Max(-0.4058**x1, x0)))` (S 43.5, 0.026 sd away; w 0.3446, elasticity 0.462, dw/dlog x1 -0.0933)
  - [37] `0.6907/((x0 + 0.663)**0.9494*(x1 - 0.7659)**0.219)` (S 43.9, 0.021 sd away; w 0.3439, elasticity 0.447, dw/dlog x1 -0.0932)
  - [38] `0.753/(x1**0.2885*(x0 + 0.5957)**0.9122)` (S 48.7, 0.026 sd away; w 0.3440, elasticity 0.445, dw/dlog x1 -0.0992)
- food_away:
  - [1] `0.002073 - 0.04709*Max(-x0, 0.7207*(x1 - 2.0)**0.3973 - 2.756)` (S 35.8, 0.085 sd away; w 0.0457, elasticity 1.955, dw/dlog x1 0.0000)
  - [2] `-0.5279*Max(0.041*log(x1 - 1.684) - 1.192, -exp(0.08234*x0)) - 0.5244` (S 36.4, 0.089 sd away; w 0.0454, elasticity 1.958, dw/dlog x1 0.0000; the same function as [1], 0.0084 sd of the share away)
  - [3] `0.00347 - 0.04554*Max(-x0**1.041, 0.4718*log(x1 - 1.704) - 2.212)` (S 36.5, 0.086 sd away; w 0.0455, elasticity 1.962, dw/dlog x1 0.0000; the same function as [1], 0.0051 sd of the share away)
  - [4] `0.001985 - 0.04723*Max(-x0, 0.4541*log(x1 - 1.717) - 2.16)` (S 36.5, 0.083 sd away; w 0.0458, elasticity 1.957, dw/dlog x1 0.0000; the same function as [1], 0.0032 sd of the share away)
  - [5] `7.379 - 7.377*Max(0.002907*log(x1 - 1.719) + 0.9862, exp(-0.006442*x0))` (S 36.5, 0.083 sd away; w 0.0458, elasticity 1.956, dw/dlog x1 0.0000; the same function as [1], 0.0031 sd of the share away)
  - [6] `0.003414 - 0.04561*Max(-x0**1.039, 7.758 - 10.0/(x1 - 1.646)**0.0507)` (S 36.6, 0.085 sd away; w 0.0456, elasticity 1.962, dw/dlog x1 0.0000; the same function as [1], 0.0052 sd of the share away)
  - [7] `-0.5192*Max(0.04163*log(x1 - 1.74) - 2.502, -log(x0 + 10.0)) - 1.195` (S 37.0, 0.080 sd away; w 0.0462, elasticity 1.953, dw/dlog x1 0.0000; the same function as [1], 0.0084 sd of the share away)
  - [8] `-0.5189*Max(1.87 - 4.373/(x1 - 1.73)**0.009638, -log(x0 + 10.0)) - 1.195` (S 37.0, 0.080 sd away; w 0.0462, elasticity 1.953, dw/dlog x1 0.0000; the same function as [1], 0.0084 sd of the share away)
  - [9] `5.418 - 6.769*Max(1.872 - 1.087/(x1 - 1.741)**0.002943, (x0 + 10.0)**(-0.09669))` (S 37.1, 0.079 sd away; w 0.0462, elasticity 1.953, dw/dlog x1 0.0000; the same function as [1], 0.0091 sd of the share away)
  - [10] `0.003756 - 0.04518*Max(-x0**1.046, -3.858/x1**0.7694 - 0.5042)` (S 37.3, 0.087 sd away; w 0.0455, elasticity 1.959, dw/dlog x1 0.0000)
  - [11] `0.002117 - 0.04704*Max(-x0, -3.746/x1**0.8018 - 0.5588)` (S 37.4, 0.084 sd away; w 0.0457, elasticity 1.954, dw/dlog x1 0.0000; the same function as [10], 0.0039 sd of the share away)
  - [12] `-0.3387*Max(-1.242 - 2.955*exp(-1.567*x1), -exp(0.124*x0)) - 0.3349` (S 37.5, 0.096 sd away; w 0.0451, elasticity 1.968, dw/dlog x1 0.0000)
  - [13] `6.07 - 6.068*Max(2.54*x1/(x1 + 0.01159) - 1.547, exp(-0.007826*x0))` (S 37.5, 0.083 sd away; w 0.0458, elasticity 1.955, dw/dlog x1 0.0000; the same function as [10], 0.0053 sd of the share away)
  - [14] `0.003276 - 0.04577*Max(-x0**1.035, -10.0*x1/(x1 - 0.3034) + 9.02)` (S 37.5, 0.085 sd away; w 0.0456, elasticity 1.961, dw/dlog x1 0.0000; the same function as [10], 0.0053 sd of the share away)
  - [15] `0.002018 - 0.0472*Max(-x0, -10.0*x1/(x1 - 0.2994) + 9.037)` (S 37.5, 0.083 sd away; w 0.0458, elasticity 1.956, dw/dlog x1 0.0000; the same function as [1], 0.0064 sd of the share away)
  - [16] `-0.393*Max(0.1388*log(x1) - 1.406, -exp(0.1068*x0)) - 0.3887` (S 37.9, 0.094 sd away; w 0.0451, elasticity 1.951, dw/dlog x1 0.0000)
  - [17] `0.004084 - 0.04477*Max(-x0**1.07, -1.735 - 10.0*exp(-1.123*x1))` (S 37.9, 0.089 sd away; w 0.0454, elasticity 1.973, dw/dlog x1 0.0000; the same function as [12], 0.0082 sd of the share away)
  - [18] `-0.5169*Max(-0.3521/x1**0.8665 - 2.363, -log(x0 + 10.0)) - 1.19` (S 37.9, 0.081 sd away; w 0.0462, elasticity 1.950, dw/dlog x1 0.0000)
  - [19] `-0.5174*Max(7.622*x1/(x1 + 0.04797) - 10.0, -log(x0 + 10.0)) - 1.191` (S 38.0, 0.080 sd away; w 0.0462, elasticity 1.951, dw/dlog x1 0.0000; the same function as [18], 0.0013 sd of the share away)
  - [20] `0.001675 - 0.04748*Max(-x0, -1.687 - 10.0*exp(-1.139*x1))` (S 38.0, 0.085 sd away; w 0.0457, elasticity 1.963, dw/dlog x1 0.0000; the same function as [1], 0.0086 sd of the share away)
  - [21] `0.004596 - 0.04416*Max(-x0**1.064, 1.259*log(x1) - 3.635)` (S 38.0, 0.091 sd away; w 0.0453, elasticity 1.956, dw/dlog x1 0.0000; the same function as [16], 0.0039 sd of the share away)
  - [22] `0.002385 - 0.04668*Max(-x0, 1.216*log(x1) - 3.52)` (S 38.1, 0.087 sd away; w 0.0456, elasticity 1.948, dw/dlog x1 0.0000; the same function as [16], 0.0088 sd of the share away)
  - [23] `10.0 - 9.998*Max(0.005685*log(x1) + 0.9835, exp(-0.004691*x0))` (S 38.2, 0.087 sd away; w 0.0457, elasticity 1.948, dw/dlog x1 0.0000; the same function as [16], 0.0092 sd of the share away)
  - [24] `-0.5223*Max(-2.465 - 2.122*exp(-1.564*x1), -log(x0 + 10.0)) - 1.203` (S 38.4, 0.084 sd away; w 0.0461, elasticity 1.961, dw/dlog x1 0.0000)
  - [25] `-0.512*Max(0.1168*log(x1) - 2.635, -log(x0 + 10.0)) - 1.178` (S 38.8, 0.084 sd away; w 0.0461, elasticity 1.942, dw/dlog x1 0.0000)
  - [26] `6.731 - 8.028*Max((x0 + 10.0)**(-0.07657), 0.00747*log(x1) + 0.8172)` (S 38.9, 0.084 sd away; w 0.0461, elasticity 1.941, dw/dlog x1 0.0000; the same function as [25], 0.0008 sd of the share away)
  - [27] `-0.57*Max(-x0/(x0 + 10.0), 7.873*x1/(x1 + 0.04332) - 7.942) - 0.001708` (S 39.0, 0.079 sd away; w 0.0466, elasticity 1.949, dw/dlog x1 0.0000; the same function as [18], 0.0082 sd of the share away)
  - [28] `-0.5754*Max(-x0/(x0 + 10.0), -0.1501 - 1.915*exp(-1.538*x1)) - 0.002206` (S 39.5, 0.082 sd away; w 0.0466, elasticity 1.958, dw/dlog x1 0.0000; the same function as [24], 0.0084 sd of the share away)
  - [29] `-0.5638*Max(-x0/(x0 + 10.0), 0.1084*log(x1) - 0.3082) - 0.001265` (S 39.9, 0.082 sd away; w 0.0466, elasticity 1.940, dw/dlog x1 0.0000; the same function as [25], 0.0079 sd of the share away)
  - [30] `0.1482/Max(Max(2.991, x0 + log(x1))/x0, log(x1 + 1.276))` (S 40.6, 0.071 sd away; w 0.0459, elasticity 2.000, dw/dlog x1 0.0000)
  - [31] `0.00261 - 0.04624*Max(-x0, 0.3241*x1 - 3.241)` (S 43.0, 0.091 sd away; w 0.0455, elasticity 1.943, dw/dlog x1 0.0000)
  - [32] `-0.5096*Max(0.02969*x1 - 2.602, -log(x0 + 10.0)) - 1.173` (S 44.0, 0.086 sd away; w 0.0459, elasticity 1.941, dw/dlog x1 0.0000; the same function as [31], 0.0070 sd of the share away)
  - [33] `0.0006991 + 0.1393/Max(Max(2.835, x0 + log(x1))/x0, log(x1))` (S 45.6, 0.026 sd away; w 0.0462, elasticity 1.985, dw/dlog x1 0.0000)
  - [34] `0.14/Max(Max(2.798, x0 + log(x1))/x0, log(x1))` (S 45.7, 0.019 sd away; w 0.0464, elasticity 2.000, dw/dlog x1 0.0000; the same function as [33], 0.0038 sd of the share away)
  - [35] `0.14/Max(Max(2.798, x0 + log(x1))/x0, log(x1))` (S 45.7, 0.019 sd away; w 0.0464, elasticity 2.000, dw/dlog x1 0.0000; the same function as [33], 0.0038 sd of the share away)
  - [36] `0.1381*x0/Max(2.78, x0 + log(x1)) + 0.00039` (S 49.8, 0.009 sd away; w 0.0464, elasticity 1.992, dw/dlog x1 0.0000)
  - [37] `0.1385*x0/Max(2.759, x0 + log(x1))` (S 49.8, the selected form; w 0.0465, elasticity 2.000, dw/dlog x1 0.0000; the same function as [36], 0.0021 sd of the share away)
- clothing:
  - [1] `Max(0.05175 - 0.07556/(x1 + x1**x0 - 0.5865), 0.2147 - x0)` (S 50.5, 0.054 sd away; w 0.0410, elasticity 1.173, dw/dlog x1 0.0112)
  - [2] `Max(0.1631 - x0, -0.09178/(x1 + x1**x0)) + 0.05286` (S 50.9, 0.043 sd away; w 0.0408, elasticity 1.180, dw/dlog x1 0.0116; the same function as [1], 0.0076 sd of the share away)
  - [3] `Max(0.05286 - 0.09178/(x1 + x1**x0), 0.2159 - x0)` (S 50.9, 0.043 sd away; w 0.0408, elasticity 1.180, dw/dlog x1 0.0116; the same function as [1], 0.0076 sd of the share away)
- energy: none
- public_transport: none
- vehicle_fuel: none
- communications: none
- leisure:
  - [1] `0.009993/Max(0.2858, 1/(x1**0.2426*Max(0.5343, x0)**0.9375))` (S 48.0, 0.162 sd away; w 0.0130, elasticity 1.937, dw/dlog x1 0.0032)

Arms (selection only; their candidates are refitted once, with P's):

| Share | T: templates | LT: library + templates | ST: searches + templates |
|---|---|---|---|
| food_home | `-0.1696*log(x0) - 0.09191*log(x1) + 0.4632` (T) | `(0.2816*exp(-0.3219*x1) + 0.5883*exp(-0.7157*x0))**1.074` (lib) | `Max(0.4762, x1**(-0.3953))/(x0 + x1**(-0.2072))` (c3) |
| food_away | `-0.0216*log(x0)*log(x1) + 0.06566*log(x0) - 0.006965*log(x1) + 0.06106` (T) | `0.002514 - 0.04647*Max(-x0, 1.289*log(x1) - 3.616)` (lib) | `0.1385*x0/Max(2.766, x0 + log(x1))` (c2) |
| clothing | `0.007576*log(x0) + 0.01382*log(x1) + 0.02318` (T) | `0.007576*log(x0) + 0.01382*log(x1) + 0.02318` (T) | `0.05304 - 0.09136/(x1 + x1**x0)` (c2) |
| energy | `-0.006253*log(x0)**2 - 0.004174*log(x0) - 0.000635*log(x1)**2 - 0.004907*log(x1) + 0.05771` (T) | `0.05722 - 0.01779*Max(0.6062*log(x1) - 0.3811, log(x0))` (lib) | `0.05557/Max(x0, log(x1))**0.3735` (c2) |
| public_transport | `-0.007174*log(x0)**2 - 0.02138*log(x0) + 0.007783*log(x1)**2 - 0.03754*log(x1) + 0.08056` (T) | `0.004878 - 4.534*Max(-1/x0**10.0, -0.03615/x1**2.512 - 0.008764)` (lib) | `0.4312/(x0**x0*x1 + 4.939)` (c1) |
| vehicle_fuel | `-0.01697*log(x0)**2 - 0.03747*log(x0)*log(x1) + 0.105*log(x0) - 0.0311*log(x1)**2 + 0.1169*log(x1) - 0.01526` (T) | `10.0*(x1 - 1.117)**0.002672 - 9.879 - 0.1967*exp(-1.093*x0)` (lib) | `0.1251*exp(-7.091/(x0*x1*(x1 + 1.314)**x0))` (c3) |
| communications | `-0.0141*log(x0)**2 - 0.01317*log(x0)*log(x1) + 0.0307*log(x0) - 0.006896*log(x1)**2 + 0.02199*log(x1) + 0.04051` (T) | `-0.0141*log(x0)**2 - 0.01317*log(x0)*log(x1) + 0.0307*log(x0) - 0.006896*log(x1)**2 + 0.02199*log(x1) + 0.04051` (T) | `0.1133/Max(exp(Max(0.6168, 1/(x0*x1**0.4338))), log(x0*x1))` (c2) |
| leisure | `0.01227*x0**0.624*x1**0.1176` (T) | `0.0008016*x1 + 0.0449 - 0.04734*exp(-0.3416*x0)` (lib) | `0.01433*Max(-0.3282, log(x0)) + 0.01381` (c1) |

Details: the constants at the bound |c| = 10 (a refitted candidate with one of its constants from the refit at the bound; a form not rejected with one at its S minimizer); the AR intervals of the selected formula's constants and the first reasons of the report; the reduced-form check (recorded only: its residual spline for household size is built on rounding noise).

- **food_home**: constants at the bound: 14 of 78 refitted candidates, 12 of 38 forms not rejected; AR intervals [-0.32, -0.114]; [-10, 0.545] unbounded; [-0.452, -0.346]; check deviation 0.050; 1 reasons:
  - constant c1: the AR interval reaches the bound 10
- **food_away**: constants at the bound: 15 of 81 refitted candidates, 17 of 37 forms not rejected; AR intervals [0.135, 0.142]; [2.66, 2.87]; check deviation 0.052; 0 reasons.
- **clothing**: constants at the bound: 7 of 76 refitted candidates, 0 of 3 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.296; 1 reasons:
  - the selected formula fails the moment conditions (S = 58.4 > 51.0)
- **energy**: constants at the bound: 5 of 76 refitted candidates, 0 of 0 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.461; 1 reasons:
  - the selected formula fails the moment conditions (S = 68.7 > 51.0)
- **public_transport**: constants at the bound: 12 of 76 refitted candidates, 0 of 0 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.114; 1 reasons:
  - the selected formula fails the moment conditions (S = 100.3 > 51.0)
- **vehicle_fuel**: constants at the bound: 14 of 72 refitted candidates, 0 of 0 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.106; 1 reasons:
  - the selected formula fails the moment conditions (S = 88.8 > 51.0)
- **communications**: constants at the bound: 10 of 73 refitted candidates, 0 of 0 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.167; 1 reasons:
  - the selected formula fails the moment conditions (S = 78.2 > 51.0)
- **leisure**: constants at the bound: 1 of 69 refitted candidates, 0 of 1 forms not rejected; AR intervals – (the selected formula is rejected); check deviation 0.000; 1 reasons:
  - the selected formula fails the moment conditions (S = 55.6 > 51.0)

## 2. Functionals at the median point

"P: forms not rejected": minimum to maximum over the forms the report does not reject, each at its S minimizer.

| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |
|---|---|---|---|---|---|
| food_home | P: library + 3 searches on the first step + templates | 0.3447 | -0.1905 | 0.447 | -0.1043 |
| food_home | P: forms not rejected (38 forms, 18 distinct functions) | 0.3438 to 0.3551 | -0.2084 to -0.1852 | 0.394 to 0.462 | -0.1105 to -0.0932 |
| food_home | T: templates | 0.3486 | -0.1696 | 0.514 | -0.0919 |
| food_home | LT: library + templates | 0.3543 | -0.2010 | 0.433 | -0.1000 |
| food_home | ST: 3 searches + templates | 0.3447 | -0.1905 | 0.447 | -0.1043 |
| food_home | tensor sieve (CV) | 0.3504 | -0.2200 | 0.372 | -0.1580 |
| food_home | penalized P-spline sieve | 0.3511 | -0.2077 | 0.408 | -0.0946 |
| food_home | kernel IV (tuned) | 0.3514 | -0.1531 | 0.564 | -0.0749 |
| food_home | RKHS minimax | 0.3487 | -0.1999 | 0.427 | -0.1050 |
| food_home | control-function spline (P's first step) | 0.3491 | -0.1909 | 0.453 | -0.0635 |
| food_home | Working-Leser + size shift (2SLS) | 0.3479 | -0.1728 | 0.503 | -0.0965 |
| food_home | quadratic in logs (2SLS translog) | 0.3440 | -0.1734 | 0.496 | -0.0979 |
| food_away | P: library + 3 searches on the first step + templates | 0.0464 | 0.0464 | 2.000 | 0.0000 |
| food_away | P: forms not rejected (37 forms, 11 distinct functions) | 0.0451 to 0.0466 | 0.0429 to 0.0465 | 1.940 to 2.000 | 0.0000 to 0.0000 |
| food_away | T: templates | 0.0487 | 0.0357 | 1.734 | -0.0053 |
| food_away | LT: library + templates | 0.0456 | 0.0431 | 1.945 | 0.0000 |
| food_away | ST: 3 searches + templates | 0.0464 | 0.0464 | 2.000 | 0.0000 |
| food_away | tensor sieve (CV) | 0.0489 | 0.0352 | 1.720 | -0.0052 |
| food_away | penalized P-spline sieve | 0.0489 | 0.0362 | 1.740 | -0.0028 |
| food_away | kernel IV (tuned) | 0.0474 | 0.0437 | 1.923 | 0.0025 |
| food_away | RKHS minimax | 0.0462 | 0.0339 | 1.733 | -0.0045 |
| food_away | control-function spline (P's first step) | 0.0470 | 0.0365 | 1.776 | 0.0011 |
| food_away | Working-Leser + size shift (2SLS) | 0.0508 | 0.0387 | 1.761 | -0.0065 |
| food_away | quadratic in logs (2SLS translog) | 0.0503 | 0.0362 | 1.719 | -0.0037 |
| clothing | P: library + 3 searches on the first step + templates | 0.0410 | 0.0073 | 1.178 | 0.0116 |
| clothing | P: forms not rejected (3 forms, 1 distinct functions) | 0.0408 to 0.0410 | 0.0071 to 0.0074 | 1.173 to 1.180 | 0.0112 to 0.0116 |
| clothing | T: templates | 0.0418 | 0.0076 | 1.181 | 0.0138 |
| clothing | LT: library + templates | 0.0418 | 0.0076 | 1.181 | 0.0138 |
| clothing | ST: 3 searches + templates | 0.0410 | 0.0073 | 1.178 | 0.0116 |
| clothing | tensor sieve (CV) | 0.0429 | 0.0216 | 1.503 | 0.0273 |
| clothing | penalized P-spline sieve | 0.0400 | 0.0114 | 1.286 | 0.0025 |
| clothing | kernel IV (tuned) | 0.0417 | 0.0077 | 1.185 | 0.0078 |
| clothing | RKHS minimax | 0.0438 | -0.0077 | 0.825 | -0.1237 |
| clothing | control-function spline (P's first step) | 0.0415 | 0.0076 | 1.182 | -0.1421 |
| clothing | Working-Leser + size shift (2SLS) | 0.0420 | 0.0070 | 1.167 | 0.0136 |
| clothing | quadratic in logs (2SLS translog) | 0.0415 | 0.0057 | 1.138 | 0.0112 |
| energy | P: library + 3 searches on the first step + templates | 0.0492 | 0.0000 | 1.000 | -0.0133 |
| energy | P: forms not rejected (0) | – | – | – | – |
| energy | T: templates | 0.0500 | -0.0032 | 0.935 | -0.0067 |
| energy | LT: library + templates | 0.0491 | 0.0000 | 1.000 | -0.0108 |
| energy | ST: 3 searches + templates | 0.0492 | 0.0000 | 1.000 | -0.0133 |
| energy | tensor sieve (CV) | 0.0503 | -0.0038 | 0.925 | -0.0056 |
| energy | penalized P-spline sieve | 0.0501 | -0.0045 | 0.910 | -0.0010 |
| energy | kernel IV (tuned) | 0.0487 | -0.0046 | 0.906 | -0.0094 |
| energy | RKHS minimax | 0.0492 | -0.0012 | 0.975 | -0.0021 |
| energy | control-function spline (P's first step) | 0.0507 | -0.0062 | 0.879 | -0.0158 |
| energy | Working-Leser + size shift (2SLS) | 0.0470 | -0.0065 | 0.861 | -0.0090 |
| energy | quadratic in logs (2SLS translog) | 0.0495 | -0.0030 | 0.940 | -0.0060 |
| public_transport | P: library + 3 searches on the first step + templates | 0.0498 | -0.0183 | 0.632 | -0.0214 |
| public_transport | P: forms not rejected (0) | – | – | – | – |
| public_transport | T: templates | 0.0451 | -0.0203 | 0.550 | -0.0160 |
| public_transport | LT: library + templates | 0.0496 | 0.0000 | 1.000 | -0.0126 |
| public_transport | ST: 3 searches + templates | 0.0498 | -0.0183 | 0.632 | -0.0214 |
| public_transport | tensor sieve (CV) | 0.0562 | -0.0455 | 0.191 | -0.0269 |
| public_transport | penalized P-spline sieve | 0.0548 | -0.0331 | 0.396 | 0.0087 |
| public_transport | kernel IV (tuned) | 0.0512 | -0.0238 | 0.534 | -0.0160 |
| public_transport | RKHS minimax | 0.0536 | 0.0315 | 1.587 | -0.0093 |
| public_transport | control-function spline (P's first step) | 0.0499 | -0.0264 | 0.471 | 0.0668 |
| public_transport | Working-Leser + size shift (2SLS) | 0.0432 | -0.0233 | 0.460 | -0.0200 |
| public_transport | quadratic in logs (2SLS translog) | 0.0480 | -0.0178 | 0.628 | -0.0133 |
| vehicle_fuel | P: library + 3 searches on the first step + templates | 0.0833 | 0.0863 | 2.036 | 0.0575 |
| vehicle_fuel | P: forms not rejected (0) | – | – | – | – |
| vehicle_fuel | T: templates | 0.0829 | 0.0557 | 1.671 | 0.0335 |
| vehicle_fuel | LT: library + templates | 0.0778 | 0.0723 | 1.930 | 0.0372 |
| vehicle_fuel | ST: 3 searches + templates | 0.0833 | 0.0863 | 2.036 | 0.0575 |
| vehicle_fuel | tensor sieve (CV) | 0.0715 | 0.0886 | 2.240 | 0.0714 |
| vehicle_fuel | penalized P-spline sieve | 0.0754 | 0.0902 | 2.197 | 0.0334 |
| vehicle_fuel | kernel IV (tuned) | 0.0745 | 0.0342 | 1.460 | 0.0172 |
| vehicle_fuel | RKHS minimax | 0.0686 | 0.0568 | 1.828 | 0.0979 |
| vehicle_fuel | control-function spline (P's first step) | 0.0821 | 0.0872 | 2.063 | 0.0608 |
| vehicle_fuel | Working-Leser + size shift (2SLS) | 0.0763 | 0.0564 | 1.739 | 0.0412 |
| vehicle_fuel | quadratic in logs (2SLS translog) | 0.0836 | 0.0596 | 1.713 | 0.0418 |
| communications | P: library + 3 searches on the first step + templates | 0.0611 | 0.0000 | 1.000 | 0.0000 |
| communications | P: forms not rejected (0) | – | – | – | – |
| communications | T: templates | 0.0567 | 0.0146 | 1.257 | 0.0039 |
| communications | LT: library + templates | 0.0567 | 0.0146 | 1.257 | 0.0039 |
| communications | ST: 3 searches + templates | 0.0611 | 0.0000 | 1.000 | 0.0000 |
| communications | tensor sieve (CV) | 0.0585 | 0.0162 | 1.277 | 0.0040 |
| communications | penalized P-spline sieve | 0.0580 | 0.0141 | 1.242 | 0.0081 |
| communications | kernel IV (tuned) | 0.0505 | 0.0010 | 1.019 | -0.0010 |
| communications | RKHS minimax | 0.0584 | 0.0175 | 1.299 | -0.0010 |
| communications | control-function spline (P's first step) | 0.0570 | 0.0116 | 1.203 | 0.0056 |
| communications | Working-Leser + size shift (2SLS) | 0.0506 | 0.0104 | 1.205 | 0.0027 |
| communications | quadratic in logs (2SLS translog) | 0.0571 | 0.0152 | 1.265 | 0.0052 |
| leisure | P: library + 3 searches on the first step + templates | 0.0136 | 0.0109 | 1.802 | 0.0032 |
| leisure | P: forms not rejected (1 forms, 1 distinct functions) | 0.0130 to 0.0130 | 0.0122 to 0.0122 | 1.937 to 1.937 | 0.0032 to 0.0032 |
| leisure | T: templates | 0.0138 | 0.0086 | 1.624 | 0.0016 |
| leisure | LT: library + templates | 0.0136 | 0.0109 | 1.802 | 0.0032 |
| leisure | ST: 3 searches + templates | 0.0127 | 0.0143 | 2.126 | 0.0000 |
| leisure | tensor sieve (CV) | 0.0132 | 0.0115 | 1.873 | 0.0033 |
| leisure | penalized P-spline sieve | 0.0136 | 0.0134 | 1.985 | 0.0032 |
| leisure | kernel IV (tuned) | 0.0137 | 0.0135 | 1.990 | 0.0049 |
| leisure | RKHS minimax | 0.0133 | 0.0154 | 2.153 | 0.0033 |
| leisure | control-function spline (P's first step) | 0.0134 | 0.0119 | 1.887 | -0.0054 |
| leisure | Working-Leser + size shift (2SLS) | 0.0153 | 0.0118 | 1.772 | 0.0033 |
| leisure | quadratic in logs (2SLS translog) | 0.0145 | 0.0105 | 1.726 | 0.0028 |

## 3. Functionals averaged over the interior points

Means over the households whose two regressors are both between their 5th and 95th percentiles; the elasticity's mean leaves out the points where the fitted share is not above 5% of the share's sd (their percentage in brackets).

| Share | Estimator | w | dw/dlog x0 | Elasticity | dw/dlog x1 |
|---|---|---|---|---|---|
| food_home | P: library + 3 searches on the first step + templates | 0.3552 | -0.1848 | 0.451 | -0.1051 |
| food_home | T: templates | 0.3561 | -0.1696 | 0.494 | -0.0919 |
| food_home | LT: library + templates | 0.3570 | -0.1858 | 0.426 | -0.0974 |
| food_home | ST: 3 searches + templates | 0.3552 | -0.1848 | 0.451 | -0.1051 |
| food_home | tensor sieve (CV) | 0.3564 | -0.1889 | 0.431 | -0.1885 |
| food_home | penalized P-spline sieve | 0.3560 | -0.1874 | 0.433 | -0.1009 |
| food_home | kernel IV (tuned) | 0.3557 | -0.1369 | 0.600 | -0.0604 |
| food_home | RKHS minimax | 0.3564 | -0.1875 | 0.434 | -0.1046 |
| food_home | control-function spline (P's first step) | 0.3547 | -0.1862 | 0.440 | -0.1936 |
| food_home | Working-Leser + size shift (2SLS) | 0.3558 | -0.1728 | 0.482 | -0.0965 |
| food_home | quadratic in logs (2SLS translog) | 0.3544 | -0.1766 | 0.478 | -0.0993 |
| food_away | P: library + 3 searches on the first step + templates | 0.0513 | 0.0413 | 1.883 | -0.0050 |
| food_away | T: templates | 0.0514 | 0.0384 | 1.896 (0%) | -0.0058 |
| food_away | LT: library + templates | 0.0514 | 0.0422 | 1.866 | -0.0046 |
| food_away | ST: 3 searches + templates | 0.0513 | 0.0413 | 1.883 | -0.0050 |
| food_away | tensor sieve (CV) | 0.0517 | 0.0381 | 1.876 (0%) | -0.0057 |
| food_away | penalized P-spline sieve | 0.0520 | 0.0392 | 1.916 (0%) | -0.0067 |
| food_away | kernel IV (tuned) | 0.0517 | 0.0410 | 1.886 | -0.0043 |
| food_away | RKHS minimax | 0.0518 | 0.0399 | 1.875 (0%) | -0.0063 |
| food_away | control-function spline (P's first step) | 0.0522 | 0.0419 | 1.930 | -0.0250 |
| food_away | Working-Leser + size shift (2SLS) | 0.0526 | 0.0387 | 1.909 | -0.0065 |
| food_away | quadratic in logs (2SLS translog) | 0.0523 | 0.0396 | 1.960 (0%) | -0.0046 |
| clothing | P: library + 3 searches on the first step + templates | 0.0400 | 0.0074 | 1.186 | 0.0137 |
| clothing | T: templates | 0.0402 | 0.0076 | 1.191 | 0.0138 |
| clothing | LT: library + templates | 0.0402 | 0.0076 | 1.191 | 0.0138 |
| clothing | ST: 3 searches + templates | 0.0400 | 0.0074 | 1.186 | 0.0137 |
| clothing | tensor sieve (CV) | 0.0392 | 0.0105 | 1.280 | 0.0146 |
| clothing | penalized P-spline sieve | 0.0399 | 0.0081 | 1.202 | 0.0128 |
| clothing | kernel IV (tuned) | 0.0404 | 0.0064 | 1.159 | 0.0116 |
| clothing | RKHS minimax | 0.0393 | 0.0141 | 1.416 | -0.0281 |
| clothing | control-function spline (P's first step) | 0.0404 | 0.0089 | 1.226 | 0.1082 |
| clothing | Working-Leser + size shift (2SLS) | 0.0405 | 0.0070 | 1.176 | 0.0136 |
| clothing | quadratic in logs (2SLS translog) | 0.0401 | 0.0062 | 1.156 | 0.0127 |
| energy | P: library + 3 searches on the first step + templates | 0.0487 | -0.0060 | 0.873 | -0.0093 |
| energy | T: templates | 0.0490 | -0.0035 | 0.924 | -0.0065 |
| energy | LT: library + templates | 0.0488 | -0.0044 | 0.905 | -0.0081 |
| energy | ST: 3 searches + templates | 0.0487 | -0.0060 | 0.873 | -0.0093 |
| energy | tensor sieve (CV) | 0.0494 | -0.0044 | 0.905 | -0.0062 |
| energy | penalized P-spline sieve | 0.0494 | -0.0049 | 0.895 | -0.0061 |
| energy | kernel IV (tuned) | 0.0486 | -0.0055 | 0.885 | -0.0089 |
| energy | RKHS minimax | 0.0500 | -0.0069 | 0.848 | -0.0060 |
| energy | control-function spline (P's first step) | 0.0497 | -0.0050 | 0.892 | 0.0015 |
| energy | Working-Leser + size shift (2SLS) | 0.0480 | -0.0065 | 0.863 | -0.0090 |
| energy | quadratic in logs (2SLS translog) | 0.0492 | -0.0042 | 0.912 | -0.0075 |
| public_transport | P: library + 3 searches on the first step + templates | 0.0465 | -0.0233 | 0.213 (0%) | -0.0197 |
| public_transport | T: templates | 0.0456 | -0.0206 | 0.463 | -0.0179 |
| public_transport | LT: library + templates | 0.0463 | -0.0209 | 0.134 | -0.0173 |
| public_transport | ST: 3 searches + templates | 0.0465 | -0.0233 | 0.213 (0%) | -0.0197 |
| public_transport | tensor sieve (CV) | 0.0487 | -0.0192 | 0.339 (1%) | -0.0387 |
| public_transport | penalized P-spline sieve | 0.0486 | -0.0211 | 0.271 (1%) | -0.0142 |
| public_transport | kernel IV (tuned) | 0.0475 | -0.0202 | 0.352 (0%) | -0.0163 |
| public_transport | RKHS minimax | 0.0485 | -0.0233 | 0.130 (3%) | -0.0146 |
| public_transport | control-function spline (P's first step) | 0.0468 | -0.0224 | 0.345 (0%) | -0.0607 |
| public_transport | Working-Leser + size shift (2SLS) | 0.0451 | -0.0233 | 0.441 | -0.0200 |
| public_transport | quadratic in logs (2SLS translog) | 0.0474 | -0.0182 | 0.517 | -0.0161 |
| vehicle_fuel | P: library + 3 searches on the first step + templates | 0.0728 | 0.0693 | 2.450 (1%) | 0.0479 |
| vehicle_fuel | T: templates | 0.0742 | 0.0595 | 2.147 (2%) | 0.0404 |
| vehicle_fuel | LT: library + templates | 0.0728 | 0.0636 | 2.159 (1%) | 0.0416 |
| vehicle_fuel | ST: 3 searches + templates | 0.0728 | 0.0693 | 2.450 (1%) | 0.0479 |
| vehicle_fuel | tensor sieve (CV) | 0.0742 | 0.0697 | 2.235 (2%) | 0.0466 |
| vehicle_fuel | penalized P-spline sieve | 0.0739 | 0.0696 | 2.288 (2%) | 0.0450 |
| vehicle_fuel | kernel IV (tuned) | 0.0728 | 0.0300 | 1.428 | 0.0147 |
| vehicle_fuel | RKHS minimax | 0.0750 | 0.0720 | 2.268 (1%) | 0.0481 |
| vehicle_fuel | control-function spline (P's first step) | 0.0752 | 0.0702 | 2.405 (3%) | 0.0750 |
| vehicle_fuel | Working-Leser + size shift (2SLS) | 0.0724 | 0.0564 | 1.957 (0%) | 0.0412 |
| vehicle_fuel | quadratic in logs (2SLS translog) | 0.0751 | 0.0626 | 2.223 (2%) | 0.0448 |
| communications | P: library + 3 searches on the first step + templates | 0.0528 | 0.0175 | 1.421 | 0.0060 |
| communications | T: templates | 0.0528 | 0.0156 | 1.351 | 0.0053 |
| communications | LT: library + templates | 0.0528 | 0.0156 | 1.351 | 0.0053 |
| communications | ST: 3 searches + templates | 0.0528 | 0.0175 | 1.421 | 0.0060 |
| communications | tensor sieve (CV) | 0.0534 | 0.0170 | 1.421 | 0.0087 |
| communications | penalized P-spline sieve | 0.0535 | 0.0161 | 1.406 | 0.0071 |
| communications | kernel IV (tuned) | 0.0506 | 0.0009 | 1.017 | -0.0008 |
| communications | RKHS minimax | 0.0537 | 0.0161 | 1.382 | 0.0102 |
| communications | control-function spline (P's first step) | 0.0530 | 0.0153 | 1.362 | 0.0127 |
| communications | Working-Leser + size shift (2SLS) | 0.0505 | 0.0104 | 1.208 | 0.0027 |
| communications | quadratic in logs (2SLS translog) | 0.0531 | 0.0161 | 1.365 | 0.0060 |
| leisure | P: library + 3 searches on the first step + templates | 0.0146 | 0.0112 | 1.790 | 0.0030 |
| leisure | T: templates | 0.0145 | 0.0090 | 1.624 | 0.0017 |
| leisure | LT: library + templates | 0.0146 | 0.0112 | 1.790 | 0.0030 |
| leisure | ST: 3 searches + templates | 0.0144 | 0.0098 | 1.635 | 0.0000 |
| leisure | tensor sieve (CV) | 0.0145 | 0.0115 | 1.788 | 0.0030 |
| leisure | penalized P-spline sieve | 0.0145 | 0.0119 | 1.828 | 0.0039 |
| leisure | kernel IV (tuned) | 0.0146 | 0.0119 | 1.808 | 0.0037 |
| leisure | RKHS minimax | 0.0144 | 0.0121 | 1.823 | 0.0036 |
| leisure | control-function spline (P's first step) | 0.0144 | 0.0111 | 1.749 | -0.0120 |
| leisure | Working-Leser + size shift (2SLS) | 0.0152 | 0.0118 | 1.952 (0%) | 0.0033 |
| leisure | quadratic in logs (2SLS translog) | 0.0148 | 0.0112 | 1.857 (0%) | 0.0031 |

## 4. Hold-out: each estimator fitted on one half of the sampling units, tested on the other

Anderson–Rubin statistic of the estimator's moment conditions on the other half, clustered by sampling unit; **bold** when above the 5% critical value of chi-squared with that half's K. P and the arms: the selected formula of the run on the fitting half, with its constants from there.

### food_home

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | 33.1 | **45.5** |
| T: templates | **59.7** | **91.8** |
| LT: library + templates | 32.2 | **59.6** |
| ST: 3 searches + templates | 33.1 | **45.5** |
| tensor sieve (CV) | **48.4** | **59.9** |
| penalized P-spline sieve | **52.7** | **61.0** |
| kernel IV (tuned) | **211.4** | **275.5** |
| RKHS minimax | **64.4** | **82.7** |
| control-function spline (P's first step) | **58.0** | **53.8** |
| Working-Leser + size shift (2SLS) | **61.6** | **76.5** |
| quadratic in logs (2SLS translog) | **57.0** | **76.0** |

Selected by P on half1: `1/(x1**0.4123*(x0 + x1**(-0.2451)))` (c2); on half2: `1/(x1**0.386*(x0 + x1**(-0.1915)))` (c2).

### food_away

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **48.4** | 39.3 |
| T: templates | **53.5** | 33.5 |
| LT: library + templates | **48.1** | 32.6 |
| ST: 3 searches + templates | **48.4** | 39.3 |
| tensor sieve (CV) | **55.0** | 33.3 |
| penalized P-spline sieve | **59.0** | 39.3 |
| kernel IV (tuned) | **63.6** | 34.2 |
| RKHS minimax | 38.1 | 36.7 |
| control-function spline (P's first step) | 41.0 | 34.0 |
| Working-Leser + size shift (2SLS) | **84.8** | **70.8** |
| quadratic in logs (2SLS translog) | **54.8** | 44.0 |

Selected by P on half1: `0.1418*x0/Max(2.869, x0 + log(x1))` (c1); on half2: `(Max(2.241/x0, log(x1)) + 2.079)**(-2.018)` (c2).

### clothing

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **52.7** | 43.3 |
| T: templates | **61.8** | 42.5 |
| LT: library + templates | **61.8** | 42.5 |
| ST: 3 searches + templates | **52.7** | 43.3 |
| tensor sieve (CV) | **73.5** | 31.2 |
| penalized P-spline sieve | **64.3** | 27.2 |
| kernel IV (tuned) | **69.9** | 40.3 |
| RKHS minimax | 41.0 | 32.1 |
| control-function spline (P's first step) | **50.0** | 33.6 |
| Working-Leser + size shift (2SLS) | **64.2** | 42.4 |
| quadratic in logs (2SLS translog) | **69.2** | 42.9 |

Selected by P on half1: `0.05315 - 0.09189/(x1 + x1**x0)` (c3); on half2: `0.03735*x0**0.1887*log(x1)**0.3744` (c2).

### energy

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **48.8** | **61.0** |
| T: templates | **57.7** | **76.7** |
| LT: library + templates | **56.1** | **50.7** |
| ST: 3 searches + templates | **48.8** | **61.0** |
| tensor sieve (CV) | **58.1** | **51.2** |
| penalized P-spline sieve | **54.9** | **55.5** |
| kernel IV (tuned) | **53.7** | **93.5** |
| RKHS minimax | **58.9** | **49.6** |
| control-function spline (P's first step) | 43.6 | **69.6** |
| Working-Leser + size shift (2SLS) | **100.3** | **153.5** |
| quadratic in logs (2SLS translog) | **62.3** | 44.6 |

Selected by P on half1: `0.1742/(x0 + log(x1 + 2.257) + 0.6086/x0)` (c2); on half2: `0.09868/(x1**0.229 + log(x0) + 0.6192/x0)` (c1).

### public_transport

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **49.2** | **67.4** |
| T: templates | **85.6** | **78.5** |
| LT: library + templates | **79.1** | **78.5** |
| ST: 3 searches + templates | **49.2** | **67.4** |
| tensor sieve (CV) | 42.2 | 43.0 |
| penalized P-spline sieve | 42.0 | 34.6 |
| kernel IV (tuned) | **58.6** | **50.3** |
| RKHS minimax | **74.5** | 25.2 |
| control-function spline (P's first step) | **68.3** | **64.6** |
| Working-Leser + size shift (2SLS) | **163.1** | **140.1** |
| quadratic in logs (2SLS translog) | **88.2** | **69.8** |

Selected by P on half1: `0.02925*((x1 + 2.603)/(x0*x1))**x0` (c3); on half2: `0.1398/((x0*log(x1))**x0 + 1.621)` (c2).

### vehicle_fuel

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **94.8** | **78.5** |
| T: templates | **90.7** | **94.9** |
| LT: library + templates | **93.7** | **94.9** |
| ST: 3 searches + templates | **94.8** | **78.5** |
| tensor sieve (CV) | 38.5 | **49.2** |
| penalized P-spline sieve | 39.1 | **57.4** |
| kernel IV (tuned) | **286.4** | **358.6** |
| RKHS minimax | **51.6** | **56.7** |
| control-function spline (P's first step) | **65.3** | **58.0** |
| Working-Leser + size shift (2SLS) | **103.4** | **106.8** |
| quadratic in logs (2SLS translog) | **83.0** | **81.9** |

Selected by P on half1: `-0.005305*x1*Max(1.142, x0) + 0.08106*log(x0*x1)` (c2); on half2: `0.1292*exp(-1.189/(x0**2*(x1 - 0.7331)))` (c1).

### communications

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | **108.7** | **75.5** |
| T: templates | **84.6** | 34.8 |
| LT: library + templates | **111.0** | 34.8 |
| ST: 3 searches + templates | **108.7** | **75.5** |
| tensor sieve (CV) | **45.9** | 24.8 |
| penalized P-spline sieve | **47.6** | 28.7 |
| kernel IV (tuned) | **357.0** | **361.4** |
| RKHS minimax | **49.9** | 29.5 |
| control-function spline (P's first step) | **61.1** | 36.7 |
| Working-Leser + size shift (2SLS) | **252.4** | **237.0** |
| quadratic in logs (2SLS translog) | **57.3** | 35.5 |

Selected by P on half1: `0.0569*x0/Max(x0, x1**(-0.2203))` (c2); on half2: `(0.06966*x0 - 0.01196)/(x0*(x0 - log(x0))**0.3868)` (c1).

### leisure

half1 → half2: fitted on 16,087 households (4,501 units), tested on 15,920 (4,502 units), K = 31, critical value 45.0. half2 → half1: K = 31, critical value 45.0.

| Estimator | half1 → half2 | half2 → half1 |
|---|---|---|
| P: library + 3 searches on the first step + templates | 44.2 | **69.0** |
| T: templates | **52.1** | **66.1** |
| LT: library + templates | 42.8 | **66.1** |
| ST: 3 searches + templates | 44.2 | **69.0** |
| tensor sieve (CV) | **47.7** | **56.1** |
| penalized P-spline sieve | 40.0 | **54.1** |
| kernel IV (tuned) | 38.9 | **56.0** |
| RKHS minimax | 44.7 | **58.7** |
| control-function spline (P's first step) | **46.0** | **59.9** |
| Working-Leser + size shift (2SLS) | **49.5** | **85.4** |
| quadratic in logs (2SLS translog) | **50.9** | **60.1** |

Selected by P on half1: `0.04401*Max(0.1994, exp(-1.208/x0))` (c1); on half2: `x0*(0.01474 - 0.004411*log(x0))` (c2).

## 5. Worker-seconds

Run units: the whole run, and its parts (pilot weight, first step, library, each search — `*` marks the first search of a worker process, which includes Julia's compilation —, the refits of all candidates, the report and the check). Analysis units: the whole unit and each baseline fit (for the hold-out, the sum of the two halves).

| Share | Sample | Run | Pilot | First step | Library | Searches | Refits (candidates) | Report | Check |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 6745 | 1.6 | 5.7 | 56 | 447*, 235, 241 | 1209 (78) | 4547.2 | 0.5 |
| food_home | half1 | 1069 | 0.8 | 3.3 | 55 | 243, 214, 148 | 403 (80) | – | – |
| food_home | half2 | 1008 | 0.8 | 3.3 | 53 | 223, 193, 181 | 353 (80) | – | – |
| food_away | full | 5655 | 1.4 | 5.1 | 47 | 121, 138, 131 | 917 (81) | 4290.2 | 0.3 |
| food_away | half1 | 439 | 0.6 | 2.0 | 25 | 48, 48, 122 | 192 (81) | – | – |
| food_away | half2 | 356 | 0.4 | 1.7 | 26 | 94, 84, 44 | 105 (78) | – | – |
| clothing | full | 4535 | 1.1 | 3.8 | 60 | 113, 134, 185 | 902 (76) | 3133.9 | 0.4 |
| clothing | half1 | 327 | 0.3 | 1.3 | 27 | 91, 34, 39 | 133 (75) | – | – |
| clothing | half2 | 533 | 0.4 | 1.4 | 28 | 56, 116, 87 | 244 (78) | – | – |
| energy | full | 4224 | 1.4 | 4.8 | 50 | 123, 133, 111 | 875 (76) | 2923.5 | 0.4 |
| energy | half1 | 298 | 0.3 | 1.3 | 28 | 65, 30, 32 | 142 (75) | – | – |
| energy | half2 | 391 | 0.3 | 1.3 | 28 | 40, 82, 76 | 162 (74) | – | – |
| public_transport | full | 6299 | 2.1 | 7.5 | 61 | 128, 129, 142 | 825 (76) | 5002.9 | 0.5 |
| public_transport | half1 | 422 | 0.4 | 1.3 | 25 | 90, 45, 52 | 207 (74) | – | – |
| public_transport | half2 | 318 | 0.3 | 1.1 | 24 | 70, 34, 37 | 151 (77) | – | – |
| vehicle_fuel | full | 5636 | 1.6 | 5.5 | 50 | 165, 137, 161 | 1163 (72) | 3950.4 | 0.6 |
| vehicle_fuel | half1 | 378 | 0.3 | 1.3 | 24 | 70, 58, 37 | 187 (74) | – | – |
| vehicle_fuel | half2 | 364 | 0.3 | 1.3 | 22 | 37, 44, 61 | 197 (73) | – | – |
| communications | full | 6215 | 1.8 | 6.9 | 66 | 87, 122, 110 | 1302 (73) | 4514.7 | 0.5 |
| communications | half1 | 437 | 0.3 | 1.3 | 25 | 32, 61, 28 | 288 (72) | – | – |
| communications | half2 | 346 | 0.3 | 1.3 | 27 | 43, 56, 42 | 174 (69) | – | – |
| leisure | full | 5007 | 1.7 | 6.1 | 62 | 230, 125, 205 | 615 (69) | 3759.0 | 0.5 |
| leisure | half1 | 316 | 0.3 | 1.3 | 25 | 50, 57, 56 | 126 (73) | – | – |
| leisure | half2 | 401 | 0.3 | 1.1 | 23 | 68, 86, 77 | 143 (76) | – | – |

| Share | Analysis unit | Seconds | sieve_tensor | pen | kiv | rkhs | cf | loglin | translog |
|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 44 | 2.1 | 8.7 | 10.5 | 7.1 | 2.4 | 0.0 | 0.0 |
| food_home | holdout | 30 | 2.1 | 7.8 | 8.7 | 6.3 | 2.6 | 0.0 | 0.0 |
| food_away | full | 40 | 2.0 | 8.3 | 8.5 | 6.6 | 2.4 | 0.0 | 0.0 |
| food_away | holdout | 29 | 2.0 | 7.5 | 8.3 | 6.2 | 2.5 | 0.0 | 0.0 |
| clothing | full | 37 | 1.9 | 7.9 | 8.6 | 6.2 | 2.5 | 0.0 | 0.0 |
| clothing | holdout | 30 | 2.0 | 8.0 | 8.6 | 6.3 | 2.6 | 0.0 | 0.0 |
| energy | full | 35 | 2.0 | 8.0 | 8.1 | 5.6 | 2.1 | 0.0 | 0.0 |
| energy | holdout | 31 | 2.0 | 7.9 | 8.7 | 7.2 | 2.9 | 0.0 | 0.0 |
| public_transport | full | 34 | 1.7 | 7.6 | 7.8 | 5.5 | 2.1 | 0.0 | 0.0 |
| public_transport | holdout | 30 | 2.1 | 7.9 | 8.7 | 6.4 | 2.6 | 0.0 | 0.0 |
| vehicle_fuel | full | 34 | 1.7 | 7.0 | 7.7 | 5.7 | 2.5 | 0.0 | 0.0 |
| vehicle_fuel | holdout | 27 | 1.8 | 7.1 | 7.5 | 5.7 | 2.3 | 0.0 | 0.0 |
| communications | full | 37 | 2.0 | 8.3 | 8.3 | 6.1 | 2.5 | 0.0 | 0.0 |
| communications | holdout | 28 | 1.9 | 7.3 | 7.9 | 5.9 | 2.5 | 0.0 | 0.0 |
| leisure | full | 37 | 2.0 | 8.1 | 8.3 | 6.3 | 2.5 | 0.0 | 0.0 |
| leisure | holdout | 31 | 2.1 | 8.3 | 9.1 | 6.7 | 2.7 | 0.0 | 0.0 |

## 6. Failures

- run records with an error: 0 of 24; units never run successfully: 0
- analysis records with an exception: 0 of 16
- estimators that raised: none
- identification reports that raised: none

