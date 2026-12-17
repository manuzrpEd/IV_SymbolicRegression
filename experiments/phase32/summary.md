# Phase 32: the distance rule on the two-regressor Engel curves of Phase 28 — POST HOC

**This analysis is post hoc.** Nothing in it was specified before the data were analysed: the application (Phase 28) was specified and run with the procedure P, the distance rule was chosen afterwards on simulated samples, its constants were never tested on data, and this analysis was written after the results of Phase 28 had been read. It is a description of what the rule gives on these data, not a test of the rule and not a pre-specified result of the application.

Written by `experiments/phase32_enigh2_distance.py --part report` from the 24 records of `phase32/records.jsonl` and from nothing else. No search was run and no candidate set refitted: the candidates of P, with their J, constants and scores, are those of `phase28/runs.jsonl`; the first step is refitted from the work seed of each run and each candidate's distance from it is computed on the sample of the run. The rule (`symiv.selection2`, unchanged): the selection S2 minimises score + 50 ln(n) dist² (score = J + p ln n + 0.5 nodes ln(9 + d), the criterion of P; dist = root mean square of formula minus first-step spline over the sample, in sd of the spline fit); the verdict V2 is positive iff the J test of the selected formula does not reject at 5% and dist ≤ 0.1; the reported estimate is the formula if V2 is positive, otherwise the spline. J is the statistic of the run, with the weight clustered by primary sampling unit; n is the number of households.

## 0. Checks

- records: 24, with an error: 0; runs of Phase 28 covered: 24 of 24
- reproduced (every check that applies): 24 of 24
- cf_info_ok: 24 of 24
- functionals_ok: 8 of 8
- holdout_ok: 16 of 16
- refit2_ok: 24 of 24
- refit_ok: 24 of 24
- selected_ok: 24 of 24

selected_ok: the rule of P applied to the recorded candidates returns the selection of the run record. cf_info_ok: the first step fitted here has the dimensions of the run record. refit_ok, refit2_ok: the formula P selected, and the formula S2 selects, refitted here by the call of the run, have the recorded J, score and constants. functionals_ok (whole sample): the functionals of P and of the spline at the median point equal those of the analysis of Phase 28. holdout_ok (halves): the hold-out statistics of P and of the spline equal those of the analysis of Phase 28.

## 1. Selection and verdict on the whole sample

Two rows per share: the formula P selected, with the verdict of its identification report (Phase 28), and the formula the distance rule selects, with the distance verdict. J p-value: of chi-squared with K − p degrees of freedom (K = 36).

| Share | Sample | Rule | Selected formula (sources) | p | J | df | J p-value | dist | score | score + 50 ln(n) dist² | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| food_home | full | P | `Max(0.4762, x1**(-0.3953))/(x0 + x1**(-0.2072))` (c3) | 3 | 32.1 | 33 | 0.514 | 0.076 | -294.7 | -291.7 | weakly identified |
| food_home | full | distance | the same candidate | 3 | 32.1 | 33 | 0.514 | 0.076 | -294.7 | -291.7 | **positive** |
| food_away | full | P | `0.1385*x0/Max(2.766, x0 + log(x1))` (c2) | 2 | 45.9 | 34 | 0.083 | 0.159 | -293.6 | -280.5 | identified |
| food_away | full | distance | the same candidate | 2 | 45.9 | 34 | 0.083 | 0.159 | -293.6 | -280.5 | not positive: dist > 0.1 |
| clothing | full | P | `0.05304 - 0.09136/(x1 + x1**x0)` (c2) | 2 | 54.9 | 34 | 0.013 | 0.502 | -284.7 | -153.8 | rejected |
| clothing | full | distance | `0.05363 - 0.05434/(x1*(x0 + 0.1644/x0))` (c1) | 3 | 57.8 | 33 | 0.0048 | 0.450 | -265.3 | -160.2 | not positive: J rejects and dist > 0.1 |
| energy | full | P | `0.05557/Max(x0, log(x1))**0.3735` (c2) | 2 | 63.1 | 34 | 0.0018 | 0.771 | -280.0 | 28.0 | rejected |
| energy | full | distance | `0.2083/(x0 + exp(0.3118/x0) + log(x1 + 1.796))` (c3) | 3 | 46.4 | 33 | 0.060 | 0.269 | -276.7 | -239.1 | not positive: dist > 0.1 |
| public_transport | full | P | `0.4312/(x0**x0*x1 + 4.939)` (c1) | 2 | 91.1 | 34 | <0.0001 | 0.246 | -248.4 | -217.1 | rejected |
| public_transport | full | distance | the same candidate | 2 | 91.1 | 34 | <0.0001 | 0.246 | -248.4 | -217.1 | not positive: J rejects and dist > 0.1 |
| vehicle_fuel | full | P | `0.1251*exp(-7.091/(x0*x1*(x1 + 1.314)**x0))` (c3) | 3 | 140.4 | 33 | <0.0001 | 0.198 | -180.4 | -160.0 | rejected |
| vehicle_fuel | full | distance | `-0.003671*x0 + 0.1422 - 0.2231/(x1 + 0.4695)**x0` (c1) | 4 | 142.1 | 32 | <0.0001 | 0.129 | -173.1 | -164.4 | not positive: J rejects and dist > 0.1 |
| communications | full | P | `0.1133/Max(exp(Max(0.6168, 1/(x0*x1**0.4338))), log(x0*x1))` (c2) | 3 | 70.4 | 33 | 0.0002 | 0.376 | -249.2 | -175.9 | rejected |
| communications | full | distance | the same candidate | 3 | 70.4 | 33 | 0.0002 | 0.376 | -249.2 | -175.9 | not positive: J rejects and dist > 0.1 |
| leisure | full | P | `0.0008016*x1 + 0.0449 - 0.04734*exp(-0.3416*x0)` (lib) | 4 | 46.7 | 32 | 0.045 | 0.204 | -272.1 | -250.6 | rejected |
| leisure | full | distance | the same candidate | 4 | 46.7 | 32 | 0.045 | 0.204 | -272.1 | -250.6 | not positive: J rejects and dist > 0.1 |

The distance verdict is positive for 1 of 8 shares; the rule therefore reports the formula for 1 and the first-step spline for 7. The two rules select the same function for 5 of 8 shares.

## 2. Why the verdict is what it is: the candidates of each run

Of the candidates of P with a finite distance: how many pass the J test at 5%, how many are within 0.1 of the spline, how many do both (a positive verdict needs the selected candidate to do both); the candidate nearest to the spline, with its distance and its J p-value; the two conditions of the verdict applied to the formula P selected (not a verdict of either rule); the rank of P's formula under the distance criterion.

| Share | Sample | Candidates | J passes | dist ≤ 0.1 | both | Nearest: dist | Nearest: J p-value | Nearest: p | P's formula: J passes | P's formula: dist | Rank of P's formula under the distance criterion |
|---|---|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 77 | 19 | 20 | 7 | 0.063 | 0.018 | 3 | yes | 0.076 | 1 |
| food_away | full | 81 | 39 | 0 | 0 | 0.154 | 0.151 | 2 | yes | 0.159 | 1 |
| clothing | full | 76 | 0 | 0 | 0 | 0.450 | 0.0048 | 3 | no | 0.502 | 2 |
| energy | full | 71 | 1 | 0 | 0 | 0.236 | 0.0006 | 3 | no | 0.771 | 18 |
| public_transport | full | 76 | 0 | 0 | 0 | 0.151 | <0.0001 | 3 | no | 0.246 | 1 |
| vehicle_fuel | full | 72 | 0 | 0 | 0 | 0.129 | <0.0001 | 4 | no | 0.198 | 2 |
| communications | full | 69 | 0 | 0 | 0 | 0.212 | <0.0001 | 6 | no | 0.376 | 1 |
| leisure | full | 69 | 10 | 0 | 0 | 0.191 | 0.051 | 6 | no | 0.204 | 1 |
| food_home | half1 | 80 | 2 | 6 | 0 | 0.080 | 0.0034 | 3 | no | 0.090 | 1 |
| food_home | half2 | 76 | 0 | 20 | 0 | 0.054 | 0.0003 | 4 | no | 0.064 | 2 |
| food_away | half1 | 81 | 59 | 0 | 0 | 0.174 | 0.206 | 2 | yes | 0.185 | 1 |
| food_away | half2 | 78 | 30 | 0 | 0 | 0.152 | 0.071 | 4 | yes | 0.185 | 1 |
| clothing | half1 | 75 | 39 | 0 | 0 | 0.334 | 0.507 | 2 | yes | 0.399 | 2 |
| clothing | half2 | 77 | 0 | 0 | 0 | 0.393 | <0.0001 | 3 | no | 0.536 | 12 |
| energy | half1 | 75 | 5 | 0 | 0 | 0.315 | 0.221 | 4 | yes | 0.389 | 3 |
| energy | half2 | 68 | 0 | 0 | 0 | 0.213 | 0.0058 | 4 | no | 0.251 | 1 |
| public_transport | half1 | 74 | 0 | 0 | 0 | 0.168 | 0.0010 | 2 | no | 0.233 | 2 |
| public_transport | half2 | 77 | 0 | 0 | 0 | 0.166 | 0.0074 | 3 | no | 0.231 | 2 |
| vehicle_fuel | half1 | 65 | 0 | 0 | 0 | 0.174 | <0.0001 | 4 | no | 0.215 | 1 |
| vehicle_fuel | half2 | 73 | 0 | 0 | 0 | 0.192 | <0.0001 | 3 | no | 0.192 | 1 |
| communications | half1 | 68 | 0 | 0 | 0 | 0.246 | 0.0023 | 6 | no | 0.422 | 8 |
| communications | half2 | 66 | 0 | 0 | 0 | 0.217 | <0.0001 | 3 | no | 0.301 | 2 |
| leisure | half1 | 73 | 29 | 0 | 0 | 0.142 | 0.069 | 4 | no | 0.199 | 6 |
| leisure | half2 | 76 | 60 | 2 | 2 | 0.097 | 0.289 | 6 | yes | 0.184 | 1 |

## 3. Selection and verdict on the halves of the hold-out

The runs of P on each half of the primary sampling units (K = 31). P's report was not run on the halves.

| Share | Sample | Rule | Selected formula (sources) | p | J | df | J p-value | dist | score | score + 50 ln(n) dist² | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| food_home | half1 | P | `1/(x1**0.4123*(x0 + x1**(-0.2451)))` (c2) | 2 | 42.9 | 29 | 0.047 | 0.090 | -224.8 | -220.9 | not run on a half |
| food_home | half1 | distance | the same candidate | 2 | 42.9 | 29 | 0.047 | 0.090 | -224.8 | -220.9 | not positive: J rejects |
| food_home | half2 | P | `1/(x1**0.386*(x0 + x1**(-0.1915)))` (c2) | 2 | 53.2 | 29 | 0.0040 | 0.064 | -214.2 | -212.2 | not run on a half |
| food_home | half2 | distance | another candidate (c1) refitted to the same function | 2 | 53.2 | 29 | 0.0040 | 0.064 | -214.2 | -212.2 | not positive: J rejects |
| food_away | half1 | P | `0.1418*x0/Max(2.869, x0 + log(x1))` (c1) | 2 | 29.4 | 29 | 0.443 | 0.185 | -238.3 | -221.8 | not run on a half |
| food_away | half1 | distance | the same candidate | 2 | 29.4 | 29 | 0.443 | 0.185 | -238.3 | -221.8 | not positive: dist > 0.1 |
| food_away | half2 | P | `(Max(2.241/x0, log(x1)) + 2.079)**(-2.018)` (c2) | 3 | 41.2 | 28 | 0.051 | 0.185 | -215.3 | -198.8 | not run on a half |
| food_away | half2 | distance | the same candidate | 3 | 41.2 | 28 | 0.051 | 0.185 | -215.3 | -198.8 | not positive: dist > 0.1 |
| clothing | half1 | P | `0.05315 - 0.09189/(x1 + x1**x0)` (c3) | 2 | 29.8 | 29 | 0.425 | 0.399 | -237.9 | -160.6 | not run on a half |
| clothing | half1 | distance | `0.05323 - 0.09296/Max(log(x1)/x0, x1 + x1**x0)` (c3) | 2 | 28.2 | 29 | 0.507 | 0.334 | -231.1 | -177.1 | not positive: dist > 0.1 |
| clothing | half2 | P | `0.03735*x0**0.1887*log(x1)**0.3744` (c2) | 3 | 52.8 | 28 | 0.0031 | 0.536 | -207.3 | -68.3 | not run on a half |
| clothing | half2 | distance | `0.05796/x0**0.1217 - 0.05529/x1**x0` (c1) | 3 | 67.1 | 28 | <0.0001 | 0.393 | -188.2 | -113.5 | not positive: J rejects and dist > 0.1 |
| energy | half1 | P | `0.1742/(x0 + log(x1 + 2.257) + 0.6086/x0)` (c2) | 3 | 29.1 | 28 | 0.406 | 0.389 | -224.1 | -150.9 | not run on a half |
| energy | half1 | distance | `0.2218/(Max(log(x1) + Max(0.8766, x0), exp(0.3757/x0)) + 2.052)` (c3) | 4 | 32.3 | 27 | 0.221 | 0.315 | -206.4 | -158.5 | not positive: dist > 0.1 |
| energy | half2 | P | `0.09868/(x1**0.229 + log(x0) + 0.6192/x0)` (c1) | 3 | 44.0 | 28 | 0.028 | 0.251 | -208.9 | -178.4 | not run on a half |
| energy | half2 | distance | the same candidate | 3 | 44.0 | 28 | 0.028 | 0.251 | -208.9 | -178.4 | not positive: J rejects and dist > 0.1 |
| public_transport | half1 | P | `0.02925*((x1 + 2.603)/(x0*x1))**x0` (c3) | 2 | 43.7 | 29 | 0.039 | 0.233 | -220.4 | -194.1 | not run on a half |
| public_transport | half1 | distance | `0.03036*((Max(x0, x1) + 2.315)/(x0*x1))**x0` (c3) | 2 | 48.7 | 29 | 0.012 | 0.176 | -213.0 | -198.0 | not positive: J rejects and dist > 0.1 |
| public_transport | half2 | P | `0.1398/((x0*log(x1))**x0 + 1.621)` (c2) | 2 | 56.2 | 29 | 0.0018 | 0.231 | -210.0 | -184.3 | not run on a half |
| public_transport | half2 | distance | `0.05539/((log(x1)*Max(0.7291, x0))**x0)**0.6067` (c1) | 3 | 49.5 | 28 | 0.0074 | 0.166 | -207.0 | -193.6 | not positive: J rejects and dist > 0.1 |
| vehicle_fuel | half1 | P | `-0.005305*x1*Max(1.142, x0) + 0.08106*log(x0*x1)` (c2) | 3 | 62.7 | 28 | 0.0002 | 0.215 | -192.9 | -170.6 | not run on a half |
| vehicle_fuel | half1 | distance | the same candidate | 3 | 62.7 | 28 | 0.0002 | 0.215 | -192.9 | -170.6 | not positive: J rejects and dist > 0.1 |
| vehicle_fuel | half2 | P | `0.1292*exp(-1.189/(x0**2*(x1 - 0.7331)))` (c1) | 3 | 139.6 | 28 | <0.0001 | 0.192 | -115.8 | -97.8 | not run on a half |
| vehicle_fuel | half2 | distance | the same candidate | 3 | 139.6 | 28 | <0.0001 | 0.192 | -115.8 | -97.8 | not positive: J rejects and dist > 0.1 |
| communications | half1 | P | `0.0569*x0/Max(x0, x1**(-0.2203))` (c2) | 2 | 69.3 | 29 | <0.0001 | 0.422 | -199.6 | -113.5 | not run on a half |
| communications | half1 | distance | `0.05687 - 1.192/(exp(x0*(x1 + 5.014)) + 10.0)` (c1) | 4 | 59.3 | 27 | 0.0003 | 0.287 | -185.5 | -145.5 | not positive: J rejects and dist > 0.1 |
| communications | half2 | P | `(0.06966*x0 - 0.01196)/(x0*(x0 - log(x0))**0.3868)` (c1) | 3 | 90.1 | 28 | <0.0001 | 0.301 | -160.5 | -116.7 | not run on a half |
| communications | half2 | distance | `-0.01524*log(x0)**2 - 0.01394*log(x0)*log(x1) + 0.0315*log(x0) - 0.007478*log(x1)**2 + 0.02291*log(x1) + 0.04084` (T) | 6 | 51.6 | 25 | 0.0013 | 0.238 | -156.7 | -129.3 | not positive: J rejects and dist > 0.1 |
| leisure | half1 | P | `0.04401*Max(0.1994, exp(-1.208/x0))` (c1) | 3 | 45.0 | 28 | 0.022 | 0.199 | -214.2 | -195.0 | not run on a half |
| leisure | half1 | distance | `0.007051*log(x1 + 3.799) + 0.01433*Max(-0.5237, log(x0))` (c3) | 4 | 33.4 | 27 | 0.186 | 0.145 | -212.6 | -202.3 | not positive: dist > 0.1 |
| leisure | half2 | P | `x0*(0.01474 - 0.004411*log(x0))` (c2) | 2 | 38.8 | 29 | 0.105 | 0.184 | -232.2 | -215.7 | not run on a half |
| leisure | half2 | distance | the same candidate | 2 | 38.8 | 29 | 0.105 | 0.184 | -232.2 | -215.7 | not positive: dist > 0.1 |

The distance verdict is positive in 0 of 16 half-sample runs; the two rules select the same function in 8 (the same candidate in 7, and in 1 two candidates that the refit brought to the same function).

## 4. Expenditure elasticity at the median household

1 + (dw/dlog x0)/w at fixed household size. The median household is the median point of the whole sample (per-capita expenditure 0.9268, size 4) in every row, also for the fits on a half. "Reported by the distance rule": the distance-selected formula where its verdict is positive, otherwise the spline.

| Share | Sample | P's formula | distance-selected formula | first-step spline | Reported by the distance rule |
|---|---|---|---|---|---|
| food_home | full | 0.447 | 0.447 | 0.453 | 0.447 (formula) |
| food_away | full | 2.000 | 2.000 | 1.776 | 1.776 (spline) |
| clothing | full | 1.178 | 1.202 | 1.182 | 1.182 (spline) |
| energy | full | 1.000 | 0.888 | 0.879 | 0.879 (spline) |
| public_transport | full | 0.632 | 0.632 | 0.471 | 0.471 (spline) |
| vehicle_fuel | full | 2.036 | 1.889 | 2.063 | 2.063 (spline) |
| communications | full | 1.000 | 1.000 | 1.203 | 1.203 (spline) |
| leisure | full | 1.802 | 1.802 | 1.887 | 1.887 (spline) |
| food_home | half1 | 0.434 | 0.434 | 0.440 | 0.440 (spline) |
| food_home | half2 | 0.453 | 0.453 | 0.458 | 0.458 (spline) |
| food_away | half1 | 2.000 | 2.000 | 1.746 | 1.746 (spline) |
| food_away | half2 | 2.085 | 2.085 | 1.897 | 1.897 (spline) |
| clothing | half1 | 1.179 | 1.181 | 1.194 | 1.194 (spline) |
| clothing | half2 | 1.189 | 1.290 | 1.134 | 1.134 (spline) |
| energy | half1 | 0.921 | 0.788 | 0.864 | 0.864 (spline) |
| energy | half2 | 0.831 | 0.831 | 0.920 | 0.920 (spline) |
| public_transport | half1 | 0.608 | 0.567 | 0.757 | 0.757 (spline) |
| public_transport | half2 | 0.493 | 0.297 | 0.223 | 0.223 (spline) |
| vehicle_fuel | half1 | 1.989 | 1.989 | 2.029 | 2.029 (spline) |
| vehicle_fuel | half2 | 1.847 | 1.847 | 2.019 | 2.019 (spline) |
| communications | half1 | 1.000 | 1.041 | 1.218 | 1.218 (spline) |
| communications | half2 | 1.256 | 1.253 | 1.187 | 1.187 (spline) |
| leisure | half1 | 2.304 | 2.070 | 1.956 | 1.956 (spline) |
| leisure | half2 | 1.707 | 1.707 | 1.730 | 1.730 (spline) |

## 5. Effect of household size at the median household (dw/dlog x1)

The change of the budget share per unit of log household size at fixed per-capita expenditure. The median household is the median point of the whole sample (per-capita expenditure 0.9268, size 4) in every row, also for the fits on a half. "Reported by the distance rule": the distance-selected formula where its verdict is positive, otherwise the spline.

| Share | Sample | P's formula | distance-selected formula | first-step spline | Reported by the distance rule |
|---|---|---|---|---|---|
| food_home | full | -0.1043 | -0.1043 | -0.0635 | -0.1043 (formula) |
| food_away | full | 0.0000 | 0.0000 | 0.0011 | 0.0011 (spline) |
| clothing | full | 0.0116 | 0.0123 | -0.1421 | -0.1421 (spline) |
| energy | full | -0.0133 | -0.0086 | -0.0158 | -0.0158 (spline) |
| public_transport | full | -0.0214 | -0.0214 | 0.0668 | 0.0668 (spline) |
| vehicle_fuel | full | 0.0575 | 0.0462 | 0.0608 | 0.0608 (spline) |
| communications | full | 0.0000 | 0.0000 | 0.0056 | 0.0056 (spline) |
| leisure | full | 0.0032 | 0.0032 | -0.0054 | -0.0054 (spline) |
| food_home | half1 | -0.1054 | -0.1054 | -0.1290 | -0.1290 (spline) |
| food_home | half2 | -0.1035 | -0.1035 | -0.1067 | -0.1067 (spline) |
| food_away | half1 | 0.0000 | 0.0000 | 0.0278 | 0.0278 (spline) |
| food_away | half2 | 0.0000 | 0.0000 | -0.0183 | -0.0183 (spline) |
| clothing | half1 | 0.0116 | 0.0118 | 0.0082 | 0.0082 (spline) |
| clothing | half2 | 0.0112 | 0.0142 | -0.2684 | -0.2684 (spline) |
| energy | half1 | -0.0095 | -0.0116 | -0.0084 | -0.0084 (spline) |
| energy | half2 | -0.0080 | -0.0080 | 0.0847 | 0.0847 (spline) |
| public_transport | half1 | -0.0182 | -0.0169 | 0.1007 | 0.1007 (spline) |
| public_transport | half2 | -0.0142 | -0.0195 | -0.0097 | -0.0097 (spline) |
| vehicle_fuel | half1 | 0.0568 | 0.0568 | 0.1345 | 0.1345 (spline) |
| vehicle_fuel | half2 | 0.0439 | 0.0439 | 0.0496 | 0.0496 (spline) |
| communications | half1 | 0.0000 | 0.0010 | 0.0042 | 0.0042 (spline) |
| communications | half2 | 0.0000 | 0.0032 | 0.0088 | 0.0088 (spline) |
| leisure | half1 | 0.0000 | 0.0036 | -0.0109 | -0.0109 (spline) |
| leisure | half2 | 0.0000 | 0.0000 | 0.0016 | 0.0016 (spline) |

## 6. Fitted budget share at the median household

The median household is the median point of the whole sample (per-capita expenditure 0.9268, size 4) in every row, also for the fits on a half. "Reported by the distance rule": the distance-selected formula where its verdict is positive, otherwise the spline.

| Share | Sample | P's formula | distance-selected formula | first-step spline | Reported by the distance rule |
|---|---|---|---|---|---|
| food_home | full | 0.3447 | 0.3447 | 0.3491 | 0.3447 (formula) |
| food_away | full | 0.0464 | 0.0464 | 0.0470 | 0.0470 (spline) |
| clothing | full | 0.0410 | 0.0413 | 0.0415 | 0.0415 (spline) |
| energy | full | 0.0492 | 0.0510 | 0.0507 | 0.0507 (spline) |
| public_transport | full | 0.0498 | 0.0498 | 0.0499 | 0.0499 (spline) |
| vehicle_fuel | full | 0.0833 | 0.0831 | 0.0821 | 0.0821 (spline) |
| communications | full | 0.0611 | 0.0611 | 0.0570 | 0.0570 (spline) |
| leisure | full | 0.0136 | 0.0136 | 0.0134 | 0.0134 (spline) |
| food_home | half1 | 0.3446 | 0.3446 | 0.3504 | 0.3504 (spline) |
| food_home | half2 | 0.3458 | 0.3458 | 0.3456 | 0.3456 (spline) |
| food_away | half1 | 0.0458 | 0.0458 | 0.0472 | 0.0472 (spline) |
| food_away | half2 | 0.0482 | 0.0482 | 0.0472 | 0.0472 (spline) |
| clothing | half1 | 0.0411 | 0.0410 | 0.0411 | 0.0411 (spline) |
| clothing | half2 | 0.0416 | 0.0432 | 0.0423 | 0.0423 (spline) |
| energy | half1 | 0.0510 | 0.0508 | 0.0507 | 0.0507 (spline) |
| energy | half2 | 0.0502 | 0.0502 | 0.0502 | 0.0502 (spline) |
| public_transport | half1 | 0.0499 | 0.0497 | 0.0503 | 0.0503 (spline) |
| public_transport | half2 | 0.0485 | 0.0481 | 0.0494 | 0.0494 (spline) |
| vehicle_fuel | half1 | 0.0820 | 0.0820 | 0.0812 | 0.0812 (spline) |
| vehicle_fuel | half2 | 0.0846 | 0.0846 | 0.0843 | 0.0843 (spline) |
| communications | half1 | 0.0569 | 0.0566 | 0.0575 | 0.0575 (spline) |
| communications | half2 | 0.0567 | 0.0572 | 0.0567 | 0.0567 (spline) |
| leisure | half1 | 0.0119 | 0.0134 | 0.0129 | 0.0129 (spline) |
| leisure | half2 | 0.0140 | 0.0140 | 0.0136 | 0.0136 (spline) |

## 7. The same functionals averaged over the interior households (whole sample)

Means over the households whose two regressors are both between their 5th and 95th percentiles, as in Phase 28.

| Share | Quantity | P's formula | distance-selected formula | first-step spline |
|---|---|---|---|---|
| food_home | elasticity | 0.451 | 0.451 | 0.440 |
| food_home | dw/dlog x1 | -0.1051 | -0.1051 | -0.1936 |
| food_home | w | 0.3552 | 0.3552 | 0.3547 |
| food_away | elasticity | 1.883 | 1.883 | 1.930 |
| food_away | dw/dlog x1 | -0.0050 | -0.0050 | -0.0250 |
| food_away | w | 0.0513 | 0.0513 | 0.0522 |
| clothing | elasticity | 1.186 | 1.201 | 1.226 |
| clothing | dw/dlog x1 | 0.0137 | 0.0137 | 0.1082 |
| clothing | w | 0.0400 | 0.0399 | 0.0404 |
| energy | elasticity | 0.873 | 0.896 | 0.892 |
| energy | dw/dlog x1 | -0.0093 | -0.0078 | 0.0015 |
| energy | w | 0.0487 | 0.0495 | 0.0497 |
| public_transport | elasticity | 0.213 | 0.213 | 0.345 |
| public_transport | dw/dlog x1 | -0.0197 | -0.0197 | -0.0607 |
| public_transport | w | 0.0465 | 0.0465 | 0.0468 |
| vehicle_fuel | elasticity | 2.450 | 2.304 | 2.405 |
| vehicle_fuel | dw/dlog x1 | 0.0479 | 0.0458 | 0.0750 |
| vehicle_fuel | w | 0.0728 | 0.0742 | 0.0752 |
| communications | elasticity | 1.421 | 1.421 | 1.362 |
| communications | dw/dlog x1 | 0.0060 | 0.0060 | 0.0127 |
| communications | w | 0.0528 | 0.0528 | 0.0530 |
| leisure | elasticity | 1.790 | 1.790 | 1.749 |
| leisure | dw/dlog x1 | 0.0030 | 0.0030 | -0.0120 |
| leisure | w | 0.0146 | 0.0146 | 0.0144 |

## 8. Hold-out: fitted on one half, tested on the other

Anderson–Rubin statistic on the other half, clustered by sampling unit, as in Phase 28; **bold** when above the 5% critical value. The columns of P and of the spline repeat Phase 28 (check holdout_ok).

| Share | Fitted on | Critical value | P's formula | distance-selected formula | first-step spline |
|---|---|---|---|---|---|
| food_home | half1 | 45.0 | 33.1 | 33.1 | **58.0** |
| food_home | half2 | 45.0 | **45.5** | **45.5** | **53.8** |
| food_away | half1 | 45.0 | **48.4** | **48.4** | 41.0 |
| food_away | half2 | 45.0 | 39.3 | 39.3 | 34.0 |
| clothing | half1 | 45.0 | **52.7** | **51.9** | **50.0** |
| clothing | half2 | 45.0 | 43.3 | 39.8 | 33.6 |
| energy | half1 | 45.0 | **48.8** | **50.1** | 43.6 |
| energy | half2 | 45.0 | **61.0** | **61.0** | **69.6** |
| public_transport | half1 | 45.0 | **49.2** | **56.0** | **68.3** |
| public_transport | half2 | 45.0 | **67.4** | **60.1** | **64.6** |
| vehicle_fuel | half1 | 45.0 | **94.8** | **94.8** | **65.3** |
| vehicle_fuel | half2 | 45.0 | **78.5** | **78.5** | **58.0** |
| communications | half1 | 45.0 | **108.7** | **83.8** | **61.1** |
| communications | half2 | 45.0 | **75.5** | 34.8 | 36.7 |
| leisure | half1 | 45.0 | 44.2 | 41.7 | **46.0** |
| leisure | half2 | 45.0 | **69.0** | **69.0** | **59.9** |

Not rejected on the other half: P's formula in 4 of 16 runs, the distance-selected formula in 5, the spline in 5. The statistic of the distance-selected formula is below that of P's formula in 6 runs and above it in 2 (the same function in the other 8).

