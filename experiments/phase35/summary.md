# Phase 35: the extended first step on the two-regressor Engel curves of Phase 28 — POST HOC, ADAPTED

**This analysis is post hoc.** Nothing in it was specified before the data were analysed. The application (Phase 28) was specified and run with the procedure P; the distance rule and the extended first step were chosen afterwards on simulated samples of 500 to 2,000 independent observations in which every regressor is endogenous. The constants of the rule (the level 0.0001 of the test, the squared products) were never calibrated on data of this size or with clustering, and this analysis was written after the results of Phases 28 and 32 had been read. It describes what an adapted form of the rule gives on these data; it is not a test of the rule and not a pre-specified result of the application.

**The rule is applied in an adapted form.** `symiv.extcf.fit_extended` cannot be applied to this application as is: household size is an exogenous regressor and its own instrument, its first-stage residual is rounding noise, and the frozen function would build its design and half of its products on that noise and would not reproduce the application's first step (`--part check`). The adaptation (`fit_extended_exog` in `experiments/phase35_enigh2_extcf.py`) uses the residual of the endogenous regressor only, as `fit_control_function_exog` does: the products are v_0 z_k and v_0 (z_k² − 1) with v_0 the first-stage residual of log per-capita expenditure and z_k the 2 instrument columns (log per-capita wages, log household size): 4 columns, so LM2 is referred to chi-squared with 4 degrees of freedom. Everything else is the rule: the level, the statistic (n R², not robust to heteroskedasticity or clustering), the extended regression x2, and R3 (`symiv.extcf.report3`, unchanged). The adapted form was not part of the test of the rule on simulated samples.

**The adaptation was fixed before any statistic of the adapted test on the survey data was computed.** A variant with the products of the wage instrument only (2 degrees of freedom) is recorded in Section 1 as a labelled variant; it is not the rule and R3 does not use it.

**The reading rule** (fixed before the null calibration was run and before this file was read; `null.md`): If under scheme A at the application's sample size (the whole sample, main variant) the adapted LM2 rejects at 1e-4 in more than 10% of draws pooled over shares, a rejection on the survey data cannot be read as a failure of the control-function condition: R3 is then not reported as the rule's estimate for the application, and x2 is shown as a description only. If the rate is at most 10%, the application is read with R3 as the rule defines it. Either way the analysis is post hoc.

Under scheme A on the whole sample (main variant) the adapted LM2 rejects at 1e-4 in 0 of 200 draws (0.0%) pooled over 8 shares (on half1, for information: 1 of 200, 0.5%): at most 10%. **The second branch applies: the application is read with R3 as the rule defines it.** The analysis is post hoc either way.

Written by `experiments/phase35_enigh2_extcf.py --part report` from the 24 records of `records.jsonl`, and from `null.jsonl` for the reading rule only.

## 0. Checks

- records: 24, with an error: 0; runs of Phase 28 covered: 24 of 24
- reproduced (every check that applies): 24 of 24
- cf_info_ok: 24 of 24
- first_step_reproduced: 24 of 24
- functionals_cf_ok: 24 of 24
- holdout_cf_ok: 16 of 16
- n_ok: 24 of 24
- products_full_rank: 24 of 24
- sd_cf_ok: 24 of 24
- selection_ok: 24 of 24

first_step_reproduced: the design of the adapted function gives the coefficients of the application's first step. cf_info_ok, sd_cf_ok, functionals_cf_ok, holdout_cf_ok: the first step refitted here has the dimensions, the sd of the fit, the functionals and the hold-out statistic of the record of Phase 32. selection_ok: S2 and V2 computed here are those of that record. products_full_rank: the residualised products have full column rank.

## 1. The test and the reported estimate

LM2 = n R² of the first-step residual on the 4 residualised products; it rejects when its p-value is below 0.0001. LM2/n is the share of the residual variance the products explain. **Not the rule:** the cluster-robust Wald test (sandwich variance summed within primary sampling units) and the heteroskedasticity-robust Wald test of the same coefficients. R3: the formula where the distance verdict V2 is positive; otherwise x2 if LM2 rejects and the spline if not.

| Share | Sample | n | LM2 | df | p-value | Rejects | LM2/n | Wald, clustered (not the rule) | its p-value | Wald, het.-robust (not the rule) | its p-value | V2 | R3 reports |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| food_home | full | 32,007 | 21.4 | 4 | 2.7e-04 | no | 0.00067 | 20.2 | 4.5e-04 | 20.7 | 3.6e-04 | positive | formula |
| food_away | full | 32,007 | 10.7 | 4 | 0.030 | no | 0.00033 | 8.7 | 0.068 | 8.9 | 0.064 | not positive | spline |
| clothing | full | 32,007 | 7.8 | 4 | 0.100 | no | 0.00024 | 6.3 | 0.179 | 6.3 | 0.176 | not positive | spline |
| energy | full | 32,007 | 36.4 | 4 | 2.4e-07 | yes | 0.00114 | 29.1 | 7.6e-06 | 29.7 | 5.8e-06 | not positive | x2 |
| public_transport | full | 32,007 | 25.9 | 4 | 3.4e-05 | yes | 0.00081 | 38.8 | 7.5e-08 | 40.7 | 3.1e-08 | not positive | x2 |
| vehicle_fuel | full | 32,007 | 16.0 | 4 | 3.1e-03 | no | 0.00050 | 17.3 | 1.7e-03 | 18.2 | 1.1e-03 | not positive | spline |
| communications | full | 32,007 | 63.9 | 4 | 4.3e-13 | yes | 0.00200 | 62.7 | 7.7e-13 | 64.8 | 2.8e-13 | not positive | x2 |
| leisure | full | 32,007 | 7.0 | 4 | 0.134 | no | 0.00022 | 5.9 | 0.207 | 5.8 | 0.213 | not positive | spline |
| food_home | half1 | 16,087 | 18.3 | 4 | 1.1e-03 | no | 0.00114 | 16.8 | 2.1e-03 | 16.6 | 2.3e-03 | not positive | spline |
| food_home | half2 | 15,920 | 6.9 | 4 | 0.144 | no | 0.00043 | 6.9 | 0.140 | 7.4 | 0.118 | not positive | spline |
| food_away | half1 | 16,087 | 3.6 | 4 | 0.470 | no | 0.00022 | 2.6 | 0.634 | 2.7 | 0.604 | not positive | spline |
| food_away | half2 | 15,920 | 9.9 | 4 | 0.041 | no | 0.00062 | 10.5 | 0.033 | 10.5 | 0.033 | not positive | spline |
| clothing | half1 | 16,087 | 4.1 | 4 | 0.395 | no | 0.00025 | 2.8 | 0.599 | 2.8 | 0.585 | not positive | spline |
| clothing | half2 | 15,920 | 8.0 | 4 | 0.091 | no | 0.00050 | 6.4 | 0.168 | 6.6 | 0.158 | not positive | spline |
| energy | half1 | 16,087 | 25.9 | 4 | 3.3e-05 | yes | 0.00161 | 28.1 | 1.2e-05 | 27.2 | 1.8e-05 | not positive | x2 |
| energy | half2 | 15,920 | 13.4 | 4 | 9.3e-03 | no | 0.00084 | 9.3 | 0.055 | 9.5 | 0.051 | not positive | spline |
| public_transport | half1 | 16,087 | 9.3 | 4 | 0.053 | no | 0.00058 | 14.2 | 6.6e-03 | 14.3 | 6.5e-03 | not positive | spline |
| public_transport | half2 | 15,920 | 18.6 | 4 | 9.3e-04 | no | 0.00117 | 27.5 | 1.6e-05 | 29.0 | 7.8e-06 | not positive | spline |
| vehicle_fuel | half1 | 16,087 | 4.0 | 4 | 0.407 | no | 0.00025 | 3.7 | 0.447 | 3.9 | 0.424 | not positive | spline |
| vehicle_fuel | half2 | 15,920 | 13.5 | 4 | 9.2e-03 | no | 0.00085 | 15.3 | 4.2e-03 | 15.9 | 3.1e-03 | not positive | spline |
| communications | half1 | 16,087 | 32.5 | 4 | 1.5e-06 | yes | 0.00202 | 25.8 | 3.5e-05 | 26.6 | 2.4e-05 | not positive | x2 |
| communications | half2 | 15,920 | 40.6 | 4 | 3.2e-08 | yes | 0.00255 | 51.4 | 1.9e-10 | 53.9 | 5.5e-11 | not positive | x2 |
| leisure | half1 | 16,087 | 13.0 | 4 | 0.011 | no | 0.00081 | 8.6 | 0.071 | 9.3 | 0.053 | not positive | spline |
| leisure | half2 | 15,920 | 6.6 | 4 | 0.158 | no | 0.00041 | 5.1 | 0.273 | 5.3 | 0.260 | not positive | spline |

**Labelled variant, not the rule:** LM2 with the products of the first instrument column only (v_0 times log per-capita wages and its square; 2 degrees of freedom).

| Share | Sample | Wages-only LM2 | df | p-value | Below 1e-4 |
|---|---|---|---|---|---|
| food_home | full | 13.2 | 2 | 1.4e-03 | no |
| food_away | full | 0.4 | 2 | 0.824 | no |
| clothing | full | 7.6 | 2 | 0.022 | no |
| energy | full | 19.2 | 2 | 6.9e-05 | yes |
| public_transport | full | 22.6 | 2 | 1.3e-05 | yes |
| vehicle_fuel | full | 3.4 | 2 | 0.186 | no |
| communications | full | 59.0 | 2 | 1.6e-13 | yes |
| leisure | full | 4.5 | 2 | 0.104 | no |
| food_home | half1 | 11.1 | 2 | 3.9e-03 | no |
| food_home | half2 | 5.0 | 2 | 0.082 | no |
| food_away | half1 | 1.8 | 2 | 0.414 | no |
| food_away | half2 | 0.3 | 2 | 0.872 | no |
| clothing | half1 | 3.5 | 2 | 0.176 | no |
| clothing | half2 | 7.5 | 2 | 0.024 | no |
| energy | half1 | 12.6 | 2 | 1.8e-03 | no |
| energy | half2 | 9.6 | 2 | 8.1e-03 | no |
| public_transport | half1 | 4.0 | 2 | 0.136 | no |
| public_transport | half2 | 15.1 | 2 | 5.4e-04 | no |
| vehicle_fuel | half1 | 0.1 | 2 | 0.945 | no |
| vehicle_fuel | half2 | 4.9 | 2 | 0.085 | no |
| communications | half1 | 29.8 | 2 | 3.4e-07 | yes |
| communications | half2 | 39.4 | 2 | 2.8e-09 | yes |
| leisure | half1 | 9.0 | 2 | 0.011 | no |
| leisure | half2 | 2.4 | 2 | 0.296 | no |

Of the 8 whole-sample runs: LM2 rejects in 3; the clustered Wald test has a p-value below 0.0001 in 3 and below 0.05 in 5; R3 reports a formula in 1, x2 in 3 and the spline in 4. LM2 rejects and V2 is positive (the formula is reported, x2 is not) in 0.
Of the 16 half-sample runs: LM2 rejects in 3; the clustered Wald test has a p-value below 0.0001 in 4 and below 0.05 in 8; R3 reports a formula in 0, x2 in 3 and the spline in 13. LM2 rejects and V2 is positive (the formula is reported, x2 is not) in 0.
The test gives the same answer on the whole sample and on both halves for 6 of 8 shares. The largest LM2/n is 0.00255 and the largest rise in R² from the products is 0.00238.

## 2. How far x2 is from the spline and from the formulas

x2 − spline: root mean square over the sample, in sd of the spline fit. Formula − x2: in sd of x2; formula − spline: in sd of the spline fit (the distance of the rule, from Phase 32). R² of the first-step regression and of the extended regression.

| Share | Sample | x2 − spline | P's formula − spline | P's formula − x2 | distance-selected − spline | distance-selected − x2 | R², first step | R², extended |
|---|---|---|---|---|---|---|---|---|
| food_home | full | 0.041 | 0.076 | 0.070 | 0.076 | 0.070 | 0.2824 | 0.2829 |
| food_away | full | 0.068 | 0.159 | 0.169 | 0.159 | 0.169 | 0.0848 | 0.0851 |
| clothing | full | 0.266 | 0.502 | 0.560 | 0.450 | 0.489 | 0.0132 | 0.0135 |
| energy | full | 0.167 | 0.771 | 0.706 | 0.269 | 0.233 | 0.0755 | 0.0765 |
| public_transport | full | 0.294 | 0.246 | 0.382 | 0.246 | 0.382 | 0.0346 | 0.0354 |
| vehicle_fuel | full | 0.066 | 0.198 | 0.192 | 0.129 | 0.154 | 0.0884 | 0.0888 |
| communications | full | 0.249 | 0.376 | 0.410 | 0.376 | 0.410 | 0.0614 | 0.0633 |
| leisure | full | 0.148 | 0.204 | 0.160 | 0.204 | 0.160 | 0.0425 | 0.0428 |
| food_home | half1 | 0.044 | 0.090 | 0.084 | 0.090 | 0.084 | 0.2877 | 0.2885 |
| food_home | half2 | 0.037 | 0.064 | 0.071 | 0.064 | 0.071 | 0.2782 | 0.2785 |
| food_away | half1 | 0.081 | 0.185 | 0.173 | 0.185 | 0.173 | 0.0845 | 0.0847 |
| food_away | half2 | 0.099 | 0.185 | 0.203 | 0.185 | 0.203 | 0.0860 | 0.0866 |
| clothing | half1 | 0.126 | 0.399 | 0.415 | 0.334 | 0.331 | 0.0115 | 0.0117 |
| clothing | half2 | 0.418 | 0.536 | 0.665 | 0.393 | 0.682 | 0.0149 | 0.0154 |
| energy | half1 | 0.199 | 0.389 | 0.366 | 0.315 | 0.315 | 0.0783 | 0.0798 |
| energy | half2 | 0.074 | 0.251 | 0.218 | 0.251 | 0.218 | 0.0735 | 0.0742 |
| public_transport | half1 | 0.208 | 0.233 | 0.240 | 0.176 | 0.230 | 0.0300 | 0.0306 |
| public_transport | half2 | 0.328 | 0.231 | 0.415 | 0.166 | 0.363 | 0.0404 | 0.0415 |
| vehicle_fuel | half1 | 0.042 | 0.215 | 0.219 | 0.215 | 0.219 | 0.0877 | 0.0879 |
| vehicle_fuel | half2 | 0.096 | 0.192 | 0.191 | 0.192 | 0.191 | 0.0898 | 0.0906 |
| communications | half1 | 0.228 | 0.422 | 0.507 | 0.287 | 0.328 | 0.0582 | 0.0601 |
| communications | half2 | 0.314 | 0.301 | 0.378 | 0.238 | 0.274 | 0.0662 | 0.0686 |
| leisure | half1 | 0.146 | 0.199 | 0.251 | 0.145 | 0.186 | 0.0416 | 0.0424 |
| leisure | half2 | 0.030 | 0.184 | 0.185 | 0.184 | 0.185 | 0.0426 | 0.0430 |

- the formula P selected is closer to x2 than to the spline in 9 of 24 runs (each distance in sd of its own reference).
- the distance-selected formula is closer to x2 than to the spline in 8 of 24 runs (each distance in sd of its own reference).

## 3. Expenditure elasticity at the median household

The median household of the whole sample (per-capita expenditure 0.9268, size 4) in every row. The columns of the formulas and the spline repeat Phase 32.

| Share | Sample | P's formula | distance-selected formula | spline | x2 | Reported by R3 |
|---|---|---|---|---|---|---|
| food_home | full | 0.447 | 0.447 | 0.453 | 0.441 | 0.447 (formula) |
| food_away | full | 2.000 | 2.000 | 1.776 | 1.765 | 1.776 (spline) |
| clothing | full | 1.178 | 1.202 | 1.182 | 1.167 | 1.182 (spline) |
| energy | full | 1.000 | 0.888 | 0.879 | 0.908 | 0.908 (x2) |
| public_transport | full | 0.632 | 0.632 | 0.471 | 0.519 | 0.519 (x2) |
| vehicle_fuel | full | 2.036 | 1.889 | 2.063 | 2.075 | 2.063 (spline) |
| communications | full | 1.000 | 1.000 | 1.203 | 1.217 | 1.217 (x2) |
| leisure | full | 1.802 | 1.802 | 1.887 | 1.845 | 1.887 (spline) |
| food_home | half1 | 0.434 | 0.434 | 0.440 | 0.428 | 0.440 (spline) |
| food_home | half2 | 0.453 | 0.453 | 0.458 | 0.444 | 0.458 (spline) |
| food_away | half1 | 2.000 | 2.000 | 1.746 | 1.744 | 1.746 (spline) |
| food_away | half2 | 2.085 | 2.085 | 1.897 | 1.866 | 1.897 (spline) |
| clothing | half1 | 1.179 | 1.181 | 1.194 | 1.178 | 1.194 (spline) |
| clothing | half2 | 1.189 | 1.290 | 1.134 | 1.125 | 1.134 (spline) |
| energy | half1 | 0.921 | 0.788 | 0.864 | 0.897 | 0.897 (x2) |
| energy | half2 | 0.831 | 0.831 | 0.920 | 0.914 | 0.920 (spline) |
| public_transport | half1 | 0.608 | 0.567 | 0.757 | 0.789 | 0.757 (spline) |
| public_transport | half2 | 0.493 | 0.297 | 0.223 | 0.292 | 0.223 (spline) |
| vehicle_fuel | half1 | 1.989 | 1.989 | 2.029 | 2.027 | 2.029 (spline) |
| vehicle_fuel | half2 | 1.847 | 1.847 | 2.019 | 2.044 | 2.019 (spline) |
| communications | half1 | 1.000 | 1.041 | 1.218 | 1.233 | 1.233 (x2) |
| communications | half2 | 1.256 | 1.253 | 1.187 | 1.207 | 1.207 (x2) |
| leisure | half1 | 2.304 | 2.070 | 1.956 | 1.978 | 1.956 (spline) |
| leisure | half2 | 1.707 | 1.707 | 1.730 | 1.737 | 1.730 (spline) |

Stability across the two halves: |half 1 − half 2| of the estimate.

| Share | P's formula | distance-selected formula | spline | x2 |
|---|---|---|---|---|
| food_home | 0.018 | 0.018 | 0.018 | 0.015 |
| food_away | 0.085 | 0.085 | 0.151 | 0.122 |
| clothing | 0.010 | 0.109 | 0.060 | 0.053 |
| energy | 0.090 | 0.043 | 0.056 | 0.018 |
| public_transport | 0.115 | 0.270 | 0.533 | 0.497 |
| vehicle_fuel | 0.142 | 0.142 | 0.009 | 0.018 |
| communications | 0.256 | 0.212 | 0.031 | 0.026 |
| leisure | 0.596 | 0.362 | 0.225 | 0.241 |

The gap between the halves is smaller for x2 than for the spline in 6 of 8 shares and larger in 2; its median over the shares is 0.040 for x2 and 0.058 for the spline.

## 4. Effect of household size at the median household (dw/dlog x1)

The median household of the whole sample (per-capita expenditure 0.9268, size 4) in every row. The columns of the formulas and the spline repeat Phase 32.

| Share | Sample | P's formula | distance-selected formula | spline | x2 | Reported by R3 |
|---|---|---|---|---|---|---|
| food_home | full | -0.1043 | -0.1043 | -0.0635 | 0.0095 | -0.1043 (formula) |
| food_away | full | 0.0000 | 0.0000 | 0.0011 | -0.0145 | 0.0011 (spline) |
| clothing | full | 0.0116 | 0.0123 | -0.1421 | -0.1381 | -0.1421 (spline) |
| energy | full | -0.0133 | -0.0086 | -0.0158 | -0.0206 | -0.0206 (x2) |
| public_transport | full | -0.0214 | -0.0214 | 0.0668 | 0.0768 | 0.0768 (x2) |
| vehicle_fuel | full | 0.0575 | 0.0462 | 0.0608 | 0.0121 | 0.0608 (spline) |
| communications | full | 0.0000 | 0.0000 | 0.0056 | 0.0051 | 0.0051 (x2) |
| leisure | full | 0.0032 | 0.0032 | -0.0054 | -0.0055 | -0.0054 (spline) |
| food_home | half1 | -0.1054 | -0.1054 | -0.1290 | -0.0859 | -0.1290 (spline) |
| food_home | half2 | -0.1035 | -0.1035 | -0.1067 | -0.1075 | -0.1067 (spline) |
| food_away | half1 | 0.0000 | 0.0000 | 0.0278 | 0.0226 | 0.0278 (spline) |
| food_away | half2 | 0.0000 | 0.0000 | -0.0183 | -0.0515 | -0.0183 (spline) |
| clothing | half1 | 0.0116 | 0.0118 | 0.0082 | 0.0076 | 0.0082 (spline) |
| clothing | half2 | 0.0112 | 0.0142 | -0.2684 | -0.2724 | -0.2684 (spline) |
| energy | half1 | -0.0095 | -0.0116 | -0.0084 | -0.0065 | -0.0065 (x2) |
| energy | half2 | -0.0080 | -0.0080 | 0.0847 | 0.0840 | 0.0847 (spline) |
| public_transport | half1 | -0.0182 | -0.0169 | 0.1007 | 0.1057 | 0.1007 (spline) |
| public_transport | half2 | -0.0142 | -0.0195 | -0.0097 | 0.0269 | -0.0097 (spline) |
| vehicle_fuel | half1 | 0.0568 | 0.0568 | 0.1345 | 0.1228 | 0.1345 (spline) |
| vehicle_fuel | half2 | 0.0439 | 0.0439 | 0.0496 | 0.0607 | 0.0496 (spline) |
| communications | half1 | 0.0000 | 0.0010 | 0.0042 | 0.0037 | 0.0037 (x2) |
| communications | half2 | 0.0000 | 0.0032 | 0.0088 | 0.0115 | 0.0115 (x2) |
| leisure | half1 | 0.0000 | 0.0036 | -0.0109 | -0.0106 | -0.0109 (spline) |
| leisure | half2 | 0.0000 | 0.0000 | 0.0016 | 0.0019 | 0.0016 (spline) |

Stability across the two halves: |half 1 − half 2| of the estimate.

| Share | P's formula | distance-selected formula | spline | x2 |
|---|---|---|---|---|
| food_home | 0.0019 | 0.0019 | 0.0223 | 0.0216 |
| food_away | 0.0000 | 0.0000 | 0.0461 | 0.0741 |
| clothing | 0.0004 | 0.0024 | 0.2766 | 0.2801 |
| energy | 0.0015 | 0.0036 | 0.0931 | 0.0906 |
| public_transport | 0.0041 | 0.0026 | 0.1104 | 0.0788 |
| vehicle_fuel | 0.0129 | 0.0129 | 0.0850 | 0.0621 |
| communications | 0.0000 | 0.0022 | 0.0046 | 0.0078 |
| leisure | 0.0000 | 0.0036 | 0.0125 | 0.0125 |

The gap between the halves is smaller for x2 than for the spline in 5 of 8 shares and larger in 3; its median over the shares is 0.0681 for x2 and 0.0656 for the spline.

## 5. The same functionals averaged over the interior households (whole sample)

Means over the households whose two regressors are both between their 5th and 95th percentiles.

| Share | Quantity | P's formula | distance-selected formula | spline | x2 |
|---|---|---|---|---|---|
| food_home | elasticity | 0.451 | 0.451 | 0.440 | 0.435 |
| food_home | dw/dlog x1 | -0.1051 | -0.1051 | -0.1936 | -0.2339 |
| food_away | elasticity | 1.883 | 1.883 | 1.930 | 1.929 |
| food_away | dw/dlog x1 | -0.0050 | -0.0050 | -0.0250 | -0.0146 |
| clothing | elasticity | 1.186 | 1.201 | 1.226 | 1.202 |
| clothing | dw/dlog x1 | 0.0137 | 0.0137 | 0.1082 | 0.1079 |
| energy | elasticity | 0.873 | 0.896 | 0.892 | 0.900 |
| energy | dw/dlog x1 | -0.0093 | -0.0078 | 0.0015 | 0.0083 |
| public_transport | elasticity | 0.213 | 0.213 | 0.345 | 0.368 |
| public_transport | dw/dlog x1 | -0.0197 | -0.0197 | -0.0607 | -0.0736 |
| vehicle_fuel | elasticity | 2.450 | 2.304 | 2.405 | 2.400 |
| vehicle_fuel | dw/dlog x1 | 0.0479 | 0.0458 | 0.0750 | 0.1066 |
| communications | elasticity | 1.421 | 1.421 | 1.362 | 1.440 |
| communications | dw/dlog x1 | 0.0060 | 0.0060 | 0.0127 | 0.0107 |
| leisure | elasticity | 1.790 | 1.790 | 1.749 | 1.819 |
| leisure | dw/dlog x1 | 0.0030 | 0.0030 | -0.0120 | -0.0118 |

## 6. Hold-out: fitted on one half, tested on the other

Anderson–Rubin statistic on the other half, clustered by sampling unit; **bold** when above the 5% critical value. The statistic of x2 is computed as that of the spline; the other columns repeat Phase 32.

| Share | Fitted on | Critical value | P's formula | distance-selected formula | spline | x2 | LM2 rejects on the fitting half |
|---|---|---|---|---|---|---|---|
| food_home | half1 | 45.0 | 33.1 | 33.1 | **58.0** | **59.7** | no |
| food_home | half2 | 45.0 | **45.5** | **45.5** | **53.8** | **53.2** | no |
| food_away | half1 | 45.0 | **48.4** | **48.4** | 41.0 | 42.1 | no |
| food_away | half2 | 45.0 | 39.3 | 39.3 | 34.0 | 37.1 | no |
| clothing | half1 | 45.0 | **52.7** | **51.9** | **50.0** | **51.2** | no |
| clothing | half2 | 45.0 | 43.3 | 39.8 | 33.6 | 31.3 | no |
| energy | half1 | 45.0 | **48.8** | **50.1** | 43.6 | **53.8** | yes |
| energy | half2 | 45.0 | **61.0** | **61.0** | **69.6** | **77.9** | no |
| public_transport | half1 | 45.0 | **49.2** | **56.0** | **68.3** | **59.1** | no |
| public_transport | half2 | 45.0 | **67.4** | **60.1** | **64.6** | **47.3** | no |
| vehicle_fuel | half1 | 45.0 | **94.8** | **94.8** | **65.3** | **58.9** | no |
| vehicle_fuel | half2 | 45.0 | **78.5** | **78.5** | **58.0** | **61.0** | no |
| communications | half1 | 45.0 | **108.7** | **83.8** | **61.1** | **53.3** | yes |
| communications | half2 | 45.0 | **75.5** | 34.8 | 36.7 | 23.0 | yes |
| leisure | half1 | 45.0 | 44.2 | 41.7 | **46.0** | **49.0** | no |
| leisure | half2 | 45.0 | **69.0** | **69.0** | **59.9** | **59.6** | no |

Rejected on the other half: P's formula in 12 of 16 runs, the distance-selected formula in 11, the spline in 11, x2 in 12. The statistic of x2 is below that of the spline in 8 runs and above it in 8. In the 3 runs where LM2 rejects on the fitting half, x2 is rejected on the other half in 2 and the spline in 1.

## 7. What is not comparable to the simulations

- **Sample size.** The rule was tested at n of 500 to 2,000; here n is 15,920 to 32,007. A test at a fixed level rejects any misfit of the control-function form once n is large enough: read LM2/n and the distance of x2 from the spline beside the p-value.
- **Clustering.** The households are sampled in primary sampling units and LM2 treats them as independent; the level of the rule is therefore not a size here. The clustered Wald test is shown for that reason and is not the rule.
- **Heteroskedasticity.** LM2 uses the homoskedastic variance on purpose (in the simulations a variance depending on the instruments is what breaks the condition). A budget share has a variance that depends on expenditure and household size whether or not the condition holds; the heteroskedasticity-robust Wald test shows how much of LM2 survives.
- **An exogenous regressor.** The simulations have none. The products are formed with the residual of per-capita expenditure only (the adaptation above); the second instrument column is the exogenous regressor itself and is discrete (household size).
- **No truth.** In the simulations x2 is compared with the law. Here nothing says which of the spline and x2 is closer; the hold-out statistic tests the moment conditions of each on the other half and the half-sample gaps measure stability, neither measures distance from the Engel curve.
- **Inference after the pre-test** is not addressed, as in the simulations.

