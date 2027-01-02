# Phase 45: the numbers the paper quotes, from `app.jsonl`

Annual bias in percent a year [95% interval]; the difference is the linear form by 2SLS less the procedure, paired.

## Five waves (pooled:ns): n = 152174, sampling units 41554, K = 87, tuning [8, 2], rows by wave {'2016': 27844, '2018': 28257, '2020': 31671, '2022': 32007, '2024': 32395}
- forms passing in the sample: 0; the report is the spline: True; share of resamples in which no form passes: 1.000 of 199 defined
- the procedure equals the first-step spline at every entry: True; equals the richer spline: False
- check of the condition: J = 575.5 on 86 df, p = 1.72e-73
- H_iv (Linear form, 2SLS (the published method)): q25 -2.21 [-3.36, -0.96]; median -2.21 [-3.36, -0.96]; q75 -2.21 [-3.36, -0.96]
- H_ols (Linear form, least squares): q25 -2.65 [-4.21, -1.13]; median -2.65 [-4.21, -1.13]; q75 -2.65 [-4.21, -1.13]
- H_cf (Linear form, control columns): q25 -2.00 [-3.19, -0.80]; median -2.00 [-3.19, -0.80]; q75 -2.00 [-3.19, -0.80]
- Q_iv (Quadratic, 2SLS): q25 -2.21 [-3.36, -0.96]; median -2.21 [-3.36, -0.96]; q75 -2.21 [-3.36, -0.96]
- Q_cf (Quadratic, control columns): q25 -1.98 [-3.14, -0.80]; median -2.01 [-3.18, -0.80]; q75 -2.04 [-3.22, -0.82]
- TL_cf (Translog, control columns): q25 -1.94 [-3.07, -0.79]; median -2.02 [-3.17, -0.82]; q75 -2.11 [-3.28, -0.86]
- G5_u2 (Procedure): q25 -2.01 [-3.15, -0.86]; median -2.06 [-3.21, -0.88]; q75 -1.85 [-2.84, -0.80]
- cf (Spline, first step): q25 -2.01 [-3.15, -0.86]; median -2.06 [-3.21, -0.88]; q75 -1.85 [-2.84, -0.80]
- cf_u2 (Spline, richer): q25 -2.03 [-3.14, -0.86]; median -1.98 [-3.10, -0.86]; q75 -1.96 [-3.06, -0.84]
- pli (Polynomial with products, BIC): q25 -2.00 [-3.11, -0.86]; median -1.94 [-2.97, -0.83]; q75 -2.00 [-3.09, -0.86]
- lasso (Post-lasso): q25 -1.99 [-3.08, -0.85]; median -1.94 [-2.95, -0.84]; q75 -2.03 [-3.11, -0.88]
- difference H_iv - D: q25 -0.20 [-0.39, 0.02]; median -0.15 [-0.35, -0.01]; q75 -0.36 [-0.62, -0.14]
- cumulative at the median, H_iv: wave2018 -0.89 [-2.64, 1.14]; wave2020 -21.97 [-26.65, -17.58]; wave2022 -15.44 [-25.50, -6.60]; wave2024 -19.10 [-30.27, -7.91]
- cumulative at the median, G5_u2: wave2018 -0.79 [-2.40, 1.13]; wave2020 -20.31 [-24.89, -16.01]; wave2022 -13.91 [-23.37, -5.73]; wave2024 -17.70 [-28.74, -7.23]

## Five waves, with searches (pooled:s): n = 152174, sampling units 41554, K = 87, tuning [4, 2], rows by wave {'2016': 27844, '2018': 28257, '2020': 31671, '2022': 32007, '2024': 32395}
- forms passing in the sample: 0; the report is the spline: True; share of resamples in which no form passes: 1.000 of 199 defined
- the procedure equals the first-step spline at every entry: True; equals the richer spline: False
- check of the condition: J = 574.9 on 86 df, p = 2.16e-73
- H_iv (Linear form, 2SLS (the published method)): q25 -2.21 [-3.59, -1.27]; median -2.21 [-3.59, -1.27]; q75 -2.21 [-3.59, -1.27]
- H_ols (Linear form, least squares): q25 -2.65 [-4.45, -1.49]; median -2.65 [-4.45, -1.49]; q75 -2.65 [-4.45, -1.49]
- H_cf (Linear form, control columns): q25 -2.00 [-3.30, -1.10]; median -2.00 [-3.30, -1.10]; q75 -2.00 [-3.30, -1.10]
- Q_iv (Quadratic, 2SLS): q25 -2.21 [-3.61, -1.27]; median -2.21 [-3.59, -1.26]; q75 -2.21 [-3.63, -1.25]
- Q_cf (Quadratic, control columns): q25 -1.98 [-3.25, -1.09]; median -2.01 [-3.30, -1.10]; q75 -2.04 [-3.35, -1.12]
- TL_cf (Translog, control columns): q25 -1.94 [-3.18, -1.06]; median -2.02 [-3.30, -1.10]; q75 -2.11 [-3.43, -1.15]
- G5_u2 (Procedure): q25 -2.01 [-3.24, -1.13]; median -1.94 [-3.14, -1.09]; q75 -2.00 [-3.23, -1.11]
- cf (Spline, first step): q25 -2.01 [-3.24, -1.13]; median -1.94 [-3.14, -1.09]; q75 -2.00 [-3.23, -1.11]
- cf_u2 (Spline, richer): q25 -2.01 [-3.31, -1.16]; median -2.06 [-3.29, -1.14]; q75 -1.85 [-3.04, -1.04]
- pli (Polynomial with products, BIC): q25 -2.00 [-3.23, -1.12]; median -1.94 [-3.14, -1.09]; q75 -2.00 [-3.24, -1.12]
- lasso (Post-lasso): q25 -1.99 [-3.20, -1.13]; median -1.94 [-3.13, -1.09]; q75 -2.03 [-3.30, -1.13]
- difference H_iv - D: q25 -0.20 [-0.36, -0.02]; median -0.27 [-0.46, -0.07]; q75 -0.21 [-0.37, -0.01]
- cumulative at the median, H_iv: wave2018 -0.89 [-2.78, 0.90]; wave2020 -21.97 [-27.18, -18.18]; wave2022 -15.44 [-26.59, -8.00]; wave2024 -19.10 [-32.55, -10.59]
- cumulative at the median, G5_u2: wave2018 -0.74 [-2.46, 0.83]; wave2020 -19.03 [-23.96, -15.52]; wave2022 -13.07 [-22.77, -6.81]; wave2024 -16.62 [-28.04, -9.02]

## Without 2020 (no2020:ns): n = 120503, sampling units 32764, K = 84, tuning [8, 2], rows by wave {'2016': 27844, '2018': 28257, '2022': 32007, '2024': 32395}
- forms passing in the sample: 0; the report is the spline: True; share of resamples in which no form passes: 1.000 of 199 defined
- the procedure equals the first-step spline at every entry: True; equals the richer spline: False
- check of the condition: J = 467.3 on 83 df, p = 6.52e-55
- H_iv (Linear form, 2SLS (the published method)): q25 -2.35 [-3.45, -1.18]; median -2.35 [-3.45, -1.18]; q75 -2.35 [-3.45, -1.18]
- H_ols (Linear form, least squares): q25 -2.66 [-4.07, -1.00]; median -2.66 [-4.07, -1.00]; q75 -2.66 [-4.07, -1.00]
- H_cf (Linear form, control columns): q25 -2.18 [-3.18, -1.00]; median -2.18 [-3.18, -1.00]; q75 -2.18 [-3.18, -1.00]
- Q_iv (Quadratic, 2SLS): q25 -2.35 [-3.47, -1.18]; median -2.35 [-3.44, -1.17]; q75 -2.34 [-3.40, -1.15]
- Q_cf (Quadratic, control columns): q25 -2.15 [-3.12, -1.03]; median -2.19 [-3.18, -1.05]; q75 -2.23 [-3.23, -1.06]
- TL_cf (Translog, control columns): q25 -2.10 [-3.06, -1.01]; median -2.20 [-3.19, -1.06]; q75 -2.31 [-3.34, -1.11]
- G5_u2 (Procedure): q25 -2.13 [-3.12, -1.05]; median -2.23 [-3.25, -1.08]; q75 -1.96 [-2.84, -0.96]
- cf (Spline, first step): q25 -2.13 [-3.12, -1.05]; median -2.23 [-3.25, -1.08]; q75 -1.96 [-2.84, -0.96]
- cf_u2 (Spline, richer): q25 -2.14 [-3.15, -1.07]; median -2.13 [-3.09, -1.02]; q75 -2.05 [-3.13, -1.02]
- pli (Polynomial with products, BIC): q25 -2.13 [-3.13, -1.04]; median -2.07 [-3.01, -1.01]; q75 -2.15 [-3.09, -1.04]
- lasso (Post-lasso): q25 -2.11 [-3.12, -1.05]; median -2.06 [-2.99, -1.02]; q75 -2.17 [-3.09, -1.07]
- difference H_iv - D: q25 -0.22 [-0.42, -0.03]; median -0.12 [-0.31, 0.04]; q75 -0.39 [-0.61, -0.17]
- cumulative at the median, H_iv: wave2018 -0.97 [-3.13, 0.68]; wave2022 -16.49 [-24.91, -6.97]; wave2024 -20.40 [-31.13, -9.82]
- cumulative at the median, G5_u2: wave2018 -0.90 [-2.95, 0.74]; wave2022 -15.20 [-23.26, -5.88]; wave2024 -19.31 [-29.11, -8.97]

## Placebo (placebo:ns): n = 32007, sampling units 9003, K = 72, tuning [8, 2], rows by wave {'2016': 6345, '2018': 6405, '2020': 6559, '2022': 6473, '2024': 6225}
- forms passing in the sample: 0; the report is the spline: True; share of resamples in which no form passes: 1.000 of 199 defined
- the procedure equals the first-step spline at every entry: True; equals the richer spline: False
- check of the condition: J = 142.8 on 71 df, p = 9.55e-07
- H_iv (Linear form, 2SLS (the published method)): q25 -1.58 [-3.97, 0.96]; median -1.58 [-3.97, 0.96]; q75 -1.58 [-3.97, 0.96]
- H_ols (Linear form, least squares): q25 -1.57 [-4.71, 1.51]; median -1.57 [-4.71, 1.51]; q75 -1.57 [-4.71, 1.51]
- H_cf (Linear form, control columns): q25 -1.51 [-3.87, 0.87]; median -1.51 [-3.87, 0.87]; q75 -1.51 [-3.87, 0.87]
- Q_iv (Quadratic, 2SLS): q25 -1.57 [-3.92, 0.97]; median -1.58 [-4.00, 0.97]; q75 -1.59 [-4.08, 0.97]
- Q_cf (Quadratic, control columns): q25 -1.48 [-3.80, 0.81]; median -1.51 [-3.85, 0.83]; q75 -1.54 [-3.90, 0.85]
- TL_cf (Translog, control columns): q25 -1.47 [-3.79, 0.80]; median -1.54 [-3.93, 0.84]; q75 -1.63 [-4.10, 0.88]
- G5_u2 (Procedure): q25 -1.61 [-4.07, 0.74]; median -1.54 [-3.79, 0.74]; q75 -1.45 [-3.47, 0.67]
- cf (Spline, first step): q25 -1.61 [-4.07, 0.74]; median -1.54 [-3.79, 0.74]; q75 -1.45 [-3.47, 0.67]
- cf_u2 (Spline, richer): q25 -1.59 [-4.15, 0.95]; median -1.85 [-5.23, 1.15]; q75 -1.65 [-4.14, 0.83]
- pli (Polynomial with products, BIC): q25 -1.49 [-3.80, 0.75]; median -1.48 [-3.72, 0.75]; q75 -1.55 [-3.84, 0.78]
- lasso (Post-lasso): q25 -1.51 [-3.77, 0.74]; median -1.51 [-3.70, 0.73]; q75 -1.62 [-3.91, 0.75]
- difference H_iv - D: q25 0.03 [-0.33, 0.44]; median -0.04 [-0.42, 0.38]; q75 -0.13 [-0.60, 0.34]
- cumulative at the median, H_iv: wave2018 -0.32 [-4.44, 3.74]; wave2020 -4.54 [-14.22, 3.39]; wave2022 -13.94 [-36.74, 4.40]; wave2024 -13.34 [-36.54, 7.41]
- cumulative at the median, G5_u2: wave2018 -0.58 [-4.56, 3.47]; wave2020 -4.21 [-13.14, 2.74]; wave2022 -13.44 [-35.21, 2.89]; wave2024 -13.00 [-34.63, 5.76]

## Each wave alone
- 2016: n = 27844, units 7117, K = 65; linear form: lack of fit u2 185.5 on 15 df, p = 1.85e-31; J 237.6 on 64 df, p = 8.55e-22; check 158.2 on 64 df, p = 6.02e-10; forms passing 0
- 2018: n = 28257, units 7382, K = 66; linear form: lack of fit u2 141.0 on 15 df, p = 1.48e-22; J 209.0 on 65 df, p = 5.08e-17; check 127.2 on 65 df, p = 6.49e-06; forms passing 0
- 2020: n = 31671, units 8790, K = 68; linear form: lack of fit u2 68.7 on 15 df, p = 7.65e-09; J 228.7 on 67 df, p = 1.55e-19; check 163.6 on 67 df, p = 4.68e-10; forms passing 0
- 2022: n = 32007, units 9003, K = 67; linear form: lack of fit u2 106.8 on 19 df, p = 3.14e-14; J 220.4 on 66 df, p = 1.64e-18; check 141.9 on 66 df, p = 1.75e-07; forms passing 0
- 2024: n = 32395, units 9262, K = 67; linear form: lack of fit u2 144.7 on 19 df, p = 2.26e-21; J 232.8 on 66 df, p = 1.91e-20; check 160.6 on 66 df, p = 7.42e-10; forms passing 0
