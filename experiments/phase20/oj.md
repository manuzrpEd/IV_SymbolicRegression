# Phase 20: orange juice with a covariance that allows dependence across weeks (not pre-specified)

Written by `experiments/phase20_oj.py`, whose docstring states the estimators. 11 products × the controls "promo" and "cross"; K = 6; the candidates of the method (plain front and templates) of the saved runs, rescored under each covariance of the moments. HAC: the Bartlett-kernel estimator over the week sums of the moment contributions, 4, 8 and 13 lags.

Units run: 110 of 110.

Reproduction: under week clustering the selected form equals the saved one of `phase12/apps_oj.jsonl` in 22 of 22 runs and the verdict in 22.

## Selection and report by covariance

### BIC term with ln n (the method)

| Covariance | Runs | Concordant | Discordant | Rejected | Median number of other candidates not rejected (of the median number checked) | Same selected form as under week clustering | Constant elasticity rejected | Semi-log rejected |
|---|---|---|---|---|---|---|---|---|
| independent store-weeks | 22 | 3 | 1 | 18 | 0 (of 18) | 2 of 22 | 20 | 20 |
| clusters = weeks | 22 | 0 | 21 | 1 | 17 (of 18) | 22 of 22 | 1 | 0 |
| Bartlett, 4 lags | 22 | 0 | 21 | 1 | 17 (of 18) | 20 of 22 | 0 | 0 |
| Bartlett, 8 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 20 of 22 | 0 | 0 |
| Bartlett, 13 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 19 of 22 | 0 | 0 |

### BIC term with ln(number of weeks)

| Covariance | Runs | Concordant | Discordant | Rejected | Median number of other candidates not rejected (of the median number checked) | Same selected form as under week clustering | Constant elasticity rejected | Semi-log rejected |
|---|---|---|---|---|---|---|---|---|
| independent store-weeks | 22 | 4 | 1 | 17 | 0 (of 18) | 2 of 22 | 20 | 20 |
| clusters = weeks | 22 | 0 | 21 | 1 | 17 (of 18) | 22 of 22 | 1 | 0 |
| Bartlett, 4 lags | 22 | 0 | 21 | 1 | 17 (of 18) | 20 of 22 | 0 | 0 |
| Bartlett, 8 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 19 of 22 | 0 | 0 |
| Bartlett, 13 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 18 of 22 | 0 | 0 |

Runs in which the two BIC conventions select different forms: independent store-weeks 4 of 22; clusters = weeks 2 of 22; Bartlett, 4 lags 4 of 22; Bartlett, 8 lags 5 of 22; Bartlett, 13 lags 3 of 22.

## Per run (BIC term with ln n)

| Product | Controls | Covariance | Selected | J | S (critical) | Verdict | Others not rejected | Farthest (sd) | Elasticity at the median price | S: constant elasticity | S: semi-log |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Tropicana Premium 64 oz | promo | indep | `Max(0.681 - 0.188*x0, 3.98 - x0)` | 10.0 | 26.7 (12.6) | rejected | 2 of 18 | 0.05 | -0.88 | 129.9 (rejected) | 201.5 (rejected) |
| Tropicana Premium 64 oz | promo | week | `Max(-0.317, 4.07 - x0)` | 2.9 | 2.1 (12.6) | discordant | 11 of 18 | 0.79 | 0.00 | 3.9 | 5.0 |
| Tropicana Premium 64 oz | promo | hac4 | `Max(-0.29, 4.03 - x0)` | 1.6 | 1.5 (12.6) | discordant | 18 of 18 | 0.94 | 0.00 | 2.8 | 3.5 |
| Tropicana Premium 64 oz | promo | hac8 | `Max(-0.285, 4.02 - x0)` | 1.4 | 1.7 (12.6) | discordant | 18 of 18 | 0.95 | 0.00 | 2.5 | 3.2 |
| Tropicana Premium 64 oz | promo | hac13 | `Max(-0.271, 4.01 - x0)` | 1.6 | 2.1 (12.6) | discordant | 18 of 18 | 0.95 | 0.00 | 2.5 | 3.1 |
| Tropicana Premium 96 oz | promo | indep | `1.57 - log(x0)` | 98.0 | 173.2 (12.6) | rejected | 0 of 18 | 0.00 | -1.00 | 159.5 (rejected) | 155.4 (rejected) |
| Tropicana Premium 96 oz | promo | week | `1.58 - log(x0)` | 4.0 | 5.0 (12.6) | discordant | 17 of 18 | 0.96 | -1.00 | 4.3 | 4.2 |
| Tropicana Premium 96 oz | promo | hac4 | `1.58 - log(x0)` | 3.6 | 3.9 (12.6) | discordant | 17 of 18 | 0.93 | -1.00 | 3.6 | 3.5 |
| Tropicana Premium 96 oz | promo | hac8 | `1.58 - log(x0)` | 3.5 | 3.3 (12.6) | discordant | 17 of 18 | 0.93 | -1.00 | 3.3 | 3.2 |
| Tropicana Premium 96 oz | promo | hac13 | `1.59 - log(x0)` | 3.1 | 2.8 (12.6) | discordant | 17 of 18 | 1.23 | -1.00 | 2.8 | 2.7 |
| Florida's Natural 64 oz | promo | indep | `-0.0273/(x0 - 2.41)` | 37.7 | 43.5 (12.6) | rejected | 0 of 18 | 0.00 | 0.03 | 66.5 (rejected) | 66.2 (rejected) |
| Florida's Natural 64 oz | promo | week | `0.000600` | 3.3 | 2.9 (12.6) | discordant | 17 of 18 | 2.70 | 0.00 | 2.5 | 2.6 |
| Florida's Natural 64 oz | promo | hac4 | `0.0352` | 3.8 | 2.6 (12.6) | discordant | 18 of 18 | 5.88 | 0.00 | 2.8 | 2.5 |
| Florida's Natural 64 oz | promo | hac8 | `0.0475` | 3.6 | 2.7 (12.6) | discordant | 18 of 18 | 6.18 | 0.00 | 2.7 | 2.5 |
| Florida's Natural 64 oz | promo | hac13 | `0.0642` | 3.8 | 2.6 (12.6) | discordant | 18 of 18 | 6.26 | 0.00 | 2.5 | 2.5 |
| Tropicana 64 oz | promo | indep | `-0.0515*x0/(x0 - 2.36)` | 22.4 | 87.7 (12.6) | rejected | 0 of 18 | 0.00 | 0.26 | 250.3 (rejected) | 276.3 (rejected) |
| Tropicana 64 oz | promo | week | `3.5 - x0` | 6.8 | 9.4 (12.6) | discordant | 17 of 18 | 0.92 | -3.67 | 5.2 | 6.7 |
| Tropicana 64 oz | promo | hac4 | `3.57 - x0` | 7.6 | 7.7 (12.6) | discordant | 17 of 18 | 0.95 | -3.67 | 5.0 | 4.3 |
| Tropicana 64 oz | promo | hac8 | `3.59 - x0` | 6.5 | 5.4 (12.6) | discordant | 17 of 18 | 1.05 | -3.67 | 3.7 | 5.0 |
| Tropicana 64 oz | promo | hac13 | `3.61 - x0` | 5.6 | 3.9 (12.6) | discordant | 17 of 18 | 0.92 | -3.67 | 2.9 | 3.6 |
| Minute Maid 64 oz | promo | indep | `2.8 - 2.27*log(x0)` | 11.5 | 26.7 (12.6) | rejected | 0 of 17 | 0.00 | -2.27 | 26.7 (rejected) | 38.4 (rejected) |
| Minute Maid 64 oz | promo | week | `3.51 - x0` | 3.9 | 4.6 (12.6) | discordant | 16 of 17 | 0.91 | -3.39 | 0.6 | 1.4 |
| Minute Maid 64 oz | promo | hac4 | `3.54 - x0` | 6.1 | 3.9 (12.6) | discordant | 17 of 17 | 0.91 | -3.39 | 0.4 | 1.4 |
| Minute Maid 64 oz | promo | hac8 | `3.55 - x0` | 8.5 | 3.2 (12.6) | discordant | 17 of 17 | 1.20 | -3.39 | 0.4 | 1.3 |
| Minute Maid 64 oz | promo | hac13 | `3.56 - x0` | 10.0 | 2.9 (12.6) | discordant | 17 of 17 | 0.93 | -3.39 | 0.4 | 1.3 |
| Minute Maid 96 oz | promo | indep | `0.365*x0**2 - 3.48*x0 + 8.07` | 35.7 | 40.2 (12.6) | rejected | 0 of 18 | 0.00 | -1.95 | 91.6 (rejected) | 100.5 (rejected) |
| Minute Maid 96 oz | promo | week | `1.58 - 0.378*x0` | 2.2 | 3.4 (12.6) | discordant | 9 of 16 | 1.03 | -1.56 | 3.1 | 3.4 |
| Minute Maid 96 oz | promo | hac4 | `1.4 - log(x0)` | 8.5 | 4.9 (12.6) | discordant | 17 of 17 | 1.13 | -1.00 | 2.8 | 2.8 |
| Minute Maid 96 oz | promo | hac8 | `1.4 - log(x0)` | 11.1 | 4.5 (12.6) | discordant | 17 of 17 | 1.49 | -1.00 | 3.9 | 3.8 |
| Minute Maid 96 oz | promo | hac13 | `1.51 - 0.36*x0` | 3.4 | 3.8 (12.6) | discordant | 16 of 16 | 0.99 | -1.49 | 3.8 | 3.3 |
| Citrus Hill 64 oz | promo | indep | `0.576*x0**2 - 4.3*x0 + 7.85` | 58.8 | 56.9 (12.6) | rejected | 0 of 18 | 0.00 | 0.02 | 140.5 (rejected) | 135.6 (rejected) |
| Citrus Hill 64 oz | promo | week | `4.47/x0**4.46` | 4.5 | 2.6 (12.6) | discordant | 15 of 17 | 2.72 | -0.06 | 16.6 (rejected) | 2.7 |
| Citrus Hill 64 oz | promo | hac4 | `3.74/x0**3.71` | 4.6 | 19.9 (12.6) | rejected | 16 of 17 | 5.28 | -0.10 | 7.2 | 2.2 |
| Citrus Hill 64 oz | promo | hac8 | `3.53/x0**3.2` | 5.6 | 2.4 (12.6) | discordant | 17 of 17 | 5.39 | -0.17 | 6.1 | 2.1 |
| Citrus Hill 64 oz | promo | hac13 | `3.46/x0**3.01` | 5.7 | 2.4 (12.6) | discordant | 17 of 17 | 5.59 | -0.20 | 2.1 | 2.1 |
| Tree Fresh 64 oz | promo | indep | `0.982*x0**2 - 6.34*x0 + 10.0` | 137.0 | 136.7 (12.6) | rejected | 0 of 21 | 0.00 | 1.29 | 273.1 (rejected) | 269.2 (rejected) |
| Tree Fresh 64 oz | promo | week | `0.96*x0**2 - 6.26*x0 + 10.0` | 6.9 | 4.5 (12.6) | discordant | 4 of 21 | 0.57 | 1.08 | 4.8 | 4.7 |
| Tree Fresh 64 oz | promo | hac4 | `0.0653/(x0 - 1.42)` | 14.6 | 7.9 (12.6) | discordant | 15 of 20 | 0.48 | -0.06 | 8.0 | 3.1 |
| Tree Fresh 64 oz | promo | hac8 | `0.107/(x0 - 1.42)` | 14.2 | 5.9 (12.6) | discordant | 18 of 20 | 0.44 | -0.09 | 5.1 | 5.4 |
| Tree Fresh 64 oz | promo | hac13 | `0.141/(x0 - 1.41)` | 13.1 | 4.9 (12.6) | discordant | 18 of 20 | 0.44 | -0.12 | 3.9 | 4.1 |
| Florida Gold 64 oz | promo | indep | `-0.0263/(x0 - 1.55)` | 16.2 | 445.6 (12.6) | rejected | 0 of 16 | 0.00 | 0.03 | 347.9 (rejected) | 323.4 (rejected) |
| Florida Gold 64 oz | promo | week | `-0.0160` | 1.8 | 11.7 (12.6) | discordant | 12 of 16 | 4.82 | 0.00 | 11.2 | 11.0 |
| Florida Gold 64 oz | promo | hac4 | `-0.0334` | 1.4 | 5.3 (12.6) | discordant | 16 of 16 | 6.15 | 0.00 | 5.0 | 4.8 |
| Florida Gold 64 oz | promo | hac8 | `-0.0555` | 1.7 | 4.5 (12.6) | discordant | 16 of 16 | 6.28 | 0.00 | 3.9 | 3.7 |
| Florida Gold 64 oz | promo | hac13 | `-0.164` | 2.1 | 4.1 (12.6) | discordant | 16 of 16 | 6.96 | 0.00 | 3.5 | 3.3 |
| Dominick's 64 oz | promo | indep | `3.43 - 1.26*x0` | 300.4 | 297.2 (12.6) | rejected | 0 of 15 | 0.00 | -3.14 | 326.2 (rejected) | 296.8 (rejected) |
| Dominick's 64 oz | promo | week | `2.7 - x0` | 8.8 | 7.2 (12.6) | discordant | 10 of 16 | 0.75 | -2.48 | 7.3 | 7.0 |
| Dominick's 64 oz | promo | hac4 | `2.73 - x0` | 8.0 | 5.3 (12.6) | discordant | 16 of 16 | 1.56 | -2.48 | 5.5 | 5.2 |
| Dominick's 64 oz | promo | hac8 | `2.72 - x0` | 7.8 | 4.7 (12.6) | discordant | 16 of 16 | 1.70 | -2.48 | 4.8 | 4.7 |
| Dominick's 64 oz | promo | hac13 | `2.74 - x0` | 8.1 | 4.4 (12.6) | discordant | 16 of 16 | 1.96 | -2.48 | 4.5 | 4.3 |
| Dominick's 128 oz | promo | indep | `1.35 - 1.3*log(x0)` | 22.3 | 19.3 (12.6) | rejected | 4 of 16 | 0.20 | -1.30 | 19.3 (rejected) | 34.5 (rejected) |
| Dominick's 128 oz | promo | week | `log(2.79172936312092/x0)` | 4.3 | 3.4 (12.6) | discordant | 8 of 16 | 0.46 | -1.00 | 0.7 | 1.1 |
| Dominick's 128 oz | promo | hac4 | `log(2.79568118794018/x0)` | 3.5 | 2.8 (12.6) | discordant | 16 of 16 | 1.31 | -1.00 | 0.6 | 1.0 |
| Dominick's 128 oz | promo | hac8 | `log(2.78448457812149/x0)` | 4.9 | 3.5 (12.6) | discordant | 16 of 16 | 1.11 | -1.00 | 0.7 | 1.2 |
| Dominick's 128 oz | promo | hac13 | `log(2.77404775016534/x0)` | 6.8 | 3.5 (12.6) | discordant | 16 of 16 | 0.95 | -1.00 | 1.3 | 1.9 |
| Tropicana Premium 64 oz | cross | indep | `4.43 - 2.99*log(x0)` | 23.8 | 24.7 (12.6) | rejected | 1 of 17 | 0.13 | -2.99 | 24.7 (rejected) | 24.6 (rejected) |
| Tropicana Premium 64 oz | cross | week | `4.5 - x0` | 5.0 | 2.7 (12.6) | discordant | 13 of 17 | 0.96 | -4.67 | 0.8 | 2.7 |
| Tropicana Premium 64 oz | cross | hac4 | `4.49 - x0` | 4.1 | 1.5 (12.6) | discordant | 17 of 17 | 0.92 | -4.67 | 0.8 | 1.4 |
| Tropicana Premium 64 oz | cross | hac8 | `4.49 - x0` | 3.7 | 1.2 (12.6) | discordant | 17 of 17 | 0.92 | -4.67 | 0.8 | 1.1 |
| Tropicana Premium 64 oz | cross | hac13 | `4.5 - x0` | 3.6 | 1.0 (12.6) | discordant | 17 of 17 | 0.94 | -4.67 | 0.7 | 1.0 |
| Tropicana Premium 96 oz | cross | indep | `-1.84 + 8.82/x0` | 29.8 | 77.5 (12.6) | rejected | 0 of 18 | 0.00 | -1.78 | 98.2 (rejected) | 113.8 (rejected) |
| Tropicana Premium 96 oz | cross | week | `0` | 6.3 | 3.7 (12.6) | discordant | 18 of 18 | 16.51 | 0.00 | 3.6 | 3.5 |
| Tropicana Premium 96 oz | cross | hac4 | `0` | 7.2 | 3.4 (12.6) | discordant | 18 of 18 | 14.49 | 0.00 | 2.9 | 2.9 |
| Tropicana Premium 96 oz | cross | hac8 | `0` | 7.4 | 3.1 (12.6) | discordant | 18 of 18 | 15.48 | 0.00 | 2.3 | 2.3 |
| Tropicana Premium 96 oz | cross | hac13 | `log(4.85694886269649/x0)` | 2.9 | 2.8 (12.6) | discordant | 18 of 18 | 4.56 | -1.00 | 1.9 | 1.9 |
| Florida's Natural 64 oz | cross | indep | `(4.65 - x0)*Max(3.5 - x0, x0 - 3.75)` | 4.1 | 6.8 (12.6) | concordant | 1 of 17 | 0.07 | -2.85 | 53.8 (rejected) | 53.8 (rejected) |
| Florida's Natural 64 oz | cross | week | `1.48E-16` | 4.2 | 2.6 (12.6) | discordant | 17 of 17 | 5.21 | 0.00 | 1.5 | 1.7 |
| Florida's Natural 64 oz | cross | hac4 | `2.97E-16` | 4.6 | 2.7 (12.6) | discordant | 17 of 17 | 5.16 | 0.00 | 0.9 | 1.1 |
| Florida's Natural 64 oz | cross | hac8 | `1.48E-16` | 4.9 | 2.7 (12.6) | discordant | 17 of 17 | 5.12 | 0.00 | 0.8 | 0.9 |
| Florida's Natural 64 oz | cross | hac13 | `2.97E-16` | 6.2 | 2.8 (12.6) | discordant | 17 of 17 | 5.09 | 0.00 | 0.8 | 0.9 |
| Tropicana 64 oz | cross | indep | `0.00514/(-0.0268 + exp(-1.35421617892875*x0))` | 10.1 | 352.3 (12.6) | rejected | 0 of 17 | 0.00 | 0.45 | 67.8 (rejected) | 89.3 (rejected) |
| Tropicana 64 oz | cross | week | `3.54 - x0` | 2.6 | 2.5 (12.6) | discordant | 17 of 17 | 0.92 | -3.67 | 1.6 | 1.8 |
| Tropicana 64 oz | cross | hac4 | `3.58 - x0` | 2.4 | 2.0 (12.6) | discordant | 17 of 17 | 0.92 | -3.67 | 1.6 | 1.7 |
| Tropicana 64 oz | cross | hac8 | `3.61 - x0` | 2.2 | 1.6 (12.6) | discordant | 17 of 17 | 0.94 | -3.67 | 1.4 | 1.5 |
| Tropicana 64 oz | cross | hac13 | `3.63 - x0` | 2.1 | 1.4 (12.6) | discordant | 17 of 17 | 1.00 | -3.67 | 1.3 | 1.3 |
| Minute Maid 64 oz | cross | indep | `2.99 - 0.854*x0` | 1.5 | 1.7 (12.6) | concordant | 9 of 19 | 0.15 | -2.90 | 8.3 | 1.7 |
| Minute Maid 64 oz | cross | week | `3.5 - x0` | 0.3 | 0.4 (12.6) | discordant | 19 of 19 | 0.93 | -3.39 | 0.2 | 0.1 |
| Minute Maid 64 oz | cross | hac4 | `3.5 - x0` | 0.3 | 0.3 (12.6) | discordant | 19 of 19 | 0.96 | -3.39 | 0.2 | 0.1 |
| Minute Maid 64 oz | cross | hac8 | `3.49 - x0` | 0.3 | 0.3 (12.6) | discordant | 19 of 19 | 1.22 | -3.39 | 0.2 | 0.1 |
| Minute Maid 64 oz | cross | hac13 | `3.49 - x0` | 0.4 | 0.5 (12.6) | discordant | 19 of 19 | 0.94 | -3.39 | 0.2 | 0.1 |
| Minute Maid 96 oz | cross | indep | `2.02 - 0.481*x0` | 6.0 | 9.9 (12.6) | discordant | 9 of 19 | 0.27 | -1.98 | 12.9 (rejected) | 9.9 |
| Minute Maid 96 oz | cross | week | `1.43 - log(x0)` | 6.2 | 4.0 (12.6) | discordant | 20 of 20 | 1.08 | -1.00 | 0.7 | 0.6 |
| Minute Maid 96 oz | cross | hac4 | `1.44 - log(x0)` | 5.0 | 2.6 (12.6) | discordant | 20 of 20 | 1.10 | -1.00 | 0.9 | 0.8 |
| Minute Maid 96 oz | cross | hac8 | `1.46 - log(x0)` | 6.0 | 2.7 (12.6) | discordant | 20 of 20 | 1.11 | -1.00 | 1.7 | 1.6 |
| Minute Maid 96 oz | cross | hac13 | `1.48 - log(x0)` | 8.0 | 2.8 (12.6) | discordant | 20 of 20 | 1.10 | -1.00 | 1.8 | 1.8 |
| Citrus Hill 64 oz | cross | indep | `-2.46 + 8.67/x0` | 41.9 | 128.8 (12.6) | rejected | 0 of 17 | 0.00 | -2.32 | 136.9 (rejected) | 137.8 (rejected) |
| Citrus Hill 64 oz | cross | week | `3.6 - x0` | 6.5 | 20.9 (12.6) | rejected | 17 of 17 | 0.87 | -3.73 | 3.3 | 2.4 |
| Citrus Hill 64 oz | cross | hac4 | `3.62 - x0` | 6.2 | 10.7 (12.6) | discordant | 16 of 17 | 0.90 | -3.73 | 1.4 | 2.2 |
| Citrus Hill 64 oz | cross | hac8 | `3.64 - x0` | 6.2 | 7.4 (12.6) | discordant | 17 of 17 | 0.95 | -3.73 | 1.1 | 2.1 |
| Citrus Hill 64 oz | cross | hac13 | `3.67 - x0` | 6.5 | 5.5 (12.6) | discordant | 17 of 17 | 0.94 | -3.73 | 0.9 | 1.8 |
| Tree Fresh 64 oz | cross | indep | `-0.0677/(x0 - 1.55)` | 25.6 | 44.3 (12.6) | rejected | 0 of 21 | 0.00 | 0.07 | 314.5 (rejected) | 250.3 (rejected) |
| Tree Fresh 64 oz | cross | week | `3.46 - x0` | 9.0 | 11.1 (12.6) | discordant | 20 of 21 | 1.00 | -3.42 | 9.5 | 9.5 |
| Tree Fresh 64 oz | cross | hac4 | `3.44 - x0` | 8.9 | 5.9 (12.6) | discordant | 21 of 21 | 1.03 | -3.42 | 3.9 | 3.7 |
| Tree Fresh 64 oz | cross | hac8 | `3.45 - x0` | 10.0 | 4.5 (12.6) | discordant | 21 of 21 | 0.98 | -3.42 | 3.1 | 2.7 |
| Tree Fresh 64 oz | cross | hac13 | `3.45 - x0` | 10.0 | 4.0 (12.6) | discordant | 21 of 21 | 1.04 | -3.42 | 3.8 | 3.9 |
| Florida Gold 64 oz | cross | indep | `4.95 - 1.53*x0` | 6.9 | 20.1 (12.6) | rejected | 2 of 18 | 0.52 | -4.76 | 72.3 (rejected) | 18.7 (rejected) |
| Florida Gold 64 oz | cross | week | `-0.0729` | 4.8 | 8.0 (12.6) | discordant | 18 of 18 | 12.26 | 0.00 | 6.2 | 5.4 |
| Florida Gold 64 oz | cross | hac4 | `-0.0824` | 4.5 | 4.5 (12.6) | discordant | 18 of 18 | 17.53 | 0.00 | 3.9 | 3.5 |
| Florida Gold 64 oz | cross | hac8 | `-0.0941` | 4.5 | 3.7 (12.6) | discordant | 18 of 18 | 16.86 | 0.00 | 3.4 | 3.1 |
| Florida Gold 64 oz | cross | hac13 | `-0.120` | 5.2 | 3.4 (12.6) | discordant | 18 of 18 | 13.53 | 0.00 | 3.1 | 2.9 |
| Dominick's 64 oz | cross | indep | `4.94 - 5.0*Max(0.701, log(x0))` | 34.0 | 59.5 (12.6) | rejected | 0 of 19 | 0.00 | -5.00 | 129.3 (rejected) | 105.7 (rejected) |
| Dominick's 64 oz | cross | week | `2.69 - x0` | 4.0 | 4.3 (12.6) | discordant | 18 of 19 | 1.02 | -2.48 | 3.4 | 3.1 |
| Dominick's 64 oz | cross | hac4 | `2.72 - x0` | 3.7 | 3.7 (12.6) | discordant | 18 of 19 | 1.04 | -2.48 | 2.8 | 2.6 |
| Dominick's 64 oz | cross | hac8 | `2.74 - x0` | 5.0 | 3.5 (12.6) | discordant | 19 of 19 | 1.06 | -2.48 | 2.8 | 2.7 |
| Dominick's 64 oz | cross | hac13 | `2.79 - x0` | 8.5 | 3.4 (12.6) | discordant | 19 of 19 | 1.28 | -2.48 | 3.0 | 3.1 |
| Dominick's 128 oz | cross | indep | `1.69 - 1.63*log(x0)` | 17.1 | 12.1 (12.6) | concordant | 4 of 20 | 0.05 | -1.63 | 12.0 | 17.6 (rejected) |
| Dominick's 128 oz | cross | week | `1.03 - log(x0)` | 5.2 | 2.6 (12.6) | discordant | 20 of 20 | 1.35 | -1.00 | 0.8 | 1.0 |
| Dominick's 128 oz | cross | hac4 | `1.02 - log(x0)` | 5.8 | 2.1 (12.6) | discordant | 20 of 20 | 1.31 | -1.00 | 0.5 | 0.7 |
| Dominick's 128 oz | cross | hac8 | `1.0 - log(x0)` | 8.1 | 2.5 (12.6) | discordant | 20 of 20 | 0.97 | -1.00 | 0.6 | 0.8 |
| Dominick's 128 oz | cross | hac13 | `1.58 - 0.557*x0` | 2.0 | 1.0 (12.6) | discordant | 19 of 19 | 0.92 | -1.56 | 0.6 | 1.0 |

## Audit: J against S, and the rejections minimized again

J and S use the same covariance estimator (one criterion object per unit) and are different statistics: J is evaluated at the constants of the selection step with the pilot weight (the variance of the moments at the residuals of the cross-validated sieve 2SLS fit, one weight for every candidate); S is the minimum over the constants of the statistic whose variance is evaluated at the formula's own residuals, with the report's guards (fitted values within 3 max|y|; residuals winsorized inside the variance), searched from three starts. For every unit in which a selection is reported as rejected, the table gives both, the statistic with the formula's own residuals at the constants of the selection step (without and with the guards), and S minimized again from 24 more starts with the same guards. "sd": the standard deviation of the sieve residuals that the pilot weight uses, over that of the outcome.

Units audited: 20 of 20.

| Product | Controls | Covariance | BIC term | Selected | sd | J (pilot weight) | Own residuals, same constants: no guards | with guards | S of the report | reproduced | a constant at the bound | S from more starts | Verdict of the report | after the audit |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Tropicana Premium 64 oz | promo | indep | ln n, ln weeks | `Max(0.681 - 0.188*x0, 3.98 - x0)` | 0.65 | 10.0 | 27.2 | 27.3 | 26.7 | yes | no | 26.7 | rejected | rejected |
| Tropicana Premium 96 oz | promo | indep | ln n | `1.57 - log(x0)` | 0.91 | 98.0 | 173.0 | 173.4 | 173.2 | yes | no | 173.2 | rejected | rejected |
| Tropicana Premium 96 oz | promo | indep | ln weeks | `-0.949 + 4.54/x0` | 0.91 | 89.3 | 164.6 | 165.0 | 163.9 | yes | no | 163.9 | rejected | rejected |
| Florida's Natural 64 oz | promo | indep | ln n | `-0.0273/(x0 - 2.41)` | 0.98 | 37.7 | 35.5 | inf | 43.5 | yes | no | 43.5 | rejected | rejected |
| Florida's Natural 64 oz | promo | indep | ln weeks | `(4.89 - x0)*Max(3.23 - x0, x0 - 4.24)` | 0.98 | 22.0 | 23.8 | 23.9 | 23.7 | yes | no | 23.7 | rejected | rejected |
| Tropicana 64 oz | promo | indep | ln n, ln weeks | `-0.0515*x0/(x0 - 2.36)` | 0.87 | 22.4 | 12.7 | inf | 87.7 | yes | no | 76.0 | rejected | rejected |
| Minute Maid 64 oz | promo | indep | ln n, ln weeks | `2.8 - 2.27*log(x0)` | 0.84 | 11.5 | 27.4 | 27.4 | 26.7 | yes | no | 26.7 | rejected | rejected |
| Minute Maid 96 oz | promo | indep | ln n, ln weeks | `0.365*x0**2 - 3.48*x0 + 8.07` | 1.02 | 35.7 | 45.7 | 45.7 | 40.2 | yes | yes | 40.2 | rejected | rejected |
| Citrus Hill 64 oz | promo | indep | ln n, ln weeks | `0.576*x0**2 - 4.3*x0 + 7.85` | 0.88 | 58.8 | 58.3 | 58.4 | 56.9 | yes | no | 56.9 | rejected | rejected |
| Citrus Hill 64 oz | promo | hac4 | ln n, ln weeks | `3.74/x0**3.71` | 0.88 | 4.6 | 10.3 | 20.2 | 19.9 | yes | yes | 2.3 | rejected | discordant |
| Tree Fresh 64 oz | promo | indep | ln n, ln weeks | `0.982*x0**2 - 6.34*x0 + 10.0` | 1.14 | 137.0 | 157.4 | 159.2 | 136.7 | yes | yes | 136.7 | rejected | rejected |
| Florida Gold 64 oz | promo | indep | ln n, ln weeks | `-0.0263/(x0 - 1.55)` | 3.82 | 16.2 | 459.2 | 460.5 | 445.6 | yes | no | 417.0 | rejected | rejected |
| Dominick's 64 oz | promo | indep | ln n, ln weeks | `3.43 - 1.26*x0` | 0.77 | 300.4 | 297.0 | 297.4 | 297.2 | yes | no | 297.2 | rejected | rejected |
| Dominick's 128 oz | promo | indep | ln n | `1.35 - 1.3*log(x0)` | 0.86 | 22.3 | 19.4 | 19.4 | 19.3 | yes | no | 19.3 | rejected | rejected |
| Tropicana Premium 64 oz | cross | indep | ln n, ln weeks | `4.43 - 2.99*log(x0)` | 0.67 | 23.8 | 24.8 | 24.8 | 24.7 | yes | no | 24.7 | rejected | rejected |
| Tropicana Premium 96 oz | cross | indep | ln n, ln weeks | `-1.84 + 8.82/x0` | 0.89 | 29.8 | 90.3 | 90.4 | 77.5 | yes | yes | 77.5 | rejected | rejected |
| Tropicana 64 oz | cross | indep | ln n, ln weeks | `0.00514/(-0.0268 + exp(-1.35421617892875*x0))` | 0.78 | 10.1 | 4.3 | inf | 352.3 | yes | no | 229.6 | rejected | rejected |
| Citrus Hill 64 oz | cross | indep | ln n | `-2.46 + 8.67/x0` | 1.26 | 41.9 | 142.9 | 143.2 | 128.8 | yes | no | 128.8 | rejected | rejected |
| Citrus Hill 64 oz | cross | indep | ln weeks | `0.869*Max(-0.123, 6.31 - 2.0*x0)` | 1.26 | 32.8 | 97.2 | 97.4 | 92.8 | yes | no | 92.8 | rejected | rejected |
| Citrus Hill 64 oz | cross | week | ln n, ln weeks | `3.6 - x0` | 1.26 | 6.5 | 21.0 | 21.0 | 20.9 | yes | no | 20.9 | rejected | rejected |
| Tree Fresh 64 oz | cross | indep | ln n, ln weeks | `-0.0677/(x0 - 1.55)` | 1.26 | 25.6 | 31.2 | inf | 44.3 | yes | no | 44.3 | rejected | rejected |
| Florida Gold 64 oz | cross | indep | ln n, ln weeks | `4.95 - 1.53*x0` | 1.94 | 6.9 | 19.3 | 20.9 | 20.1 | yes | no | 20.1 | rejected | rejected |
| Dominick's 64 oz | cross | indep | ln n, ln weeks | `4.94 - 5.0*Max(0.701, log(x0))` | 0.99 | 34.0 | 61.8 | 62.1 | 59.5 | yes | no | 59.5 | rejected | rejected |

Counts of the verdicts after the audit (a rejection that the larger search overturns becomes the verdict that the other statistics of the report give):

| Covariance | BIC term | Rejected in the report | Still rejected after the audit | Overturned |
|---|---|---|---|---|
| independent store-weeks | ln n | 18 | 18 | 0 |
| independent store-weeks | ln weeks | 17 | 17 | 0 |
| clusters = weeks | ln n | 1 | 1 | 0 |
| clusters = weeks | ln weeks | 1 | 1 | 0 |
| Bartlett, 4 lags | ln n | 1 | 0 | 1 |
| Bartlett, 4 lags | ln weeks | 1 | 0 | 1 |
| Bartlett, 8 lags | ln n | 0 | 0 | 0 |
| Bartlett, 8 lags | ln weeks | 0 | 0 | 0 |
| Bartlett, 13 lags | ln n | 0 | 0 | 0 |
| Bartlett, 13 lags | ln weeks | 0 | 0 | 0 |

Overturned: Citrus Hill 64 oz, promo, Bartlett, 4 lags (ln n): discordant; Citrus Hill 64 oz, promo, Bartlett, 4 lags (ln weeks): discordant. In these the report's search had stopped with a constant at the bound of the cube; the verdict after the audit is the one the report gives when the selection passes and a non-rejected candidate is more than 0.2 standard deviations away.

## Domain of the selections under each covariance

`symiv.domain.check_domain` on the selection of every unit (both BIC conventions), on the central interval of prices (1st to 99th percentile), on the range of the sample and on that range extended by 10% on each side; written by `phase20_domain.py`. A violation is a pole, an invalid operation or a non-finite value.

| Covariance | Selections checked | Violation on the central interval | on the sample range | on the extended range | With an active kink |
|---|---|---|---|---|---|
| independent store-weeks | 26 | 2 | 5 | 5 | 5 |
| clusters = weeks | 24 | 0 | 0 | 0 | 1 |
| Bartlett, 4 lags | 26 | 0 | 0 | 1 | 1 |
| Bartlett, 8 lags | 27 | 0 | 1 | 2 | 1 |
| Bartlett, 13 lags | 25 | 0 | 0 | 1 | 1 |

| Run | Formula | Prices: minimum, 1st percentile, 99th percentile, maximum | Smallest interval with a violation | Violations | Store-weeks with a price below the pole / within 0.05 of it |
|---|---|---|---|---|---|
| product 3, promo, indep, ln n (rejected) | `-0.02731/(x0 - 2.408)` | 1.95, 2.95, 5.23, 5.23 | sample | denominator x0 - 2.40749589934108 is zero at 2.4075 | pole at 2.407 (inside the range of the sample): 9 below, 79 within 0.05 (of 9649), largest |fitted value| among these 21.9 |
| product 4, promo, indep, ln n (rejected) | `-0.0515*x0/(x0 - 2.358)` | 1.55, 2.33, 4.78, 4.78 | central | denominator x0 - 2.35777040552495 is zero at 2.3578 | pole at 2.358 (inside the range of the sample): 476 below, 481 within 0.05 (of 9649), largest |fitted value| among these 75.7 |
| product 8, promo, hac4, ln n (discordant) | `0.06529/(x0 - 1.419)` | 1.42, 2.33, 4.2, 4.2 | wide | denominator x0 - 1.41914669051722 is zero at 1.4191 | pole at 1.419 (outside the range of the sample): 0 below, 9 within 0.05 (of 9649), largest |fitted value| among these 23.9 |
| product 8, promo, hac8, ln n (discordant) | `0.1069/(x0 - 1.417)` | 1.42, 2.33, 4.2, 4.2 | wide | denominator x0 - 1.41685529705438 is zero at 1.4169 | pole at 1.417 (outside the range of the sample): 0 below, 9 within 0.05 (of 9649), largest |fitted value| among these 21.3 |
| product 8, promo, hac13, ln n (discordant) | `0.1412/(x0 - 1.415)` | 1.42, 2.33, 4.2, 4.2 | wide | denominator x0 - 1.41450360521938 is zero at 1.4145 | pole at 1.415 (outside the range of the sample): 0 below, 9 within 0.05 (of 9649), largest |fitted value| among these 19.2 |
| product 9, promo, indep, ln n (rejected) | `-0.02631/(x0 - 1.553)` | 1.08, 1.62, 4.81, 4.81 | sample | denominator x0 - 1.55284643415208 is zero at 1.5528 | pole at 1.553 (inside the range of the sample): 96 below, 90 within 0.05 (of 9649), largest |fitted value| among these 4.41 |
| product 4, cross, indep, ln n (rejected) | `0.005137/(-0.0268 + exp(-1.35421617892875*x0))` | 1.55, 2.33, 4.78, 4.78 | central | denominator -0.0268044928175292 + exp(-1.35421617892875*x0) is zero at 2.6725 | pole at 2.673 (inside the range of the sample): 1109 below, 544 within 0.05 (of 9649), largest |fitted value| among these 215 |
| product 8, cross, indep, ln n (rejected) | `-0.06773/(x0 - 1.549)` | 1.42, 2.33, 4.2, 4.2 | sample | denominator x0 - 1.54926192807922 is zero at 1.5493 | pole at 1.549 (inside the range of the sample): 25 below, 16 within 0.05 (of 9649), largest |fitted value| among these 28.4 |
| product 8, cross, hac8, ln weeks (discordant) | `0.04081/(x0 - 1.545)` | 1.42, 2.33, 4.2, 4.2 | sample | denominator x0 - 1.54544589768253 is zero at 1.5454 | pole at 1.545 (inside the range of the sample): 9 below, 16 within 0.05 (of 9649), largest |fitted value| among these 28.6 |

## Cross-check: moving-block bootstrap of weeks

Anderson–Rubin statistic at the constants that minimize S under week clustering, with the variance of the moments from each estimator; rejections at the 5% level (critical value 12.6) over 22 runs. At fixed constants the statistic bounds the S statistic from above.

| Form | week | hac4 | hac8 | hac13 | mbb4 | mbb8 | mbb13 | Median ratio mbb8 / hac8 | Median ratio hac8 / week |
|---|---|---|---|---|---|---|---|---|---|
| constant elasticity | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1.17 | 0.83 |
| semi-log | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.21 | 0.86 |
| selected | 1 | 0 | 0 | 0 | 1 | 2 | 2 | 1.26 | 0.86 |

## Timings

Seconds per unit, median (maximum): indep 33 (71); week 45 (73); hac4 45 (80); hac8 49 (119); hac13 51 (99). Total of the units run: 87 minutes.
