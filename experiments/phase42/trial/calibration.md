# Phase 42 (draft): the calibration to the survey

Written by `experiments/phase42.py --part calib`. Share: food_home; n = 32007; K = 36 instrument functions; first-stage R-squared of log x0 0.482; sd of log x0 0.683, of the first-stage residual 0.492; household size: quartiles [3.0, 4.0, 4.0]; median point [0.9268043333333333, 4.0]; quartiles of x0 [0.6164195833333334, 0.9268043333333333, 1.4357443333333333].

sd in units of the share. snr = sd(f0) / sd(g + e). 'nearest listed': the smallest distance, RMS / sd(f0) on 4,000 households, from the truth to a template or to one of the 40 library forms that fit it best, each fitted to the truth by least squares (0: the truth is listed).

| truth | sd f0 | sd g | sd e | snr | R2 of the truth in y | nearest listed | elasticity at the median, size effect | form |
|---|---:|---:|---:|---:|---:|---:|---|---|
| addlog | 0.1112 | 0.0409 | 0.1389 | 0.768 | 0.216 | 0.0000 | 0.494, -0.099 | `linear in 3 columns` |
| translog | 0.1143 | 0.0469 | 0.1387 | 0.781 | 0.198 | 0.0000 | 0.477, -0.102 | `linear in 6 columns` |
| quaids | 0.1129 | 0.0442 | 0.1388 | 0.775 | 0.206 | 0.0000 | 0.477, -0.102 | `linear in 4 columns` |
| pli3 | 0.1127 | 0.0427 | 0.1386 | 0.777 | 0.213 | 0.0473 | 0.448, -0.113 | `linear in 10 columns` |
| rbf | 0.1124 | 0.0426 | 0.1387 | 0.775 | 0.213 | 0.0600 | 0.449, -0.137 | `linear in 12 columns` |
| lib | 0.1120 | 0.0415 | 0.1387 | 0.773 | 0.216 | 0.0000 | 0.447, -0.102 | `0.659418725731201/(x0 + 0.335027155411714)**0.436319380372693 - 0.101912581335784*log(x1) - 0.109121112361161` |
| sr | 0.1113 | 0.0415 | 0.1386 | 0.769 | 0.217 | 0.0339 | 0.433, -0.110 | `1/(x1**0.455100980705898*(x0 + (x0 + x1 - 0.875284716082892)**(-0.337489501162279)))` |

Variant endo: sd of the control function 3 times that of the survey (0.1406 with the truth translog). Variant cfout: the same sd; the four columns of the control spline explain 0.033 of its variance.

| n | K of a draw | share of simulated shares outside [0, 1] |
|---:|---:|---:|
| 2000 | 19 | 0.0130 |
| 8000 | 26 | 0.0114 |
