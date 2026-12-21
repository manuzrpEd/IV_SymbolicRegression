# ENIGH: distance between formula and spline, and the constants of food away from home (post hoc)

Written by `experiments/phase36_enigh_distance.py`, after the results had been read.

## Distance over the interior households, points of the budget

| share | same formula | centred | centred (record) | uncentred | mean difference | sd of the spline | centred / sd | record |
|---|---|---|---|---|---|---|---|---|
| food_home | True | 0.374 | 0.374 | 0.376 | 0.034 | 9.023 | 0.041 | 0.041 |
| food_away | True | 0.262 | 0.262 | 0.262 | -0.036 | 2.371 | 0.111 | 0.111 |
| clothing | True | 0.165 | 0.165 | 0.165 | -0.028 | 0.555 | 0.297 | 0.297 |
| energy | True | 0.075 | 0.075 | 0.075 | -0.016 | 0.439 | 0.171 | 0.171 |
| public_transport | True | 0.219 | 0.219 | 0.219 | 0.007 | 1.309 | 0.167 | 0.167 |
| vehicle_fuel | True | 0.278 | 0.278 | 0.278 | -0.029 | 3.503 | 0.079 | 0.079 |
| communications | True | 0.137 | 0.137 | 0.137 | -0.040 | 0.825 | 0.166 | 0.166 |
| leisure | True | 0.069 | 0.069 | 0.069 | 0.018 | 0.588 | 0.117 | 0.117 |

## The formula of food_away, refitted from four starts

| sample | n | start | constants | RSS |
|---|---|---|---|---|
| full | 32007 | 0.139, 2.734 | 0.138978, 2.734233 | 226.506902 |
| full | 32007 | 0.12, 2.4 | 0.138978, 2.734208 | 226.506902 |
| full | 32007 | 0.16, 3.1 | 0.138977, 2.734178 | 226.506902 |
| full | 32007 | 0.1, 2 | 0.138978, 2.734211 | 226.506902 |
| full | record | | 0.138979 (0.002271), 2.734235 (0.061013) | |
| half1 | 16087 | 0.139, 2.734 | 0.138944, 2.734080 | 112.085589 |
| half1 | 16087 | 0.12, 2.4 | 0.138945, 2.734098 | 112.085589 |
| half1 | 16087 | 0.16, 3.1 | 0.138945, 2.734118 | 112.085589 |
| half1 | 16087 | 0.1, 2 | 0.138946, 2.734131 | 112.085589 |
| half1 | record | | 0.138945 (0.003229), 2.734122 (0.087042) | |
| half2 | 15920 | 0.139, 2.734 | 0.139471, 2.750406 | 114.407281 |
| half2 | 15920 | 0.12, 2.4 | 0.138300, 2.704443 | 114.407827 |
| half2 | 15920 | 0.16, 3.1 | 0.139471, 2.750403 | 114.407281 |
| half2 | 15920 | 0.1, 2 | 0.138300, 2.704443 | 114.407827 |

## The profile of food_away in the kink constant c2 (c1 estimated at each c2)

| sample | c2 at the minimum | c1 there | RSS | rise at 2.65 | rise at 2.70 | rise at 2.72 | rise at 2.73 | rise at 2.74 | rise at 2.75 | rise at 2.77 | rise at 2.80 | rise at 2.85 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full | 2.7345 | 0.138985 | 226.506904 | 0.02113 | 0.00271 | 0.00079 | 0.00028 | 0.00020 | 0.00135 | 0.00612 | 0.01747 | 0.04307 |
| half1 | 2.7340 | 0.138942 | 112.085590 | 0.01658 | 0.00249 | 0.00035 | 0.00009 | 0.00026 | 0.00121 | 0.00456 | 0.01094 | 0.02560 |
| half2 | 2.7395 | 0.139191 | 114.407208 | 0.00574 | 0.00078 | 0.00075 | 0.00038 | 0.00000 | 0.00008 | 0.00126 | 0.00586 | 0.01620 |
