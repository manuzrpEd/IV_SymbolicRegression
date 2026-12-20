# Phase 36, ENIGH 2022: bootstrap intervals and the size of the misfit (post hoc)

Written by `experiments/phase36_enigh_boot.py --part report`; 8 of 8 shares, all households; the selected formula is that of the run records in 8. Resamples of the sampling units, the selection repeated.


## at the median household

| share | reported | budget share [95%] | first step | elasticity [95%] | first step | dw/dlog x1 [95%] | first step | resamples with another form |
|---|---|---|---|---|---|---|---|---|
| food_home | first step | 0.343 [0.340, 0.346] | 0.349 | 0.433 [0.412, 0.446] | 0.453 | -0.110 [-0.115, -0.104] | -0.064 | 25% |
| food_away | formula | 0.047 [0.046, 0.049] | 0.047 | 2.000 [2.000, 2.000] | 1.776 | 0.000 [0.000, 0.000] | 0.001 | 11% |
| clothing | first step | 0.041 [0.041, 0.042] | 0.042 | 1.165 [1.128, 1.238] | 1.182 | 0.011 [0.008, 0.012] | -0.142 | 70% |
| energy | first step | 0.051 [0.050, 0.051] | 0.051 | 0.811 [0.783, 0.884] | 0.879 | -0.011 [-0.013, -0.009] | -0.016 | 7% |
| public_transport | first step | 0.050 [0.047, 0.052] | 0.050 | 0.305 [0.305, 0.493] | 0.471 | -0.012 [-0.019, -0.011] | 0.067 | 49% |
| vehicle_fuel | first step | 0.084 [0.083, 0.087] | 0.082 | 1.920 [1.879, 1.954] | 2.063 | 0.047 [0.044, 0.051] | 0.061 | 31% |
| communications | first step | 0.057 [0.056, 0.057] | 0.057 | 1.167 [1.142, 1.193] | 1.203 | 0.004 [0.003, 0.005] | 0.006 | 4% |
| leisure | first step | 0.014 [0.013, 0.014] | 0.013 | 1.810 [1.727, 1.919] | 1.887 | 0.004 [0.002, 0.005] | -0.005 | 53% |

## averaged over the interior

| share | reported | budget share [95%] | first step | elasticity [95%] | first step | dw/dlog x1 [95%] | first step | resamples with another form |
|---|---|---|---|---|---|---|---|---|
| food_home | first step | 0.355 [0.352, 0.357] | 0.355 | 0.445 [0.424, 0.456] | 0.440 | -0.108 [-0.114, -0.100] | -0.194 | 25% |
| food_away | formula | 0.052 [0.051, 0.053] | 0.052 | 1.876 [1.845, 1.906] | 1.930 | -0.005 [-0.007, -0.004] | -0.025 | 11% |
| clothing | first step | 0.040 [0.040, 0.041] | 0.040 | 1.172 [1.147, 1.225] | 1.226 | 0.013 [0.011, 0.015] | 0.108 | 70% |
| energy | first step | 0.049 [0.049, 0.050] | 0.050 | 0.877 [0.850, 0.912] | 0.892 | -0.009 [-0.011, -0.008] | 0.001 | 7% |
| public_transport | first step | 0.047 [0.046, 0.048] | 0.047 | 0.458 [0.364, 0.505] | 0.345 | -0.014 [-0.022, -0.014] | -0.061 | 49% |
| vehicle_fuel | first step | 0.075 [0.074, 0.076] | 0.075 | 2.388 [1.976, 2.890] | 2.405 | 0.046 [0.043, 0.051] | 0.075 | 31% |
| communications | first step | 0.053 [0.052, 0.053] | 0.053 | 1.385 [1.345, 1.465] | 1.362 | 0.007 [0.006, 0.008] | 0.013 | 4% |
| leisure | first step | 0.015 [0.014, 0.015] | 0.014 | 1.800 [1.643, 1.888] | 1.749 | 0.003 [0.002, 0.005] | -0.012 | 53% |

## Distance from the first step (root mean square, centred)

| share | selected formula: budget points | sd of the first step | interior: points | sd | best textbook form: budget points | sd | interior: points | sd |
|---|---|---|---|---|---|---|---|---|
| food_home | 0.67 | 0.060 | 0.37 | 0.041 | 1.49 | 0.133 | 0.55 | 0.061 |
| food_away | 0.42 | 0.149 | 0.26 | 0.111 | 0.55 | 0.195 | 0.41 | 0.173 |
| clothing | 0.23 | 0.400 | 0.17 | 0.297 | 0.34 | 0.575 | 0.17 | 0.314 |
| energy | 0.17 | 0.229 | 0.08 | 0.171 | 0.36 | 0.484 | 0.18 | 0.415 |
| public_transport | 0.25 | 0.161 | 0.22 | 0.167 | 0.54 | 0.349 | 0.38 | 0.293 |
| vehicle_fuel | 0.47 | 0.117 | 0.28 | 0.079 | 1.11 | 0.275 | 0.50 | 0.143 |
| communications | 0.27 | 0.197 | 0.14 | 0.166 | 0.28 | 0.207 | 0.17 | 0.206 |
| leisure | 0.16 | 0.201 | 0.07 | 0.117 | 0.19 | 0.247 | 0.09 | 0.155 |
