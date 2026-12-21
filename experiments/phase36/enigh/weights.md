# The survey weights in the application (POST HOC)

Written by `experiments/phase36_enigh_weights.py` after the results had been read. All households; the first step at the tuning of the record, fitted without weights (as in the paper) and with the expansion factors in the first stage and the regression. Expenditure elasticity at the median household and averaged over the interior households, with the average unweighted and weighted by the factors. Difference: weighted fit minus unweighted fit, same averaging; standard error from 99 resamples of the primary sampling units, the tuning held.

| share | median, unweighted fit | median, weighted fit | mean, unweighted fit | mean, unweighted fit, weighted average | mean, weighted fit | mean, weighted fit, weighted average | difference of the fits (se) | z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| food_home | 0.453 | 0.459 | 0.440 | 0.435 | 0.455 | 0.450 | +0.015 (0.007) | +2.2 |
| food_away | 1.776 | 1.796 | 1.930 | 1.920 | 2.024 | 2.013 | +0.095 (0.048) | +2.0 |
| clothing | 1.182 | 1.242 | 1.226 | 1.225 | 1.222 | 1.223 | -0.004 (0.017) | -0.2 |
| energy | 0.879 | 0.872 | 0.892 | 0.884 | 0.872 | 0.863 | -0.021 (0.011) | -1.8 |
| public_transport | 0.471 | 0.544 | 0.345 | 0.321 | 0.428 | 0.405 | +0.083 (0.029) | +2.9 |
| vehicle_fuel | 2.063 | 2.269 | 2.405 | 2.360 | 2.607 | 2.543 | +0.202 (0.049) | +4.1 |
| communications | 1.203 | 1.170 | 1.362 | 1.347 | 1.348 | 1.333 | -0.014 (0.021) | -0.7 |
| leisure | 1.887 | 2.068 | 1.749 | 1.752 | 1.862 | 1.862 | +0.113 (0.044) | +2.6 |

The reported formula: food_away, mean elasticity 1.876, weighted average 1.869.

Largest difference between the weighted and the unweighted average of the same (unweighted) fit: 0.045.

