# The three Engel samples with the procedure as defined (without the searches)

Written by `experiments/phase42_tables.py --engel` from `experiments/phase47/app.jsonl` (without the searches; not pre-specified: run after the results with the searches were known, same code path and seeds) and `experiments/phase42/app.jsonl` (with the searches; pre-specified). Elasticity of the food share at the median household; intervals from 999 resamples.

## E95 (UK 1995, n = 1655)

- with the searches: D 0.683 [0.541, 0.754], k = 5, top weight 0.483, fell 0.284, length 0.214
- without the searches: D 0.687 [0.566, 0.758], k = 5, top weight 0.497, fell 0.319, length 0.192; length without over with 0.90; the point estimate equals the one stored with the pre-specified run (its arm without the searches, no interval): True
- the forms averaged without the searches: 0.667408689670811/(x0 + 2.16564782870507); 0.284707975738244*exp(-0.291305523586363*x0); 0.208655542996411 - 0.0658925616794006*log(x0); 0.340053725516463*log(x0 + 0.871786364855807)/x0**1.20118942228655; 0.346502462908824*x0/(x0 + 0.318067415260518)**1.76569427667367
- the forms averaged with the searches: 0.667410493282913/(x0 + 2.16565630862477); 0.284707975738244*exp(-0.291305523586363*x0); 0.208655542996411 - 0.0658925616794006*log(x0); 0.188730777319865/(log(x0 + 1.0970836626745) + 0.147529343586496/x0); 0.340053725516463*log(x0 + 0.871786364855807)/x0**1.20118942228655
- interval with the tuning repeated (Bc5_u2): [0.409, 0.762]; with the searches [0.422, 0.759]
- Bs5_u2 (Bs5_u2): [0.566, 0.758]; with the searches [0.541, 0.754]
- Bu5_u2 (Bu5_u2): [0.254, 0.813]; with the searches [0.255, 0.812]
- interval with the tests held (W5_u2): [0.573, 0.766]; with the searches [0.541, 0.763]
- polynomial in logs by BIC (pli): 0.684 [0.589, 0.762]; in the run with the searches 0.684 [0.589, 0.762]; length of I without the searches over its length 1.11
- post-lasso (lasso): 0.684 [0.538, 0.779]; in the run with the searches 0.684 [0.538, 0.779]; length of I without the searches over its length 0.79
- spline of the first step, tuning repeated (cf): 0.651 [0.356, 0.761]; in the run with the searches 0.651 [0.356, 0.761]; length of I without the searches over its length 0.47
- richer spline (cf_u2): 0.508 [0.202, 0.861]; in the run with the searches 0.508 [0.202, 0.861]; length of I without the searches over its length 0.29
- template by BIC (T): 0.684 [0.591, 0.794]; in the run with the searches 0.709 [0.608, 0.799]; length of I without the searches over its length 0.95
- Working-Leser form (control function) (addlog): 0.684 [0.607, 0.762]; in the run with the searches 0.684 [0.607, 0.762]; length of I without the searches over its length 1.24
- quadratic in logs (control function) (translog): 0.706 [0.609, 0.799]; in the run with the searches 0.706 [0.609, 0.799]; length of I without the searches over its length 1.01
- check of the control-function condition: p = 0.675; forms passing (u2) 42 of 46 distinct forms, 51 candidates; tuning [4, 0]

## BDP (UK 1980--82, n = 1519)

- with the searches: D 0.662 [0.581, 0.769], k = 5, top weight 0.285, fell 0.231, length 0.188
- without the searches: D 0.636 [0.568, 0.786], k = 5, top weight 0.397, fell 0.327, length 0.219; length without over with 1.16; the point estimate equals the one stored with the pre-specified run (its arm without the searches, no interval): True
- the forms averaged without the searches: 0.358146650925245 - 0.130829411393968*log(x0); 0.354572167602638/x0**0.368781646749878; 0.376302234154506*x0*exp(-0.196439613790308*x0)/(x0 - 0.129981178839653); 0.97329778021285/(x0 + 1.70088726472259); 0.322758315060301 - 0.0877710939600591*log(x0 - 0.297057920638134)
- the forms averaged with the searches: Max(0.949105255722445 - x0, 1.06509728256892/(x0 + 1.96686527251829)); Max(-0.619065324378064*log(x0), 1.06639686748817/Max(x0*log(x0), x0 + 1.97089702119795)); Max(1.0693553686894/(x0 + 1.97908966121595), -0.618864384424655*log(x0)); Max(0.596488542664181 - x0, log(x0**(-0.122551482916211))) + 0.356657227351583; Max(0.225062781059113/x0, -0.122215867025168*log(0.0540496061454114*x0))
- interval with the tuning repeated (Bc5_u2): [0.329, 0.773]; with the searches [0.391, 0.746]
- Bs5_u2 (Bs5_u2): [0.568, 0.786]; with the searches [0.581, 0.769]
- Bu5_u2 (Bu5_u2): [0.220, 0.770]; with the searches [0.284, 0.748]
- interval with the tests held (W5_u2): [0.572, 0.701]; with the searches [0.590, 0.727]
- polynomial in logs by BIC (pli): 0.635 [0.572, 0.704]; in the run with the searches 0.635 [0.572, 0.704]; length of I without the searches over its length 1.66
- post-lasso (lasso): 0.668 [0.583, 0.780]; in the run with the searches 0.668 [0.583, 0.780]; length of I without the searches over its length 1.11
- spline of the first step, tuning repeated (cf): 0.670 [0.327, 0.796]; in the run with the searches 0.670 [0.327, 0.796]; length of I without the searches over its length 0.47
- richer spline (cf_u2): 0.544 [0.188, 0.896]; in the run with the searches 0.544 [0.188, 0.896]; length of I without the searches over its length 0.31
- template by BIC (T): 0.631 [0.564, 0.728]; in the run with the searches 0.630 [0.558, 0.753]; length of I without the searches over its length 1.34
- Working-Leser form (control function) (addlog): 0.635 [0.572, 0.697]; in the run with the searches 0.635 [0.572, 0.697]; length of I without the searches over its length 1.74
- quadratic in logs (control function) (translog): 0.631 [0.564, 0.695]; in the run with the searches 0.631 [0.564, 0.695]; length of I without the searches over its length 1.67
- check of the control-function condition: p = 0.804; forms passing (u2) 35 of 38 distinct forms, 51 candidates; tuning [6, 0]

## SHIW (Italy 2010, n = 2311)

- with the searches: D 0.110 [-0.028, 0.278], k = 5, top weight 0.791, fell 0.343, length 0.306
- without the searches: D 0.126 [-0.031, 0.301], k = 5, top weight 0.469, fell 0.352, length 0.332; length without over with 1.08; the point estimate equals the one stored with the pre-specified run (its arm without the searches, no interval): True
- the forms averaged without the searches: 0.110165624883408 + 0.77981678638076*exp(-1.45932160822494*x0); 0.470524274733626*x0/(x0 + 0.228453759663799)**2.30805277757118; 0.370665952144019/(x0 + 0.275261425297181); 0.903002587962221/(x0 + 0.941095116834158)**1.69327914561316; 0.170970381929884/(exp(0.351453826200571*x0) - 0.839898378824851)
- the forms averaged with the searches: (0.107809925041132*exp(x0**0.334647405896866))**x0; log(0.227277803959196**x0 + 1.11712111567738); 0.779816878851577*0.232393759020363**x0 + 0.110165683871483; Max(0.103370334840261, (0.107711168974021*exp(x0**0.335518182012656))**x0); log((0.180821917875461**x0 + 1.11406967868638)**1.12593910662186)
- interval with the tuning repeated (Bc5_u2): [-0.053, 0.323]; with the searches [-0.061, 0.300]
- Bs5_u2 (Bs5_u2): [-0.031, 0.301]; with the searches [-0.028, 0.278]
- Bu5_u2 (Bu5_u2): [-0.156, 0.356]; with the searches [-0.162, 0.342]
- interval with the tests held (W5_u2): [-0.032, 0.300]; with the searches [-0.028, 0.258]
- polynomial in logs by BIC (pli): 0.117 [-0.019, 0.327]; in the run with the searches 0.117 [-0.019, 0.327]; length of I without the searches over its length 0.96
- post-lasso (lasso): 0.117 [-0.047, 0.320]; in the run with the searches 0.117 [-0.047, 0.320]; length of I without the searches over its length 0.90
- spline of the first step, tuning repeated (cf): 0.117 [-0.086, 0.363]; in the run with the searches 0.117 [-0.086, 0.363]; length of I without the searches over its length 0.74
- richer spline (cf_u2): 0.094 [-0.189, 0.400]; in the run with the searches 0.094 [-0.189, 0.400]; length of I without the searches over its length 0.56
- template by BIC (T): 0.216 [-0.036, 0.321]; in the run with the searches 0.141 [-0.036, 0.354]; length of I without the searches over its length 0.93
- Working-Leser form (control function) (addlog): 0.202 [0.078, 0.363]; in the run with the searches 0.202 [0.078, 0.363]; length of I without the searches over its length 1.16
- quadratic in logs (control function) (translog): 0.181 [0.055, 0.340]; in the run with the searches 0.181 [0.055, 0.340]; length of I without the searches over its length 1.17
- check of the control-function condition: p = 0.329; forms passing (u2) 41 of 47 distinct forms, 51 candidates; tuning [4, 0]

