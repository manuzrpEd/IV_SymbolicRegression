# Phase 10: hold-out check of the ENIGH Engel curves

The primary sampling units are split at random into two halves (16022 and 15985 households). The method, search included, is run on the first half. Each formula, with the constants estimated on the first half, is tested on the second by the Anderson–Rubin statistic of its moment conditions, clustered by primary sampling unit (K = 25; 5% critical value 37.7).

| Share | Selected on the first half | Verdict there | AR on the second half: selected | Working–Leser | Quadratic |
|---|---|---|---|---|---|
| food_home | `1.77867130917786**x0*exp(-1.289221246527**x0)` (plain) | identified (24/39 not rejected, farthest 0.08 sd) | 31.8 | 51.0 **rejected** | 46.4 **rejected** |
| food_away | `0.209051222711123*log(x0) - 0.313913239096444` (distill+library+templates) | identified (23/30 not rejected, farthest 0.10 sd) | 49.1 **rejected** | 46.1 **rejected** | 51.1 **rejected** |
| clothing | `0.00684340353041207*x0` (plain+distill) | weakly identified (31/36 not rejected, farthest 0.44 sd) | 66.4 **rejected** | 66.6 **rejected** | 67.1 **rejected** |
| energy | `Max(5.87281188814898, x0)**(-1.69243989566238)` (plain) | rejected (2/38 not rejected, farthest 0.35 sd) | 33.6 | 57.0 **rejected** | 31.9 |
| public_transport | `(x0*log(x0))**1.09080644580209*exp(-3.18625568117527*Max(1.66000410608542, x0 - 4.31733404191631))` (distill) | weakly identified (4/35 not rejected, farthest 0.55 sd) | 38.5 **rejected** | 91.6 **rejected** | 56.8 **rejected** |
| vehicle_fuel | `Max(0.00666817038108262, 0.585018651439604 - Max(2.97449421577848, x0 - 3.80845622269259)/x0)` (distill) | identified (1/29 not rejected, farthest 0.11 sd) | 70.1 **rejected** | 119.4 **rejected** | 95.7 **rejected** |
| communications | `-0.527111731548588*log(x0)**2 + 1.92497679302907*log(x0) - 1.69796497917209` (templates) | identified (6/25 not rejected, farthest 0.13 sd) | 33.5 | 204.5 **rejected** | 41.9 **rejected** |
| leisure | `0.000211047214781581/(-0.00180954113230328 + exp(-0.690739588440949*x0))` (templates) | rejected (5/34 not rejected, farthest 0.08 sd) | 38.6 **rejected** | 45.6 **rejected** | 39.7 **rejected** |
