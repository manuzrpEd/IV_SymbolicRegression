# Phase 11: a simulation calibrated to the ENIGH application (food at home)

Design. The population is the application's own sample of food at home, all households (n = 32007, 9003 primary sampling units, K = 32 spline instruments in log wages, tests clustered by sampling unit). For each planted law f_P its constants are fitted on the real data by the application's two-step GMM, the residuals u = y − f_P(X) are recentred by removing their projection on the criterion's instrument basis on the real sample (the OLS residual u_c of u on b_K(Z)), and a replication draws sampling units with replacement (as many as in the sample), keeps each unit's rows (X, Z, u_c) together under a new cluster label, and sets y* = f_P(X*) + u_c*. The recentring makes the K sample moments of f_P exactly zero, so f_P is the structural law of the population the replications are drawn from. It preserves the real regressor, instrument and first stage, the dependence of the error on X (endogeneity), its heteroskedasticity and skewness, and its dependence within a sampling unit; n varies slightly across replications because the units differ in size. It does not preserve whatever misspecification of f_P the K moments detected in the data (that is what is removed), nor the stratification of the survey (units are drawn from one urn); the moments hold exactly for the basis built on the real sample, while each replication rebuilds its basis from the quantiles of its own Z*, so a remainder of E[u_c | Z] outside the original spline space is not excluded; and the errors are those of the fitted law, so y* is not confined to [0, 1]. Replication r uses numpy seed 1000 + r for the resampling in both parts; searches get seed r.

| Planted law | Formula with the constants fitted on the data | J on the data | sd f_P(X) | sd u | sd of the removed projection | sd u_c | corr(u_c, X) |
|---|---|---|---|---|---|---|---|
| WL | `1.34800118120423 - 0.170598977103721*x0` | 70.4 | 0.1073 | 0.1463 | 0.0074 | 0.1461 | 0.199 |
| Q | `0.0160095030391729*x0**2 - 0.364412562596981*x0 + 1.92758294647718` | 53.2 | 0.1115 | 0.1484 | 0.0066 | 0.1482 | 0.217 |
| K | `-0.771297352297281 + 6.52098461846507/Max(4.9597885522711, x0)` | 30.0 | 0.1084 | 0.1463 | 0.0044 | 0.1463 | 0.192 |

## Part A: size and power of the clustered S tests (no searches)

Replications finished per planted law: WL 500, Q 500, K 500 of 500. In each, the three forms are fitted and tested as in the application: WL and Q by the code of `run_one`'s tests; K, which is not among `FORMS`, as `identification_report` tests the selected formula (with its winsorizing cap in the weight), starting from the planted K constants. K of the criterion across replications: [31, 32]. Rejection rates at the 5% level with 95% Wilson intervals; the diagonal is size, the rest is power.

### Critical value of the application: χ² with K degrees of freedom

| Planted law | Rejects WL | Rejects Q | Rejects K |
|---|---|---|---|
| WL | 0.034 [0.021, 0.054] | 0.028 [0.017, 0.046] | 0.988 [0.974, 0.994] |
| Q | 0.900 [0.871, 0.923] | 0.028 [0.017, 0.046] | 0.206 [0.173, 0.244] |
| K | 0.910 [0.882, 0.932] | 0.490 [0.446, 0.534] | 0.032 [0.020, 0.051] |

### Critical value χ² with K − p degrees of freedom (p = constants of the tested form)

| Planted law | Rejects WL | Rejects Q | Rejects K |
|---|---|---|---|
| WL | 0.076 [0.056, 0.103] | 0.072 [0.052, 0.098] | 0.994 [0.983, 0.998] |
| Q | 0.938 [0.913, 0.956] | 0.064 [0.046, 0.089] | 0.324 [0.284, 0.366] |
| K | 0.944 [0.920, 0.961] | 0.618 [0.575, 0.660] | 0.062 [0.044, 0.087] |

### Distribution of the S statistics: median (5%, 95%)

For reference, χ² with 31 degrees of freedom has median 30.3 (5% 19.3, 95% 45.0); with 29: 28.3 (17.7, 42.6); with 28: 27.3 (16.9, 41.3).

| Planted law | S of WL | S of Q | S of K |
|---|---|---|---|
| WL | 30.5 (18.7, 45.3) | 29.3 (18.2, 44.3) | 73.1 (51.1, 95.0) |
| Q | 60.8 (42.1, 86.4) | 29.0 (17.9, 44.4) | 38.0 (24.3, 54.9); 1 not finite |
| K | 62.3 (43.1, 87.7) | 45.8 (30.9, 64.7) | 29.6 (17.3, 43.9) |

## Part B: the whole method, searches included

Runs finished per planted law: WL 20, Q 20, K 20 of 20. Each is `run_one` on a replication, with the clusters, as in the application. "Planted form": `symiv.recovery.form_recovered` (the selected formula, with its constants refitted to the noise-free f_P, reproduces it to 1e-4 sd and has no more constants). Distance: RMS of the selected function minus f_P over the real sample's X, in units of sd(f_P(X)).

| Planted law | Runs | Identified | Weakly identified | Rejected | Planted form selected | Distance: median | max | WL rejected | Q rejected | Among identified: planted form | distance: median | max |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WL | 20 | 20/20 | 0/20 | 0/20 | 17/20 | 0.014 | 0.107 | 0/20 | 0/20 | 17/20 | 0.014 | 0.107 |
| Q | 20 | 20/20 | 0/20 | 0/20 | 0/20 | 0.033 | 0.038 | 18/20 | 0/20 | 0/20 | 0.033 | 0.038 |
| K | 20 | 12/20 | 0/20 | 8/20 | 1/20 | 0.240 | 0.241 | 20/20 | 6/20 | 1/12 | 0.195 | 0.241 |

Runs, one per line: planted law, replication, verdict (candidates not rejected / candidates, farthest in sd of the selected formula), S of the selection against the critical value, planted form or not, distance, the selected formula and its sources, seconds.

- WL r=0: identified (16/29, 0.04 sd); S 23.0 vs 46.2; WL ok, Q ok; form no; 0.039; `-0.0606444842663148*x0*log(x0) + 0.978844208096274` (distill); 3514 s
- WL r=1: identified (23/36, 0.07 sd); S 22.4 vs 46.2; WL ok, Q ok; form yes; 0.004; `1.34554403136164 - 0.170121479952107*x0` (distill+templates); 3376 s
- WL r=2: identified (20/37, 0.02 sd); S 29.0 vs 46.2; WL ok, Q ok; form yes; 0.016; `1.36331954331541 - 0.173297681793898*x0` (plain+templates); 3212 s
- WL r=3: identified (17/33, 0.02 sd); S 36.5 vs 46.2; WL ok, Q ok; form yes; 0.011; `1.35808955442012 - 0.17224699118821*x0` (plain+distill+templates); 2053 s
- WL r=4: identified (22/36, 0.07 sd); S 22.9 vs 46.2; WL ok, Q ok; form yes; 0.016; `1.35299416451153 - 0.171731727056831*x0` (templates); 2432 s
- WL r=5: identified (20/37, 0.02 sd); S 34.5 vs 46.2; WL ok, Q ok; form yes; 0.007; `1.34079084736513 - 0.169341968337971*x0` (plain+templates); 1904 s
- WL r=6: identified (23/35, 0.06 sd); S 30.6 vs 46.2; WL ok, Q ok; form yes; 0.014; `1.35455356598258 - 0.171492168485648*x0` (templates); 1782 s
- WL r=7: identified (24/42, 0.05 sd); S 45.9 vs 46.2; WL ok, Q ok; form no; 0.107; `2.11116593352625 - log(x0)` (plain+distill); 2508 s
- WL r=8: identified (22/36, 0.04 sd); S 39.8 vs 46.2; WL ok, Q ok; form no; 0.066; `-0.674081844154287*log(0.127351612294619*x0)*log(x0)` (distill); 3682 s
- WL r=9: identified (24/41, 0.03 sd); S 28.2 vs 46.2; WL ok, Q ok; form yes; 0.015; `1.33783460480903 - 0.169069205326532*x0` (plain+distill+templates); 1934 s
- WL r=10: identified (15/28, 0.02 sd); S 34.3 vs 46.2; WL ok, Q ok; form yes; 0.010; `1.34172262879084 - 0.1693993634689*x0` (plain+distill+templates); 1312 s
- WL r=11: identified (25/37, 0.08 sd); S 24.1 vs 46.2; WL ok, Q ok; form yes; 0.020; `1.3612448707235 - 0.172570511679431*x0` (plain+templates); 2691 s
- WL r=12: identified (18/32, 0.06 sd); S 30.8 vs 46.2; WL ok, Q ok; form yes; 0.011; `1.34199506869124 - 0.169406568697683*x0` (plain+templates); 1342 s
- WL r=13: identified (17/29, 0.05 sd); S 24.0 vs 46.2; WL ok, Q ok; form yes; 0.022; `1.36874670391431 - 0.174267392774979*x0` (plain+distill+templates); 1055 s
- WL r=14: identified (24/40, 0.04 sd); S 34.6 vs 46.2; WL ok, Q ok; form yes; 0.009; `1.34394344985946 - 0.17005210410827*x0` (plain+templates); 2356 s
- WL r=15: identified (16/30, 0.01 sd); S 34.2 vs 46.2; WL ok, Q ok; form yes; 0.005; `1.34505516753525 - 0.170166127428096*x0` (plain+distill+templates); 1352 s
- WL r=16: identified (19/33, 0.06 sd); S 23.0 vs 46.2; WL ok, Q ok; form yes; 0.017; `1.36266988447003 - 0.172936674896512*x0` (distill+templates); 905 s
- WL r=17: identified (16/31, 0.05 sd); S 33.2 vs 46.2; WL ok, Q ok; form yes; 0.013; `1.34836921156712 - 0.170415062384151*x0` (plain+templates); 1649 s
- WL r=18: identified (17/30, 0.03 sd); S 33.8 vs 46.2; WL ok, Q ok; form yes; 0.011; `1.35746002490464 - 0.172300841964254*x0` (plain+distill+templates); 1087 s
- WL r=19: identified (18/33, 0.02 sd); S 38.2 vs 46.2; WL ok, Q ok; form yes; 0.031; `1.32506887453877 - 0.167092318726259*x0` (plain+templates); 1522 s
- Q r=0: identified (22/32, 0.05 sd); S 27.6 vs 46.2; WL ok, Q ok; form no; 0.032; `2.11049642474403 - log(x0)` (plain+distill); 3126 s
- Q r=1: identified (18/35, 0.04 sd); S 25.9 vs 46.2; WL rej, Q ok; form no; 0.032; `2.11085226722414 - log(x0)` (plain+distill); 1297 s
- Q r=2: identified (30/44, 0.06 sd); S 34.5 vs 46.2; WL rej, Q ok; form no; 0.033; `log(8.24527317129097/x0)` (plain); 1746 s
- Q r=3: identified (25/42, 0.03 sd); S 38.6 vs 46.2; WL rej, Q ok; form no; 0.032; `2.11063130912813 - log(x0)` (plain+distill); 1897 s
- Q r=4: identified (19/36, 0.07 sd); S 29.1 vs 46.2; WL rej, Q ok; form no; 0.036; `2.10865937164131 - log(x0)` (plain+distill); 1022 s
- Q r=5: identified (19/35, 0.03 sd); S 37.3 vs 46.2; WL rej, Q ok; form no; 0.032; `2.11073005922454 - log(x0)` (plain); 1478 s
- Q r=6: identified (21/36, 0.06 sd); S 38.0 vs 46.2; WL rej, Q ok; form no; 0.033; `2.11172811040376 - log(x0)` (distill); 1113 s
- Q r=7: identified (19/38, 0.04 sd); S 38.0 vs 46.2; WL rej, Q ok; form no; 0.032; `2.111386633367 - log(x0)` (plain+distill); 1610 s
- Q r=8: identified (18/33, 0.03 sd); S 42.7 vs 46.2; WL rej, Q ok; form no; 0.037; `2.10851295705043 - log(x0)` (plain); 1313 s
- Q r=9: identified (20/36, 0.03 sd); S 30.5 vs 46.2; WL rej, Q ok; form no; 0.034; `2.10922828577525 - log(x0)` (plain+distill); 948 s
- Q r=10: identified (20/38, 0.03 sd); S 38.6 vs 46.2; WL rej, Q ok; form no; 0.032; `2.1111926752872 - log(x0)` (plain); 1213 s
- Q r=11: identified (21/30, 0.05 sd); S 31.3 vs 46.2; WL ok, Q ok; form no; 0.033; `2.11188862667427 - log(x0)` (plain+distill); 1042 s
- Q r=12: identified (21/38, 0.04 sd); S 33.8 vs 46.2; WL rej, Q ok; form no; 0.033; `2.11164203521606 - log(x0)` (plain+distill); 1107 s
- Q r=13: identified (23/35, 0.08 sd); S 36.8 vs 46.2; WL rej, Q ok; form no; 0.034; `2.1093319609948 - log(x0)` (distill); 965 s
- Q r=14: identified (26/42, 0.02 sd); S 34.4 vs 46.2; WL rej, Q ok; form no; 0.033; `2.10948305585855 - log(x0)` (plain+distill); 1512 s
- Q r=15: identified (20/33, 0.03 sd); S 34.1 vs 46.2; WL rej, Q ok; form no; 0.032; `2.10996407085971 - log(x0)` (plain+distill); 1051 s
- Q r=16: identified (22/38, 0.05 sd); S 32.5 vs 46.2; WL rej, Q ok; form no; 0.032; `2.11116460898677 - log(x0)` (plain); 952 s
- Q r=17: identified (22/37, 0.02 sd); S 33.8 vs 46.2; WL rej, Q ok; form no; 0.033; `2.11173739912819 - log(x0)` (plain+distill); 939 s
- Q r=18: identified (23/39, 0.04 sd); S 38.3 vs 46.2; WL rej, Q ok; form no; 0.033; `log(8.24461577843288/x0)` (distill); 974 s
- Q r=19: identified (21/41, 0.06 sd); S 38.7 vs 46.2; WL rej, Q ok; form no; 0.038; `2.10826193892223 - log(x0)` (plain); 926 s
- K r=0: identified (13/34, 0.07 sd); S 41.9 vs 46.2; WL rej, Q rej; form no; 0.109; `2.11207764054943 - log(Max(4.646836670036, x0))` (distill); 1601 s
- K r=1: identified (15/38, 0.09 sd); S 21.5 vs 46.2; WL rej, Q ok; form yes; 0.025; `-0.776905871180162 + 6.56063994735937/Max(5.00208661732854, x0)` (distill); 1893 s
- K r=2: rejected (16/33, 0.05 sd); S 49.8 vs 46.2; WL rej, Q ok; form no; 0.240; `log(8.24639351786602/x0)` (plain); 1364 s
- K r=3: rejected (19/35, 0.06 sd); S 48.2 vs 46.2; WL rej, Q ok; form no; 0.240; `2.11075014429349 - log(x0)` (plain); 1068 s
- K r=4: rejected (22/36, 0.05 sd); S 48.8 vs 46.2; WL rej, Q ok; form no; 0.241; `2.10893820477408 - log(x0)` (plain+distill); 1436 s
- K r=5: identified (23/36, 0.06 sd); S 39.1 vs 46.2; WL rej, Q ok; form no; 0.240; `2.11085323176602 - log(x0)` (distill); 1499 s
- K r=6: rejected (14/34, 0.05 sd); S 47.9 vs 46.2; WL rej, Q ok; form no; 0.241; `2.11193833552019 - log(x0)` (distill); 1169 s
- K r=7: identified (19/33, 0.04 sd); S 37.5 vs 46.2; WL rej, Q ok; form no; 0.241; `2.11153583856776 - log(x0)` (plain+distill); 1202 s
- K r=8: rejected (7/33, 0.07 sd); S 51.5 vs 46.2; WL rej, Q rej; form no; 0.126; `2.11009345793978 - log(Max(4.54793721019494, x0))` (distill); 1172 s
- K r=9: identified (21/36, 0.05 sd); S 42.9 vs 46.2; WL rej, Q ok; form no; 0.241; `2.10932296985457 - log(x0)` (plain+distill); 996 s
- K r=10: identified (8/36, 0.05 sd); S 33.8 vs 46.2; WL rej, Q rej; form no; 0.099; `x0/(0.035556079880655*exp(x0) + 4.54131352039182)` (plain+plain); 1278 s
- K r=11: identified (10/39, 0.07 sd); S 26.4 vs 46.2; WL rej, Q rej; form no; 0.054; `2.03361368946186 - Max(1.4930342583818, log(x0 - 0.462595657654983))` (distill); 1521 s
- K r=12: rejected (12/34, 0.09 sd); S 50.8 vs 46.2; WL rej, Q ok; form no; 0.241; `2.11184139709929 - log(x0)` (plain+distill); 912 s
- K r=13: rejected (17/34, 0.06 sd); S 53.2 vs 46.2; WL rej, Q ok; form no; 0.241; `2.10945528268944 - log(x0)` (plain+distill); 892 s
- K r=14: identified (18/35, 0.05 sd); S 45.3 vs 46.2; WL rej, Q ok; form no; 0.241; `2.10941612013903 - log(x0)` (plain+distill); 937 s
- K r=15: rejected (2/38, 0.05 sd); S 61.4 vs 46.2; WL rej, Q rej; form no; 0.240; `2.10997204633786 - log(x0)` (plain+distill); 980 s
- K r=16: identified (21/37, 0.06 sd); S 43.3 vs 46.2; WL rej, Q ok; form no; 0.240; `2.11140436911374 - log(x0)` (plain+distill); 708 s
- K r=17: identified (19/34, 0.03 sd); S 36.4 vs 46.2; WL rej, Q ok; form no; 0.150; `exp(-0.0570756669898021*1.64508478913027**x0)` (plain); 922 s
- K r=18: identified (8/38, 0.08 sd); S 41.9 vs 46.2; WL rej, Q rej; form no; 0.075; `1.06073580456239*log(8.10724500188554/Max(4.75749539985044, x0))` (distill); 1116 s
- K r=19: identified (17/34, 0.05 sd); S 42.3 vs 46.2; WL rej, Q ok; form no; 0.241; `2.108371899509 - log(x0)` (plain); 683 s

