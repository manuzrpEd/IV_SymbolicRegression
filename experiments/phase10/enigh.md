# Phase 10: Engel curves on ENIGH 2022 (Mexico), 32,007 households

Source: `data/enigh2022.csv`: ENIGH 2022 (INEGI), 32007 nuclear households with a head aged 25–55 and wage income, 14439 without members under 18 and 17568 with; 9003 primary sampling units, by which the weights and the S tests are clustered; instrument: log household wages and salaries. Candidates: plain PySR, PySR distilled from the sieve-2SLS curve, the library path and the template library, pooled; selection by BIC + structure (w = 0.5); K spline instruments in the household's log wages and salaries. 'Search only' is the same selection without the templates. The S tests are Proposition 5's (χ² with K degrees of freedom, valid without a rank condition); the AR interval for the quadratic term is the projection interval around the S minimizer. Shape: the selected curve at the 10th, 50th and 90th percentiles of log expenditure.

## All households (n = 32007, K = 32)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food_home | 579 | `-0.765479059248961 + 6.48644916128505/Max(4.95354572985356, x0)` (distill) | same | same | decreasing | identified (4/33 not rejected, farthest 0.11 sd) | 70.5 vs 46.2: **rejected** | 54.2 vs 46.2: **rejected** | 0.015, [nan, nan] (unbounded) |
| food_away | 579 | `0.0375779861976483*x0 - 0.166464583448657` (plain+templates) | same | same | increasing | identified (22/34 not rejected, farthest 0.09 sd) | 36.3 vs 46.2: not rejected | 35.9 vs 46.2: not rejected | -0.001, [-0.007, 0.005] |
| clothing | 579 | `x0*Max(0.00685687337949892, 0.350404975784304**x0)` (distill) | same | `0.63293805203588*x0*log(x0) - 0.588795254227308*x0**1.41204265516648 + 0.61387522203314 + 5.94177523477013*exp(-x0)` | increasing | rejected (2/31 not rejected, farthest 0.38 sd) | 74.2 vs 46.2: **rejected** | 73.9 vs 46.2: **rejected** | 0.001, [nan, nan] (unbounded) |
| energy | 579 | `-0.0333383187813248*log(x0)**2 + 0.166667441869227 - 4.33842491285318*exp(-x0)` (library) | same | same | decreasing | identified (16/34 not rejected, farthest 0.18 sd) | 89.3 vs 46.2: **rejected** | 51.5 vs 46.2: **rejected** | -0.005, [nan, nan] (unbounded) |
| public_transport | 579 | `0.00241860641952216/Max(0.045394147289524, x0 - 6.25408787469034)` (plain) | same | `Max(-0.559377361862017, -0.285924600595481*log(x0)) - Max(-0.557772454207497, -0.101412816730634*x0)` | U-shaped | rejected (3/32 not rejected, farthest 0.58 sd) | 175.0 vs 46.2: **rejected** | 92.4 vs 46.2: **rejected** | -0.015, [nan, nan] (unbounded) |
| vehicle_fuel | 579 | `-Max(-0.133878648400171, -6.18544322419691e-5*exp(1.241431568492*x0)) - 0.0133201265655226` (distill) | same | none | increasing | rejected (0/30 not rejected, farthest 0.00 sd) | 165.2 vs 46.2: **rejected** | 121.9 vs 46.2: **rejected** | -0.022, [nan, nan] (unbounded) |
| communications | 579 | `-0.514838811239502*log(x0)**2 + 1.8832930890708*log(x0) - 1.66290613638701` (templates) | `-0.00159345121581202*x0**2 + 0.138563671980466 - 9.27512722666356*exp(-x0)` | none | increasing | rejected (0/25 not rejected, farthest 0.00 sd) | 381.4 vs 46.2: **rejected** | 60.4 vs 46.2: **rejected** | -0.017, [nan, nan] (unbounded) |
| leisure | 579 | `Max(0.00815584885672639, 0.0922521214799592*log(x0) - 0.148872846252859)` (distill) | same | `3.52773003461073*x0*log(x0) - 3.95083828907243*x0**1.34454682299549 + 6.05633028267313 - 6.52340784759373*exp(-x0)` | increasing | rejected (3/31 not rejected, farthest 0.11 sd) | 81.9 vs 46.2: **rejected** | 63.6 vs 46.2: **rejected** | 0.004, [nan, nan] (unbounded) |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food_home**: plain PySR picks `0.8362476265508413**x0`; sieve J = 7; MMSC-BIC alone picks `Max(0.0810151465192913, -0.803786285795039 + 6.71494973633698/Max(5.02020429315035, x0))`; AR intervals of the constants: [-0.854, -0.704]; [6.11, 7.03]; [4.64, 5.16]; S of the selection 30.1 vs 46.2; 533 s.
- **food_away**: plain PySR picks `exp(-16.66279214196003/x0)`; sieve J = 8; MMSC-BIC alone picks `0.0375779861976483*x0 - 0.166464583448657`; AR intervals of the constants: [-0.19, -0.145]; [0.0339, 0.0416]; S of the selection 37.8 vs 46.2; 745 s.
- **clothing**: plain PySR picks `x0*0.006950123400234169`; sieve J = 6; MMSC-BIC alone picks `x0*Max(0.00744201240699683, 1.24065265623864*exp(-x0)) - 1.29870930192569*exp(-x0)`; AR intervals of the constants: ; S of the selection 62.7 vs 46.2; 484 s.
  - the selected formula fails the moment conditions (S = 62.7 > 46.2)
  - not rejected (S = 44.3 <= 46.2), 0.38 sd away: 0.609498932126232*x0**2 + 8.5064827889172*x0*log(x0) - 8.24073651465319*x0**1.51021647145963 + 9.999999
- **energy**: plain PySR picks `0.2776346243678871/x0`; sieve J = 7; MMSC-BIC alone picks `-0.0333383187813248*log(x0)**2 + 0.166667441869227 - 4.33842491285318*exp(-x0)`; AR intervals of the constants: [0.137, 0.196]; [-0.041, -0.0253]; [-5.78, -2.79]; S of the selection 38.7 vs 46.2; 931 s.
- **public_transport**: plain PySR picks `0.024157874492310976/Max(0.4698353859043108, x0 - 5.566659637282017)`; sieve J = 5; MMSC-BIC alone picks `0.00241860641952216/Max(0.045394147289524, x0 - 6.25408787469034)`; AR intervals of the constants: ; S of the selection 53.0 vs 46.2; 608 s.
  - the selected formula fails the moment conditions (S = 53.0 > 46.2)
  - not rejected (S = 44.4 <= 46.2), 0.58 sd away: Max(-0.559377361862017, -0.285924600595481*log(x0)) - Max(-0.557772454207497, -0.101412816730634*x0)
- **vehicle_fuel**: plain PySR picks `x0*0.01265432300099449`; sieve J = 7; MMSC-BIC alone picks `-Max(-0.133878648400171, -6.18544322419691e-5*exp(1.241431568492*x0)) - 0.0133201265655226`; AR intervals of the constants: ; S of the selection 72.8 vs 46.2; 287 s.
  - the selected formula fails the moment conditions (S = 72.8 > 46.2)
- **communications**: plain PySR picks `0.322137407677964/Max(6.287465489546647, x0)`; sieve J = 6; MMSC-BIC alone picks `-0.514838811239502*log(x0)**2 + 1.8832930890708*log(x0) - 1.66290613638701`; AR intervals of the constants: ; S of the selection 55.7 vs 46.2; 219 s.
  - the selected formula fails the moment conditions (S = 55.7 > 46.2)
- **leisure**: plain PySR picks `x0*0.002674885856605482`; sieve J = 5; MMSC-BIC alone picks `Max(0.00815584885672639, 0.0922521214799592*log(x0) - 0.148872846252859)`; AR intervals of the constants: ; S of the selection 61.1 vs 46.2; 513 s.
  - the selected formula fails the moment conditions (S = 61.1 > 46.2)

## No members under 18 (n = 14439, K = 24)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food_home | 342 | `Max(0.0213445501997029, 2.10440495395685 - Max(1.51154831240267, log(x0)))` (distill) | same | same | decreasing | weakly identified (23/35 not rejected, farthest 0.08 sd) | 33.6 vs 36.4: not rejected | 23.0 vs 36.4: not rejected | 0.014, [-0.002, 0.028] |
| food_away | 342 | `0.0393433540988476*x0 - 0.171806929681639` (plain+distill+templates) | same | same | increasing | identified (29/35 not rejected, farthest 0.13 sd) | 14.9 vs 36.4: not rejected | 13.2 vs 36.4: not rejected | -0.004, [-0.018, 0.011] |
| clothing | 342 | `0.00153061336580421*x0**1.80297382093282` (templates) | `Max(0.0282733419724607, 0.00106576148760042*x0**2)` | same | increasing | identified (26/33 not rejected, farthest 0.18 sd) | 31.5 vs 36.4: not rejected | 30.2 vs 36.4: not rejected | 0.002, [-0.002, 0.006] |
| energy | 342 | `0.0817546845813111 - 0.000900274157729918*x0**2` (library) | same | same | decreasing | weakly identified (12/23 not rejected, farthest 0.31 sd) | 31.5 vs 36.4: not rejected | 26.6 vs 36.4: not rejected | -0.003, [-0.007, 0.001] |
| public_transport | 342 | `Max(1.43749727595231, x0 - 4.73023796344088)**(-7.46357524871515)` (distill) | same | `Max(1.5908078873656, 9.99847242798335 - 1.73408803402378*x0, x0 - 4.415837534483)**(-5.6353375304755)` | U-shaped | rejected (3/36 not rejected, farthest 0.42 sd) | 114.5 vs 36.4: **rejected** | 67.5 vs 36.4: **rejected** | -0.021, [nan, nan] (unbounded) |
| vehicle_fuel | 342 | `6.40512205214612e-9/(4.84445349241324e-8 + exp(-2.96580793872541*x0))` (templates) | `Max(0.026112269292118, x0**2*(0.0694338037799024 - 0.00680652031373575*x0) - 0.933140667431509)` | none | increasing | rejected (0/31 not rejected, farthest 0.00 sd) | 74.7 vs 36.4: **rejected** | 59.0 vs 36.4: **rejected** | -0.017, [nan, nan] (unbounded) |
| communications | 342 | `x0*Max(0.0600152975000311, 0.19605207643237 - 0.0159233503787812*x0) - 0.539020093720453` (plain) | same | same | hump | weakly identified (9/30 not rejected, farthest 0.30 sd) | 196.8 vs 36.4: **rejected** | 29.9 vs 36.4: not rejected | -0.016, [-0.020, -0.013] **excludes 0** |
| leisure | 342 | `0.0130027094414566*x0 - 0.0596338546128956` (plain+templates) | same | `2.38078920154442e-6/(5.29478628221948e-5 + exp(-1.57293775043919*x0))` | increasing | rejected (22/36 not rejected, farthest 0.24 sd) | 40.4 vs 36.4: **rejected** | 32.3 vs 36.4: not rejected | 0.004, [0.001, 0.007] **excludes 0** |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food_home**: plain PySR picks `0.8311937284381816**x0`; sieve J = 4; MMSC-BIC alone picks `Max(0.0213445501997029, 2.10440495395685 - Max(1.51154831240267, log(x0)))`; AR intervals of the constants: [-10, 0.134] unbounded; [2.1, 2.11]; [-10, 1.61] unbounded; S of the selection 18.5 vs 36.4; 213 s.
  - constant c0: the AR interval reaches the bound 10
  - constant c2: the AR interval reaches the bound 10
- **food_away**: plain PySR picks `x0*0.010331501948796042`; sieve J = 8; MMSC-BIC alone picks `0.230412586200176*log(x0) - 0.347285798740856`; AR intervals of the constants: [-0.225, -0.115]; [0.0296, 0.0485]; S of the selection 15.9 vs 36.4; 319 s.
- **clothing**: plain PySR picks `x0*0.006449928993654384`; sieve J = 6; MMSC-BIC alone picks `Max(0.0282733419724607, 0.00106576148760042*x0**2)`; AR intervals of the constants: [0.000841, 0.00246]; [1.54, 2.14]; S of the selection 32.4 vs 36.4; 340 s.
- **energy**: plain PySR picks `0.2953261430069426/x0`; sieve J = 5; MMSC-BIC alone picks `0.0817546845813111 - 0.000900274157729918*x0**2`; AR intervals of the constants: [0.0765, 0.0878]; [-0.00107, -0.000755]; S of the selection 31.2 vs 36.4; 100 s.
  - not rejected (S = 21.9 <= 36.4), 0.31 sd away: Max(0.393698306706235**x0, -0.0594308544124601 + 0.663322940257816/Max(5.7794351856373, x0))
  - not rejected (S = 22.3 <= 36.4), 0.31 sd away: -0.0589208499974936 + 0.659911241640237/Max(5.77120840700031, x0)
- **public_transport**: plain PySR picks `0.309862214950798/x0`; sieve J = 6; MMSC-BIC alone picks `Max(1.43749727595231, x0 - 4.73023796344088)**(-7.46357524871515)`; AR intervals of the constants: ; S of the selection 40.8 vs 36.4; 224 s.
  - the selected formula fails the moment conditions (S = 40.8 > 36.4)
  - not rejected (S = 32.8 <= 36.4), 0.42 sd away: 1.29467517111163*x0**2 + 1.22252408445015*x0*log(x0) - 2.0910834683791*x0**1.87985220142813 + 1.0257164
- **vehicle_fuel**: plain PySR picks `x0*0.013368275965138565`; sieve J = 6; MMSC-BIC alone picks `Max(0.026112269292118, x0**2*(0.0694338037799024 - 0.00680652031373575*x0) - 0.933140667431509)`; AR intervals of the constants: ; S of the selection 43.6 vs 36.4; 104 s.
  - the selected formula fails the moment conditions (S = 43.6 > 36.4)
- **communications**: plain PySR picks `0.32867341200478445/Max(5.547948011549941, x0)`; sieve J = 5; MMSC-BIC alone picks `x0*Max(0.0600152975000311, 0.19605207643237 - 0.0159233503787812*x0) - 0.539020093720453`; AR intervals of the constants: [-0.849, -0.454]; [-10, 0.114] unbounded; [0.166, 0.272]; [-0.0223, -0.0136]; S of the selection 25.8 vs 36.4; 217 s.
  - constant c1: the AR interval reaches the bound 10
  - not rejected (S = 27.4 <= 36.4), 0.30 sd away: (0.157726957226073 - 0.63322824234305/Max(2.26154432155042, x0))/Max(0.767125448320574, x0 - 5.47535115
- **leisure**: plain PySR picks `x0*0.0029685427535296044`; sieve J = 5; MMSC-BIC alone picks `2.38078920154442e-6/(5.29478628221948e-5 + exp(-1.57293775043919*x0))`; AR intervals of the constants: ; S of the selection 43.6 vs 36.4; 242 s.
  - the selected formula fails the moment conditions (S = 43.6 > 36.4)
  - not rejected (S = 22.5 <= 36.4), 0.24 sd away: 2.6385115919157*x0*log(x0) - 2.93331879378478*x0**1.34702090911269 + 4.4374686547375 - 3.99060737948023

## With members under 18 (n = 17568, K = 26)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food_home | 404 | `Max(0.121882723311808, 1.51589230845336 - 0.198003137843435*Max(4.93170076678038, x0))` (distill) | same | same | decreasing | weakly identified (5/37 not rejected, farthest 0.06 sd) | 53.1 vs 38.9: **rejected** | 50.3 vs 38.9: **rejected** | 0.009, [nan, nan] (unbounded) |
| food_away | 404 | `0.032938799608451*x0 - 0.143779717435312` (plain+templates) | same | none | increasing | rejected (0/31 not rejected, farthest 0.00 sd) | 41.7 vs 38.9: **rejected** | 41.3 vs 38.9: **rejected** | -0.001, [nan, nan] (unbounded) |
| clothing | 404 | `log(x0**0.0243788641143251)` (plain) | same | `-0.0672270730080499*x0*log(x0) + 0.373279899622478*log(x0)**2 - 0.456378847643695 + 10.0*exp(-x0)` | increasing | rejected (5/30 not rejected, farthest 0.78 sd) | 55.6 vs 38.9: **rejected** | 54.5 vs 38.9: **rejected** | -0.001, [nan, nan] (unbounded) |
| energy | 404 | `-0.096377792597099 - 7.80807689604536*exp(-x0) + 0.978220381847179/x0` (distill) | same | same | hump | weakly identified (20/40 not rejected, farthest 0.39 sd) | 68.8 vs 38.9: **rejected** | 40.5 vs 38.9: **rejected** | -0.006, [nan, nan] (unbounded) |
| public_transport | 404 | `Max(1.65844020226404, x0 - 4.44055959724336)**(-6.09556370040212)` (distill) | same | same | U-shaped | weakly identified (13/36 not rejected, farthest 0.46 sd) | 65.2 vs 38.9: **rejected** | 48.8 vs 38.9: **rejected** | -0.008, [nan, nan] (unbounded) |
| vehicle_fuel | 404 | `Max(-2.48984424144783, x0*(x0*(0.305839332188694 - 0.0186925892641282*x0) - 1.56435808447496)) + 2.50480092562437` (distill) | same | none | increasing | rejected (0/30 not rejected, farthest 0.00 sd) | 123.9 vs 38.9: **rejected** | 89.1 vs 38.9: **rejected** | -0.025, [nan, nan] (unbounded) |
| communications | 404 | `(x0 - 4.2613700048199)*exp(-0.513039404485701*x0) - 0.026529885812924` (distill) | same | same | increasing | identified (3/25 not rejected, farthest 0.05 sd) | 210.7 vs 38.9: **rejected** | 40.2 vs 38.9: **rejected** | -0.015, [nan, nan] (unbounded) |
| leisure | 404 | `3.14621759686671e-5*x0**3.43127010987997` (templates) | `0.000725248946549895*x0**2 - 0.0109378488029326` | `Max(0.00857039820253484, 0.0700825264494092*log(x0) - 0.110492226922997)` | increasing | rejected (11/33 not rejected, farthest 0.29 sd) | 45.7 vs 38.9: **rejected** | 40.3 vs 38.9: **rejected** | 0.002, [nan, nan] (unbounded) |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food_home**: plain PySR picks `0.8402602758897142**x0`; sieve J = 6; MMSC-BIC alone picks `(0.861617636701609**x0*Max(log(x0), log(1.26430987162503*x0)))**x0`; AR intervals of the constants: [0.0492, 0.161]; [1.39, 1.75]; [-0.237, -0.176]; [-10, 5.29] unbounded; S of the selection 22.4 vs 38.9; 352 s.
  - constant c3: the AR interval reaches the bound 10
- **food_away**: plain PySR picks `x0*0.031001928101893738 - 0.13180602420459073`; sieve J = 8; MMSC-BIC alone picks `0.0547643435760991*log(x0)**2 - 0.121472995339199`; AR intervals of the constants: ; S of the selection 43.7 vs 38.9; 218 s.
  - the selected formula fails the moment conditions (S = 43.7 > 38.9)
- **clothing**: plain PySR picks `log(x0**0.024564084309822487)`; sieve J = 6; MMSC-BIC alone picks `-0.0672270730080499*x0*log(x0) + 0.373279899622478*log(x0)**2 - 0.456378847643695 + 10.0*exp(-x0)`; AR intervals of the constants: ; S of the selection 59.6 vs 38.9; 209 s.
  - the selected formula fails the moment conditions (S = 59.6 > 38.9)
  - not rejected (S = 22.7 <= 38.9), 0.78 sd away: 0.691589180760715*x0**2 + 7.71827019887648*x0*log(x0) - 7.2927888578735*x0**1.54350686466322 + 8.017825
- **energy**: plain PySR picks `0.26294254064997585/x0`; sieve J = 4; MMSC-BIC alone picks `-0.096377792597099 - 7.80807689604536*exp(-x0) + 0.978220381847179/x0`; AR intervals of the constants: [-0.142, -0.0425]; [0.602, 1.29]; [-10, -4.32] unbounded; S of the selection 25.9 vs 38.9; 445 s.
  - constant c2: the AR interval reaches the bound 10
  - not rejected (S = 19.7 <= 38.9), 0.39 sd away: 1/(x0**1.4802635316069*Max(1.04398813103066, 5.36918661040854/x0)**9.99999999971148)
- **public_transport**: plain PySR picks `0.21999602718288586/x0`; sieve J = 7; MMSC-BIC alone picks `Max(1.65844020226404, x0 - 4.44055959724336)**(-6.09556370040212)`; AR intervals of the constants: [1.35, 2.26]; [-4.99, -3.55]; [-10, -3.76] unbounded; S of the selection 21.2 vs 38.9; 423 s.
  - constant c2: the AR interval reaches the bound 10
  - not rejected (S = 37.4 <= 38.9), 0.46 sd away: 9.15122241683299*sqrt(x0) - 2.58559334117597*log(x0)**2 - 2.26350793923129*log(x0) - 9.99999999999995 -
- **vehicle_fuel**: plain PySR picks `x0*0.012072310807113282`; sieve J = 7; MMSC-BIC alone picks `Max(-2.48984424144783, x0*(x0*(0.305839332188694 - 0.0186925892641282*x0) - 1.56435808447496)) + 2.50480092562437`; AR intervals of the constants: ; S of the selection 46.1 vs 38.9; 121 s.
  - the selected formula fails the moment conditions (S = 46.1 > 38.9)
- **communications**: plain PySR picks `x0*(0.21569287014250352 - 0.07841514883313591*log(x0)) - 0.4035377750949751`; sieve J = 4; MMSC-BIC alone picks `-0.00136018067960145*x0**2 + 0.124172793474937 - 8.82572997647613*exp(-x0)`; AR intervals of the constants: [-0.077, 0.00499]; [-4.56, -3.96]; [-0.568, -0.458]; S of the selection 34.2 vs 38.9; 139 s.
- **leisure**: plain PySR picks `x0*0.002429331128030943`; sieve J = 5; MMSC-BIC alone picks `Max(0.0441911779431601, 0.575482834940237*log(x0) - 0.93896978636022)/x0`; AR intervals of the constants: ; S of the selection 46.2 vs 38.9; 314 s.
  - the selected formula fails the moment conditions (S = 46.2 > 38.9)
  - not rejected (S = 37.0 <= 38.9), 0.29 sd away: Max(0.0441911779431601, 0.575482834940237*log(x0) - 0.93896978636022)/x0

