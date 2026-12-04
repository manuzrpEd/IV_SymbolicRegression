# Phase 6: Engel curves on the FES 1995 extract of Blundell, Chen & Kristensen (2007)

Source: `data\engel95.csv`: the `Engel95` data of the R package `np` (FES 1995; BCK 2007), 1655 couples, 628 without children and 1027 with; instrument `logwages`. Candidates: plain PySR, PySR distilled from the sieve-2SLS curve, the library path and the template library, pooled; selection by BIC + structure (w = 0.5); K spline instruments in the head's log earnings. 'Search only' is the same selection without the templates. The S tests are Proposition 5's (χ² with K degrees of freedom, valid without a rank condition); the AR interval for the quadratic term is the projection interval around the S minimizer. Shape: the selected curve at the 10th, 50th and 90th percentiles of log expenditure.

## All couples (n = 1655, K = 12)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food | 59 | `0.746574350332319**x0` (plain+distill) | same | same | decreasing | weakly identified (24/25 not rejected, farthest 0.54 sd) | 9.4 vs 21.0: not rejected | 8.4 vs 21.0: not rejected | -0.020, [-0.115, 0.061] |
| catering | 59 | `0.0796861991434350` (plain+distill) | same | same | flat | weakly identified (28/28 not rejected, farthest 0.91 sd) | 19.0 vs 21.0: not rejected | 14.9 vs 21.0: not rejected | -0.024, [-0.053, 0.008] |
| alcohol | 59 | `0.193328714640725 - 0.0250378515763853*x0` (templates) | `0.123454163150768 - 0.00222538480483756*x0**2` | same | decreasing | weakly identified (27/34 not rejected, farthest 0.84 sd) | 13.1 vs 21.0: not rejected | 11.5 vs 21.0: not rejected | -0.015, [-0.069, 0.021] |
| fuel | 59 | `log(x0)**(-5.30757959021908)` (distill) | same | same | decreasing | weakly identified (27/31 not rejected, farthest 0.33 sd) | 16.6 vs 21.0: not rejected | 6.9 vs 21.0: not rejected | 0.026, [-0.005, 0.083] |
| motor | 59 | `0.692679885384649**x0` (plain) | same | `0.0145320301325202/Max(0.0974839966793901, x0 - 5.86741814699676)` | decreasing | rejected (4/29 not rejected, farthest 1.02 sd) | 29.5 vs 21.0: **rejected** | 16.5 vs 21.0: not rejected | -0.086, [-0.174, -0.031] **excludes 0** |
| fares | 59 | `0.0148860722053605` (plain+distill) | same | `0.00276861079045504*x0` | flat | rejected (36/37 not rejected, farthest 1.79 sd) | 16.5 vs 21.0: not rejected | 13.2 vs 21.0: not rejected | 0.024, [-0.010, 0.088] |
| leisure | 59 | `0.000511279384242743*exp(x0)` (plain) | same | same | increasing | weakly identified (29/34 not rejected, farthest 0.25 sd) | 12.7 vs 21.0: not rejected | 10.9 vs 21.0: not rejected | 0.043, [-0.067, 0.122] |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food**: plain PySR picks `0.7472962643672594**x0`; sieve J = 4; MMSC-BIC alone picks `0.746574350332319**x0`; AR intervals of the constants: [0.742, 0.751]; S of the selection 11.6 vs 21.0; 7 s.
  - not rejected (S = 5.9 <= 21.0), 0.54 sd away: Max(0.126476089483991, x0*(x0*(0.979937904649029 - 0.0652586403333658*x0) - 4.91452052765588) + 8.459541
  - not rejected (S = 5.5 <= 21.0), 0.49 sd away: x0*(x0*(0.0213341707621405*x0 - 0.37459686117177) + 2.10447266979321) - 3.58636915537736
- **catering**: plain PySR picks `0.033361006980798066/Max(0.40834197215939677, 0.8498357727896769**x0)`; sieve J = 4; MMSC-BIC alone picks `0.0796861991434350`; AR intervals of the constants: [0.0781, 0.0817]; S of the selection 19.4 vs 21.0; 10 s.
  - not rejected (S = 14.8 <= 21.0), 0.91 sd away: 3.38243522426541*sqrt(x0) - 0.0372469810974813*x0**2 - 8.51238029981889 - 6.48978991164368*exp(-x0) + 9
  - not rejected (S = 14.9 <= 21.0), 0.91 sd away: -0.0119701724928289*x0**2 + 1.3846293290796 + 9.99999999999932*exp(-x0) - 5.38068960760837/x0
- **alcohol**: plain PySR picks `exp(x0*(-0.839054602190584) - Max(-2.0435205579015063, 3.694227646017447 - x0))`; sieve J = 4; MMSC-BIC alone picks `0.465735070012126*x0**2*exp(-Max(5.13764202427681, x0))`; AR intervals of the constants: [0.12, 0.278]; [-0.0404, -0.0117]; S of the selection 13.2 vs 21.0; 34 s.
  - not rejected (S = 9.9 <= 21.0), 0.84 sd away: exp(-0.857464333423097*x0 - 2.23044808281593*Max(-0.847440172470731, 4.27090133346866 - x0))
  - not rejected (S = 9.8 <= 21.0), 0.47 sd away: 9.99994679505457*sqrt(x0) + 7.44622975966959*x0**2 + 5.56961280587092*x0*log(x0) - 5.37595821052321*x0 -
- **fuel**: plain PySR picks `0.6023993124834137**x0`; sieve J = 6; MMSC-BIC alone picks `log(x0)**(-5.30757959021908)`; AR intervals of the constants: [-5.38, -5.24]; S of the selection 10.4 vs 21.0; 42 s.
  - not rejected (S = 8.0 <= 21.0), 0.33 sd away: Max(0.0509268769347917, (0.905102460788762**x0)**x0)
  - not rejected (S = 13.6 <= 21.0), 0.30 sd away: Max(x0**(-1.64819213439065), 10.0*exp(-x0))
- **motor**: plain PySR picks `0.6930725065654605**x0`; sieve J = 4; MMSC-BIC alone picks `0.0145320301325202/Max(0.0974839966793901, x0 - 5.86741814699676)`; AR intervals of the constants: ; S of the selection 34.5 vs 21.0; 17 s.
  - the selected formula fails the moment conditions (S = 34.5 > 21.0)
  - not rejected (S = 14.0 <= 21.0), 1.02 sd away: -0.0917295748299225 + 0.163658205402893/Max(0.678838976447863, x0 - 5.14465040876596)
- **fares**: plain PySR picks `x0*0.003084877784529922`; sieve J = 4; MMSC-BIC alone picks `(0.0847487301599255*x0)**x0`; AR intervals of the constants: ; S of the selection 21.3 vs 21.0; 74 s.
  - the selected formula fails the moment conditions (S = 21.3 > 21.0)
  - not rejected (S = 11.3 <= 21.0), 1.79 sd away: -3.97052031448851*sqrt(x0) - 3.80117088503211*x0**2 - 8.26856138979431*x0*log(x0) + 9.99999998714709*x0
- **leisure**: plain PySR picks `exp(x0 - 1*7.592389554911396)`; sieve J = 4; MMSC-BIC alone picks `0.000511279384242743*exp(x0)`; AR intervals of the constants: [0.000479, 0.000544]; S of the selection 13.0 vs 21.0; 29 s.
  - not rejected (S = 11.0 <= 21.0), 0.25 sd away: Max(0.0767303693618014, (x0 - 5.00766498844487)/log(9.99999999999001*x0 + 9.99999999999642))
  - not rejected (S = 7.8 <= 21.0), 0.24 sd away: Max(0.069216519154793, (x0 - 4.90197784617312)/log(-5.58874574635334*x0 + 2.38992834600834*x0**2.3578164

## No children (n = 628, K = 9)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food | 31 | `-0.278989965559466*x0 + log(x0)` (distill) | same | same | decreasing | weakly identified (22/27 not rejected, farthest 0.36 sd) | 7.5 vs 16.9: not rejected | 5.3 vs 16.9: not rejected | -0.048, [-0.168, 0.072] |
| catering | 31 | `0.0814787200670858` (plain+distill) | same | same | flat | weakly identified (28/28 not rejected, farthest 2.23 sd) | 11.9 vs 16.9: not rejected | 10.8 vs 16.9: not rejected | -0.023, [-0.068, 0.022] |
| alcohol | 31 | `0.0686484126074985` (plain+distill) | same | same | flat | weakly identified (28/30 not rejected, farthest 2.58 sd) | 13.6 vs 16.9: not rejected | 4.8 vs 16.9: not rejected | -0.063, [-0.141, 0.016] |
| fuel | 31 | `log(x0)**(-5.49989422038209)` (distill) | same | same | decreasing | identified (31/32 not rejected, farthest 0.18 sd) | 8.1 vs 16.9: not rejected | 6.6 vs 16.9: not rejected | 0.016, [-0.033, 0.080] |
| motor | 31 | `0.699301315192461**x0` (plain) | same | same | decreasing | weakly identified (25/28 not rejected, farthest 0.85 sd) | 7.3 vs 16.9: not rejected | 4.4 vs 16.9: not rejected | -0.076, [-0.141, -0.010] **excludes 0** |
| fares | 31 | `Max(0.018754505974268, 6.17571561567267 - 1.53211171817028*x0)` (distill) | same | same | flat | weakly identified (34/40 not rejected, farthest 0.74 sd) | 11.0 vs 16.9: not rejected | 10.2 vs 16.9: not rejected | 0.055, [-0.036, 0.102] |
| leisure | 31 | `0.000555652950018063*exp(x0)` (plain+distill) | same | same | increasing | weakly identified (20/24 not rejected, farthest 0.25 sd) | 3.8 vs 16.9: not rejected | 2.0 vs 16.9: not rejected | 0.058, [-0.062, 0.178] |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food**: plain PySR picks `0.7246899223206379**x0`; sieve J = 5; MMSC-BIC alone picks `-0.278989965559466*x0 + log(x0)`; AR intervals of the constants: [-0.281, -0.277]; S of the selection 6.2 vs 16.9; 8 s.
  - not rejected (S = 4.8 <= 16.9), 0.36 sd away: Max(-1.712344036129, -0.95524288951232*Max(1.64556637664168, log(x0))) + 1.79777039961823
  - not rejected (S = 4.7 <= 16.9), 0.34 sd away: Max(-1.79371519791307, -0.954866822798755*Max(1.64532147237356, log(x0))) + Max(1.79712874172568, log(x0
- **catering**: plain PySR picks `-1*0.17331562522569444 + 1.5160489069574945/Max(5.876889959474346, x0)`; sieve J = 4; MMSC-BIC alone picks `0.0814787200670858`; AR intervals of the constants: [0.0763, 0.0869]; S of the selection 12.0 vs 16.9; 10 s.
  - not rejected (S = 9.1 <= 16.9), 2.23 sd away: 0.682847571159615*sqrt(x0) - 0.204870625801741*x0**2 + 0.924249729798476*x0*log(x0) - 5.83541263114419 +
  - not rejected (S = 9.7 <= 16.9), 1.27 sd away: 4.42294891263477*sqrt(x0) - 0.0575893637495883*x0**2 - 10.0 + 10.0*exp(-x0) + 7.80112058777603/x0
- **alcohol**: plain PySR picks `-(x0*0.15650171765214066 - 1.7500219898765181) - 4.465187002621463/x0`; sieve J = 4; MMSC-BIC alone picks `x0**2*(-0.0117163246845425*x0 + 0.124427009885384 - 0.31421076724172/x0)`; AR intervals of the constants: [0.0686, 0.072]; S of the selection 16.6 vs 16.9; 10 s.
  - not rejected (S = 3.9 <= 16.9), 2.58 sd away: 2.70977932766018*sqrt(x0) - 0.211395246263396*x0**2 + 0.783685956982286*x0*log(x0) - 9.07698072892748 + 
  - not rejected (S = 3.9 <= 16.9), 2.52 sd away: x0*(x0*(1.26725234621799 - 0.421255159537196*log(x0)) - 3.71952954043447) + 3.93667847990648
- **fuel**: plain PySR picks `0.5926883626242004**x0`; sieve J = 4; MMSC-BIC alone picks `log(x0)**(-5.49989422038209)`; AR intervals of the constants: [-5.64, -5.39]; S of the selection 7.0 vs 16.9; 30 s.
- **motor**: plain PySR picks `(x0*21.023318375815606 - 79.40890665502387)/exp(x0)`; sieve J = 4; MMSC-BIC alone picks `0.161239017930658 - 5.76175630538403e-7*x0**x0`; AR intervals of the constants: [0.69, 0.71]; S of the selection 8.4 vs 16.9; 7 s.
  - not rejected (S = 11.3 <= 16.9), 0.85 sd away: Max(0.1468831446447, (x0*(9.99999999 - 5.41437469184815*x0) - 9.99999999)*exp(-x0))
  - not rejected (S = 11.3 <= 16.9), 0.85 sd away: 0.146883144652320
- **fares**: plain PySR picks `23.245785266016775/(1348.2661197882292 - exp(x0))`; sieve J = 5; MMSC-BIC alone picks `Max(0.00353067167821636*x0, 6.90060467751895 - 1.71638792151455*x0)`; AR intervals of the constants: [0.0134, 0.0239]; [-10, 5.2] unbounded; [-10, -0.823] unbounded; S of the selection 10.5 vs 16.9; 36 s.
  - constant c1: the AR interval reaches the bound 10
  - constant c2: the AR interval reaches the bound 10
- **leisure**: plain PySR picks `exp(x0)*0.0005564168326433054`; sieve J = 4; MMSC-BIC alone picks `0.000555652950018063*exp(x0)`; AR intervals of the constants: [0.000479, 0.000635]; S of the selection 2.1 vs 16.9; 6 s.
  - not rejected (S = 4.2 <= 16.9), 0.25 sd away: 0.545894487677134*log(x0) - 0.780293085576964
  - not rejected (S = 3.8 <= 16.9), 0.21 sd away: 0.110327398064532*x0 - 0.457298822760727

## With children (n = 1027, K = 10)

| Share | First-stage F | Selected: pooled + BIC + structure | Search only | Within the confidence set | Shape | Identification | Working–Leser: S | Quadratic: S | Quadratic term c: estimate, AR 95% interval |
|---|---|---|---|---|---|---|---|---|---|
| food | 45 | `0.75946304590982**x0` (plain+distill) | same | same | decreasing | weakly identified (32/33 not rejected, farthest 0.65 sd) | 5.8 vs 18.3: not rejected | 5.8 vs 18.3: not rejected | -0.002, [-0.060, 0.055] |
| catering | 45 | `0.0783633631674670` (plain+distill) | same | same | flat | weakly identified (27/28 not rejected, farthest 1.39 sd) | 11.3 vs 18.3: not rejected | 9.5 vs 18.3: not rejected | -0.025, [-0.076, 0.008] |
| alcohol | 45 | `x0**(-1.79625096109737)` (distill) | same | same | decreasing | weakly identified (30/33 not rejected, farthest 0.83 sd) | 14.0 vs 18.3: not rejected | 14.0 vs 18.3: not rejected | -0.000, [-0.028, 0.056] |
| fuel | 45 | `log(x0)**(-5.20798772303119)` (distill) | same | same | decreasing | weakly identified (31/34 not rejected, farthest 0.34 sd) | 18.4 vs 18.3: **rejected** | 4.7 vs 18.3: not rejected | 0.036, [0.000, 0.084] **excludes 0** |
| motor | 45 | `0.68772213522661**x0` (plain+distill) | same | `0.0148612354238809/Max(0.102724965943249, x0 - 5.79027469846505)` | decreasing | rejected (16/30 not rejected, farthest 1.48 sd) | 25.8 vs 18.3: **rejected** | 13.1 vs 18.3: not rejected | -0.196, [-0.256, -0.078] **excludes 0** |
| fares | 45 | `4.67811326023423e-5*exp(x0)` (distill) | same | same | increasing | weakly identified (40/44 not rejected, farthest 1.43 sd) | 13.4 vs 18.3: not rejected | 10.6 vs 18.3: not rejected | 0.045, [-0.015, 0.146] |
| leisure | 45 | `0.000484503839025634*exp(x0)` (plain) | same | same | increasing | weakly identified (29/33 not rejected, farthest 0.38 sd) | 9.8 vs 18.3: not rejected | 9.0 vs 18.3: not rejected | 0.040, [-0.062, 0.142] |

Details: plain PySR's own pick (the shape of E[share | log expenditure]); the sieve-2SLS curve's J; the AR intervals of the selected formula's constants; the reasons of the identification report.

- **food**: plain PySR picks `0.7604682825376219**x0`; sieve J = 4; MMSC-BIC alone picks `log(x0)**(-2.85554968163151)`; AR intervals of the constants: [0.754, 0.765]; S of the selection 7.2 vs 18.3; 32 s.
  - not rejected (S = 3.6 <= 18.3), 0.65 sd away: Max(0.155560699434635, Max(2.23175147190234, x0 - 3.17386930967435)**(-1.72095128264287))
  - not rejected (S = 4.4 <= 18.3), 0.44 sd away: Max(2.65541259607252, 0.508868823663964*x0, x0 - 2.5936479622852)**(-1.40025592338523)
- **catering**: plain PySR picks `-0.20058243384783664*x0 + 1.1398648954565629*log(x0) - 0.7577502094239483`; sieve J = 4; MMSC-BIC alone picks `0.046332974501109*log(x0)`; AR intervals of the constants: [0.0742, 0.083]; S of the selection 11.9 vs 18.3; 23 s.
  - not rejected (S = 7.0 <= 18.3), 1.39 sd away: -7.35277975108345*sqrt(x0) - 8.36601066982072*x0**2 + 0.333187851614547*x0*log(x0) + 8.89504556184153*x0
  - not rejected (S = 7.4 <= 18.3), 1.19 sd away: -9.9999999427489*sqrt(x0) - 0.407659035584923*x0**2 + 2.58985147388021*x0*log(x0) + 9.73777347481633 + 6
- **alcohol**: plain PySR picks `0.08911950035719386/(-x0 + Max(5.293827095532389, x0) + 1.7143849633292283)`; sieve J = 4; MMSC-BIC alone picks `x0**(-1.79625096109737)`; AR intervals of the constants: [-1.83, -1.75]; S of the selection 14.7 vs 18.3; 29 s.
  - not rejected (S = 12.4 <= 18.3), 0.83 sd away: 0.139283034585193/(Max(x0, 3.86039762104593 - log(x0 - 4.45482877699675)) - 2.56480171244211)
  - not rejected (S = 14.4 <= 18.3), 0.57 sd away: -3.60471974792162*sqrt(x0) + 0.196142470397337*x0**2 - 3.42530754054657*x0*log(x0) + 9.98686730005448*x
- **fuel**: plain PySR picks `0.6082422436241917**x0`; sieve J = 6; MMSC-BIC alone picks `log(x0)**(-5.20798772303119)`; AR intervals of the constants: [-5.27, -5.13]; S of the selection 10.3 vs 18.3; 23 s.
  - not rejected (S = 4.2 <= 18.3), 0.34 sd away: 9.04917474156654*sqrt(x0) + 9.24201171490141*x0**2 + 2.07807375529799*x0*log(x0) - 7.68299376529469*x0 -
  - not rejected (S = 4.2 <= 18.3), 0.33 sd away: -6.3355815914712*sqrt(x0) - 0.242014482864866*x0**2 + 9.99999995631701*x0 - 9.74747306418336*log(x0)**2 
- **motor**: plain PySR picks `0.6878555589096563**x0`; sieve J = 4; MMSC-BIC alone picks `0.0148612354238809/Max(0.102724965943249, x0 - 5.79027469846505)`; AR intervals of the constants: ; S of the selection 32.8 vs 18.3; 39 s.
  - the selected formula fails the moment conditions (S = 32.8 > 18.3)
  - not rejected (S = 14.8 <= 18.3), 1.48 sd away: 4.02321367643731*x0**2 + 6.17505402902421*x0*log(x0) + 5.06734817954662*x0 - 9.9999999891478*x0**1.7723
- **fares**: plain PySR picks `x0*0.002531867753509057`; sieve J = 4; MMSC-BIC alone picks `4.67811326023423e-5*exp(x0)`; AR intervals of the constants: [3.99e-05, 5.69e-05]; S of the selection 13.9 vs 18.3; 65 s.
  - not rejected (S = 3.6 <= 18.3), 1.43 sd away: x0*(x0*(0.902469219714997 - 0.0513429631876741*x0) - 5.22762523131122) + 10.0
  - not rejected (S = 12.1 <= 18.3), 1.26 sd away: 0.0135721574203502*x0**2 - 0.141903246529032*x0 + 0.379812115291832
- **leisure**: plain PySR picks `exp(x0)*0.00047336598275796854`; sieve J = 4; MMSC-BIC alone picks `0.000484503839025634*exp(x0)`; AR intervals of the constants: [0.000447, 0.00052]; S of the selection 11.4 vs 18.3; 37 s.
  - not rejected (S = 15.1 <= 18.3), 0.38 sd away: log(x0) - 1.56616221417235
  - not rejected (S = 7.1 <= 18.3), 0.30 sd away: Max(1.64996582053564 - log(x0), log(x0 - 0.360878880792954) - 1.51191364042913)

