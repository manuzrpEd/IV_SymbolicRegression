# Shape of the selected formulas in the Engel application (post hoc)

Written by `experiments/phase39_shape.py` from the records. Grid: 400 points equally spaced in log x between the 1st and the 99th percentile of x in the whole sample. Share: smallest and largest value on the grid. Elasticity: of the good with respect to expenditure.

| sample | share | unit | reported | formula | share min | share max | in [0, 1] | monotone | elasticity min | elasticity max | elasticity in (0, 1) |
|---|---|---|---|---|---:|---:|---|---|---:|---:|---|
| British, 1980-82 | wfood | all | yes | `0.358146650925368 - 0.130829411282145*log(x0)` | 0.219 | 0.464 | yes | decreasing | 0.40 | 0.72 | yes |
| British, 1995 | food | all | yes | `0.667408689670811/(x0 + 2.16564782870507)` | 0.124 | 0.262 | yes | decreasing | 0.40 | 0.85 | yes |
| Italian, 2010 | w | all | yes | `(0.295899610056284*x0**0.356979238718421)**x0` | 0.077 | 0.583 | yes | decreasing | -0.43 | 0.58 | no |
| British, 1995 | catering | all | yes | `0.20616416477883/(x0 + 3.97794602550992*exp(-x0))` | 0.061 | 0.087 | yes | no | 0.20 | 1.26 | no |
| British, 1995 | alcohol | all | yes | `0.211574870971768*exp(-1.26275973000853**x0)` | 0.025 | 0.071 | yes | decreasing | -0.60 | 0.90 | no |
| British, 1995 | fuel | all | yes | `0.0639492415259994/x0**0.535580966222608` | 0.034 | 0.106 | yes | decreasing | 0.46 | 0.46 | yes |
| British, 1995 | motor | all | no | `0.511657155052293*exp(-Max(1.26588578066248**x0, 0.165190172229607/x0**2))` | 0.060 | 0.171 | yes | no | -0.63 | 3.22 | no |
| British, 1995 | fares | all | yes | `0.0143317163270621*x0` | 0.006 | 0.046 | yes | increasing | 2.00 | 2.00 | no |
| British, 1995 | leisure | all | yes | `0.0333498494847409/(0.0880918811000809 + exp(-1.5380635076427*x0))` | 0.052 | 0.351 | yes | increasing | 1.36 | 2.23 | no |
| British, 1980-82 | wfuel | all | no | `Max(0.080872500376403, 0.0829534947520939/x0**x0)` | 0.081 | 0.119 | yes | no | -0.05 | 1.00 | no |
| British, 1980-82 | wcloth | all | yes | `x0/(exp(x0) + 6.4359714078085)` | 0.056 | 0.145 | yes | no | -0.13 | 1.91 | no |
| British, 1980-82 | walc | all | yes | `0.114990787190868*x0*exp(-0.604602045442067*x0)` | 0.039 | 0.070 | yes | no | 0.25 | 1.73 | no |
| British, 1980-82 | wtrans | all | no | `0.104202929318959*exp(0.212780558701303*x0)` | 0.115 | 0.193 | yes | increasing | 1.09 | 1.61 | no |
| British, 1980-82 | wother | all | no | `0.209421045442785*log(x0 + 2.27015695353764)` | 0.209 | 0.344 | yes | increasing | 1.16 | 1.34 | no |
| British, 1995 | food | kids1 | yes | `0.772016611357901/(x0 + 2.34112938101014)` | 0.139 | 0.283 | yes | decreasing | 0.42 | 0.86 | yes |
| British, 1995 | food | kids0 | yes | `0.247758220612934*exp(-0.348908686520915/x0)/x0` | 0.069 | 0.260 | yes | decreasing | 0.11 | 0.90 | yes |
| British, 1980-82 | wfood | nk1 | yes | `0.120473978073178*exp(x0**(-0.418546537501979))` | 0.229 | 0.491 | yes | decreasing | 0.41 | 0.73 | yes |
| Italian, 2010 | w | nokids | yes | `0.659306422298807*exp(-x0)` | 0.027 | 0.471 | yes | decreasing | -2.19 | 0.66 | no |
| British, 1980-82 | wfood | nk2 | yes | `1.12233443219768/(x0 + 2.00661631728473)` | 0.229 | 0.458 | yes | decreasing | 0.41 | 0.82 | yes |
| Italian, 2010 | w | onekid | yes | `0.794829164739812*exp(-x0)` | 0.033 | 0.568 | yes | decreasing | -2.19 | 0.66 | no |
| Italian, 2010 | w | morekids | yes | `0.448944480344956/(x0 + 0.428099029892083)` | 0.124 | 0.588 | yes | decreasing | 0.12 | 0.56 | yes |
| British, 1995 | food | split1a | yes | `(x0*(0.0660586557540589*x0)**x0)**0.565107860900111` | 0.116 | 0.262 | yes | decreasing | 0.41 | 0.98 | yes |
| British, 1995 | food | split1b | yes | `0.814626041771538/(x0 + 2.91420823204081)` | 0.133 | 0.247 | yes | decreasing | 0.47 | 0.88 | yes |
| Italian, 2010 | w | split1a | yes | `0.823687327012947*exp(-x0)` | 0.034 | 0.589 | yes | decreasing | -2.19 | 0.66 | no |
| Italian, 2010 | w | split1b | yes | `(1.14711580891863 - 0.858431198880171**x0)**x0` | 0.134 | 0.580 | yes | decreasing | 0.19 | 0.78 | yes |
| British, 1980-82 | wfood | split1a | yes | `0.0330296637786072 + Max(Max(0.546424784687006, x0)/x0, log(x0))/(x0 + 2.08556795287241)` | 0.241 | 0.519 | yes | no | -0.11 | 1.37 | no |
| British, 1980-82 | wfood | split1b | yes | `0.359180188317298 - 0.137257628601692*log(x0)` | 0.214 | 0.470 | yes | decreasing | 0.36 | 0.71 | yes |
| Italian, 2010 | w | split2a | yes | `(x0 + 0.967829483231973)**(-1.79820071723929)` | 0.077 | 0.621 | yes | decreasing | -0.38 | 0.54 | no |
| Italian, 2010 | w | split2b | yes | `Max(0.19477563503184, 0.767814300724749*exp(-x0))` | 0.195 | 0.549 | yes | no | -0.37 | 1.00 | no |
| British, 1995 | food | split2a | yes | `0.388366359587473*exp(-0.576514123707869/x0)/x0` | 0.101 | 0.248 | yes | no | 0.18 | 1.49 | no |
| British, 1995 | food | split2b | yes | `0.678078965773098/(x0 + 2.2361101277943)` | 0.124 | 0.259 | yes | decreasing | 0.41 | 0.85 | yes |
| British, 1980-82 | wfood | split2a | yes | `Max(0.218426012610895**x0, 0.463818587081295*0.764403963145969**x0)` | 0.213 | 0.509 | yes | decreasing | 0.07 | 0.83 | yes |
| British, 1980-82 | wfood | split2b | yes | `0.961850037525443/(x0 + 1.64453405972127)` | 0.212 | 0.460 | yes | decreasing | 0.36 | 0.79 | yes |
| British, 1995 | food | split3a | yes | `0.208398055683578 - 0.0581752597124781*log(x0)` | 0.140 | 0.264 | yes | decreasing | 0.59 | 0.78 | yes |
| British, 1995 | food | split3b | yes | `0.42948371059867/(x0**(-0.314919266159104) + x0)` | 0.110 | 0.248 | yes | no | 0.23 | 1.02 | no |
| Italian, 2010 | w | split3a | yes | `0.831692139912155*exp(-x0)` | 0.034 | 0.595 | yes | decreasing | -2.19 | 0.66 | no |
| Italian, 2010 | w | split3b | yes | `0.288505147181147**x0 + log(x0**0.0941298336352527)` | 0.127 | 0.556 | yes | no | -0.02 | 1.15 | no |
| British, 1980-82 | wfood | split3a | yes | `Max(0.995146841769464, 0.514098695119196/x0)/(x0 + 1.77988271813759)` | 0.213 | 0.520 | yes | decreasing | -0.22 | 0.77 | no |
| British, 1980-82 | wfood | split3b | yes | `0.357935963110722 - 0.116809147314746*log(x0)` | 0.234 | 0.453 | yes | decreasing | 0.50 | 0.74 | yes |
| Italian, 2010 | w | split4a | yes | `0.342784967852238/(x0 + 0.193102058148371)` | 0.101 | 0.648 | yes | decreasing | 0.06 | 0.37 | yes |
| Italian, 2010 | w | split4b | yes | `0.321745508287295/(x0 + 0.0891832145413336/x0)` | 0.100 | 0.535 | yes | decreasing | 0.02 | 0.88 | yes |
| British, 1980-82 | wfood | split4a | yes | `0.426475861991334/(x0*exp(x0))**0.173269380751648` | 0.215 | 0.454 | yes | decreasing | 0.33 | 0.75 | yes |
| British, 1980-82 | wfood | split4b | yes | `x0**(-0.13750755011335) - 0.642483645952675` | 0.222 | 0.475 | yes | decreasing | 0.46 | 0.68 | yes |
| British, 1995 | food | split4a | yes | `0.621705386905745/(x0 + 1.96185666199661)` | 0.120 | 0.265 | yes | decreasing | 0.38 | 0.84 | yes |
| British, 1995 | food | split4b | yes | `0.685912951175441/(x0 + 2.24045528973672)` | 0.125 | 0.261 | yes | decreasing | 0.41 | 0.85 | yes |
| British, 1995 | food | split5a | yes | `0.389559075427034/(Max(0.76712012443433, x0) + 0.809773119664505)` | 0.096 | 0.247 | yes | no | 0.20 | 1.00 | no |
| British, 1995 | food | split5b | yes | `0.56870330989414*exp(-x0**0.235659387362542)` | 0.152 | 0.256 | yes | decreasing | 0.69 | 0.81 | yes |
| Italian, 2010 | w | split5a | yes | `exp(-x0)*Max(0.818324472699008, x0 - 0.98776526112762)` | 0.091 | 0.585 | yes | no | -0.81 | 1.38 | no |
| Italian, 2010 | w | split5b | yes | `0.364744917070646/(x0 + 0.275374014336844)` | 0.105 | 0.597 | yes | decreasing | 0.08 | 0.45 | yes |
| British, 1980-82 | wfood | split5a | yes | `0.471596608094783*exp(-0.267945332167798*x0)` | 0.217 | 0.419 | yes | decreasing | 0.23 | 0.88 | yes |
| British, 1980-82 | wfood | split5b | yes | `log(1.7631213042787 - 0.337527776006707/x0**x0)/x0` | 0.193 | 0.554 | yes | decreasing | 0.10 | 0.67 | yes |

## Counts

- food, all households, British, 1995: 1 formulas; share in [0, 1] in 1; decreasing in 1; elasticity in (0, 1) on the whole grid in 1; negative somewhere in 0; above one somewhere in 0
- food, all households, British, 1980-82: 1 formulas; share in [0, 1] in 1; decreasing in 1; elasticity in (0, 1) on the whole grid in 1; negative somewhere in 0; above one somewhere in 0
- food, all households, Italian, 2010: 1 formulas; share in [0, 1] in 1; decreasing in 1; elasticity in (0, 1) on the whole grid in 0; negative somewhere in 1; above one somewhere in 0
- food, by children, British, 1995: 2 formulas; share in [0, 1] in 2; decreasing in 2; elasticity in (0, 1) on the whole grid in 2; negative somewhere in 0; above one somewhere in 0
- food, by children, British, 1980-82: 2 formulas; share in [0, 1] in 2; decreasing in 2; elasticity in (0, 1) on the whole grid in 2; negative somewhere in 0; above one somewhere in 0
- food, by children, Italian, 2010: 3 formulas; share in [0, 1] in 3; decreasing in 3; elasticity in (0, 1) on the whole grid in 1; negative somewhere in 2; above one somewhere in 0
- food, half samples, British, 1995: 10 formulas; share in [0, 1] in 10; decreasing in 7; elasticity in (0, 1) on the whole grid in 7; negative somewhere in 0; above one somewhere in 2
- food, half samples, British, 1980-82: 10 formulas; share in [0, 1] in 10; decreasing in 9; elasticity in (0, 1) on the whole grid in 8; negative somewhere in 2; above one somewhere in 1
- food, half samples, Italian, 2010: 10 formulas; share in [0, 1] in 10; decreasing in 7; elasticity in (0, 1) on the whole grid in 4; negative somewhere in 6; above one somewhere in 2
- other shares: 11 formulas; share in [0, 1] in 11; monotone in 6
