# Facts beside the tables of the benchmark study (written by experiments/phase44_extra.py)

## The truths
- median household: x1 = 0.9268, x2 = 4; quartiles of x1 0.6164, 1.4357; median of log x1 = -0.0760 (the kink and the inflection of the logistic term are there).
- households of the survey with x1 <= 0.0831 (where the maximum of the public-transport formula binds): 0.08%.
- centres of the nine bumps: x1 in [0.42, 0.927, 2.262], x2 in [2.0, 4.0, 5.0]; scales of the standardised logs [0.683, 0.329].

## Under the truths that are candidates
- addlog, n = 2000, procedure (200 replications): spline reported 10; first-ranked form passes 185; true form in the reported average 185; true form passes its own two tests 185 of 200; median errors: procedure 0.0630, three forms tested 0.0636, ten 0.0643, true form fitted directly 0.0535, its pretest 0.0567, AIC polynomial 0.0668, Mallows average 0.0668, first-step spline 0.0733, first-ranked no tests 0.0621, average no tests 0.0603, templates by BIC 0.0631.
- addlog, n = 2000, with searches (200 replications): spline reported 9; first-ranked form passes 188; true form in the reported average 120; true form passes its own two tests 185 of 200; median errors: procedure 0.0920, three forms tested 0.0930, ten 0.0901, true form fitted directly 0.0535, its pretest 0.0567, AIC polynomial 0.0668, Mallows average 0.0668, first-step spline 0.0733, first-ranked no tests 0.1035, average no tests 0.0879, templates by BIC 0.0631.
- translog, n = 2000, procedure (200 replications): spline reported 5; first-ranked form passes 185; true form in the reported average 0; true form passes its own two tests 190 of 200; median errors: procedure 0.1020, three forms tested 0.1033, ten 0.1018, true form fitted directly 0.0803, its pretest 0.0813, AIC polynomial 0.0980, Mallows average 0.0889, first-step spline 0.1091, first-ranked no tests 0.1086, average no tests 0.1017, templates by BIC 0.1058.
- translog, n = 2000, with searches (200 replications): spline reported 4; first-ranked form passes 192; true form in the reported average 0; true form passes its own two tests 190 of 200; median errors: procedure 0.1016, three forms tested 0.1036, ten 0.0998, true form fitted directly 0.0803, its pretest 0.0813, AIC polynomial 0.0980, Mallows average 0.0889, first-step spline 0.1091, first-ranked no tests 0.1087, average no tests 0.1020, templates by BIC 0.1058.
- translog, n = 8000, procedure (120 replications): spline reported 27; first-ranked form passes 61; true form in the reported average 35; true form passes its own two tests 106 of 120; median errors: procedure 0.0674, three forms tested 0.0679, ten 0.0657, true form fitted directly 0.0407, its pretest 0.0415, AIC polynomial 0.0450, Mallows average 0.0466, first-step spline 0.0601, first-ranked no tests 0.0854, average no tests 0.0768, templates by BIC 0.0809.
- translog, n = 8000, with searches (120 replications): spline reported 18; first-ranked form passes 90; true form in the reported average 1; true form passes its own two tests 106 of 120; median errors: procedure 0.0630, three forms tested 0.0639, ten 0.0624, true form fitted directly 0.0407, its pretest 0.0415, AIC polynomial 0.0450, Mallows average 0.0466, first-step spline 0.0601, first-ranked no tests 0.0704, average no tests 0.0625, templates by BIC 0.0809.

## Share of the 99 resamples of the interval in which no form passes (the draw is the first-step spline): median over the replications, and mean
- listed truths, n = 2000, arm ns: median 0.67, mean 0.66 (800 replications); an average is reported in the sample in 95.8%.
- listed truths, n = 2000, arm s: median 0.67, mean 0.65 (800 replications); an average is reported in the sample in 97.1%.
- earlier truths on no list, n = 2000, arm ns: median 0.72, mean 0.70 (600 replications); an average is reported in the sample in 95.8%.
- earlier truths on no list, n = 2000, arm s: median 0.69, mean 0.67 (600 replications); an average is reported in the sample in 97.8%.
- further truths, n = 2000, arm ns: median 0.96, mean 0.87 (1600 replications); an average is reported in the sample in 46.2%.
- further truths, n = 2000, arm s: median 0.85, mean 0.81 (1600 replications); an average is reported in the sample in 74.9%.
- all truths, n = 2000, arm ns: median 0.82, mean 0.78 (3000 replications); an average is reported in the sample in 69.4%.
- all truths, n = 2000, arm s: median 0.76, mean 0.74 (3000 replications); an average is reported in the sample in 85.4%.
- the truths at 8,000, n = 8000, arm ns: median 0.97, mean 0.93 (600 replications); an average is reported in the sample in 51.7%.
- the truths at 8,000, n = 8000, arm s: median 0.94, mean 0.90 (600 replications); an average is reported in the sample in 64.3%.

## The first-ranked form under the formula searched on public transport (n = 2,000, with the searches)
- 200 replications; interval of length zero in 119 (59.5%), which cover in 98.3%; the other 81 cover in 55.6%; all 81.0%; median length 0.000. First-ranked form c*exp(x0/x1 - x0) (recognised by its text) in 109 replications, 109 of them among the zero lengths. Truth at the median household: elasticity 0.3049 = 1 + x1 (1/x2 - 1).
- the interval of the procedure there, arm ns: covers 189 of 200, median length 0.159.
- the interval of the procedure there, arm s: covers 194 of 200, median length 0.157.

## Median absolute error of the elasticity at the median household, n = 2,000 (the procedure over a rival; truths where the procedure's is smaller)
- over the polynomial by AIC: smaller under 8 of 15 truths; ratios Additive in logs 0.96, Translog 1.05, Quadratic in log expenditure 0.97, Cubic in logs with products 1.05, Gaussian bumps 0.95, Library form 1.02, Searched formula 1.06, Searched on public transport 1.21, Searched on clothing 0.59, Additive plus bumps, 0.25 1.47, Additive plus bumps, 0.50 3.40, Additive plus log x1 log x2 0.88, Additive plus a kink 0.89, Additive plus a logistic term 0.28, Additive plus log x1 / x2 0.82.
- over the Mallows average: smaller under 6 of 15 truths; ratios Additive in logs 0.97, Translog 1.06, Quadratic in log expenditure 1.01, Cubic in logs with products 1.07, Gaussian bumps 1.06, Library form 1.05, Searched formula 1.03, Searched on public transport 1.13, Searched on clothing 0.57, Additive plus bumps, 0.25 1.04, Additive plus bumps, 0.50 2.86, Additive plus log x1 log x2 0.91, Additive plus a kink 0.86, Additive plus a logistic term 0.27, Additive plus log x1 / x2 0.88.
- over the post-lasso: smaller under 9 of 15 truths; ratios Additive in logs 0.81, Translog 0.93, Quadratic in log expenditure 0.92, Cubic in logs with products 0.90, Gaussian bumps 0.88, Library form 1.07, Searched formula 1.10, Searched on public transport 1.21, Searched on clothing 1.42, Additive plus bumps, 0.25 0.99, Additive plus bumps, 0.50 2.91, Additive plus log x1 log x2 0.76, Additive plus a kink 1.22, Additive plus a logistic term 0.37, Additive plus log x1 / x2 0.73.
- over the first-step spline: smaller under 10 of 15 truths; ratios Additive in logs 0.84, Translog 0.85, Quadratic in log expenditure 0.95, Cubic in logs with products 0.84, Gaussian bumps 0.89, Library form 0.90, Searched formula 0.96, Searched on public transport 1.04, Searched on clothing 1.02, Additive plus bumps, 0.25 0.89, Additive plus bumps, 0.50 1.00, Additive plus log x1 log x2 0.95, Additive plus a kink 0.90, Additive plus a logistic term 1.16, Additive plus log x1 / x2 1.01.

## Simulated budget shares outside [0, 1] (20,000 draws a truth from the generator of the study, seed of this script)
- addlog: below zero 1.33%, above one 0.00%.
- translog: below zero 1.29%, above one 0.00%.
- quaids: below zero 1.34%, above one 0.00%.
- pli3: below zero 1.26%, above one 0.00%.
- rbf: below zero 1.20%, above one 0.00%.
- lib: below zero 1.38%, above one 0.00%.
- sr: below zero 1.26%, above one 0.00%.
- srx_public_transport: below zero 2.53%, above one 0.00%.
- srx_clothing: below zero 0.71%, above one 0.01%.
- bump25: below zero 1.18%, above one 0.00%.
- bump50: below zero 1.60%, above one 0.00%.
- inter35: below zero 2.08%, above one 0.01%.
- kink35: below zero 0.83%, above one 0.04%.
- logis35: below zero 1.38%, above one 0.00%.
- sizex35: below zero 2.04%, above one 0.00%.
- the survey itself (food at home): share equal to zero 0.44%, above one 0.00%; 32007 households.
