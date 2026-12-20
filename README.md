# Symbolic IV: Selecting Economic Functional Forms under Endogeneity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23304890.svg)](https://doi.org/10.5281/zenodo.23304890)

A procedure that selects a short formula for the **structural** function $f(X)$ of one to three regressors rather than for the conditional mean $E[y \mid X]$: candidate formulas from a library of economic functional forms, from symbolic-regression searches and from a list of textbook forms are fitted by GMM under instrumental-variable moment conditions, one is selected by a model-selection criterion, and a report says whether the forms that the data do not reject agree, with a verdict which can abstain. It is not a method for discovering functional forms.

**What the paper claims.** The procedure selects a parametric form and gives a verdict on whether the forms that the data do not reject agree; it does not discover functional forms. When the law is on one of its lists, the selected formula is a more accurate estimate of the function than the sieve, kernel and minimax IV estimates tried, with one to three regressors and 250 to 4,000 observations (in median, in every cell of the design but one), and its elasticities are the most accurate of all the estimates compared; where the condition of a control-function estimator holds, that estimator, which is the procedure's own first step, is closer to the law in most samples below about 1,000 observations, and in nearly every sample when the instruments are weak. When no short formula represents the law the procedure fails, nonparametric estimates are more accurate, and a positive verdict cannot be relied on. The set of forms that the report does not reject (the screened set) is a screen and not a confidence set. The theory is for an idealized procedure and is conditional: with a fixed number of instruments, selection is consistent when a true form is among the candidates (a known result, and an event no result here delivers), and the probability that the forms an exact test does not reject agree on a function farther than a threshold from the law is then at most the level of the test. In a local model, a wrong form with as many constants as the law whose function is within sampling error of it is selected with a probability that no penalty per constant changes.

**The evidence** is two simulation evaluations of the procedure for one to three regressors (§12.23, §12.24), two tests on new samples of a selection rule and a verdict that were chosen after those two had been read (§12.27, §12.28), a third test on new samples, of an estimate to report where that verdict is withheld (§12.31), six earlier evaluations of the one-regressor procedure that preceded it (§12.11 to §12.17), with a replication of the sixth (§12.22), and applications to survey data (§12.19, §12.25), to the second of which the rule of the first two tests and the estimate of the third were applied after the fact (§12.29, §12.32: descriptions, not tests). Every evaluation was specified in a commit before its searches were run. Of the fourteen expectations of the two evaluations with one to three regressors, three were met and eleven were not; the seven expectations of the first test on new samples were all met, and four of the five of the second, where the one not met is a failure of the rule that had been expected and did not occur in those samples; the thirteen expectations of the third test were all met, one of them a shortfall of the estimate that was stated in advance, and they are not thirteen independent successes; of the six earlier evaluations, two of the three primary expectations of the sixth failed, and both of the fifth.

*The evaluations with one to three regressors (§12.23, §12.24).* The procedure, called P, selects by GMM among the templates, the forms of a library of economic functional forms (univariate blocks combined by sums, products, CES, minima and maxima) and the fronts of three searches, the last two fitted to a control-function first step, and is compared with sieve, penalized-sieve, kernel IV, kernel minimax (RKHS) and control-function estimators and with Cobb–Douglas and translog 2SLS. The first evaluation has one, two and three regressors and five sample sizes from 250 to 4,000, on 1,944 samples (§12.23); the second has two regressors and $n = 1000$ with instruments whose first-stage $R^2$ is 0.022 to 0.265, where the first has 0.5, on 432 more (§12.24). Every sample is drawn independently. The laws are of three groups: on a list (the templates or the library), in the formula class of the searches and on no list, and outside the class. Errors are root mean squared, in standard deviations of the law. Eight expectations of the first evaluation and six of the second were committed before the samples were drawn; two of the eight were met (the elasticities on listed laws with two and three regressors, and the heteroskedastic cell) and one of the six (the verdict under weak instruments).
- *What holds: listed laws against sieve, kernel and minimax IV.* With two and three regressors P is closer to the law than the sieve in 322 of 360 samples, than the penalized sieve in 339, than kernel IV in 343 and than RKHS minimax in 277, and its median error is below the median of each of the four in every cell of the design but one (three regressors and $n = 250$, where RKHS minimax has 0.214 and P 0.226). Its median error falls from 0.065, 0.190 and 0.226 at $n = 250$ to 0.013, 0.037 and 0.036 at $n = 4000$ for one, two and three regressors.
- *What holds: elasticities.* The elasticity error of P has the lowest median of all the estimators in every cell of the listed laws, between 0.44 and 0.71 of the median of the control-function spline in nine of the ten cells with two and three regressors and 0.14 of it in the tenth (three regressors, $n = 4000$: 0.022 against 0.162).
- *What holds: where the control-function condition fails.* In the heteroskedastic cell P is closer than the control-function spline in 90 of 108 samples of the listed laws, and its median errors with one, two and three regressors (0.022, 0.106 and 0.105) are close to those of the homoskedastic cell at the same sample size (0.023, 0.102 and 0.124), while those of the spline rise from 0.028, 0.064 and 0.084 to 0.127, 0.162 and 0.192.
- *What fails: the control-function spline is as close in function, and closer in small samples.* On the same listed laws with two and three regressors P is closer than the control-function spline, its own first step, in 171 of 360 samples where at least 70% had been expected: in 12 and 19 of 72 at $n$ = 250 and 500, in 41 at 1,000 and in 47 and 52 at 2,000 and 4,000. P's median derivative error is not below half that of the best nonparametric estimate (0.182 against 0.157 with two regressors, 0.247 against 0.229 with three), its advantage does not grow with the number of regressors, and its error at $n = 250$ with three regressors (0.226) is far above that of the control-function spline at $n = 4000$ (0.081).
- *What fails: weak instruments.* With a first-stage $R^2$ of 0.265 or less (a median first-stage $F$ of about 25 or less) the control-function spline is closer than P in 130 of the 144 samples of the listed laws; P is closer than the sieve, the penalized sieve, kernel IV and RKHS minimax in 98 to 109 of the 144, where at least 70% had been expected for each; the true form is among P's candidates in all 144 and is selected in 5, and the report gives almost no positive verdict: 3 of 432 samples, all three within 0.2 of the law, so that the verdict under weak instruments is silent and not wrong.
- *What fails: outside the formula class.* On laws that no short formula represents, the control-function spline is closer than P in all 108 samples at $n = 4000$, and P's median error, 0.18 to 0.35, barely falls with the sample size.
- *What fails: the verdict outside the class.* Of the 609 samples of the first evaluation with a positive verdict, 469 (77%) have a function within 0.2 of the law, where at least 90% had been expected: 305 of 316 on listed laws, 119 of 136 on laws of the class on no list, and 45 of 157 outside the class, where the median error of P is 0.288 with a positive verdict and 0.298 without one.
- *Laws of the class on no list.* The control-function spline is closer than P in 311 of 540 samples (58%; at least 60% had been expected, as a failure of P). P selects the form of the law in 138 of 648 samples, 105 of them on two random laws with three regressors, 28 on one with one regressor and 5 on one with two: a pattern over three laws for each number of regressors, not evidence that the search finds forms in general.

*A selection and a verdict that use the first step, tested on new samples (§12.26 to §12.33).* Two of the failures above have one cause: where the true form is a candidate and is not selected, and where the verdict is positive for a formula far from the law, the selected formula is also far from the control-function spline that is P's first step. A rule that uses that distance (the distance rule) was chosen on the samples of the two evaluations after their results had been read (§12.26), so nothing measured on those samples is evidence for it. It adds to the selection criterion $50 \ln(n)$ times the squared distance of a formula from the spline, in standard deviations of the spline fit; its verdict is positive when the $J$ test of the selected formula does not reject at 5% and that distance is at most 0.1; and it reports the formula where the verdict is positive and the spline elsewhere. The rule, its constants, a design of 792 samples that no earlier run had drawn (648 with one to three regressors and $n$ = 500, 1,000 and 2,000, homoskedastic, and 144 with two regressors, $n = 1000$ and a first-stage $R^2$ of 0.138 and 0.265) and seven expectations were committed before any of those samples was drawn (§12.27). All seven were met. A second test, with the rule and its constants unchanged, was specified in the same way on 216 new samples of the heteroskedastic cell ($n = 1000$, one to three regressors), where the condition of the control-function spline fails, with five expectations, one of them a failure of the rule (§12.28). Four were met; the failure that was expected did not occur in those samples, and it did in the samples of the same cell that were drawn later. A third test (§12.31) is about what to report in that cell where the verdict is withheld. The first four items below are about the first test, the next two about the second and the three after them about the third; after the item on what the tests do not cover, the last two are about the Engel curves of §12.25, to which the rule and the extended first step were applied after the fact.
- *What holds: the positive verdict.* In 168 of the 171 samples with a positive verdict (98%) the selected formula is within 0.2 of the law, where at least 90% had been expected: 114 of 114 on listed laws, 43 of 44 on laws of the class on no list and 11 of 13 outside the class. Outside the class with two or three regressors the verdict is positive in none of 144 samples. With the weaker instruments it is positive in 23 of 144 samples, all within 0.2.
- *What holds: the selection.* The rule selects a formula closer to the law than the original criterion in 191 of the 648 samples and a farther one in 34, and on listed laws it returns the form of the law in 139 of 216 samples against 115. With the weaker instruments it is closer in 90 of 144 samples and farther in 2.
- *What holds: listed laws with a positive verdict.* With two or three regressors the formula is closer than the spline in 39 of 54 such samples, with a median function error of 0.037 against 0.064 and a median elasticity error of 0.013 against 0.138.
- *What the test does not show: a better estimate of the function.* The verdict is positive in a minority of samples: 54 of 144 on listed laws with two or three regressors, 60 of 72 with one, and 44 of 216 on laws of the class on no list. The estimate that the rule reports is no farther from the law than the spline in 578 of 648 samples, but its median error over all of them is 0.105 against 0.101 for the spline alone: what the rule adds to the spline is a formula with a verdict, not a closer estimate. For laws of the class on no list a positive verdict goes with a formula that is level with the spline, and the rule returns the form of the law less often than the original criterion (39 of 216 samples against 52); with three regressors its median error there is higher (0.109 against 0.098).
- *Where the control-function condition fails (§12.28): the verdict stays right and becomes rare.* On the 216 new heteroskedastic samples all 11 positive verdicts of the rule go with a formula within 0.2 of the law, and none is given outside the class (0 of 72 samples) or for a law of the class on no list; on the same samples the verdict of P is positive in 64 and within 0.2 in 45 of them, and outside the class in 12 of 72 and within 0.2 in 2. But the verdict of the rule is positive in 11 of the 72 samples of listed laws: 9 of 24 with one regressor, none of 24 with two and 2 of 24 with three.
- *Where the control-function condition fails: the selection is not shown to be worse on those samples, nor to be level, and the rule withholds right formulas.* The selection of the rule had been expected to be farther from the law than the original one in more samples of laws of the class than it is closer, as on the earlier heteroskedastic samples of §12.23 (farther in 63, closer in 34; not new: they had been read before this test was specified, though the rule was not chosen on them). It is closer in 33 of 144 and farther in 32, so that expectation was not met. This is no evidence of a gain: on listed laws its median error is 0.078 against 0.067 and on laws of the class on no list 0.241 against 0.189. And the count did not repeat: on the 144 samples of the same cell and groups that were drawn for the third test (§12.31; not an expectation there) the selection of the rule is farther from the law than the original one in 42 and closer in 23, and returns the form of the law in 36 samples against 48. The three sets of samples together say that in this cell the distance term harms the selection. Where the verdict is not positive the rule reports the spline, which it does in 61 of the 72 samples of listed laws, and in this cell the formula that P selects is closer to the law than the spline in 62 of those 72 (median error 0.067 against 0.177). The rule protects against a wrong formula outside the class at the cost of withholding a right one inside it. A reader who doubts the control-function condition and believes the law to be on a list should use the selection of P; the verdict of P does not tell that case from a law outside the class.
- *What to report where the verdict is withheld (§12.30, §12.31): an extended first step behind a test.* After the second test we looked, on the 3,384 samples of the two evaluations and the two tests (used samples: an exploration, not evidence; §12.30), for a rule that chooses what to report among the formula of P, the formula of the distance rule, the spline and the sieve. One such rule met the three requirements we set on the held-out half of the samples, at one setting of 36 and not on the half that chose its constants; no other did. What met them on both halves is a different first step: the control-function regression extended with the products of each first-stage residual with each instrument and with its square, reported where the distance verdict is not positive and an LM test of those products in the original regression rejects at a p-value of 0.0001; no formula is reported that the distance verdict does not report. The extension has the form by which the heteroskedastic cell of the simulations breaks the control-function condition, and it was built for that cell after its results had been read. The rule, a design and thirteen expectations were committed before any sample of the design was drawn, with thresholds set in view of exploratory draws of the same forms and sizes: 3,240 samples of the first step alone, with no search, under five forms of the error, and 648 samples with P and its searches in three cells at $n = 1000$ (§12.31). All thirteen were met. They are not thirteen independent successes: one follows from another, two ask only that the estimate be no worse than the spline, one is about a variant that is recorded and not proposed, and one states a shortfall of the estimate, which occurred.
- *What holds in the third test: where the condition fails in that way, the estimate is closer than the spline.* At the strength of the heteroskedastic cell the reported estimate is closer to the law than the spline in 211 of 216 samples (median error 0.142 against 0.214), and at half that strength in 165 of 216 and farther in 23 (0.125 against 0.140). Outside the formula class at the full strength its median error is 0.139, against 0.200 for the spline and 0.288 for the formula of P, and no formula farther than 0.2 from the law is reported. With confounding whose sign changes with the instruments it is closer in all 648 first-step samples (0.157 against 0.381). Where the condition holds the test rejects in 21 of 648 first-step samples (3%) and in 4 of 216 samples with P, and the median error of what is reported is unchanged (0.102, against 0.098 for the spline).
- *What the extended first step does not do.* It returns no formula, and it does not reach the formula of P where the law is in the formula class. On listed laws at the full strength its median error equals that of P's formula (0.090, against 0.178 for the spline), but it is farther from the law than that formula in 42 samples and closer in 23, the shortfall stated in advance, and with one regressor its median is 0.061 against 0.029; for laws of the class on no list its median is 0.228 against 0.139. It is an estimate to report in the place of the spline, not in the place of the formula: the advice above, to use the selection of P when the law is believed to be on a list, stands. Where the condition holds and the test rejects, the extended estimate is usually the farther one (20 of the 21 first-step samples, all 4 samples with P); the rate of rejection does not fall with the sample size (3, 3 and 4%; 6 of 72 at $n = 2000$ with three regressors), and 0.0001 is a threshold of the rule, not the size of a test. Under a variance that is even in the instruments the gain is thin (closer in 496 first-step samples and farther in 133; at $n = 500$ with three regressors farther in 34 and closer in 27). At half strength and $n = 500$ the test rejects in 103 of 216 first-step samples, and the estimate is closer than the spline in 71 and farther in 32. A weaker dependence is not in the design: on exploratory draws at a fifth of the full strength the test rejected in 14 of 108 and the estimate was farther in 12 of them. The two other forms of failure in the test are of the same kind as the heteroskedastic one, a function of the first-stage shocks times a function of the instruments, and were tried on exploratory draws before the expectations were set. Inference after the pre-test is not addressed. And the test can reject where the condition holds: it treats the first-stage residual as known, the residual is estimated with a sieve in the instruments, and the part of the shock that the sieve absorbs stays in the residual of the outcome. On a small design with one endogenous and one exogenous regressor in which the condition holds exactly, run after the third test and not specified in advance (§12.32), the test in the form adapted to an exogenous regressor rejected in 40 of 40 samples of 3,000 observations when the structural noise had a standard deviation of 0.03, in 12 of 40 at 0.1 and in none at 0.3, and in none of them with the true shock in the place of its estimate; the rule as tested, which on that design forms half of its products with rounding noise, rejected in 40, 9 and none. The samples of the third test are not in that regime (3% of rejections where the condition holds); an outcome that the regressors and the first-stage shocks explain almost exactly is. No design in which every regressor is endogenous was run at small noise.
- *What the tests do not cover.* The rule leans on the control-function condition, and the second and third tests have failures of that condition of one kind, a confounding that is the first-stage shocks times a function of the instruments: three forms of it for the first step alone, and for the whole procedure one form at two strengths, one sample size and one instrument strength. A failure of another kind, such as an instrument that enters the outcome directly, is not tested. The first test has no sample with a first-stage $R^2$ below 0.138: on the samples of §12.24 at 0.022 and 0.059, which were among those the rule was explored on, the verdict of the rule is positive in 16 of 216 samples and within 0.2 in 7 of them. Outside the class with one regressor the verdict is positive in 13 of 72 samples, 11 of them within 0.2, and the spline is closer than the formula in 11 of the 13. The first test has three sample sizes, the second one; both have three laws per group and number of regressors and normal errors; the constants 50 and 0.1 are not derived; and the applications were specified and run with the original criterion: the rule was applied to one of them after the fact only (next item), and to no other, and the extended first step to the same one, after the fact and in an adapted form, because the rule as tested is not defined with an exogenous regressor (the item after it).
- *The rule on the Engel curves with two regressors, after the fact (§12.29); not specified in advance, and not a test.* Applied to the saved candidates of the application of §12.25, with no new search, the rule gives a positive verdict for one budget share of eight on all households, food at home, with the formula that the original criterion had selected, and for none of the 16 runs on a half of the sample. For food away from home, the one share for which the report of the original procedure was positive, it withholds the verdict (the formula is 0.159 from the spline, and none of the 81 candidates is within 0.1). The estimate it then reports for seven shares is the spline, which the hold-out rejects in 11 of 16 runs (the formula of the original criterion in 12), and whose effect of household size at the median household changes sign between the halves for five shares.
- *The extended first step on the same Engel curves, after the fact and in an adapted form (§12.32); not specified in advance, and not a test.* The rule of the third test is not defined for this application: household size is exogenous and is its own instrument, its first-stage residual is rounding noise, and the rule would form half of its products with it. An adapted form was fixed before any statistic of it was computed on the survey outcomes: the residual of per-capita expenditure only, times each of the two instrument columns and its square, four products; the level 0.0001 and the report are unchanged. That level had never been tried on 32,007 clustered households, so the adapted test was first simulated on the application's own regressors, instruments and sampling units, with outcomes generated from the first-step fit of each share so that the condition holds, under a reading rule written beforehand (above 10% of rejections there, a rejection on the data would not be read as a failure of the condition). With a wild bootstrap by sampling unit the test rejected in none of 200 draws on all households and in 1 of 200 on a half, so the application is read with the rule as defined; at a nominal 5% the same test rejected in 9.0% of the draws, and where the condition holds the extended first step was farther from the truth than the spline in 153 of the 200. The simulation does not cover a share function outside the span of the first step's basis, which at this sample size could also make the test reject. On the data the test rejects for three shares of eight on all households, energy, public transport and communications, and the rule reports the extended first step for them; on the halves it rejects in 3 of 16 runs, and on all three samples only for communications. For food at home it does not reject ($p = 0.0003$) and the formula stays the report. Where it is reported on all households the extended first step is 0.17 to 0.29 standard deviations from the spline, and in no run do its products raise the $R^2$ of the first-step regression by more than 0.0024. Nothing in the application says that it is the better estimate: on the hold-out halves it is rejected in 12 of 16 runs, against 11 for the spline, and in the three runs in which the test rejects on the fitting half in two, against one.

*The six evaluations with one regressor.* They ran the procedure in its earlier form: squared-error searches on $y$ and eleven templates as candidates, and a verdict kept only if a reduced-form check allows it. Within a design and a seed every law is run on the same draws, and the six have 20, 10, 8, 6, 5 and 4 seeds, so counts over runs overstate the precision of every one of them; a replication of the sixth on samples that share none (§12.22) met five of its six expectations.

*The sixth (§12.17)* was specified after the last change to the candidate set and to the verdict of the one-regressor procedure. It runs the procedure with the fronts of three searches pooled, against simpler versions of itself and other estimators, on four textbook laws, eight random laws of the formula class and twenty laws that no formula of the class represents, in four settings: 512 samples.
- *Laws in the class.* At $n = 2000$ the selected formula is closer to the law than a penalized sieve, a kernel IV with tuned penalties and a kernel minimax estimator in 116 of 144 runs each, and than a cross-validated sieve in 113. It has no advantage over a control-function spline where the condition of that estimator holds (closer in 20, 19 and 27 of 48 runs). The verdict with the check is positive in 83 of 192 runs, and in 82 of them the selected function is within 0.2 of the law. The form is another matter: on the eight random laws the selected formula has the form of the law in 22 of 128 runs, and in 64 with the true form added to the candidates, where at least 80% had been expected, so the selection rule misses the form as well as the search.
- *Laws outside the class.* At $n = 2000$ the penalized sieve is closer to the law than the formula in 159 of 240 runs, the tuned kernel IV in 162 and the kernel minimax estimator in 139 (median errors 0.267, 0.317 and 0.303, against 0.300 for the formula); in the two of those cells where its condition holds the control-function spline is closer in 156 of 160. The search adds to the textbook forms: the procedure is closer to the law than the selection among the templates alone for 15 of the 20 laws (median errors 0.295 and 0.512), a primary expectation that was met.
- *The verdict outside the class.* The verdict with the check is positive in 56 of 320 runs and the selected function is within 0.2 of the law in 43 of them (77%), where at least 80% had been expected; eleven of the 13 wrong verdicts are on one law, and an interval from a bootstrap over laws runs from 38% to 100%. Of the 108 runs within 0.2 of the law, 65 carry no positive verdict. A rule that reports the formula where the verdict is positive and the penalized sieve elsewhere does not improve on the penalized sieve alone (median errors 0.260 and 0.251). These are the two primary expectations that failed.
- *All fifteen expectations.* Eight were met, three were not, and four cannot be decided because their wording admits readings that disagree.
- *A replication with independent draws (§12.22).* The sixth was repeated in its three settings at $n = 2000$ on 1,152 samples that share no draws, with twelve new seeds, under a specification committed before its first search. Five of its six expectations were met. The one not met is that the penalized sieve would be closer than the procedure in at least 60% of the runs outside the class: it is closer in 412 of 720 (57%). Outside the class the verdict with the check is right in 88 of 109 positive verdicts (81%); inside it the procedure is closer than the penalized sieve in 330 of 432 runs, and its positive verdict is right in 176 of 181.

*Audits and a re-analysis, none of them an evaluation.* In a size study specified before its samples were drawn, the statistic of the report rejects the true form at the true constants in 7.2 to 14.0% of samples under heteroskedastic and $t_3$ errors at $n = 2000$ and in up to 17.5% at $n = 8000$, against a nominal 5%; and in 216 saved runs of the fifth evaluation the search for the constants stops above the minimum of the statistic for 22% of the forms, which changes the verdict in 6 of 215 runs (§12.18). Recounted after their results had been read, the records of the first five evaluations show that on the textbook laws the templates alone do what the procedure does (closer than the sieve in 265 of 320 runs of the first evaluation, the procedure in 263), and that counted by law the verdict of the third and fourth evaluations is right for 75% and 80% of the verdicts of the average law, against 97% and 94% pooled over runs (§12.20). §12.21 has a numerically stable version of the reduced-form check.

*The application (§12.19), not specified in advance.* On Mexico's 2022 expenditure survey (32,007 households) five searches select five different forms for the budget share of food at home, two of them rejected by their own test, and eight forms are not rejected when the searches are pooled. The share at median expenditure is between 0.344 and 0.368 across the fits tried; its expenditure elasticity is not pinned down (0.44 to 0.51 across the five selections, 0.30 to 0.52 over all the constants that the tests of the eight forms accept), and the sign of the curvature is not determined.

*The application with two regressors (§12.25), specified before its run.* On the same survey, with the budget share a function of per-capita expenditure (endogenous) and household size (exogenous), the procedure of §12.23 finds a form for two of eight shares. For food at home it selects $\max(0.476, h^{-0.395})/(e + h^{-0.207})$, with $e$ per-capita expenditure in tens of thousands of pesos and $h$ household size; 38 forms (18 distinct functions) are not rejected, and at the median household they put the expenditure elasticity between 0.39 and 0.46 and the effect of household size between −11.0 and −9.3 points of the share per unit of log size, where seven other estimators give 0.37 to 0.56 and −15.8 to −6.4; every textbook form is rejected. Fitted on half of the sampling units and tested on the other half, the selection passes in one direction and narrowly fails in the other (45.5 against 45.0), while every nonparametric estimator and both textbook forms fail in both. For food away from home the forms not rejected have no household-size effect at the median household, and their range of the elasticity there, 1.94 to 2.00, excludes every other estimator (1.72 to 1.92). For the other six shares the selection fails its own test, and four of them have no form that is not rejected.

*The five earlier evaluations.* In the first (§12.11), whose laws are all short formulas, the selected formula is closer to the law than a cross-validated sieve IV estimate in 505 of 688 one-regressor runs; its form is that of the law in 253; of the 371 runs the report calls concordant, 292 are within 0.1 standard deviations of the law, the accuracy fixed in advance, and 19 are farther than 0.2. In the second (§12.13), on eleven laws that no formula of the class represents, the formula and the sieve are at parity (the formula is closer in 254 of 440 runs, for 6 of 11 laws), 39 of the 200 concordant runs are farther than 0.2 from the law, and the form of thirty further random laws is recovered in none of 180 runs. In the third (§12.14), a check of the selected formula against a control-function regression, added to the report after the second, is tested on twelve new laws outside the class: with it 3 of 101 concordant runs are farther than 0.2, where the report alone has 46 of 201, and 57 of the 155 concordant runs that were within 0.2 are withheld. The fourth (§12.15) repeats that test on new samples of the same laws at four times the sample size, under a heteroskedastic error and with an instrument of intermediate strength: with the check 3 of 53 concordant runs are farther than 0.2, where the report alone has 26 of 96, and 20 of the 70 concordant runs that were within 0.2 are withheld, 19 of them under the heteroskedastic error, where the condition behind the check fails. Its first expectation, that at least 95% of the runs concordant with the check would be within 0.2, failed by one run (50 of 53, 94%); over the third and fourth together, a sum made after the results, the share is 148 of 154. On these laws the formula is closer than the sieve in 181 of 384 runs in the third simulation and in 137 of 288 in the fourth. The fifth (§12.16) tests the same check, unchanged, on thirty-two further laws outside the class, of four kinds, in seven settings, against four other estimates. With the check 301 of 347 concordant runs are within 0.2 (87%), where the report alone has 420 of 637 (66%); at least 90% had been expected. By law the share averages 72% over the 29 laws with such a verdict, where at least 85% had been expected. Both primary expectations of the fifth simulation failed. The check withholds 171 of the 217 wrong positive verdicts and 119 of the 420 right ones, and a positive verdict with the check is given in 347 of 1,120 runs (31%); 21 of the 46 wrong ones that remain are on one law, a reading made after the results. On these laws the formula is closer than the cross-validated sieve in 463 of 960 runs at $n = 2000$ and in 46 of 160 at $n = 8000$, and a control-function regression is closer than the formula in 635 of the 640 runs at $n = 2000$ in which its condition holds; the penalized sieve is closer than the formula in 518 of the 960 runs at $n = 2000$ and in 107 of 160 at $n = 8000$.

**The use the paper proposes.** The procedure is for a researcher who would otherwise pick a textbook form and wants to know whether the data support it, or which economic form they do support: fit the forms of the field and the library under the moment conditions, take the searches where no listed form passes its test, and read a formula beside the first-step spline and a nonparametric IV estimate; agreement among the forms that the report does not reject is not by itself evidence that the formula is close to the law, and a range of a quantity over those forms is not a confidence interval. On a listed law the selection among listed forms alone was more accurate than the one with the searches added: with two and three regressors it is closer to the law in 162 of 360 samples and farther in 71, and closer than the control-function spline in 241, where the pooled procedure is closer in 171 (a comparison of arms of the design on which no expectation was stated, §12.23; no evaluation here has a rule that takes the searches only where the listed forms fail). With instruments as strong as those of §12.23, the gain of the pooled procedure over a control-function spline is in the elasticities, at every sample size tried, and in the function only in the larger samples (P is closer in more than half of the samples of the listed laws from 1,000 observations with two and three regressors, and has the lower median error at 4,000); a reader who trusts the control-function condition and wants only fitted values from a small sample gains nothing from the formula. The verdict is a statement conditional on the candidates: a formula that passes its test and disagrees with the control-function and sieve estimates by more than their own error is the case in which the simulations say not to trust it. The procedure needs strong instruments: with two regressors, 1,000 observations and a first-stage $R^2$ of 0.27 or less (an $F$ of about 25 or less on the instrument basis; on a regressor's single linear instrument, about 360 or less, so not weak by the usual rule of thumb) its selection does not find a listed form that is among its candidates, and the report gives no positive verdict. The distance rule of §12.27 makes the comparison with the control-function estimate part of the selection and of the verdict: its positive verdict was right in 98% of the new samples in which it was given, it is given in a minority of samples, and it presumes the control-function condition. Where that condition failed (§12.28) its positive verdict was still right (11 of 11) and was given in 11 of 72 samples of listed laws; in the other 61 the rule reported the spline, in a cell where the formula of the original criterion was closer to the law than the spline in 62 of the 72; a reader who doubts that condition and believes the law to be on a list should use the original criterion, whose own verdict does not tell the two cases apart. For the estimate to report beside a withheld verdict in that case, §12.31 tests the first step extended with products of its residuals and the instruments, reported where a test of those products rejects: under the failures of the condition it was built for it was closer to the law than the spline (211 of 216 samples at the strength of that cell), it cost little where the condition held, and it was farther from the law than the formula of the original criterion on listed laws more often than closer (42 samples against 23), so the advice of the previous sentence stands; it returns no formula, it was tested on simulated failures of one kind only, nothing is said about inference after its pre-test, and its test can reject where the condition holds when the regressors and the first-stage shocks explain the outcome almost exactly (§12.32). On the Engel curves of §12.25 it was applied after the fact only, in a form adapted to the exogenous regressor: its test rejected for three shares of eight, and nothing there showed the extended estimate to be better than the spline (§12.32). A withheld verdict is not evidence against the formula. Where there is no reason to expect a short formula, a penalized sieve is the better estimate of the function, or a control-function estimator when its condition is credible. The form of a selected formula is a hypothesis that the data did not reject.

**The procedure for one to three regressors in one paragraph.** A first step, a control-function spline, gives fitted values of the structural function at the sample points. A compositional library of economic functional forms (73, 245 and 1,715 forms with one, two and three regressors) is fitted to those values by least squares and its 40 best forms are kept; three squared-error symbolic-regression searches are run on the same values; and the textbook forms (the templates) are added. Every candidate is refitted once by GMM on sieve instruments, so that the first step only proposes candidates and the moment conditions decide among them; the formula that minimizes a GMM model-selection criterion with a penalty on its size is selected; and the selection is reported with the set of candidate forms that a guarded Anderson–Rubin statistic does not reject and a verdict on whether they describe the same function (§12.23). With one regressor the verdict is kept only if the reduced-form check of the earlier procedure allows it; with two or three it is that of the report alone. The distance rule (§12.27) changes the last two steps and nothing before them: it adds to the criterion a penalty on the distance of a candidate from the first step, gives a positive verdict when the $J$ test of the selected formula does not reject and that distance is at most 0.1, without the screened set, and reports the first-step spline where the verdict is not positive. The extended first step (§12.31) changes only that last report: where the verdict is not positive and a test of the control-function condition rejects, the estimate reported is the first-step regression with products of the first-stage residuals and the instruments among its controls. It is defined when every regressor is endogenous; with an exogenous regressor, as in §12.25, the residual of that regressor is zero up to rounding, and only a form adapted after the fact was applied (§12.32).

**The one-regressor method in one paragraph.** A symbolic-regression search on squared error proposes formulas, and a list of eleven textbook forms (the templates) is added to them; every candidate is refitted by GMM on sieve instruments, one is selected by a GMM model-selection criterion (§6.3), and the selection is reported with the set of candidate forms that a guarded Anderson–Rubin statistic does not reject (the screened set, §6.4), which is a screen and not a confidence set (§12.18). Which candidates the method uses was decided by a rule written down before the data of a confirmatory evaluation were drawn (§12.11): the Pareto front of the plain search with the templates, and the plain front alone with two or more regressors, for which there are no templates. A larger pool of four sources (the plain front, a front distilled from a nonparametric IV fit, a sparse-IV library path and the templates) is the set the method was developed with; it is reported next to the method as an extension, and it does better on laws that are not textbook forms and worse on those that are. The report states whether the candidate forms that the data do not reject describe the same function as the selected one; it is a statement about the function and not about the form (§6.4). A positive verdict is kept only if a reduced-form check under a control-function condition finds no structure that the selected formula lacks (§12.14–§12.17); where the check does not allow it the verdict is withheld. The experiments of §12.1–§12.10 are the development experiments; §12.11 is the first evaluation specified in advance, and §12.12 adds analyses of its runs. Every law of §12.11 is a short formula that the search can write; §12.13 is a second evaluation, also fixed in advance, on laws that it cannot; §12.14 is a third, which tests the report with that check on new laws of both kinds; §12.15 is a fourth, which tests it again on new samples of those laws, at a larger sample size and with an instrument of intermediate strength; §12.16 is a fifth, which tests it on thirty-two further laws that the search cannot write, in seven settings, with three more baselines, the other candidate sets and a second search per run, and comes with a study of the size of the report's test and of the sensitivity of the output to three tuning constants; §12.17 is a sixth, which runs the procedure with the fronts of three searches pooled against the templates alone, one search and tuned kernel estimators, on twenty new laws outside the class and twelve inside it. §12.18 has numerical audits of the report (three statistics side by side, the full screened set, and an audit of the search for the constants), §12.19 the robustness of the applications, §12.20 a re-analysis of the records of the first five evaluations, which was not specified in advance, §12.21 a numerically stable version of the reduced-form check, and §12.22 a replication of the sixth evaluation on samples that share no draws. §12.23 and §12.24 are the two evaluations, fixed in advance, of the procedure for one to three regressors, measured as curves over the number of regressors, the sample size and the strength of the instruments, and §12.25 applies it to Engel curves with two regressors under a specification fixed before its run. §12.26 has the records of every candidate of those two evaluations and the exploration on them from which the distance rule comes, which is not evidence, §12.27 the test of that rule on new samples, fixed in advance, §12.28 a second test of it, also fixed in advance, on new samples in which the control-function condition fails, and §12.29 what the rule gives on the Engel curves of §12.25, computed after the fact and not specified in advance. §12.30 is an exploration on used samples, which is not evidence, of what to report where the verdict of that rule is withheld, §12.31 the test on new samples, fixed in advance, of the extended first step that it led to, and §12.32 what an adapted form of that step gives on the Engel curves of §12.25, computed after the fact and not specified in advance, with a calibration of its test where the control-function condition holds.

Results: §12. Theory, with proofs: [THEORY.md](THEORY.md). Working paper (LaTeX source and compiled PDFs): [paper/](paper/), in two documents, the paper ([paper/main.pdf](paper/main.pdf)) and a supplement ([paper/supplement.pdf](paper/supplement.pdf)) with further theory, the two evaluations with one to three regressors in detail, the six evaluations with one regressor in full, the re-analysis of the records of the first five, the replication of the sixth, the development experiments and the applications in full. The first version was posted on SSRN on 11 October 2026 under the title "Symbolic IV: Discovering Structural Equations under Endogeneity": https://papers.ssrn.com/abstract=7598359. Repository archived on Zenodo at v0.1: https://doi.org/10.5281/zenodo.23304890. Code layout and setup: §13. Replication guide (exact versions, data provenance, measured runtimes, what reproduces exactly, where every table comes from): [REPLICATION.md](REPLICATION.md). Licences: MIT for the code ([LICENSE](LICENSE)), CC BY 4.0 for the paper ([paper/LICENSE.md](paper/LICENSE.md)); citation in [CITATION.cff](CITATION.cff).

---

## 1. The gap

Symbolic regression (SR) searches over mathematical expressions for the formula that best **predicts** $y$ from $X$, so it estimates $E[y \mid X]$.

When $X$ is **endogenous** (chosen by agents, set simultaneously with $y$, confounded, or mismeasured):

$$y = f(X) + u, \qquad E[u \mid X] \neq 0 \;\Rightarrow\; E[y \mid X] = f(X) + E[u \mid X] \neq f(X).$$

SR then returns a formula that fits well but is **not the structural law**.

Econometrics handles endogeneity in several ways, and each loses something:

| Approach | Handles endogeneity | Limitation |
|---|---|---|
| Parametric IV (2SLS / GMM) | Yes | Functional form must be known in advance |
| Sparse IV over a term library (STIV, penalized GMM, IV-Lasso) | Yes | Law must be linear in its parameters over a library fixed in advance |
| Nonparametric IV (Newey–Powell; DeepIV, KIV, DeepGMM) | Yes | Returns a black box; the estimation problem is ill-posed and unstable |
| Symbolic regression (PySR, DSR, AI Feynman, SINDy) | **No** | Interpretable formula, but of $E[y \mid X]$, not $f$ |

**Gap:** no method searches over **free-form** formulas while enforcing

$$E[\,y - f(X) \mid Z\,] = 0.$$

Two neighbours come close and are compared with the procedure (§3.2):

- **Sparse IV over a term library** selects terms under endogeneity, but only for laws that are linear in their parameters over a library chosen in advance: $a + b\log x$ yes; $x^{\theta}$ with unknown $\theta$, a kink at an unknown point, or $ax/(b+x)$ no.
- **Nonparametric IV followed by symbolic distillation** (fit $\hat f$ with KIV or DeepIV, then run SR on $(X, \hat f(X))$) does produce a formula, but inherits the instability of the NPIV fit and has no selection theory. The baseline comparison (§12.2), a development experiment on the power and log laws, makes this precise:
  - with SR's own choice of formula, distillation rarely recovers the form of the law;
  - with the formula chosen by our moment criterion on the original data, it recovers the form as often as the one-step search, at a fraction of its cost (§12.10).

  On the full grid (§12.3), for the power and log laws, plain SR's own list of candidates, scored by the moment criterion, usually contains the form of the law, and the criterion usually selects it; for the kink and saturation laws the search often does not propose the form (§10). The piece this project adds is therefore IV-based *selection* among formulas, with its theory.

**What the evaluations found about that piece.** The results above are for textbook laws in development experiments. In the evaluations specified in advance, the form of a law drawn at random from the grammar of the search is selected in 16 of 288 runs (§12.11), in none of 180 (§12.13) and in 22 of 128 (§12.17), and in 64 of 128 when the true form is put among the candidates (§12.17). The selected formula is an accurate estimate of the function when the law is a short formula; when no short formula represents the law a penalized sieve is more accurate (closer in 159 of 240 runs at $n = 2000$, §12.17). The procedure selects a parametric form and gives a verdict that can abstain; it is not a method for discovering functional forms, and not a competitor to nonparametric IV for a function of unknown shape.

## 2. Why it matters

1. **Economics:** almost every regressor of interest is endogenous: prices, schooling, hours, policy take-up. SR is starting to be applied to economic data ([Balla et al. 2025](https://doi.org/10.1057/s41599-025-04405-x); [Rossetti et al. 2026](https://arxiv.org/abs/2610.04439)), and without instruments it returns formulas for the conditional mean, which are not causal.
2. **The functional form is the policy answer:** elasticities that change with the level, thresholds, diminishing returns. Parametric IV assumes the form; black-box NPIV hides it. What the procedure delivers here is limited: in the Engel application the forms that are not rejected agree on the budget share at median expenditure and not on its elasticity or on the sign of the curvature (§12.19).
3. **A theoretical hook:** NPIV is an ill-posed inverse problem ([Newey & Powell 2003](https://doi.org/10.1111/1468-0262.00459); [Hall & Horowitz 2005](https://doi.org/10.1214/009053605000000714)). Restricting $f$ to short expressions **with bounded constants** turns it into a selection among finitely many parametric models, much as sieve methods regularize ([Blundell, Chen & Kristensen 2007](https://doi.org/10.1111/j.1468-0262.2007.00808.x); [Chen & Pouzo 2012](https://doi.org/10.3982/ecta7888)). Ill-posedness then enters only through how well the instruments separate the true formula from its competitors (the separation constant $\delta_L$, §7). Expression length alone is not enough: $\sin(c\,x)$ has four nodes, yet for large $c$ it is exactly the kind of high-frequency function that $E[\,\cdot \mid Z]$ barely sees. The restriction helps only when the law is in the class: for laws that no short formula represents, a penalized sieve is the more accurate estimate (§12.17).
4. **Beyond economics:** Mendelian randomization in epidemiology, closed-loop and errors-in-variables settings in engineering, and any system with feedback.

## 3. Related work

### 3.1 Closest work, and why each isn't the gap

| Work | What it does | Why it's not the gap |
|---|---|---|
| DeepIV ([Hartford et al. 2017](https://proceedings.mlr.press/v70/hartford17a.html)), KIV ([Singh et al. 2019](https://arxiv.org/abs/1906.00232)), DeepGMM ([Bennett et al. 2019](https://arxiv.org/abs/1905.12495)), AGMM ([Lewis & Syrgkanis 2018](https://arxiv.org/abs/1803.07164)), minimax conditional moments ([Dikkala et al. 2020](https://arxiv.org/abs/2006.07201)), DFIV ([Xu et al. 2021](https://arxiv.org/abs/2010.07154)), MMR ([Zhang et al. 2020](https://arxiv.org/abs/2010.07684)) | Nonparametric IV with ML | Black box; no formula comes out |
| IV in nonlinear system identification ([Zeiringer et al. 2026](https://doi.org/10.1016/j.jfranklin.2026.108619)) | Instruments against measurement noise | Parametric model classes, not free-form formulas; not choice-driven endogeneity |
| IV system identification with synthesized instruments ([Kuang & Lin 2026, PMLR 331](https://arxiv.org/abs/2511.09024)) | Output-error model: deterministic signal observed with measurement noise; model linear in parameters over a **known, fixed** term library; instruments built from the same data by local polynomial smoothing at off-grid points; finite-sample $L^p$ consistency | **Close neighbour, but different problem.** Only measurement noise (errors-in-variables), no structural endogeneity; explicitly *"focuses on the regression step, rather than (regularized or sequential) sparse model selection"*, so no search over formulas; no external instruments |
| Closed-form ODE discovery for treatment effects, INSITE ([Kacprzyk et al. 2024](https://arxiv.org/abs/2403.10766)) | Symbolic/closed-form causal model in longitudinal data | Assumes ignorability (no unobserved confounding) |
| Causally constrained SR, SRIT ([Yan et al., SSRN 6879831](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6879831); [code](https://github.com/Super-SUM-Plus/SRIT)) | GP-based SR (Eureqa) followed by pruning of candidate **inputs** with HSIC residual-independence tests (causal asymmetry, Markov property); output = direct-driver set + formula | **Different problem.** Selects *which variables* enter, not *how to fit* under endogeneity; guarantees assume **causal sufficiency (no unobserved confounders)**; under latent confounding it only retains variables conservatively. Authors state: *"formal guarantees under causal insufficiency remain limited."* No instruments or moment conditions |
| Causal discovery followed by SR ([Li et al. 2026](https://doi.org/10.1016/j.ejrh.2026.103355)) | Causal discovery (PCMCI) chooses variables, then SR fits | Variable selection does not remove endogeneity bias |
| SR in social science ([Balla et al. 2025](https://doi.org/10.1057/s41599-025-04405-x); [Rossetti et al. 2026](https://arxiv.org/abs/2610.04439), regional health expenditure) | Formulas for economic and sociological data | Predictive formulas; endogeneity not addressed |
| Theory-constrained SR: shape constraints ([Kronberger et al. 2022](https://arxiv.org/abs/2103.15624)), AI-Descartes ([Cornelio et al. 2023](https://www.nature.com/articles/s41467-023-37236-y)), AI Hilbert ([Cory-Wright et al. 2024](https://www.nature.com/articles/s41467-024-50074-w)), multi-view SR ([Russeil et al. 2024](https://arxiv.org/abs/2402.04298)) | Force formulas to agree with prior knowledge or with several datasets | Constrain the *form*, not the *identification*; still target $E[y \mid X]$ |

### 3.2 Literatures added after review (2026-09-30), and what we do about each

| Literature | What it does | Why it matters here | What we do |
|---|---|---|---|
| **Sparse / high-dimensional IV:** STIV ([Gautier & Rose](https://arxiv.org/abs/1105.2454)), penalized FGMM ([Fan & Liao 2014](https://doi.org/10.1214/13-AOS1202)), two-stage regularization ([Lin, Feng & Li 2015](https://doi.org/10.1080/01621459.2014.908125)), Lasso-GMM ([Caner 2009](https://doi.org/10.1017/S0266466608090099)) | Selects a sparse subset of many regressors under endogeneity | This is "SINDy with instruments" in all but name. If the law is linear in its parameters over a known library ($a + b\log x$), it already solves the problem | Main competitor for such laws. Add a **library + sparse IV** baseline (§8.1). Include laws outside any finite library ($x^{\theta}$, kink at unknown $c$, saturation): the contribution rests on these. Report where the library wins |
| **NPIV, then symbolic distillation** (the pattern of [Cranmer et al. 2020](https://arxiv.org/abs/2006.11287), applied to an NPIV fit) | Fit $\hat f$ by sieve IV, KIV or DeepIV; run plain SR on $(X, \hat f(X))$ | The obvious two-step alternative built from existing tools | Main baseline. Hypothesis: one-step wins when the NPIV fit is unstable (weak instruments, small $n$, extrapolation). If it does not, reposition the paper around distillation plus the selection theory of §7. **It did not (§12.2).** With PySR's own pick, distillation recovered the form in 2–52% of runs. Scored by MMSC on the original data, the same candidates recovered it in 74–100%, more often than the one-step search (paired $p < 0.001$); these are development runs on the power and log laws. Repositioned accordingly (§4) |
| **Model and moment selection in GMM:** [Andrews 1999](https://doi.org/10.1111/1468-0262.00036); [Andrews & Lu 2001](https://doi.org/10.1016/S0304-4076(00)00077-4); [Hong, Preston & Shum 2003](https://doi.org/10.1017/S0266466603196028) | Consistent, BIC-type criteria for choosing among moment-condition models | Gives a principled complexity penalty in place of an ad hoc $\lambda \cdot C(f)$ | Select from the Pareto front with MMSC (§6.3). Theorem 1 (§7) extends Andrews–Lu to formula classes |
| **Conditional vs. unconditional moments:** [Domínguez & Lobato 2004](https://doi.org/10.1111/j.1468-0262.2004.00545.x) | Shows that finitely many unconditional moments can lose the identification that $E[u \mid Z] = 0$ provides | Explains the finite-$K$ problem of criterion (b) | Let $K$ grow with $n$ or use kernel MMR (§6.2); report sensitivity to $K$ |
| **Parametric specification test under IV:** [Horowitz 2006](https://doi.org/10.1111/j.1468-0262.2006.00670.x) | Tests a given parametric form against the nonparametric alternative | The natural check of a selected formula | Cited only: the specification-test role is played by Hansen's $J$ and the $S$ tests of Proposition 5 (§6.4) |
| **Identification theory:** completeness is not testable ([Canay, Santos & Shaikh 2013](https://doi.org/10.3982/ECTA10851)); discrete instruments and shape restrictions ([Freyberger & Horowitz 2015](https://doi.org/10.1016/j.jeconom.2015.06.020)) | Limits of what data can say about identification in NPIV | Frames what "identification within the formula class" can claim | State restricted identification as an assumption (§5); design D4 with discrete instruments; conjecture in §7 |
| **Shape-restricted NPIV:** [Chetverikov & Wilhelm 2017](https://doi.org/10.3982/ECTA13639); [Blundell, Horowitz & Parey 2012](https://doi.org/10.3982/QE91) | Regularizes NPIV with monotonicity or Slutsky restrictions instead of a formula class | An alternative way to tame ill-posedness | Cite as the competing regularization; their gasoline estimates would be the benchmark for the gasoline application, which is deferred (§8.3, §11) |
| **Misspecified GMM:** [Hall & Inoue 2003](https://doi.org/10.1016/S0304-4076(03)00089-7) | Pseudo-true values under misspecification depend on the moments and the weight matrix | On real data the "best" formula depends on the instrument basis and $W$ | Report stability across bases and weights (§6.5) |
| **Weak identification:** [Bound, Jaeger & Baker 1995](https://doi.org/10.1080/01621459.1995.10476536); [Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151); [Andrews & Cheng 2012](https://doi.org/10.3982/ECTA9456) | Weak instruments; robust inference; parameters that are unidentified in over-parameterized models | Angrist–Krueger instruments are weak; nested formulas (e.g., $f_0 + a\,g(bx)$ with $a = 0$) leave $b$ unidentified | Demote Angrist–Krueger to a stress test (§8.3); weak-ID-robust intervals for the constants and a set of non-rejected forms (§6.4), which as computed is a screen and not a confidence set (§12.18); Andrews–Cheng tools in Theorem 1 |
| **Control functions:** [Newey, Powell & Vella 1999](https://doi.org/10.1111/1468-0262.00037) | Triangular models with a control variable | Exact assumptions behind variant (a); neither weaker nor stronger than the IV condition | Design D2 where the control function fails but IV holds (§8.1) |
| **Sieve theory:** [Ai & Chen 2003](https://doi.org/10.1111/1468-0262.00470); [Chen 2007](https://doi.org/10.1016/S1573-4412(07)06076-X); [Chen & Pouzo 2012](https://doi.org/10.3982/ecta7888) | Consistency and rates for conditional-moment models with unknown functions | Tools for the misspecified case | Route for Theorem 3 (§7) |
| **Post-selection inference:** [Leeb & Pötscher 2005](https://doi.org/10.1017/S0266466605050036) | Shows that inference after data-driven model selection is not uniformly valid | Our estimator selects a formula | Sample splitting (§6.4); no uniform claims. No interval is reported for the structural function: nominal 95% intervals of the selected formula on an independent sample cover the law in 46–58% of runs (§12.11) |

## 4. Novelty check log

| Check | Coverage | Result |
|---|---|---|
| OpenAlex: papers citing 7 core SR works (Schmidt–Lipson, AI Feynman, SINDy, DSR ×2, SRBench, 2024 review), filtered for IV / endogeneity / confounding / econometric | 7,696 papers | Nothing that enforces instruments or moment conditions |
| OpenAlex: papers citing core IV-estimation works (Newey–Powell, DeepIV, KIV, DeepGMM, AGMM, minimax CM, DFIV), filtered for symbolic / equation discovery / closed-form / genetic programming | 1,042 papers | Only black-box or kernel estimators |
| arXiv API: 14 query combinations | All of arXiv | 0 relevant |
| GitHub repository search | Public repositories | 0 results |
| Web search | General web | Nothing |
| Google Scholar (2026-09-27): `"symbolic regression" "instrumental variables"` (2 pages), `"symbolic regression" endogeneity`, `"symbolic regression" confounding`, `"symbolic regression" "method of moments"`, `"genetic programming" "instrumental variable"`, `"equation discovery" endogeneity OR "instrumental variable"` | Top 10–20 results each | No SR method with IV/GMM fitness. New neighbours: Kuang & Lin 2025, INSITE 2024, SRIT (see §3.1) |
| Full reading (2026-09-27): SRIT (Yan et al.) and Kuang & Lin 2026 | Complete texts | Neither overlaps; see §3.1 |
| Review (2026-09-30): econometrics literatures not covered by the searches above | High-dimensional IV, GMM model selection, NPIV testing and identification, symbolic distillation | No free-form formula search; library-based sparse IV and NPIV → distillation become the main baselines (§3.2) |
| Web search (2026-09-30): `symbolic regression instrumental variables endogeneity moment conditions 2026`; `SINDy instrumental variable sparse regression endogeneity library` | General web | Nothing new |
| Web search (2026-10-01), the queries left open by the first searches: `"symbolic regression" "instrumental variable(s)"`, `... endogeneity OR "unobserved confounders"`, `... "method of moments" OR GMM`; `SINDy "instrumental variables"`; `"sparse instrumental variables" dictionary OR library`; `"equation discovery" "instrumental variables" confounding` | General web | Nothing new. The 2026 references of §3.1 verified against their publishers |
| Check (2026-10-11): web (12 query families: "symbolic regression" / "equation discovery" / "genetic programming" / SINDy / PySR × "instrumental variables" / endogeneity / "moment conditions" / GMM / 2SLS / "control function" / confounding / weak-instrument tests); arXiv API (6 Boolean queries, the 100 newest "symbolic regression" entries, the econ.EM category, and econ.EM/stat × instrumental × symbolic or closed-form); OpenAlex (full-text search, 32 + 27 works, and every "symbolic regression" work since 2026-09-15, 266); Semantic Scholar (50 results; two further queries rate-limited); SSRN, RePEc, NBER, CEPR; OpenReview, PMLR, NeurIPS proceedings; GitHub | All of the above (Google Scholar itself cannot be queried automatically; its content is covered by the general web, OpenAlex and Semantic Scholar) | **Nothing that scores a formula search by instrument moments.** Adjacent 2026 work, none of it a formula search: functional-form contamination in linear IV, a test and a corrected estimator for a *given* linear specification ([Arora 2026](https://arxiv.org/abs/2609.18172)); penalized-GMM debiased inference on functionals of NPIV estimators, applied to demand elasticities ([Bakhitov 2026](https://arxiv.org/abs/2603.29889)); instrument-like representations learned by a neural network from covariates, trained on the relevance and exclusion moment conditions ([Dean et al. 2026](https://arxiv.org/abs/2602.10370)); and symbolic regression applied to regional health expenditure as a predictive tool, endogeneity not addressed ([Rossetti et al. 2026](https://arxiv.org/abs/2610.04439), §3.1). Kuang & Lin (§3.1) revised in May 2026, still a fixed library and measurement noise only |

**Blind spots:** Semantic Scholar was rate-limited; OpenAlex undercounts citations to ML conference papers; very recent preprints may not be indexed yet; the searches used SR vocabulary, so work phrased as "sparse IV over a dictionary" was found only by the review.

**Refined gap.** Neighbouring work covers these pieces separately, never together:

| Piece | Covered by | Missing |
|---|---|---|
| IV correction of coefficients | Kuang & Lin 2026; Zeiringer et al. 2026 | Only measurement noise, fixed library, no formula search |
| Sparse term selection under endogeneity | Gautier & Rose; Fan & Liao 2014; Lin, Feng & Li 2015; Caner 2009 | Law must be linear in its parameters over a library fixed in advance |
| Causal constraints inside SR | SRIT | Variable selection only; assumes no unobserved confounders |
| Endogeneity-robust function estimation | NPIV / DeepIV / KIV / DeepGMM | No explicit formula |
| Formula from an NPIV fit | NPIV + symbolic distillation | Two steps; inherits NPIV instability; no selection theory |

**Target:** a **search over free-form formulas scored by instrument moment conditions** $E[y - f(X) \mid Z] = 0$, for **structural endogeneity** (unobserved confounding, simultaneity, choice) with **external instruments**, with a **consistent selection rule** and a finite-sample account of when recovery succeeds. This is exactly the setting that SRIT's authors leave open ("causal insufficiency"). The contribution must show gains over (i) library-based sparse IV on laws that are nonlinear in their parameters and (ii) NPIV → distillation, in finite samples and under weak instruments.

**Revised after the baseline comparison (§12.2).**
- **The core of the method is the selection rule.** It is MMSC, on the original data, over free-form candidate formulas, together with its theory (§7) and the failure diagnostics. The candidates can come from any generator: the one-step search, or PySR distilling an NPIV fit.
- **Distilling a sieve-2SLS fit gave candidates at least as good as the one-step search.** Scored by the rule of §12.2, they recovered the true form in 74–100% of runs against 66–92%; under the rule of the method (§6.3), on a second run of the same units, in 96% against 97% (§12.10).
- **In that comparison the selection rule, not the generator, made the difference.** Distillation with PySR's own choice (the literature's version) recovered the form in 2–52% of runs; library IV and SRIT-style did no better.
- **The method to present:** pool the candidates from several generators and score all of them by MMSC (tested on the full grid, §12.3).
- **Unchanged:** the theorems of §7 are about the selection rule, so they apply to any generator whose candidates include the true form.

**Revised after the full grid (§12.3).**
- **The instrument does its work when formulas are scored, not when they are generated.** Plain PySR's squared-error front, scored by MMSC, recovered the law as often as the IV-specific generators in designs D1, D2 and D4. In the strong-endogeneity power-law cells, PySR's own pick recovered the form in no run at any $n$, yet its front contained the form in every run and MMSC with the structure term selected it in 90–100% of runs. IV-specific generators matter where endogeneity changes the shape of $E[y \mid X]$ (simultaneity, D3).
- **Pooling did not beat the distilled front alone.** It adds coverage, but also wrong formulas that outscore the truth.
- **The selection rule needs a structure term.** Plain BIC lets near-duplicates of the law win even at $n = 50\,000$. Adding $w \cdot \text{nodes} \cdot \ln m$ (a per-node version of Theorem 2's $\log\lvert\mathcal S_L\rvert$) raised recovery from 55% to 64% and gave 96–100% at $n = 5000$ in the $n$-scaling cells. It does not remove every near-duplicate: from $n = 10\,000$ one still wins in one or two runs of twelve (83–100% recovery).
- **The method to present:** generate candidates cheaply (plain PySR, and PySR distilled from a sieve-2SLS curve), then select by MMSC with the structure term. Contribution: the selection rule, its theory (§7) and diagnostics.

**Revised after the budget experiment (§12.6).**
- **A fixed template library of economic shapes joins the candidate generators.** Scored like any candidate, it gives full coverage of the textbook shapes at no search cost and raises recovery where the moments separate the law (the quadratic labour law 20% → 90%; the saturation law in D1 33% → 58%).
- **A larger free search helps without the templates and adds nothing with them.** Eight times the budget raised coverage from 25% to 55% of runs and recovery from 11% to 28%. With the templates in the pool the same budget changes nothing overall (34% against 35%): the extra candidates bring extra wrong formulas that outscore the truth, Theorem 2's complexity channel and the pooling result of §12.3 again. The size of the candidate pool remains a cost.
- **Two limits are stated, not fixed:** a threshold law whose kink the instruments barely see (the kink law in D1–D3), and a bend that lies at the edge of the data ($\pi = 0.5$ labour supply). The diagnostic of §6.4 flags part of these cases; the rest are failures of identification that the report does not flag.

**Revised after the comparison of selection statistics (§12.7).**
- **The $J$ statistic of the selection rule takes one weight for all candidates.** It is Hansen's $J$ with a heteroskedasticity-robust weight estimated from the residuals of a pilot sieve-2SLS fit (§6.3). The usual two-step $J$, whose weight comes from each candidate's own residuals, scores a badly fitting formula leniently and loses recovery where the instruments separate the law weakly (60% against 64% on the balanced grid; 2% against 66% for the log law under the weak instrument).
- **A scalar common scale is not the answer either.** It is the best statistic under homoskedastic errors and fails under heteroskedastic ones (92% → 73% → 43% recovery as the heteroskedasticity grows, against 85%, 88% and 82% for the pilot weight).
- **The pilot weight is not uniformly better than the two-step statistic.** On the heteroskedastic design the two tie (26 runs won, 26 lost), and three results are less favourable to the method under the pilot weight than under the two-step statistic; §12.7 lists them.
- **The first Monte Carlo and the baseline comparison (§12.1, §12.2) use the two-step statistic and no structure term.** They did not save their candidate fronts, so they could not be rescored.

**Revised after the confirmatory evaluation (§12.11).**
- **The candidates of the method are the plain front and the templates.** The comparison of candidate sets on the development runs (§12.10) suggested that the plain search with the templates recovers the law more often than the four sources pooled. An evaluation specified before its data were drawn (748 runs on new seeds, with twelve laws drawn at random and a new design) tested it, with a rule fixed in advance for which set the paper would call the method. Over the 688 one-regressor runs the plain front with the templates recovers the form in 253 and the pool in 242 (59 runs recovered only by the first, 48 only by the second; exact $p = 0.33$), so by the rule the method is the plain front with the templates; with two regressors it is the plain front (39 runs of 60 against 38).
- **The equality hides two opposite differences.** On the laws that have a template the method recovers 198 of 320 runs and the pool 152; on the laws that have none the pool recovers 90 of 368 and the method 55 (on the laws drawn at random, 60 and 16 of 288). The distilled front brings near-duplicates of the simple laws and reaches forms the plain search does not. The pool is therefore reported as an extension, for a researcher who has reason to think the law is not a textbook form; this second reading was not pre-specified.
- **On textbook laws a menu without a search does better than either** (217 of 320), and off the menu it recovers nothing (0 of 368).
- **A report of agreement is about the function, not the form.** Of the 371 one-regressor runs reported as concordant, the selected function is within 0.2 sd of the law in 352 and has the form of the law in 197.
- **Standard errors of the selected formula are not confidence intervals for the law.** Estimated on an independent sample, nominal 95% intervals cover the law in 46–58% of runs; 76–87% when the form is recovered and 24–43% when it is not.
- **The applications were selected again with the candidates of the method** from the saved searches, and both selections are reported (§12.11). The tests of the fixed forms do not depend on the candidates; the selected formula does.

**Revised after the further analyses of the confirmatory runs (§12.12).**
- **The paper is organized around the difference between the function and the form.** Of the 688 one-regressor runs a candidate has the true form in 391, and it is selected in 253 of those; the selected function is within 0.2 sd of the law in 523. The three outcomes (the form, the function, the report) are tabulated apart.
- **A nonparametric band is the alternative to intervals for a selected formula, and it is wide.** A 95% sup-t band around the sieve-2SLS curve contains the law over the central 90% of the regressor in 60% of runs at the cross-validated sieve dimension, with a median half-width of 0.22 sd, and in 97% of runs with ten terms, with a median half-width of 2.45 sd.
- **The search is stochastic, so its repetition is part of the evidence.** The searches of 152 of the runs are repeated three times on the same data, and the verdict of the report is recomputed with the distance between formulas taken over the whole sample instead of with the 5% largest differences dropped.

**Revised after the second to sixth evaluations and the audits (§12.13–§12.21).** The target stated above and the revisions that precede this one are a log of what was aimed at and when; where they disagree with this entry, this entry holds.
- **The procedure is not a method for discovering functional forms.** The form of a law drawn at random from the grammar of the search is selected in 16 of 288 runs (§12.11), in none of 180 (§12.13) and in 22 of 128 (§12.17). With the true form put among the candidates it is selected in 64 of 128 runs, where at least 80% had been expected (§12.17): the selection rule misses the form as well as the search. No result says that a search proposes a true form.
- **It is accurate when the law is a short formula, and less accurate than a penalized sieve when it is not.** Inside the class, at $n = 2000$, the selected formula is closer to the law than a penalized sieve in 116 of 144 runs; outside it the penalized sieve is closer in 159 of 240 (§12.17). The gains over NPIV → distillation and over the library that the target asked for were shown on textbook laws in development experiments only.
- **The search adds to the templates off the menu, and nothing on it.** Outside the class the procedure is closer to the law than the templates alone for 15 of 20 laws (§12.17); on the textbook laws the templates alone do what the procedure does (§12.20).
- **The verdict was amended with a reduced-form check, and is less reliable outside the class than expected.** The check was added after the second evaluation (§12.13) and tested in §12.14–§12.17. Its positive verdicts are within 0.2 sd of the law in 98 of 101 runs and 50 of 53 in the third and fourth evaluations, in 301 of 347 in the fifth (at least 90% expected) and in 43 of 56 in the sixth (at least 80% expected). Both primary expectations of the fifth evaluation failed and two of the three of the sixth. The verdict is withheld in most runs outside the class in which the formula is accurate (65 of 108 in the sixth).
- **The screened set is not a confidence set.** The statistic as computed rejects a true form more often than its level under heteroskedastic and heavy-tailed errors, and its search for the constants can stop above the minimum (§12.18).
- **The applications are not confirmatory, and the Engel elasticity is not pinned down** (§12.19).

## 5. Model and identification

- **Model:** $y = f_0(X) + u$ with $E[u \mid Z] = 0$; the target is $f_0$. The error is **additive**. Non-separable models (random coefficients, e.g. $y = w \cdot h$ with heterogeneous $w$) violate this and are out of scope for the paper; IV quantile regression ([Chernozhukov & Hansen 2005](https://doi.org/10.1111/j.1468-0262.2005.00570.x)) is the route to an extension *(beyond the paper)*.
- **Plain SR is biased:** at best it is consistent for $E[y \mid X] = f_0(X) + E[u \mid X]$. In design D1 (§8.1), $E[u \mid X] = \frac{\rho}{1+\pi^2}\log X$: for the log law the conditional mean has the right form with a biased coefficient; for every other law it has an extra $\log X$ term. Whether plain SR shows that term depends on its size relative to $f_0$. At the D1 defaults ($\pi = 1$, $\rho = 0.8$) it is $0.4\log X$, small next to $2x^{0.7}$, and in the first Monte Carlo plain PySR's own pick had the right power form in every default-setting run, with $a$ biased by 6% (§12.1).
- **Identification within the class.** Let $\mathcal F_L$ be the formula class (§6.1). We need only **restricted identification**:

$$f \in \mathcal F_L,\quad E[f(X) - f_0(X) \mid Z] = 0 \text{ a.s.} \;\Rightarrow\; f = f_0.$$

  Completeness of $X$ given $Z$ ([D'Haultfœuille 2011](https://doi.org/10.1017/s0266466610000368)) is sufficient but not necessary. The restricted condition can hold with discrete instruments, where full nonparametric identification fails ([Freyberger & Horowitz 2015](https://doi.org/10.1016/j.jeconom.2015.06.020)). Completeness is not testable in general ([Canay, Santos & Shaikh 2013](https://doi.org/10.3982/ECTA10851)), so we treat restricted identification as an assumption and measure how close it is to failing through the separation constant $\delta_L$ (§7).

## 6. Method

### 6.1 Formula class

- **Operators:** start with $\{+, -, \times, \div, \text{pow}, \log, \exp, \max\}$; add $\sin$ and $\cos$ only for laws that need them.
- **Size:** at most $L$ nodes.
- **Bounded constants:** $\lvert\theta_j\rvert \le C$. This is required, not cosmetic. Without it, terms like $a\sin(bx)$ with large $b$ can lower the moment criterion by fitting noise in directions the instruments barely see, and the theory (§7) needs a compact class.
- **Nesting constraints:** no $\exp(\exp(\cdot))$, no $\log(\log(\cdot))$, to keep formulas smooth and readable.

### 6.2 Criteria

Residual $r_i = y_i - f(X_i)$. Each criterion is minimized over formulas and their constants.

| Variant | Criterion | Assumptions and notes |
|---|---|---|
| **(a) Control function** | SR with MSE on $y$, template $f(X) + g(\hat v)$, $\hat v$ = first-stage residual | Needs a first stage $X = h(Z, v)$ invertible in $v$ with $E[u \mid v, Z] = E[u \mid v]$ ([Newey, Powell & Vella 1999](https://doi.org/10.1111/1468-0262.00037)), which is neither weaker nor stronger than $E[u \mid Z] = 0$. Fast and a strong baseline when it holds; design D2 breaks it |
| **(b) GMM with sieve instruments** *(the default, used throughout)* | $Q_n(f) = \hat g(f)^\top W \hat g(f)$, $\ \hat g(f) = \frac{1}{n}\sum_i b_K(Z_i)\, r_i$ | With 2SLS weights $W = (B^\top B/n)^{-1}$, $Q_n(f) = \frac{1}{n}\lVert A^\top r\rVert^2$, where $A$ is an orthonormal basis of the columns of $B$ (thin QR, computed once): $O(nK)$ per evaluation. **$K$ must be much larger than the number of constants**, otherwise a formula with $K$ or more constants can make the criterion exactly zero. A fixed set of unconditional moments can also lose identification ([Domínguez & Lobato 2004](https://doi.org/10.1111/j.1468-0262.2004.00545.x)), so $K$ grows with $n$. Optional second step: efficient $W$ from first-step residuals |
| **(c) Kernel MMR** | $Q_n(f) = \frac{1}{n^2}\, r^\top K_Z\, r$ | With an integrally strictly positive definite kernel, $Q = 0$ iff $E[r \mid Z] = 0$: all conditional moments at once ([Zhang et al. 2020](https://arxiv.org/abs/2010.07684)). Exact evaluation is $O(n^2)$, so use a Nyström or random-feature factor $K_Z \approx \Phi\Phi^\top$: then $Q_n = \frac{1}{n^2}\lVert \Phi^\top r\rVert^2$, **the same code path as (b)** |

(b) and (c) share one implementation: precompute an $n \times m$ matrix $A$ from $Z$ and score $\lVert A^\top r\rVert^2$.

### 6.3 Model selection

PySR returns a Pareto front (the best criterion at each complexity). Select from it with a consistent GMM model-selection criterion rather than an ad hoc $\lambda \cdot C(f)$:

- **Candidates.** The method selects among the Pareto front of a plain (squared-error) PySR search and the eleven templates of `symiv.templates`; with two or more regressors, for which there are no templates, among the plain front alone. The instrument is not used to generate candidates, only to refit, select and test them. This set was fixed by a rule written before the data of the confirmatory evaluation (§12.11). The development experiments (§12.6–§12.10) pooled four sources: the plain front, the front of a PySR search distilled from the sieve-2SLS curve, the path of a sparse-IV library and the templates; that pool is kept as an extension and reported next to the method.

- Refit the constants of each candidate by GMM and compute $\mathrm{MMSC}_n(s) = J_n(s) - (K - p_s)\ln n$ ([Andrews & Lu 2001](https://doi.org/10.1016/S0304-4076(00)00077-4)), where $p_s$ is the **number of free constants**, not the node count. With $K$ fixed across candidates this is $J_n(s) + p_s \ln n$ up to a constant. The rule used from the full grid on (§12.3–§12.7) adds a structure term:

  $$\mathrm{crit}_n(s) = J_n(s) + p_s\ln n + w \cdot \text{nodes}_s \cdot \ln m, \qquad w = 0.5,$$

  with $m$ the number of symbols in the alphabet. Ties go to fewer constants, then fewer nodes.
- **The statistic $J_n(s)$ scores every candidate with one weight** (the *pilot robust weight*):

  $$J_n(s) = n\min_{\theta}\ \hat g(s,\theta)^\top \hat\Omega^{-1}\hat g(s,\theta), \qquad \hat\Omega = \frac1n\sum_i b(Z_i)b(Z_i)^\top\bigl(y_i - \tilde f(X_i)\bigr)^2,$$

  where $\hat g(s,\theta) = \frac1n\sum_i b(Z_i)\,(y_i - f_s(X_i;\theta))$ and $\tilde f$ is a pilot estimate that does not depend on the candidates: the sieve-2SLS curve of $y$ on $X$ with the same instruments. This is Hansen's $J$ with a heteroskedasticity-robust weight that is the same for every candidate (`symiv.gmm.pilot_weight`; the default of `symiv.selection.select_mmsc`). Two other versions appear in the results:
  - the **two-step** statistic, Hansen's $J$ of each candidate after its own two-step GMM, with the robust weight of that candidate's first-step residuals. It is the statistic of the first Monte Carlo and of the baseline comparison (§12.1, §12.2), which also have no structure term. A weight that depends on the candidate scores a badly fitting formula leniently: its large residuals enter its own weight;
  - the **common-scale** statistic $n\hat Q_s/\hat\sigma^2$, with the 2SLS weight and one scalar scale for all candidates. The finite-sample theory (§7) is stated for it. It is efficient under homoskedastic errors and the wrong weight otherwise.

  §12.7 compares the three on the same candidates.
- For MMR: $n\,Q_n(s) + c\, p_s \ln n$, with $c$ calibrated by simulation.
- Cross-check: the moment criterion on held-out data (not held-out MSE, which favours $E[y \mid X]$). As a selection rule it did worse than BIC (§12.3).
- First Monte Carlo (§12.1; two-step statistic, no structure term): BIC recovered the true form most often (66–92%), then HQIC (52–68%), then AIC (28–40%). Even BIC lets contrived formulas with one extra constant through, because it does not account for the search over formula structures (§7).
- Full grid (§12.3; pilot robust weight):
  - **Add a structure term.** BIC plus $0.5 \cdot \text{nodes} \cdot \ln m$ is the best rule tested ($w = 1$ did equally well): 64% recovery against 55% for BIC on the pooled candidates (48 runs won, 5 lost; $p < 0.001$). It removes most of the near-duplicates that BIC admits at any $n$, not all of them. It costs recovery on the saturation law, whose true form is long.
  - **What did not help:** the cross-fitted moment criterion (28%), because over-parameterized formulas that contain the truth tie on held-out moments; doubling $K$ (56% against 55%; 17 runs won, 11 lost; $p = 0.35$).
  - **Kernel instruments (criterion (c))** did as well as splines, no better (55% against 55%; 17 runs won, 17 lost).

### 6.4 Inference after selection

Selection and inference use different data:

1. Split the sample: part A for search and selection, part B for everything reported.
2. On B: refit the selected formula's constants by efficient GMM; standard errors; Hansen $J$ test; weak-identification-robust (Anderson–Rubin type, [Stock & Wright 2000](https://doi.org/10.1111/1468-0262.00151)) confidence sets for the constants. The specification-test role that a [Horowitz (2006)](https://doi.org/10.1111/j.1468-0262.2006.00670.x) test would play is taken by $J$ and by the $S$ tests of item 4; Horowitz is cited, not run.
3. This is valid conditional on the selected formula. Uniformly valid inference after selection without splitting is not claimed ([Leeb & Pötscher 2005](https://doi.org/10.1017/S0266466605050036); [Berk et al. 2013](https://doi.org/10.1214/12-aos1077)) *(beyond the paper)*.
4. **Identification diagnostic** (`symiv.identification`; simulations in §12.4; [THEORY.md](THEORY.md) Proposition 5). After selection, report the first-stage $F$ of $X$ on the instruments, Anderson–Rubin intervals for the constants, and the **screened set** (the "formula confidence set" of the code and of the earlier result files): the candidate formulas whose Stock–Wright $S$ statistic the data do not reject. For an exact test evaluated at the minimum of the statistic, the set contains a true candidate form with probability at least $1 - \alpha$ whatever the instrument strength, so that when a wrong formula is selected while the true form was a candidate, it shows a second formula with that probability (Proposition 5). The set as computed is a screen and not a confidence set: the statistic has two numerical guards, it rejects the true form at the true constants in 7.2 to 14.0% of samples under heteroskedastic and $t_3$ errors at $n = 2000$ and in up to 17.5% at $n = 8000$ against a nominal 5%, and in an audit of 216 saved runs its search for the constants stops above the minimum for 22% of the forms (§12.18). The verdict is "identified", "weakly identified" (listing the formulas the data also allow) or "rejected" (no candidate of the selected form fits the moments). The paper calls the same three verdicts "concordant", "discordant" and "rejected": the code and the earlier result files print the first set of names, the paper and the files of §12.11 the second, and "concordant" says what the verdict establishes, agreement among the formulas the data do not reject to within $\tau = 0.2$ sd, which is a statement about the function and not about the form (§12.11). The distance the verdict uses drops the 5% of observations at which two formulas differ most (`distance` in the report; `distance_full` is the same over the whole sample); §12.12 recomputes the verdict with the second. The report compares candidates with one another, so it cannot see a feature of the law that every candidate misses. A **reduced-form check** (`symiv.reduced_form.control_function_deviation`, one regressor) is therefore added to it: the residual of the selected formula is regressed on a spline in $\log X$ after partialling out the first-stage basis, a spline in the first-stage residual and the gradient of the formula in its constants, and the size of what the spline still explains is the deviation, in sd of the fitted function. The amended verdict is concordant when the report is concordant and the deviation is at most 0.10. The check rests on a control-function condition ($E[u \mid X, Z]$ a function of the first-stage residual; Newey, Powell and Vella 1999), which is stronger than the moment restriction that the instruments give, and it can only withhold a verdict; it has no level, and a withheld verdict is not evidence against the formula, since the check also withholds when its condition fails. §12.14–§12.17 test it: on thirty-two new laws outside the class 301 of the 347 positive verdicts that it keeps are within 0.2 sd of the law (87%, where at least 90% had been expected; §12.16), and on twenty further ones 43 of 56 (at least 80% expected; §12.17). §12.21 has a numerically stable version of the check. Under the weak instrument (D5) the report flags 97% of the runs as weakly identified or rejected; where the instrument is strong and the selection right it flags 7% (§12.4).

### 6.5 Interpretation on real data

Real laws are rarely exactly in $\mathcal F_L$. Under misspecification, the GMM pseudo-true formula depends on the instrument basis and on $W$ ([Hall & Inoue 2003](https://doi.org/10.1016/S0304-4076(03)00089-7)); unlike least squares, there is no single natural projection. Report the selected formula across several bases (polynomial, spline, kernel) and weights, and treat stability as part of the evidence. As an empirical counterpart of $\delta_L$, report the criterion gap between the selected formula and the runner-up. **Outcome (§12.5, §12.19):** the Engel application uses one basis (splines, $K = 9$–$12$) and one weight (the pilot robust weight of §6.3 for selection, the continuously-updated robust weight for the tests), and reports the screened set and the fixed-form $S$ tests in place of a basis comparison. §12.19 repeats the search, weights the households by their survey weights and allows a bounded violation of the exclusion restriction; it does not vary the instrument basis, which is left *(beyond the paper)*. The stability found is of the level and not of the shape: five searches select five forms for the share of food at home, and the forms that are not rejected agree on the share at median expenditure, not on its elasticity or on the sign of the curvature.

### 6.6 Implementation (PySR)

- **PySR** ([Cranmer 2023](https://arxiv.org/abs/2305.01582)): custom criterion via **`loss_function`**, a Julia function `(tree, dataset, options) -> loss` ([docs](https://pysr.ai/api/)). `full_objective` is the deprecated name (see `pysr/deprecated.py`). No new search engine is needed.
- Pass $A$ into Julia as a global (via `juliacall`) before `fit`; use multithreading, not multiprocessing, so every worker sees it.
- `batching=False`: the projection needs all rows in their original order.
- The dataset holds only $X$; $Z$ enters only through $A$, so formulas cannot use the instruments.
- PySR's constant optimizer minimizes the same custom loss, so constants are fitted by the moment criterion with no extra code.
- Enforce $\lvert\theta_j\rvert \le C$ inside the loss (return a large loss otherwise); use `nested_constraints` for §6.1.
- Control function (a): `TemplateExpressionSpec(expressions=["f", "g"], variable_names=["x", "v"], combine="f(x) + g(v)")`.
- **Optional RL version** *(beyond the paper)*: Deep Symbolic Regression ([Petersen et al. 2021](https://arxiv.org/abs/1912.04871)), with reward $= -$ criterion.

## 7. Theory plan

> **What is proved ([THEORY.md](THEORY.md); three passes: the author's two, then two fresh-context referees, with a review log of what each pass found).**
> - **Theorem 1 (i)–(iii) is proved.** It holds for any candidate generator whose candidates contain a minimal true formula, an event that no result here delivers: on the eight random laws of §12.17 a candidate has the form of the law in 39 of 128 runs, and with the true form added to the candidates it is selected in 64 of 128. Corollary 1.1 gives the parametric rate when the law is in the class. The split-sample intervals, $J$ test and AR sets of (iii) were simulated (§12.4): close to nominal on fresh samples, distorted on the selection sample, and only the AR sets survive the weak instrument.
> - **Which statistic the theorems cover.** Theorem 1 is stated for one criterion with a scale common to all candidates. The pilot-weight statistic of §6.3 is that case when the eigenvalues of its weight stay bounded and bounded away from zero. For a sieve dimension chosen from a finite grid this holds if the sieve fit of each dimension settles on a limit, which is not verified for the sample-quantile knots of the code (THEORY.md, Remark 5 after Theorem 1). Proposition 1.2 proves the same consistency and rate for the two-step statistic. Theorem 2 extends to a fixed weight by an argument that is sketched, not written out; for the pilot weight its bound holds on an event whose probability is not bounded (measured on 360 runs in §12.7, the event is far from holding with constants near one at $n = 1000$ and 2000, so the bound certifies nothing at those sample sizes), and not in the heteroskedastic design of §12.7, whose errors have unbounded conditional variance; for the two-step statistic its conditions are loose.
> - **Theorem 2 is proved with explicit constants**, for GMM with orthonormal instruments, sub-Gaussian errors and a bounded Lipschitz class, with two failure channels:
>   - a separation margin $n\delta_s/\sigma^2 - (p_0 - p_s)\kappa_n$, plus deviation terms of the same order $\log n$, for wrong formulas;
>   - a complexity condition for longer or more heavily parameterized formulas.
>
>   A per-node structure penalty removes the formula size from the bound up to the local deviation term, leaving $L$ only in $3\log L$ and in the level of that term (Corollary 2.2; the theory's $w \approx 5.8$ is conservative against the empirical $0.5$). Proposition 2.4 extends the bound to the code's sample-orthonormalized criterion and an estimated scale. Corollary 2.3 (candidates from an independent sample) was simulated: the mechanism holds, but for the power law, where recovery is hardest, selection on the full sample with the structure term does better (§12.4).
> - **Proposition 5:** an Anderson–Rubin confidence set for the formula, valid whatever the instrument strength when the statistic is exact and evaluated at its minimum, is the idealized version of the identification diagnostic of §6.4. On the full-grid runs the diagnostic flags 97% of the weak-instrument runs and 7% of the strong-instrument runs whose selection was right, and its set contains the true form in 99% of the runs where it was a candidate (§12.4). The set that the report computes is not a confidence set: the statistic over-rejects under heteroskedastic and $t_3$ errors, and its search for the constants can stop above the minimum (§12.18).
> - **Discrete instruments** (Proposition 4, parts (a)–(b)): formulas with $J$ or more constants can zero the criterion. Part (c) is a conjecture with its transversality hypothesis stated.
> - **Theorem 3(a)** (fixed $L$, misspecified) and **Theorem 3(b)** (growing $L$, compact support, any number of regressors) are proved; `max` gives a spline sieve for one regressor and Bernstein polynomials give one for several. Proposition 3.3 reduces rates to a modulus of injectivity on the formula sieve; bounding it is open.
> - **Two results were added with the rewrite of the paper around the function and the form** (their statements and proofs are in the paper, Section 3 and Appendix A; the names are the labels of the paper's source, and [REPLICATION.md](REPLICATION.md) §6.2 gives the printed numbers). Proposition 1.3 states (i) and (ii) of Theorem 1 for the pilot-weight statistic as the method computes it: one weight shared by all candidates, whose extreme eigenvalues are bounded in probability, and a second step that descends from the first-step refit and need not reach the minimum. It replaces the remark cited above as the result that covers the statistic of §6.3; the eigenvalue condition is still not verified for the sample-quantile knots of the code. Lemma 5 is a weak triangle inequality for trimmed root mean squares, which carries part (d) of Proposition 5 over to the distance the report computes: under the conditions of (d), agreement within $\tau$ puts the selected function within about $1.03\,\tau$ of the law in the root mean square that leaves out the tenth of the sample where the two differ most.
> - **Machine-checked:** the deterministic content of every result above (except Lemma 2, Corollary 1.1 and Lemma 4(b), whose proofs apply cited theorems, and Proposition 1.2 and Lemma 5, which were added after the formalization and are not machine-checked) is formalized in Lean 4 with Mathlib ([lean/](lean/), [lean/REPORT.md](lean/REPORT.md)); the deterministic steps of Proposition 1.3 are in `lean/SymbolicIV/PilotWeight.lean`; the probabilistic tools Mathlib lacks enter as hypotheses. The check found a missing assumption in Theorem 3(a) ($\hat\sigma^2 = O_p(1)$) and a vacuous quantifier order in Proposition 4(b); both are repaired (THEORY.md §9, fourth pass).
>
> The plan below is kept as written.

**Setting.** $\mathcal S_L$ is the finite set of expression trees with at most $L$ nodes over the operator set. Tree $s$ has $p_s$ constants in $\Theta_s = [-C, C]^{p_s}$, and $\mathcal F_L = \{f_s(\cdot\,;\theta)\}$. The estimator is

$$(\hat s, \hat\theta) \in \arg\min_{s,\,\theta}\; Q_n\big(f_s(\cdot\,;\theta)\big) + \mathrm{pen}_n(s), \qquad \mathrm{pen}_n(s) \propto p_s \ln n / n.$$

Let $T h = E[h(X) \mid Z]$.

**Assumptions.** (A1) $E[u \mid Z] = 0$ with finite second moments. (A2) Restricted identification (§5). (A3) Each $f_s(x;\theta)$ is continuous in $\theta$ with a square-integrable envelope (protected operators, bounded support). (A4) For (c), a bounded ISPD kernel; for (b), $K_n \to \infty$, $K_n/n \to 0$, with a basis whose span is dense.

| Result | Target statement | Tools | Feasibility |
|---|---|---|---|
| **Theorem 1: consistency and selection (well-specified)** | If $f_0 \in \mathcal F_L$ with $L$ fixed, $\mathrm{pen}_n \to 0$ and $n\,\mathrm{pen}_n \to \infty$: (i) $\lVert \hat f - f_0\rVert_{L^2} \to_p 0$; (ii) with probability $\to 1$, the selected tree represents $f_0$ with the fewest constants; (iii) on the split sample, $\sqrt n(\hat\theta - \theta_0)$ is asymptotically normal under the usual rank condition (pointwise, not uniform) | Extremum-estimator consistency ([Newey & McFadden 1994](https://doi.org/10.1016/S1573-4412(05)80005-4)); consistent GMM model selection (Andrews & Lu 2001); degenerate $U$-statistics for MMR at the truth; [Andrews & Cheng (2012)](https://doi.org/10.3982/ECTA9456) for over-parameterized trees whose extra constants are unidentified | **High.** Mostly known tools; the work is careful bookkeeping (trees that represent the same function, nested trees) |
| **Theorem 2: finite-sample selection bound** (the "short formulas regularize" claim, made precise) | Separation $\delta_L = \min_{s:\, f_0 \notin f_s(\cdot;\Theta_s)}\ \min_{\theta}\ \lVert T(f_s(\cdot\,;\theta) - f_0)\rVert^2$. By (A2) and compactness, $\delta_L > 0$ even though $T^{-1}$ is unbounded. Target form: $P(\text{wrong tree}) \le \exp\{\log\lvert\mathcal S_L\rvert + p_{\max}\ln n - c\,n\,\delta_L^2\}$ | Uniform concentration over a finite union of Lipschitz-parameterized classes (bounded kernel or envelope); covering numbers | **Medium-high.** The main new result. It predicts that recovery tracks $n\,\delta_L^2$, and that $\delta_L$ shrinks with weaker instruments, larger $C$ and larger $L$. These predictions are testable in the Monte Carlo, where $\delta_L$ can be computed |
| **Theorem 3: misspecified, growing $L_n$** (consistency proved in THEORY.md on a compact support; rates and unbounded supports *beyond the paper*) | $\bigcup_L \mathcal F_L$ as a nonlinear sieve in penalized sieve minimum distance (Chen & Pouzo 2012; Chen 2007): consistency of $\hat f$ when $f_0 \notin \mathcal F_L$ for every fixed $L$ | Nested classes ($\mathcal F_L \subseteq \mathcal F_{L+1}$); lower-semicompact penalty from bounded constants; approximation inherited from the polynomial sub-sieve contained in $\mathcal F_L$ | **Consistency: medium. Rates: low.** The ill-posedness measure of a nonlinear, non-convex sieve is not standard; possibly a separate paper |
| Proposition (conjecture): discrete instruments | With $Z$ taking $J$ values, restricted identification holds generically in the distribution of $X \mid Z$ when $J > p_{\max}$ | Transversality for analytic families | Parts (a)–(b) proved in THEORY.md (formulas with $\ge J$ constants can zero the criterion); the generic part is Conjecture 4 (c), *beyond the paper* |

**Not claimed:**

- Guarantees for the genetic-programming search itself. The theorems concern the global minimizer, or any near-minimizer within $o_p(\mathrm{pen}_n)$. The Monte Carlo separates **search failures** (the true formula has a lower penalized criterion than the one found) from **statistical failures** (the estimator itself prefers a wrong formula).
- Uniformly valid inference after selection without sample splitting.

**Evidence from the first Monte Carlo (§12.1).** Failures were statistical, not search failures (2 of 200 runs). Both kinds of error that Theorem 2 has to cover appeared:
- a simpler wrong formula winning when separation is small ($x + c$ against $2x^{0.7}$ with $\pi = 0.7$, $n = 2000$); part of this failure is a property of the two-step statistic those runs selected with, not of weak separation alone (§12.7);
- a contrived formula with one extra constant winning because it fits the moments slightly better. The best of many structures beats a per-constant $\ln n$ penalty, which is why the bound carries a $\log\lvert\mathcal S_L\rvert$ term.

**Evidence from the baselines (§12.2).** The theorems are about the selection rule, not the search. In the baseline comparison the rule, not the generator, made the difference: the same rule applied to candidates from a distilled NPIV fit did better than the one-step search under the rule of that section, and as well as it under the rule of the method (§12.10). For the theory, the candidate set can come from any generator; what matters is whether it contains the true form and how many competitors it adds (the $\lvert\mathcal S\rvert$ in Theorem 2).

**Evidence from the full grid (§12.3).**
- **The limit of Theorem 1 is approached only with a structure term, and not fully.**
  - With BIC + structure, recovery reached 96–100% at $n = 5000$ (50 seeds) for every generator in the $n$-scaling cells, and 83–100% from $n = 10\,000$ to $50\,000$ (12 seeds per cell).
  - With BIC alone, 1–3 of 12 runs chose a near-duplicate of the power law at every $n$ from $10\,000$. These formulas have the same number of constants as $f_0$ but more nodes. An example is $(x\,e^{x/\max(c,\,x)})^{\theta}$, which equals $e^{\theta}x^{\theta}$ wherever $x > c$. With the structure term one such formula still wins in one or two runs of twelve.
- **The separation that predicts selection is not $\delta_L$ over all wrong trees.** Measured that way it was about 0 in every cell, so it cannot tell apart the cells where selection works, for two reasons:
  - trees with more constants than $f_0$ approximate it arbitrarily well;
  - with a 4-point instrument (D4), a tree with 4 constants can set the criterion to zero (Proposition 4(a)–(b), when its moment equations have a solution within the constant bound).
- **The quantity that matters is a penalty-adjusted margin:** $\min_s\,[\,n\delta_s/\sigma_u^2 - (p_0 - p_s)\ln n\,]$ over wrong trees with $p_s \le p_0$. Across 32 cells it tracked recovery given coverage (Spearman 0.57, $p < 0.001$): 76% when positive, 26% when not.
- **Revised target for Theorem 2.** The bound should have two terms:
  - a separation term over wrong trees with $p_s \le p_0$, using this margin;
  - a complexity term ($\log\lvert\mathcal S_L\rvert$) for the noise-fitting channel of trees with more constants.

  Near-duplicates make $\delta_s$ arbitrarily small at a fixed size, so the structure penalty belongs in the estimator, not only in the bound.

## 8. Experiments

### 8.1 Monte Carlo

The econometrician sees only $(y, X, Z)$.

**Designs**

| Design | Data-generating process | Purpose |
|---|---|---|
| D1 Confounding | $Z, v, \varepsilon \sim N(0,1)$ independent; $X = \exp(\pi Z + v)$; $u = \rho v + \sigma\varepsilon$ | Baseline. $X > 0$, so log and power laws are defined. $E[y \mid X]$ has an extra $\frac{\rho}{1+\pi^2}\log X$ term (§5). Control-function assumptions hold with the first stage on $\log X$ |
| D2 Heteroskedastic first stage | $X = \exp(\pi Z + \sigma(Z)\, v)$, $\sigma(Z) = e^{\gamma Z}$ | IV condition holds; control function fails, because $E[u \mid \hat v, Z] = \rho\,\hat v/\sigma(Z)$ depends on $Z$ |
| D3 Simultaneity | $y = f_0(X) + u$ with $f_0$ increasing (a supply curve), and $y = -\kappa\log X + \gamma Z + e$ (demand, shifted by $Z$); solve for the equilibrium $X$ numerically | Endogeneity from equilibrium, not from an omitted variable. All laws of the table below except the two-regressor one are increasing |
| D4 Discrete instrument | $Z$ uniform on $J$ points | Restricted identification with small $J$ (tests the conjecture in §7) |
| D5 Weak instrument | D1 with $\pi \to 0$ | Degradation ([Staiger & Stock 1997](https://doi.org/10.2307/2171753)); the method should report weak identification rather than a confident formula |
| D7 Held out: other distributions | D1 with $Z$ uniform on $(-\sqrt3, \sqrt3)$ and $v, \varepsilon$ Student-$t(5)$ scaled to unit variance; $\pi = 0.8$, $\rho = 0.6$, $\sigma = 0.7$ | Not used to choose any setting of the method (§12.8): bounded instrument, heavy-tailed shocks |
| D8 Held out: non-monotone first stage | $X = \exp(\pi (Z^2 - 1)/\sqrt2 + v)$; $\pi = 1$, $\rho = 0.8$, $\sigma = 0.5$ | Not used to choose any setting of the method (§12.8): $X$ is uncorrelated with $Z$, and the instrument works only through the nonlinear terms of the sieve |
| D9 Nonlinear confounding (confirmatory) | D1 with $u = \rho\,(v + (v^2 - 1)/\sqrt2)/\sqrt2 + \sigma\varepsilon$ | Used only in the confirmatory evaluation (§12.11) and fixed before any run on it: $E[u \mid X]$ is not linear in $\log X$, so $E[y \mid X]$ is not the law plus a multiple of $\log X$, the case in which a search on squared error has the law on its front |

**Laws**

| Law | Formula | In a finite library? |
|---|---|---|
| Log | $a + b\log x$ | Yes: library IV should succeed |
| Power | $a\,x^{\theta}$, $\theta = 0.7$ | No: nonlinear in $\theta$ |
| Kink | $a x + b\max(x - c, 0)$ | No: unknown $c$ |
| Saturation | $a x/(b + x)$ | No |
| Two regressors | $A\,x_1^{\alpha} x_2^{\beta}$, two instruments | No |
| Held out: shifted log | $2\log(1 + 1.5x)$ | No |
| Held out: inverse | $3 - 1.2/x$ | Yes: $1/x$ is a library term |
| Held out: exponential saturation | $3(1 - e^{-0.8x})$ | No |
| Held out: shifted power | $1 + 2x^{0.4}$ | No |

The four held-out laws are used in §12.8 and, on new seeds, in §12.11. They and designs D7 and D8 were fixed, and committed, before any run on them; no template (`symiv.templates`, §12.6) has the form of any of them. The log, power, kink and saturation laws each have a template ("laws on the menu"); the two-regressor law has none, because the templates are functions of one regressor.

**Laws drawn at random (§12.11 only).** Twelve laws drawn from the grammar of the search itself: trees of depth at most three over $+$, $-$, $\times$, $/$, powers, $\log$ and $\exp$ with $x$ and constants as leaves, from a generator with a fixed seed. A tree is kept if it has two or three free constants and at most twelve nodes, is finite on a reference sample of the D1 regressor with a standard deviation between 0.3 and 6, is not affine, has locally identified constants, and has the form neither of a law used in any earlier experiment nor of one already drawn; the first twelve kept, of 1,715 drawn, are the laws ([`experiments/phase12/laws.json`](experiments/phase12/laws.json); listed in §12.11). None has the form of a template, which was recorded and not selected on.

**Vary** (as planned): instrument strength $\pi$; $n \in \{10^3, 10^4, 10^5\}$; endogeneity $\rho$; noise; $J$ (D4); constant bound $C$; operator set; $K$ for (b) and bandwidth for (c). **Varied (§12.1–§12.3):** $\pi$ and $\rho$ jointly (default, strong and weak settings); $n$ from 1,000 to 50,000; the operator set (without `max`); $K$ (in the first Monte Carlo, and $2K$ at selection); $C$ (first Monte Carlo); spline against kernel instruments; the weight of the selection statistic, on the saved candidates and on a variant of D1 with conditionally heteroskedastic errors (§12.7). **Not varied:** the noise level, $J$ in D4, $\rho$ on its own and $C$ beyond the first Monte Carlo: a robustness appendix if cheap (§9.1).

**Metrics**

- **Form recovery** (primary): the found formula reproduces $f_0$ exactly once its constants are refit to the noise-free $f_0$, and has no more constants than $f_0$. This is unaffected by rearrangement ($\log(c\,x^k)$ vs. $a + b\log x$) and to noise in the estimated constants. The constants of $f_0$ are counted on its expression tree: $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ have two parameters and three constants on their trees, and three is the bound for them. An earlier version of the check used two for these two laws and so counted an exact formula for them as a failure; §12.8 and §12.10 are computed with the corrected count, and only the rows of these two laws changed. SRBench's SymPy check (difference or ratio simplifies to a constant) is reported alongside, but estimated constants rarely match exactly.
- $\lVert \hat f - f_0\rVert_{L^2}$ in sample and **outside the training support** (extrapolation), and the bias of the constants when the form is right. Form recovery alone misses the case where plain SR finds the right form with biased constants.
- Implied elasticities $x f'(x)/f(x)$ at quantiles of $X$.
- Search failures vs. statistical failures (§7).
- Recovery against the computed $\delta_L$ (checks Theorem 2).
- Runtime.

**Baselines**

| Baseline | Why |
|---|---|
| Plain PySR | Shows the bias |
| SRIT ([code](https://github.com/Super-SUM-Plus/SRIT)) | Closest "causal SR"; assumes no unobserved confounders |
| Oracle 2SLS with the true form | Upper bound |
| 2SLS with a wrong form | Cost of guessing the form |
| Sieve 2SLS (B-splines), KIV, DeepIV (DFIV not run) | Nonparametric IV; no formula |
| **NPIV → PySR distillation** | Main two-step competitor (§3.2) |
| **Library + sparse IV** (PySR-style term library; Lasso on instrument-projected data; STIV cited, not implemented) | Main competitor for laws linear in parameters (§3.2) |
| Control-function SR, variant (a) | Cheap alternative; should win on D1 and lose on D2 |

**Expected results** (stated so that they can fail), with outcomes from §12.1–§12.3. These outcomes are from development experiments on textbook laws, in which settings of the method were still being chosen; the evaluations specified in advance are §12.11 and §12.13–§12.17, and on laws that are not textbook forms they find less: the form of a random law of the grammar is selected in 22 of 128 runs, and outside the formula class a penalized sieve is closer to the law than the selected formula in 159 of 240 runs (§12.17).

- Plain SR returns a wrong formula or the right form with biased constants, depending on how large the endogeneity term is relative to $f_0$. **Confirmed.**
  - Its bias matches $\rho/(1+\pi^2)$.
  - On the full grid (§12.3): wherever it finds the log-law form, its slope is 2.38–2.80 against a true value of 2; under simultaneity (D3) it never finds the form.
- Library IV matches symbolic IV on the log law and fails on power, kink and saturation. **Confirmed once the library is scored by MMSC.**
  - Its Lasso path scored by MMSC recovers the log law in 75–94% of runs in D1–D4.
  - Cross-validated Lasso managed only 28–52% (§12.2).
  - It never recovers the other laws.
- One-step symbolic IV beats NPIV → distillation when the NPIV fit is unstable (weak instruments, small $n$, extrapolation). If it does not, the paper is repositioned (§3.2). **Refuted when the distilled candidates are scored by MMSC; repositioned (§4).** On the full grid (§12.3), even plain SR's candidates did as well when scored by MMSC.
- Control-function SR wins on D1 and loses on D2 (§8.1 baselines table). **Confirmed.**
  - It gives the lowest errors on D1; on D2 its form recovery falls to 0% (power law) and 42% (log law).
  - Raising $\gamma$ did not make it fail more, because $\gamma$ also strengthens the first stage (§12.3).
- Recovery tracks $n\,\delta_L^2$. **Supported in a corrected form (§7, §12.3):** recovery tracks a penalty-adjusted margin over wrong formulas with at most $p_0$ constants, not $\delta_L$ over all trees.
- Degradation under weak instruments is documented as part of the contribution. **Documented.** With $\pi = 0.1$ (D5), the selected formula has the true form in 66% of runs for the log law and 24% for the power law (50 seeds each), and in none for the other three laws. A recovered form is not an identified function there: selected formulas err by 0.2–0.6 sd in sample, and the recovered log formulas have a median slope of 2.31 against the true 2. The identification diagnostic (§6.4) flags 97% of the D5 runs as weakly identified or rejected (§12.4).

### 8.2 Simulated economic environments

- **Supply and demand with endogenous prices** (D3): in the simulation the target is the supply curve, identified by a demand shifter. The applications (§12.5) add the mirror image, design **D6**: quantity $= f_0(p) + u$ is a decreasing demand curve, the supply equation $q = \kappa\log p + \gamma Z + e$ is shifted by a cost shifter $Z$, and the price is set by equilibrium. Demand laws: constant elasticity $3p^{-0.5}$, log-linear $6 - 1.5\log p$ (in the library), hyperbolic $6/(1 + p)$. Results in §12.5.
- **Labour supply:** hours $= f_0(w) + u$ with a backward-bending $f_0$. The wage is endogenous because unobserved taste for work is correlated with productivity; the instrument is an exogenous wage shifter (e.g., a simulated tax reform). **Simulated (§12.5):** design D1 with $\pi = 0.5$ and the laws $8w\,e^{-0.5w}$ (a hump) and $5 + 2\log w - 0.6(\log w)^2$ (the textbook quadratic in logs, in the library); neither shape was in the grid of §12.3. Results in §12.5.
- *Dropped:* earnings $=$ wage $\times$ hours with heterogeneous wages. It is not additive: $u = (w - \bar w)\,h$, and $E[u \mid Z] \neq 0$ because hours respond to $w$. In logs it becomes additive, but then the "law" is an identity with coefficient 1. The motivation that earnings risk partly reflects hours choices ([Halvorsen et al. 2024](https://academic.oup.com/jeea/article-abstract/22/2/617/7251473); [Kaplan & Violante 2010](https://www.aeaweb.org/articles?id=10.1257%2Fmac.2.4.53)) belongs to the non-separable extension (§5).

### 8.3 Real applications with known answers

| Application | Data | Instrument | Known answer | Role |
|---|---|---|---|---|
| **Engel curves** ([Blundell, Chen & Kristensen 2007](https://doi.org/10.1111/j.1468-0262.2007.00808.x)) | Public: BCK's own FES 1995 extract, the `Engel95` data frame shipped with the R package [`np`](https://cran.r-project.org/package=np) (1,655 married couples with an employed head aged 25–55; 7 budget shares, log total expenditure, the head's log earnings, a children indicator). No registration or affiliation is needed: extract `np/data/Engel95.rda` from the CRAN tarball and convert it with `pyreadr` into `data/engel95.csv` (git-ignored) | Household head's earnings, for log total expenditure | Budget shares linear in log expenditure (Working–Leser) for food; quadratic in log expenditure for some goods ([Banks, Blundell & Lewbel 1997](https://doi.org/10.1162/003465397557015)) | **Primary:** continuous instrument and a formula-shaped answer |
| **Engel curves on a larger survey** | Public: Mexico's household income and expenditure survey, [ENIGH 2022](https://www.inegi.org.mx/programas/enigh/nc/2022/) (INEGI open microdata; the household summary table `concentradohogar`, 90,102 households). No registration is needed: `fetch_data.py --only enigh` downloads the CSV archive and writes `data/enigh2022.csv` (git-ignored). Sample, fixed before any run: nuclear households with a head aged 25–55, wage income and monetary expenditure, 32,007 households in 9,003 primary sampling units; 8 budget shares | The household's wages and salaries, for log total monetary expenditure | The same forms, on a sample twenty times larger than the FES extract | **A case with a strong instrument and a large sample**, in which the report can say more than "weakly identified"; tests clustered by primary sampling unit. Outcome (§12.19): for the share of food at home five searches select five forms, two of them rejected by their own test; the forms that are not rejected agree on the share at median expenditure (0.344 to 0.368 across the fits tried), not on its elasticity (0.30 to 0.52 over the constants their tests accept) or on the sign of the curvature |
| **Demand for refrigerated orange juice** ([Montgomery 1997](https://doi.org/10.1287/mksc.16.4.315)) | Public: the `orangeJuice` data of the R package [`bayesm`](https://cran.r-project.org/package=bayesm) (Dominick's Finer Foods: 83 stores, 11 products, 121 weeks, 106,139 store-product-weeks with price, margin, feature and deal). `fetch_data.py --only oj` extracts it from the CRAN tarball into `data/orangejuice_yx.csv` (git-ignored) | Log wholesale cost, price × (1 − margin), for the product's price | Constant-elasticity or semi-log demand, the two forms in common use; they imply different pass-through | **A case in which the rows are not independent:** the cost varies almost only by week, so the tests are clustered by week |
| **Gasoline demand** ([Blundell, Horowitz & Parey 2012](https://doi.org/10.3982/QE91); earlier nonparametric estimates in [Hausman & Newey 1995](https://doi.org/10.2307/2171777)) | US National Household Travel Survey 2001 (public) | Distance from the Gulf of Mexico (price shifter) | Price responsiveness that varies with price and income | **Secondary:** comparison with shape-restricted NPIV. Not run; deferred (§11) |
| Returns to schooling ([Angrist & Krueger 1991](https://doi.org/10.2307/2937954)) | Public: the Mastering 'Metrics extract `ak91.dta` (329,509 men born 1930–39), downloaded by `fetch_data.py` into `data/` (git-ignored) | Quarter of birth | None usable for functional form | **Stress test only.** The instruments are weak ([Bound, Jaeger & Baker 1995](https://doi.org/10.1080/01621459.1995.10476536)), discrete, and shift schooling only near the compulsory-schooling margin, so they cannot identify a functional form over the whole range. Success means the method reports weak identification instead of a confident formula |

## 9. Deliverables and venues

- **Open-source package:** symbolic IV on top of PySR: the criteria (a)–(c), the candidate generators including the template library, MMSC selection with the structure term, split-sample inference and the identification diagnostic (all in `src/symiv`, §13), plus the Monte Carlo benchmark suite (designs D1–D6 × laws). The public API and its documentation remain to be written (§11).
- **Paper:** an ML venue (NeurIPS / ICML causality tracks) needs §8 plus Theorems 1–2. An econometrics journal (*Journal of Econometrics*, *The Econometrics Journal*) needs full proofs of Theorems 1–2, and ideally the consistency part of Theorem 3.
- **Data:** no confidential data and no institutional access. The applications use public files (the `Engel95` data of the R package `np` and INEGI's open ENIGH 2022 microdata for the Engel curves; the `orangeJuice` data of the R package `bayesm`; the Mastering 'Metrics extract for Angrist–Krueger), downloaded by the user into `data/` and not redistributed. The full FES/LCF files at the UK Data Service are not needed.

### 9.1 Scope of the paper

**In the paper** (`paper/main.tex`): the selection rule with the structure term, the template library and the identification report (§6.3–§6.4, §12.6); Theorem 1 with Corollary 1.1, Proposition 1.3 on the pilot-weight statistic, Proposition 5 with Lemma 5 on trimmed distances, and a table of where the procedure as run departs from the one the results are about (names as in §7; [THEORY.md](THEORY.md)); one section that summarizes the first five evaluations, with a table of what each was designed to test and whether its expectations were met (§12.11, §12.13–§12.16), and the points of the re-analysis of their records that qualify them (§12.20); the sixth evaluation (§12.17); the applications, with the functionals of the food-at-home curve across the forms that the data do not reject (§12.16, §12.19); and a conclusion that states what the paper establishes, what it does not, and its limitations.

**In the supplement** (`paper/supplement.tex`, numbered with an S): the remarks and discussion that go with the results of the paper; the first five evaluations in full (§12.11, §12.13–§12.16), with the analyses of the first made after its results were read and the two bands for the function (§12.12); the re-analysis of their records (§12.20); further results of the sixth evaluation (§12.17) and the audits of the report (§12.18); Proposition 1.2 on the two-step statistic, Theorem 2 with its corollaries, Proposition 4 (a)–(b) and Theorem 3 (a) and (b) on a compact support, with their proofs; the development experiments, which are not an evaluation of the method: the evaluation of the four-source pool, the Monte Carlo, the budget experiment, the comparison of selection statistics and the comparison of candidate sets (§12.1–§12.4, §12.6–§12.8, §12.10); the simulated economic environments and the four applications in full, each with the selection of the pool and that of the method (§12.5, §12.9, §12.11); additional tables.

**Beyond the paper**, stated there as open problems or future work and marked *(beyond the paper)* wherever they appear in this file and in THEORY.md:
- rates of convergence for growing formula size (THEORY.md Proposition 3.3 reduces them to a sieve modulus; bounding it is open);
- Theorem 3 (b) on an unbounded support;
- Theorem 2 for the exact kernel criterion, and for the estimation error of an efficient weight under heteroskedasticity, which is the case of the pilot-weight statistic the experiments select with (§6.3);
- the choice of the pilot for that weight (a sieve-2SLS curve with a cross-validated dimension), which was not varied, and the convergence of the fixed-dimension sieve fit behind its weight, which is not verified;
- Conjecture 4 (c), generic identification with fewer constants than instrument support points;
- the reinforcement-learning search variant (§6.6);
- non-separable models and the IV-quantile extension (§5, §10);
- uniformly valid inference after selection without sample splitting (§6.4);
- the remaining Monte Carlo variations ($\rho$ on its own, the noise level, $J$ in D4, the bound $C$): a robustness appendix if cheap, not a requirement.

## 10. Risks

| Risk | Mitigation |
|---|---|
| Weak instruments; identification failure (completeness not holding) | Designs D4–D5; weak-ID-robust confidence sets; report the criterion gap to the runner-up; Angrist–Krueger stress test. **Outcome:** the identification diagnostic of §6.4 flags 97% of the D5 runs and 7% of the strong-instrument runs whose selection was right (§12.4). The set of non-rejected forms that it computes is a screen and not a confidence set (§12.18) |
| Oscillatory formulas exploit ill-posedness | Bounded constants, restricted operators, nesting constraints (§6.1) |
| Criterion ties at zero with finite $K$ | $K$ much larger than the number of constants and growing with $n$, or MMR (§6.2) |
| Noisier, non-convex search (the moment criterion is flatter than MSE) | Several restarts; seed with the plain-SR front; report search failures separately (§7). **Outcome (§12.1):** only 2 of 200 failures were search failures at $n = 2000$ |
| Selection, not search, is the bottleneck: a penalty too weak for the size of the search space (contrived formulas win) or too strong for weak separation (simpler wrong formulas win) | **Outcome (§12.3):** a structure term repairs most of the first failure (64% vs. 55% recovery; 96–100% at $n = 5000$, 83–100% beyond, where a near-duplicate still wins in one or two runs of twelve). The cross-fitted criterion, larger $K$ and dropping `max` did not help. The second failure is what the separation margin measures (§12.3); a selection statistic whose weight depends on the candidate makes it worse (§12.7) |
| The search never proposes the law (laws with a threshold or a ratio) | **Realized (§12.3):** no generator produced the kink law in more than 33% of runs, and the saturation law appeared in 25–58% of runs in D1–D4. **Tested (§12.6):** a fixed library of economic-shape templates gives full coverage and recovers the quadratic labour law (20% → 90%) and the saturation law in D1 (33% → 58%) where the moments separate them; an eight-fold search budget raises coverage (25% → 55%) and, without the templates, recovery (11% → 28%), but adds nothing once the templates are in the pool (34% against 35%), because more candidates also bring more wrong formulas that outscore the truth. The kink law is recovered in one run of 24 with its template in the pool and in none without: a limit the paper states. **Realized for laws that are not textbook forms (§12.17):** on eight random laws of the grammar a candidate has the form of the law in 39 of 128 runs and the form is selected in 22; with the true form added to the candidates it is selected in 64, so the selection rule misses it as well |
| The selection statistic favours badly fitting formulas, or depends on homoskedastic errors | **Tested (§12.7):** the two-step $J$, with a weight per candidate, loses recovery where separation is weak; a scalar common scale collapses under heteroskedastic errors (92% → 43%). The method uses one robust weight from a pilot fit. It is not uniformly better than the two-step statistic (a tie on the heteroskedastic design), and the pilot was not varied |
| Library IV or NPIV → distillation match the method | Laws outside any finite library; if the one-step method does not win, reposition (§3.2). **Realized for distillation (§12.2):** distillation + MMSC beat the one-step search under the rule of that section and matches it under the rule of the method (§12.10), so the contribution was repositioned to IV-scored selection over candidates (§4) |
| Misspecification on real data | Stability across instrument bases and weights (§6.5). **Realized (§12.13, §12.16, §12.17):** when no formula of the class represents the law, a penalized sieve is closer to it than the selected formula (159 of 240 runs at $n = 2000$ in §12.17), and the positive verdict of the report with the check is right in 301 of 347 runs (§12.16) and 43 of 56 (§12.17), below the 90% and 80% expected. In the Engel application the forms that are not rejected do not agree on the elasticity (§12.19) |
| Additive-error assumption fails | Out of scope for the paper; IV quantile extension (§5) *(beyond the paper)* |
| Inference after the search has selected the formula ([Berk et al. 2013](https://doi.org/10.1214/12-aos1077); [Belloni et al. 2012](https://doi.org/10.3982/ecta9626); [Chernozhukov et al. 2018](https://doi.org/10.1111/ectj.12097)) | Sample splitting (§6.4) |
| Compute: exact MMR is $O(n^2)$ per evaluation | Low-rank factor (§6.2) |

## 11. Checkpoints

The work was organized in phases, from the literature check (Phase 0) to the paper and the package (Phase 7), a comparison of selection statistics (Phase 8), an evaluation of the resulting method on the main grid, across instrument strengths and on held-out laws and designs (Phase 9), two further applications to real data (Phase 10), a set of checks of the evaluation and of the applications made after an independent read of the paper (Phase 11), a confirmatory evaluation specified before its data were drawn, which decided the candidate set of the method (Phase 12), further analyses of the runs of that evaluation, made for the rewrite of the paper around the difference between the function and the form and in answer to referee reports (Phase 13), a second evaluation specified before its data were drawn, on laws that no formula of the search can represent, with an intermediate instrument, a heteroskedastic error, a second sample size and new random laws (Phase 14), a third evaluation specified before its data were drawn, which tests the report amended with a reduced-form check on twelve new laws outside the formula class and four textbook laws (Phase 15), and a fourth evaluation specified before its data were drawn, which tests the amended report on new samples of those sixteen laws at four times the sample size, under a heteroskedastic error and with an instrument of intermediate strength (Phase 16), and a fifth evaluation specified before its data were drawn, which tests the amended report on thirty-two new laws outside the formula class, of four kinds, in seven settings and against four other estimates, with a study of the size of the report's test, of the sensitivity of the output to three tuning constants and of the use of the output in an application (Phase 17), a sixth evaluation specified before its data were drawn, of the procedure with the fronts of three searches pooled against the templates alone, single searches, the compression of nonparametric estimates and tuned baselines, on laws inside and outside the formula class (Phase 18), numerical audits of the report: its statistic with and without its guards, its verdict over all accepted constants and its minimizations (Phase 19), the two applications under other searches, assumptions and covariances (Phase 20), a re-analysis of the records of the first five evaluations (Phase 21), a numerically stable version of the reduced-form check (Phase 22), a replication of the sixth evaluation on samples that share no draws, specified before its data were drawn (Phase 24), trials on trial seeds of the generation of candidates with several regressors (Phase 25), an evaluation specified before its data were drawn of the procedure that those trials led to, for one to three regressors, as curves over the number of regressors and the sample size (Phase 26), an evaluation of the same procedure over the strength of the instruments, specified before any search on its samples (Phase 27), an application of it to Engel curves with two regressors, specified before its run (Phase 28), records of every candidate of Phases 26 and 27 with its error and an exploration on them of selection rules that use the distance of a formula from the first step, not specified in advance (Phase 29), a test of the rule that came out of that exploration on samples drawn after it was committed (Phase 30), and a second test of that rule, specified before its samples were drawn, on new samples of the heteroskedastic cell, where the control-function condition fails (Phase 31), and the same rule applied after the fact, with no specification in advance, to the saved candidates of the application of Phase 28 (Phase 32); Phase 23, an exploratory diagnosis of the selection misses of Phase 18 on its saved records (`experiments/phase23_diagnosis.py`), is not described further. Phases 2 to 11 are the experiments on which the method was developed; Phase 12 is the test of it, Phase 13 describes the runs of Phase 12 further without changing the method, Phase 14 tests the same method where Phase 12 did not, Phase 15 tests a check that was added to the report after Phase 14 was read, Phase 16 tests that check where Phase 15 did not, Phase 17 tests it on laws that neither used, and Phase 18 tests the procedure that the paper proposes, with the search repeated and pooled, against simpler competitors; Phase 24 repeats three cells of Phase 18 on independent draws. Phase 25 is development work on trial seeds for several regressors; Phases 26 and 27 test the procedure that it led to against nonparametric IV estimators, and Phase 28 applies that procedure to data. Phase 29 is exploration on the samples of Phases 26 and 27, Phase 30 tests the rule it led to on new samples, and Phase 31 tests it again where Phase 30 did not, under a heteroskedastic error; Phase 32 is a post hoc description of what that rule gives on the data of Phase 28, not a test. Phase 33 is exploration on the samples of Phases 26, 27, 30 and 31 of what to report where the verdict of that rule is withheld, and Phase 34 tests on new samples what it led to, a first step extended with products of its residuals and the instruments and reported behind a test. Phase 35 is a post hoc description of what that extended first step, in a form adapted to an exogenous regressor, gives on the data of Phase 28, with a calibration of its test where the control-function condition holds; it is not a test. Phase 36 is exploration on the samples of the evaluations from Phase 17 on, all of which had been read: rules that try the listed forms first, the strength of the instruments in the units of applied work, and intervals for an elasticity after the selection of a form; nothing in it is evidence. Phases 19 to 22 run no evaluation of the method: they audit the numerics of the report, vary the assumptions of the applications, count the saved records again and correct the arithmetic of the check; apart from one size study of Phase 19, none of them was specified in advance. The numbers follow the order in which the work was specified, not the order in which it finished: the specification of Phase 18 quotes the re-analysis of Phase 21, and its runs ended after those of Phases 19 to 22. Each list below records what a phase set out to do, what was done and when, and what remains. The results are in §12, whose subsections name the phase that produced them.

The selection rule differs between phases. Phases 2 and 3 select with the two-step $J$ statistic and BIC without a structure term (§6.3); they did not save their candidate fronts, so the numbers of §12.1 and §12.2 are those of that rule, and Phase 11 gives both rules on a second run of the same units. Phases 4 to 7 saved every front, and the figures quoted for them below and in §12.3–§12.6 are computed from those fronts with the pilot robust weight and the structure term. Phase 8 compares the statistics. Phases 9 and 10 use the rule of Phases 4 to 7 with the templates among the candidates; Phase 10 clusters the weights and the tests. Phase 11 changes nothing in the method: it re-analyses the saved searches of Phases 9 and 10 under their rule, simulates from the ENIGH sample with the application's own code, and runs the units of Phases 2 and 3 again with every front saved, so that each candidate list is selected under the rule of those two phases and under the rule of Phases 4 to 10. Phase 12 keeps that rule and compares candidate sets under it; from Phase 12 on, "the method" is the plain front with the templates (the plain front alone with two or more regressors), and the four sources pooled, the method of Phases 9 to 11, is called "the pool". The recovery check counts the constants of a law on its tree from Phase 12 on (§8.1), and Phases 9 and 11 were analysed again with that count. Phase 13 uses the rule and the candidates of the method as Phase 12 fixed them, on the 688 one-regressor runs of Phase 12; only its repetition of the searches runs new ones. Phase 14 uses the same rule and candidates, with one plain search per run, on new laws, settings and seeds. Phase 15 does the same on further new laws and seeds; the selection and the report are unchanged, and the verdict is amended: it is concordant when the report is concordant and the control-function deviation of the selected formula is at most 0.10 (§6.4). Phase 16 uses the method, the check and the amended verdict of Phase 15 unchanged, with one plain search per run, on new samples of the laws of Phase 15. Phase 17 uses the same method, check and amended verdict on new laws, settings and seeds; its second searches, its distilled fronts and its other candidate sets are comparisons, and the verdict that it evaluates is that of the plain front with the templates. Phase 18 keeps the refit, the selection, the report, the check and the threshold of Phases 15 to 17 and changes the candidate set: the fronts of three plain searches pooled with the templates; the single front with the templates, the method of Phases 12 to 17, is one of its comparisons. Phases 19 to 22 change nothing in the method. Phases 26 to 28 use another procedure, P, for one to three regressors: the candidates are the templates, the 40 forms of a compositional library best fitted to a control-function first step and the fronts of three squared-error searches on that first step's fitted values; each is refitted once by GMM with the pilot robust weight, and the selection minimizes $J$ + BIC + $0.5 \cdot \text{nodes} \cdot \ln(9 + d)$; with one regressor the verdict is the amended verdict with the stable check, and with more than one it is the report alone, the check for several regressors being recorded only. Phase 30 runs P unchanged and computes, from the same candidates, a second selection, verdict and estimate (S2, V2 and R2 of `symiv.selection2`): the criterion of P plus $50 \ln(n)$ times the squared distance of the formula from the first step, a verdict that is positive when the $J$ test does not reject and that distance is at most 0.1, and the first-step spline where the verdict is not positive; Phase 29 explores such rules on the records of Phases 26 and 27, and Phase 31 computes those of Phase 30, with the same code and constants, on its own samples; Phase 32 applies the same code and constants to the candidates that Phase 28 saved, with the $J$ of those runs, whose weight is clustered by primary sampling unit. Phase 34 runs P unchanged, computes S2, V2 and R2 with the same code and constants, and adds a third reported estimate (R3 of `symiv.extcf`) that changes no selection and no verdict: the S2 formula where V2 is positive, and elsewhere the extended control function if the test LM2 rejects at a p-value below 0.0001 and the first-step spline if it does not; Phase 33 explores such rules on the candidate records of Phases 29, 30 and 31. Phase 35 runs no search and no selection: on the 24 runs of Phase 28 it computes LM2 and x2 in a form adapted to the exogenous regressor of that application (the first-stage residual of the endogenous regressor only; `fit_extended_exog` in `experiments/phase35_enigh2_extcf.py`, which is not `symiv.extcf` and was not tested by Phase 34) and R3 by `symiv.extcf.report3`, unchanged, with the S2 and V2 that Phase 32 recorded. Phase 36 runs no search and changes no default: it applies the criterion of P to subsets of the candidates recorded in Phases 29, 30, 31 and 34, with gates on the $J$ test and on the distance from the first step, computes S2, V2 and R2 with their constants unchanged on the saved candidates of Phases 17, 18 and 24, and for its intervals selects by the criterion of P among the library and the templates on one half of a sample. The committed results of every phase up to Phase 24 use the reduced-form check as it was coded for Phase 15, and the stable version of Phase 22 enters only the sensitivity counts of §12.17 and §12.21; Phase 26 uses the stable version in its verdict with one regressor.

### Phase 0: literature and novelty
- [x] OpenAlex, arXiv, GitHub and web searches (2026-09-26)
- [x] Google Scholar queries (2026-09-27)
- [x] Read SRIT in full: independence-test pruning of inputs; assumes causal sufficiency; no instruments
- [x] Read Kuang & Lin in full: IV for coefficients only (fixed library, measurement noise); no model selection
- [x] Review: add high-dimensional IV, GMM model selection, NPIV testing and identification, distillation (2026-09-30, §3.2)
- [x] Sparse-IV estimator for the library baseline: settled in Phases 3–4 by the instrument-projected Lasso path scored by MMSC (§12.2–§12.3), in the spirit of Lin, Feng & Li (2015); STIV (Gautier & Rose) and Fan & Liao (2014) are cited as the alternatives, not implemented
- [x] Selection criterion and the rule for $K$: settled by Phases 2–4 (MMSC-BIC with the structure term; $K \approx n^{1/3}$, and doubling $K$ at selection changes nothing, §12.3); Andrews & Lu (2001) is the reference for MMSC
- [x] Horowitz (2006): cite only. The specification-test role is played by Hansen's $J$ and the $S$ tests of Proposition 5 (§6.4)
- [x] New searches (web, 2026-10-01): "symbolic regression" with "instrumental variable(s)", endogeneity, "unobserved confounders" or "method of moments"; SINDy with "instrumental variables"; "sparse instrumental variables" with dictionary or library; "equation discovery" with instrumental variables and confounding. Nothing new: no symbolic-regression or equation-discovery method scores formulas by instrument moments; the neighbours of §3.1 stand
- [x] 2026 references verified (2026-10-01): Kuang & Lin (arXiv 2511.09024, to appear at L4DC 2026); Zeiringer, Garnier & Horn (*J. Franklin Institute* 363(7), May 2026); Li, Feng & Cui (*J. Hydrology: Regional Studies* 65, June 2026)
- [ ] Optional: ask one nonparametric-IV researcher whether they know of related work

### Phase 1: infrastructure (done 2026-09-30; §13)
- [x] Repository skeleton: `src/symiv/{dgp, criteria, baselines}`, `experiments/`, `tests/`
- [x] DGPs D1–D5 with seeds, returning $(y, X, Z)$, the true $f_0$, and the hidden errors for checks
- [x] Criterion matrix $A$: B-spline (or polynomial) basis, orthonormalized by SVD so discrete instruments drop collinear columns, for (b); Nyström features for (c). $K$ defaults to about $n^{1/3}$
- [x] Julia `loss_function` computing $\lVert A^\top r\rVert^2/n$, with a soft penalty beyond the constant bound $C$ (the hard bound is enforced in the GMM refit). Verified to match the Python criterion to $10^{-6}$ on every Pareto-front formula
- [x] Unit test: the criterion is over 20× larger at $E[y \mid X]$ (plain SR's target) than at $f_0$, for both criteria; $J$ at the truth averages $K$ over 200 draws
- [x] MMSC selector over the Pareto front (two-step efficient GMM refit, $J_n - (K - p_s)\ln n$); picks the true form over both a wrong form and an over-parameterized form that contains it
- [x] Recovery checks: numerical form recovery (primary) and SRBench's SymPy check
- [x] Search-failure vs. statistical-failure diagnostic (tested on a search failure and on an unidentified design with $\pi = 0$)
- [x] End-to-end smoke run (`experiments/smoke_pysr.py`, D1, power law, $n = 2000$): symbolic IV selected $2.02\,x^{0.693}$ (outcome: success); relative function error 0.014 vs. 0.091 for plain PySR

### Phase 2: first Monte Carlo (done 2026-09-30; results in §12)
- [x] D1 with the power law $2x^{0.7}$ and the log law $1 + 2\log x$, $n = 2000$, 50 seeds, in a default setting ($\pi = 1$, $\rho = 0.8$) and a strong-endogeneity setting ($\pi = 0.7$, $\rho = 1.2$)
- [x] Plain PySR's bias measured as function error, extrapolation error, elasticity and implied constants, not only form recovery. Its slope bias matches $\rho/(1+\pi^2)$ to two decimals
- [x] Plain SR selected with a stated rule: least-squares refit, then $n\log(\mathrm{RSS}/n) + p\,\kappa_n$ with the same $\kappa_n$ as MMSC; PySR's own pick reported alongside
- [x] Symbolic IV recovery rate over 50 seeds: 66–92% with BIC; errors within about 1.5× of the true-form IV fit
- [x] MMSC gap to the runner-up tracked: median 2.2–4.7 under BIC, 0.8–0.9 under AIC
- [x] Sensitivity to $C$ and $K$ (20 seeds, power law, strong setting): $K$ matters (30% at $K = 8$, 70% at $K = 25$); $C$ does not, with this operator set

### Phase 3: baselines (done 2026-10-01; results in §12.2)
- [x] Oracle 2SLS and wrong-form 2SLS (linear, log, power forms)
- [x] Sieve 2SLS (B-splines in log x, J by held-out moment criterion), KIV (Singh et al.'s split-sample tuning), DeepIV (torch; first 20 seeds)
- [x] NPIV → PySR distillation from each NPIV fit, with PySR's own pick and with MMSC on the original data
- [x] Library + sparse IV (9-term library, instrument-projected cross-validated Lasso, GMM refit; in the spirit of Lin, Feng & Li 2015)
- [x] Control-function SR with `TemplateExpressionSpec` f(x) + g(v̂)
- [x] SRIT: the original is not runnable (its code link returned 404 on 2026-09-30; it used the commercial Eureqa engine). Replaced by a simplified SRIT-style reimplementation with PySR and HSIC pruning, clearly labelled
- [x] Run on the Phase 2 D1 cells (same data) and on D2, 50 seeds each: 300 runs, 0 method errors

### Phase 4: full grid (done 2026-10-01; headline cells raised to 50 seeds 2026-10-02; results in §12.3)
- [x] Pooled candidates: pooling raised coverage (79% vs. 74% for the distilled front) but brought about three times as many wrong formulas that beat the truth. Recovery: 55% pooled vs. 58% distilled (BIC); 64% for both with the structure term
- [x] Why distilled candidates select better: their fronts hold fewer formulas that outscore the truth (0.9 vs. 1.3 per run) and contain the true form more often (74% vs. 65%), as hypothesized
- [x] Library + MMSC: the Lasso path scored by MMSC recovers the log law in 75–94% of runs (D1–D4), against 28–52% with cross-validation. The Phase 3 failures were the tuning; the library's limit is coverage
- [x] Control-function SR on D2 with $\gamma \in \{0.45, 0.6\}$: power-law recovery stays at 0%; log-law recovery rises (83%, 100%), because $\gamma$ also strengthens the first stage. Inconclusive by design
- [x] All laws × D1–D5 at $n = 2000$ (5 laws, 24 cells, 12 seeds)
- [x] Recovery as $n$ grows ($1\,000 \to 50\,000$), strong setting: 96–100% at $n = 5000$ with the structure term (50 seeds at $n \le 5000$) and 83–100% beyond (12 seeds); BIC alone plateaus at 75–92% for the power law (near-duplicates), and with the structure term a near-duplicate still wins in one or two runs of twelve from $n = 10\,000$
- [x] Selection rules: structure term (best: +9 points); cross-fitted criterion (worst: −27 points)
- [x] Default $K$: doubling $K$ at the selection stage makes no detectable difference (56% vs. 55%, $p = 0.35$); keep $n^{1/3}$
- [x] Operator ablation without `max`: no gain (all paired differences within 3 runs, $p \ge 0.5$); contrived winners use other operators
- [x] Criterion (c) vs. (b): kernel instruments no better than splines at selection (55% vs. 55%; 17 runs won, 17 lost)
- [x] Separation: $\delta_L$ over all wrong trees is uninformative; a penalty-adjusted margin over wrong trees with $\le p_0$ constants tracks recovery (Spearman 0.57)
- [x] Write up the first results (§12.3)
- [ ] Remaining variations: $\rho$ on its own (it moved only with $\pi$), the noise level, $J$ in D4, the bound $C$ beyond Phase 2, and 20 seeds instead of 12 in the non-headline cells *(beyond the paper: a robustness appendix if cheap, §9.1)*
- [ ] Control function: a design that breaks its assumption without strengthening the instrument (e.g. vary $\gamma$ at a fixed variance of $X$ given $Z$) *(beyond the paper)*
- [x] Search coverage for the kink and saturation laws: templates, a larger budget, more restarts: done 2026-10-02 (§12.6). Templates recover the saturation law in 58% of D1 runs (from 33%); an eight-fold budget raises coverage and, without the templates, recovery (11% → 28%); the kink law is recovered in one run at $n = 2000$, with its template in the pool
- [ ] Structure term: tune $w$ and the per-node cost; check the loss on long true forms (saturation) *(beyond the paper; with the template library the saturation law is recovered in 58% of D1 runs, §12.6)*
- [x] Weak-identification warning: done in Phase 5 (`symiv.identification`, §6.4, §12.4): first-stage strength, AR intervals and the formula confidence set

### Phase 5: theory (three passes done 2026-10-01; [THEORY.md](THEORY.md), simulations in §12.4)
- [x] Formal setup and assumptions: (A0)–(A3), (A2$_K$) and (A5). Trees that represent the same function are handled through the set of minimal true trees $\mathcal S_0^{\min}$; recovering the form means selecting any of them. Second pass: parameter sets made compact where a formula can be undefined
- [x] Theorem 1 (i): consistency, for any generator whose candidates contain a true tree; Corollary 1.1: parametric rate when the law is in the class
- [x] Theorem 1 (ii)–(iii): selection consistency (needs only $nQ_n(f_0) = O_p(1)$ and $\kappa_n \to \infty$); split-sample normality, $J$, and Anderson–Rubin sets
- [x] Theorem 2: finite-sample bound with a separation channel and a complexity channel, **all constants explicit** (second pass: the chaining step with an unknown constant was replaced by a projection bound). Corollary 2.2: a per-node structure penalty makes it free of the formula size, up to $3\log L$ and the local deviation term; the condition on $w$ is explicit
- [x] Theorem 2 extensions: the code's sample-orthonormalized criterion and an estimated scale (Proposition 2.4, Corollary 2.5); general weights and the Nyström kernel criterion by a substitution rule
- [x] Discrete-instrument proposition: parts (a)–(b) proved (formulas with $\ge J$ constants can zero the criterion; checked numerically on D4); part (c) is a conjecture with its transversality hypothesis stated
- [x] Theorem 3 (a): fixed $L$, misspecified law, convergence to the pseudo-true set
- [x] Theorem 3 (b): consistency as $L$ grows, proved directly on a compact support; approximation within a Lipschitz ball by `max` hinges (one regressor) and by Bernstein polynomials (any number of regressors)
- [x] Simulated Theorem 1 (iii) on the Phase 4 fronts: coverage of the constants 91–94% on fresh samples (nominal 95%); 85–89% on the selection sample in D1–D3; under the weak instrument only AR sets keep their coverage
- [x] Tested Corollary 2.3: fewer wrong candidates beat the truth when selection uses an independent sample, but for the power law full-sample selection with the structure term recovers more; for the log law the two are level
- [x] Proposition 5: an identification-robust confidence set for the formula, the diagnostic built on it (`symiv.identification`, §6.4), and its evaluation on all 630 Phase 4 breadth runs (after the 50-seed extension): 97% of the D5 runs flagged, 7% false alarms, 99% coverage of the true form
- [x] Rates: parametric when the law is in the class (Corollary 1.1); for growing $L$, reduced to a modulus of injectivity on the formula sieve (Proposition 3.3)
- [ ] Bound that modulus for formula sieves (the open rate problem; $\mathcal F_L - f_0$ is not a linear space) *(beyond the paper)*
- [ ] Theorem 3 (b) on unbounded supports: envelope-respecting approximants and a deviation bound with an unbounded envelope *(beyond the paper)*
- [ ] Theorem 2 for the exact kernel criterion (degenerate U-processes) and for the estimated efficient weight under heteroskedasticity *(beyond the paper)*
- [ ] Conjecture 4 (c): a design family of dimension $\ge J - p_s$ for which the regular-value condition can be verified *(beyond the paper)*
- [x] Third pass (2026-10-01): two fresh-context referees (separate model instances, one per half of THEORY.md) read the proofs cold. The theorem statements and proofs stood; they found one error in an informal reading of Theorem 2 ($k_s \le p_s$ fails for trees nonlinear in their constants), three errors in Proposition 5 (the sample envelope needs a stated condition, part (b) was a conditional claim, one $O_p(1)$ step), a missing probability in Corollary 2.5, and that Corollary 2.2's constants certify nothing at $n = 2000$. All fixed; THEORY.md §9 lists them. A human reading before submission remains advisable, not a blocker

### Before the paper (required; all done by 2026-10-02)
- [x] Weak-identification diagnostic (2026-10-01): first-stage $F$, AR intervals for the constants and the formula confidence set of THEORY.md Proposition 5, in `symiv.identification`; evaluated on every Phase 4 breadth run (§12.4)
- [x] **More seeds in the headline cells** (done 2026-10-02; §12.3). The 15 cells the paper leans on (D1 default and strong × log and power; D3 × log and power; D5 × all five laws; the $n$-scaling cells at $n \le 5000$) now have 50 seeds: 570 extra searches in 8 hours, no errors. Their intervals are ±7–14 points: D1 98% for both laws; D3 86% (log) and 56% (power, with coverage 84%); D5 66% (log), 24% (power) and 0% for the other three laws; $n$-scaling with the structure term 76% → 88% → 98% for the power law and 86% → 90% → 98% for the log law at $n = 1000, 2000, 5000$ (pooled candidates)
- [x] The simulated economic environments (demand with a cost shifter; labour supply) and the Angrist–Krueger stress test are done (§12.5)
- [x] One real application with a known functional form (2026-10-01): the Engel curves on BCK 2007's public FES 1995 extract (§12.5). The food share is compatible with Working–Leser in all three samples, the motor share needs a quadratic term, and on 628–1,655 households the method reports one of the 21 runs as identified (three verdicts are "rejected", seventeen "weakly identified") rather than a confident formula
- [x] **A search budget that reaches three-constant formulas.** In the labour-supply control, selection chose the true form whenever it was a candidate, but the search proposed the quadratic-in-logs labour law in only 20–45% of runs, the kink law in at most 33% and the saturation law in 25–58% of the D1–D4 runs (§12.3, §12.5): the Phase 2–6 budget (40 iterations, maximum size 15, default operators) is what every result so far was obtained with. Before the paper, rerun the cells with a three-constant or threshold law under a larger budget (more iterations and populations, size up to 25, restarts with different seeds) and with templates for the economic shapes (`a + b log w + c (log w)^2`, `a x + b max(x − c, 0)`); report coverage before and after, since coverage, not selection, is the binding constraint in those cells. **Done 2026-10-02** (`experiments/phase7_budget.py`, §12.6): an eight-fold budget raised coverage from 25% to 55% of runs and recovery from 11% to 28% ($p = 0.004$), with more beaters per run; the template library (`symiv.templates`) gave full coverage and raised recovery to 35% overall and to 90% for the quadratic labour law with the strong shifter, at no extra search cost; with the templates in the pool the larger budget adds nothing (34%). The kink law is recovered in one run (D1, with its template), and the quadratic law at $\pi = 0.5$ is found by the large budget in 90% of runs and selected in 20%: separation, not search, is the limit there, and the paper says so. Templates join the method; a larger search is optional
- [x] Reading of the proofs by fresh-context referees (2026-10-01; Phase 5 list above, THEORY.md §9). A human reading before submission is advisable but not required to finish the paper
- [x] **Machine check in Lean 4** (2026-10-15; [lean/](lean/), report in [lean/REPORT.md](lean/REPORT.md)): the deterministic content of every result except Lemma 2, Corollary 1.1 and Lemma 4(b) is formalized with Mathlib and compiles without `sorry`; the probabilistic tools Mathlib lacks enter as hypotheses. It found a missing assumption in Theorem 3(a) and a vacuous quantifier order in Proposition 4(b), both repaired on the AfterDraft branch (THEORY.md §9, fourth pass)

### Beyond the paper
See §9.1: listed there so they do not read as blockers, and marked *(beyond the paper)* in place.

### Phase 6: applications (done 2026-10-01; the secondary gasoline application deferred)
- [x] Simulated demand and labour-supply environments (2026-10-01; §12.5): design D6 and five new laws; demand curves recovered in 75–100% of runs with near-oracle error and the right elasticity; the backward-bending laws show the limits (the bend must be inside the data and the instrument's reach; 3-constant forms are proposed by the search in only 20–45% of runs)
- [x] Engel curves, pipeline (2026-10-01): `phase6_engel.py` selects the formula, tests the Working–Leser and quadratic forms, and runs the identification report; self-tested on synthetic FES-like data (§12.5)
- [x] Engel curves, data (2026-10-01): BCK 2007's own FES 1995 sample is public (the `Engel95` data of the R package `np`; `fetch_data.py`), so no registration was needed. Seven budget shares × three samples (all couples, without children, with children), 21 runs; results in §12.5. The NPIV curve itself is not replicated (BCK's sieve and ours differ); the Working–Leser and quadratic forms are tested by their S tests and the quadratic term's AR interval
- [ ] Gasoline demand (secondary; deferred, not run): the NHTS 2001 household file is public but the price variable must be merged from an external source and the instrument definition confirmed in BHP 2012 before anything can be run
- [x] Angrist–Krueger stress test (2026-10-01): replicates $F = 4.9$, OLS 0.071, 2SLS 0.089; with the 30 instruments the method reports weak identification instead of a formula, with the 3 it selects a constant and rejects it, and with both the AR interval for the return includes zero (§12.5)

### Phase 7: package and paper
- [x] Replication guide (2026-10-02): [REPLICATION.md](REPLICATION.md), with the frozen Python and Julia environments, data checksums, measured runtimes, the table-to-script map and the rerun scripts in `replication/`
- [ ] Package API and documentation; release the benchmark suite
- [x] Paper revised (2026-12-05): the Monte Carlo is organized by claim, with the evaluation of the method (§12.8) first and the comparisons behind its components (§12.1–§12.7) after; results are numbered by LaTeX, with the correspondence to the names of [THEORY.md](THEORY.md) and the Lean files in [REPLICATION.md](REPLICATION.md) §6.2; 63 pages at that date, 70 with the additions of Phase 11
- [x] Paper revised for Phase 12 (2026-12-06): a section "A confirmatory evaluation" before the Monte Carlo, whose sections are now presented as the experiments on which the method was developed; abstract, introduction and conclusion rewritten around the confirmatory results; the applications report the selection of the pool and that of the method; 86 pages
- [x] Paper rewritten (2026-12-06) under the title "Symbolic IV: Selecting Formulas for Structural Functions under Endogeneity" (the earlier title was "Symbolic IV: Discovering Structural Equations under Endogeneity"; the present title, "Symbolic IV: Selecting Economic Functional Forms under Endogeneity", dates from 2026-12-19), around the claim that the instruments pin down the function and not the form. It is now two documents that refer to each other: the paper ([paper/main.tex](paper/main.tex), 45 pages: introduction, model, theory for an idealized procedure, implementation, evaluation, applications, conclusion, and an appendix of proofs) and a supplement ([paper/supplement.tex](paper/supplement.tex), 49 pages, numbered with an S: further theory, the finite-sample selection bound, proofs, the development experiments, the evidence on the components, the applications in full, additional tables). Two results are new, a proposition on the pilot-weight statistic and a lemma on trimmed distances (§7); the evaluation section has the analyses of Phase 13. [REPLICATION.md](REPLICATION.md) §6 has the new numbers of the tables, figures and results
- [x] Paper draft (2026-10-11): [paper/main.tex](paper/main.tex), compiled to [paper/main.pdf](paper/main.pdf) (40 pages in that first version), proofread twice against the sources (one independent fresh-context read, one by the author's assistant); to be posted as a preprint (SSRN, MPRA, Zenodo; [paper/SUBMISSION.md](paper/SUBMISSION.md)). Venue per §9 after the author's own reading

### Phase 8: the selection statistic (done 2026-12-04; results in §12.7)
- [x] The statistic in the theory compared with the one in the code: the experiments selected with the two-step $J$, a weight per candidate, while the theorems assume one criterion for all candidates. THEORY.md Proposition 1.2 proves consistency for the two-step statistic
- [x] Rescoring of the saved Phase 4 fronts ($n \le 10\,000$; 1,050 runs, no new searches) under five statistics: two-step, common scale with the true and with a sieve-residual variance, own scale, pilot robust weight
- [x] A design with conditionally heteroskedastic errors (D1 strong setting, errors scaled by $\exp(hZ - h^2)$, $h \in \{0, 0.5, 1\}$; 360 new runs), which separates the scalar common scale from the pilot robust weight
- [x] The pilot robust weight adopted as the selection statistic (`symiv.gmm.pilot_weight`; defaults `symiv.selection.WEIGHT = "robust"`, `STRUCTURE = 0.5`), and the analyses of Phases 4 to 7 recomputed with it from the saved fronts
- [x] What moved against the method with the pilot weight, reported in §12.7: the diagnostic's false alarms (7%, against 4% under the two-step statistic) and its detection of the weak instrument (97% of runs, against all of them); a near-duplicate of the power law that wins in one or two runs of twelve at $n \ge 10\,000$ despite the structure term; the synthetic Engel check, which selects a near-duplicate of the planted line
- [x] The event on which the finite-sample bound of Theorem 2 holds for the pilot weight, measured on the 360 runs of the heteroskedastic design (`experiments/phase8_sandwich.py`; §12.7): the constants that sandwich the estimated weight around its limit are far from one at $n = 1000$ and 2000 (median ratio 9.7 at $h = 0$, 161 at $h = 1$; 2.4 already for the second moment of the instruments), so the bound certifies nothing at these sample sizes; consistency is unaffected
- [x] Phases 2 and 3 with the pilot weight and the structure term: their fronts were not saved, so this needed new searches; the same units were run again with the fronts saved and selected under both rules (Phase 11, §12.10). The original scripts pin the rule they were run with (`OLD_RULE`)
- [ ] Other pilots for the weight (the sieve-2SLS curve with a cross-validated dimension is the only one tried), and other forms of heteroskedasticity, designs and laws on the heteroskedastic design
- [x] Machine check of the remark that extends Theorem 1 to the pilot weight: the deterministic core in Lean (`lean/SymbolicIV/PilotWeight.lean`, 12 theorems); the probabilistic steps are not formalized
- [ ] A finite-sample bound for the pilot-weight statistic (a concentration result for its weight; the event it would have to control was measured, §12.7, and is far from holding with constants near one at $n = 1000$ and 2000), and a machine check of Proposition 1.2 *(beyond the paper)*

### Phase 9: the method as presented, instrument strength and held-out designs (done 2026-12-04; results in §12.8)
- [x] The method as presented (plain and distilled PySR, the library path and the templates; pilot-weight $J$, BIC and the structure term; the diagnostic) evaluated on every cell of the main grid, with every cell at 30 seeds or more (270 new searches for the fifteen cells that had 12) and the templates compared with the same candidates without them and with the templates of the true form left out
- [x] Instrument strengths between the weak and the default design: D1 with $\pi \in \{0.2, 0.3, 0.5\}$, log and power laws, 30 seeds (180 new searches)
- [x] Four laws and two designs fixed and committed before any run on them (commit `21805a1`), so that no setting of the method was chosen on them: 480 new searches
- [x] How often the formula is right for each verdict of the diagnostic, and how far the wrong ones are
- [x] A real application in which the instrument is strong and the method returns a formula of its own: Phase 10

### Phase 10: two applications with clustered tests (done 2026-12-04; results in §12.9)
- [x] Cluster-robust moment variance (`symiv.criteria.clustered`): the pilot weight, the two-step weight, the S statistic and the Wald standard errors use the sums of the moment contributions within clusters; `tests/test_clustered.py`
- [x] Orange-juice demand at Dominick's, 11 products × 2 sets of controls (22 runs): the cost instrument varies almost only by week; with the tests clustered by week every run is weakly identified, and with the store-weeks treated as independent the two textbook forms are rejected for 9 to 11 of the 11 products. No formula is delivered, and the report says why
- [x] Engel curves on ENIGH 2022, 8 shares × 3 samples (24 runs), sample and design fixed before any run: 6 identified, 6 weakly identified, 12 rejected; for food at home a formula that passes its test while the Working–Leser and quadratic forms are rejected
- [x] Hold-out check: the method run on half of the primary sampling units and the selected formula, constants fixed, tested on the other half
- [ ] The US Consumer Expenditure Survey was the first choice for the larger Engel sample; its download site refuses automated clients, so it was not used
- [ ] Survey weights; other instruments for expenditure; a model for the shares with many zeros (participation and amount); a comparison across instrument bases *(beyond the paper)*
- [ ] An application with a strong instrument for a price: the orange-juice data have 121 weeks of cost variation, too few for the shape of demand *(beyond the paper)*

### Phase 11: checks after an independent read (done 2026-12-06; results in §12.10)
An independent read of the revised paper listed analyses that would test its claims; the method is not changed by any of them.
- [x] A figure of the food-at-home share on ENIGH: binned means, the sieve 2SLS curve, the Working–Leser and quadratic fits, the formula selected on the full sample and the one selected on half of the sampling units (`paper/figures/enigh_food.pdf`)
- [x] Four checks of the tests and of the selection on the saved searches of Phase 10: the critical value $\chi^2_{K-p}$ in place of $\chi^2_K$; the hold-out statistic with the estimation error of the constants; the BIC term with the logarithm of the number of clusters; the S statistic against the number of optimizer starts
- [x] Candidate sets under the rule of the method on the 1,560 saved searches of Phase 9: the four sources pooled (the method), the templates alone, the plain search with the templates, everything but the templates, the distilled search with the templates
- [x] 95% Wilson intervals for every rate of the paper's tables of the evaluation
- [x] A simulation calibrated to the ENIGH food-at-home sample: size and power of the clustered S test (500 replications for each of three planted laws) and the whole method, searches included, on 20 replications of each
- [x] Phases 2 and 3 run again with every front saved (200 and 300 units, the same seeds and data), each candidate list selected under both rules: the tables are in [`experiments/phase11/rerun.md`](experiments/phase11/rerun.md)
- [x] A menu of parametric forms with a specification test in place of the criterion, on the same 1,560 saved searches: the 11 templates, each tested by the $J$ test on the sieve instruments, the simplest form not rejected kept (2026-12-06). A kernel-based specification test of the kind of Horowitz (2006) was not run
- [x] The orange-juice application run again with every front and every scored candidate saved (22 runs, 2026-12-06), which makes the check of the BIC term exact for that application: [`experiments/phase11/oj.md`](experiments/phase11/oj.md)
- [x] The plain search with the templates as a method of its own, on runs not used to find it: Phase 12
- [x] Phases 9 and 11 analysed again with the corrected recovery check (2026-12-06; §8.1): the 180 runs of $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ recomputed in `phase9/analysis.jsonl` and `phase11/arms.jsonl`, the two summaries rewritten; no other row changed
- [ ] A finite-sample bound for the pilot-weight statistic itself; a kernel-based specification test as a baseline *(beyond the paper)*

### Phase 12: a confirmatory evaluation, and the candidate set of the method (done 2026-12-06; results in §12.11)
The comparison of candidate sets in Phase 11 was made on the runs the method had been evaluated on, so it was a hypothesis. Phase 12 tests it on new data and decides, by a rule fixed beforehand, which candidate set the paper calls the method.
- [x] Specification committed before the first search (`experiments/phase12.py`, commit `9d98edd`): six candidate sets under the unchanged selection rule; the primary outcome (form recovery) and the secondary ones (the exact form with any number of constants; the error of the selected function in the sample and beyond it, next to the sieve-2SLS curve; the report against the truth); the paired comparisons and the expectations; the grids (748 runs, $n = 2000$, seeds from 100, which no earlier experiment used); twelve laws drawn at random from the grammar of the search; a new design D9. Two trial runs made to test the script were discarded
- [x] Committed while the searches were running, before any result had been read: the report script (`phase12_report.py`, commit `12ce131`), the rule that names the method ([`experiments/phase12/DECISION.md`](experiments/phase12/DECISION.md), commit `4d5e124`) and the script of the inference experiment (`phase12_inference.py`, commit `2e71568`)
- [x] The 748 searches (plain and distilled, every front saved), the scoring of the six candidate sets on each, and the report: no errors
- [x] The decision: over the 688 one-regressor runs the plain front with the templates recovers the form in 253 and the four sources pooled in 242 (exact $p = 0.33$), so the method is the plain front with the templates; with two regressors, the plain front (39 of 60 against 38). The pool is reported as an extension
- [x] Inference without assuming the selected form: the formula selected in each one-regressor run estimated on an independent sample of the same design and size, with nominal 95% intervals for the function and the elasticity compared with the law (686 runs; 2 failed numerically)
- [x] Added after the results were read, and marked as such: the coverage of the same intervals for the law's own form (`phase12_oracle.py`, 150 samples per cell); the share of runs within 0.2 sd of the law by verdict; the comparison of the report with the first-stage $F$
- [x] The food-at-home Engel curve of ENIGH across instrument sets ($K$ = 8, 16, 24, 48) and three groups of household size, on the saved candidates (`phase12_enigh.py`)
- [x] By point 4 of the rule, the applications selected again with the candidates of the method from the saved searches (`phase12_apps.py`: FES, ENIGH and its hold-out check, orange juice, Angrist–Krueger, the calibrated simulation), and the Angrist–Krueger run made again with one new plain search, since its fronts had not been saved (`phase12_ak.py`); the ENIGH figure redrawn with the method's selection
- [ ] The second reading of the result (add the distilled front when the law is thought not to be a textbook form) was not pre-specified and needs runs of its own; coverage short of nominal for recovered forms (81–92% under strong instruments) is not traced to a cause; designs with intermediate instrument strength, other sample sizes and laws with several regressors are not in the confirmatory grid *(beyond the paper)*

### Phase 13: further analyses of the confirmatory runs (2026-12-06 and 2026-12-07; results in §12.12)
Made for the rewrite of the paper, after the results of Phase 12 had been read; none is in the specification of Phase 12, and the paper marks them as descriptive. All are on the 688 one-regressor runs of Phase 12 (the score of the search's own pick also covers the 60 runs with two regressors), with the data of each run drawn again from its seed where data are needed. The method is not changed.
- [x] The three outcomes kept apart (`experiments/phase13_decomp.py`, a count over `phase12/arms.jsonl`, no new computation): by group of runs, how often a candidate of the method has the true form and how often that form is selected, how often the selected function is within 0.2 sd of the law, and how often the report is concordant and right about the function: [`experiments/phase13/decomp.md`](experiments/phase13/decomp.md)
- [x] A uniform confidence band as a nonparametric baseline (`experiments/phase13_band.py`): a 95% sup-t band around the sieve-2SLS curve of each run, in the manner of Chen and Christensen (2018), with the sieve dimension treated as fixed. First at the cross-validated dimension, then, after that result was read (the band covers the law in 60% of runs), in two variants: two terms more, and ten terms in every run. The band is compared with the law and with the selected formulas: [`experiments/phase13/band.md`](experiments/phase13/band.md). The data-driven dimension and bias-corrected critical values of the later literature are not implemented
- [x] The verdict of the report with the untrimmed distance (`experiments/phase13_untrimmed.py`; 51 minutes with 2 workers): the report of the method computed again for every run, reproducing the saved one in 688 of 688, and its verdict formed a second time with the distance between formulas taken over the whole sample. 89 of the 371 concordant verdicts become discordant and no other verdict changes: [`experiments/phase13/untrimmed.md`](experiments/phase13/untrimmed.md)
- [x] The selected form against its own fits (`experiments/phase13_selfcheck.py`): the report compares its reference function, the two-step refit of the selected form, with the S-minimizing fits of the other forms only; here the S-minimizing fit of the selected form itself and the fit that the selection scored are compared with it too: [`experiments/phase13/selfcheck.md`](experiments/phase13/selfcheck.md)
- [x] The report for the pool (`experiments/phase13_poolreport.py`; 1 h 49 min with 2 workers, no searches): Phase 12 computed the identification report for the method's candidates only; here it is computed for the four sources pooled, from the candidates stored in `phase12/arms.jsonl`, to see whether the reliability of the concordant verdict is owed to the smaller candidate set: [`experiments/phase13/poolreport.md`](experiments/phase13/poolreport.md)
- [x] The squared-error search with its own pick (`experiments/phase13_plainsr.py`, about two minutes, no searches): the formula that PySR picks from its front by its default rule, saved by Phase 12 for every run, scored against the law next to the method and the sieve curve: [`experiments/phase13/plainsr.md`](experiments/phase13/plainsr.md)
- [x] A band for the function from the formula confidence set (`experiments/phase13_formulaband.py`; 1 h 1 min with 2 workers, no searches): the pointwise envelope of the candidates and constants that the guarded Anderson–Rubin test does not reject, on the grid of the sieve band, compared with the law. The constants are explored by seeded sampling, so the computed band is an inner approximation: [`experiments/phase13/formulaband.md`](experiments/phase13/formulaband.md)
- [x] Recovery of the form under other weights of the structure term (`experiments/phase13_weight.py`, a recount from the scores stored in `phase12/arms.jsonl`, no refit): weights 0, 0.25, 0.5, 1 and 2, for the method and for the pool: [`experiments/phase13/weight.md`](experiments/phase13/weight.md)
- [x] The search repeated (`experiments/phase13_reruns.py`): a subset of 152 runs, fixed by rule before any result was read (the lowest seeds of each cell: four per cell for the laws of the main grid and the held-out laws, three for the random laws), searched three more times on the same data and scored as the method scores, to measure how much the selected formula and the verdict vary between executions; [`experiments/phase13/reruns.md`](experiments/phase13/reruns.md) (456 searches, 3.2 hours with 2 workers): the selected formula has the same form in all four searches in 78 of 152 runs (51%), the verdict is the same in 121 (80%), and the four selected functions are within 0.1 sd of the outcome of one another in 124 (82%)

Added on 2026-12-07 in answer to a second round of referee reports, also after the results of Phase 12 had been read and also descriptive:
- [x] The verdict over the whole accepted set (`experiments/phase13_fullset.py`; 1 h 38 min with 2 workers, no searches): the report compares one fit per accepted form with the selected function; here every accepted value of the constants of every accepted form is compared, the constants explored by seeded sampling, with a grid of 81 × 81 points as a benchmark for the forms with two constants on the 152 runs of the repeated searches. Of the 371 runs reported as concordant, 237 stay concordant; 248 runs are concordant over the whole set, 241 of them (97%) within 0.2 sd of the law. Also computed: the event that the guarantee of the report bounds (0 of 688 runs), the verdict on a grid of thresholds, and the concordant runs in which the selected form is the only one accepted: [`experiments/phase13/fullset.md`](experiments/phase13/fullset.md)
- [x] The conditions of the theory on the runs (`experiments/phase13_conditions.py`; about 2.5 minutes for the conditions and 1 h 1 min for the unguarded report, 2 workers each, no searches): the rank and the condition number of the pilot weight; poles of the selected formula and departures from the sample envelope between sample points; the criterion of the true form from the standard starts against a start at the true constants; the headline rates by law and with one law left out; and the report computed with the S statistic without its two guards, under which 178 of the 371 concordant verdicts become discordant: [`experiments/phase13/conditions.md`](experiments/phase13/conditions.md)
- [x] Each guard removed alone (`experiments/phase13_guards.py`, about 10 minutes, no searches), on 12 of those 178 runs, every 14th in a fixed order: [`experiments/phase13/guards.md`](experiments/phase13/guards.md)
- [x] The candidates of the four searches pooled (`experiments/phase13_union.py`; about 1 h 10 min with 2 workers, no searches), on the 152 runs of the repeated searches, as a remedy for the variation of the search: the four fronts and the templates scored once as the method scores. The form is recovered in 49 runs against 51 with one search, and 81 runs are concordant against 82: [`experiments/phase13/union.md`](experiments/phase13/union.md)
- [ ] Not done: a band with a data-driven sieve dimension; the exact envelope of the formula band and the exact diameter of the accepted set, of which the sampled ones are inner approximations (the grid benchmark covers the forms with two constants on 152 runs); each guard removed alone on more than 12 runs; the error of the selected function under other weights of the structure term (only the form can be recounted from the stored candidates); repetitions of the search on all 688 runs and for the pool *(beyond the paper)*

### Phase 14: a second evaluation, on laws outside the formula class (specified 2026-12-07; results in §12.13)
Every law of Phase 12 is a short formula of the grammar of the search, so the formula class contains the law in every run; Phase 12 has two instrument strengths, homoskedastic errors, one sample size and random laws with two constants only, and its primary outcome is the form. Three referee reports asked for an evaluation without these limits. Phase 14 is that evaluation; the method is the one Phase 12 fixed, unchanged.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase14.py`, with `experiments/phase14/laws.json`; commit `a5fb469`): eleven laws that no tree of the search can represent, in four settings (strong instruments, an intermediate instrument, a heteroskedastic error, nonlinear confounding) with 10 seeds each at $n = 2000$ (440 runs) and under strong instruments with 8 seeds at $n = 8000$ (88 runs); thirty new random laws from the grammar, fifteen with two constants and fifteen with three, with 6 seeds each (180 runs); 708 runs, seeds from 200, which no earlier experiment used. The primary outcomes, for the laws outside the class, are the error of the selected function against that of the sieve-2SLS curve and the share of concordant verdicts whose function is far from the law; the secondary outcomes, the tables of the report and the expectations are fixed in the same file
- [x] The laws drawn (`--part laws`; seeded, 27 minutes with 4 workers): six of the eleven laws outside the class and the thirty random laws, kept from 31,404 trees
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase14/trial/`) and are not used
- [x] The tables of the laws for the paper written from `laws.json` (`experiments/phase14_tables.py`)
- [x] The 708 searches and their scoring (`--part run`; 5.0 h with 3 workers)
- [x] The analysis: the other estimates, the fresh sample, the derivative and the bands (`--part analyse`)
- [x] The report (`--part report`): `experiments/phase14/summary.md`

### Phase 15: a third evaluation, of the report with a reduced-form check (specified 2026-12-07; run 2026-12-07 and 2026-12-08; results in §12.14)
In Phase 14, 39 of the 200 concordant runs on laws outside the formula class were farther than 0.2 sd from the law: the report compares candidates with one another and cannot see a feature that all of them miss. A check that does not depend on the candidates was added to the report, and Phase 15 tests the amended verdict on new laws and new samples; the selection and the report are those of Phase 12, unchanged.
- [x] The check (`symiv.reduced_form.control_function_deviation`, `src/symiv/reduced_form.py`; `tests/test_reduced_form.py`): the part of the residual of the selected formula that a spline in $\log X$ explains beyond the first stage, a spline in the first-stage residual and the gradient of the formula, in sd of the fitted function, under a control-function condition (Newey, Powell and Vella 1999). The amended verdict is concordant when the report is concordant and the deviation is at most 0.10
- [x] The exploration on which the check, its spline dimensions and the threshold were chosen (`experiments/phase15_exploration.py`; 57 seconds with 3 workers, no searches): the deviation on the saved runs of Phases 12 and 14, 1,396 runs. With the rule, 113 of the 200 concordant runs of Phase 14 on laws outside the class are kept, 111 of them within 0.2 sd, and 348 of the 371 of Phase 12, 343 within 0.2: [`experiments/phase15/exploration.md`](experiments/phase15/exploration.md). These runs had been seen, so the counts are not evidence for the rule
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase15.py`, with `experiments/phase15/laws.json` and `src/symiv/reduced_form.py`; commit `a31acce`): twelve new laws that no tree of the search can represent (four written down, eight drawn from the family of Phase 14, two for each $\lambda$ in 0.25, 0.5, 1.0 and 1.5) and the four one-regressor textbook laws, in four settings (strong instruments, a heteroskedastic error, nonlinear confounding, a heteroskedastic first stage) with 8 seeds each at $n = 2000$; 512 runs, seeds 300 to 307, which no earlier experiment used. The primary outcomes, for the laws outside the class, are the share of concordant runs within 0.2 sd of the law under the amended verdict and under the report alone, and the number of concordant runs within 0.2 that the amendment withholds; the secondary outcomes, the tables of the report and the expectations are fixed in the same file
- [x] The laws written (`--part laws`; seeded, seconds)
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase15/trial/`) and are not used
- [x] The 512 searches and their scoring (`--part run`; 3 h 34 min with 3 workers)
- [x] The analysis: the check, the error of the method and of the sieve curve (`--part analyse`; 14 seconds, no searches)
- [x] The report (`--part report`): `experiments/phase15/summary.md`; records and report in commit `064c39c`
- [x] The tables of the laws and of the results for the paper written from `laws.json` and `analysis.jsonl` (`experiments/phase15_tables.py`)
- [x] After the results were read, not pre-specified: the check on the 24 Engel curves of ENIGH 2022 selected in Phase 12 (`experiments/phase15_enigh.py`; 28 seconds, no searches): [`experiments/phase15/enigh_check.md`](experiments/phase15/enigh_check.md)
- [x] Paper revised (2026-12-08): a section "A third evaluation: the report with a reduced-form check" after the second evaluation ([paper/sections/third.tex](paper/sections/third.tex)), with the table of its results in the paper and the table of its laws in the supplement; a paragraph on the check in the ENIGH application; the abstract, introduction and conclusion state the three evaluations. The subsection "Two bands for the function" of the first evaluation, with its two tables, moved to the supplement ([paper/sections/supp-bands.tex](paper/sections/supp-bands.tex)), and the paper keeps a paragraph that summarizes it. 68 pages, and 53 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; dependent data *(beyond the paper)*. A second sample size and an intermediate instrument were left open here and are the subject of Phase 16

### Phase 16: a fourth evaluation, of the amended verdict at a larger sample and with an intermediate instrument (specified and run 2026-12-08; results in §12.15)
Phase 15 tested the amended verdict at one sample size, $n = 2000$, with strong instruments. It left three questions: whether the rule holds with four times the sample, whether its cost under a heteroskedastic error (26 of 33 right verdicts withheld) falls with the sample, and what the amended verdict does with an instrument of intermediate strength. Phase 16 runs the method, the check and the rule of Phase 15, unchanged, on new samples of the sixteen laws of Phase 15.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase16.py`; commit `50135b9`): the sixteen laws of `experiments/phase15/laws.json`, none added or dropped, in four cells with 6 seeds each: D1 at $n = 8000$ (`strong8`), D1 with the heteroskedastic error at $n = 8000$ (`het8`), and D1 with the first-stage coefficient 0.3, the intermediate instrument of Phase 14, at $n = 2000$ (`medium2`) and at $n = 8000$ (`medium8`); 384 runs, seeds 400 to 405, which no earlier experiment used. The primary outcome, for the laws outside the class and pooled over the four cells, is the share of the runs concordant under the amended verdict that are within 0.2 sd of the law, next to the same share under the report alone; the secondary outcomes, the tables of the report and five expectations are fixed in the same file
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase16/trial/`) and are not used
- [x] The 384 searches and their scoring (`--part run`; 4 h 18 min with 3 workers on a machine in use by another job)
- [x] The analysis: the check, the error of the method and of the sieve curve (`--part analyse`; 47 seconds, no searches)
- [x] The report (`--part report`): `experiments/phase16/summary.md`; records and report in commit `8288f32`. Of the five expectations, four held and the first failed by one run: 50 of the 53 runs concordant under the amended verdict on the laws outside the class are within 0.2 sd, 94% against the 95% expected
- [x] The table of the results for the paper written from `analysis.jsonl` (`experiments/phase16_tables.py`)
- [x] Paper revised (2026-12-08): a subsection "A fourth evaluation: a larger sample and an intermediate instrument" with the table of its results, in the section of the third evaluation, now titled "Third and fourth evaluations: the report with a reduced-form check" ([paper/sections/third.tex](paper/sections/third.tex)), whose last subsection states what the two establish; the abstract, introduction and conclusion state the four evaluations, with the rate of the amended verdict given over the third and fourth together. The paper was also restructured for length, with the statements and the numbering of the results unchanged: the remarks and discussion around the theorems, the analyses of the first evaluation made after its results were read and the secondary outcomes of the second evaluation moved to new sections of the supplement ([supp-theory-main.tex](paper/sections/supp-theory-main.tex), [supp-first.tex](paper/sections/supp-first.tex), [supp-second.tex](paper/sections/supp-second.tex)), and the paper keeps a summary of each; the introduction and the conclusion are shorter. 60 pages, and 67 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; a weak instrument; dependent data *(beyond the paper)*. Laws other than the sixteen of Phase 15 were left open here and are the subject of Phase 17

### Phase 17: a fifth evaluation, of the amended verdict on thirty-two new laws, with four baselines (specified 2026-12-08; run 2026-12-08 and 2026-12-09; results in §12.16)
Phases 15 and 16 tested the amended verdict on the same twelve laws outside the class, eight of them from one family, against one nonparametric baseline, with one candidate set and one search per run. Three referee reports on that version of the paper asked for laws that played no part in any earlier evaluation, in larger number and of other kinds; for confounding mechanisms beyond the four used; for a penalized sieve and a kernel estimator as baselines; for the candidate sets compared outside the formula class; for results by law and not only by run; for the full table of verdicts against errors; and for the effect of a repetition of the search measured prospectively. Phase 17 is that test, with the method, the check and the threshold of Phase 15 unchanged. Three studies accompany it: the size of the test behind the report, the sensitivity of the output to three tuning constants, and the functionals of an Engel curve across the forms that the data do not reject; the first two were specified with it and the third was not pre-specified.
- [x] Specification committed and pushed before the first search (the docstring of `experiments/phase17.py`, with `experiments/phase17/laws.json`, `experiments/phase17_size.py` and `experiments/phase17_sensitivity.py`; commit `eac0cc4`): thirty-two laws that no tree of the search can represent, drawn once with a seeded generator and no screening, eight from each of four families (waves in $\log x$, the family of Phases 14 and 15 with new draws; smooth steps in $\log x$; a step in $x$; a local oscillation), and the four one-regressor textbook laws, in seven cells with 5 seeds each: at $n = 2000$, D1 (`strong`), D9, D7 and D8, in which the control-function condition holds, and D1 with the heteroskedastic error (`het`) and D2, in which it fails; at $n = 8000$, D1 (`strong8`). D7 and D8 had not been used for the check. 1,260 runs, seeds 500 to 504, which no earlier experiment used, and 160 second searches of the runs of `strong` on the laws outside the class: 1,420 runs. In `strong` and `D9` a second front is searched by distillation for the laws outside the class (320 runs), so that the candidate sets of Phase 12 can be compared. The baselines are the cross-validated sieve, the penalized sieve of Phase 14, kernel IV and a control-function spline regression. The two primary outcomes, for the laws outside the class, are the share of the runs concordant under the amended verdict that are within 0.2 sd of the law, pooled over the seven cells (P1), and the mean over laws of the same share (P2); the secondary outcomes, the tables of the report and seven expectations are fixed in the same file
- [x] The laws drawn (`--part laws`; generator seed 20261220, seconds)
- [x] Trial runs made to test the script use seeds of 900 and above, which are not in the design, are written to a git-ignored folder (`experiments/phase17/trial/`) and are not used
- [x] The 1,420 searches and their scoring, with the 320 distilled searches (`--part run`; 15.0 h with 3 workers on a machine that ran the size study and the application at the same time)
- [x] The analysis: the check, the errors of the method, of the four baselines and of the other candidate sets in the sample, on a fresh sample and for the derivative, the smallest error among the candidates, and the verdict over the whole accepted set (`--part analyse`; 8 h 23 min with 3 workers, no searches; most of it is kernel IV at $n = 8000$)
- [x] The report (`--part report`): `experiments/phase17/summary.md`; records and report in commit `1d284eb`. Of the seven expectations, four held, two failed and one failed in one of its three parts. The two that failed are the primary ones: 301 of the 347 runs concordant under the amended verdict on the laws outside the class are within 0.2 sd, 87% against the 90% expected, and the mean over the 29 laws with such a verdict is 71.7% against the 85% expected. In the second search the two selected functions are within 0.1 sd of each other in 103 of 160 pairs, 64% against the 70% expected
- [x] The size of the test behind the report at the true form, with each of its two guards removed (`experiments/phase17_size.py`; specified with the evaluation; 16,000 samples, 8 h 23 min with 1 worker, no searches): [`experiments/phase17/size.md`](experiments/phase17/size.md). The statistic that the report uses leaves the true form out of the confidence set in 0.9% to 3.8% of samples in every design and variant
- [x] The output with one tuning constant changed at a time, on the saved fronts of 320 runs (`experiments/phase17_sensitivity.py`; specified with the evaluation, no expectation written down; 2,560 scorings, 1 h 30 min with 3 workers, no searches): [`experiments/phase17/sensitivity.md`](experiments/phase17/sensitivity.md)
- [x] Not pre-specified: the functionals of the food-at-home Engel curve of ENIGH 2022 (the share and the expenditure elasticity at three percentiles of expenditure) across the forms that the data do not reject, with and without the survey's weights and by household composition (`experiments/phase17_enigh.py`; three new searches, about 40 minutes in all): [`experiments/phase17/enigh_use.md`](experiments/phase17/enigh_use.md)
- [x] The tables for the paper written from the records and the three summaries (`experiments/phase17_tables.py`)
- [x] Paper revised (2026-12-09): a section "Fifth evaluation: new laws, stronger baselines, and the test behind the report" after the third and fourth evaluations ([paper/sections/fifth.tex](paper/sections/fifth.tex)), with the tables of the results, of the verdicts against the errors, of the baselines and of the size of the test; a section of the supplement with the outcomes by law, the candidate sets, the second search and the sensitivity to the tuning constants ([paper/sections/supp-fifth.tex](paper/sections/supp-fifth.tex)), and the table of the thirty-two laws among the additional tables; a subsection "What the output is used for: functionals of the Engel curve" in the applications; the abstract, introduction and conclusion state the five evaluations, with the outcomes named in their specifications, and describe the output as a parsimonious point estimate with a heuristic screen. 69 pages, and 73 for the supplement
- [ ] Not done: the check with two or more regressors; other thresholds on new data; more than five spline columns in the check, which the law with a local oscillation that it misses calls for; a weak instrument in the evaluation of the verdict (the size study has one); dependent data *(beyond the paper)*

### Phase 18: a sixth evaluation, of three searches pooled against the templates alone, single searches and tuned baselines (specified 2026-12-09; run 2026-12-09 to 2026-12-11; results in §12.17)
Phases 12 to 17 ran one search per sample, while the use that the paper proposes repeats the search and pools the fronts. Three referee reports on the version with five evaluations asked what the search adds over a choice among the eleven templates by GMM, or over the compression of a nonparametric estimate into a formula; how the pooled procedure performs; whether the failures come from the search or from the selection; for the selective risk of the verdict by law; for the report with and without its guards; and for the dependence of the output on the units of the data. Phase 18 is that test, with the refit, the selection, the report, the check and the threshold of Phases 15 to 17 unchanged.
- [x] Two baselines added before the specification, tuned on trial samples only: a tuned kernel IV and an RKHS minimax estimator (`src/symiv/baselines/mliv.py`, tests in `tests/test_mliv.py`; defaults chosen on 48 samples of seeds 900 to 902), and compared with the baselines of Phase 17 on other trial seeds (`experiments/phase18_baselines_trial.py`, `experiments/phase18/trial/baselines.md`; not pre-specified, not a result)
- [x] The laws drawn (`--part laws`; generator seeds 20261222 and 20261223; 73 minutes with 3 workers according to the script)
- [x] Specification committed and pushed before the first search of the design (the docstring of `experiments/phase18.py`, with `experiments/phase18/laws.json`; commit `fe06032`): thirty-two laws, twenty outside the formula class (four new draws from each of the four families of Phase 17 and four from a new family periodic in $x$) and twelve inside it (the four textbook laws and eight random laws of the grammar), in four cells with 4 seeds each: D1, D9 and D1 with the heteroskedastic error at $n = 2000$, and D1 at $n = 8000$; 512 samples, seeds 600 to 603, which no earlier experiment used; 2,560 searches; the candidate sets (three searches pooled with the templates, one search with the templates, the templates alone, the moment-loss search, the distilled sieve and control-function curves, the true form inserted, two changes of units); six baselines; the tables of the report; and fifteen expectations, three primary and twelve secondary, each with its threshold. The expectations were written after the re-analysis of Phase 21 had been read, and say so
- [x] Trial runs made to test the script use seeds of 900 and above, are written to `experiments/phase18/trial/` and are not used
- [x] The 2,560 searches and the scoring of 5,056 candidate sets (`--part run`; 28.0 h with 3 workers on a machine that ran Phases 19 and 20 at the same time)
- [x] The analysis: the baselines, the errors of every estimator, the whole-set verdicts, the stability of the three searches (`--part analyse`; 68 minutes with 3 workers, no searches)
- [x] The report (`--part report`): `experiments/phase18/summary.md`; records and report in commit `5b3415b`
- [x] The fifteen expectations scored from the records as they are worded, each reading computed where the wording admits several (`experiments/phase18_expectations.py --part report`, written after the evaluation had finished; `experiments/phase18/expectations.md`). Of the three primary expectations one was met and two were not: the search adds accuracy to the templates outside the class for 15 of 20 laws, where at least 12 were expected; the amended verdict outside the class is right in 43 of 56 runs, 76.8% against the 80% expected; and the fallback rule (the formula where the verdict is positive, the penalized sieve elsewhere) does not beat the penalized sieve alone, with a median error of 0.260 against 0.251. Of the twelve secondary expectations seven were met, one was not (with the true form among the candidates the selection picks it in 64 of 128 runs, where at least 80% was expected) and four cannot be decided, because their wording admits readings that disagree on the records
- [x] Not pre-specified: the three primary outcomes by seed, and the count of distinct draws in the records of every evaluation (`experiments/phase18_byseed.py`, `experiments/phase18/byseed.md`). The simulator seeds its generator with the seed alone, so in all six evaluations the samples of a seed share their draws across laws
- [x] Not pre-specified: the amended verdicts recomputed with the stable version of the check of Phase 22 (`phase18_expectations.py --part stable`; 74 s): one verdict of the pooled procedure changes and no expectation
- [x] Paper revised (2026-12-11): a section "Sixth evaluation: the final procedure against its simpler competitors" ([paper/sections/evaluations-d1.tex](paper/sections/evaluations-d1.tex)) and a section of the supplement with every expectation, the outcomes by law and by seed and the diagnostics ([paper/sections/supp-sixth.tex](paper/sections/supp-sixth.tex)); the abstract, the introduction and the conclusion rewritten on the six evaluations: the procedure selects a parametric form and gives a verdict that can abstain, it does not discover functional forms, a penalized sieve is more accurate when no short formula represents the law, and the set of non-rejected forms is a screen and not a confidence set. The paper was also restructured for length: the first five evaluations moved to the supplement in full, and one section of the paper ([paper/sections/evaluations-d1.tex](paper/sections/evaluations-d1.tex)) summarizes them with their expectations, met and not met. 50 pages, and 147 for the supplement. The tables of the sixth evaluation in the paper were set from `summary.md` and `expectations.md`; no committed script writes them
- [ ] Not done: more than one regressor; a weak or intermediate instrument (Phases 26 to 28 take up both with another procedure); dependent data; more than four seeds per cell, or samples drawn independently across laws (Phase 24 repeats three of the four cells with both); a selection rule that does not pass over the true form *(beyond the paper)*

### Phase 19: numerical audits of the report (specified 2026-12-09; run 2026-12-09 and 2026-12-10; results in §12.18)
Referee reports on the version with five evaluations said that the set of forms that the report computes is not the confidence set of the paper's proposition: its statistic has two guards, its minimum is a local search, and its verdict compares one fit per form. Phase 19 measures each difference. Nothing in it changes the method.
- [x] Specifications and code committed before any of the runs (the docstrings of `experiments/phase19_stat.py`, `phase19_fullset.py`, `phase19_audit.py` and `phase19_common.py`, with `src/symiv/envelope.py` and its tests; commit `9d2f2e8`). Pre-specified on new samples: the size and power of three statistics (conventional, guarded as coded, guarded with a calibrated critical value) on 4,800 samples of seeds 1,900,000 and above, in five designs, one of them with a Student $t(3)$ error, with $K$ varied separately from $n$; no expectation written down. Not pre-specified as evaluations, because they use runs of Phase 17 whose results had been read: the other three parts, on a subset of 216 runs (cells `strong`, `het` and `D8`, seeds 500 and 501, 36 laws) fixed with their procedures and rules before anything was computed on it
- [x] The scripts tested on the trial runs of Phase 17 and on trial seeds only (`experiments/phase19/trial/`)
- [x] The three statistics on the 216 saved runs (`phase19_stat.py --part sets`; 1 h 1 min) and on the new samples (`--part size`; 10.56 worker-hours): `experiments/phase19/stat.md`. Under a heteroskedastic or a $t(3)$ error the guarded statistic rejects the true form at the true constants in 7.2% to 14.0% of samples at $n = 2000$ and in 7.5% to 17.5% at $n = 8000$, against a nominal 5%; with the conventional statistic 6 of the 215 reproduced runs are concordant, against 125 with the guarded one
- [x] The positive verdict over all accepted constants (`phase19_fullset.py`; 3.56 worker-hours): `experiments/phase19/fullset.md`. Of 125 positive verdicts, 39 survive the strictest level; the share within 0.2 sd of the law is 70% before and 69% after
- [x] The audit of the minimizations of $S$ and $J$ (`phase19_audit.py`; 15.89 worker-hours): `experiments/phase19/audit.md`. The search of the report stops above the minimum for 885 of 4,035 forms (22%); the verdict changes in 6 of 215 runs; positive verdicts are right in 70% before and after
- [x] Paper revised (2026-12-10): the set that the report computes is named "the screened set" and its statistic "the guarded statistic", apart from the confidence set of the proposition; the theory section and the supplement give the measured size, the calibrated critical value and the counts of the audit
- [ ] Not done: the calibrated statistic evaluated as a replacement in the method; the audits on other evaluations; the two-step fit inside the report, the pilot weight and the bisection of the intervals audited; a weak instrument, clustered data or two regressors in the size study *(beyond the paper)*

### Phase 20: the two applications under other searches, assumptions and covariances (2026-12-09 and 2026-12-10; results in §12.19)
The applications of Phases 10, 12 and 17 rest on one search each, on unweighted moments, on an exact exclusion restriction and, for the orange-juice panel, on tests clustered by week. Phase 20 varies each. None of it is pre-specified: every analysis was written after the applications had been read. Each script fixed its design in its docstring before its own run (scripts in commit `87ee1e2`; records in `013d67b`, `8ca4718` and `77abcf2`), and six computations were added after a first report had been read (§12.19 names them).
- [x] Five searches on the ENIGH food-at-home sample and their pool (`experiments/phase20_stability.py`; the searches are unseeded): five different forms are selected, two of them rejected by their own test; eight forms are not rejected in the pool
- [x] Survey weights in the search, in the moments and in the check, and two bootstrap schemes (`experiments/phase20_weighted.py`, `src/symiv/reduced_form_weighted.py`)
- [x] A bounded violation of the exclusion restriction (`experiments/phase20_exclusion.py`)
- [x] Four summaries of the uncertainty of the share and of the elasticity at median expenditure, the range over all the accepted constants of the pooled forms, and the sieve by its number of splines (`experiments/phase20_uncertainty.py`, with `src/symiv/envelope.py`): the share at median expenditure is 0.344 to 0.368 and its elasticity 0.295 to 0.524 over the accepted constants of the eight forms
- [x] The domain of every formula that the applications report (`experiments/phase20_domain.py`, `src/symiv/domain.py`; 420 formulas)
- [x] The orange-juice demand under five covariance estimators, with an audit of its rejections (`experiments/phase20_oj.py`; 110 units)
- [x] A rank safeguard for discrete instruments, on the schooling application and on 60 saved runs of design D4 (`experiments/phase20_rank.py`, `src/symiv/rank_guard.py`)
- [x] The figure of the non-rejected forms (`experiments/phase20_figure.py`; `paper/figures/enigh_food_forms.pdf`)
- [x] Paper revised (2026-12-10 and 2026-12-11): the five-search pooled analysis is the main output of the Engel-curve application, with the uncertainty summaries side by side; the applications state which of their tests are the guarded statistic of the report and which are not (the tests of the fixed textbook forms are computed without the winsorized weight, and those of the orange-juice application without either guard)
- [ ] Not done: other instrument bases or instruments for the Engel curve; exogenous covariates in the formulas (Phase 28 has household size as an exogenous regressor); the gasoline application *(beyond the paper)*

### Phase 21: a re-analysis of the records of the first five evaluations (2026-12-09; results in §12.20)
The five evaluations report most outcomes as counts pooled over runs, for one candidate set. Phase 21 counts their saved records again: the templates alone against the method, the verdict by law, the withheld verdict as a reject option, a fallback rule, other measures of error, and a chronology of what each evaluation fixed before its data and of which headline numbers of the paper were pre-specified. None of it was specified in advance, no expectation was written down, and no search is run.
- [x] `experiments/phase21_reanalysis.py`: `--part check` asserts sixteen headline counts of the evaluations from the records; `--part metrics` (335 s) and `--part tplreport` (5 h 37 min) recompute the errors and the report of the templates alone on the 3,552 one-regressor runs; `--part report` writes `experiments/phase21/summary.md` and `bylaw.md`
- [x] `experiments/phase21_chronology.py`: `experiments/phase21/chronology.md`, from the git history and the run logs
- [x] The fallback rule found here (the formula where the amended verdict is positive, the penalized sieve elsewhere) was written into the specification of Phase 18 as its third primary expectation, and failed there
- [x] Paper revised (2026-12-10): a section of the supplement ([paper/sections/supp-reanalysis.tex](paper/sections/supp-reanalysis.tex)); the paper gives the qualifying figure next to each pooled one
- [ ] Not done: the same re-analysis for the two-regressor runs

### Phase 22: a numerically stable version of the reduced-form check (2026-12-09; results in §12.21)
A review of the code reported that the control-function deviation, the number that the amended verdict compares with 0.10, can move with the rounding of a run. Phase 22 checks the report on saved runs, writes a version that computes the same quantity stably, and recomputes every saved run that reports the check. Not pre-specified. The committed results of every evaluation keep the check as coded.
- [x] The defect reproduced on the 1,420 runs of Phase 17 (`experiments/phase22_checks/defect_a_cf_deviation.py`, `defect_a_report.py`); a second reported defect, in the pseudo-inverse of the $S$ statistic, not seen in the runs recomputed (`defect_b_ar_pinv.py`)
- [x] `src/symiv/reduced_form_stable.py`, with five tests (`tests/test_reduced_form_stable.py`)
- [x] 9,911 computations of the check on the saved selections of Phases 15 to 17, of the exploration of Phase 15, of the re-analysis of Phase 21 and of the applications (`experiments/phase22_stable.py`; `experiments/phase22_checks/stable.md`): the amended verdict of the method changes in 7 runs of the first five evaluations and their exploration, and in 1 of Phase 18
- [x] Paper revised (2026-12-10): the supplement gives the counts under both versions
- [ ] Not done: the evaluations rerun with the stable check as the method's check; with it, the first expectation of Phase 16 would read 50 of 52 and not 50 of 53

### Phase 24: a replication of the sixth evaluation with independent draws (specified 2026-12-11; run 2026-12-11 and 2026-12-12; results in §12.22)
In every evaluation so far the simulator seeded its generator with the seed alone, so that within a cell and a seed every law received the same draws: the 512 samples of Phase 18 hold four independent sets of draws per cell. Phase 24 repeats Phase 18 on samples that share nothing, with twelve seeds in place of four. Its laws are those of Phase 18, whose results were known when its expectations were written: it tests the draws and the seeds, not new laws.
- [x] `src/symiv/derived_seeds.py` (a seed for each sample, from the SHA-256 digest of its labels through a NumPy `SeedSequence`) and `src/symiv/elasticity.py` (the elasticity by a central difference in $\log x$), with tests (`tests/test_derived_seeds.py`, `tests/test_elasticity.py`)
- [x] Trial runs to test the script, on seed indices of 1,990,000 and above, written to `experiments/phase24/trial/` and not read by the analysis
- [x] Specification committed before the first search of the design (the docstring of `experiments/phase24.py`, with `experiments/phase24/draws_check.md`; commit `7276efb`): the 32 laws of Phase 18 in its three cells at $n = 2000$ (D1, D9 and D1 with the heteroskedastic error), seed indices 700 to 711, which no earlier experiment used; 1,152 samples, each drawn from its own derived seed; 3,456 searches; five candidate sets (three searches pooled with the templates, one search with the templates, the templates alone, three searches without the templates, the true form inserted), PySR's own pick, five baselines and two fallback rules; the errors of Phase 18 and, new, the elasticity at the quartiles of $x$; six expectations and one reported dispersion, each coded as a function of the records before the run
- [x] The draws checked (`--part check`, before the commit and again before the first search): the 5,760 derived seeds are distinct, and no two of the 2,304 samples (fresh samples included) share a regressor, an instrument, a first-stage shock or a structural error
- [x] The 3,456 searches and the scoring (`--part run --workers 2`; 36.6 h of wall time with 2 workers on a machine that ran other jobs; interrupted twice and resumed from the records)
- [x] The analysis: baselines, errors, elasticities and the stable check (`--part analyse --workers 2`; 34 minutes, no searches)
- [x] The report and the scoring of the expectations (`--part report`, `--part expectations`): `experiments/phase24/summary.md` and `experiments/phase24/expectations.md`; records in commit `abeb44d`. Five of the six expectations were met; the one not met is that the penalized sieve would be closer than the pooled procedure in at least 60% of the runs outside the class (412 of 720, 57.2%)
- [x] Paper revised: a subsection of the sixth evaluation, "A replication with independent draws" ([paper/sections/evaluations-d1.tex](paper/sections/evaluations-d1.tex)), and a section of the supplement with the design, every expectation, the errors by cell and by family, the elasticity and the outcomes by seed ([paper/sections/supp-sixth.tex](paper/sections/supp-sixth.tex)); the abstract, the introduction and the conclusion give the replicated counts next to those of the sixth evaluation. The tables were set from `summary.md` and `expectations.md`; no committed script writes them
- [ ] Not done: the cell at $n = 8000$; kernel IV as coded, the moment-loss and distillation searches, the units arm, the whole-set verdict, the Jacobian diagnostics and the bootstrap intervals of Phase 18 *(beyond the paper)*

### Phase 25: trials of the generation of candidates with several regressors (2026-12-11 and 2026-12-12; on trial seeds, not results)
Phase 25 is development work for a procedure with one to three regressors, on trial seed indices of 1,990,000 and above, which no evaluation uses: it times the components, compares penalized sieves with the cross-validated ones, asks which generator of candidates contains the true form, and compares selection rules on the pooled candidates. None of it was specified in advance, and the paper quotes none of its numbers; its findings define the procedure of Phase 26.
- [x] Modules for several regressors, with tests: the simulator (`src/symiv/dgp/multi.py`), the instrument basis (`src/symiv/criteria/multi.py`), the templates (`src/symiv/templates_multi.py`), the baselines (`src/symiv/baselines/multi.py`), the errors of the function, its derivatives and its elasticities (`src/symiv/metrics_multi.py`), the reduced-form check (`src/symiv/reduced_form_multi.py`), the compositional library of univariate blocks combined by sum, product, CES, minimum or maximum (`src/symiv/library_compose.py`) and a pre-screen of it for three regressors (`src/symiv/library_screen.py`); tests in `tests/test_multi.py`, `test_library_compose.py` and `test_library_screen.py`; committed with the specification of Phase 26 (`57a384a`)
- [x] The components timed and the procedure tried at one to three regressors on 33 trial samples (`experiments/phase25_trial.py`; `experiments/phase25/trial/summary.md`)
- [x] Penalized sieves against the cross-validated sieves on 216 trial samples (`experiments/phase25_pensieve.py`; `pensieve.md`): the tensor P-spline (the additive one at $d = 1$) is the penalized sieve of Phase 26
- [x] Which generator of candidates (searches on $y$, searches on a nonparametric first step, the compositional library, and pools of these) contains the true form, on 63 trial samples (`experiments/phase25_generation.py`; `generation.md`, with a reading in `generation_reading.md`; records in commit `7074dd8`). The run stopped on its time budget of 900 minutes with 27 of its units not run. Its provisional recommendation, the library fitted to the control-function first step with three searches on that first step added, is the procedure of Phase 26
- [x] Selection rules on the pooled candidates of 34 trial samples (`experiments/phase25_selection.py`; `selection.md`)
- [ ] Not done: the 27 units of the generation study that its time budget left out; the pair that it recommends scored as a set on trial samples, which `generation.md` says was not done

### Phase 26: an evaluation over the number of regressors and the sample size (specified 2026-12-12; results in §12.23)
The trials of Phase 25 found, on trial seeds, that on laws that are on a list (the templates or the compositional library) the procedure finds the true form and is far more accurate than nonparametric IV, more so for derivatives, and that on laws of the class that are on no list no generator of candidates reliably produces the true form. Phase 26 measures both sides on new samples, as curves over the number of regressors $d$ and the sample size $n$, for the function, its partial derivatives and its elasticities, with a new procedure P defined by the recommendation of the generation study (the paragraph "Why." of the docstring of `experiments/phase26.py`).
- [x] The laws drawn (`--part laws`; generator seeds 20261211 for the random laws inside the class and 20261212 for the laws outside it; 70.5 minutes) and written to `experiments/phase26/laws.json` before the specification was committed
- [x] Trial runs on seed indices of 1,990,500 and above, written to `experiments/phase26/trial/` (21 samples) and not read by the analysis
- [x] Specification committed before the first sample of the design was drawn (the docstring of `experiments/phase26.py`, with the laws, the modules of Phase 25 and their tests; commit `57a384a`, 2026-12-12 01:04:52; the run log starts at 01:05:32): the procedure P; nine laws for each of $d$ = 1, 2 and 3 in three groups (A, on the template list or in the library; B, inside the class and on no list; C, outside the class); $n$ = 250, 500, 1,000, 2,000 and 4,000 with homoskedastic errors and a heteroskedastic cell at $n = 1000$ for each $d$; 12 seed indices; 1,944 samples, each drawn from its own hashed seed and with a fresh sample; 7,776 searches; the arms T, LT, ST, O (the procedure of the earlier evaluations, at $n = 1000$ only) and the oracle; nine baselines; the errors of the function, its derivatives and its elasticities; and eight expectations (E1 to E8), each coded as a function of the records
- [x] A resumable job (`jobs/phase26_chain.cmd`, `jobs/phase26.job.json`): the check of the draws, the run, the analysis, the report, the figures and the scoring of the expectations, each resumed from its records. The run started with three workers and continued with four from 23:21 on 12 December, with 376 of the 1,944 samples done
- [x] The 7,776 searches and the scoring (`--part run --workers 4`): 74.4 h of wall time on a machine that ran other jobs, 22.2 h with 3 workers for the first 376 samples and 52.2 h with 4 for the other 1,568 (`experiments/phase26/logs/run.log`); the times in the run records sum to 274.9 worker-hours, 179.4 of them in the searches. No run record has an error
- [x] The analysis: the baselines and the errors of every arm and baseline, no searches (`--part analyse --workers 4`): 41 minutes of wall time (2.7 worker-hours in the records); no estimator raised and no estimate is non-finite on the sample
- [x] The report, the figures and the scoring of the expectations (`--part report`, `--part figures`, `--part expectations`): `experiments/phase26/summary.md`, `experiments/phase26/figures/`, `experiments/phase26/expectations.md`. The records are in commit `f2f109d`. Two of the eight expectations were met (E3, the elasticities on listed laws at $d \ge 2$, and E7, the heteroskedastic cell); E1, E2, E4, E5, E6 and E8 were not (§12.23)
- [x] Paper revised (commit `1302dc3`): Section 5 of the paper on the library and the procedure (`paper/sections/library.tex`), Section 6 on the results (`curves.tex`) and Section S5 of the supplement (`supp-curves.tex`); their tables are written from the records by `experiments/phase26_tables.py` into `paper/tables/`, and the figures of `--part figures` were copied by hand into `paper/figures/`
- [ ] Not done: more than three regressors; the arm O at sample sizes other than 1,000; the reduced-form check for several regressors in the verdict; exogenous regressors (Phase 28 has one); dependent data *(beyond the paper)*

### Phase 27: an evaluation over the strength of the instruments (specified 2026-12-13; results in §12.24)
Phase 26 runs its procedure with instruments of one strength (first-stage $R^2$ of 0.5 for each regressor). Instrument strength is where a parametric GMM estimator and nonparametric IV should part ways most: the ill-posed inverse problem of nonparametric IV worsens as the instruments weaken, while a correctly specified parametric form needs only that its few parameters be identified; weak instruments also take power from the $J$ statistic and from the screen of the report. Phase 27 measures this as a third curve, at $d = 2$ and $n = 1000$ (the paragraph "Why." of the docstring of `experiments/phase27.py`).
- [x] Specification committed before any search or estimate on its samples (the docstring of `experiments/phase27.py`, with the check of its draws, `experiments/phase27/draws_check.md`; commit `4940279`, 2026-12-13 10:01:49): the procedure P, the arms T, LT, ST and the oracle and the baselines of Phase 26 at $d = 2$, run by the code of `experiments/phase26.py`; the nine laws of $d = 2$ of Phase 26; first-stage coefficients of 0.15, 0.25, 0.4 and 0.6 (first-stage $R^2$ of 0.022, 0.059, 0.138 and 0.265); 12 seed indices; 432 samples, each drawn from its own hashed seed, and 1,296 searches; the cell of Phase 26 at $d = 2$ and $n = 1000$ as a fifth point at $R^2 = 0.5$, used by no expectation; and six expectations (W1 to W6), each coded as a function of the records
- [x] The draws checked before the commit (`--part check`): the 864 hashed seeds and the 216 of the point at $R^2 = 0.5$ are distinct, the 1,728 derived seeds are distinct, no two of the 1,080 samples and fresh samples share an array, and the mean first-stage $R^2$ at the four levels is 0.0238, 0.0588, 0.1408 and 0.2662
- [x] Trial runs on seed indices of 1,990,500 and above, written to `experiments/phase27/trial/` (2 samples) and not read by the analysis
- [x] A resumable job on four workers (`jobs/phase27_chain.cmd`, `jobs/phase27.job.json`) that starts when the job of Phase 26 has ended: the check of the draws, the run with a second pass for the samples that raised twice, the analysis, the report, the figures and the scoring of the expectations
- [x] The 1,296 searches and the scoring (`--part run --workers 4`): 11.2 h of wall time with 4 workers (`experiments/phase27/logs/run.log`); the times in the run records sum to 44.6 worker-hours, 30.6 of them in the searches. No run record has an error, and the second pass found no sample to run
- [x] The analysis (`--part analyse --workers 4`): 8 minutes of wall time; no estimator raised
- [x] The report, the figures and the scoring of the expectations: `experiments/phase27/summary.md`, `experiments/phase27/figures/`, `experiments/phase27/expectations.md`. The records are in commit `114835f`. One of the six expectations was met (W5, the verdict); W1, W2, W3, W4 and W6 were not (§12.24)
- [x] Paper revised (commit `1302dc3`): Sections 5.6 and 6.4 of the paper, with a table (`paper/tables/curve_pi.tex`, written by `experiments/phase26_tables.py`) and a figure, and Section S5 of the supplement
- [ ] Not done: weak instruments at other sample sizes, at $d$ = 1 or 3, or with heteroskedastic errors; the arm O *(beyond the paper)*

### Phase 28: Engel curves with two regressors on ENIGH 2022 (specified 2026-12-13; run 2026-12-13 and 2026-12-14; results in §12.25)
The Engel curves of the earlier phases are functions of one regressor, log total expenditure. With household size as a second regressor the same survey gives two quantities: the expenditure elasticity at fixed household size, and the effect of household size on the budget share at fixed per-capita expenditure, the object of Deaton and Paxson (1998, *Journal of Political Economy*). Phase 28 runs the procedure P of Phase 26 on them, with per-capita expenditure endogenous and household size exogenous, under a specification fixed before the run on the whole sample; unlike the earlier applications, it was specified in advance.
- [x] A first step with an exogenous regressor: `src/symiv/baselines/multi_exog.py` keeps the residual spline of the endogenous regressor only, since the residual of household size on the instruments is zero up to rounding (four tests in `tests/test_multi_exog.py`)
- [x] Two smoke tests on 3,000 households for food at home (`experiments/phase28/smoke/`, with per-capita expenditure in hundreds of pesos, and `experiments/phase28/smoke2/`, in tens of thousands of pesos); they test the code and are not evidence. In hundreds of pesos 26 of the 75 refitted candidates of the whole sample ended with a constant at the bound $|c| = 10$, and 8 of 79 in tens of thousands of pesos, the scale of the regressors of the simulations
- [x] Specification committed before the run on the whole sample (the docstring of `experiments/phase28_enigh2.py`, with `multi_exog.py`, its tests and the smoke tests; commit `5421435`, 2026-12-13 11:35:10; the run log starts at 11:36:36): the 32,007 households of the ENIGH sample of Phase 10, unweighted, and eight budget shares; per-capita quarterly monetary expenditure in tens of thousands of pesos (endogenous) and household size (exogenous); the logs of per-capita wages and salaries and of household size as instruments ($K = 36$); every moment variance clustered by the 9,003 primary sampling units; P with that first step; the arms T, LT and ST and the baselines of Phase 26 at $d = 2$; the share, the expenditure elasticity and the effect of household size at the median household and averaged over the interior, with their range over the forms not rejected and a count of the distinct functions among them; and a hold-out by primary sampling unit
- [x] A resumable job on one worker (`jobs/phase28_chain.cmd`, `jobs/phase28.job.json`), run beside the four workers of Phase 26: the 24 runs and 72 searches (`--part run --workers 1`; 14.4 h), the baselines, the functionals and the hold-out (`--part analyse --workers 1`; 9 minutes) and the report (`--part report`): `experiments/phase28/summary.md`; records in commit `a61ab72`. No run or analysis failed
- [x] The tables of the paper written from the records (`experiments/phase28_tables.py`, commit `a61ab72`)
- [x] Not fixed in advance: a figure of the two quantities for food at home over per-capita expenditure, for households of two, four and six members and for every distinct function among the forms not rejected (`experiments/phase28_figure.py`; `paper/figures/enigh2_food.pdf`, with `experiments/phase28/figure.json`; commit `8087699`)
- [x] Paper revised: a subsection of the applications, "Engel curves with two regressors, specified before the run" ([paper/sections/applications-main.tex](paper/sections/applications-main.tex)), with a table of the eight shares, and a subsection of the supplement with the design, the selections, the forms not rejected for food at home, the two quantities by estimator, the figure and the hold-out ([paper/sections/supp-applications.tex](paper/sections/supp-applications.tex)); every table of both is written by `phase28_tables.py`
- [ ] Not done: survey weights; a reduced-form check with an exogenous regressor that enters the verdict; household composition beyond its size; other instruments *(beyond the paper)*

### Phase 29: every candidate of Phases 26 and 27 with its error, and an exploration of selection rules (2026-12-15; not specified in advance; results in §12.26)
Phases 26 and 27 left two failures: on listed laws the true form is among the candidates of P and is often not selected, and outside the formula class the verdict is positive for formulas far from the law. Their run records keep every refitted candidate but only the error of the selected one. Phase 29 computes, on the regenerated samples, the error of every candidate against the true law and its distance from the control-function first step, and explores selection rules and verdicts on those records. It draws no new sample and runs no search, and nothing it finds is evidence: its samples are those of the two evaluations, read after their results.
- [x] The candidate records (`experiments/phase29_candidates.py --part records --workers 3`, commit `693db45`; job `jobs/phase29_chain.cmd`, `jobs/phase29.job.json`): one line for each of the 2,376 samples of Phases 26 and 27, with every candidate of P, its function, derivative and elasticity errors and its distance from the first step and from the sieve; 1.7 h with 3 workers (6,011 s for the 2,364 samples of the job, after 12 written by a first call). In every record the selection, its error and the error of the first step equal those of the run and analysis records of the two phases
- [x] An independent recomputation on 12 samples spread over the two designs (`--part verify`): the candidates refitted from the saved fronts equal those of the run records in all 12 (`experiments/phase29/verify.jsonl`)
- [x] The plain file `experiments/phase29/candidates.jsonl` (104 MB) is above the size limit of the host and is ignored; its gzip copy `candidates.jsonl.gz` (33 MB) is committed (commit `219623e`)
- [x] The exploration (`experiments/phase29_rules.py`, commit `219623e`, with the counts of ties corrected in `0bfb8a3`): a term $\lambda \ln(n)\,\delta^2$ added to the criterion, with $\delta$ the distance of a formula from the first step, and a verdict that is positive when the $J$ test does not reject and $\delta \le 0.1$; $\lambda$ = 25 and 50 compared (§12.26)
- [ ] Not done: the S statistic of every candidate (`--part S`, about 50 worker-hours; `experiments/phase29/reports.jsonl` holds one sample of a test of that part); rules that use the distance from the sieve

### Phase 30: the distance rule on new samples (specified 2026-12-15; run 2026-12-15 and 2026-12-16; results in §12.27)
The rule that came out of Phase 29 was chosen on samples that had been read. Phase 30 fixes it and tests it on samples that no earlier phase drew, with expectations whose thresholds were written before any of them was drawn.
- [x] The rule as code (`src/symiv/selection2.py`): the selection S2 minimizes $J + p \ln n + 0.5\,\text{nodes}\,\ln(9 + d) + 50 \ln(n)\,\delta^2$; the verdict V2 on the formula it selects is positive when $J$ is at most the 0.95 quantile of $\chi^2(K - p)$ and $\delta \le 0.1$; the reported estimate R2 is that formula where V2 is positive and the control-function spline elsewhere
- [x] The exploration reproduced by the code that scores the test (`experiments/phase30.py --part exploratory`; `experiments/phase30/exploratory.md`), on the 972 homoskedastic samples of Phase 26 with $n$ = 500, 1,000 and 2,000 and the 216 of Phase 27 at π = 0.4 and 0.6: the values against which the thresholds were set, not evidence
- [x] Trial runs on seed index 1,990,530, written to `experiments/phase30/trial/` (11 samples) and not read by the analysis
- [x] Specification committed before any sample of the design was drawn (the docstring of `experiments/phase30.py`, with `selection2.py`, the exploration, the trial and the job files; commit `299b481`, 2026-12-15 22:28:48; the job started at 22:29:01): the procedure, the arms T, LT, ST and the oracle and the baselines of Phase 26, run by its code; its 27 laws; main cells $d$ = 1, 2, 3 by $n$ = 500, 1,000, 2,000, homoskedastic, and weak cells at $d = 2$, $n = 1000$ with π = 0.4 and 0.6; seed indices 12 to 19 under a new seed tag; 792 samples, each drawn from its own hashed seed, and 2,376 searches; and seven expectations (C1 to C7), each coded as a function of the records
- [x] A resumable job on three workers (`jobs/phase30_chain.cmd`, `jobs/phase30.job.json`): the check of the draws, the run, and the analysis with the scoring of the expectations. The check (`--part check`, `experiments/phase30/draws_check.md`) found the seeds distinct from one another and from those of Phases 26 and 27, and no array of the 1,584 samples and fresh samples in common with another or with the 4,752 of those two phases
- [x] The 2,376 searches, the scoring, the analysis and the candidate records of each sample (`--part run --workers 3`): 21.8 h of wall time with 3 workers (`experiments/phase30/logs/run.log`, one pass); the times in the run records sum to 62.7 worker-hours, 38.8 of them in the searches. No run, analysis or candidate record has an error
- [x] The report and the scoring of the expectations (`--part analysis`): `experiments/phase30/summary.md`, `experiments/phase30/expectations.md`. The records are in commit `448c1dc`. All seven expectations were met (§12.27)
- [x] Paper revised (commit `0f239e0`): a section on the rule and its test (`paper/sections/amendment.tex`), with two tables set by hand from `expectations.md` and `summary.md`
- [ ] Not done in this phase: a cell where the control-function condition fails (Phase 31 has one); sample sizes of 250 and 4,000; first-stage coefficients of 0.15 and 0.25; more than three laws per group and $d$; the applications with the distance rule specified in advance (Phase 32 applies it to one of them after the fact); a derivation of the constants 50 and 0.1 *(beyond the paper)*

### Phase 31: the distance rule where the control-function condition fails (specified and run 2026-12-17; results in §12.28)
The distance of Phase 30 is from the control-function spline, which is consistent only if the confounding is a function of the first-stage shocks, and Phase 30 had no cell where that fails. Phase 31 applies the rule, unchanged, to new samples of the heteroskedastic cell of Phase 26, with expectations whose thresholds were written before any of them was drawn; one of them states a failure of the rule.
- [x] The rule: `src/symiv/selection2.py` as Phase 30 tested it, not edited (S2, V2 and R2 with the constants 50, 0.1 and 0.05)
- [x] The background reproduced by the code that scores the test (`experiments/phase31.py --part exploratory`; `experiments/phase31/exploratory.md`), on the 324 heteroskedastic samples of Phase 26 through the candidate records of Phase 29: the values against which the thresholds were set, not evidence. The rule was not chosen on these samples, but they had been read
- [x] Trial runs on seed index 1,990,531, written to `experiments/phase31/trial/` (6 samples; 1,407 s with 3 workers) and not read by the analysis
- [x] Specification committed before any sample of the design was drawn (the docstring of `experiments/phase31.py`, with the background, the trial and the job files; commit `7da503e`, 2026-12-17 13:59:20; the job started at 13:59:30): the procedure, the arms T, LT, ST and the oracle and the baselines of Phase 26, run by its code through the loop of Phase 30; its 27 laws; the heteroskedastic cell (`het = 0.5`) at $n = 1000$ with $d$ = 1, 2, 3; seed indices 20 to 27 under a new seed tag; 216 samples, each drawn from its own hashed seed, and 648 searches; and five expectations (H1 to H5), each coded as a function of the records, of which H3 is an expected failure of the rule
- [x] A resumable job on three workers (`jobs/phase31_chain.cmd`, `jobs/phase31.job.json`): the check of the draws, the run, and the analysis with the scoring of the expectations. The check (`--part check`, `experiments/phase31/draws_check.md`) found the seeds distinct from one another and from those of Phases 26, 27 and 30, no array of the 432 samples and fresh samples in common with another or with the 6,336 of those three phases, and the heteroskedasticity of the design in the draws
- [x] The 648 searches, the scoring, the analysis and the candidate records of each sample (`--part run --workers 3`): 8.7 h of wall time with 3 workers (31,478 s; `experiments/phase31/logs/run.log`, one pass); the times in the run records sum to 25.4 worker-hours, 17.1 of them in the searches. No run, analysis or candidate record has an error
- [x] The report and the scoring of the expectations (`--part analysis`): `experiments/phase31/summary.md`, `experiments/phase31/expectations.md`. The records are in commit `1b6c955`. Four of the five expectations were met; H3, the expected failure of the selection, was not (§12.28)
- [x] Paper revised (commit `b39d8fd`): a subsection on this test in the section on the rule (`paper/sections/amendment.tex`), with a table set by hand from `expectations.md`
- [ ] Not done: other failures of the control-function condition (a heteroskedastic first stage, an instrument that enters the error otherwise); other sample sizes and instrument strengths under heteroskedasticity; more than three laws per group and $d$; a verdict that keeps the right formulas of P where the first step is biased *(beyond the paper)*

### Phase 32: the distance rule on the Engel curves with two regressors, after the fact (2026-12-18; not specified in advance; results in §12.29)
Phase 28 was specified and run with P, and the distance rule was chosen afterwards on simulated samples. Phase 32 applies the rule to the candidates that Phase 28 saved. It is post hoc: it was written after the results of Phase 28 had been read, nothing in it was specified before the data were analysed, and it is a description, not a test of the rule and not a pre-specified result of the application.
- [x] The records (`experiments/phase32_enigh2_distance.py --part records`): for each of the 24 runs of Phase 28 (eight shares on all households and on each half of the hold-out), the first step refitted from the work seed of the run, the distance of every saved candidate from it, the two selections, the verdict of the rule, the functionals at the median household and, on the halves, the hold-out statistics; no search and no candidate set refitted; 95 s (`experiments/phase32/records.jsonl`)
- [x] Checks recorded with each run: the selection of P recomputed from the saved candidates is that of the run record in 24 of 24, the refitted formulas have the recorded $J$ and constants in 24 of 24, and the functionals and hold-out statistics of P and of the spline equal those of the analysis of Phase 28 (8 of 8 and 16 of 16)
- [x] The report (`--part report`, from the records only): `experiments/phase32/summary.md`. The verdict of the rule is positive for 1 of 8 shares on all households and in 0 of 16 half-sample runs (§12.29). Script, records and summary in commit `80fd69d`
- [x] Paper revised (commit `80fd69d`): a subsection, "The rule on the Engel curves, after the fact", in the section on the rule (`paper/sections/amendment.tex`), with no table (now headed "The rules on the Engel curves, after the fact", since it also reports Phase 35)
- [ ] Not done: the rule on the other applications; the rule with constants chosen for clustered samples of this size; a specification of any of this in advance *(beyond the paper)*

### Phase 33: what to report where the distance verdict is withheld, an exploration on used samples (2026-12-18; not specified in advance; not evidence; results in §12.30)
In the heteroskedastic cell the rule of Phase 30 reports the spline in most samples of listed laws, and there the spline is the worse estimate (Phase 31). Phase 33 looks, on the samples of Phases 26, 27, 30 and 31, for a rule that says what to report where the verdict is not positive. Every one of those samples had been read; nothing in the phase was specified in advance; nothing it finds is evidence.
- [x] Diagnostics that do not use the law, for each of the 3,384 samples with a candidate record, drawn again from its seed with no search (`experiments/phase33_explore.py --part diag --workers 2`; `experiments/phase33/diag.jsonl`; about 50 min with 2 workers): the distance between the control-function spline and the sieve, the $J$ of each as a function, an LM test of the products of first-stage residuals and instruments in the control-function regression, its robust form and Koenker's test; and three further nonparametric estimates with every candidate's distance from each: the control-function regression extended with those products (x1), with the products of the residuals and the squared instruments as well (x2), and the mean of spline and sieve. The refitted first step and sieve reproduce the candidate record in 3,384 of 3,384
- [x] A second pass for the LM test with the squared products, LM2 (`--part lm2`; `lm2.jsonl`; about 12 min)
- [x] The first step alone on 756 draws made for the exploration (`--part nonpar`; `nonpar.jsonl`): $n = 1000$, the 27 laws, four seed indices under the tag `phase33-explore`, with the error of a homoskedastic draw rescaled by a function of the instruments in seven ways (the design's heteroskedastic form at strengths 0, 0.1, 0.25, 0.5 and 0.75, a variance even in the instruments, a confounding that changes sign with them). No test may use these draws
- [x] The rules (`--part rules`; `experiments/phase33/exploratory.md`): 21 rules for the reported estimate, the constants of each chosen on the samples of even seed index and every table on the odd ones, against three requirements whose thresholds were set after a first look at the tables. Every rule tried is in the file, with every setting of its grid
- [x] The outcome: one rule that chooses among the formula of P, the distance selection, the spline and the sieve meets the requirements on the odd half, at one setting of 36 and not on the half that chose its constants; no other does. The rules that meet them on both halves report the extended control function where the LM test rejects. Script and records in commit `e825d0b`
- [x] Candidates for a test at fixed constants (Q1 to Q4 in the file), of which Q3 became the rule of Phase 34; its level 0.0001 and the squared products of its test were fixed by hand, not by the split
- [ ] Not done: a specification of any of this in advance; a rule that chooses among the existing estimates and passes on both halves; diagnostics on the data of the applications *(beyond the paper)*

### Phase 34: the extended first step behind a test of the control-function condition, on new samples (specified 2026-12-18; run 2026-12-18 and 2026-12-19; results in §12.31)
The rule that came out of Phase 33 was found on samples that had been read, and its extension has the form by which the heteroskedastic cell breaks the control-function condition. Phase 34 fixes the rule and tests it on samples that no earlier phase drew, with expectations whose thresholds were written before any of them was drawn, in view of exploratory draws of the same forms and sizes; one of them states a shortfall of the rule.
- [x] The rule as code: `src/symiv/extcf.py` (the products $v_j z_k$ and $v_j (z_k^2 - 1)$ of standardised first-stage residuals and instruments; LM2, $n R^2$ of the residual of the control-function regression on those products with the regression's design partialled out, rejecting below a chi-square p-value of 0.0001; x2, the same regression with the products among its controls; R3, the S2 formula where V2 is positive, elsewhere x2 if LM2 rejects and the spline if not). `src/symiv/selection2.py` is not edited. A variant, Q4, which applies the distance rule to x2 where LM2 rejects, is recorded and is not the rule under test
- [x] The expectation functions scored on samples that are not new (`experiments/phase34.py --part exploratory`; `experiments/phase34/exploratory.md`, `exploratory_N.jsonl`): 810 draws of the first step alone made for this purpose, and the 1,080 used candidate records of Phases 26, 30 and 31 at $n = 1000$ with the records of Phase 33. The values against which the thresholds were set, not evidence
- [x] Trial runs on seed index 1,990,534, written to `experiments/phase34/trial/` (15 first-step samples and 6 samples with P; 1,118 s for the six with 3 workers) and not read by the analysis
- [x] Specification committed before any sample of the design was drawn (the docstring of `experiments/phase34.py`, with `extcf.py`, the exploratory files, the trial and the job files; commit `f22e4c1`, 2026-12-18 02:44:26; the job started at 02:44:38). Part N, the first step alone, with no formula and no search: five forms of the error (homoskedastic; heteroskedastic with `het = 0.25` and `het = 0.5`; a variance even in the instruments; a confounding that changes sign with the instruments) by $n$ = 500, 1,000, 2,000, $d$ = 1, 2, 3, the 27 laws of Phase 26 and eight seed indices: 3,240 samples. Part F, the procedure P with its searches on the unextended first step, run by the code of Phase 26 through the loop of Phase 30: $n = 1000$, $d$ = 1, 2, 3, the 27 laws and eight seed indices in three cells (`het = 0.5`, `het = 0.25`, homoskedastic): 648 samples and 1,944 searches. Seed indices 28 to 35 under new seed tags, each sample drawn from its own hashed seed. Thirteen expectations (N1 to N6, F1 to F7), each coded as a function of the records; F6 is a stated shortfall of the rule and F5 is about Q4. The specification states that the extension has the form by which the design breaks the condition and was found after the heteroskedastic results had been read, that the two other forms of failure were written by the author of the rule and are of the same kind, that `het = 0.1` is not in the design, and that inference after the pre-test is not addressed
- [x] A resumable job on three workers (`jobs/phase34_chain.cmd`, `jobs/phase34.job.json`): the check of the draws, Part N, Part F, and the analysis with the scoring of the expectations. The check (`--part check`, `experiments/phase34/draws_check.md`) found the seeds distinct from one another and from those of Phases 26, 27, 30, 31 and 33, no array of the 4,536 samples and fresh samples in common with another or with the 7,686 earlier ones drawn again, and the error of each form as the form says
- [x] Part N (`--part runN --workers 3`): 3,240 samples in 488 s (`experiments/phase34/partN.jsonl`). No record has an error and each reproduces the first step
- [x] Part F: the 1,944 searches, the scoring, the analysis and the candidate records of each sample with LM2, x2 and every candidate's distance from x2 (`--part run --workers 3`): 25.0 h of wall time with 3 workers (90,125 s; `experiments/phase34/logs/run.log`, one pass); the times in the run records sum to 72.5 worker-hours, 49.3 of them in the searches. No run, analysis or candidate record has an error
- [x] The report and the scoring of the expectations (`--part analysis`): `experiments/phase34/summary.md`, `experiments/phase34/expectations.md`. The records are in commit `4cc3444`. All thirteen expectations were met; F6, the stated shortfall, occurred (§12.31)
- [x] Paper revised (commits `d7157d2` and `347fdd5`): a subsection on this test in the section on the rule (`paper/sections/amendment.tex`), with a table set by hand from `expectations.md`
- [ ] Not done: a failure of the control-function condition of another kind (an instrument that enters the outcome directly; a heteroskedastic first stage); a dependence weaker than `het = 0.25`; samples with P at other sample sizes and instrument strengths, and under the even and sign forms; inference after the pre-test; the extended first step on data under a specification made in advance (Phase 35 applies an adapted form to the Engel curves after the fact); a design in which the condition holds and the structural noise is small (Phase 35 has one, with an exogenous regressor); an estimate that reaches the formula of P on laws of the formula class *(beyond the paper)*

### Phase 35: the extended first step on the Engel curves with two regressors, after the fact and in an adapted form (2026-12-19; not specified in advance; results in §12.32)
Phase 28 was specified and run with P; the distance rule and the extended first step were chosen afterwards, on simulated samples of 500 to 2,000 independent observations in which every regressor is endogenous. Phase 35 applies the extended first step to the 24 runs of Phase 28. It is post hoc: it was written after the results of Phases 28 and 32 had been read, nothing in it was specified before the data were analysed, and it is a description, not a test of the rule and not a pre-specified result of the application. What was fixed in advance is internal to the phase: the adapted form, a calibration of its test and the rule for reading the result were committed before the application was run.
- [x] Whether the rule of Phase 34 can be applied as it is (`experiments/phase35_enigh2_extcf.py --part check`; `experiments/phase35/check.jsonl`, structure only and no value of the test): it cannot. Household size is exogenous and its own instrument, and in each of the 24 runs its first-stage residual has a standard deviation of about $10^{-14}$; `symiv.extcf.fit_extended` does not reproduce the first step of the application (0 of 24 runs) and 4 of its 8 product columns would be that residual scaled to unit variance. `--part records` refuses to run without `--adapted`
- [x] The adapted form, fixed before any statistic of it was computed on the survey outcomes (`fit_extended_exog` in the script; it is not `symiv.extcf` and Phase 34 did not test it): the first-stage residual of per-capita expenditure only, as in the first step of Phase 28; its products with each of the two instrument columns (log per-capita wages, log household size) and with their squares, 4 columns and 4 degrees of freedom; the level 0.0001, the statistic, x2 and R3 unchanged. It reproduces the first step of the application in 24 of 24 runs. The docstring records that the code was tried on the data once before the adaptation was approved, with its output unread and deleted. A variant with the wage instrument only (2 degrees of freedom) and two Wald tests of the same products (clustered by sampling unit; robust to heteroskedasticity) are recorded and are not the rule
- [x] Unit tests of the rule of Phase 34, which had none (`tests/test_extcf.py`, twelve tests, all passing): the degrees of freedom $2dq$, the products, LM2 on a homoskedastic and on a heteroskedastic trial sample, R3 for each verdict, determinism, and that the adapted function returns what `fit_extended` returns when every regressor is endogenous
- [x] The rule for reading the result, written before the calibration was run (the docstring of the script): if under scheme A on the whole sample the adapted LM2 rejects at 0.0001 in more than 10% of the draws, a rejection on the survey data is not read as a failure of the control-function condition and R3 is not reported as the rule's estimate; otherwise the application is read with R3 as the rule defines it
- [x] The calibration where the condition holds (`--part null --workers 2`; `experiments/phase35/null.jsonl`, `null.md`): the adapted test on the application's own regressors, instruments and sampling units, with outcomes generated from the first-step fit of each share. 1,200 draws: 25 for each of the eight shares, on all households and on the first half, under three schemes (A, the first-step residuals with a random sign per sampling unit, the scheme of the reading rule; B, the residuals permuted across households; C, the endogenous regressor redrawn as well and the first stage estimated again, added after the toy design below and not part of the reading rule); the first step is cross-validated again on each draw. 3,010 worker-seconds, about 25 minutes with 2 workers; no record has an error. Under scheme A the test rejects at 0.0001 in 0 of 200 draws on all households and in 1 of 200 on the half, so the second branch of the reading rule applies; at a nominal 5% it rejects in 9.0% and 7.0%, and x2 is farther from the truth than the spline in 153 and 145 of 200
- [x] A toy design in which the condition holds exactly (`--part toy`; `experiments/phase35/toy.jsonl`, the last section of `null.md`): the sample of `tests/test_multi_exog.py` with the standard deviation of the structural noise at 0.03, 0.06, 0.1 and 0.3, $n$ = 1,000 and 3,000 and 40 seeds, 320 samples. At $n = 3000$ the adapted test rejects in 40, 28, 12 and 0 of 40, and `fit_extended` given the same first step in 40, 33, 9 and 0; with the true shock in the place of the first-stage residual, or with a first stage of three columns, the adapted test rejects in none of the 320, and richer bases do not remove the rejections. The property is one of the statistic, so it concerns the rule of Phase 34 too; the design has an exogenous regressor, where that rule forms half of its products with rounding noise, and no design with every regressor endogenous was run at small noise
- [x] Committed before the application was run (commit `b7fcccd`, 2026-12-19 13:50:09): the script, `check.jsonl`, `null.jsonl`, `null.md`, `toy.jsonl` and the tests. No statistic of the adapted test on a survey outcome is in that commit
- [x] The application (`--part records --adapted`; `experiments/phase35/records.jsonl`): for each of the 24 runs of Phase 28 the first step refitted from the work seed of the run, the adapted LM2 and x2, R3 with the selection and verdict of Phase 32, the functionals of x2 at the median household and over the interior households and, on the halves, its hold-out statistic; no search and no candidate refitted; 52 s. Every check against the records of Phase 32 holds in all 24 runs (the first step, its standard deviation, functionals and hold-out statistic, the selection and the verdict)
- [x] The report (`--part report`, from the records, and from `null.jsonl` for the reading rule): `experiments/phase35/summary.md`. LM2 rejects for 3 of 8 shares on all households and in 3 of 16 half-sample runs; on all three samples for communications only (§12.32). Records and summary in commit `60f9909`
- [x] Paper revised (commit `60f9909`): the subsection on the Engel curves in the section on the rule (`paper/sections/amendment.tex`), now headed "The rules on the Engel curves, after the fact", gains two paragraphs and a closing sentence on both rules; the subsection on the extended first step states the result of the toy design; the limits state that the rule as tested is not defined with an exogenous regressor. No table
- [ ] Not done: a specification of any of this in advance; a calibration with a share function outside the span of the first step's basis; a design at small noise in which every regressor is endogenous, where the rule as tested is defined; a test that accounts for the estimation of the first-stage residual, or for clustering; the adapted form on simulated samples with a known law; other applications *(beyond the paper)*

### Phase 36: listed forms first, instrument strength in conventional units, and intervals after the selection, explored on used samples (2026-12-19; not specified in advance; not evidence; results in §12.33)
On listed laws the arm of Phase 26 that selects among the library and the templates alone is more accurate than the whole of P (§12.23). Phase 36 asks why, whether a rule that tries the listed forms first keeps that advantage without losing the protection of the distance rule, how strong the instruments of the simulations are in the units of applied work, and what an interval for an elasticity covers when the form is selected on one half of a sample and estimated on the other. All of it is exploratory or descriptive: every sample of the evaluations that it uses had been read before, no search is run, nothing was specified in advance, and nothing in it is evidence for a rule or an interval. It says what a test on new samples should test.
- [x] The arms of Phase 26 on listed laws (`experiments/phase36_arms_table.py`, which reads `experiments/phase26/analysis.jsonl` and refits nothing): `paper/tables/curves_arms.tex`, Table 2 of the paper, and the pooled counts of §12.23. Commit `aea18f0`
- [x] The candidate records of the 4,032 samples of Phases 26, 27, 30, 31 and 34 read into one cache (`experiments/phase36_listfirst.py --part load`; `experiments/phase36/listfirst/cache.pkl`, 89 MB, derived and not committed). The arms P, LT, T and ST selected from them have the errors of the analysis records in every sample
- [x] Why pooling hurts on listed laws (`--part pairs`; `experiments/phase36/listfirst/pairs.jsonl`, 2,688 samples of laws of the class, 77 s): in 316 of 552 homoskedastic samples of listed laws with two and three regressors P selects a search formula of another form although the true form is a candidate; that formula has fewer constants in 308 and is farther from the law in 290
- [x] 34 families of rules, benchmarks included, with 1,306 settings (`--part tables`; `experiments/phase36/listfirst/rules.jsonl`, `exploratory.md`; 213 s): the constants of each family chosen on the samples of even seed index, 2,016, and scored on the other 2,016, every setting recorded. The listed form first, behind a $J$ test and the distance from the spline, and the distance rule elsewhere, is level with the distance rule in function error, reports the form of the law more often, and reports a formula more often outside the class
- [x] In the same report: the $J$ test of the records and its rejection rate at the true form, the base rates against which the distance verdict has to be read, and intervals from a bootstrap over laws and samples
- [x] The distance rule, its constants unchanged, recomputed on the saved candidates of the one-regressor evaluations of Phases 17, 18 and 24 (`--part onereg`; `experiments/phase36/listfirst/onereg.jsonl`, 3,084 lines of which 2,924 enter the tables; 1,402 s for 3,072 of them): positive in 590 samples with the formula within 0.2 of the law in 587, against 857 and 768 for the verdict of those evaluations
- [x] The strength of the instruments in conventional units (`experiments/phase36_strength.py --part run`, `--part enigh`, `--part report`; `experiments/phase36/strength/samples.jsonl`, `enigh.jsonl`, `cells.jsonl`, `strength.md`): the 4,032 samples drawn again from their seeds, and the sample of Phase 28. The $F$ on the basis is that of the records in all 4,032. `experiments/phase36_strength_table.py` writes `paper/tables/supp_strength.tex`, Table S101 of the supplement. This item and the five before it are in commit `cce9fd4`
- [x] Split-sample intervals for elasticities after the selection of a form (`experiments/phase36_inference.py`; `jobs/phase36_inference_chain.cmd`, `jobs/phase36_inference.job.json`): 168 samples of Phases 26 and 27 (`--part run --workers 2 --blocks 5`; `experiments/phase36/inference/split.jsonl`; 7,450 s with 2 workers, 4.10 worker-hours), the variance formula against the spread over 200 new draws in each of five configurations (`--part verify --reps 200`; `verify.jsonl`), the value to which a wrong form converges (`--part pseudo`; `pseudo.jsonl`), a bootstrap of the spline on nine samples (`--part boot`; `boot.jsonl`), the true-form flags checked again (`--part flags`; `flags.jsonl`) and the report (`--part report`; `results.md`). On listed laws a nominal 95% interval for the elasticity at the median point covers that of the law in 86% of 432 intervals: 94% where the form selected on the half is the true one and smooth, 49% over all samples where it is not the true one. Commit `ec53be8`
- [x] A formula estimated with the control function (`experiments/phase36_pcf.py`, `symiv.pcf`; `experiments/phase36/pcf/pcf.jsonl.gz`, [`exploratory.md`](experiments/phase36/pcf/exploratory.md)): every recorded candidate of 3,024 used samples of Phases 26, 27, 31 and 34 fitted by nonlinear least squares with the control spline of the first step and selected by BIC; 5.8 worker-hours. Commit `c24be0e`
- [x] Two tests of the selected formula, its lack of fit against the first step and a $J$ test, first with the first-stage residuals taken as data (`experiments/phase36_pcf_lf.py`; `lf.jsonl`, `lf.md`) and then with the estimation of the first stage in their variances (`experiments/phase36_pcf_lfg.py`, `symiv.lackfit`; `lfg.jsonl`, `lfg_size.txt`). Commits `c24be0e` and `47bad8c`
- [x] One procedure built from these parts, `symiv.formula_cf.fit_formula` (steps in §12.33), and its rehearsal on 864 used samples with the saved search fronts (`experiments/phase36_formula.py`; `experiments/phase36/formula/formula.jsonl`, `exploratory.md`; 3,375 worker-seconds). Commit `a3b415e`
- [x] Bootstrap intervals that repeat the selection in every resample (`experiments/phase36_pcf_boot.py`, `symiv.formula_boot`; `experiments/phase36/inference/boot_pcf.jsonl.gz`, `boot_pcf.md`): 456 used samples, 4.2 worker-hours. Commits `59b97f6` and `be2f686`
- [x] The procedure on the Engel curves with two regressors of Phase 28, post hoc (`experiments/phase36_enigh_formula.py`; `experiments/phase36/enigh/runs.jsonl`, `summary.md`): eight shares on all households and on each of two halves, no new search, 635 s. Commit `e0ccf19`
- [x] Its follow-ups, also post hoc: bootstrap intervals clustered by sampling unit and the distance of the formulas from the spline (`experiments/phase36_enigh_boot.py`; `boot.jsonl`, `boot.md`), the effect of one more member of the household (`experiments/phase36_enigh_size.py`; `size.jsonl`, `size.md`), and the table of the paper (`experiments/phase36_enigh_table.py`; `paper/tables/app_main.tex`)
- [x] Paper revised (commits `aea18f0`, `cce9fd4` and `ec53be8`): Table 2 and its paragraph; the mechanism by which the searches displace the listed form, and the strength of the instruments, in the section on the evaluations (`paper/sections/curves.tex`); the $J$ test, the base rates and the paragraphs "One regressor outside the class", "Listed forms first" and "Intervals after selection" in the section on the rule (`paper/sections/amendment.tex`); the limits; Table S101 of the supplement
- [ ] Not done: a test of a list-first rule on new samples and new laws under a specification made in advance; a recomputation of the distance rule on the evaluations of Phases 12, 14, 15 and 16, whose refitted formulas were not saved; intervals at $n$ = 250 and 500, in the heteroskedastic cells, at other seed indices, off the lists under weaker instruments and outside the class at $n$ = 1,000 and 4,000; an interval for a quantity of the law that is valid after the selection; a design at two regressors with a concentration parameter between 500 and 1,000 *(beyond the paper)*

## 12. Results

Every number in this section is produced by the scripts of §13 from the committed run records in `experiments/phase*/`. [REPLICATION.md](REPLICATION.md) §6 maps each table and figure to its script and output file, and its §5 says how to regenerate them. §12.1–§12.10 are the experiments on which the method was developed, in the order in which they were made; the paper reports them in its supplement. §12.11 is the confirmatory evaluation, specified before its data were drawn, which is the evaluation of the paper and from which the figures of its abstract come; §12.12 has the analyses added to it afterwards; §12.13 is a second evaluation specified before its data were drawn, on laws that no formula of the search can represent; §12.14 is a third, also specified before its data were drawn, of the report amended with a reduced-form check; §12.15 is a fourth, specified before its data were drawn, of the amended report at a larger sample size and with an instrument of intermediate strength; §12.16 is a fifth, specified before its data were drawn, of the amended report on thirty-two new laws of four kinds against four other estimates, with the size of the report's test, the sensitivity of the output to three tuning constants and, not pre-specified, the functionals of an Engel curve; §12.17 is a sixth, specified before its data were drawn, of the procedure with three searches pooled against the templates alone, single searches and tuned baselines, in which two of the three primary expectations failed. §12.18 to §12.21 are not evaluations of the method and, apart from one size study in §12.18, were not specified in advance: §12.18 audits the numerics of the report, §12.19 varies the searches, the assumptions and the covariances of the two applications, §12.20 counts the records of the first five evaluations again, and §12.21 gives a numerically stable version of the reduced-form check and what it changes. In all six evaluations the samples share their draws across laws within a seed (20, 10, 8, 6, 5 and 4 seeds), so counts pooled over runs rest on fewer independent replications than runs (§12.17). §12.22 repeats the sixth evaluation, specified before its data were drawn, on samples that share no draws. §12.23 and §12.24 are two evaluations, specified before their data were drawn and with every sample drawn independently, of a procedure for one to three regressors, as curves over the number of regressors and the sample size and over the strength of the instruments; §12.25 applies that procedure to Engel curves with two regressors, under a specification fixed before its run. §12.26 is not an evaluation and was not specified in advance: it records every candidate of the samples of §12.23 and §12.24 with its error and explores on them a selection rule and a verdict that use the distance from the first step; §12.27 tests that rule, fixed in a commit before its samples were drawn, on 792 new samples, and §12.28 tests it again, under a specification committed before its samples were drawn, on 216 new samples with a heteroskedastic error, where the control-function condition fails. §12.29 is not an evaluation and was not specified in advance: it applies that rule after the fact to the saved candidates of §12.25. §12.30 is an exploration on used samples, not specified in advance and not evidence, of what to report where the verdict of that rule is withheld; §12.31 tests what it led to, a first step extended with products of its residuals and the instruments and reported behind a test of the control-function condition, under a specification committed before its samples were drawn; and §12.32 is not an evaluation and was not specified in advance: it applies an adapted form of that extended first step after the fact to the Engel curves of §12.25, after a calibration of its test where the control-function condition holds. §12.33 is exploration on used samples, not specified in advance and not evidence: rules that try the listed forms before the searches, the strength of the instruments in the units of applied work, and intervals for an elasticity after the selection of a form.

### 12.1 First Monte Carlo (Phase 2)

The tables of this section are those of the first run, under the rule it was run with; §12.10 gives a second run of the same units under that rule and under the rule of the method.

Design D1, $n = 2000$, 50 seeds per cell; the same PySR budget and operators for both methods; formulas selected by BIC-type rules after refitting constants, with the two-step $J$ statistic and no structure term (§6.3; these runs did not save their fronts, so they keep the rule they were run with, and §12.7 measures what the statistic costs). Full tables, including HQIC and AIC, oracle fits and outcome counts: [`experiments/phase2/summary.md`](experiments/phase2/summary.md). Errors are RMS$(\hat f - f_0)$ in units of the in-sample sd of $f_0$; extrapolation is on $[q_{99}, 3q_{99}]$ of $X$.

| Law, setting | True form recovered: plain PySR (own pick / BIC) | True form recovered: symbolic IV (BIC), 95% CI | In-sample error: plain / symbolic IV / oracle IV | Extrapolation error: plain / symbolic IV | Constant (truth): plain / symbolic IV |
|---|---|---|---|---|---|
| $2x^{0.7}$, default | 100% / 10% | 86% (74–93) | 0.088 / 0.013 / 0.013 | 0.55 / 0.09 | $a$ (2): 2.12 / 2.00 |
| $2x^{0.7}$, strong | 0% / 6% | 66% (52–78) | 0.330 / 0.039 / 0.027 | 0.74 / 0.30 | $a$ (2): 2.15 / 1.98 |
| $1 + 2\log x$, default | 100% / 88% | 92% (81–97) | 0.202 / 0.020 / 0.012 | 0.55 / 0.03 | $b$ (2): 2.40 / 2.00 |
| $1 + 2\log x$, strong | 100% / 88% | 80% (67–89) | 0.406 / 0.033 / 0.023 | 1.12 / 0.06 | $b$ (2): 2.81 / 2.01 |

"Plain" errors and constants are for PySR's own pick; constants are medians of those implied in the true form. Default: $\pi = 1$, $\rho = 0.8$; strong: $\pi = 0.7$, $\rho = 1.2$.

**Findings**

1. **Plain SR estimates the conditional mean, as §5 predicts, and quantitatively so.**
   - Its log-law slope is 2.40 and 2.81, against $2 + \rho/(1+\pi^2) = 2.40$ and $2.81$.
   - For the power law, the BIC pick has the conditional-mean shape (e.g. $2.06\,x^{0.69} + 0.39\log x$ against $E[y \mid X] = 2x^{0.7} + 0.40\log X$). PySR's default pick drops the small term, which is why it "recovers" the form with $a$ biased by 6%.
   - Under strong endogeneity PySR's default pick never finds the form (0/50).
   - Form recovery alone would have hidden this bias.
2. **Symbolic IV is close to the oracle IV fit of the true form.** Its errors are within about 1.5× of that fit and its constants are unbiased. Its errors are 7–12× smaller than plain SR in sample and 2.5–18× smaller in extrapolation.
3. **Symbolic IV recovers the true form in 66–92% of runs. The failures come from selection, not search:** only 2 of 200 were search failures. The rest are of two opposite kinds:
   - a simpler wrong formula when separation is weak (7 of the 17 power-law failures in the strong setting are $x + c$); the two-step statistic contributes to this failure, since it scores a badly fitting formula leniently (§12.7);
   - a contrived formula, often built with `max`, whose extra constant fits the moments slightly better.
4. **The penalty matters.** Recovery was 66–92% with BIC, 52–68% with HQIC and 28–40% with AIC; the median MMSC gap to the runner-up shrinks from 2–5 to below 1. Even BIC ignores the search over structures (§7); Phase 4 added a structure-aware penalty (§12.3).
5. **Sensitivity** (power law, strong setting, 20 seeds):
   - More instruments help: recovery was 30% at $K = 8$, 60% at $K = 13$ and 70% at $K = 25$ (Fisher $p = 0.03$ for 8 vs. 25, one comparison of several).
   - The bound $C \in \{3, 10, 100\}$ made no detectable difference ($p = 0.75$), as expected without oscillatory operators.
6. **Cost:** median 26 s per symbolic-IV search against 4 s for plain PySR ($n = 2000$, 8 threads).

### 12.2 Baselines (Phase 3)

The tables of this section are those of the first run, under the rule it was run with; §12.10 gives a second run of the same units under that rule and under the rule of the method.

The Phase 2 D1 cells (same data) plus design D2, where the control-function assumption fails but the IV condition holds. There are 50 seeds per cell ($n = 2000$), except DeepIV (20). "MMSC" in this section is the rule of §12.1: the two-step $J$ statistic with the BIC penalty and no structure term. Full tables, including oracle and wrong-form IV, elasticities, extrapolation, runtimes, and each method's paired win rate against symbolic IV: [`experiments/phase3/summary.md`](experiments/phase3/summary.md).

Each formula entry is: true form recovered, then median in-sample error (units of sd of $f_0$). Curves give no formula, so only their error is shown.

| Cell | $f_0$ | Symbolic IV | Sieve 2SLS → PySR, MMSC | KIV / DeepIV → PySR, MMSC | Sieve 2SLS → PySR, PySR's pick | Control-function SR | Library + sparse IV | SRIT-style | Curves: sieve / KIV / DeepIV |
|---|---|---|---|---|---|---|---|---|---|
| D1 default | $2x^{0.7}$ | 86%, 0.013 | 90%, 0.014 | 64% / 90% | 16%, 0.052 | 84%, 0.006 | 0%, 0.037 | 0%, 0.282 | 0.076 / 0.721 / 0.395 |
| D1 default | $1 + 2\log x$ | 92%, 0.020 | 98%, 0.016 | 64% / 95% | 8%, 0.032 | 100%, 0.011 | 36%, 0.024 | 98%, 0.400 | 0.032 / 0.375 / 0.126 |
| D1 strong | $2x^{0.7}$ | 66%, 0.039 | 74%, 0.036 | 62% / 80% | 4%, 0.101 | 72%, 0.015 | 0%, 0.054 | 0%, 0.505 | 0.110 / 0.765 / 0.447 |
| D1 strong | $1 + 2\log x$ | 80%, 0.033 | 86%, 0.030 | 42% / 80% | 2%, 0.072 | 100%, 0.021 | 28%, 0.051 | 86%, 0.599 | 0.076 / 0.436 / 0.201 |
| D2 | $2x^{0.7}$ | 86%, 0.006 | 100%, 0.005 | 56% / 90% | 52%, 0.039 | 0%, 0.014 | 0%, 0.082 | 0%, 0.123 | 0.106 / 0.936 / 0.671 |
| D2 | $1 + 2\log x$ | 88%, 0.020 | 100%, 0.016 | 78% / 100% | 12%, 0.029 | 42%, 0.034 | 52%, 0.017 | 40%, 0.369 | 0.031 / 0.333 / 0.127 |

**Findings**

1. **Selection is what works.**
   - Distilling a sieve-2SLS fit and scoring the resulting formulas by MMSC on the original data recovered the true form in 74–100% of runs. That is more often than the one-step search in every cell: on the same data, 37 runs were recovered only by distillation + MMSC and 12 only by the one-step search (exact McNemar $p = 0.0005$). This is under the rule of this section; under the rule of the method the two recover equally often (§12.10).
   - The same distilled candidates with PySR's own pick, the version in the literature, recovered the form in 2–52%.
   - Even the poor KIV curve gives 42–78% once its candidates are scored by MMSC.
   - Hypothesis for Phase 4: fronts fitted to a smooth curve contain fewer contrived formulas that fit moment noise. This led to the repositioning in §4.
2. **Control-function SR wins when its assumption holds and fails when it does not, as §8.1 predicted.**
   - On D1 it has the lowest errors of any method (0.006–0.021).
   - On D2 its recovery falls to 0% (power law) and 42% (log law); it gets the curve's shape wrong while staying close in sample. There it beats symbolic IV on error in only 30% of seeds.
   - IV-based selection works in both designs.
3. **Library + sparse IV approximates well but rarely recovers exact laws.** It has competitive in-sample errors (0.017–0.082). It never recovers the power law, which is not in its library. For the log law, which is, cross-validated Lasso usually adds terms (28–52% recovery).
4. **Black-box NPIV curves are less accurate and extrapolate badly.**
   - Sieve 2SLS is the best of them (0.03–0.11).
   - KIV struggles at these instrument strengths (0.33–0.94); with $\pi = 3$ its error is about 0.05, so this is ill-posedness, not a bug.
   - Beyond the data, curves err by 0.1–4.7, against 0.02–0.30 for the selected formulas.
5. **Guessing the form is costly.** IV fits of an assumed linear, log or power form have in-sample errors of 0.3–2.4 and extrapolation errors of 1.9–9.3.
6. **SRIT-style pruning does not fix endogeneity.** It keeps Z in all 300 runs, because Z is informative about $y$ given $X$ when $X$ is confounded. Its implied $f$ carries the confounding term, with errors of 0.12–0.60: usually worse than plain SR.

### 12.3 Full grid (Phase 4)

**Searches:** 1,098: the 528 of the Phase 4 run, 12 seeds per cell (about 12 hours), plus 570 run afterwards to raise the 15 headline cells to 50 seeds (`phase4.py --grid headline`, about 8 hours; §11, "Before the paper"). Every Pareto front was saved, and the selection rules were applied afterwards to the same fronts, with the pilot-robust-weight $J$ statistic of §6.3 in every rule. Comparisons across rules and candidate sets (the second and third tables below, the ablation and the separation analysis) use the balanced grid of 12 seeds; the per-cell tables use every seed. The grids:
- **Breadth:** five laws × designs D1–D5 at $n = 2000$.
- **$n$-scaling:** power and log laws in the D1 strong setting, $n = 1000$ to $50\,000$.
- **Operator ablation:** no `max`.
- **Control function:** D2 with larger $\gamma$.

**Candidate sets:**
- PySR's squared-error front ("plain");
- the one-step IV front;
- PySR distilled from a sieve-2SLS curve;
- the projected-Lasso library path;
- all of these pooled.

**Selection rules:**
- MMSC with BIC, HQIC and AIC penalties;
- BIC plus a structure term $w \cdot \text{nodes} \cdot \ln m$, with $m$ the number of symbols;
- BIC with $2K$ instruments;
- BIC with kernel (Nyström) instruments;
- a two-fold cross-fitted criterion.

Full tables, including per-cell errors, the operator ablation and the separation table: [`experiments/phase4/summary.md`](experiments/phase4/summary.md).

**Breadth: true form recovered by the pooled candidates with BIC + structure ($w = 0.5$); in brackets, the share of runs whose candidates contain the true form** ($n = 2000$; **50 seeds** in the D1 and D3 cells of the log and power laws and in every D5 cell, 12 seeds elsewhere; a 50-seed rate carries a 95% interval of about ±7 points at 90% and ±14 at 60%):

| Law | D1 confounding | D2 heterosk. first stage | D3 simultaneity | D4 discrete $Z$ ($J = 4$) | D5 weak $Z$ ($\pi = 0.1$) |
|---|---|---|---|---|---|
| $1 + 2\log x$ | **98%** (100%) | 100% (100%) | **86%** (100%) | 92% (100%) | **66%** (100%) |
| $2x^{0.7}$ | **98%** (100%) | 100% (100%) | **56%** (84%) | 92% (100%) | **24%** (100%) |
| $x - 0.8\max(x - 1.5, 0)$ | 8% (8%) | 0% (33%) | 0% (0%) | 0% (0%) | **0%** (0%) |
| $3x/(1 + x)$ | 25% (58%) | 25% (33%) | 17% (42%) | 0% (25%) | **0%** (4%) |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 100% (100%) | 92% (100%) | – | 92% (100%) | **0%** (4%) |

**Selection rules × candidate sets** (all 456 runs with $n \le 5000$ of the balanced grid; recovery rate):

| Rule | Plain PySR front | One-step IV front | Distilled front | Library path | All pooled |
|---|---|---|---|---|---|
| MMSC-BIC | 56% | 53% | 58% | 30% | 55% |
| MMSC-HQIC | 52% | 44% | 55% | 27% | 48% |
| MMSC-AIC | 44% | 27% | 43% | 15% | 30% |
| **BIC + structure ($w = 0.5$)** | 57% | 60% | **64%** | 31% | **64%** |
| BIC, $2K$ instruments | 54% | 53% | 58% | 29% | 56% |
| BIC, kernel instruments | 53% | 53% | 56% | 29% | 55% |
| Cross-fitted criterion | 36% | 31% | 41% | 20% | 28% |

The columns cover different runs: the plain front exists only up to $n = 10\,000$, and the one-step front is absent from the control-function grid. Same-run comparisons are in the findings.

<picture><source media="(prefers-color-scheme: dark)" srcset="experiments/phase4/fig_nscale_dark.png"><img alt="Recovery rate against sample size in the D1 strong setting, for the distilled, plain-PySR and one-step candidates scored by MMSC with the structure term, and for plain PySR's own pick. The numbers are in experiments/phase4/summary.md, section 4." src="experiments/phase4/fig_nscale_light.png"></picture>

**Findings**

1. **The instrument does its work when formulas are scored, not when they are generated.**
   - On the same runs (breadth, D1–D4), MMSC-BIC recovered the law from plain PySR's front about as often as from the IV-specific fronts: 51%, against 50% (one-step), 51% (distilled) and 49% (pooled).
   - In the strong-endogeneity $n$-scaling cells, PySR's own pick recovered the power law in no run at any $n$ (50 seeds per cell at $n \le 5000$, 12 beyond). Yet its front contained the true form in every run, and MMSC selected it in 90–100% of runs (BIC + structure; 83–98% with BIC alone).
   - Where PySR's own pick does get the form, its constants are biased: the log-law slope is 2.38–2.41 in D1, D2 and D4 against 2.00–2.01 with MMSC, and its in-sample errors are 5–16× larger.
   - IV-specific generators matter where endogeneity changes the shape of $E[y \mid X]$. Under simultaneity (D3), the plain front contains the true form in 25% of runs, against 44–48% for the one-step and distilled fronts.
   - The cheap generators are also faster: over the full grid, whose samples reach $n = 50\,000$, a median of 9 s per plain or distilled search against 61 s for the one-step search (26 s against 4 s at $n = 2000$ in §12.1).
2. **A structure term is needed, as Theorem 2's $\log\lvert\mathcal S_L\rvert$ suggests.**
   - BIC + $0.5 \cdot \text{nodes} \cdot \ln m$ raised pooled recovery from 55% to 64% (48 runs won, 5 lost; McNemar $p < 0.001$).
   - In the $n$-scaling cells it gave 96–100% recovery at $n = 5000$ (50 seeds) for every generator, and 83–100% from $n = 10\,000$, where each cell has 12 seeds and loses at most two of them.
   - With BIC alone, recovery of $2x^{0.7}$ from the distilled and pooled candidates plateaus: 82–88% of the 50 runs at $n = 5000$ and 75–92% of the 12 runs at each $n$ from $10\,000$ to $50\,000$. The rest chose a near-duplicate, for example $(x\,e^{x/\max(c,\,x)})^{0.7}$ or $x^{0.75}(x e^{-x} + 1.74)$. These have the same number of constants as the truth, differ from it only at small $x$, and are separated by their size, not by the moments.
   - **The term resolves most of this, not all.** With it, recovery of the power law is 98–100% at $n = 5000$ but 83–92% from $n = 10\,000$: a near-duplicate of this kind, $x^{0.75}(x e^{-x} + 1.74)$ at $n = 10\,000$ and $(x(x e^{-x} + c))^{\theta}$ with $\theta \approx 0.73$ at $20\,000$ and $50\,000$, still wins in one run of twelve (two for the pooled candidates at $n = 10\,000$).
   - The term costs recovery on the saturation law, whose true form $ax/(b + x)$ is long: pooled recovery in D1 fell from 42% to 25%. The templates of §12.6 more than repair that.
3. **Other rules:**
   - HQIC (48%), AIC (30%) and the cross-fitted criterion (28%) are worse than BIC (55%). Cross-fitting fails because over-parameterized formulas that contain the truth tie with it on held-out moments.
   - Doubling $K$ at the selection stage made no detectable difference (56% against 55%; 17 runs won, 11 lost; $p = 0.35$).
   - Neither did kernel instruments (criterion (c)) in place of splines (55% against 55%; 17 won, 17 lost).
4. **Why distilled fronts select better** (the Phase 3 hypothesis, confirmed):
   - They contain the true form more often than one-step fronts (74% vs. 65%).
   - They hold fewer wrong formulas that outscore the truth under BIC (0.9 vs. 1.3 per run; at least one in 32% vs. 40% of runs).
   - **Pooling** (a median of 28 candidates per run) raises coverage to 79%, but triples these wrong formulas (2.7 per run). Recovery given coverage falls from 84% to 75%, so the pooled set does not beat the distilled front alone (64% for both with the structure term).
5. **The library baseline's limit is coverage, not the IV logic.**
   - Its Lasso path scored by MMSC recovers the log law in 94/92/92/75% of runs in D1–D4, against 28–52% with cross-validated Lasso (Phase 3, in D1 and D2).
   - Given coverage it recovers 92% of the time.
   - It contains the true form in only 35% of runs, because only the log law is in its library.
6. **Dropping `max` does not help.** In paired comparisons on the same data, no difference exceeded 3 runs ($p \ge 0.5$); without `max`, contrived winners use other operators.
7. **Separation explains the selection failures, in a corrected form (§7).**
   - $\delta_L$ over all wrong trees was about 0 in every cell, so it cannot tell apart the cells where selection works. Restricted to wrong formulas with no more constants than the law, the separation alone is still unrelated to recovery (Spearman −0.07 across the 36 cells of the table below); it is the margin, which sets it against the penalty saved, that tracks recovery.
   - The penalty-adjusted margin $\min_s [n\delta_s/\sigma_u^2 - (p_0 - p_s)\ln n]$, over wrong trees with $p_s \le p_0$, tracked recovery among runs whose candidates contained the true form: Spearman 0.57 ($p < 0.001$) across 32 cells; 76% recovery when the margin is positive, 26% when it is not.
   - **Caveat:** the margin is a worst case over the wrong formulas that any run produced. It is computed with the 2SLS weight and the error variance as the scale (the common-scale comparison of §6.3), while the runs were selected with the pilot robust weight.
8. **Where it fails:**
   - **Search failures:** the kink law was recovered in one pooled run of 98 (in D1); no generator produced it in more than 33% of runs. The saturation law appeared in 25–58% of runs in D1–D4.
   - **Weak instruments (D5):** the selected formula has the true form in 66% of runs for the log law and 24% for the power law (50 seeds each), and in none for the other three laws, which were candidates in at most 4% of runs. A recovered form is not an identified function there. Across the five laws the selected formulas err by 0.2–0.6 sd in sample and 0.6–7.3 out of sample (medians), and the recovered log formulas have a median slope of 2.31 against the true 2. Plain PySR's own pick is less accurate in sample for every law and more accurate out of sample for two of the five. The method should report weak identification here rather than a formula (§6.4); it does in 97% of these runs (§12.4).
9. **The control-function test was inconclusive.**
   - With $\gamma = 0.45$ and $0.6$, control-function SR still never recovered the power law (0%). Its in-sample error fell to 0.003, and its log-law recovery rose to 83% and 100%.
   - In D2, a larger $\gamma$ also increases the variance of $X$ given $Z$, so the design does not isolate the failure of the control-function assumption.
10. **Accuracy** (breadth, D1–D4, balanced grid, pooled + structure):
    - Median in-sample error is 0.036, against 0.129 for the sieve-2SLS curve.
    - Out of sample, the error is 0.090 when the form is recovered, 0.70 when it is not, and 0.76 for the sieve curve.

<picture><source media="(prefers-color-scheme: dark)" srcset="experiments/phase4/fig_separation_dark.png"><img alt="Recovery given coverage against the penalty-adjusted separation margin, one point per cell. Cells with a positive margin mostly recover the law; cells with a negative margin mostly do not. The numbers are in experiments/phase4/summary.md, section 7." src="experiments/phase4/fig_separation_light.png"></picture>

### 12.4 Simulations of the theory (Phase 5)

Three experiments on the saved Phase 4 fronts, no new searches. Full tables: [`experiments/phase5/summary.md`](experiments/phase5/summary.md); details and interpretation: [THEORY.md §7.1](THEORY.md).

**Inference after selection (Theorem 1 (iii)).** For each breadth run, the law's own form and the formula selected by pooled candidates + BIC + structure (when it has the true form) were estimated by two-step GMM on 10 fresh samples and on the selection sample itself: 10,241 fits on 629 runs (one run failed numerically). The selection uses the pilot robust weight; the estimation of the one selected formula uses that formula's own two-step weight.

| | Constants covered (95% nominal) | $f$(median) | Elasticity | $J$ rejects (5%) | AR covers |
|---|---|---|---|---|---|
| D1–D4, true form (oracle), fresh samples | 92–95% | 93–94% | 92–96% | 4–6% | 93–97% |
| D1–D4, selected tree, fresh samples | 91–94% | 93–94% | 91–94% | 4–6% | 93–97% |
| D1–D4, selected tree, same sample | 85–93% | 88–93% | 88–96% | 0–3% | 97% |
| D5 weak $Z$, true form, fresh samples | 71% | 63% | 61% | 9% | 96% |

- On independent samples, intervals, $J$ and AR sets are close to nominal, for the selected tree as for the oracle, and the standard errors are calibrated (in D1–D4 the standard deviation of $\hat\theta - \theta_0$ across fresh samples is 0.90–0.99 times the mean reported standard error).
- On the selection sample, coverage of the constants drops to 85–89% in D1–D3 (93% with the discrete instrument): the post-selection distortion that splitting avoids.
- Under the weak instrument, Wald intervals fail and AR sets do not, as the theorem says. The same holds in the 45 weak-instrument runs whose selected formula has the true form: on fresh samples its Wald intervals cover the constants 65% of the time and the AR set 96%.
- 295 of the 302 selected trees had a unique set of constants reproducing $f_0$, as the theorem's regularity assumption requires; the seven exceptions are log-law formulas built with `max`.

**Candidates from one sample, selection on another (Corollary 2.3).** D1 strong, the $n = 1000$ fronts, 12 seeds. When the same candidates are selected on five fresh samples of $n = 1000$ instead of the sample they were fitted to, the wrong candidates that outscore the truth fall from 2.25 to 0.80 per run (power law) and from 0.33 to 0.23 (log law) in the pooled set. Recovery at equal selection size changes by −10 to +25 points across the eight cells (median +7.5): it rises by 23–25 points in three of the four power-law cells and falls by 5–10 points for the distilled log-law candidates, which same-sample selection already recovered in 92–100% of runs. Same-sample selection on the full $n = 2000$ with the structure term recovers more than split selection for the power law (92% against 83% with the pooled candidates, 100% against 88% with the distilled ones), where halving the sample halves a separation that is already small, but not for the log law (92% against 93%, and 83% against 90%). Splitting is the right tool for inference; for selection it did not improve on the full sample where recovery is hardest, and with 12 candidate sets per cell the differences are within sampling error.

**The identification diagnostic (THEORY.md Proposition 5; `symiv.identification`).** On every breadth run (630 after the 50-seed extension), with the pooled candidates and the BIC + structure selection, on the run's own data ($\tau = 0.2$):

| | Runs | Flagged as weakly identified or rejected | Of which rejected | True form in the confidence set |
|---|---|---|---|---|
| D5 weak instrument, all runs | 250 | **97%** | 11% | 99% |
| D1–D4, form recovered | 258 | 7% | 1% | 100% (257 of 258) |
| D1–D4, statistical failure | 42 | 24% | 5% | 95% (40 of 42) |
| D1–D4, search failure | 80 | 49% | 5% | – |

- **The weak instrument is caught in 243 of the 250 D5 runs (97%), not in all.** The median first-stage $F$ is 3, 87% of the candidates are not rejected, and the data allow formulas 0.9 sd away from the selected one (median of the farthest). 86% of the runs are reported "weakly identified", 11% "rejected" and 3% "identified". In those seven runs, five of which selected the true form, every candidate the data do not reject lies within $\tau$ of the selected formula while that formula is 0.16–0.32 sd from $f_0$: the report understates the uncertainty there. Of the 45 D5 runs whose selected formula has the true form, 40 are flagged.
- **False alarms are 7%.** Where the instrument is strong and the selection right, 18 of 258 runs are flagged (95% interval 4–11%): 16 as weakly identified and 2 as rejected. At $\tau = 0.1$ the rate would be 17%, with 48% of the statistical failures caught instead of 24%.
- The confidence set covers the true form in 400 of the 404 runs where it was a candidate (99%; nominal $\ge 95\%$).
- **Statistical failures:** the true form was in the confidence set in 40 of the 42, and the diagnostic reports it as a different formula in 24%. In 31 of the other 32 the selected formula is within 0.2 sd of the truth: near-duplicates, where the function is right and only the tree is not minimal.
- **It cannot detect a search failure whose wrong formula fits the moments:** 51% of the search failures pass as identified (25 of the 41 with the kink law, 25 of the 41 in D3), because the wrong formula fits the moments and the other candidates agree with it.
- **Discrete instrument (D4):** 37% of runs are "weakly identified" despite $F \approx 640$: with $K = 4$ moments the S test has little power.

### 12.5 Applications (Phase 6)

**Simulated economic environments (§8.2).** 20 seeds per law, $n = 2000$; candidates from plain PySR, PySR distilled from a sieve-2SLS curve and the library path, pooled; selection by BIC + structure. Full table: [`experiments/phase6/summary.md`](experiments/phase6/summary.md).

| Environment | Law | Plain PySR, own pick: recovered / error | Pooled + BIC | **Pooled + BIC + structure** | Error: selected / oracle IV | Elasticity at the median: truth / selected | First-stage $F$ |
|---|---|---|---|---|---|---|---|
| Demand, D6 | $3p^{-0.5}$ | 0% / 0.43 | 95% | **100%** | 0.032 / 0.029 | −0.50 / −0.49 | 332 |
| Demand, D6 | $6 - 1.5\log p$ | 0% / 0.33 | 80% | **100%** | 0.026 / 0.024 | −0.62 / −0.61 | 338 |
| Demand, D6 | $6/(1 + p)$ | 0% / 0.57 | 60% | **75%** | 0.041 / 0.025 | −0.78 / −0.77 | 330 |
| Labour, $\pi = 0.5$ | $8w\,e^{-0.5w}$ | 0% / 0.42 | 75% | **80%** | 0.037 / 0.033 | 0.50 / 0.49 | 40 |
| Labour, $\pi = 0.5$ | $5 + 2\log w - 0.6(\log w)^2$ | 0% / 0.30 | 15% | **10%** | 0.110 / 0.051 | 0.40 / 0.34 | 40 |
| Labour, $\pi = 1$ (control) | $8w\,e^{-0.5w}$ | 60% / 0.21 | 75% | **75%** | 0.026 / 0.025 | 0.50 / 0.50 | 161 |
| Labour, $\pi = 1$ (control) | $5 + 0.5\log w - 0.6(\log w)^2$ | 10% / 0.37 | 20% | **20%** | 0.097 / 0.032 | 0.10 / 0.11 | 161 |

- **Demand curves are recovered.** With a cost shifter, the constant-elasticity and log-linear demand curves are recovered in every run, with close to the oracle's error (0.03 sd) and the right price elasticity; plain PySR never recovers them (its picks carry the simultaneity bias, errors 0.3–0.6 sd). The hyperbolic demand $6/(1 + p)$ is recovered in 75% of runs; the misses are near-duplicates such as $3.2p^{-0.73}$, with the elasticity still right.
- **Backward-bending labour supply exposes a limit.** With $\pi = 0.5$ only 7% of wages lie past the peak of the quadratic-in-logs law, and the law is recovered in 2 runs of 20: in 7 of the 9 runs where it was a candidate, a wrong formula such as $7.0 - 2.3/(w + 0.13)$ beat it (Theorem 2's separation channel). The selected formulas are closer to the truth than plain PySR's (0.11 against 0.30 sd) but twice as far as the oracle's (0.05). The hump law, whose peak sits inside the data, is recovered in 80% of runs with near-oracle error.
- **The control shows what identification needs.** With $\pi = 1$ and the quadratic's peak near the median wage, recovery rises only to 20%, and now every miss is a search failure: the 3-constant form was a candidate in just 20% of runs, and whenever it was, it was selected. The hump is recovered in 75% of runs, again equal to its coverage. So for these shapes the binding constraint is the search's coverage of 3-constant forms, not selection; supplying the quadratic as a template raises recovery to 90%, and an eight-fold search budget to 75% (§12.6).
- **What the identification diagnostic says.** Every demand run is "identified". The hump runs are "weakly identified" in every case at $\pi = 0.5$ and in 95% at $\pi = 1$, even where the form was recovered: candidates 0.3–0.9 sd away at $\pi = 0.5$ (0.3 sd at the median at $\pi = 1$) are not rejected, because a bump is a feature that the smoothing of $E[\cdot \mid Z]$ nearly erases. So the recovered hump is correct but not pinned down by the data, and the method says so. For the quadratic at $\pi = 0.5$, of the 18 wrong selections 11 are flagged as weakly identified and 7 pass as identified; none fails its own S test. At $\pi = 1$, 75% of the quadratic's runs are reported "identified" although the form is recovered in 20%: the diagnostic does not see a search failure. Building this environment also exposed a weakness of the S test, a formula that misfits 2% of the sample badly inflates its own robust weight and escapes rejection, which is now handled by winsorizing the residuals inside the weight (THEORY.md §3.2).

*The Engel and Angrist–Krueger runs below were made with the pooled candidates of the development experiments; §12.11 gives the selections with the candidates of the method (the plain front and the templates). The tests of the fixed forms are the same under both.*

**Engel curves (§8.3): the method reports shapes and tests, not a confident formula.** Blundell, Chen & Kristensen's FES 1995 sample (1,655 married couples; 628 without children, 1,027 with; `experiments/phase6_engel.py`; full output in [experiments/phase6/engel.md](experiments/phase6/engel.md)): budget share on log total expenditure, instrumented by the head's log earnings ($K = 9$–$12$ spline instruments; first-stage $F$ = 31–59). Candidates from plain PySR, distillation, the library path and the template library, pooled; selection by BIC + structure; then the identification report, and the S tests of the Working–Leser (linear in log expenditure) and quadratic forms with an AR interval for the quadratic term. The selection uses the pilot robust weight of §6.3. On synthetic FES-like data with a planted Working–Leser share `0.45 − 0.06 log x` the same pipeline does not return the planted line: it selects the near-duplicate `0.9934^((log x)^2) − 0.696`, which lies within 0.10 sd of the line, reports "identified", and does not reject the Working–Leser form (S = 13.1 against 19.7). Selected with the two-step statistic, the same candidates return the planted line (§12.7).

| Share | Selected, all couples | Shape | Verdict: all / no children / with children | Working–Leser rejected | Quadratic term's AR interval excludes 0 |
|---|---|---|---|---|---|
| food | `0.747^x` (share ∝ expenditure$^{-0.29}$) | decreasing | weak / weak / weak | no / no / no | no / no / no |
| catering | constant 0.080 | flat | weak / weak / weak | no / no / no | no / no / no |
| alcohol | `0.19 − 0.025 log x` (a template) | decreasing | weak / weak / weak | no / no / no | no / no / no |
| fuel | `(log x)^{-5.3}` | decreasing | weak / identified / weak | no / no / at the margin (18.4 vs 18.3) | no / no / at the margin ([0.000, 0.084]) |
| motor | `0.693^x`; within the confidence set: `0.015 / max(0.097, x − 5.87)` | decreasing | **rejected** / weak / **rejected** | **yes** / no / **yes** | **yes** / **yes** / **yes** |
| fares | constant 0.015; within the set: `0.0028 x` | flat | **rejected** / weak / weak | no / no / no | no / no / no |
| leisure | `0.00051 e^x` (share ∝ expenditure) | increasing | weak / weak / weak | no / no / no | no / no / no |

- **The known answers hold.** The food share is compatible with Working–Leser in all three samples: the linear-in-log-expenditure form is never rejected and the quadratic term's AR interval always contains zero. The motor share needs a quadratic term: its AR interval excludes zero in all three samples and the Working–Leser form is rejected in two, the case Banks, Blundell & Lewbel (1997) make for some goods. Fuel sits at the margin in the with-children sample. Leisure is a luxury (increasing), food and fuel necessities (decreasing); catering and fares are flat within the data's power.
- **One of the 21 cases is "identified"** (fuel, couples without children: 31 of the 32 other candidates pass the S test and none is more than 0.18 sd from the selected `(log x)^{-5.5}`); 17 are "weakly identified" and 3 "rejected". With 628–1,655 households and shares whose noise dwarfs their structural variation, 20–40 other candidates per weakly identified share pass the S test, up to 0.25–2.6 sd of the selected curve apart; the report lists them instead of claiming one formula. The selection itself fails its own S test three times (motor twice, fares once); the pick restricted to the confidence set is then reported, a kinked hyperbola for motor and a line through the origin for fares.
- **Plain PySR's own pick coincides with the IV selection** for food, motor and leisure in the full sample (`0.747^x`, `0.693^x`, `0.00051 e^x`; for fuel plain PySR picks `0.60^x`): on these data the conditional-mean and the structural shapes are close in the bulk of the sample, so the instrument's work shows in the tests and the set, not in the pick. The templates changed one pick (alcohol, all couples: the Working–Leser template replaced a quadratic in the level of log expenditure).
- Cost: 21 runs in about 23 minutes: 13 minutes of searches, 10 of selection and tests.

**Angrist–Krueger (1991) stress test (§8.3): the method returns no confident formula, as it should.** 329,509 men born 1930–39; log weekly wage demeaned within birth year; schooling instrumented by quarter of birth (`experiments/phase6_ak.py`; full output in [experiments/phase6/ak.md](experiments/phase6/ak.md)).
- *Replication.* With the 30 within-cohort quarter-of-birth contrasts (AK's Table V), the first-stage $F$ is 4.9 (Bound, Jaeger & Baker report 4.7–4.9), the OLS return 0.071 and the 2SLS return 0.089 (AK: 0.071 and 0.089). With the 3 overall contrasts, $F = 34$ and 2SLS gives 0.103.
- *Selection.* With the 30 instruments the method selects `log(0.075 (s + 1))`, a concave return profile (0.10 per year at 9 years of schooling, 0.07 at 13, 0.06 at 17), which is also plain PySR's own pick: the moments do not move the formula away from the conditional-mean shape. With the 3 instruments BIC alone selects `log(s) − 2.588`, and BIC + structure a constant, 0.00024: no formula in schooling at all.
- *The diagnostic: "weakly identified" with 30 instruments, "rejected" with 3.* With 30 instruments, 21 of the 27 other candidates are not rejected, the farthest 1.17 sd from the selected formula. With 3, the selected constant fails its own S test at the margin (9.6 against 9.5) and 16 of the 21 other candidates are not rejected, the farthest 4.71 sd away and the linear return of 0.103 among them. The identification-robust AR interval for the linear return is $[-0.01, 0.44]$ against the Wald interval $[0.06, 0.16]$ with 30 instruments, and $[-0.01, 0.26]$ against $[0.03, 0.18]$ with 3: 2–5 times wider, and including zero. With 3 instruments ($K = 4$) a formula with four constants can fit the moments exactly (Proposition 4); with 30, the compulsory-schooling variation is too small to tell shapes apart. A confident formula would have been wrong here; the method does not give one.
- The sieve-2SLS curve shows the NPIV instability the plan anticipated: with 3 instruments it moves by $-1.0$ log points between 8 and 12 years and by $+2.5$ between 12 and 16.

### 12.6 Search budget and templates

The cells where the base search of §12.1–12.5 rarely proposed the law (§11, "Before the paper"): D1 and D3 × the kink and saturation laws (seeds 0–11, paired with the Phase 4 runs) and the two quadratic labour-supply laws (seeds 0–19, paired with Phase 6); 88 runs, four arms each, 352 analyses. Arms: the **base** budget (40 iterations, 31 populations, size ≤ 15, from the saved fronts); base **+ templates** (`symiv.templates`: 11 textbook shapes with free constants, scored like any candidate); a **large** budget (200 iterations, 40 populations, size ≤ 25, two restarts pooled: about eight times the compute, 2–2.7 minutes per run instead of 6–19 seconds); and large + templates. Plain PySR and distillation only, plus the library path; the one-step front is left out so the arms compare. Selection by BIC + structure. Script `experiments/phase7_budget.py`; full tables with intervals and paired tests in [experiments/phase7/budget.md](experiments/phase7/budget.md).

**Coverage → recovery** (pooled candidates; coverage = some candidate has the true form):

| Cell | Law | Base | Base + templates | Large | Large + templates |
|---|---|---|---|---|---|
| D1 | $x - 0.8\max(x - 1.5, 0)$ | 0% → 0% | 100% → 8% | 8% → 0% | 100% → 8% |
| D1 | $3x/(1 + x)$ | 50% → 33% | 100% → **58%** | 42% → 17% | 100% → 42% |
| D3 | $x - 0.8\max(x - 1.5, 0)$ | 0% → 0% | 100% → 0% | 0% → 0% | 100% → 0% |
| D3 | $3x/(1 + x)$ | 25% → 0% | 100% → 25% | 42% → 33% | 100% → 25% |
| Labour, $\pi = 0.5$ | $5 + 2\log w - 0.6(\log w)^2$ | 45% → 10% | 100% → 10% | 90% → 20% | 100% → 20% |
| Labour, $\pi = 1$ | $5 + 0.5\log w - 0.6(\log w)^2$ | 20% → 20% | 100% → **90%** | 95% → 75% | 100% → 85% |
| **All 88 runs** | | 25% → 11% | 100% → **35%** | 55% → 28% | 100% → 34% |
| Recovery given coverage | | 45% | 35% | 52% | 34% |
| Candidates per run (median) | | 23–30 | 34–40 | 57–68 | 68–80 |
| Wrong formulas that outscore the truth, per run | | 2.1 | 2.5 | 3.8 | 4.2 |

Paired on the same data: large vs. base, coverage +33 / −7 runs ($p < 0.001$), recovery +20 / −5 ($p = 0.004$); base + templates vs. base, recovery +21 / −0 ($p < 0.001$); large + templates vs. large, +6 / −1 ($p = 0.125$); base + templates vs. large, +11 / −5 ($p = 0.21$).

1. **A larger search budget buys coverage and, without templates, recovery.** Eight times the compute raised coverage from 25% to 55% of runs, and found the three-constant quadratic labour law in 90–95% of runs instead of 20–45%. Recovery rose from 11% to 28% ($p = 0.004$), most of it in one cell: the quadratic labour law at $\pi = 1$, from 20% to 75% (+12 / −1, $p = 0.003$). The extra candidates also bring extra wrong formulas that outscore the truth, 3.8 per run instead of 2.1, and in the D1 saturation cell the large budget lost 3 runs the base budget had recovered and gained 1 (33% → 17%): the size of the candidate pool is a cost (Theorem 2's complexity channel), here smaller than the gain in coverage.
2. **Templates buy the same for free, and with them the larger budget adds nothing.** With the true form always a candidate, the quadratic labour law at $\pi = 1$ went from 20% to 90% ($p < 0.001$; the template or an equivalent rearrangement is the pick in 18 of 20 runs) and the saturation law in D1 from 33% to 58%. Base + templates is the best arm overall (35%), at the base cost; adding the large budget's candidates to the templates gives 34% (+4 / −5 runs).
3. **Where nothing helps, the limit is separation.** The kink law is recovered in one run of 24, and only with its template in the pool: a one-constant formula such as $x^{0.56}$ beats the three-constant kink under BIC + structure, because the moments barely distinguish them (the kink pays about 24 more in penalty and gains less than that in $J$); in D3, where only 6% of the regressor's mass lies past the kink, formulas such as $1.8x/\max(1.8, x)$ win, with an error of 0.13–0.14 sd. The quadratic labour law at $\pi = 0.5$ is found by the large budget in 90% of runs and selected in 20% (10% at the base budget): only 7% of wages lie past its peak (§12.5). The paper states both as limits: a threshold or a bend has to be inside the data and inside the instrument's reach.
4. **The method to present:** cheap generators (plain PySR and distillation at the base budget, and the library path) plus the template library, selection by BIC + structure, then the identification diagnostic. A larger free search is optional: without templates it raised recovery on the laws the base search rarely proposes, and with them it added nothing.

### 12.7 The selection statistic (Phase 8)

Which $J$ should enter the criterion of §6.3? Five versions were scored on identical candidates, with the same constants bound, penalties and recovery check, so that only the weight inside the statistic differs:

- **two-step**: Hansen's $J$ with a robust weight estimated from each candidate's own residuals (the statistic of §12.1–12.2);
- **common scale, true variance**: the 2SLS criterion divided by the true error variance (infeasible; a benchmark);
- **common scale, sieve variance**: the same divided by the residual variance of a sieve-2SLS fit (feasible; over the runs it is 1.02 times the true variance at the median, 0.57–2.26 from the 5th to the 95th percentile);
- **own scale**: the same divided by the candidate's own residual variance;
- **pilot robust weight**: one heteroskedasticity-robust weight from a pilot sieve-2SLS fit, shared by all candidates (the method's statistic, §6.3).

**Rescoring the saved fronts.** 1,050 saved runs of §12.3 with $n \le 10{,}000$, no new searches (`experiments/phase8_commonscale.py`; full tables, by cell and by candidate set, in [experiments/phase8/summary.md](experiments/phase8/summary.md)). Pooled candidates; recovery of the true form:

| Runs | Statistic | BIC | **BIC + structure** | Recovery given coverage | Wrong formulas that outscore the truth, per run | Median error of the pick |
|---|---|---|---|---|---|---|
| Balanced grid, 12 seeds per cell, $n \le 5000$ (456) | Two-step | 51% | 60% | 79% | 3.31 | 0.030 |
| | Common scale, true variance | 56% | 65% | 86% | 2.71 | 0.027 |
| | Common scale, sieve variance | 54% | 64% | 85% | 2.86 | 0.030 |
| | Own scale | 48% | 56% | 75% | 3.46 | 0.039 |
| | **Pilot robust weight** | 55% | **64%** | 85% | 3.04 | 0.031 |
| Strong instruments, D1–D4, all seeds (380) | Two-step | 56% | 68% | 86% | 1.98 | 0.025 |
| | Common scale, true variance | 57% | 69% | 87% | 1.78 | 0.024 |
| | Common scale, sieve variance | 57% | 69% | 87% | 1.91 | 0.024 |
| | Own scale | 53% | 65% | 82% | 2.07 | 0.026 |
| | **Pilot robust weight** | 57% | **68%** | 86% | 2.05 | 0.027 |
| Weak instrument, D5, all seeds (250) | Two-step | 0% | 0% | 1% | 12.30 | 1.000 |
| | Common scale, true variance | 9% | 17% | 41% | 10.11 | 0.527 |
| | Common scale, sieve variance | 9% | 16% | 39% | 10.06 | 0.518 |
| | Own scale | 0% | 0% | 1% | 13.06 | 1.000 |
| | **Pilot robust weight** | 9% | **18%** | 43% | 10.08 | 0.520 |
| $n$-scaling cells, D1 strong setting, all seeds (324) | Two-step | 72% | 85% | 85% | 0.60 | 0.022 |
| | Common scale, true variance | 77% | 94% | 94% | 0.39 | 0.021 |
| | Common scale, sieve variance | 77% | 94% | 94% | 0.38 | 0.021 |
| | Own scale | 72% | 89% | 89% | 0.56 | 0.022 |
| | **Pilot robust weight** | 74% | **89%** | 89% | 0.64 | 0.023 |

Paired on the same runs, BIC + structure, against the two-step statistic (runs won / lost, exact McNemar): pilot weight +34 / −14 on the balanced grid ($p = 0.006$), +12 / −11 in D1–D4 ($p = 1$), +44 / −0 in D5, +28 / −16 in the $n$-scaling cells ($p = 0.10$); common scale with the sieve variance +34 / −14, +10 / −5, +40 / −0 and +31 / −3; own scale −15 on the balanced grid (+15 / −30, $p = 0.04$). As a check of the computation, the pilot-weight column agrees with the selections of §12.3, computed separately from the same fronts, in 9,992 of 9,992 comparisons.

**Conditionally heteroskedastic errors.** The designs above have errors whose variance hardly depends on the instrument, where a common scalar scale is efficient. A new design makes it depend on it: D1 in the strong-endogeneity setting with the error multiplied by $\exp(hZ - h^2)$, so that the error variance at $Z = 1$ is $e^{4h}$ times that at $Z = -1$ (7.4 for $h = 0.5$, 55 for $h = 1$). Power and log laws, $n = 1000$ and 2000, 30 seeds: 360 new searches (plain PySR, distillation and the library path, pooled; `experiments/phase8_hetero.py`; by cell in [experiments/phase8/hetero.md](experiments/phase8/hetero.md)). Recovery with BIC + structure (BIC alone in parentheses), 120 runs per row:

| $h$ | Two-step | Common scale, true variance | Common scale, sieve variance | Own scale | **Pilot robust weight** |
|---|---|---|---|---|---|
| 0 | 80% (71%) | 92% (81%) | 92% (82%) | 87% (71%) | **85%** (74%) |
| 0.5 | 87% (83%) | 70% (57%) | 73% (62%) | 61% (42%) | **88%** (78%) |
| 1 | 89% (74%) | 41% (29%) | 43% (33%) | 28% (22%) | **82%** (78%) |

| $h$ | Wrong formulas that outscore the truth under BIC, per run: two-step / common scale, sieve / pilot | Median error of the pick: two-step / common scale, sieve / pilot |
|---|---|---|
| 0 | 0.53 / 0.27 / 0.62 | 0.031 / 0.027 / 0.030 |
| 0.5 | 0.49 / 1.18 / 0.62 | 0.029 / 0.036 / 0.032 |
| 1 | 0.54 / 4.17 / 1.15 | 0.012 / 0.197 / 0.020 |

Paired, BIC + structure: pilot weight against two-step, +26 / −26 over the 360 runs (+14 / −8 at $h = 0$, +7 / −5 at $h = 0.5$, +5 / −13 at $h = 1$, $p = 0.10$); pilot weight against the common scale with the sieve variance, +2 / −11 at $h = 0$ ($p = 0.02$), +19 / −1 at $h = 0.5$, +49 / −2 at $h = 1$.

1. **A weight estimated from each candidate's own residuals scores a badly fitting formula leniently.** Its weight matrix contains the misfit, so a wrong formula's $J$ is deflated. Where the instruments separate the law well this costs nothing (D1–D4: 68% with either robust weight); where they do not it decides the selection. Under the weak instrument the two-step statistic selects the true form in one run of 250, and in 47 of the 50 log-law runs its pick has one constant; the pilot weight selects the log form in 66% of those runs and the power form in 24%. For the power law at $n = 1000$ in the strong-endogeneity setting, recovery is 50% with the two-step statistic and 76% with the pilot weight (74% and 88% at $n = 2000$). The own-scale statistic has the same defect and is the worst of the five on the balanced grid.
2. **A common scalar scale is the best statistic under homoskedastic errors and fails under heteroskedastic ones.** It leads in the $n$-scaling cells (94% against 89% for the pilot weight and 85% for two-step) and at $h = 0$ (92% against 85% and 80%). With $h = 1$ it recovers 43% against 82–89% for the two robust weights, with four wrong formulas outscoring the truth per run and a median error of 0.20 sd. The true variance does no better than the sieve estimate, so the failure is the scalar weight's and not the estimate's.
3. **The pilot robust weight is the only version that fails in neither setting, and it is not uniformly best.** On the saved fronts it recovers as much as the two-step statistic where the instruments separate the law well and more where they do not, and under heteroskedasticity it stays close to it while the scalar scales collapse; at $h = 1$ it is behind (82% against 89%; 5 runs won, 13 lost, $p = 0.10$), and under homoskedastic errors it is behind the common scale (2 won, 11 lost at $h = 0$). Over the 360 heteroskedastic-design runs the two robust weights tie, 26 runs each.
4. **What the change of statistic cost.** Three results are worse under the pilot weight than under the two-step statistic, on the same candidates:
   - *The identification diagnostic.* With the two-step selection it flagged every weak-instrument run and 4% of the correct strong-instrument selections; with the pilot weight it flags 97% and 7% (§12.4). In the seven weak-instrument runs it does not flag, every candidate the data do not reject lies within $\tau$ of the selected formula.
   - *Large samples.* In the $n$-scaling cells at $n = 10{,}000$ the pilot weight with the structure term recovers the power law in 83% of runs and the log law in 92%, against 100% for the two-step and common-scale statistics, and at $n = 20{,}000$ and 50,000 a near-duplicate of the power law still wins in one run of twelve (§12.3).
   - *Synthetic Engel data.* The pipeline test of §12.5 returns a near-duplicate of the planted Working–Leser line, within 0.10 sd of it, and not the line, which the two-step statistic selected.
5. **The event behind the finite-sample bound is far from holding at these sample sizes.** Theorem 2 covers the pilot-weight statistic on the event that the estimated weight is sandwiched around its limit, $\lambda_-\Omega_*^{-1} \preceq \hat\Omega^{-1} \preceq \lambda_+\Omega_*^{-1}$, and the bound is useful only with constants near one (THEORY.md, the remark after Corollary 2.5). The tightest constants were computed for each of the 360 runs of the heteroskedastic design, with the data regenerated from the seeds and no search (`experiments/phase8_sandwich.py`; by cell in [experiments/phase8/sandwich.md](experiments/phase8/sandwich.md)): $\hat\Omega$ from the run's own pilot residuals, $\Omega_*$ from a sample of $10^6$ draws with the sieve of the run's dimension, and a fixed bounded spline basis with population knots in place of the code's sample knots. Median of $\lambda_-$ / median of $\lambda_+$ / median of the ratio $\lambda_+ / \lambda_-$, 120 runs per row:

   | $h$ | Second moment of the instruments, no residuals (the sandwich of Corollary 2.5) | Robust weight computed from the true errors | **Pilot weight against its limit** |
   |---|---|---|---|
   | 0 | 0.78 / 1.85 / 2.4 | 0.73 / 2.62 / 3.7 | **0.63 / 5.34 / 9.7** |
   | 0.5 | 0.78 / 1.85 / 2.4 | 0.71 / 3.19 / 4.7 | **0.27 / 6.21 / 25.1** |
   | 1 | 0.78 / 1.85 / 2.4 | 0.73 / 3.42 / 5.5 | **0.12 / 13.90 / 161.0** |

   In no run do both constants of the pilot weight lie between 2/3 and 3/2. The common cause is that spline instruments have boundary columns that few observations populate, so a $K \times K$ weighted second-moment matrix has poorly determined directions at $n = 1000$ and 2000; the pilot's residuals add to it, and for the power law the limit $\Omega_*$ is itself not the efficient weight. At these sample sizes the bound therefore certifies nothing for the pilot weight, the two channels of Theorem 2 (§7) are a qualitative reading of the failures, and the result that applies to the experiments is consistency, which needs only that the eigenvalues of $\hat\Omega$ stay bounded and bounded away from zero.
6. **Limits.** The pilot is one choice, a sieve-2SLS curve whose number of terms is chosen by cross-validation on the moment criterion; other pilots were not tried. The heteroskedastic design is one design with two laws and two sample sizes. The experiments of §12.1 and §12.2 use the two-step statistic with BIC and no structure term; §12.10 runs them again under both rules. For what the theory covers, see §7 and THEORY.md (Remark 5 to Theorem 1; the remark after Corollary 2.5): consistency holds for the pilot weight when the eigenvalues of the weight stay bounded and bounded away from zero, which follows from a fixed-dimension convergence of the sieve fit that is not verified, and the finite-sample bound holds for it only on an event whose probability is not bounded and which, by the measurement of point 5, is far from holding with constants near one at $n = 1000$ and 2000.

### 12.8 The method as presented: main grid, instrument strength, held-out laws and designs (Phase 9)

In this section and in §12.9 and §12.10, "the method" is the four-source pool, the candidate set with which the method was developed; §12.11 fixes the method as the plain front with the templates and calls this set "the pool". The recovery rates below use the corrected count of constants of §8.1, which changes the rows of $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ only.

The method of §12.6 (plain and distilled PySR, the library path and the eleven templates; pilot-weight $J$, BIC and the structure term with $w = 0.5$; the diagnostic with $\tau = 0.2$) on 1,560 runs at $n = 2000$ (`experiments/phase9.py`; every table, with Wilson intervals, in [experiments/phase9/summary.md](experiments/phase9/summary.md)). Three parts: the 24 cells of the breadth grid with at least 30 seeds each (the 630 saved runs of §12.3 and 270 new searches); D1 with $\pi \in \{0.2, 0.3, 0.5\}$ for the log and power laws (180 runs); and the four held-out laws and two held-out designs of §8.1 (480 runs), which were committed before any run on them. Each run is scored with the same fitted candidates under three candidate sets: without the templates, with them (the method), and with only the templates that cannot represent the run's law. The one-step IV front is not used, so rates differ slightly from §12.3.

**Main grid** (form recovery of the method; in parentheses, without the templates, where it differs; 30 runs per cell, 50 in the D1 and D3 cells of the log and power laws and in D5):

| Law | D1 | D2 | D3 | D4 | D5 (weak) |
|---|---|---|---|---|---|
| $1 + 2\log x$ | 98% | 97% | 90% | 97% | 68% |
| $2x^{0.7}$ | 98% | 100% | 62% (60%) | 97% | 32% (36%) |
| $x - 0.8\max(x - 1.5, 0)$ | 7% (0%) | 10% (0%) | 0% | 0% | 0% |
| $3x/(1 + x)$ | 53% (13%) | 73% (20%) | 27% (10%) | 0% | 0% |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 87% | 97% | – | 73% | 0% |

- Paired on the 650 strong-instrument runs, the templates raise recovery from 58% to 64% (39 runs gained, none lost; exact McNemar $p < 0.001$): 33 of the gains are the saturation law (38% against 11%) and 5 the kink law. For the log and power laws the gain is one run in 320.
- With the law's own template left out, the other templates neither gain nor lose a run in 560 runs. In the 250 weak-instrument runs the templates lose two runs.
- Two 12-seed figures of §12.3 move with 30 seeds: the two-regressor law is recovered in 87% of runs in D1 and 73% in D4.

**Instrument strength** (D1; 30 runs per cell, 50 at $\pi = 0.1$ and $\pi = 1$):

| $\pi$ | First-stage $F$ (median) | Recovery: log | Recovery: power | Median error: log / power | Reported "identified" | Right form when "identified" |
|---|---|---|---|---|---|---|
| 0.1 | 2.6 | 68% | 32% | 0.18 / 0.25 | 0 of 100 | – |
| 0.2 | 7.1 | 70% | 30% | 0.07 / 0.21 | 0 of 60 | – |
| 0.3 | 15 | 80% | 50% | 0.05 / 0.14 | 1 of 60 | 0 of 1 |
| 0.5 | 40 | 93% | 80% | 0.03 / 0.04 | 29 of 60 | 25 of 29 |
| 1 | 162 | 98% | 98% | 0.02 / 0.01 | 97 of 100 | 95 of 97 |

Recovery rises steadily with the strength of the instrument, with no threshold. The diagnostic is conservative: of the 147 runs with $\pi$ between 0.2 and 0.5 that it reports as weakly identified, 94 (64%) have the true form.

**Held-out laws and designs** (share of runs in which some candidate has the true form → recovery; median error of the selected formula in sd of $f_0$; 30 runs per cell):

| Law | D1 | D7 (held out) | D8 (held out) |
|---|---|---|---|
| $1 + 2\log x$ | 100% → 98%; 0.015 | 100% → 100%; 0.014 | 100% → 100%; 0.017 |
| $2x^{0.7}$ | 100% → 98%; 0.013 | 100% → 100%; 0.014 | 100% → 83%; 0.003 |
| $3 - 1.2/x$ (held out) | 100% → 97%; 0.006 | 100% → 100%; 0.005 | 100% → 100%; 0.018 |
| $1 + 2x^{0.4}$ (held out) | 100% → 27%; 0.11 | 97% → 7%; 0.19 | 90% → 80%; 0.02 |
| $2\log(1 + 1.5x)$ (held out) | 63% → 3%; 0.07 | 17% → 0%; 0.09 | 77% → 40%; 0.08 |
| $3(1 - e^{-0.8x})$ (held out) | 27% → 0%; 0.12 | 3% → 0%; 0.34 | 17% → 0%; 0.16 |

- **The settings were not fitted to the designs.** The log and power laws are recovered in 115 of 120 runs (96%) on the held-out designs, against 98 of 100 on D1.
- **The recovery rates do not describe laws in general.** Of the four held-out laws one is recovered in 89 of 90 runs, one in 34 of 90, one in 13 of 90 (12 of them in D8) and one in none (136 of 360 overall, 38%). For $2\log(1 + 1.5x)$ and $3(1 - e^{-0.8x})$ some candidate has the form in 47 and 14 of their 90 runs, it is selected in 13 and in none, and the selected formula otherwise approximates the law (for example $\log((x + 1.07)^{2.42})$, $2.85 - 2.96e^{-x}$). For $1 + 2x^{0.4}$ the form is a candidate in 96% of runs and loses in D1 and D7 to a power law without the intercept, which has one constant fewer: weak separation, as for the kink law.
- One of the 30 recoveries of $3 - 1.2/x$ in D7 is $-1.2/x$ without the intercept: a draw of $x$ near zero dominates the variance of $f_0$ in that sample, and the recovery check, whose tolerance is relative to that variance, passes it.

**What the verdict says about the formula** ("close" is a wrong form within 0.1 sd of $f_0$):

| Runs | Verdict | Runs | Right form | Wrong, close | Wrong, far | Median error | 90th percentile |
|---|---|---|---|---|---|---|---|
| Main grid, D1–D4 (650) | identified | 451 | 76% | 15% | 9% | 0.02 | 0.09 |
| | weakly identified | 174 | 41% | 2% | 57% | 0.15 | 0.29 |
| | rejected | 25 | 16% | 32% | 52% | 0.10 | 0.30 |
| Main grid, D5 (250) | weakly identified | 212 | 24% | 0% | 76% | 0.50 | 0.63 |
| | rejected | 38 | 0% | 0% | 100% | 0.61 | 0.64 |
| Held out (480) | identified | 287 | 79% | 7% | 13% | 0.02 | 0.12 |
| | weakly identified | 173 | 10% | 29% | 61% | 0.13 | 0.35 |
| | rejected | 20 | 30% | 40% | 30% | 0.07 | 0.15 |
| All (1,560) | identified | 768 | 78% | 12% | 11% | 0.02 | 0.11 |
| | weakly identified | 706 | 33% | 8% | 59% | 0.17 | 0.58 |
| | rejected | 86 | 14% | 19% | 67% | 0.29 | 0.63 |

- **"Identified" is a statement about the function more than about the form.** The formula has the true form in 597 of 768 such runs (78%; 95% interval 75–81%), and 90% of them are within 0.11 sd of $f_0$. By law the share with the true form is 96–99% for the log law and $3 - 1.2/x$, 86–89% for the power and two-regressor laws, 49% for $1 + 2x^{0.4}$, 26% for the saturation law, 6% for the kink law (3 of 52) and 24% for $2\log(1 + 1.5x)$ (8 of 34). Of the 173 runs in which no candidate had the true form, 15 (9%) were reported as identified.
- No weak-instrument run is reported as identified (0 of 250), and the confidence set contains the true form in 1,370 of the 1,387 runs in which it is a candidate (98.8%).
- **The report by the outcome of the run.** Under strong instruments (main grid D1–D4 and held-out cells), when the true form is a candidate and another formula is selected (336 runs), the true form is in the confidence set in 331 and the run is flagged in 55%; of the 106 such main-grid runs that are not flagged, 98 have a selected formula within 0.2 sd of the law. When no candidate has the true form (123 held-out runs), 89% are flagged. Along the ladder of instrument strengths ($\pi$ = 0.2–0.5), 79% of the runs whose form is right are flagged. Under the discrete instrument, 82 of 150 runs are weakly identified at a first-stage $F$ of about 640.
- **False alarms are more frequent with the templates.** Among the strong-instrument runs whose selection is right, 18% are flagged (75 of 419), against 7% in §12.4. On the 256 runs common to both analyses the rate rises from 7% to 10%; the rest is composition: 39 of the 46 recoveries of the saturation law are reported as weakly identified, and 22 of the 29 recoveries of the power law under the discrete instrument. For the log, power and two-regressor laws in D1–D3 the rate is 10 of 288 (3%).

**Not done.** One sample size; three intermediate instrument strengths on one design and two laws; four held-out laws and two held-out designs. A real application with a strong instrument is in §12.9.

### 12.9 Two applications with clustered tests (Phase 10)

Both applications use the method of §12.8 (plain and distilled PySR, the library path and the templates; pilot-weight $J$, BIC and the structure term; the identification report); §12.11 gives the selections with the plain front and the templates alone. Their observations are not independent, so the moment variance is the cluster-robust one in the pilot weight, the two-step weight, the S statistic and the Wald standard errors (`symiv.criteria.clustered`). Full tables: [`experiments/phase10/enigh.md`](experiments/phase10/enigh.md), [`enigh_holdout.md`](experiments/phase10/enigh_holdout.md), [`summary.md`](experiments/phase10/summary.md).

**Engel curves on ENIGH 2022 (§8.3).** 32,007 nuclear households with a head aged 25–55 and wage income (14,439 without members under 18, 17,568 with), a sample fixed before any run; share of a category in quarterly monetary expenditure on log expenditure $x$ (hundreds of pesos), instrumented by log household wages; $K = 24$–$32$ spline instruments, first-stage $F$ 342–579; clustered by primary sampling unit (9,003). Survey weights are not used.

| Share | Selected, all households | Zeros | Verdict: all / no minors / with minors | Working–Leser rejected | Quadratic rejected |
|---|---|---|---|---|---|
| food at home | $-0.765 + 6.49/\max(4.95, x)$ | 0% | **identified** / weak / weak | yes / no / yes | yes / no / yes |
| food away | $-0.166 + 0.0376x$ | 55% | **identified** / **identified** / rejected | no / no / yes | no / no / yes |
| clothing | $x\max(0.0069, 0.350^x)$ | 20% | rejected / **identified** / rejected | yes / no / yes | yes / no / yes |
| energy | $0.167 - 0.033(\log x)^2 - 4.34e^{-x}$ | 4% | **identified** / weak / weak | yes / no / yes | yes / no / yes |
| public transport | $0.0024/\max(0.045, x - 6.25)$ | 51% | rejected / rejected / weak | yes / yes / yes | yes / yes / yes |
| vehicle fuel | $\min(0.134, 0.000062e^{1.24x}) - 0.013$ | 39% | rejected / rejected / rejected | yes / yes / yes | yes / yes / yes |
| communications | $-1.66 + 1.88\log x - 0.515(\log x)^2$ | 6% | rejected / weak / **identified** | yes / yes / yes | yes / no / yes |
| leisure | $\max(0.0082, 0.092\log x - 0.149)$ | 59% | rejected / rejected / rejected | yes / yes / yes | yes / no / yes |

- **Verdicts:** 6 identified, 6 weakly identified, 12 rejected, of 24 runs (on the FES extract of §12.5: 1, 17 and 3 of 21). The Working–Leser form is rejected in 19 runs and the quadratic in 17.
- **Food at home: a formula that is neither textbook form.** In the full sample the selection is $-0.765 + 6.49/\max(4.95, x)$: flat at 0.54 for the 7% of households below about 14,200 pesos a quarter, then falling with log expenditure at a decreasing rate (slope −0.25 at the 10th percentile, −0.19 at the median, −0.15 at the 90th). It passes its S test (30.1 against 46.2); Working–Leser (70.5) and the quadratic (54.2) are rejected; 4 of the 33 other candidates pass, none farther than 0.11 sd; the AR intervals of the three constants are bounded ([−0.85, −0.70], [6.1, 7.0], [4.6, 5.2]). It came from the distilled sieve curve. The subsamples give the same shape with other formulas, $\max(0.12,\ 1.52 - 0.198\max(4.93, x))$ with minors and $2.10 - \log\max(4.53, x)$ without, both weakly identified because the AR interval of the kink is unbounded below.
- **Food away from home:** the selection is the Working–Leser line, not rejected and reported as identified in the full sample and without minors.
- **Half of the runs are rejected.** For vehicle fuel (all three samples), communications in the full sample and food away with minors, no candidate satisfies the moment conditions; elsewhere the selection fails and a few longer formulas pass. Shares on which 39–59% of households spend nothing are a mixture of participation and amount, for which one function of log expenditure with an additive error need not exist; zeros are not the whole explanation (food away, 55% zeros, is fitted by a line; communications, 6%, by no candidate in the full sample).

**Hold-out check.** The sampling units are split at random in two halves (16,022 and 15,985 households). The method, search included, is run on the first; each formula, constants fixed, is tested on the second by the AR statistic of its moments ($K = 25$, critical value 37.7; the test ignores the estimation error of the constants and so rejects somewhat too often).

| Share | Selected on the first half | Verdict there | AR on the second half: selected | Working–Leser | Quadratic |
|---|---|---|---|---|---|
| food at home | $1.779^x\exp(-1.289^x)$ | identified | **31.8** | 51.0 | 46.4 |
| food away | $-0.314 + 0.209\log x$ | identified | 49.1 | 46.1 | 51.1 |
| clothing | $0.0068x$ | weak | 66.4 | 66.6 | 67.1 |
| energy | $\max(5.87, x)^{-1.69}$ | rejected | **33.6** | 57.0 | **31.9** |
| public transport | a five-constant formula | weak | 38.5 | 91.6 | 56.8 |
| vehicle fuel | $\max(0.0067,\ 0.585 - \max(2.97, x - 3.81)/x)$ | identified | 70.1 | 119.4 | 95.7 |
| communications | $-1.70 + 1.92\log x - 0.527(\log x)^2$ | identified | **33.5** | 204.5 | 41.9 |
| leisure | $0.00021/(e^{-0.69x} - 0.0018)$ | rejected | 38.6 | 45.6 | 39.7 |

Bold: not rejected at 5%.

- **Food at home holds out of sample as a function, not as a form.** The first half selects a different formula, which passes on the second half where both textbook forms are rejected. It differs from the full-sample formula by 0.09 sd of the curve between the 1st and 99th percentiles of expenditure, but has no flat segment, and its slope is −0.17, −0.19 and −0.17 at the 10th, 50th and 90th percentiles. The two samples agree on the function and on the rejection of the two textbook forms; the kink and the monotone flattening are features of one formula among those the data accept.
- **The check is mixed elsewhere.** The selected formula passes for 3 shares of 8, is rejected at the margin for 2 (public transport, leisure) and clearly for 3 (clothing, vehicle fuel, food away). Of the 4 formulas reported as identified on the first half, 2 pass on the second (food at home, communications) and 2 fail (food away, vehicle fuel): "identified" on 16,000 households is not a guarantee out of sample.

**The shape of demand for orange juice (§8.3).** Dominick's, 83 stores, 121 weeks, 11 products, 9,649 store-weeks each; log units sold = $f_0$(price) + store effect + controls + $u$; instruments: the constant and a spline basis of log wholesale cost, residualized on the store dummies and the controls ($K = 6$); two sets of controls (feature and deal; these and the other products' log prices); clustered by week.

- **The instrument varies by week.** 82–98% of the variance of the residualized log cost is common to all stores in a week (68–93% with the other prices as controls). The first-stage $F$ of the log-log specification is 646–7,138 clustered by store and 7–151 clustered by week.
- **Without clustering every form is rejected.** With the store-weeks treated as independent, the constant-elasticity and semi-log forms are rejected for 11 of 11 products and the selected form for 10 (median S 140–159 against 12.6); with the other prices as controls, for 9, 9 and 10 of 11.
- **With clustering nothing is identified.** All 22 runs are weakly identified. The constant-elasticity form is rejected for 1 product in one specification, the semi-log form for none; 9 to 42 other candidates pass each test; in 6 runs the selection is a constant, a demand that does not depend on the price, which the moments do not reject.
- The 2SLS elasticities of the log-log specification are −0.8 to −2.4 (feature and deal controls). The level of the elasticity is estimated; its variation with the price, in 121 weeks of cost variation, is not.

**Not done.** Survey weights; other instruments for expenditure; a model of the shares with zeros; a hold-out check with several splits. The comparison across numbers of instruments and household sizes for food at home, and the selections with the candidates of the method, are in §12.11. The orange-juice application delivers no formula; an application with a strong instrument for a price is still missing.

### 12.10 Checks after an independent read (Phase 11)

None of these analyses changes the method or its settings. Full tables: [`experiments/phase11/checks.md`](experiments/phase11/checks.md), [`arms.md`](experiments/phase11/arms.md), [`calibrated.md`](experiments/phase11/calibrated.md), [`rerun.md`](experiments/phase11/rerun.md), [`oj.md`](experiments/phase11/oj.md).

**Checks of the tests and of the selection in the applications (§12.9), on the saved searches.**

- **Critical value.** The S test compares an infimum over the $p$ constants of a form with the $\chi^2_K$ critical value, which is conservative when the constants are identified. With $\chi^2_{K-p}$ no decision changes in the 72 ENIGH tests (24 runs × the selected formula and the two textbook forms); 5 of the 66 orange-juice tests change, all to rejection (in the second run of that application, below, 1 of 66 is rejected with $\chi^2_K$ and 6 with $\chi^2_{K-p}$).
- **Hold-out statistic.** With the estimation error of the first-half constants in its variance ($\Omega_B + G_B V_A G_B'$), the selected formula passes on the second half for 5 of the 8 shares (food at home 31.0, energy 30.9, communications 32.9, public transport 32.6, leisure 30.6; critical value 37.7) and is rejected for clothing (64.1), vehicle fuel (56.4) and food away from home (42.5). Without the correction it passes for 3: public transport (38.5) and leisure (38.6) are then rejected at the margin. For food at home the Working–Leser form (50.4) and the quadratic (45.2) are rejected on the second half with or without it.
- **Penalty.** With the logarithm of the number of sampling units in the BIC term in place of $\ln n$, the selection is unchanged in 23 of the 24 ENIGH runs. The one that changes is food at home in the full sample: the criterion then prefers the same formula with a floor, `max(0.081, −0.80 + 6.72/max(5.02, x))`, whose floor has an Anderson–Rubin interval unbounded below, so its verdict is "weakly identified" and the full-sample count of §12.9 becomes five identified, seven weakly identified and twelve rejected. The function, the rejection of the two textbook forms and the confidence set are unchanged. For orange juice the fronts of §12.9 were not saved, and on the candidates that were kept the selection changes in at least 2 of the 22 runs with the logarithm of the number of weeks. The exact count comes from a second run of the 22 searches with every candidate saved (`experiments/phase11_oj.py`): the searches are stochastic, and the second run selects the same form as the first in 18 of 22 runs and reports weak identification in all 22, as the first did; with the logarithm of the number of weeks (4.80 in place of 9.17) the selection changes in 3 of the 22 runs, twice to the semi-log line and once to a hyperbola, each with one constant more, and no verdict changes.
- **Optimizer.** For food at home in the full sample the S statistics of the selected formula (30.121), the Working–Leser form (70.504) and the quadratic (54.193) are the same to three decimals with 1, 3, 16 and 64 starts; of the 12 candidates rejected with S up to 1.25 times the critical value, none enters the confidence set with 16 or 64 starts.

**Candidate sets under the rule of the method.** The 1,560 saved searches of §12.8, each candidate refitted once and scored with the run's pilot weight, the selection made among subsets of the candidates. The set of the method reproduces §12.8 in 1,560 of 1,560 runs.

| Runs | The method (four sources) | Templates only | Plain search + templates | All but the templates | Distilled search + templates |
|---|---|---|---|---|---|
| Main grid, D1–D4, all laws (650) | 419 (64%) | – | 479 (74%) | 380 (58%) | 420 (65%) |
| Main grid, D1–D4, one-regressor laws (560) | 342 (61%) | 417 (74%) | 396 (71%) | 303 (54%) | 353 (63%) |
| Main grid, D5, one-regressor laws (200) | 50 (25%) | 91 (46%) | 78 (39%) | 52 (26%) | 53 (26%) |
| Instrument strengths π = 0.2–0.5 (180) | 121 (67%) | 164 (91%) | 151 (84%) | 123 (68%) | 125 (69%) |
| Held-out cells, all (480) | 251 (52%) | 121 (25%) | 258 (54%) | 254 (53%) | 245 (51%) |
| Held-out laws only (360) | 136 (38%) | 1 (0%) | 141 (39%) | 139 (39%) | 129 (36%) |
| All runs (1,560; templates only: 1,420) | 841 (54%) | 793 (56%) | 966 (62%) | 809 (52%) | 843 (54%) |

1. *On the laws that are on the menu, the menu alone does better than the method*: 417 against 342 of 560 on the main grid with strong instruments (76 runs gained, 1 lost), 91 against 50 of 200 under the weak instrument, 164 against 121 of 180 across instrument strengths. The searched candidates cost recovery there.
2. *Off the menu the menu alone fails*: 1 of 360 runs on the held-out laws against 136 for the method, and its pick is rejected by the run's own S test in 90% of the runs of the law $3 - 1.2/x$ and 51% of those of $1 + 2x^{0.4}$, but only 7% and 4% for the other two held-out laws.
3. *The plain search with the templates does better than the four sources pooled*: 966 against 841 of 1,560 runs (143 gained, 18 lost; exact McNemar $p < 10^{-24}$). The instrument is then not used to generate candidates, only to refit, select and test them.
4. The method of §12.8 is not replaced by the better set: the comparison was made on the runs of the evaluation, so the rates of a method chosen by it would be optimistic, and it needs runs of its own. Those runs are the confirmatory evaluation of §12.11, where the difference between the two sets over all runs is not confirmed and the differences on and off the menu are.
5. *A menu with a specification test in place of the criterion does no better.* The route without a formula search: the 11 templates, each fitted and tested by the $J$ test on the sieve instruments (pilot-weight $J$ against $\chi^2_{K-p}$ at 5%), the simplest form not rejected kept. On the one-regressor runs:

| Runs | The method | Templates, criterion | Templates, test: simplest not rejected | Every template rejected |
|---|---|---|---|---|
| Main grid, D1–D4 (560) | 342 (61%) | 417 (74%) | 353 (63%) | 26 (5%) |
| Main grid, D5 (200) | 50 (25%) | 91 (46%) | 76 (38%) | 24 (12%) |
| Instrument strengths π = 0.2–0.5 (180) | 121 (67%) | 164 (91%) | 153 (85%) | 4 (2%) |
| Held-out laws (360) | 136 (38%) | 1 (0%) | 1 (0%) | 162 (45%) |
| All one-regressor runs (1,420) | 764 (54%) | 793 (56%) | 700 (49%) | 218 (15%) |

   Against the method over the 1,420 runs it gains 132 and loses 196 (exact McNemar $p < 0.001$). It keeps the simplest form that passes, so it loses the saturation law (30 of 120 against 73 with the criterion), and the test rejects the true form in 8% of the strong-instrument runs and 24% of the weak-instrument ones. On the held-out laws it reports that the menu has failed, by rejecting every form, in 45% of runs, and returns a wrong form that passed in the rest. Keeping the form with the highest p-value does worse (543 of 1,420), and the same test rule on the method's own candidates does worse than the criterion (718 against 764; 42 gained, 88 lost). The test is the one of the method's own framework; a kernel-based specification test was not run.

**A simulation calibrated to the ENIGH food-at-home sample.** Three laws are planted in turn, each with its constants fitted to the data: the Working–Leser line (WL), the quadratic (Q), and the formula selected in §12.9 with its kink (K). The residuals of the planted law are recentred so that its moment conditions hold exactly in the sample; a replication draws the 9,003 sampling units with replacement, keeps the regressor, the instrument and the recentred residual of each household, and sets the outcome to the planted law plus the residual. Rejection rates of the clustered S test at the 5% level, 500 replications per planted law ($\chi^2_K$ critical value; with $\chi^2_{K-p}$ in parentheses):

| Planted law | Rejects WL | Rejects Q | Rejects K |
|---|---|---|---|
| WL | 3.4% (7.6%) | 2.8% (7.2%) | 98.8% (99.4%) |
| Q | 90.0% (93.8%) | 2.8% (6.4%) | 20.6% (32.4%) |
| K | 91.0% (94.4%) | 49.0% (61.8%) | 3.2% (6.2%) |

- **Size and power.** A true form is rejected in 2.8–3.4% of replications. The line is rejected in 90–91% when another law is true; between the quadratic and the kink formula the power is 49% one way and 21% the other.
- **The application's statistics.** The pattern of §12.9 (both textbook forms rejected, the kink formula not) occurs in 229 of 500 replications when the kink formula is true, in 1 of 500 when the quadratic is and in none when the line is.
- **The whole method, 20 replications per planted law.** With the line planted, all 20 runs are reported as identified and 17 select the line. With the quadratic planted, all 20 are reported as identified and all 20 select the one-constant formula $c - \log x$ ($c \approx 2.11$), which is 0.03 sd from the quadratic; on the survey itself that formula is rejected. With the kink formula planted, 1 run selects the planted form and 4 more a formula with a kink; 13 select $c - \log x$, 0.24 sd from the truth, which the S test rejects in 7 of them; 12 of the 20 runs are reported as identified, and in 8 of those 12 the selected formula has no kink.
- **Reading.** The rejection of the two textbook forms in §12.9 is reliable at this sample. The verdict "identified" is not a statement about the form: in a population built from the survey with the kink formula as the truth it was attached to a formula without a kink in 8 runs of 20.

**The first two experiments run again with saved fronts.** The units of §12.1 and §12.2 (same seeds and data; the searches are not seeded, so the fronts are new) with every front saved and every candidate list selected under the rule those experiments were run with (two-step $J$, BIC; the old rule) and under the rule of §12.3–§12.9 (pilot-weight $J$, BIC and the structure term; the rule of the method). Full tables: [`rerun.md`](experiments/phase11/rerun.md).

| Candidates (form recovered, all cells and both laws) | Runs | Old rule | Final rule |
|---|---|---|---|
| Front of the search on the moment criterion (one-step) | 300 | 260 (87%) | 291 (97%) |
| Front of the plain search, scored by the moments | 300 | 292 (97%) | 293 (98%) |
| Distilled from sieve 2SLS | 300 | 275 (92%) | 288 (96%) |
| Distilled from kernel IV | 300 | 179 (60%) | 187 (62%) |
| Distilled from DeepIV | 120 | 110 (92%) | 109 (91%) |

- **Distillation against the search on the moments.** Under the old rule the distilled sieve candidates recover the form more often than the one-step search, as in §12.2: 26 runs recovered only by distillation and 11 only by the one-step search (exact McNemar $p = 0.02$). Under the rule of the method the difference is gone: 4 and 7 ($p = 0.55$).
- **What changed is the selection.** On the same one-step fronts the rule of the method gains 34 runs and loses 3. The one-step front contains the true form in 298 of 300 runs and the plain front in all 300.
- **The penalty matters less under the rule of the method.** On the D1 cells of §12.1 the one-step search recovers 68–94% with BIC, 56–72% with HQIC and 32–42% with AIC under the old rule, and 92–98%, 92–94% and 84–88% under the rule of the method.
- **The searches alone move the counts.** Under the old rule the first run (§12.1, §12.2) recovered the form with the one-step search in 249 of 300 units and the second in 260, with 39 seeds differing; with the distilled sieve candidates 274 and 275, with 19 differing.
- **Reading.** Under the rule of the method the cheap generators recover the law as often as the search on the moment criterion, not more often, at a fraction of its cost: a median of 21 s per plain search and 24 s per distilled search against 183 s per one-step search in the second run, on a machine shared with other jobs. The statement of §12.2 that distillation does better holds under the rule of that section only.

**Not done.** A baseline of nonparametric IV followed by a specification test; a finite-sample bound for the pilot-weight statistic; survey stratification in the calibrated simulation, which also has only 20 full runs per law.

### 12.11 A confirmatory evaluation, and the candidate set of the method (Phase 12)

Every setting of the method was chosen on the designs and laws of §12.1–§12.10, and the comparison of candidate sets in §12.10 was made on the runs the method had been evaluated on. This section is the test: an evaluation whose script, with the runs, the laws, the candidate sets, the outcomes and the comparisons, was committed before its first search (`experiments/phase12.py`); the script of its tables (`phase12_report.py`), the rule that names the method ([`experiments/phase12/DECISION.md`](experiments/phase12/DECISION.md)) and the script of the inference experiment (`phase12_inference.py`) were committed while the searches ran, before any result had been read. Full tables: [`summary.md`](experiments/phase12/summary.md), [`inference.md`](experiments/phase12/inference.md), [`oracle.md`](experiments/phase12/oracle.md), [`enigh_bases.md`](experiments/phase12/enigh_bases.md), [`apps.md`](experiments/phase12/apps.md), [`ak_method.md`](experiments/phase12/ak_method.md). The files of this section print the verdicts of the report as "concordant", "discordant" and "rejected", the names the paper uses for "identified", "weakly identified" and "rejected" (§6.4).

**What was fixed.**

- *The selection rule* is unchanged: refit by GMM with the pilot robust weight, $J$ + BIC + the structure term with $w = 0.5$, ties broken by constants and then nodes (§6.3).
- *Six candidate sets*, compared on every run: (c) the plain front with the templates, declared the primary method; (a) the four sources pooled, the method of §12.8; (b) the templates alone, a menu of eleven forms scored by the criterion, with no search; (f) the library path with the templates, also without a search; (e) the distilled front with the templates; (p) the plain front alone. A seventh procedure replaces the criterion by a specification test: among the templates, the simplest that the $J$ test does not reject at 5%.
- *The runs:* 748 at $n = 2000$, on seeds from 100 (no earlier experiment used a seed above 49). **Laws on the menu:** the five laws of the main grid (§8.1) in D1, D2, D3 and the weak-instrument design D5, 20 seeds per cell (the two-regressor law, which has no template, not in D3): 380 runs. **Held-out laws:** the four held-out laws of §8.1 in D1, 20 seeds: 80 runs. **Random laws:** twelve laws drawn at random from the grammar of the search (§8.1), in D1 and in the new design D9, 12 seeds: 288 runs.
- *The outcomes.* Primary: recovery of the form (§8.1, with the constants of the law counted on its tree). Secondary, which do not depend on counting constants: the exact form with any number of constants; the error of the selected function, RMS$(\hat f - f_0)$ in sd of $f_0$, in the sample and on a grid from the 99th percentile of $X$ to three times it, next to the error of the sieve-2SLS curve of the same run; what the report says against what is true.
- *The expectations:* that (c) recovers at least as often as (a); that on the laws of the menu (b) recovers at least as often as (c); that off the menu (c) recovers more often than (b) and (f). Comparisons are paired over runs, with exact two-sided tests on the discordant pairs.
- *The rule that names the method:* it is (c) unless (a) recovers the form in more of the one-regressor runs and the paired test has $p < 0.05$, in which case it remains (a); the same, separately, for the two-regressor law, where (c) is the plain front and (a) the plain front with the distilled front. If the method changes, the applications are selected again with its candidates and both selections are reported.

**Recovery of the form** (748 runs analysed, no errors; 95% Wilson intervals in `summary.md`):

| Runs | $N$ | (c) plain + templates | (a) four sources | (b) templates only | (f) library + templates | (e) distilled + templates | (p) plain only |
|---|---|---|---|---|---|---|---|
| Laws on the menu | 320 | 198 (62%) | 152 (48%) | 217 (68%) | 204 (64%) | 161 (50%) | 130 (41%) |
| Laws off the menu | 368 | 55 (15%) | 90 (24%) | 0 (0%) | 11 (3%) | 83 (23%) | 58 (16%) |
| – held-out laws | 80 | 39 (49%) | 30 (38%) | 0 (0%) | 11 (14%) | 26 (32%) | 42 (52%) |
| – random laws | 288 | 16 (6%) | 60 (21%) | 0 (0%) | 0 (0%) | 57 (20%) | 16 (6%) |
| All one-regressor runs | 688 | 253 (37%) | 242 (35%) | 217 (32%) | 215 (31%) | 244 (35%) | 188 (27%) |
| Two regressors | 60 | 39 (65%) | 38 (63%) | – | – | 33 (55%) | 39 (65%) |

1. **The decision.** Over the 688 one-regressor runs, (c) recovers the form in 253 and (a) in 242; 59 runs are recovered by (c) only and 48 by (a) only (exact $p = 0.33$). By the rule the method is (c), the plain front with the templates. With two regressors the plain front recovers 39 runs of 60 and the plain front with the distilled front 38 (one run gained, none lost), so the method is the plain front. The four sources pooled are reported as an extension.
2. **The equality of the totals is the sum of two opposite differences.** On the laws of the menu (c) recovers 62% of runs and (a) 48% (47 runs recovered only by (c), 1 only by (a); $p < 0.001$). Off the menu (a) recovers 24% and (c) 15% (47 only by (a), 12 only by (c); $p < 0.001$), and on the random laws 21% against 6% (47 against 3). The first expectation held on the menu and on the held-out laws (9 against 0) and failed on the random laws.
3. **The other two expectations held.** On the laws of the menu the templates alone recover more often than the method, 68% against 62% (19 runs recovered only by the menu, none only by the method). Off the menu the templates recover nothing and the library path 11 runs of 368, all of them the one held-out law that is linear in a library term; the method recovers 55.
4. **A menu with a specification test does no better than the menu with the criterion:** 193 of 320 on the menu (60%, against 68%) and none off it, where it rejects every form in 216 of 368 runs (59%) and returns a wrong one in the rest.
5. **What the distilled front adds and what it costs.** Three random laws account for most of the gain off the menu, $\log(3.5x + 0.6)$, $\log(3.2/(x + 0.7))$ and $0.164(x + \log x)$ (19, 16 and 17 runs of 24 with the pool; 0, 2 and 12 with the method), and in D9 the pool recovers a random law in 31 runs of 144 and the method in 2. Its cost is on the simple laws: for the kink law under strong instruments the method recovers 22 runs of 60 and the pool 5, for the power law 58 and 50. The pool holds a median of 35 candidates per run and the method 19: more candidates bring more wrong formulas that the moments barely separate from the law (the complexity channel of §7).
6. **Two conclusions, kept apart.** The pre-specified one: the method evaluated in the rest of this section and applied to the data is the plain search with the templates. The one that is not pre-specified, a finding to be tested: a researcher who has reason to think the law is not among the textbook forms should add the distilled front, at the price measured here on the laws that are.

**By law** (the method; the pool in parentheses; strong instruments are D1–D3 pooled, 60 runs per law and 40 for the two-regressor law; weak is D5, 20 runs; held-out laws in D1, 20 runs; random laws in D1 and D9 pooled, 24 runs each):

| Law | Strong instruments | Weak instrument |
|---|---|---|
| $1 + 2\log x$ | 59 (57) | 20 (15) |
| $2x^{0.7}$ | 58 (50) | 7 (4) |
| $x - 0.8\max(x - 1.5, 0)$ | 22 (5) | 0 (0) |
| $3x/(1 + x)$ | 32 (21) | 0 (0) |
| $1.5\,x_1^{0.3}x_2^{0.5}$ | 39 (38) | 0 (0) |

| Held-out law (D1) | Recovered, of 20 | | Random law | Recovered, of 24 | | Random law | Recovered, of 24 |
|---|---|---|---|---|---|---|---|
| $3 - 1.2/x$ | 20 (19) | | $(\log x - 2.7)/(e^x + 0.833)$ | 0 (0) | | $(e^x - 0.385x)/x^{0.8x}$ | 0 (0) |
| $1 + 2x^{0.4}$ | 18 (11) | | $0.164(x + \log x)$ | 12 (17) | | $\log x - 1.4 + 2.46e^{-x}$ | 1 (3) |
| $2\log(1 + 1.5x)$ | 1 (0) | | $\exp(-0.357x(x - 2.4))$ | 0 (1) | | $\exp((x + 1.6)^{1.8 - x})$ | 0 (0) |
| $3(1 - e^{-0.8x})$ | 0 (0) | | $\log(3.2/(x + 0.7))$ | 2 (16) | | $0.5/(0.4 - x^x)$ | 0 (0) |
| | | | $\log(3.5x + 0.6)$ | 0 (19) | | $\log x/(0.571x + 0.857)$ | 0 (2) |
| | | | $0.8^{e^x} + 0.8x - \log x$ | 0 (0) | | $0.7x - \exp(0.5^x)$ | 1 (2) |

- With strong instruments the method recovers the log, power and two-regressor laws in 97–98% of runs (59 and 58 of 60, 39 of 40), the saturation law in 53% and the kink law in 37%.
- Under the weak instrument it recovers the log law in all 20 runs and the power law in 7, with functions that are 0.18 and 0.24 sd from the law: a recovered form is not an estimated function there.
- Of the held-out laws two are recovered almost always and two almost never; of the twelve random laws the method recovers one in half of its runs and the other eleven in 4 runs of 264, and five are recovered by no candidate set in any run. A law drawn at random from the grammar is, as a rule, not recovered.

**The function, against a nonparametric estimate** (error of the selected function in sd of $f_0$; the sieve column is the sieve-2SLS curve of the same run, with the same instruments):

| Runs | $N$ | Median: (c) | (a) | (b) | Sieve | 90th percentile: (c) | (a) | Sieve | (c) below the sieve |
|---|---|---|---|---|---|---|---|---|---|
| *In the sample* | | | | | | | | | |
| Laws on the menu, strong instruments | 240 | 0.03 | 0.04 | 0.02 | 0.10 | 0.18 | 0.19 | 0.28 | 85% |
| Laws on the menu, weak instrument | 80 | 0.50 | 0.51 | 0.47 | 0.43 | 0.62 | 0.62 | 1.02 | 72% |
| Held-out laws | 80 | 0.07 | 0.07 | 0.13 | 0.11 | 0.13 | 0.13 | 0.19 | 79% |
| Random laws, D1 | 144 | 0.12 | 0.10 | 0.32 | 0.18 | 0.48 | 0.34 | 0.46 | 67% |
| Random laws, D9 | 144 | 0.14 | 0.10 | 0.33 | 0.15 | 0.44 | 0.34 | 0.45 | 57% |
| All one-regressor runs | 688 | 0.09 | 0.08 | 0.14 | 0.15 | 0.49 | 0.38 | 0.45 | 73% |
| *Beyond the sample* | | | | | | | | | |
| Laws on the menu, strong instruments | 240 | 0.07 | 0.11 | 0.07 | 0.46 | 0.90 | 1.00 | 1.42 | 80% |
| Laws on the menu, weak instrument | 80 | 1.79 | 1.79 | 1.86 | 1.53 | 2.59 | 2.59 | 4.79 | 54% |
| Held-out laws | 80 | 0.26 | 0.22 | 0.49 | 0.24 | 0.50 | 0.52 | 0.61 | 68% |
| Random laws, D1 | 144 | 0.11 | 0.06 | 0.29 | 0.44 | 0.75 | 0.51 | 1.50 | 81% |
| Random laws, D9 | 144 | 0.16 | 0.05 | 0.32 | 0.51 | 0.80 | 0.67 | 1.37 | 78% |
| All one-regressor runs | 688 | 0.15 | 0.12 | 0.30 | 0.48 | 1.46 | 1.50 | 1.74 | 75% |

- The formula is closer to the law than the sieve curve in 505 of the 688 one-regressor runs (73%), and in 179 of the 288 random-law runs (62%), of which the method recovers almost none. Beyond the sample the median error is 0.15 against 0.48.
- The upper tail is not better than the sieve's: on the random laws the 90th percentile of the method's error is 0.44–0.48 and the sieve's 0.45–0.46. A wrong formula can be as wrong as a nonparametric estimate.
- The pool has smaller errors than the method on the random laws (a median of 0.10; 0.05–0.06 beyond the sample), the gain of point 5 in another unit. A menu without a search is a poor estimate of a function that is not on it: 0.32–0.33 on the random laws, about twice the sieve's error.

**What the report says and what is true** (the report of the method; counts of runs; "within 0.2 sd" was added after the results were seen, because 0.2 is the threshold $\tau$ of the report; the other columns were specified in advance):

| Runs | Verdict | $N$ | Form recovered | Within 0.1 sd | Within 0.2 sd | Median error | True form among the candidates |
|---|---|---|---|---|---|---|---|
| Laws on the menu (320) | concordant | 184 | 146 (79%) | 157 (85%) | 179 (97%) | 0.02 | 184 |
| | discordant | 115 | 50 (43%) | 26 (23%) | 59 (51%) | 0.20 | 115 |
| | rejected | 21 | 2 (10%) | 7 (33%) | 11 (52%) | 0.19 | 21 |
| Held-out laws (80) | concordant | 50 | 37 (74%) | 50 (100%) | 50 (100%) | 0.03 | 42 |
| | discordant | 28 | 2 (7%) | 10 (36%) | 26 (93%) | 0.12 | 13 |
| | rejected | 2 | 0 | 1 | 2 | 0.09 | 0 |
| Random laws (288) | concordant | 137 | 14 (10%) | 85 (62%) | 123 (90%) | 0.08 | 14 |
| | discordant | 105 | 2 (2%) | 23 (22%) | 57 (54%) | 0.18 | 2 |
| | rejected | 46 | 0 | 11 (24%) | 16 (35%) | 0.33 | 0 |
| All, one regressor (688) | concordant | 371 | 197 (53%) | 292 (79%) | 352 (95%) | 0.04 | 240 |
| | discordant | 248 | 54 (22%) | 59 (24%) | 142 (57%) | 0.18 | 130 |
| | rejected | 69 | 2 (3%) | 19 (28%) | 29 (42%) | 0.32 | 21 |
| Two regressors (60) | concordant | 41 | 39 (95%) | 39 (95%) | 40 (98%) | 0.03 | 39 |
| | discordant | 13 | 0 | 0 | 0 | 0.59 | 0 |
| | rejected | 6 | 0 | 0 | 0 | 0.60 | 0 |

- **"Concordant" is a statement about the function, and as such it is reliable.** Of the 371 one-regressor runs reported as concordant, the selected function is within 0.2 sd of the law in 352 (95%) and within 0.1 in 292 (79%). In the 240 of them in which a candidate has the true form, the case that Proposition 5 covers, it is farther than 0.2 in 5 (2%). In the 131 in which no candidate has the true form, which no result covers, 79 are within 0.1 sd.
- **"Concordant" is not a statement about the form.** The selected formula has the form of the law in 79% of the concordant runs on the laws of the menu, 74% on the held-out laws and 10% on the random laws: 197 of 371 overall. On a law the search does not reach, the candidates that survive the test are approximations that agree with each other.
- **The report separates good estimates from bad ones.** The median error is 0.04 for concordant runs, 0.18 for discordant ones and 0.32 for rejected ones. Under the weak instrument none of the 80 one-regressor runs is reported as concordant (72 discordant, 8 rejected). The verdict is conservative on forms: 54 of the 248 discordant runs have the true form. In D3 the report is concordant in 77 runs of 80.
- When a candidate of the method has the form (391 runs), the confidence set contains a formula with the true form in 388 (99%).
- With two regressors the verdict and the form go together: 39 of the 41 concordant runs have the true form and none of the 19 others.

**Inference without assuming the selected form** (`phase12_inference.py`; share of nominal 95% intervals that contain the value of the law, in percent). Theorem 1 (iii) justifies intervals on a sample not used for selection when the selected form is true, and §12.4 tests it under that condition. Here the formula the method selected in each one-regressor run, right or wrong, is estimated by two-step GMM on an independent sample of the same design and size (seed + 100,000), with delta-method intervals for the function at the quartiles of $X$ and for the elasticity at the median; 686 runs, two of the 688 having failed numerically.

| Runs | $N$ | Independent sample: $f(q_{25})$ | $f(q_{50})$ | $f(q_{75})$ | Elasticity | Selection sample: $f(q_{25})$ | $f(q_{50})$ | $f(q_{75})$ | Elasticity | $J$ rejects |
|---|---|---|---|---|---|---|---|---|---|---|
| All runs | 686 | 46 | 58 | 47 | 44 | 51 | 60 | 49 | 46 | 22 |
| Laws on the menu, strong instruments | 239 | 62 | 74 | 76 | 63 | 75 | 81 | 78 | 70 | 13 |
| Laws on the menu, weak instrument | 80 | 16 | 48 | 16 | 16 | 10 | 42 | 11 | 8 | 18 |
| Laws off the menu | 367 | 42 | 49 | 35 | 38 | 44 | 50 | 38 | 39 | 28 |
| Form recovered | 253 | 76 | 83 | 87 | 79 | 85 | 87 | 87 | 84 | 7 |
| Form recovered, strong instruments | 226 | 81 | 85 | 92 | 84 | 93 | 89 | 94 | 92 | 5 |
| Form not recovered | 433 | 28 | 43 | 24 | 24 | 31 | 45 | 27 | 24 | 31 |
| – of which within 0.1 sd of the law | 142 | 48 | 44 | 35 | 46 | 54 | 43 | 42 | 50 | 24 |
| Reported concordant | 371 | 63 | 64 | 67 | 63 | 70 | 66 | 69 | 64 | 14 |
| Reported discordant | 248 | 30 | 55 | 28 | 25 | 32 | 60 | 29 | 28 | 21 |
| Reported rejected | 67 | 12 | 33 | 7 | 10 | 12 | 30 | 12 | 15 | 66 |

- **The intervals contain the law far less often than 95%:** 46–58% for the function and 44% for the elasticity over all runs. When the form is recovered under strong instruments they cover in 81–92% of runs; when it is not, in 24–43%, including the runs whose formula is within 0.1 sd of the law (35–48%). The interval of a wrong formula is an interval for its own pseudo-true value, and its width is smaller than the distance from that value to the law.
- **Sample splitting removes the effect of the selection and does nothing about the approximation error**, which is the larger: the two halves of the table differ by a few points and both are far from 95%.
- **Even for a recovered form the intervals are short of nominal.** For the law's own form, on 150 fresh samples per cell (log and power laws in D1–D3; `phase12_oracle.py`, written after the results were read), the same intervals cover in 89–96% of cases for the function and 86–95% for the elasticity. The difference is not traced.
- **Reading.** The standard errors are valid for the constants of the selected formula if that formula is the law, which the data cannot establish; they should not be reported as confidence intervals for the structural function. For the function the statement the method can make is the report's: agreement of the surviving candidates to within $\tau$.

**Food at home on ENIGH across instrument sets and household sizes** (`phase12_enigh.py`; the candidates are those of the full-sample run of §12.9 with the pool, nothing is searched again; distance is the RMS difference from the function of the application over the households of the row, in sd of that function; S statistics of the fixed forms with their constants refitted in the row; bold: rejected):

| Variant | Households | $K$ | Selected formula | Verdict | Distance | Critical value | Form of the application | Working–Leser | Quadratic |
|---|---|---|---|---|---|---|---|---|---|
| The application | 32,007 | 32 | $-0.765 + 6.49/\max(4.95, x)$ | concordant | 0 | 46.2 | 30.1 | **70.5** | **54.2** |
| Fewer instruments | 32,007 | 8 | $\max(0.123,\ 0.673 + \log x - 0.357x)$ | concordant | 0.16 | 15.5 | 11.1 | **50.5** | **36.0** |
| | 32,007 | 16 | $\max(0.083,\ -0.805 + 6.72/\max(5.02, x))$ | discordant | 0.05 | 26.3 | 13.8 | **55.0** | **38.4** |
| | 32,007 | 24 | $-0.769 + 6.51/\max(4.96, x)$ | concordant | 0.01 | 36.4 | 19.5 | **59.7** | **43.9** |
| More instruments | 32,007 | 48 | $\max(0.082,\ -0.804 + 6.72/\max(5.02, x))$ | discordant | 0.05 | 65.2 | 42.2 | **83.5** | **66.9** |
| Three members or fewer | 13,462 | 24 | $-0.758 + 6.27/\max(4.67, x)$ | concordant | 0.27 | 36.4 | 21.3 | **52.8** | 32.4 |
| Four members | 10,708 | 22 | $\max(0.105,\ 0.684 + \log x - 0.357x)$ | concordant | 0.19 | 33.9 | 19.2 | **42.3** | 31.4 |
| Five members or more | 7,837 | 20 | $\max(0.133,\ 0.608 + \log x - 0.340x)$ | discordant | 0.33 | 31.4 | 10.2 | 16.7 | 16.4 |

- In every row with all households the Working–Leser line and the quadratic are rejected, the form of the application is not, and the selected function is within 0.16 sd of the application's. The formula is not the same: the application's with 24 instruments, the application's with a floor with 16 and 48 (the variant the choice of penalty produced in §12.10; verdict discordant), and another form with 8.
- By household size the functions differ more (0.19–0.33 sd), so the pooled formula averages curves that depend on the composition of the household. The form of the application passes in every group; the line is not rejected among the households of five or more, and the quadratic in none of the three groups.
- This is the comparison across instrument bases listed as not done in §12.9. What the data support is a set of formulas that describe one function, not one formula.

**The applications selected again with the candidates of the method** (`phase12_apps.py`; point 4 of the rule). Every run reads the fronts its original script saved and is scored as that script does (same data, instruments, $K$, clustering, weight, seeds and tests), with the candidates restricted to the plain front and the templates; nothing is searched. "The pool" is the saved run with the four sources, "the method" the same run with the two. The tests of the fixed forms do not involve the candidates: recomputed, their rejections agree with the saved ones in every run of the four applications of the table.

| Application | Runs | Same selected formula | Verdicts, concordant / discordant / rejected: pool → method |
|---|---|---|---|
| Engel curves, FES (§12.5) | 21 | 14 | 1 / 17 / 3 → 1 / 15 / 5 |
| Engel curves, ENIGH (§12.9) | 24 | 11 | 6 / 6 / 12 → 8 / 3 / 13 |
| Orange juice (the second run, §12.10) | 22 | 17 | 0 / 22 / 0 → 0 / 21 / 1 |
| Simulation calibrated to ENIGH, the whole method (§12.10) | 60 | 48 | 52 / 0 / 8 → 49 / 0 / 11 |

- **Where the selection changes, the pool's selection had come from the distilled front or the library path.** In every application, each run whose pool selection had been proposed by the plain front or a template keeps it (14 of 14, 11 of 11, 14 of 14 and 48 of 48 runs).
- **FES.** The one concordant run is the same, fuel for couples without children, with another formula: the hyperbola template $0.115/(x - 3.37)$ in place of $(\log x)^{-5.5}$. The known answers of §12.5 rest on the tests of the two fixed forms and do not change (Working–Leser rejected in 3 runs, the quadratic in none).
- **ENIGH, food at home in the full sample.** The method selects $\max(0.115,\ 0.663 + \log x - 0.355x)$ from the plain front: concordant; S = 38.9 against 46.2; none of its 17 other candidates passes; Anderson–Rubin intervals of the constants [0.09, 0.14], [0.62, 0.72] and [−0.364, −0.347]. The pool's selection is the formula of §12.9, $-0.765 + 6.49/\max(4.95, x)$, from the distilled front. The two are 0.16 sd apart over the sample, and describe the departure from the Working–Leser line in opposite ways: one has a flat segment at low expenditure and is convex above it, the other is concave with a floor at high expenditure. What the two analyses share is the function between the tails and the rejection of the two textbook forms (70.5 and 54.2 under both); the curvature and the place of the kink are not determined by these data. Working–Leser is rejected in 19 of the 24 runs and the quadratic in 17, whatever the candidates. The figure of §12.10 (`paper/figures/enigh_food.pdf`) draws both selections.

  | Share | Selected by the method, all households | Source | Verdict: all / no minors / with minors | Distance from the pool's selection |
  |---|---|---|---|---|
  | food at home | $\max(0.115,\ 0.663 + \log x - 0.355x)$ | plain | concordant / concordant / concordant | 0.16 / 0.20 / 0.13 |
  | food away | $-0.166 + 0.0376x$ | plain, template | concordant / concordant / rejected | 0 / 0 / 0 |
  | clothing | $0.0069x$ | plain | rejected / concordant / rejected | 0.92 / 0 / 0 |
  | energy | $0.133 - 0.0138\max(5.97, x)$ | plain | rejected / discordant / discordant | 0.85 / 0.11 / 0.81 |
  | public transport | $0.0024/\max(0.045, x - 6.25)$ | plain | rejected / rejected / concordant | 0 / 0.58 / 0.39 |
  | vehicle fuel | $5.9\times10^{-9}/(4.6\times10^{-8} + e^{-2.97x})$ | template | rejected / rejected / rejected | 0.14 / 0 / 0.25 |
  | communications | $-1.66 + 1.88\log x - 0.515(\log x)^2$ | template | rejected / discordant / concordant | 0 / 0 / 0.19 |
  | leisure | $1.4\times10^{-5}/(3.0\times10^{-4} + e^{-1.25x})$ | template | rejected / rejected / rejected | 0.19 / 0 / 0 |

- **ENIGH, the hold-out check.** The fronts of the first-half searches were not saved. In 6 of the 8 shares the first-half selection had been proposed by the plain front or a template, so it is the method's selection too and its test on the second half is that of §12.10; for public transport and vehicle fuel it had come from the distilled front alone and the method's selection is not known.
- **Orange juice.** 21 runs discordant and one rejected: a line in the price replaces a constant that only the distilled front had proposed, and fails its S test.
- **The calibrated simulation.** With the line planted, 19 of 20 runs select the line (17 with the pool); with the quadratic planted, all 20 select the one-constant $c - \log x$ under both; with the kink formula planted, no run selects the planted form (1 with the pool) and one selects a formula with a kink (5 with the pool), 10 runs are concordant and 10 rejected.
- **Angrist–Krueger** (`phase12_ak.py`). The run of §12.5 saved its selection and not its fronts, and had no templates, so it was made again with the candidates of the method: one new plain search, whose front has six members, and the eleven templates. The selections and the verdicts are those of §12.5. With the 30 contrasts the selection is $\log(0.075(s + 1))$, discordant, with 7 of the 14 other candidates not rejected, the farthest 1.15 sd away; with the 3 contrasts it is the constant, which fails its S test at the margin (9.6 against 9.5), with 8 of the 14 others not rejected, the farthest 4.5 sd away.

**Search time and candidates.** Median seconds per run: 10.7 for the plain search and 11.2 for the distilled one; 39.7 for scoring the candidates and 8.9 for the report.

**Not done.** One sample size; two levels of instrument strength (the ladder of §12.8 is the evidence in between, for the pool); one regressor in all but one law; twelve random laws from one grammar and one generator seed. The reading that the distilled front should be added off the menu was not pre-specified. The checks of the applications in §12.10 (critical value, optimizer, penalty, the calibrated tests) were made with the pool's selections and were not repeated for the method's. The evaluation of §12.13 is designed for the first limits of this list: laws outside the formula class, an intermediate instrument, a heteroskedastic error, a second sample size and thirty random laws with two and three constants.

### 12.12 Further analyses of the confirmatory runs (Phase 13)

Thirteen analyses of the 688 one-regressor runs of §12.11, made after its results had been read and not in its specification. They are descriptive and are not tests. Where data are needed, those of each run are drawn again from its seed; the method, its rule and its candidates are those of §12.11. Only the repetition of the search runs new searches. The last four were added in answer to a second round of referee reports. Files, in `experiments/phase13/`: [`decomp.md`](experiments/phase13/decomp.md), [`band.md`](experiments/phase13/band.md), [`untrimmed.md`](experiments/phase13/untrimmed.md), [`selfcheck.md`](experiments/phase13/selfcheck.md), [`poolreport.md`](experiments/phase13/poolreport.md), [`plainsr.md`](experiments/phase13/plainsr.md), [`formulaband.md`](experiments/phase13/formulaband.md), [`weight.md`](experiments/phase13/weight.md), `reruns.md`, [`fullset.md`](experiments/phase13/fullset.md), [`conditions.md`](experiments/phase13/conditions.md), [`guards.md`](experiments/phase13/guards.md) and [`union.md`](experiments/phase13/union.md), each written by its script (by its `--report` where the script has one).

**The three outcomes kept apart** (`phase13_decomp.py`; counts over `phase12/arms.jsonl` for the method; "within 0.2 sd" is an error of the selected function of at most 0.2 sd of the law):

| Runs | $N$ | A candidate has the true form | and it is selected | Function within 0.2 sd | Reported concordant | of which within 0.2 sd |
|---|---|---|---|---|---|---|
| Textbook laws, strong instruments | 240 | 240 (100%) | 171 (71%) | 230 (96%) | 184 | 179 (97%) |
| Textbook laws, weak instrument | 80 | 80 (100%) | 27 (34%) | 19 (24%) | 0 | – |
| Held-out laws | 80 | 55 (69%) | 39 (71%) | 78 (98%) | 50 | 50 (100%) |
| Random laws | 288 | 16 (6%) | 16 (100%) | 196 (68%) | 137 | 123 (90%) |
| All | 688 | 391 (57%) | 253 (65%) | 523 (76%) | 371 | 352 (95%) |

- Recovery of the form needs a candidate with the true form and its selection. On the textbook laws under strong instruments the form is always a candidate, since each has a template, and it is selected in 71% of runs: the losses are statistical. On the random laws the form is a candidate in 16 runs of 288 and is selected in all 16: the losses are search failures.
- In both cases the function is usually close: 96% and 68% of runs within 0.2 sd. Of the 317 runs not reported as concordant, 171 (54%) are within 0.2 sd.

**A nonparametric band as the alternative** (`phase13_band.py`). For every run the sieve-2SLS curve of §12.11 is computed again (cubic B-splines in $\log x$, the instruments of the run's criterion) and a 95% uniform (sup-t) band is built for it on a grid of 100 points between the 5th and 95th percentiles of $X$, in the manner of [Chen & Christensen (2018)](https://doi.org/10.3982/QE722): heteroskedasticity-robust variance of the sieve coefficients and a critical value from 2,000 Gaussian draws of them. The sieve dimension $J$ is treated as fixed: there is no correction for its choice, so the band is centred on the sieve's pseudo-truth. Three choices of $J$: the cross-validated one of §12.11; two terms more, at most ten; ten in every run. The last two were added after the first had been read, and multiply the variance by $n/(n - J)$. Half-widths and errors in sd of the law; "formula inside" is the share of runs in which the method's selected formula lies inside the band at every grid point:

| Sieve dimension | Median $J$ | Band contains the law | Median half-width | Median error of the sieve | Formula inside |
|---|---|---|---|---|---|
| Cross-validated | 5 | 60% | 0.22 | 0.12 | 65% |
| Cross-validated plus two | 7 | 89% | 0.56 | 0.18 | 88% |
| Ten terms | 10 | 97% | 2.45 | 0.53 | 97% |

- At the dimension that minimizes the error of the sieve the band is narrow and contains the law over the whole grid in 60% of runs (413 of 688), the same share under strong and weak instruments and 50% for the random laws. With ten terms it has about its nominal coverage and a median half-width of 2.45 sd, which excludes almost nothing.
- The report's positive verdict locates the function to within 0.2 sd in 95% of the runs in which it is given (§12.11), and it is given in 54% of runs; its guarantee is relative to the candidates and requires a true form among them.
- The data-driven dimension and the bias-corrected critical values of the later literature on sieve bands are not implemented.

**The verdict with the untrimmed distance** (`phase13_untrimmed.py`). The identification report measures how far each formula of the confidence set is from the selected one twice: with the 5% largest squared differences dropped, which is the distance the verdict uses, and over the whole sample. §12.11 saved the verdict only. Here the report of the method is computed again for every run, by the call that §12.11 made and with the candidates read from `phase12/arms.jsonl` in their stored order, and the verdict is formed a second time with the distance over the whole sample ($\tau = 0.2$, everything else unchanged). `--check N` compares the recomputed report of N runs with the saved one. The recomputed report equals the saved one in 688 of 688 runs (verdict, size of the confidence set, S statistic and largest distance).

| Distance | Concordant | Discordant | Rejected | Concordant: form recovered | Concordant: within 0.1 sd | Concordant: within 0.2 sd |
|---|---|---|---|---|---|---|
| Trimmed (§12.11) | 371 | 248 | 69 | 197 (53%) | 292 (79%) | 352 (95%) |
| Untrimmed | 282 | 337 | 69 | 173 (61%) | 250 (89%) | 277 (98%) |

- 89 of the 371 concordant verdicts become discordant and no other verdict changes: only the distance differs, and dropping the trimming can only lengthen it. In the 89 runs the selected function is within 0.2 sd of the law in 75 (84%) and has its form in 24 (27%); 34 of them are in design D3, 18 and 16 in the two designs of the random laws, 12 in D1, 7 on the held-out laws and 2 in D2.
- On the textbook laws the untrimmed verdict is concordant in 136 runs, of which 131 (96%) recover the form and all are within 0.2 sd; with the trimmed distance, 184, 146 (79%) and 179 (97%).
- Among the 619 runs not rejected, a formula of the confidence set is more than 0.2 away in 227 (37%) by the trimmed distance and in 323 (52%) by the untrimmed one; the median of the largest distance is 0.129 and 0.216.

**The selected form against its own fits** (`phase13_selfcheck.py`). The report takes as its reference function the two-step refit of the selected form and compares with it the S-minimizing fit of every candidate of another form that the S test does not reject. Two comparisons that it does not make are made here, with the report's distances (root mean square over the sample, trimmed and untrimmed, in sd of the reference function floored at a tenth of the sd of $y$): the S-minimizing fit of the selected form itself, and the fit that the selection scored, which is the function whose error §12.11 reports, each against the reference function. The S statistic computed here equals the one stored by §12.11 in every run.

| Trimmed distance to the reference function | Runs | $N$ | Median | 95% quantile | Largest | Above 0.2 |
|---|---|---|---|---|---|---|
| S-minimizing fit of the selected form | all | 688 | 0.004 | 0.042 | 0.304 | 3 |
| S-minimizing fit of the selected form | concordant | 371 | 0.003 | 0.015 | 0.066 | 0 |
| Fit that the selection scored | all | 688 | 0.004 | 0.034 | 0.171 | 0 |
| Fit that the selection scored | concordant | 371 | 0.003 | 0.017 | 0.074 | 0 |

- In the 371 concordant runs both fits are within 0.08 of the reference function by the trimmed distance, so no concordant verdict would change if the selected form's own S-minimizing fit were compared as well.
- Untrimmed, the largest distances in the concordant runs are 0.259 and 0.113, with one run above 0.2 for the S-minimizing fit and none for the scored fit.

**The report for the pool** (`phase13_poolreport.py`). §12.11 computed the report for the method's candidates only (a median of 19 per run), and a concordant verdict is easier to reach when fewer candidates can disagree. Here the report is computed for the pool of four sources (a median of 35 candidates) on the same runs, from the candidates stored in `phase12/arms.jsonl`, with the pool's own selection as the reference; no search is run.

| Report of the pool | Concordant | Discordant | Rejected | Concordant: form recovered | Concordant: within 0.1 sd | Concordant: within 0.2 sd |
|---|---|---|---|---|---|---|
| Trimmed distance | 341 | 308 | 39 | 178 (52%) | 275 (81%) | 324 (95%) |
| Untrimmed distance | 209 | 440 | 39 | 136 (65%) | 201 (96%) | 209 (100%) |

- The pool's report is concordant in 341 runs and the method's in 371; both are in 309. The pool selects the same formula as the method in 297 runs (43%).
- The share of concordant runs within 0.2 sd is the method's, 95%. On the random laws 116 runs are concordant, 108 (93%) of them within 0.2 sd, and a candidate has the true form in 44 of them. Under the weak instrument none of the 80 runs is concordant.
- No concordant verdict of the pool rests on a confidence set that holds the selected formula alone: the median number of other candidates in the set is 14.

**The squared-error search with its own pick** (`phase13_plainsr.py`). §12.11 saved, for every run, the formula that PySR picks from its squared-error front by its default rule, with the constants it fitted by least squares. That formula is scored here as §12.11 scores the method, on all 748 runs, next to the method (for two regressors, the front alone under the moment criterion) and the sieve-2SLS curve of the same run. Errors in sd of the law:

| Runs | $N$ | Form recovered, own pick | Form recovered, method | Median error, own pick | Median error, method | Median error, sieve | Method closer than own pick | Own pick within 0.2 sd | Method within 0.2 sd |
|---|---|---|---|---|---|---|---|---|---|
| All runs with one regressor | 688 | 122 (18%) | 253 (37%) | 0.432 | 0.085 | 0.147 | 667 (97%) | 179 (26%) | 523 (76%) |
| Textbook laws, D1 | 80 | 40 (50%) | 62 (78%) | 0.211 | 0.021 | 0.099 | 79 (99%) | 32 (40%) | 77 (96%) |
| Textbook laws, D2 | 80 | 40 (50%) | 62 (78%) | 0.182 | 0.017 | 0.137 | 70 (88%) | 60 (75%) | 74 (92%) |
| Textbook laws, D3 | 80 | 0 (0%) | 47 (59%) | 0.462 | 0.040 | 0.086 | 80 (100%) | 0 (0%) | 79 (99%) |
| Textbook laws, D5 (weak instrument) | 80 | 20 (25%) | 27 (34%) | 0.734 | 0.502 | 0.429 | 76 (95%) | 0 (0%) | 19 (24%) |
| Held-out laws, D1 | 80 | 20 (25%) | 39 (49%) | 0.327 | 0.067 | 0.106 | 80 (100%) | 20 (25%) | 78 (98%) |
| Random laws, D1 | 144 | 2 (1%) | 14 (10%) | 0.651 | 0.116 | 0.183 | 141 (98%) | 31 (22%) | 100 (69%) |
| Random laws, D9 | 144 | 0 (0%) | 2 (1%) | 0.660 | 0.136 | 0.155 | 141 (98%) | 36 (25%) | 96 (67%) |
| Two regressors | 60 | 32 (53%) | 39 (65%) | 0.203 | 0.040 | 0.159 | 58 (97%) | 28 (47%) | 40 (67%) |

- The pick of the squared-error search has a median error of 0.43 sd over the one-regressor runs, against 0.09 for the method and 0.15 for the sieve curve; the method is the closer of the two in 667 runs of 688.
- The pick has the form of the law in half of the textbook runs of D1 and D2 and is still about 0.2 sd from the law at the median; under D3 it has the form in none of 80 runs.

**A band from the formula confidence set** (`phase13_formulaband.py`). The functions that the data do not reject among the candidates, every candidate of the method with every value of its constants at which the guarded Anderson–Rubin statistic of the report is below its 95% critical value, contain the law with limiting probability at least 0.95 when a candidate has the true form, with no identification condition. Their pointwise envelope is computed on the grid of the sieve band (100 points between the 5th and 95th percentiles of $X$) and compared with the law. The constants are explored by sampling and not solved exactly: 1,200 normal proposals around the S-minimizing constants, then two rounds around the accepted points that are extreme on the grid, with a generator seeded by the run's identity. The computed band is therefore an inner approximation, and its coverage and width are lower bounds for those of the exact envelope. Half-widths in sd of the law:

| Runs | $N$ | Set empty | Band contains the law on the whole grid | Mean share of grid points covered | Median mean half-width | Median largest half-width | Median number of forms in the set |
|---|---|---|---|---|---|---|---|
| All | 688 | 17 | 502 (73%) | 0.92 | 0.214 | 0.351 | 6 |
| A candidate has the true form | 391 | 0 | 364 (93%) | 0.98 | 0.176 | 0.279 | 7 |
| No candidate has the true form | 297 | 17 | 138 (46%) | 0.84 | 0.229 | 0.401 | 4 |
| Textbook laws, strong instruments | 240 | 0 | 221 (92%) | 0.98 | 0.120 | 0.193 | 6 |
| Textbook laws, weak instrument | 80 | 0 | 76 (95%) | 0.99 | 1.671 | 3.388 | 15 |
| Held-out laws | 80 | 0 | 72 (90%) | 0.98 | 0.135 | 0.213 | 6 |
| Random laws | 288 | 17 | 133 (46%) | 0.84 | 0.221 | 0.372 | 4 |
| Reported concordant | 371 | 0 | 302 (81%) | 0.95 | 0.112 | 0.176 | 5 |
| Reported discordant | 248 | 0 | 184 (74%) | 0.93 | 0.438 | 0.631 | 7 |
| Reported rejected | 69 | 17 | 16 (23%) | 0.70 | 0.196 | 0.349 | 3 |

- When a candidate has the true form the band contains the law over the whole grid in 93% of runs with a median half-width of 0.18 sd; the sieve band above needs a half-width of 0.56 for a coverage of 89%. Under the weak instrument it covers in 95% of runs and its median half-width is 1.7 sd.
- When no candidate has the true form it contains the law in 46% of runs with about the same width, and in 17 runs, all on the random laws and all reported as rejected, every candidate is rejected and the set is empty. Where the band misses the law, the largest miss on the grid has a median of 0.064 sd.

**Other weights of the structure term** (`phase13_weight.py`). The criterion adds $w \cdot \text{nodes} \cdot \ln m$ to the statistic and the BIC term, with $w = 0.5$ and $m$ the number of operators and symbols (§6.3). `phase12/arms.jsonl` stores the score at $w = 0.5$ and the number of nodes of every candidate, so the selection is made again at other weights without a refit, with the ties broken as in §12.11. At $w = 0.5$ the recount gives the stored selection in 688 of 688 runs, for the method and for the pool. Only the form can be recounted: the error of the selected function was stored for $w = 0.5$ only. Runs in which the selected formula has the form of the law:

| Candidates | Runs | $N$ | $w = 0$ | $w = 0.25$ | $w = 0.5$ | $w = 1$ | $w = 2$ |
|---|---|---|---|---|---|---|---|
| Method | Textbook laws, strong instruments | 240 | 189 (79%) | 176 (73%) | 171 (71%) | 157 (65%) | 139 (58%) |
| Method | Textbook laws, weak instrument | 80 | 26 (32%) | 26 (32%) | 27 (34%) | 32 (40%) | 31 (39%) |
| Method | Held-out laws | 80 | 37 (46%) | 40 (50%) | 39 (49%) | 37 (46%) | 36 (45%) |
| Method | Random laws | 288 | 15 (5%) | 15 (5%) | 16 (6%) | 15 (5%) | 11 (4%) |
| Method | All | 688 | 267 (39%) | 257 (37%) | 253 (37%) | 241 (35%) | 217 (32%) |
| Pool | All | 688 | 216 (31%) | 241 (35%) | 242 (35%) | 247 (36%) | 231 (34%) |

- For the method's candidates the structure term does not raise recovery: without it the textbook laws under strong instruments are recovered in 79% of runs and not 71%. For the pool, recovery is 31% without the term and 34% to 36% with any of the other weights.

**The search repeated on the same data** (`phase13_reruns.py`). The plain search is stochastic and §12.11 ran it once per run. A subset of 152 runs, fixed by rule before any result was read, is searched three more times: the lowest seeds of each cell, four (seeds 100–103) per cell for the laws of the main grid and the held-out laws and three (100–102) for the random laws. Each repetition is the plain search of §12.11 on the run's data, without the distilled search, and its front is scored as the method scores, by the code of §12.11 with the other sources empty: the same refit, criterion and report. `--check` verifies on three runs that, given the front of §12.11, this reproduces the saved selection and report exactly. Each worker process uses 2 Julia threads, where §12.11 ran one process with PySR's default; the number of threads is not a setting of the search. The summary is `experiments/phase13/reruns.md`, in which repetition 0 is the search of §12.11.

| Over the four searches of a run | All 152 | Laws of the main grid (64) | Held-out laws (16) | Random laws (72) |
|---|---|---|---|---|
| Selected formula of the same form in all four | 78 (51%) | 44 (69%) | 11 (69%) | 23 (32%) |
| Recovery of the form the same in all four | 143 (94%) | 59 (92%) | 15 (94%) | 69 (96%) |
| Verdict the same in all four | 121 (80%) | 59 (92%) | 15 (94%) | 47 (65%) |
| The four selected functions within 0.1 sd(y) of one another | 124 (82%) | 60 (94%) | 14 (88%) | 50 (69%) |
| within 0.2 sd(y) | 136 (89%) | 63 (98%) | 16 (100%) | 57 (79%) |

The form is recovered in 51, 53, 52 and 49 of the 152 runs in the four searches. Of the 82 runs whose first search is reported as concordant, 70 are concordant in all four, and 234 of the 246 further searches on them (95%) are concordant; a rejected verdict is repeated in 22 of 39 further searches. In all 16 runs under the weak instrument the verdict is the same in the four searches. Two algebraically equivalent ways of writing a function count as two forms, so the first row understates the agreement.

**The verdict over the whole accepted set** (`phase13_fullset.py`). The report compares one fit per candidate form, its S-minimizing constants, with the reference fit of the selected form. A form can hold accepted constants whose functions are far from the reference fit although its S-minimizer is near, and the selected form is tested through an infimum over its constants and not at the constants that are reported. Here, for the method's candidates in every run, the guarded Anderson–Rubin statistic is computed at the reported constants of the selected form, and the diameter of the accepted set is computed: the largest distance, in the report's trimmed distance, from the reference function to $f_s(\cdot\,; \theta)$ over every candidate $s$, the selected one included, and every $\theta$ that the test accepts. A verdict is formed from these: rejected if the selected form fails its S test; concordant if the reported constants are accepted, no accepted constant is at the bound of the parameter set and the diameter is at most $\tau = 0.2$; discordant otherwise. The accepted constants are explored by seeded sampling, as for the band from the formula confidence set, so the computed diameter is a lower bound of the true one.

| Report \ Whole set | Concordant | Discordant | Rejected | Total |
|---|---|---|---|---|
| Concordant | 237 | 134 | 0 | 371 |
| Discordant | 11 | 237 | 0 | 248 |
| Rejected | 0 | 0 | 69 | 69 |

| Verdict | $N$ | Within 0.1 sd of the law | Within 0.2 sd | Form recovered | A candidate has the true form |
|---|---|---|---|---|---|
| Report: concordant | 371 | 292 (79%) | 352 (95%) | 197 (53%) | 240 (65%) |
| Whole set: concordant | 248 | 221 (89%) | 241 (97%) | 148 (60%) | 165 (67%) |
| Report concordant, whole set not | 134 | 80 (60%) | 121 (90%) | 50 (37%) | 77 (57%) |

- Of the 371 runs that the report calls concordant, 237 are concordant over the whole accepted set and 134 are not: the reported constants are not accepted in 3, an accepted constant is at the bound in 86, and the diameter exceeds 0.2 in 63 (its median is 0.090 and its 90th percentile 0.212). In those 134 runs the selected function is within 0.2 sd of the law in 121 (90%). Eleven runs reported as discordant are concordant over the whole set.
- The whole-set verdict is concordant in 248 runs (36%), of which 221 (89%) are within 0.1 sd of the law and 241 (97%) within 0.2: 124 runs on the textbook laws (122 within 0.2), 34 on the held-out laws (all 34) and 90 on the random laws (85).
- The event that the guarantee of the report bounds by 5% (a candidate has the true form, the report says concordant, and the distance from the law to the reference function, with the tenth of the sample where they differ most left out and in the report's scale, exceeds $1.027\,\tau$) occurs in 0 of 688 runs. With the untrimmed error in sd of the law above 0.2 in its place, which is the error the tables of §12.11 use, it occurs in 5 runs (1%).
- The threshold of the report, 0.2, was fixed in development. The whole-set verdict at other thresholds on the diameter, on a grid that was not tuned:

| Threshold | Positive verdicts | Share of runs | Within the threshold of the law | Within 0.1 sd | Within 0.2 sd |
|---|---|---|---|---|---|
| 0.05 | 90 | 13% | 81 (90%) | 89 (99%) | 90 (100%) |
| 0.1 | 166 | 24% | 161 (97%) | 161 (97%) | 165 (99%) |
| 0.15 | 218 | 32% | 212 (97%) | 203 (93%) | 215 (99%) |
| 0.2 | 248 | 36% | 241 (97%) | 221 (89%) | 241 (97%) |
| 0.3 | 333 | 48% | 331 (99%) | 261 (78%) | 319 (96%) |
| 0.5 | 378 | 55% | 376 (99%) | 276 (73%) | 357 (94%) |
| 1.0 | 393 | 57% | 393 (100%) | 277 (70%) | 360 (92%) |

- In 21 of the 371 runs reported as concordant the selected form is the only form accepted; 19 of them (90%) are within 0.2 sd of the law, against 333 of the 350 (95%) in which other forms are accepted too.
- What the sampling misses is measured on the 152 runs of the repeated searches, for the 283 accepted forms with two constants (in 105 runs), by a grid of 81 × 81 points over ±8 standard errors around the S-minimizer. The sampled diameter over the grid one has a median of 1.01 and a minimum of 0.57, and is at least 0.9 in 274 forms (97%); in no form does the grid diameter exceed 0.2 while the sampled one does not. Forms with three or more constants have no such benchmark.

**The conditions of the theory on the runs** (`phase13_conditions.py`). The results of §7 assume things that the implementation does not enforce; four of them are measured on the 688 runs, and the headline rates are split by law.

- *The pilot weight.* The estimated weight matrix has full numerical rank in 688 of 688 runs. Its condition number has a median of 5.1, a 90th percentile of 23.9, a 99th of 2,100 and a maximum of 32,956; under the weak instrument the maximum is 25.7.
- *The selected formula between and beyond the sample points.* On 5,000 points over the range of the sample, the selected formula has a pole in no run and leaves the envelope of three times the largest $|y|$ in no run. At twice or ten times the largest $x$ it explodes in 8 runs (1%), 3 of them reported as concordant.
- *Optimization of the true form.* In the 391 runs in which a candidate has the true form, the criterion reached from the standard starts is within 0.01 of the one reached from a start at the true constants in 369 (94%), is never above it by more than 0.01, and is below it in 22: a candidate of the true form can have more constants than the law.
- *The report without the guards of the S statistic.* The S statistic of the report has two guards: the constants of a candidate are restricted to those at which its values on the sample stay within an envelope of three times the largest $|y|$, and its residuals are winsorized inside the weight matrix. With both guards removed:

| Guarded \ Unguarded | Concordant | Discordant | Rejected | Total |
|---|---|---|---|---|
| Concordant | 193 | 178 | 0 | 371 |
| Discordant | 1 | 247 | 0 | 248 |
| Rejected | 7 | 4 | 58 | 69 |

  The unguarded report is concordant in 201 runs, of which 156 (78%) are within 0.1 sd of the law and 190 (95%) within 0.2: the shares of the guarded report (79% and 95%), on 201 runs in place of 371. The median number of other candidates in the confidence set is 6, against 4 with the guards. The true form is outside the set in 1 of the 391 runs that have one among the candidates, against 3.
- *By law.* The runs are clustered in 20 laws (4 textbook, 4 held out, 12 random), and [`conditions.md`](experiments/phase13/conditions.md) §5 has the four headline rates for each. With one law left out, the share of runs in which the method is closer than the sieve curve ranges from 71% to 75% (73% with all laws), the share of concordant runs within 0.1 sd from 75% to 83% (79%), within 0.2 sd from 94% to 96% (95%), and recovery of the form from 29% to 38% (37%). The method is closer than the sieve in more than half of the runs of 13 of the 20 laws. Among the 19 laws with a concordant run, the share of concordant runs within 0.2 sd has a median of 100% and a minimum of 0%: the two random laws `r08` and `r10`, with 5 and 2 concordant runs, none within 0.2.

**Each guard removed alone** (`phase13_guards.py`). Of the 178 runs that are concordant with the guards and discordant without them, 12 are computed again, every 14th in the order of grid, design, law and seed, with each guard removed alone. With the envelope removed alone the verdict is concordant in 12 of 12; with the winsorization removed alone, in 8 of 12; with both removed the largest distance between the selected function and a fit in the confidence set ranges from 0.17 to 1,287. The table of the twelve runs is [`guards.md`](experiments/phase13/guards.md).

**The candidates of four searches pooled** (`phase13_union.py`). The repeated searches above show that the selected form varies between executions. On the same 152 runs, the fronts of the four executions are pooled into one candidate set with the templates and scored once as the method scores, with the same refit, criterion and report; nothing is searched. "One search" is the search of §12.11. Errors in sd of the law; the shares of the concordant runs are of the concordant runs:

| Runs | Candidates | $N$ | True form among candidates | Form recovered | Median error | Closer than the sieve | Concordant | within 0.1 sd | within 0.2 sd | Rejected |
|---|---|---|---|---|---|---|---|---|---|---|
| All | one search | 152 | 81 (53%) | 51 (34%) | 0.098 | 107 (70%) | 82 | 61 (74%) | 79 (96%) | 13 |
| All | pooled | 152 | 84 (55%) | 49 (32%) | 0.105 | 111 (73%) | 81 | 60 (74%) | 79 (98%) | 7 |
| Textbook laws | one search | 64 | 64 (100%) | 38 (59%) | 0.047 | 48 (75%) | 36 | 29 (81%) | 35 (97%) | 3 |
| Textbook laws | pooled | 64 | 64 (100%) | 37 (58%) | 0.054 | 49 (77%) | 36 | 28 (78%) | 35 (97%) | 3 |
| Held-out laws | one search | 16 | 12 (75%) | 8 (50%) | 0.060 | 14 (88%) | 11 | 11 (100%) | 11 (100%) | 0 |
| Held-out laws | pooled | 16 | 15 (94%) | 7 (44%) | 0.060 | 14 (88%) | 11 | 10 (91%) | 11 (100%) | 0 |
| Random laws | one search | 72 | 5 (7%) | 5 (7%) | 0.122 | 45 (62%) | 35 | 21 (60%) | 33 (94%) | 10 |
| Random laws | pooled | 72 | 5 (7%) | 5 (7%) | 0.119 | 48 (67%) | 34 | 22 (65%) | 33 (97%) | 4 |

- Pooling the four fronts raises the median number of candidates from 19 to 42 and leaves the outcomes about where they were: the form is recovered in 49 runs against 51, the median error is 0.105 against 0.098, and 81 runs are concordant against 82. The pooled selection is the selection of one of the four executions in all 152 runs. Its error is lower than that of the one search by more than 0.02 in 15 runs and higher in 8.
- What changes is the number of rejected runs, 7 against 13: of the 13 runs rejected with one search, 2 are concordant and 5 discordant with the pooled candidates. The verdict is the same in 140 of the 152 runs.
- Scoring the pooled set takes a median of 55 s per run, after four searches in place of one.

### 12.13 A second evaluation: laws outside the formula class (Phase 14)

Every law of §12.11 is a short formula of the grammar of the search, so the formula class contains the law in every run. §12.11 also has two instrument strengths, homoskedastic errors, one sample size and twelve random laws that all have two constants; its primary outcome is recovery of the form, while the claim of the paper is about the function; and its only nonparametric comparison is the cross-validated sieve curve. This evaluation is designed without those limits. Its specification is the docstring of `experiments/phase14.py`, committed with the laws (`experiments/phase14/laws.json`) before the first search was run; nothing in it was changed afterwards. Trial runs made to test the code use seeds that are not in the design and are not used.

**The method** is that of §12.11, unchanged: the front of one plain search (40 iterations, maximal size 15, not seeded) with the eleven templates, each candidate refitted by GMM with the pilot robust weight, selection by $J$ + BIC + the structure term with $w = 0.5$, and the identification report with $\tau = 0.2$ and the trimmed distance.

**The laws.**

- *Outside the class*: eleven laws that no tree of the search can represent. Five are written down in the specification. Four use functions that are not operators of the search: `arctan`, $2\arctan(x - 1) + 1$; `wave`, $\log x + 0.5 \sin(2 \log x)$; `cosroot`, $\sqrt{x} + 0.4 \cos(3\sqrt{x})$; `localwave`, $\log x + 0.6 \sin(3 \log x) / (1 + \log^2 x)$. The fifth, `threeknots`, is piecewise linear with three knots, $0.5 \log x + 0.5 \max(x - 0.5, 0) - 0.4 \max(x - 2, 0) - 0.3 \max(x - 4, 0)$, which needs more nodes than the maximal size. Six are drawn from a seeded generator: $a\,t + \lambda \sum_{k=1}^{3} b_k \sin(0.8\,k\,t + \varphi_k)$ with $t = \log x$, $a \sim U(0.5, 1.5)$, $b_k \sim N(0, 1)/k$ and $\varphi_k \sim U(0, 2\pi)$, two laws for each $\lambda$ in 0.25, 0.5 and 1.0 (`smooth_025a` to `smooth_100b`); $\lambda$ measures how far the law is from a line in $\log x$.
- *New random laws*: thirty laws drawn from the grammar of the search by the generator and the filter of §12.11 (depth 3; two or three constants; at most 12 nodes; finite on a reference sample, with a standard deviation between 0.3 and 6; not affine; constants identified; not the form of an earlier law, of a random law of §12.11 or of a law already kept), from another seed: the first fifteen kept with two constants and the first fifteen with three, out of 31,404 trees drawn (`q01` to `q30`).

**The runs.** Seeds start at 200; no earlier experiment used a seed above 119.

| Laws | $n$ | Setting | Laws × seeds | Runs |
|---|---|---|---|---|
| Outside the class | 2,000 | strong: design D1 as in §12.11 ($\pi = 1$) | 11 × 10 | 110 |
| Outside the class | 2,000 | medium: D1 with $\pi = 0.3$, an intermediate instrument (first-stage $F$ of the 13 instruments of about 10 to 20) | 11 × 10 | 110 |
| Outside the class | 2,000 | het: D1 with a heteroskedastic structural error, $\mathrm{Var}(u \mid Z)$ proportional to $e^{Z}$ | 11 × 10 | 110 |
| Outside the class | 2,000 | D9: the nonlinear confounding of §12.11 | 11 × 10 | 110 |
| Outside the class | 8,000 | strong | 11 × 8 | 88 |
| New random laws | 2,000 | strong | 30 × 6 | 180 |
| All | | | | 708 |

**Primary outcomes**, for the laws outside the class, where the form cannot be recovered and recovery is therefore not an outcome:

1. The error of the selected function, the root mean square of $\hat f - f_0$ over the sample in sd of $f_0$, against that of the cross-validated sieve-2SLS curve of the same sample: the share of runs in which the method's is the smaller, with an exact two-sided sign test over runs and the same count by law, since the runs are clustered in laws; and the medians.
2. False concordance: among the runs that the report calls concordant, the share whose selected function is farther than 0.1 sd and farther than 0.2 sd from the law; and the share of runs called concordant.

**Secondary outcomes**, in all cells:

3. The same errors on a fresh sample of the design, and the error of the derivative with respect to $\log x$ on 200 points between the 5th and 95th percentiles of $x$, relative to the root mean square of the derivative of the law.
4. The error of three other estimates: the formula that the search picks by its own rule (symbolic regression without instruments); the templates alone; and a penalized sieve, a second nonparametric IV estimate: cubic B-splines in $\log x$ with $\min(K, 12)$ columns and the instruments of the run, with a penalty on the second differences of the coefficients whose weight is chosen on a grid of eight values by the held-out moment loss in 5 folds. It was written for this evaluation and tuned on no run.
5. Coverage of the law on the grid of §12.12, and mean half-width, of the sup-t sieve band at the cross-validated dimension and with two more terms, and of the band of the formula confidence set (a sampled inner approximation).
6. For the new random laws: whether a candidate has the true form, recovery of the form, and outcomes 1 to 5, by number of constants.

**Expectations written down beforehand.** On the laws outside the class the method should lose its advantage over the sieve as the law moves away from short formulas: it is expected to be the closer of the two in fewer than half of the runs for $\lambda = 1.0$, `cosroot` and `localwave`, and in more than half for $\lambda = 0.25$ and `arctan`. The share of concordant runs within 0.2 sd is expected to be below the 95% of §12.11, by an amount not predicted. For the new random laws, a recovery rate near the 6% of §12.11 is expected, lower with three constants than with two.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase14/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase14.py --part run`; `analysis.jsonl`, by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase14/summary.md`](experiments/phase14/summary.md); all 708 runs finished, none excluded). They are less favourable to the method than those of §12.11. Outside the formula class the selected formula and the cross-validated sieve are at parity (the formula is closer in 58% of runs but for 6 of 11 laws; median errors 0.17 and 0.18 sd), and the sieve is the better estimate of the derivative. Of the 200 runs reported as concordant, 80% are within 0.2 sd of the law (95% in §12.11) and 41% within 0.1: candidates that all miss the same feature of the law agree with one another. The failures are on four laws to which no candidate is close (two with a wave, the piecewise linear one and one with lam = 1: 14 of 52 concordant runs within 0.2; for the other seven laws, 147 of 148), a split read after the results. At n = 8,000, 46 of 48 concordant runs are within 0.2. For the thirty new random laws the form is recovered in none of 180 runs, the formula is closer than the sieve in 66% of runs (21 of 30 laws) and 51 of 57 concordant runs are within 0.2. Of the expectations written beforehand, one failed (`localwave`, where the formula is closer in 90% of runs), and recovery of the new laws is zero where about 6% was expected.

**Primary outcomes.**

n = 2,000, the four settings pooled: the method's error is below the sieve's in 254/440 (58%) of runs (exact two-sided sign test over runs, p = 0.00138); in a majority of the runs of 6 of 11 laws (sign test over laws, p = 1).

| Runs | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| All, n = 2,000 | 440 | 254/440 (58%) | 0.174 | 0.183 | 0.200 | 0.399 | 0.240 | 258/440 (59%) | 200/440 (45%) | 82/200 (41%) | 161/200 (80%) |
| Setting strong | 110 | 53/110 (48%) | 0.155 | 0.161 | 0.166 | 0.379 | 0.235 | 74/110 (67%) | 62/110 (56%) | 28/62 (45%) | 53/62 (85%) |
| Setting medium | 110 | 78/110 (71%) | 0.284 | 0.347 | 0.231 | 0.628 | 0.287 | 39/110 (35%) | 4/110 (4%) | 1/4 (25%) | 3/4 (75%) |
| Setting het | 110 | 72/110 (65%) | 0.169 | 0.181 | 0.229 | 0.356 | 0.240 | 71/110 (65%) | 61/110 (55%) | 21/61 (34%) | 44/61 (72%) |
| Setting D9 | 110 | 51/110 (46%) | 0.165 | 0.146 | 0.162 | 0.281 | 0.233 | 74/110 (67%) | 73/110 (66%) | 32/73 (44%) | 61/73 (84%) |
| Strong, n = 8,000 | 88 | 41/88 (47%) | 0.121 | 0.129 | 0.128 | 0.376 | 0.234 | 70/88 (80%) | 48/88 (55%) | 29/48 (60%) | 46/48 (96%) |

By law (n = 2,000, four settings pooled; `lam` is the size of the part of a drawn law that is not a line in log x):

| Law | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| arctan | 40 | 29/40 (72%) | 0.150 | 0.186 | 0.093 | 0.465 | 0.333 | 26/40 (65%) | 11/40 (28%) | 4/11 (36%) | 11/11 (100%) |
| wave | 40 | 26/40 (65%) | 0.240 | 0.249 | 0.221 | 0.432 | 0.240 | 1/40 (2%) | 16/40 (40%) | 0/16 (0%) | 1/16 (6%) |
| cosroot | 40 | 16/40 (40%) | 0.250 | 0.233 | 0.310 | 0.491 | 0.326 | 1/40 (2%) | 8/40 (20%) | 0/8 (0%) | 1/8 (12%) |
| localwave | 40 | 36/40 (90%) | 0.181 | 0.200 | 0.237 | 0.405 | 0.183 | 30/40 (75%) | 26/40 (65%) | 0/26 (0%) | 26/26 (100%) |
| threeknots | 40 | 17/40 (42%) | 0.253 | 0.191 | 0.546 | 0.490 | 0.755 | 11/40 (28%) | 17/40 (42%) | 0/17 (0%) | 9/17 (53%) |
| smooth_025a (lam = 0.25) | 40 | 37/40 (92%) | 0.037 | 0.091 | 0.165 | 0.287 | 0.041 | 40/40 (100%) | 28/40 (70%) | 28/28 (100%) | 28/28 (100%) |
| smooth_025b (lam = 0.25) | 40 | 22/40 (55%) | 0.094 | 0.113 | 0.197 | 0.379 | 0.093 | 40/40 (100%) | 20/40 (50%) | 20/20 (100%) | 20/20 (100%) |
| smooth_050a (lam = 0.5) | 40 | 18/40 (45%) | 0.078 | 0.078 | 0.125 | 0.266 | 0.079 | 40/40 (100%) | 24/40 (60%) | 22/24 (92%) | 24/24 (100%) |
| smooth_050b (lam = 0.5) | 40 | 25/40 (62%) | 0.104 | 0.116 | 0.149 | 0.335 | 0.108 | 39/40 (98%) | 25/40 (62%) | 8/25 (32%) | 25/25 (100%) |
| smooth_100a (lam = 1.0) | 40 | 11/40 (28%) | 0.262 | 0.219 | 0.209 | 0.363 | 0.549 | 5/40 (12%) | 11/40 (28%) | 0/11 (0%) | 3/11 (27%) |
| smooth_100b (lam = 1.0) | 40 | 17/40 (42%) | 0.176 | 0.168 | 0.152 | 0.303 | 0.294 | 25/40 (62%) | 14/40 (35%) | 0/14 (0%) | 13/14 (93%) |

**Secondary outcomes.** Laws outside the class: secondary outcomes

| Runs | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| All, n = 2,000 | 440 | 0.177 | 0.187 | 0.205 | 0.431 | 0.334 | 0.546 | 202/440 (46%); 0.280 | 371/440 (84%); 0.897 | 134/440 (30%); 0.177 |
| Setting strong | 110 | 0.170 | 0.167 | 0.169 | 0.387 | 0.291 | 0.611 | 38/110 (35%); 0.170 | 90/110 (82%); 0.557 | 27/110 (25%); 0.145 |
| Setting medium | 110 | 0.268 | 0.325 | 0.230 | 0.524 | 0.437 | 0.471 | 93/110 (85%); 0.726 | 108/110 (98%); 1.356 | 81/110 (74%); 0.760 |
| Setting het | 110 | 0.169 | 0.189 | 0.223 | 0.422 | 0.335 | 0.636 | 31/110 (28%); 0.243 | 83/110 (75%); 0.892 | 10/110 (9%); 0.153 |
| Setting D9 | 110 | 0.174 | 0.147 | 0.168 | 0.396 | 0.268 | 0.537 | 40/110 (36%); 0.169 | 90/110 (82%); 0.608 | 16/110 (15%); 0.132 |
| Strong, n = 8,000 | 88 | 0.120 | 0.135 | 0.130 | 0.334 | 0.249 | 0.483 | 12/88 (14%); 0.105 | 54/88 (61%); 0.326 | 4/88 (5%); 0.071 |

| Law | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| arctan | 40 | 0.150 | 0.192 | 0.093 | 0.447 | 0.385 | 0.191 | 22/40 (55%); 0.321 | 32/40 (80%); 1.028 | 19/40 (48%); 0.243 |
| wave | 40 | 0.242 | 0.254 | 0.221 | 0.683 | 0.669 | 0.652 | 14/40 (35%); 0.337 | 35/40 (88%); 1.058 | 5/40 (12%); 0.176 |
| cosroot | 40 | 0.256 | 0.232 | 0.321 | 0.769 | 0.716 | 0.780 | 13/40 (32%); 0.451 | 31/40 (78%); 1.419 | 11/40 (28%); 0.490 |
| localwave | 40 | 0.181 | 0.203 | 0.239 | 0.590 | 0.597 | 0.717 | 9/40 (22%); 0.224 | 22/40 (55%); 0.833 | 11/40 (28%); 0.181 |
| threeknots | 40 | 0.256 | 0.184 | 0.543 | 0.513 | 0.302 | 1.459 | 29/40 (72%); 0.310 | 37/40 (92%); 1.193 | 9/40 (22%); 0.218 |
| smooth_025a | 40 | 0.039 | 0.086 | 0.170 | 0.081 | 0.125 | 0.511 | 26/40 (65%); 0.184 | 37/40 (92%); 0.768 | 28/40 (70%); 0.115 |
| smooth_025b | 40 | 0.093 | 0.110 | 0.202 | 0.223 | 0.218 | 0.453 | 20/40 (50%); 0.231 | 36/40 (90%); 0.946 | 12/40 (30%); 0.149 |
| smooth_050a | 40 | 0.078 | 0.075 | 0.127 | 0.134 | 0.129 | 0.443 | 16/40 (40%); 0.110 | 36/40 (90%); 0.590 | 12/40 (30%); 0.108 |
| smooth_050b | 40 | 0.104 | 0.111 | 0.150 | 0.202 | 0.214 | 0.397 | 14/40 (35%); 0.178 | 35/40 (88%); 0.851 | 13/40 (32%); 0.130 |
| smooth_100a | 40 | 0.263 | 0.218 | 0.215 | 0.627 | 0.299 | 0.511 | 24/40 (60%); 0.460 | 37/40 (92%); 0.976 | 4/40 (10%); 0.211 |
| smooth_100b | 40 | 0.176 | 0.175 | 0.148 | 0.386 | 0.307 | 0.412 | 15/40 (38%); 0.246 | 33/40 (82%); 0.810 | 10/40 (25%); 0.152 |

Verdict against the error of the selected function (n = 2,000):

| Verdict | N | Median error | Within 0.1 | Within 0.2 |
|---|---|---|---|---|
| concordant | 200 | 0.112 | 82/200 (41%) | 161/200 (80%) |
| discordant | 170 | 0.242 | 28/170 (16%) | 69/170 (41%) |
| rejected | 70 | 0.241 | 12/70 (17%) | 28/70 (40%) |

**The thirty new random laws.** Thirty new random laws of the grammar

| Laws | N | A candidate has the true form | Form recovered | Laws recovered in at least one run |
|---|---|---|---|---|
| All | 180 | 8/180 (4%) | 0/180 (0%) | 0 of 30 |
| Two constants | 90 | 6/90 (7%) | 0/90 (0%) | 0 of 15 |
| Three constants | 90 | 2/90 (2%) | 0/90 (0%) | 0 of 15 |

| Laws | N | Method closer than sieve | Median error: method | sieve | penalized sieve | own pick | templates | Method within 0.2 | Concordant | of which within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 180 | 119/180 (66%) | 0.176 | 0.217 | 0.251 | 0.833 | 0.244 | 100/180 (56%) | 57/180 (32%) | 33/57 (58%) | 51/57 (89%) |
| Two constants | 90 | 49/90 (54%) | 0.131 | 0.144 | 0.200 | 0.655 | 0.194 | 57/90 (63%) | 36/90 (40%) | 21/36 (58%) | 32/36 (89%) |
| Three constants | 90 | 70/90 (78%) | 0.208 | 0.275 | 0.299 | 1.031 | 0.334 | 43/90 (48%) | 21/90 (23%) | 12/21 (57%) | 19/21 (90%) |

| Laws | N | Fresh sample, median error: method | sieve | penalized sieve | Derivative, median error: method | sieve | penalized sieve | Sieve band (cv): covers; half-width | Sieve band (J + 2) | Formula band |
|---|---|---|---|---|---|---|---|---|---|---|
| All | 180 | 0.177 | 0.221 | 0.261 | 0.316 | 0.392 | 0.526 | 90/180 (50%); 0.348 | 164/180 (91%); 0.923 | 129/180 (72%); 0.421 |
| Two constants | 90 | 0.124 | 0.159 | 0.204 | 0.222 | 0.282 | 0.472 | 51/90 (57%); 0.308 | 85/90 (94%); 0.818 | 74/90 (82%); 0.394 |
| Three constants | 90 | 0.204 | 0.286 | 0.297 | 0.338 | 0.484 | 0.631 | 39/90 (43%); 0.374 | 79/90 (88%); 1.005 | 55/90 (61%); 0.519 |

### 12.14 A third evaluation: the report with a reduced-form check (Phase 15)

In §12.13, 39 of the 200 concordant runs on laws outside the formula class have a selected function farther than 0.2 sd from the law. The report compares candidates with one another, so when every short formula misses the same feature of the law it reports their agreement on a function that is not the law. This evaluation tests the report with a check that does not depend on the candidates. Its specification is the docstring of `experiments/phase15.py`, committed and pushed with the laws (`experiments/phase15/laws.json`) and the check (`src/symiv/reduced_form.py`) before the first search was run (commit `a31acce`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used.

**The check** (`symiv.reduced_form.control_function_deviation`; `tests/test_reduced_form.py`). Let $V$ be the residual of a first-stage regression of $\log X$ on a spline in $Z$. Under the control-function condition $E[u \mid X, Z] = h(V)$ (Newey, Powell and Vella 1999), the residual of the true structural function satisfies $E[y - f_0(X) \mid X, Z] = h(V)$: given $V$, nothing in $X$ is left. The check regresses the residual of the selected formula, at its selected constants, on a cubic spline in $\log X$ (6 columns) after partialling out the first-stage basis (8 spline columns in the instrument, with a constant), a spline in $V$ (6 columns) and the gradient of the formula in its constants, which absorbs the estimation error of the constants. The **deviation** is the root mean square of what the spline in $\log X$ still explains, corrected for the noise of its own coefficients, in sd of the fitted function; the function also returns a heteroskedasticity-robust Wald statistic that it is zero. The conditional mean that the check uses is estimated at the rate of a regression and not at that of an ill-posed inverse problem. The condition is stronger than the conditional moment restriction that the instruments give: where it fails the check can find a deviation that is not there. It is a diagnostic that can only withhold a verdict, no estimate is built on it, and it is defined for one regressor.

**The amended verdict** is concordant if the report of the method says concordant and the deviation is at most 0.10, half the report's threshold $\tau = 0.2$; otherwise the run is not concordant.

**How the rule was chosen.** The check, its spline dimensions and the threshold were chosen on the saved runs of §12.11 and §12.13, after §12.13 was read. `experiments/phase15_exploration.py` computes the deviation again for the selected formula of every one-regressor run of the two evaluations (1,396 runs: 688 and 708), from the stored candidates and the regenerated samples ([`experiments/phase15/exploration.md`](experiments/phase15/exploration.md), records in `exploration.jsonl`). These counts are exploratory and are not evidence for the rule, which this evaluation tests on new laws and new samples:

| Runs | N | Concordant, report alone | of which within 0.2 | Kept with deviation ≤ 0.10 | of which within 0.2 |
|---|---|---|---|---|---|
| §12.11, one regressor | 688 | 371 | 352 | 348 | 343 |
| §12.13, laws outside the class, n = 2,000 | 440 | 200 | 161 | 113 | 111 |
| §12.13, laws outside the class, n = 8,000 | 88 | 48 | 46 | 42 | 42 |
| §12.13, new random laws | 180 | 57 | 51 | 51 | 48 |

The same file has the thresholds 0.05, 0.15 and 0.20 and the Wald test at the 5% level, which keeps 171 of the 371 concordant runs of §12.11 and 1 of the 200 of §12.13 and was judged too strict.

**The method** is that of §12.11 and §12.13, unchanged: the front of one plain search per run with the eleven templates, the same selection and the same report.

**The laws**, none used in an earlier experiment.

- *Outside the class*: twelve laws that no tree of the search can represent. Four are written down in the specification: `atanlog`, $1.5 \arctan(2 \log x)$; `fastwave`, $\log x + 0.3 \sin(4 \log x)$; `ratiowave`, $2x/(1 + x) + 0.3 \cos(2 \log x)$; `twokinks`, $0.8 \log x + 0.6 \max(\log x - 0.5, 0) - 0.9 \max(\log x + 1, 0)$. Eight are drawn from the family of §12.13, $a\,t + \lambda \sum_{k=1}^{3} b_k \sin(0.8\,k\,t + \varphi_k)$ with $t = \log x$, two for each $\lambda$ in 0.25, 0.5, 1.0 and 1.5 (`wave_025a` to `wave_150b`), with generator seed 20261215.
- *Textbook laws*: the four one-regressor laws of the main grid (`log`, `power`, `kink`, `saturation`), to measure what the check costs where the form of the law is among the candidates.

**The runs.** All at $n = 2000$, seeds 300 to 307; no earlier experiment used a seed between 210 and 899.

| Setting | Design | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|
| strong | D1 | holds | 16 × 8 | 128 |
| het | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | fails: $E[u \mid X, Z]$ depends on $Z$ beyond $V$ | 16 × 8 | 128 |
| D9 | nonlinear confounding | holds, with a nonlinear $h$ | 16 × 8 | 128 |
| D2 | heteroskedastic first stage | fails by design | 16 × 8 | 128 |
| All | | | | 512 (384 on laws outside the class, 128 on textbook laws) |

**Primary outcomes**, for the laws outside the class:

1. Among the runs concordant under the amended verdict, the share whose selected function is within 0.2 sd of the law, and within 0.1, next to the same share among the runs concordant under the report alone.
2. The cost: the number of runs concordant under the report alone and within 0.2 sd that the amended verdict does not call concordant.

**Secondary outcomes**: 1 and 2 by setting, by law and for the textbook laws; for the textbook laws, the runs in which the form is recovered and the amended verdict is withheld; the error of the selected function against that of the cross-validated sieve curve (share of runs and of laws in which the method is the closer), as a replication of the primary outcome of §12.13; and the amended verdict with the Wald test at the 5% level ($p \ge 0.05$) in place of the threshold on the deviation.

**Expectations written down beforehand.** For the laws outside the class, at least 95% of the runs concordant under the amended verdict within 0.2 sd, against 85% or less under the report alone, and the amended verdict keeping between half and three quarters of the report's concordant runs that are within 0.2. For the textbook laws, the amended verdict keeping at least 90% of the report's concordant runs in the settings strong and D9, and fewer in het and D2, where the condition behind the check fails, by an amount not predicted. No clear advantage of the formula or of the sieve for the laws outside the class, as in §12.13.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase15/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase15.py --part run`; `analysis.jsonl` (per run: the verdict of the report, the first-stage $F$, the errors of the method and of the sieve curve, and the deviation with its Wald statistic), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification; `exploration.jsonl` and `exploration.md`, by `phase15_exploration.py`; `enigh_check.json` and `enigh_check.md`, by `phase15_enigh.py`.

**Results** ([`experiments/phase15/summary.md`](experiments/phase15/summary.md); all 512 runs finished, none excluded). On the laws outside the class the report alone calls 201 of 384 runs concordant, and 155 of them (77%) are within 0.2 sd of the law. The amended verdict calls 101 concordant, and 98 of them (97%) are within 0.2. The check withholds 43 of the 46 wrong positive verdicts and 57 of the 155 right ones. Its cost is concentrated where its condition fails: it withholds 26 of the 33 right verdicts under the heteroskedastic error and 24 of 40 in D2, against 3 of 41 under strong instruments and 4 of 41 in D9. Of the expectations written beforehand, one failed: on the textbook laws the check was expected to keep fewer verdicts in D2 and kept all 21.

**Primary outcomes.** Laws outside the class:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 101 | 35/101 (35%) | 98/101 (97%) | 57 | 43 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 38 | 15/38 (39%) | 38/38 (100%) | 3 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 7 | 6/7 (86%) | 7/7 (100%) | 26 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 38 | 13/38 (34%) | 37/38 (97%) | 4 | 9 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 18 | 1/18 (6%) | 16/18 (89%) | 24 | 16 |

By law (four settings pooled; `lam` is the size of the part of a drawn law that is not a line in log x):

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 32 | 17 | 0/17 (0%) | 16/17 (94%) | 10 | 0/10 (0%) | 10/10 (100%) | 6 | 1 |
| fastwave | 32 | 31 | 0/31 (0%) | 31/31 (100%) | 15 | 0/15 (0%) | 15/15 (100%) | 16 | 0 |
| ratiowave | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| twokinks | 32 | 0 | – | – | 0 | – | – | 0 | 0 |
| wave_025a (lam = 0.25) | 32 | 26 | 18/26 (69%) | 26/26 (100%) | 24 | 18/24 (75%) | 24/24 (100%) | 2 | 0 |
| wave_025b (lam = 0.25) | 32 | 28 | 28/28 (100%) | 28/28 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 12 | 0 |
| wave_050a (lam = 0.5) | 32 | 24 | 1/24 (4%) | 24/24 (100%) | 20 | 1/20 (5%) | 20/20 (100%) | 4 | 0 |
| wave_050b (lam = 0.5) | 32 | 29 | 0/29 (0%) | 29/29 (100%) | 13 | 0/13 (0%) | 13/13 (100%) | 16 | 0 |
| wave_100a (lam = 1.0) | 32 | 7 | 0/7 (0%) | 1/7 (14%) | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 4 |
| wave_100b (lam = 1.0) | 32 | 24 | 0/24 (0%) | 0/24 (0%) | 0 | – | – | 0 | 24 |
| wave_150a (lam = 1.5) | 32 | 9 | 0/9 (0%) | 0/9 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 8 |
| wave_150b (lam = 1.5) | 32 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

- The 3 wrong verdicts that the amendment leaves are on `wave_100a` (two, in D2) and `wave_150a` (one, in D9).
- The wrong positive verdicts of the report alone are on the four laws with $\lambda \ge 1$, with one on `atanlog`. For those four laws the selected formula is within 0.2 sd of the law in 4 of 128 runs, the report alone calls 46 runs concordant, and 1 of the 46 is within 0.2.
- The 101 runs concordant under the amended verdict come from 8 of the 12 laws; no run on `ratiowave` or `twokinks` is concordant under either verdict.
- Where the control-function condition fails the amended verdict is rarely given on these laws: 7 of 96 runs under the heteroskedastic error and 18 of 96 in D2, against 38 of 96 in each of the other two settings.

**Secondary outcomes.** The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 67 | 65/67 (97%) | 67/67 (100%) | 10 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 19 | 18/19 (95%) | 19/19 (100%) | 1 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 10 | 9/10 (90%) | 10/10 (100%) | 9 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 0 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 21 | 21/21 (100%) | 21/21 (100%) | 0 | 0 |

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| log | 32 | 31 | 31/31 (100%) | 31/31 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 7 | 0 |
| power | 32 | 29 | 29/29 (100%) | 29/29 (100%) | 29 | 29/29 (100%) | 29/29 (100%) | 0 | 0 |
| kink | 32 | 18 | 13/18 (72%) | 17/18 (94%) | 14 | 12/14 (86%) | 14/14 (100%) | 3 | 1 |
| saturation | 32 | 0 | – | – | 0 | – | – | 0 | 0 |

Runs in which the form is recovered, and how many of them the amendment withholds among those the report calls concordant:

| Setting | Form recovered | of which concordant, report alone | of which withheld by the amendment |
|---|---|---|---|
| Setting strong | 26 | 18 | 0 |
| Setting het | 24 | 17 | 8 |
| Setting D9 | 27 | 17 | 0 |
| Setting D2 | 28 | 20 | 0 |

- On the textbook laws the report alone calls 78 runs concordant, 77 of them within 0.2; the amended verdict calls 67 concordant, all within 0.2 and 65 within 0.1. It keeps 19 of 20 under strong instruments, 10 of 20 under the heteroskedastic error, 17 of 17 in D9 and 21 of 21 in D2.
- Among the runs in which the form is recovered and the report is concordant, the check withholds 8 of 17 under the heteroskedastic error and none of 55 in the other three settings.

The method against the cross-validated sieve curve:

| Runs | N | Method closer than sieve | Laws with a majority of runs | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 181/384 (47%) | 4 of 12 | 0.284 | 0.242 | 0.235 |
| Textbook laws | 128 | 120/128 (94%) | 4 of 4 | 8.99e-27 | 0.021 | 0.107 |

The amendment with the Wald test at 5% in place of the threshold:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class | 384 | 201 | 47/201 (23%) | 155/201 (77%) | 14 | 0/14 (0%) | 14/14 (100%) | 141 | 46 |
| Setting strong | 96 | 51 | 15/51 (29%) | 41/51 (80%) | 8 | 0/8 (0%) | 8/8 (100%) | 33 | 10 |
| Setting het | 96 | 41 | 12/41 (29%) | 33/41 (80%) | 0 | – | – | 33 | 8 |
| Setting D9 | 96 | 51 | 13/51 (25%) | 41/51 (80%) | 6 | 0/6 (0%) | 6/6 (100%) | 35 | 10 |
| Setting D2 | 96 | 58 | 7/58 (12%) | 40/58 (69%) | 0 | – | – | 40 | 18 |
| Textbook laws | 128 | 78 | 73/78 (94%) | 77/78 (99%) | 33 | 33/33 (100%) | 33/33 (100%) | 44 | 1 |
| Setting strong | 32 | 20 | 18/20 (90%) | 20/20 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 3 | 0 |
| Setting het | 32 | 20 | 17/20 (85%) | 19/20 (95%) | 2 | 2/2 (100%) | 2/2 (100%) | 17 | 1 |
| Setting D9 | 32 | 17 | 17/17 (100%) | 17/17 (100%) | 14 | 14/14 (100%) | 14/14 (100%) | 3 | 0 |
| Setting D2 | 32 | 21 | 21/21 (100%) | 21/21 (100%) | 0 | – | – | 21 | 0 |

- With the test in place of the threshold, 14 runs on the laws outside the class are concordant, all within 0.2, and 33 of the 78 on the textbook laws: the test is too strict to serve as the rule, as the exploration had found.

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| Laws outside the class: at least 95% of the runs concordant under the amended verdict within 0.2 sd | 98 of 101 (97%) | held |
| 85% or less under the report alone | 155 of 201 (77%) | held |
| The amended verdict keeps between half and three quarters of the report's concordant runs within 0.2 | 98 of 155 (63%) | held |
| Textbook laws: at least 90% of the report's concordant runs kept in strong and D9 | 19 of 20 (95%) and 17 of 17 (100%) | held |
| Fewer kept in het | 10 of 20 | held |
| Fewer kept in D2 | 21 of 21 | failed |
| No clear advantage of the formula or of the sieve outside the class | closer in 181 of 384 runs (47%), 4 of 12 laws, p = 0.28; medians 0.242 and 0.235 | held |

**What this evaluation does not show.** The threshold is one value, chosen on the earlier runs and tested once. There is one sample size and one regressor. The runs are clustered in 12 laws, and the 101 runs concordant under the amended verdict come from 8 of them. The amended verdict was not tried with an intermediate-strength instrument or with dependent data (§12.15 adds a second sample size and an intermediate instrument, and §12.16 thirty-two new laws). Where the control-function condition fails the amended verdict is rarely given (7 of 96 runs under the heteroskedastic error on the laws outside the class), so its reliability there rests on few runs, and its cost is high: the check cannot tell a formula that misses structure from a failure of its own condition.

**The check on the Engel curves of ENIGH 2022** (`experiments/phase15_enigh.py`, [`experiments/phase15/enigh_check.md`](experiments/phase15/enigh_check.md); computed after the results above were read, not pre-specified). The deviation is computed for the 24 selections of the method of §12.11 (eight shares, three samples) and for those of the larger candidate set, with log expenditure as the regressor and log household wages as the instrument; it is not clustered by sampling unit, which the point value does not depend on. Of the method's 8 concordant verdicts, 5 have a deviation of at most 0.10: food at home in all three samples, and communications and public transport for households with children. Three do not: food away from home on all households and on households without children, and clothing on households without children, with deviations of 0.12 to 0.17. For food at home on all households the deviation is 0.026 for the method's formula and 0.031 for the formula of opposite curvature that the larger candidate set selects: both pass, and the check, which is about the function, does not choose between the two forms.

### 12.15 A fourth evaluation: the amended verdict at a larger sample and with an intermediate instrument (Phase 16)

§12.14 tests the amended verdict at one sample size, $n = 2000$, with strong instruments. It leaves three questions: whether the rule holds with four times the sample, whether its cost under a heteroskedastic error (26 of 33 right verdicts withheld in §12.14) falls with the sample, and what the amended verdict does with an instrument of intermediate strength. This evaluation answers them on new samples. Its specification is the docstring of `experiments/phase16.py`, committed and pushed before the first search was run (commit `50135b9`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used.

**The method, the check and the rule** are those of §12.14, unchanged, the threshold 0.10 included: the front of one plain search per run with the eleven templates, the same selection and the same report, and the amended verdict, concordant if the report says concordant and the control-function deviation of the selected formula is at most 0.10.

**The laws** are the sixteen of §12.14 (`experiments/phase15/laws.json`): the twelve outside the class and the four textbook laws. They are not new; the samples are. No law is added or dropped.

**The runs.** Seeds 400 to 405, which no earlier experiment used.

| Cell | Design | $n$ | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|---|
| `strong8` | D1 | 8,000 | holds | 16 × 6 | 96 |
| `het8` | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | 8,000 | fails | 16 × 6 | 96 |
| `medium2` | D1 with the first-stage coefficient 0.3 (`pi = 0.3`), the intermediate instrument of §12.13 | 2,000 | holds | 16 × 6 | 96 |
| `medium8` | the same | 8,000 | holds | 16 × 6 | 96 |
| All | | | | | 384 (288 on laws outside the class, 96 on textbook laws) |

**Primary outcome**, for the laws outside the class: among the runs concordant under the amended verdict, the share whose selected function is within 0.2 sd of the law, pooled over the four cells, next to the same share under the report alone.

**Secondary outcomes**: the same by cell and for the textbook laws; the cost (runs concordant under the report alone and within 0.2 that the amended verdict withholds) by cell; the number of runs in which the amended verdict is given, by cell; the method against the cross-validated sieve.

**Expectations written down beforehand.**

1. Pooled over the four cells, at least 95% of the runs concordant under the amended verdict are within 0.2 sd.
2. `strong8`: the amended verdict keeps at least 80% of the report's concordant runs that are within 0.2 (in §12.14, at $n = 2000$, 38 of 41).
3. `het8`: the cost does not go away with the sample, since the deviation that the failed condition produces is not sampling noise: the amended verdict keeps fewer than half of the report's concordant runs within 0.2.
4. `medium2`: the report is seldom concordant (in §12.13, 4 of 110 runs), so the amended verdict is given in fewer than 10% of runs. `medium8`: it is given more often than in `medium2`. Its accuracy in these two cells is not predicted beyond expectation 1.
5. Textbook laws: the amended verdict keeps at least 90% of the report's concordant runs in `strong8` and fewer in `het8`.

Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase16/`: `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase16.py --part run`; `analysis.jsonl` (per run, with the fields of `phase15/analysis.jsonl`: the verdict of the report, the first-stage $F$, the errors of the method and of the sieve curve, and the deviation with its Wald statistic), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase16/summary.md`](experiments/phase16/summary.md); all 384 runs finished, none excluded). On the laws outside the class the report alone calls 96 of 288 runs concordant, and 70 of them (73%) are within 0.2 sd of the law. The amended verdict calls 53 concordant, and 50 of them (94%) are within 0.2. The check withholds 23 of the 26 wrong positive verdicts and 20 of the 70 right ones, 19 of the 20 under the heteroskedastic error. **The first expectation failed, by one run**: 50 of 53 is 94%, and 95% needed 51. The other four held.

**Primary outcome.** Laws outside the class:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 288 | 96 | 22/96 (23%) | 70/96 (73%) | 53 | 20/53 (38%) | 50/53 (94%) | 20 | 23 |
| Cell strong8 | 72 | 46 | 13/46 (28%) | 32/46 (70%) | 33 | 13/33 (39%) | 31/33 (94%) | 1 | 12 |
| Cell het8 | 72 | 36 | 9/36 (25%) | 26/36 (72%) | 7 | 7/7 (100%) | 7/7 (100%) | 19 | 10 |
| Cell medium2 | 72 | 2 | 0/2 (0%) | 2/2 (100%) | 2 | 0/2 (0%) | 2/2 (100%) | 0 | 0 |
| Cell medium8 | 72 | 12 | 0/12 (0%) | 10/12 (83%) | 11 | 0/11 (0%) | 10/11 (91%) | 0 | 1 |

By law (four cells pooled):

| Law | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| atanlog | 24 | 9 | 1/9 (11%) | 7/9 (78%) | 4 | 1/4 (25%) | 4/4 (100%) | 3 | 2 |
| fastwave | 24 | 14 | 0/14 (0%) | 13/14 (93%) | 8 | 0/8 (0%) | 7/8 (88%) | 6 | 0 |
| ratiowave | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| twokinks | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 1 |
| wave_025a | 24 | 12 | 11/12 (92%) | 12/12 (100%) | 12 | 11/12 (92%) | 12/12 (100%) | 0 | 0 |
| wave_025b | 24 | 13 | 7/13 (54%) | 13/13 (100%) | 11 | 5/11 (45%) | 11/11 (100%) | 2 | 0 |
| wave_050a | 24 | 11 | 3/11 (27%) | 11/11 (100%) | 10 | 3/10 (30%) | 10/10 (100%) | 1 | 0 |
| wave_050b | 24 | 11 | 0/11 (0%) | 11/11 (100%) | 5 | 0/5 (0%) | 5/5 (100%) | 6 | 0 |
| wave_100a | 24 | 2 | 0/2 (0%) | 0/2 (0%) | 0 | – | – | 0 | 2 |
| wave_100b | 24 | 9 | 0/9 (0%) | 1/9 (11%) | 0 | – | – | 1 | 8 |
| wave_150a | 24 | 5 | 0/5 (0%) | 2/5 (40%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 2 |
| wave_150b | 24 | 6 | 0/6 (0%) | 0/6 (0%) | 0 | – | – | 0 | 6 |

- The 3 wrong verdicts that the amendment leaves are on three laws: `twokinks` and `wave_150a` in `strong8` (errors of 0.21 and 0.23 sd) and `fastwave` in `medium8` (0.20). Their deviations are 0.04 to 0.08 (computed from `analysis.jsonl`; the summary does not list the runs).
- Four times the sample does not make the report alone reliable on these laws: in `strong8` 14 of its 46 positive verdicts are farther than 0.2 sd from the law. The check withholds 12 of the 14 and 1 of the 32 right ones.
- Under the heteroskedastic error the cost does not fall with the sample: the check withholds 19 of the 26 right verdicts of `het8` (26 of 33 in §12.14 at $n = 2000$), and all 10 wrong ones.
- With the intermediate instrument the report is seldom concordant, in 2 of 72 runs at $n = 2000$ and 12 of 72 at $n = 8000$, and the check changes one of those 14 verdicts, a wrong one that it withholds. None of the 12 right verdicts of these two cells is within 0.1 sd of the law.
- The 53 runs concordant under the amended verdict come from 8 of the 12 laws.

**Secondary outcomes.** The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the amendment | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 96 | 50 | 50/50 (100%) | 50/50 (100%) | 36 | 36/36 (100%) | 36/36 (100%) | 14 | 0 |
| Cell strong8 | 24 | 20 | 20/20 (100%) | 20/20 (100%) | 20 | 20/20 (100%) | 20/20 (100%) | 0 | 0 |
| Cell het8 | 24 | 21 | 21/21 (100%) | 21/21 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 14 | 0 |
| Cell medium2 | 24 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) | 0 | 0 |
| Cell medium8 | 24 | 8 | 8/8 (100%) | 8/8 (100%) | 8 | 8/8 (100%) | 8/8 (100%) | 0 | 0 |

- On the textbook laws every concordant run, under either verdict, is within 0.1 sd of the law. Outside `het8` the check withholds none of 29 concordant runs. In `het8` it withholds 14 of 21, and in all 21 the selected formula has the form of the law; 6 of the 7 that it keeps are on the power law (the last two counts are computed from `analysis.jsonl`).

First-stage $F$ and the method against the cross-validated sieve curve, laws outside the class:

| Cell | N | Median first-stage F | Method closer than sieve | Sign test over runs, p | Median error: method | sieve |
|---|---|---|---|---|---|---|
| All | 288 | 222 | 137/288 (48%) | 0.444 | 0.265 | 0.270 |
| Cell strong8 | 72 | 413 | 23/72 (32%) | 0.00294 | 0.157 | 0.152 |
| Cell het8 | 72 | 413 | 35/72 (49%) | 0.906 | 0.193 | 0.238 |
| Cell medium2 | 72 | 16 | 45/72 (62%) | 0.0444 | 0.338 | 0.461 |
| Cell medium8 | 72 | 36 | 34/72 (47%) | 0.724 | 0.316 | 0.320 |

- Pooled, neither is ahead: the method is the closer in 137 of 288 runs (48%, p = 0.44). The cells differ: in `strong8` the sieve is the closer in 49 of 72 runs (p = 0.003), and in `medium2` the method is, in 45 of 72 (p = 0.04). On the textbook laws the method is the closer in 85 of 96 runs (computed from `analysis.jsonl`; the summary has this comparison for the laws outside the class only).

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| 1. Laws outside the class, four cells pooled: at least 95% of the runs concordant under the amended verdict within 0.2 sd | 50 of 53 (94%) | failed, by one run |
| 2. `strong8`: at least 80% of the report's concordant runs within 0.2 kept | 31 of 32 (97%) | held |
| 3. `het8`: fewer than half of the report's concordant runs within 0.2 kept | 7 of 26 (27%) | held |
| 4. `medium2`: the amended verdict given in fewer than 10% of runs; more often in `medium8` | 2 of 72 (3%); 11 of 72 (15%) | held |
| 5. Textbook laws: at least 90% of the report's concordant runs kept in `strong8`, fewer in `het8` | 20 of 20 (100%); 7 of 21 (33%) | held |

**The two evaluations of the amended verdict together.** The sum is made after both results were read and is not a pre-specified outcome. On the laws outside the class, over §12.14 and this section, the amended verdict is concordant in 154 runs (101 and 53), of which 148 (98 and 50) are within 0.2 sd of the law, where the report alone is concordant in 297 runs with 225 within 0.2. The check withholds 66 of the 72 wrong positive verdicts and 77 of the 225 right ones, 69 of the 77 in the three cells in which its condition fails (26 and 24 in §12.14, 19 here). The rate that the two evaluations support for the amended verdict is the pooled one, about 19 in 20, and not the 97% of §12.14 alone. Both are rates on the same twelve laws; on the thirty-two new laws of §12.16 the share is 301 of 347 (87%).

**Other thresholds**, read after the results and not pre-specified (computed from `analysis.jsonl`): at 0.05, 0.15 and 0.20 the amended verdict would be given in 13, 61 and 71 of the 288 runs on the laws outside the class, of which 12, 54 and 56 are within 0.2 sd.

**What this evaluation does not show.** The laws are those of §12.14, so the two evaluations of the amended verdict share their twelve laws outside the class, and the runs are clustered in them. The threshold is the one value chosen on the earlier runs. There is one regressor, and the check is defined for one regressor only. With the intermediate instrument the amended verdict is given in 13 of 144 runs on the laws outside the class, so its accuracy there rests on few runs; a weak instrument and dependent data were not tried. §12.16 tests the rule on laws that neither evaluation used.

### 12.16 A fifth evaluation: the amended verdict on thirty-two new laws, against four baselines (Phase 17)

§12.14 and §12.15 test the amended verdict on the same twelve laws outside the class, eight of them from one family, against one nonparametric baseline, with one candidate set and one search per run. This evaluation asks what they leave open: whether the rate at which the amended verdict is right holds on laws of other kinds that played no part in any earlier evaluation, by law and not only by run; how the selected formula compares with a penalized sieve, a kernel estimator and a control-function regression; what the other candidate sets and a repetition of the search change outside the formula class; and how often the selected formula comes with no positive verdict. Its specification is the docstring of `experiments/phase17.py`, committed and pushed with the laws before the first search was run (commit `eac0cc4`); nothing in it was changed afterwards. Trial runs made to test the code use seeds of 900 and above, which are not in the design, and are not used. Two studies specified in the same commit follow the results: the size of the test behind the report, and the sensitivity of the output to three tuning constants. A third, on the use of the output in the ENIGH application, was not pre-specified and is at the end.

**The method, the check and the rule** are those of §12.14, unchanged, the threshold 0.10 included: the front of one plain search per run with the eleven templates, the same selection and the same report, and the amended verdict, concordant if the report says concordant and the control-function deviation of the selected formula is at most 0.10.

**The laws.** Thirty-two laws that no tree of the search can represent, drawn once by `phase17.py --part laws` with the generator seed 20261220 and no screening (`experiments/phase17/laws.json`), eight from each of four families, each built on an operator that the search does not have. With $t = \log x$:

| Family | Form | Laws |
|---|---|---|
| `wave` | $a\,t + \sum_{k=1}^{3} \lambda\, b_k \sin(0.8\,k\,t + \varphi_k)$ | two for each $\lambda$ in 0.25, 0.5, 1 and 1.5; the family of §12.13 and §12.14, with new draws |
| `step` | $a\,t + b_1 \arctan(s_1 (t - c_1)) + b_2 \arctan(s_2 (t - c_2))$ | eight; smooth steps in $\log x$ |
| `level` | $a \sqrt{x} + b \arctan(s\,(x - c))$ | eight; a step in $x$, not in $\log x$ |
| `bump` | $a\,t + b \cos(\omega t + \varphi) / (1 + (t - c)^2)$ | eight; a local oscillation |

The four textbook laws (log, power, kink, saturation) are run as well, to measure what the check costs where the form of the law is among the candidates. In the records the drawn laws carry the prefix `p17_`.

**The runs.** Seeds 500 to 504, which no earlier experiment used.

| Cell | Design | $n$ | Control-function condition | Laws × seeds | Runs |
|---|---|---|---|---|---|
| `strong` | D1 | 2,000 | holds | 36 × 5 | 180 |
| `D9` | D9, nonlinear confounding | 2,000 | holds, with a nonlinear control function | 36 × 5 | 180 |
| `D7` | D7, a uniform instrument and Student-$t(5)$ shocks | 2,000 | holds; not used for the check before | 36 × 5 | 180 |
| `D8` | D8, the first stage in $Z^2$ and not in $Z$ | 2,000 | holds; not used for the check before | 36 × 5 | 180 |
| `het` | D1 with the heteroskedastic structural error of §12.13 (`het = 0.5`) | 2,000 | fails | 36 × 5 | 180 |
| `D2` | D2, a heteroskedastic first stage | 2,000 | fails | 36 × 5 | 180 |
| `strong8` | D1 | 8,000 | holds; not used for these laws before | 36 × 5 | 180 |
| All | | | | | 1,260 (1,120 on laws outside the class, 140 on textbook laws) |

Every run of `strong` on a law outside the class is searched and scored a second time on the same sample (160 runs, `grid = rep` in the records), which makes 1,420 runs. In `strong` and `D9`, for the laws outside the class, a second front is searched by distilling the cross-validated sieve curve, as in §12.11 (320 runs), so that four candidate sets can be compared: (c) the plain front with the templates, which is the method; (b) the templates alone; (e) the distilled front with the templates; (a) the four sources pooled. The report and the amended verdict stay those of (c).

**The baselines**, computed on the sample of each run: the cross-validated sieve 2SLS curve of every earlier evaluation; the penalized sieve of §12.13; kernel IV (Singh, Sahani and Gretton 2019), with its sample split and tuning grid as coded; and a control-function spline regression, the outcome on a spline with eight columns in $\log x$ and a spline with five columns in the first-stage residual. The last assumes the control-function condition, which the method does not, and is consistent only under it.

**Primary outcomes**, for the laws outside the class. P1: among the runs concordant under the amended verdict, pooled over the seven cells, the share whose selected function is within 0.2 sd of the law, next to the same share under the report alone. P2: the same by law, the mean over the laws that have at least one amended positive verdict of each law's share within 0.2, every law counting once.

**Secondary outcomes**: the table of verdicts against errors, with the share of runs in which an amended verdict is given; P1 by cell, by family and by law, and within 0.1; the cost (runs concordant under the report alone and within 0.2 that the check withholds) by cell; the same for the textbook laws; the stricter verdict over the whole accepted set (§12.12) with the check; the method against each baseline in the sample, on a fresh sample and for the derivative, by run and by law; the candidate sets against one another and the smallest error among the candidates of (c); and what the second search changes.

**Expectations written down beforehand.**

1. P1: at least 90% of the amended positive verdicts are within 0.2 sd, against 85% or less under the report alone.
2. P2: the mean over laws is at least 85%.
3. Where the condition holds (`strong`, `D9`, `D7`, `D8`, `strong8`) the check keeps at least 80% of the report's positive verdicts that are within 0.2; in `het` and `D2` it keeps fewer than 60%.
4. An amended positive verdict is given in fewer than half of the runs.
5. Against the cross-validated sieve at $n = 2000$ neither estimate has a clear advantage (the method is the closer in between 40% and 60% of the runs pooled over the six cells); at $n = 8000$ the sieve is the closer in a majority of runs. The penalized sieve is closer than the method in at least half of the runs at $n = 2000$. No prediction for kernel IV or for the control-function spline.
6. Textbook laws: the check keeps at least 90% of the report's positive verdicts where the condition holds.
7. Second search: the two selected functions are within 0.1 sd of each other in at least 70% of the runs, although the two formulas have the same form in fewer than half; the amended verdict is the same in at least 80%.

No prediction was made for the candidate sets or for the whole-set verdict. Anything not in this list is not fixed in advance and is marked as such where it is added. Files, in `experiments/phase17/`: `laws.json`; `runs.jsonl` (the searches) and `arms.jsonl` (their scoring), written by `phase17.py --part run`; `analysis.jsonl` (per run: the verdict of the report, the first-stage $F$, the deviation with its Wald statistic, and the errors of the method, of the four baselines, of the other candidate sets and of the best candidate, in the sample, on a fresh sample and for the derivative), by `--part analyse`; `summary.md`, by `--part report`, whose tables are fixed in the specification.

**Results** ([`experiments/phase17/summary.md`](experiments/phase17/summary.md); all 1,420 runs finished, none excluded). On the laws outside the class the report alone calls 637 of 1,120 runs concordant, and 420 of them (66%) are within 0.2 sd of the law. The amended verdict calls 347 concordant, and 301 of them (87%) are within 0.2. The check withholds 171 of the 217 wrong positive verdicts and 119 of the 420 right ones. **Both primary expectations failed**: 301 of 347 is 87%, where at least 90% was expected, and the mean over laws is 71.7%, where at least 85% was expected. The first part of the seventh expectation failed as well; the other four expectations and the other two parts of the seventh held.

**Primary outcomes.** Laws outside the class, P1 and by cell:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All (P1) | 1120 | 637 | 178/637 (28%) | 420/637 (66%) | 347 | 147/347 (42%) | 301/347 (87%) | 119 | 171 |
| Cell strong | 160 | 95 | 27/95 (28%) | 68/95 (72%) | 64 | 27/64 (42%) | 58/64 (91%) | 10 | 21 |
| Cell D9 | 160 | 87 | 24/87 (28%) | 53/87 (61%) | 48 | 23/48 (48%) | 42/48 (88%) | 11 | 28 |
| Cell D7 | 160 | 57 | 13/57 (23%) | 34/57 (60%) | 39 | 13/39 (33%) | 30/39 (77%) | 4 | 14 |
| Cell D8 | 160 | 96 | 26/96 (27%) | 64/96 (67%) | 74 | 26/74 (35%) | 60/74 (81%) | 4 | 18 |
| Cell het | 160 | 94 | 20/94 (21%) | 57/94 (61%) | 13 | 6/13 (46%) | 12/13 (92%) | 45 | 36 |
| Cell D2 | 160 | 107 | 31/107 (29%) | 69/107 (64%) | 34 | 15/34 (44%) | 33/34 (97%) | 36 | 37 |
| Cell strong8 | 160 | 101 | 37/101 (37%) | 75/101 (74%) | 75 | 37/75 (49%) | 66/75 (88%) | 9 | 17 |

P2: 29 of the 32 laws have at least one amended positive verdict, and the mean over these laws of the share within 0.2 is 71.7%. For 15 of them every amended positive verdict is within 0.2; 14 have at least one that is farther, and for 5 of those none is within 0.2 (the last two counts of laws, 15 and 5, are computed from `analysis.jsonl`; the summary prints 29 and 14).

By family:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| Family wave | 280 | 180 | 88/180 (49%) | 150/180 (83%) | 100 | 66/100 (66%) | 97/100 (97%) | 53 | 27 |
| Family step | 280 | 118 | 43/118 (36%) | 71/118 (60%) | 58 | 36/58 (62%) | 55/58 (95%) | 16 | 44 |
| Family level | 280 | 123 | 23/123 (19%) | 83/123 (67%) | 64 | 22/64 (34%) | 55/64 (86%) | 28 | 31 |
| Family bump | 280 | 216 | 24/216 (11%) | 116/216 (54%) | 125 | 23/125 (18%) | 94/125 (75%) | 22 | 69 |

By law (seven cells pooled, 35 runs each):

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| p17_wave_025a | 35 | 29 | 0/29 (0%) | 29/29 (100%) | 14 | 0/14 (0%) | 14/14 (100%) | 15 | 0 |
| p17_wave_025b | 35 | 29 | 28/29 (97%) | 29/29 (100%) | 25 | 25/25 (100%) | 25/25 (100%) | 4 | 0 |
| p17_wave_050a | 35 | 31 | 26/31 (84%) | 31/31 (100%) | 21 | 17/21 (81%) | 21/21 (100%) | 10 | 0 |
| p17_wave_050b | 35 | 34 | 34/34 (100%) | 34/34 (100%) | 24 | 24/24 (100%) | 24/24 (100%) | 10 | 0 |
| p17_wave_100a | 35 | 10 | 0/10 (0%) | 5/10 (50%) | 3 | 0/3 (0%) | 1/3 (33%) | 4 | 3 |
| p17_wave_100b | 35 | 13 | 0/13 (0%) | 2/13 (15%) | 1 | 0/1 (0%) | 0/1 (0%) | 2 | 10 |
| p17_wave_150a | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 0 | – | – | 1 | 10 |
| p17_wave_150b | 35 | 23 | 0/23 (0%) | 19/23 (83%) | 12 | 0/12 (0%) | 12/12 (100%) | 7 | 4 |
| p17_step_1 | 35 | 18 | 0/18 (0%) | 7/18 (39%) | 6 | 0/6 (0%) | 5/6 (83%) | 2 | 10 |
| p17_step_2 | 35 | 17 | 0/17 (0%) | 0/17 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 16 |
| p17_step_3 | 35 | 6 | 0/6 (0%) | 0/6 (0%) | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 5 |
| p17_step_4 | 35 | 35 | 27/35 (77%) | 35/35 (100%) | 25 | 20/25 (80%) | 25/25 (100%) | 10 | 0 |
| p17_step_5 | 35 | 6 | 0/6 (0%) | 1/6 (17%) | 0 | – | – | 1 | 5 |
| p17_step_6 | 35 | 10 | 0/10 (0%) | 2/10 (20%) | 0 | – | – | 2 | 8 |
| p17_step_7 | 35 | 24 | 16/24 (67%) | 24/24 (100%) | 24 | 16/24 (67%) | 24/24 (100%) | 0 | 0 |
| p17_step_8 | 35 | 2 | 0/2 (0%) | 2/2 (100%) | 1 | 0/1 (0%) | 1/1 (100%) | 1 | 0 |
| p17_level_1 | 35 | 22 | 14/22 (64%) | 20/22 (91%) | 22 | 14/22 (64%) | 20/22 (91%) | 0 | 0 |
| p17_level_2 | 35 | 20 | 6/20 (30%) | 19/20 (95%) | 11 | 6/11 (55%) | 11/11 (100%) | 8 | 1 |
| p17_level_3 | 35 | 11 | 0/11 (0%) | 1/11 (9%) | 2 | 0/2 (0%) | 1/2 (50%) | 0 | 9 |
| p17_level_4 | 35 | 26 | 1/26 (4%) | 22/26 (85%) | 20 | 1/20 (5%) | 18/20 (90%) | 4 | 2 |
| p17_level_5 | 35 | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 0/1 (0%) | 1/1 (100%) | 0 | 3 |
| p17_level_6 | 35 | 11 | 0/11 (0%) | 2/11 (18%) | 2 | 0/2 (0%) | 1/2 (50%) | 1 | 8 |
| p17_level_7 | 35 | 8 | 0/8 (0%) | 2/8 (25%) | 4 | 0/4 (0%) | 1/4 (25%) | 1 | 3 |
| p17_level_8 | 35 | 21 | 2/21 (10%) | 16/21 (76%) | 2 | 1/2 (50%) | 2/2 (100%) | 14 | 5 |
| p17_bump_1 | 35 | 22 | 1/22 (5%) | 2/22 (9%) | 2 | 1/2 (50%) | 2/2 (100%) | 0 | 20 |
| p17_bump_2 | 35 | 25 | 0/25 (0%) | 0/25 (0%) | 6 | 0/6 (0%) | 0/6 (0%) | 0 | 19 |
| p17_bump_3 | 35 | 29 | 8/29 (28%) | 28/29 (97%) | 23 | 8/23 (35%) | 23/23 (100%) | 5 | 1 |
| p17_bump_4 | 35 | 20 | 8/20 (40%) | 17/20 (85%) | 14 | 8/14 (57%) | 13/14 (93%) | 4 | 2 |
| p17_bump_5 | 35 | 27 | 7/27 (26%) | 27/27 (100%) | 22 | 6/22 (27%) | 22/22 (100%) | 5 | 0 |
| p17_bump_6 | 35 | 34 | 0/34 (0%) | 34/34 (100%) | 29 | 0/29 (0%) | 29/29 (100%) | 5 | 0 |
| p17_bump_7 | 35 | 31 | 0/31 (0%) | 0/31 (0%) | 21 | 0/21 (0%) | 0/21 (0%) | 0 | 10 |
| p17_bump_8 | 35 | 28 | 0/28 (0%) | 8/28 (29%) | 8 | 0/8 (0%) | 5/8 (62%) | 3 | 17 |

- Read after the results: 21 of the 46 wrong amended verdicts are on one law, `p17_bump_7`, a multiple of $\log x$ plus a local oscillation, on which all 21 amended positive verdicts are farther than 0.2 sd. `p17_bump_2` has 6 more, and no other law more than 3 (counted over the rows of `analysis.jsonl`). The errors of the 46 are between 0.2003 and 0.48 sd. Without `p17_bump_7` the count would be 301 of 326; it is not an outcome, since a user does not know whether the law at hand is of that kind.
- 44 of the 46 wrong amended verdicts are in the five cells where the control-function condition holds (6, 6, 9, 14 and 9 in `strong`, `D9`, `D7`, `D8` and `strong8`), where the amended verdict is right in 256 of 300 runs (85%). The two designs that were new for the check have the lowest shares: 30 of 39 in `D7` and 60 of 74 in `D8`.
- The families differ: 97 of 100 for the waves and 55 of 58 for the smooth steps, 55 of 64 for the step in $x$ and 94 of 125 for the local oscillation.
- The report alone is right in 420 of 637 positive verdicts (66%), fewer than in any earlier evaluation (161 of 200, 155 of 201 and 70 of 96 in §12.13 to §12.15).

**Secondary outcomes.** Verdicts against errors, laws outside the class, seven cells pooled (the summary has the same table for each cell):

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 347/1120 (31%) | 147 | 154 | 46 |
| Positive, withheld by the check | 290/1120 (26%) | 31 | 88 | 171 |
| Discordant | 334/1120 (30%) | 18 | 88 | 228 |
| Rejected | 149/1120 (13%) | 13 | 27 | 109 |
| All | 1120/1120 (100%) | 209 | 357 | 554 |

- An amended positive verdict is given in 347 of 1,120 runs (31%). The selected function is within 0.2 sd of the law in 566 runs (51%): in 301 of the 347 with an amended positive verdict and in 265 of the 773 without one (34%). The verdict separates the runs, and its absence is not a sign of failure.
- The cost: where the condition holds the check keeps 256 of the 294 positive verdicts of the report that are within 0.2 (87%), and where it fails 45 of 126 (36%).
- The stricter verdict over the whole accepted set is positive in 291 of the 637 concordant runs, 208 of them within 0.2 (71%); with the check, in 174, of which 156 within 0.2 (90%).

The textbook laws:

| Runs | N | Concordant, report alone | of which within 0.1 | within 0.2 | Concordant, amended | of which within 0.1 | within 0.2 | Within 0.2 and withheld by the check | Farther than 0.2 and withheld |
|---|---|---|---|---|---|---|---|---|---|
| All | 140 | 88 | 82/88 (93%) | 83/88 (94%) | 81 | 78/81 (96%) | 78/81 (96%) | 5 | 2 |
| Cell strong | 20 | 14 | 12/14 (86%) | 12/14 (86%) | 14 | 12/14 (86%) | 12/14 (86%) | 0 | 0 |
| Cell D9 | 20 | 14 | 13/14 (93%) | 13/14 (93%) | 14 | 13/14 (93%) | 13/14 (93%) | 0 | 0 |
| Cell D7 | 20 | 10 | 10/10 (100%) | 10/10 (100%) | 10 | 10/10 (100%) | 10/10 (100%) | 0 | 0 |
| Cell D8 | 20 | 9 | 9/9 (100%) | 9/9 (100%) | 9 | 9/9 (100%) | 9/9 (100%) | 0 | 0 |
| Cell het | 20 | 13 | 10/13 (77%) | 11/13 (85%) | 6 | 6/6 (100%) | 6/6 (100%) | 5 | 2 |
| Cell D2 | 20 | 12 | 12/12 (100%) | 12/12 (100%) | 12 | 12/12 (100%) | 12/12 (100%) | 0 | 0 |
| Cell strong8 | 20 | 16 | 16/16 (100%) | 16/16 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 0 | 0 |

- In the five cells where the condition holds the check keeps all 63 positive verdicts of the report. It withholds 7 of 88, all under the heteroskedastic error. Three of the 81 amended positive verdicts are farther than 0.2 sd: the kink law in `strong` (two runs) and `D9`, with errors of 0.200, 0.202 and 0.209 (computed from `analysis.jsonl`).

The method against the four baselines, laws outside the class, error in the sample (the summary has every cell, the errors on a fresh sample and those of the derivative):

| Runs | N | Baseline | Method closer | Sign test over runs, p | Laws with the method closer in a majority of runs | Median: method | baseline | 90th percentile: method | baseline |
|---|---|---|---|---|---|---|---|---|---|
| n = 2,000, six cells | 960 | cross-validated sieve | 463/960 (48%) | 0.287 | 14 of 32 | 0.204 | 0.212 | 0.629 | 0.541 |
| n = 2,000, six cells | 960 | penalized sieve | 442/960 (46%) | 0.0155 | 11 of 32 | 0.204 | 0.210 | 0.629 | 0.557 |
| n = 2,000, six cells | 960 | kernel IV | 797/960 (83%) | 7.55e-101 | 29 of 32 | 0.204 | 0.403 | 0.629 | 1.358 |
| n = 2,000, six cells | 960 | control-function spline (assumes the condition) | 185/960 (19%) | 1.94e-86 | 0 of 32 | 0.204 | 0.122 | 0.629 | 0.285 |
| n = 8,000, cell strong8 | 160 | cross-validated sieve | 46/160 (29%) | 7.59e-08 | 7 of 32 | 0.164 | 0.141 | 0.615 | 0.380 |
| n = 8,000, cell strong8 | 160 | penalized sieve | 53/160 (33%) | 2.36e-05 | 10 of 32 | 0.164 | 0.131 | 0.615 | 0.287 |
| n = 8,000, cell strong8 | 160 | kernel IV | 122/160 (76%) | 1.8e-11 | 25 of 32 | 0.164 | 0.283 | 0.615 | 0.891 |
| n = 8,000, cell strong8 | 160 | control-function spline (assumes the condition) | 2/160 (1%) | 1.76e-44 | 0 of 32 | 0.164 | 0.053 | 0.615 | 0.240 |

- Against the cross-validated sieve at $n = 2000$ neither is ahead: the method is the closer in 463 of 960 runs (48%) and for 14 of the 32 laws. The penalized sieve is closer than the method in 518 of 960 runs (54%). The cells differ: the method is the closer in 121 of 160 runs against the cross-validated sieve in `D7` and in 112 of 160 against the penalized sieve in `D8`, and the cross-validated sieve is the closer in 92 of 160 runs in `strong` and in 116 in `D9`. The upper tail is the method's weakness: its 90th percentile is 0.63, against 0.54 and 0.56 for the two sieves.
- At $n = 8000$ both sieves are closer than the method, in 114 and 107 of 160 runs.
- Kernel IV, with its default tuning, is farther from the law than the method in 797 of 960 runs at $n = 2000$. This describes that estimator at these sample sizes; the comparison with nonparametric IV is the one with the sieves.
- Where its condition holds, the control-function spline is far closer than everything else: the method is the closer in 5 of 640 runs at $n = 2000$ (`strong`, `D9`, `D7`, `D8`) and in 2 of 160 at $n = 8000$. Where the condition fails the method is the closer in 180 of 320 runs (107 in `het`, 73 in `D2`).
- For the derivative the cross-validated sieve is the closer in 635 of 960 runs at $n = 2000$, and the method is closer than the penalized sieve in 547 of 960.
- The sign tests treat the runs of a law as independent and are not corrected for their number.

The candidate sets, laws outside the class, cells `strong` and `D9`:

| Set | N | Method (c) closer | Set closer | Same error | Median error: (c) | set | Median on a fresh sample: (c) | set |
|---|---|---|---|---|---|---|---|---|
| (b) templates alone | 320 | 162 | 67 | 91 | 0.191 | 0.242 | 0.195 | 0.247 |
| (e) distilled + templates | 320 | 105 | 120 | 95 | 0.191 | 0.184 | 0.195 | 0.194 |
| (a) four sources | 320 | 57 | 110 | 153 | 0.191 | 0.175 | 0.195 | 0.186 |

- The method's set gives a smaller error than the templates alone and a slightly larger one than the distilled front with the templates and than the four sources pooled, which selects a closer function in 110 runs and a farther one in 57. Outside the class, on these laws, the pool that §12.11 set aside is slightly the better set. No prediction had been made.
- Over all cells the smallest error among the candidates of (c) has a median of 0.163, against 0.197 for the selected formula; the best candidate is within 0.2 in 673 of 1,120 runs and the selected formula in 566.

The second search, laws outside the class, cell `strong`: in the 160 pairs of searches on the same sample the two selected formulas have the same form in 59 (37%); the two selected functions are within 0.1 sd of each other in 103 (64%) and within 0.2 in 124 (78%); the verdict of the report is the same in 123 (77%) and the amended verdict in 148 (92%), positive in both in 56, in one in 12 and in neither in 92. In 16 pairs one of the two selected functions is within 0.2 sd of the law and the other is not.

First-stage $F$ by cell:

| Cell | N | Median first-stage F |
|---|---|---|
| Cell strong | 160 | 165 |
| Cell D9 | 160 | 165 |
| Cell D7 | 160 | 101 |
| Cell D8 | 160 | 160 |
| Cell het | 160 | 165 |
| Cell D2 | 160 | 146 |
| Cell strong8 | 160 | 425 |

**The expectations against the outcomes.**

| Expectation | Found | |
|---|---|---|
| 1. P1: at least 90% of the amended positive verdicts within 0.2 sd; 85% or less under the report alone | 301 of 347 (87%); 420 of 637 (66%) | failed in its first part; the ceiling for the report alone held |
| 2. P2: the mean over laws at least 85% | 71.7% over 29 laws | failed |
| 3. The check keeps at least 80% of the report's positive verdicts within 0.2 where the condition holds, fewer than 60% where it fails | 256 of 294 (87%); 45 of 126 (36%) | held |
| 4. An amended positive verdict in fewer than half of the runs | 347 of 1,120 (31%) | held |
| 5. Against the cross-validated sieve at $n = 2000$, the method closer in 40% to 60% of runs; at $n = 8000$ the sieve closer in a majority; the penalized sieve closer in at least half at $n = 2000$ | 463 of 960 (48%); 114 of 160; 518 of 960 (54%) | held |
| 6. Textbook laws: at least 90% of the report's positive verdicts kept where the condition holds | 63 of 63 | held |
| 7. Second search: the two functions within 0.1 sd in at least 70% of pairs; the same form in fewer than half; the same amended verdict in at least 80% | 103 of 160 (64%); 59 of 160 (37%); 148 of 160 (92%) | failed in its first part; the other two held |

**Other thresholds**, read after the results and not pre-specified (computed from `analysis.jsonl`): at 0.05, 0.15 and 0.20 the amended verdict would be given in 117, 471 and 553 of the 1,120 runs on the laws outside the class, of which 111, 368 and 394 are within 0.2 sd (95%, 78% and 71%).

**The size of the test behind the report** (`experiments/phase17_size.py`, [`experiments/phase17/size.md`](experiments/phase17/size.md); its design is the docstring of the script, committed with the specification of the evaluation). The formula confidence set keeps a form when its $S$ statistic, the minimum over the constants of an Anderson–Rubin statistic, is below the 95% point of a chi-square with $K$ degrees of freedom. The statistic as run has two guards that the theory does not have: an envelope on the values of the formula and a winsorization of the residuals inside the weight (the cap); §12.12 shows that the verdicts depend on them. This study measures the rejection rate of the true form, apart from any search: the form is that of the law, the constants are fitted as in the report, on 500 samples for each of the four textbook laws in each of eight designs (16,000 samples, seeds 700000 and above), with both guards, each alone and neither. The table is in percent of 2,000 samples per design; a rate of 5% has a standard error of 0.5 points.

| Samples | N | K | AR: both | cap | envelope | neither | S: both | cap | envelope | neither |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.9 | 1.9 | 1.9 | 1.9 |
| het | 2000 | 13 | 7.4 | 7.4 | 3.6 | 3.6 | 3.0 | 3.0 | 1.8 | 1.8 |
| D2 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 2.0 | 2.0 | 1.9 | 1.9 |
| D5 | 2000 | 13 | 4.4 | 4.4 | 4.4 | 4.4 | 1.3 | 1.3 | 1.1 | 1.1 |
| D7 | 2000 | 13 | 4.5 | 4.5 | 4.2 | 4.2 | 1.1 | 1.1 | 0.9 | 0.9 |
| D9 | 2000 | 13 | 6.0 | 6.0 | 5.6 | 5.6 | 2.9 | 2.9 | 2.2 | 2.2 |
| D1, n = 8,000 | 2000 | 20 | 5.0 | 5.0 | 5.0 | 5.0 | 2.5 | 2.5 | 2.5 | 2.4 |
| D7, n = 8,000 | 2000 | 20 | 6.6 | 6.6 | 5.2 | 5.2 | 3.8 | 3.8 | 2.8 | 2.7 |

- At the true constants (AR, nominal 5%) the statistic as run rejects in 4.4% to 5.0% of samples in D1 at both sample sizes, in D2 and under the weak instrument of D5, with or without the guards.
- The envelope changes no rate by more than 0.1 points. The cap raises the rate where the residuals are heteroskedastic or heavy-tailed: to 7.4% from 3.6% under the heteroskedastic error, to 6.0% from 5.6% in D9, and to 6.6% from 5.2% in D7 at $n = 8000$.
- The statistic that the report uses ($S$) leaves the true form out of the confidence set in 0.9% to 3.8% of samples in every design and variant, below the nominal 5%.
- This is a statement about the true form of four laws in eight designs. It says nothing about the forms that are not the law, which is where the guards change the verdicts.

**Three tuning constants** (`experiments/phase17_sensitivity.py`, [`experiments/phase17/sensitivity.md`](experiments/phase17/sensitivity.md); its design is the docstring of the script, committed with the specification; no expectation was written down, and it is a description and not a test). The saved plain fronts of the 320 runs of `strong` and `D9` on the laws outside the class are scored again, with no search, with one constant changed at a time: the number of instruments $K$ (7 and 26 in place of 13), the weight $w$ of the structure term (0, 0.25 and 1 in place of 0.5) and the bound $C$ on the constants (5 and 20 in place of 10). The default is computed again by the same script.

| Variant | Runs | K | Median error | Within 0.2 | Within 0.1 | Report positive | of which within 0.2 | Amended positive | of which within 0.2 | Selected function within 0.1 of the default's |
|---|---|---|---|---|---|---|---|---|---|---|
| default | 320 | 13 | 0.191 | 171 | 58 | 182 | 121 | 112 | 100 | 320 |
| K = 7 | 320 | 7 | 0.198 | 163 | 60 | 186 | 125 | 112 | 100 | 282 |
| K = 26 | 320 | 26 | 0.186 | 172 | 62 | 163 | 108 | 102 | 90 | 268 |
| w = 0 | 320 | 13 | 0.188 | 176 | 65 | 181 | 121 | 112 | 99 | 280 |
| w = 0.25 | 320 | 13 | 0.188 | 174 | 61 | 182 | 122 | 111 | 99 | 300 |
| w = 1 | 320 | 13 | 0.195 | 167 | 55 | 174 | 113 | 103 | 91 | 300 |
| C = 5 | 320 | 13 | 0.203 | 159 | 60 | 180 | 116 | 108 | 96 | 285 |
| C = 20 | 320 | 13 | 0.188 | 170 | 58 | 190 | 128 | 114 | 101 | 312 |

- The default row reproduces the counts of the evaluation in those two cells (182 positive verdicts of the report, 112 amended, 100 of them within 0.2).
- The aggregates move little: over the seven variants the median error is between 0.186 and 0.203, the selected function is within 0.2 sd of the law in 159 to 176 runs, the amended verdict is given in 102 to 114 runs, and 88% to 89% of the amended verdicts are within 0.2.
- The selection in a given run moves more: the selected function is within 0.1 sd of the one selected at the default in 268 to 312 of the 320 runs, and the number of instruments changes it most often (in 38 runs at $K = 7$ and in 52 at $K = 26$).

**What this evaluation does not show.** The threshold is the one value chosen on the earlier runs. There is one regressor, and the check is defined for one regressor only. The runs are clustered in 32 laws, and the rate depends on which laws are drawn: for one law the amended verdict is wrong in all 21 runs in which it is given. The evaluation of the verdict has no weak or intermediate instrument (the median first-stage $F$ is at least 101 in every cell) and no dependent data. The candidate sets are compared in two cells, and the second search is made in one.

**What the output is used for: functionals of the Engel curve of food at home, ENIGH 2022** (`experiments/phase17_enigh.py`, [`experiments/phase17/enigh_use.md`](experiments/phase17/enigh_use.md); specified in the docstring of the script after the earlier results of the application had been seen, so it is not pre-specified). In §12.11 two candidate sets select formulas of opposite curvature for this curve, and the form is not pinned down. An Engel curve is estimated for other things: the budget share at given levels of expenditure, how it differs between poorer and richer households, and the expenditure elasticity of the category. This study computes those functionals and asks how far they depend on the form. There are four samples: all 32,007 households of the application, and three compositions among them, households of two members without minors (4,774), of three with one minor (3,834) and of four with two (3,724); those of five with three minors are 1,185, fewer than the 1,500 that the design requires, and are not used. Each is run without weights (U) and with the survey's expansion factors (W) in the moments, in the quantiles of expenditure and in the bootstrap; the search and the reduced-form check are not weighted. The candidates are those of the method: for all households the saved plain front of §12.9, and for each composition one new plain search. The unweighted run on all households reproduces the saved selection of §12.11 exactly (the same formula, verdict and $S$ statistic).

| Sample | Weighting | n | K | Selected formula (source) | S (critical) | Verdict | Forms in the set | Check deviation (unweighted) | Verdict after the check | Working–Leser S | Quadratic S | Sieve J |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S0 | U | 32007 | 32 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` (plain) | 38.9 (46.2) | concordant | 1 of 18 | 0.026 | concordant | 70.5 (rejected) | 54.2 (rejected) | 7 |
| S0 | W | 32007 | 32 | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` (plain) | 41.3 (46.2) | concordant | 2 of 18 | 0.029 | concordant | 62.1 (rejected) | 60.0 (rejected) | 8 |
| c2k0 | U | 4774 | 17 | `2.068 - log(x0)` (plain) | 33.4 (27.6) | rejected | 2 of 18 | 0.042 | rejected | 38.8 (rejected) | 21.3 | 6 |
| c2k0 | W | 4774 | 17 | `2.07 - log(x0)` (plain) | 37.2 (27.6) | rejected | 1 of 18 | 0.042 | rejected | 37.6 (rejected) | 24.5 | 4 |
| c3k1 | U | 3834 | 16 | `(0.6064*0.7793**x0*x0)**x0` (plain) | 11.9 (26.3) | concordant | 8 of 18 | 0.059 | concordant | 23.0 | 18.1 | 4 |
| c3k1 | W | 3834 | 16 | `(0.6148*0.7779**x0*x0)**x0` (plain) | 20.3 (26.3) | concordant | 8 of 18 | 0.058 | concordant | 24.1 | 23.9 | 10 |
| c4k2 | U | 3724 | 16 | `Max(0.1212, -0.5778*x0 + 2.116*log(x0))` (plain) | 10.4 (26.3) | concordant | 5 of 17 | 0.000 | concordant | 27.7 (rejected) | 20.6 | 4 |
| c4k2 | W | 3724 | 16 | `1.476 - 0.1903*x0` (plain+templates) | 24.1 (26.3) | discordant | 8 of 17 | 0.000 | discordant | 24.1 | 24.0 | 8 |

- The functionals are the share at the 25th, 50th and 75th percentiles of expenditure, the difference between the last and the first, the elasticity $1 + f'(t)/f(t)$ at the same percentiles, with $t$ log expenditure and $f$ the share, and the sign of $f''$ at the median. They are computed for the selected formula, with the 2.5th and 97.5th percentiles of a bootstrap over sampling units (200 replications) that refits its constants and is conditional on the selected form; for every form of the formula confidence set at the constants that minimize its $S$ statistic, as a range; and for the Working–Leser line, the quadratic and the sieve curve.
- On all households, unweighted, the selected formula gives a share of 0.361 at median expenditure (interval 0.359 to 0.364) and an elasticity of 0.495 (0.478 to 0.514). The confidence set holds that form alone, so the range over the accepted forms carries no information about agreement across forms there. With the weights the set has two forms, and the range is 0.363 to 0.366 for the share and 0.469 to 0.490 for the elasticity.
- The set has more than one form in 6 of the 8 cells. Among those, the widest range of the elasticity at the median over the accepted forms is 0.277 to 0.459 (three members and one minor, weighted), and the widest of the share at the median is 0.364 to 0.387 (four members and two minors, weighted). Accepted forms with both signs of $f''$ at the median occur in 3 cells: the share and the elasticity at the median are determined more closely than the curvature.
- The sign of $f''$ at the median differs among the point estimators whose $f''$ is not zero in 4 of the 8 cells. Across the point estimators (the selected formula, Working–Leser, the quadratic, the sieve and, on all households, the formula of the larger candidate set) the share at the median differs by at most 0.086 and the elasticity at the median by up to 3.9; both extremes come from the weighted sieve curve in the two smaller samples, whose elasticity is $-3.46$ and $1.50$.
- With the weights the selected form is the same in 3 of the 4 samples and the verdict in 3. The $S$ test rejects the Working–Leser form in 5 of the 8 cells and the quadratic in 2.
- For the households of two the selected formula is rejected by its own $S$ test under both weightings, and the verdict is "rejected". The amended verdict is concordant in 5 of the 8 cells; the deviation of the check is at most 0.059 in all 8, so the check withholds none.


### 12.17 A sixth evaluation: three searches pooled, against the templates alone, single searches and tuned baselines (Phase 18)

Every evaluation of §12.11 to §12.16 ran one search per sample, although the use that the paper proposes has the search repeated and its fronts pooled; none compared the selected formula with a selection among the eleven templates alone, with the compression of a nonparametric estimate into a formula, or with tuned machine-learning IV estimators; and none separated the failures of the search from those of the selection. Three referee reports on the version of the paper with five evaluations asked for these. This evaluation is that test. Its specification is the docstring of `experiments/phase18.py`, committed and pushed with the laws (`experiments/phase18/laws.json`) before the first search of the design was run (commit `fe06032`, 2026-12-09 20:27:27; the first line of the run log is 25 seconds later); nothing in it was changed afterwards. It fixes the design, the tables of the report and fifteen expectations, three of them primary, each with its threshold. **Two of the three primary expectations failed.** Of the fifteen, eight were met, three were not, and four cannot be decided because their wording admits readings that disagree on the records, which is a defect of the specification. Trial runs use seeds of 900 and above, are written to `experiments/phase18/trial/` and are not used.

The expectations rest on §12.11 to §12.16 and on the re-analysis of their records (§12.20), which was not pre-specified and had been read when they were written. What is not pre-specified in this section is labelled: the scoring of the expectations as they are worded (written after the evaluation had finished, with its rules fixed in the script before any number was looked at), the outcomes by seed, the sensitivity to the stable version of the check (§12.21), and the tables on the flag of weak identification.

**The procedure under test.** The fronts of three independent squared-error searches on the sample are pooled with the eleven templates (the pooling of §12.12: fronts concatenated, identical strings dropped, expressions that SymPy prints alike merged). The refit, the selection, the report and the check are those of §12.11 to §12.16, unchanged: GMM refit with the pilot robust weight and 4 starts, $J$ + BIC + the structure term with $w = 0.5$, the report with $\tau = 0.2$, the control-function deviation with its defaults and the threshold 0.10. The verdict is the amended verdict on the pooled set. The specification and the records call this "the final procedure" and label it `p3`; below it is "the pooled procedure".

**The laws.** Thirty-two (`experiments/phase18/laws.json`). Twenty that no tree of the search can represent, drawn once by `phase18.py --part laws` (generator seeds 20261222 and 20261223), four from each of five families: the four families of §12.16 (`wave`, `step`, `level`, `bump`; the same code and ranges, new draws) and a new one, `xwave`, $a\sqrt{x} + b \sin(\omega x + \varphi)$, periodic in $x$ and not in $\log x$, whose ranges were computed from the design alone. Twelve inside the class: the four textbook laws (log, power, kink, saturation) and eight random laws of the grammar drawn by the generator and the screen of §12.13, four with two constants and four with three, a tree being rejected also if it has the form of an earlier random law or of a template. In the records the drawn laws carry the prefix `p18_`.

**The runs.** Seeds 600 to 603, which no earlier experiment used; 32 laws × 4 cells × 4 seeds = 512 samples.

| Cell | Design | $n$ | Control-function condition |
|---|---|---|---|
| `strong` | D1 | 2,000 | holds |
| `D9` | D9, nonlinear confounding | 2,000 | holds, with a nonlinear control function |
| `het` | D1 with the heteroskedastic structural error (`het = 0.5`) | 2,000 | fails |
| `strong8` | D1 | 8,000 | holds |

**The searches and the candidate sets.** 2,560 searches: three squared-error searches on every sample (`s1`, `s2`, `s3`; the search is unseeded, so the three are independent given the sample); in `strong` and `het`, a search on the moment loss (`m`), a search that distils the cross-validated sieve curve (`e`) and one that distils the control-function spline (`f`); in `strong`, a search on the sample with $x$ and $y$ multiplied by 100 (`u100`) and one with $x$ divided by its median and $y$ standardized (`unorm`). Every candidate set is refitted, selected from, reported and checked by the same code:

| Label | Candidates | Role |
|---|---|---|
| `p3` | `s1` + `s2` + `s3` + templates | the pooled procedure |
| `c1` | `s1` + templates | the method as evaluated in §12.11 to §12.16 |
| `c2`, `c3` | `s2` + templates, `s3` + templates | for the stability measure |
| `b` | the templates alone | |
| `s1only`, `s3only` | one front, three fronts, without the templates | |
| `m`, `e`, `f`, `a` | the front of that search + templates; `a` the six fronts + templates | cells `strong` and `het` |
| `o` | `p3` and the true form written with the law's constants | laws inside the class |

Estimators with no refit and no criterion: `ds` and `dc`, the formula that PySR picks in the searches `e` and `f`, and `sr`, the one it picks in `s1`. Two fallback rules are computed in the report: `h_pen`, the formula of `p3` where its amended verdict is positive and the penalized sieve elsewhere, and `h_cf`, the same with the control-function spline. The baselines are those of §12.16 (the cross-validated sieve, the penalized sieve, kernel IV as coded, the control-function spline) and two of a new module, `symiv.baselines.mliv`: a tuned kernel IV and an RKHS minimax estimator. Their defaults were chosen on 48 trial samples of seeds 900 to 902 and compared on other trial seeds (`experiments/phase18_baselines_trial.py`, `experiments/phase18/trial/baselines.md`; not pre-specified, not a result). Set after the trial and before the commit: kernel IV as coded is computed at $n = 2{,}000$ only (485 s per sample at $n = 8{,}000$), and DeepIV is not run (untuned, its error on trial samples was above that of every other baseline).

Errors are RMS$(\hat f - f_0)$ over the sample in sd of the law; "within 0.2" is an error of at most 0.2; "closer" compares two estimates on the same run, and a difference of at most 1e-9 is a tie (the same formula was selected). All 2,560 searches finished, no scoring or analysis record has an error, and no run is excluded.

**The primary expectations.**

| | Expectation, as specified | Outcome | Verdict |
|---|---|---|---|
| P1 | The search adds accuracy to the templates outside the class: `p3` is closer to the law than `b` in more runs than it is farther in at least 12 of the 20 laws, and its median error is below that of `b` | 15 of 20 laws (12 of 20 if a tie counts against `p3`, the column of the generated summary); 191 of 320 runs closer, 64 farther, 65 ties; median errors 0.295 and 0.512 | **met** |
| P2 | The amended verdict of `p3` outside the class: where it is positive the formula is within 0.2 in at least 80% of the runs, and the mean over the laws with a positive verdict of the share within 0.2 is at least 65% | positive in 56 of 320 runs (17.5%), within 0.2 in 43 of 56 (76.8%; 45 were needed); mean over the 9 laws with a positive verdict 80.6% | **not met**: the first part fails |
| P3 | The fallback rule: outside the class `h_pen` has a lower median error than `p3` and than the penalized sieve, and more runs within 0.2 than either | medians: `h_pen` 0.260, `p3` 0.295, penalized sieve 0.251; within 0.2: 126, 108 and 132 of 320 | **not met**: both comparisons with the penalized sieve fail |

On P2: eleven of the 13 wrong positive verdicts are on one law, a local oscillation (`p18_bump_4`: 11 positive verdicts, none within 0.2), as one law of the same family carried the failure of §12.16. Three laws give 32 of the 56 positive verdicts, and eleven of the twenty give none, so P2 says nothing about them; the interval of the first part from resampling laws is 38% to 100%. One positive verdict has an error of 0.2009; counted as within 0.2 the count would be 44 of 56, still short. On P3: the rule was found on the records of §12.16 (§12.20), where it had a median of 0.176 against 0.197 and 0.197; on new data it is the formula in 56 runs and the penalized sieve in 264, and it does not beat the penalized sieve alone.

**The amended verdict of `p3` by law, outside the class** (16 runs per law):

| Law | Positive | within 0.2 | | Law | Positive | within 0.2 |
|---|---|---|---|---|---|---|
| `wave_025` | 9 | 9 | | `level_3` | 0 | – |
| `wave_050` | 12 | 12 | | `level_4` | 0 | – |
| `wave_100` | 1 | 1 | | `bump_1` | 7 | 7 |
| `wave_150` | 4 | 3 | | `bump_2` | 2 | 2 |
| `step_1` | 0 | – | | `bump_3` | 0 | – |
| `step_2` | 0 | – | | `bump_4` | 11 | 0 |
| `step_3` | 8 | 8 | | `xwave_1` | 0 | – |
| `step_4` | 0 | – | | `xwave_2` | 0 | – |
| `level_1` | 2 | 1 | | `xwave_3` | 0 | – |
| `level_2` | 0 | – | | `xwave_4` | 0 | – |

**The secondary expectations.** Seven met, one not met, four not decidable.

| | Expectation, in short | Deciding numbers | Verdict |
|---|---|---|---|
| S1 | Inside the class: on the textbook laws `p3` and `b` do not differ (medians within 0.01, `b` closer at least as often); on the eight random laws `p3` has the lower median in at least 6 | textbook medians 0.019 and 0.019; `b` closer in 7 and `p3` in 7 of 64 pooled, but `p3` closer more often on the power law (3 against 2); random laws 7 of 8 | **not decidable**: holds with the four laws pooled, fails law by law |
| S2 | Pooling adds little: outside the class the median of `p3` is within 10% of that of `c1`; on the random laws the true form is selected more often from `p3`, by fewer than 10 points | medians 0.295 and 0.303; true form selected 22 against 23 of 128 without the bound on the number of constants, 20 against 19 with it | **not decidable**: the second part depends on the test of form |
| S3 | The control-function spline is closer than `p3` outside the class in at least 85% of the runs of `strong`, `D9` and `strong8`; in `strong` the compression `dc` has a lower median than `p3`; in `het` it is above or within 10% | 233 of 240 (97.1%); `dc` 0.164 against 0.317 in `strong`; 0.343 against 0.300 in `het` | **met** |
| S4 | The compression of the sieve (`ds`) has a median above that of `p3` outside the class in both cells | `strong` 0.343 against 0.317; `het` 0.469 against 0.300 | **met** |
| S5 | The search on the moment loss adds nothing: the median of `m` is within 10% of that of `c1` in both cells and `m` is closer in fewer than 55% of the runs in which they differ | all laws: ratio 1.061 and 47 of 85 (55.3%) in `strong`, ratio 1.112 and 46 of 92 in `het`; laws outside the class: ratios 0.968 and 0.981, 33 of 59 (55.9%) and 30 of 60; pooled over the two cells 52.5% and 52.9% | **not decidable**: no class of laws is named and "in the runs in which they differ" can be by cell or pooled |
| S6 | Where recovery fails it is the search that fails, not the selection: on the random laws, with the true form inserted (`o`) the selected formula has the true form in at least 80% of the runs; from `p3`, in fewer than 60% | `o` 64 of 128 (50.0%); `p3` 22 of 128 (17.2%); a candidate of `p3` has the true form in 39 of 128 | **not met**: the first part fails under every reading |
| S7 | Units: with $x$ and $y$ multiplied by 100 the median error is at least 1.5 times that of `c1` and the verdict is positive less often; with the normalized variables the median is within 15% | medians `c1` 0.206, `u100` 0.692 (ratio 3.37), `unorm` 0.210; amended positive 37, 1 and 43 of 128 | **met** |
| S8 | `xwave` is the hardest family: `p3` within 0.2 in fewer than 30% of its runs, amended verdict positive in fewer than 15% | 0 of 64 and 0 of 64 | **met** |
| S9 | Stability: the runs in which the three amended verdicts of `c1`, `c2`, `c3` are positive and the largest pairwise distance is at most 0.2 are within 0.2 more often than the runs with a positive amended verdict of `p3` | all laws: 99 of 111 (89.2%) for the formula of `p3` and 100 of 111 (90.1%) for that of `c1`, against 125 of 139 (89.9%); outside the class 24 of 36 (66.7%) against 43 of 56 (76.8%) | **not decidable**: holds for one of six readings (all laws, the formula of `c1`) and fails for five |
| S10 | With the guards removed the report of `p3` is positive in fewer runs | 90 against 199 of 512 | **met** |
| S11 | Outside the class at $n = 2{,}000$ the RKHS estimator is closer than `p3` in 40% to 65% of the runs, and the control-function spline is closer than it in most runs of `strong` and `D9` | 139 of 240 (57.9%); the spline closer than the RKHS estimator in 155 of 160 and than `p3` in 156 of 160 | **met** |
| S12 | The gain of `h_pen` over `p3` in median error is largest in `strong8` | outside the class: +0.052, +0.022, −0.026, +0.066 in `strong`, `D9`, `het`, `strong8` | **met** |

S6 is the one that failed and it bears on the method: given the true form among its candidates, the selection rule passes over it in one run of two (by law, the true form is selected from `o` in 14, 3, 15, 15, 9, 0, 1 and 7 of 16 runs). The search fails as well: a candidate of the pooled set has the true form in 39 of 128 runs, and in none for four of the eight laws. On S7, with $x$ and $y$ multiplied by 100 a constant of the selected formula is at the bound of 10 in 72 of 128 runs (5 for `c1`), so the expectation is decided by the bound on the constants as much as by the search. On S8, the report is concordant in none of the 64 runs of `xwave`, so the second threshold is met with no positive verdict at all.

**Errors against the other estimators** (`experiments/phase18/summary.md`, sections 1 and 5). "Closer" counts the runs in which the estimate of the row is closer to the law than the pooled procedure and "farther" those in which the pooled procedure is closer; the rest are ties. The control-function spline assumes the control-function condition, which fails in `het`.

| Estimate | Outside the class: runs | Median error | Within 0.2 | Closer | Farther | Inside the class: runs | Median error | Within 0.2 | Closer | Farther |
|---|---|---|---|---|---|---|---|---|---|---|
| *All four cells* | | | | | | | | | | |
| Pooled procedure (`p3`) | 320 | 0.295 | 108 | | | 192 | 0.068 | 141 | | |
| One search and templates (`c1`) | 320 | 0.303 | 102 | 32 | 74 | 192 | 0.081 | 139 | 12 | 16 |
| Templates alone (`b`) | 320 | 0.512 | 76 | 64 | 191 | 192 | 0.122 | 124 | 24 | 72 |
| Penalized sieve | 320 | 0.251 | 132 | 209 | 111 | 192 | 0.211 | 91 | 40 | 152 |
| Control-function spline | 320 | 0.181 | 178 | 268 | 52 | 192 | 0.071 | 161 | 81 | 111 |
| Fallback to the penalized sieve (`h_pen`) | 320 | 0.260 | 126 | 180 | 84 | 192 | 0.105 | 126 | 32 | 77 |
| Fallback to the control-function spline (`h_cf`) | 320 | 0.183 | 176 | 214 | 50 | 192 | 0.060 | 161 | 63 | 46 |
| *The three cells at n = 2,000* | | | | | | | | | | |
| Pooled procedure (`p3`) | 240 | 0.300 | 74 | | | 144 | 0.094 | 101 | | |
| Penalized sieve | 240 | 0.267 | 90 | 159 | 81 | 144 | 0.220 | 62 | 28 | 116 |
| Control-function spline | 240 | 0.195 | 122 | 191 | 49 | 144 | 0.087 | 113 | 60 | 84 |
| Kernel IV, tuned | 240 | 0.317 | 84 | 162 | 78 | 144 | 0.271 | 58 | 28 | 116 |
| RKHS minimax | 240 | 0.303 | 66 | 139 | 101 | 144 | 0.173 | 81 | 28 | 116 |
| Cross-validated sieve | 240 | 0.430 | 53 | 98 | 142 | 144 | 0.225 | 63 | 31 | 113 |
| Kernel IV as coded for §12.16 | 240 | 0.638 | 5 | 33 | 207 | 144 | 0.640 | 10 | 16 | 128 |

Outside the class, at $n = 2{,}000$, four baselines are closer to the law than the pooled procedure in a majority of the 240 runs: the penalized sieve in 159, the tuned kernel IV in 162, the RKHS estimator in 139 and the control-function spline in 191. The penalized sieve and the control-function spline also have the smaller median error; the two kernel estimators do not, and the RKHS estimator is within 0.2 in fewer runs than the procedure (66 against 74). Inside the class the procedure is closer than the penalized sieve, the tuned kernel IV and the RKHS estimator in 116 of the 144 runs at $n = 2{,}000$ each, and it is level with the control-function spline: over the four cells the procedure is closer in 111 of 192 runs, the medians are 0.068 and 0.071, and the spline is within 0.2 in 161 runs against 141. Pooling three searches changes little against one search: medians of 0.295 and 0.303 outside the class, the same formula selected in 378 of the 512 runs.

**The verdict as a selective prediction** (`summary.md`, section 3). Runs in which the selected function of `p3` is within 0.2; positive verdicts of the report alone and of the report with the check, with those within 0.2; the laws with at least one amended positive verdict and the mean over them of each law's share within 0.2; and the runs within 0.2 that carry no positive verdict.

| Laws | Runs | Selected within 0.2 | Report alone: positive | within 0.2 | With the check: positive | within 0.2 | Laws | Mean over laws | Within 0.2, no positive verdict: report alone | with the check |
|---|---|---|---|---|---|---|---|---|---|---|
| Outside the class | 320 | 108 | 101 | 65 | 56 | 43 | 9 of 20 | 80.6% | 43 | 65 |
| `wave` | 64 | 56 | 40 | 36 | 26 | 25 | 4 of 4 | 93.8% | 20 | 31 |
| `step` | 64 | 23 | 12 | 11 | 8 | 8 | 1 of 4 | 100.0% | 12 | 15 |
| `level` | 64 | 7 | 5 | 1 | 2 | 1 | 1 of 4 | 50.0% | 6 | 6 |
| `bump` | 64 | 22 | 44 | 17 | 20 | 9 | 3 of 4 | 66.7% | 5 | 13 |
| `xwave` | 64 | 0 | 0 | 0 | 0 | 0 | 0 of 4 | – | 0 | 0 |
| Inside the class | 192 | 141 | 98 | 93 | 83 | 82 | 10 of 12 | 95.0% | 48 | 59 |
| Textbook laws | 64 | 58 | 42 | 39 | 34 | 34 | 4 of 4 | 100.0% | 19 | 24 |
| Random laws of the grammar | 128 | 83 | 56 | 54 | 49 | 48 | 6 of 8 | 91.7% | 29 | 35 |

Inside the class the amended verdict is positive in 83 of 192 runs and right in 82. Outside it is positive in 56 of 320 and right in 43. It withholds more than it errs: of the 108 runs outside the class in which the selected function is within 0.2, 65 carry no positive verdict. By cell, outside the class, the positive verdicts and those within 0.2 are 17 and 12 in `strong`, 17 and 14 in `D9`, 3 and 3 in `het`, 19 and 14 in `strong8`. The verdict over the whole accepted set (§12.12), computed where the report is concordant, is positive with the check passed in 15 runs outside the class, all 15 within 0.2, and in 39 inside, all 39 within 0.2 (`summary.md`, section 3.5); it is given in 5% of the runs outside the class.

**The flag of weak identification** (the table is not pre-specified; the specification fixes the Jacobian diagnostics by tercile and no threshold). The report calls the selected formula of `p3` discordant, that is weakly identified, in 242 of the 512 runs. A flagged formula is within 0.2 in 64 of the 242 (26.4%) against 185 of the 270 others (68.5%), with median errors of 0.338 and 0.131: the flag carries information, and it withholds 64 accurate runs. The smallest singular value of the scaled moment Jacobian does not order accuracy outside the class: the lowest, middle and highest terciles are within 0.2 in 32 of 103, 27 of 103 and 47 of 104 runs.

**By seed, and the samples share their draws** (`experiments/phase18_byseed.py`, [`experiments/phase18/byseed.md`](experiments/phase18/byseed.md); not pre-specified). `simulate` seeds its generator with the seed alone and draws the instrument, the first-stage shock and the structural shock in that order, whatever the law. The 512 samples therefore contain 8 distinct arrays of regressor and instruments, one for each seed and sample size, and 16 distinct arrays of structural errors: within a cell and a seed every law is run on the same draws, and `strong`, `D9` and `het` share $x$ and $z$. A count over runs rests on four replications per cell, and the intervals that resample laws do not capture this. The same holds for every earlier evaluation: the records of §12.11, §12.13, §12.14, §12.15 and §12.16 have 20, 10, 8, 6 and 5 seeds and hold 40, 18, 8, 12 and 15 distinct draws of the shocks, for 748, 708, 512, 384 and 1,420 samples; this evaluation has 4 seeds and 8 draws. Every pooled count of §12.11 to §12.17 should be read with that in mind. The three primary outcomes by seed:

| | Seed 600 | Seed 601 | Seed 602 | Seed 603 | All |
|---|---|---|---|---|---|
| P1: laws (of 20) with `p3` closer than `b` in more runs than farther | 12 | 16 | 14 | 16 | 15 |
| P1: median error of `p3` / of `b` | 0.277 / 0.491 | 0.309 / 0.527 | 0.301 / 0.508 | 0.289 / 0.527 | 0.295 / 0.512 |
| P2: amended verdict positive, of which within 0.2 | 10 of 14 | 9 of 12 | 11 of 14 | 13 of 16 | 43 of 56 |
| P2: mean over laws of the share within 0.2 | 81.0% | 71.4% | 83.3% | 85.7% | 80.6% |
| P3: median error of `h_pen` / `p3` / penalized sieve | 0.294 / 0.277 / 0.272 | 0.260 / 0.309 / 0.259 | 0.241 / 0.301 / 0.219 | 0.245 / 0.289 / 0.245 | 0.260 / 0.295 / 0.251 |
| P3: within 0.2, `h_pen` / `p3` / penalized sieve (of 80) | 31 / 27 / 33 | 30 / 25 / 32 | 33 / 27 / 35 | 32 / 29 / 32 | 126 / 108 / 132 |

With the thresholds applied to one seed at a time (they were written for the four together), P1 holds in each seed; the 80% of P2 fails in three seeds and holds in the fourth (13 of 16), and its part on the mean over laws holds in each; the median of `h_pen` is below that of the penalized sieve in no seed, and in seed 600 it is also above that of the formula. The magnitudes rest on four draws.

**Sensitivity to the stable version of the check** (`phase18_expectations.py --part stable`, `experiments/phase18/stable_check.jsonl`; not pre-specified; §12.21). With `control_function_deviation_stable` in place of the check as coded, on the selected formula of `p3`, `c1`, `c2`, `c3` and of the two units variants, one amended verdict of `p3` changes, from positive to withheld, on a random law inside the class (`p18_g02`, seed 601, `strong8`; deviation 0.0987 as coded, 0.1347 stable), with one of `c3` on the same run and one of `unorm`. None of the fifteen verdicts on the expectations changes, and P2 is 43 of 56 under both. The committed counts of this section use the check as coded.

**Failures and things a reader should know** (`summary.md`, section 8; `expectations.md`, last sections). No search failed and no candidate set raised. A refit has no finite $J$ for 130 of 30,754 candidates; the $S$ statistic is not finite for 1,700 of 64,090 computations (2.7%), in 434 of the 512 samples; the pilot weight is never rank deficient; the check is computable for all 5,056 sets. Five estimates are not finite on the fresh sample (none on the sample itself, on which every expectation is stated). The sets `m`, `e`, `f` and `a` and the estimators `ds` and `dc` exist in `strong` and `het` only, by design. The median first-stage $F$ is 161 in the three cells at $n = 2{,}000$ and 412 in `strong8`: the instruments are strong in every cell. Of the 159 numbers of the scoring that the generated summary also prints, 159 are equal. Six quantities that decide an expectation are not printed by the summary (among them the count of laws of P1 as worded; the summary's column gives 12 of 20), which is why the scoring is a separate script.

**What this shows.** The claim that the records support is narrower than the one this evaluation was designed to confirm. Inside the formula class the pooled procedure is accurate: level with a control-function regression, ahead of the other baselines, and with a positive verdict that is right in 82 of 83 runs. Outside the class nonparametric estimators are more accurate: a penalized sieve, a tuned kernel IV and a control-function spline are closer to the law in 159, 162 and 191 of 240 runs at $n = 2{,}000$. The search still improves on the templates alone (15 of 20 laws). The positive verdict is rare outside the class (56 of 320 runs) and right in 43 of them, below the 80% expected. A fallback to the penalized sieve where the verdict is withheld is not better than the penalized sieve alone. The selection rule, and not only the search, misses the true form: given it, the rule selects it in 64 of 128 runs. The procedure selects a parametric form and gives a verdict that can abstain; these records do not support presenting it as a way to discover the form of the law. What the evaluation does not cover: more than one regressor, a weak or intermediate instrument, dependent data, laws inside the class with more than three constants, and more than four seeds per cell.

Records: `experiments/phase18/runs.jsonl` (one line per search, 2,560), `arms.jsonl` (the scoring of every candidate set, 512), `analysis.jsonl` (the baselines, the errors and the whole-set verdicts, 512), `stable_check.jsonl` (512), [`summary.md`](experiments/phase18/summary.md), [`expectations.md`](experiments/phase18/expectations.md), [`byseed.md`](experiments/phase18/byseed.md). The searches and their scoring took 28.0 h with 3 workers, the analysis 68 minutes, the stable check 74 s.

### 12.18 Numerical audits of the report: three statistics, the whole accepted set, and the minimizations (Phase 19)

The report keeps a form when its $S$ statistic is at most the 95% point of $\chi^2(K)$, and calls the selected formula concordant when the kept forms agree (§6.4). The proposition behind it is stated for the Anderson–Rubin statistic at its infimum over the constants. What the code runs differs in three ways: the statistic has two numerical guards (the constants are restricted to an envelope, values of the formula within 3 max$|y|$, and the residuals are winsorized inside the weight, the cap, while the moments keep them as they are); its minimum is a local search from two starts, three for the selected form; and "concordant" compares one fit per kept form. Referee reports asked what each of the three does to the set and to the verdict. This phase measures them. The specifications and the code were committed before any of its runs (commit `9d2f2e8`).

**What was specified in advance and what was not.** One part is a study on new samples specified before any of them was drawn: the size and power of three statistics (Part 2 of `experiments/phase19_stat.py`), with no expectation written down other than an ordering that follows from the definitions. The other three parts are computed on runs of §12.16 whose results had been read, and are **not pre-specified** as evaluations: for them the subset of runs, the procedure and the rules were fixed in the docstrings before anything was computed on the subset, and the scripts were tested on trial runs only. The subset, "the audit subset", is the 216 runs of §12.16 in the cells `strong`, `het` and `D8`, seeds 500 and 501, all 36 laws, first search, with the candidates of the method (the plain front and the eleven templates). The samples are drawn again from their seeds; a copy of the report that exposes each step (`experiments/phase19_common.py`) returns the saved diagnostic in 215 of the 216 runs, and the tables use those 215. Nothing here changes the method or any count of §12.11 to §12.17.

The paper now names the two objects apart: the set of the proposition is a confidence set for an exact test at the infimum; the set that the report computes is "the screened set", and its statistic "the guarded statistic". The results below are why.

**Three statistics** (`experiments/phase19_stat.py`, [`experiments/phase19/stat.md`](experiments/phase19/stat.md)). (i) Conventional: the Anderson–Rubin statistic with no envelope and no cap, against $\chi^2_{K, 0.95}$. (ii) Guarded: the statistic of the report as coded, against the same critical value. (iii) Calibrated: the guarded statistic against the 95% quantile of the weighted sum of $\chi^2_1$ variables that the cap implies, with weights of at least one, computed by Imhof's formula at the minimizer of the guarded statistic. By construction (iii) keeps every form that (ii) keeps. In all three the minimum is the local search of the report.

*Size on new samples (pre-specified).* The four textbook laws with their own forms; five designs: D1, `het`, D2, D7, and `t3`, a sample of D1 whose structural error is rescaled to a Student $t(3)$ law; $n = 2{,}000$ with $K$ of 7, 13 and 26 and $n = 8{,}000$ with $K$ of 13 and 20, so that $K$ varies separately from $n$; seeds 1,900,000 and above; 200 samples per design and law at $n = 2{,}000$ and 40 at $n = 8{,}000$ (4,800 samples). Rejection of the true form at the true constants, in percent of samples, the four laws pooled; the nominal value is 5%:

| Design | $n$ | $K$ | Samples | (i) conventional | (ii) guarded | (iii) calibrated | Cap binds, % of samples |
|---|---|---|---|---|---|---|---|
| D1 | 2,000 | 7 / 13 / 26 | 800 | 4.0 / 5.5 / 3.5 | 4.0 / 5.5 / 3.5 | 4.0 / 5.5 / 3.5 | 0 |
| `het` | 2,000 | 7 / 13 / 26 | 800 | 2.5 / 4.5 / 3.5 | 7.4 / 8.0 / 7.2 | 2.9 / 4.0 / 2.5 | 100 |
| D2 | 2,000 | 7 / 13 / 26 | 800 | 4.0 / 5.5 / 3.5 | 4.0 / 5.5 / 3.5 | 4.0 / 5.5 / 3.5 | 0 |
| D7 | 2,000 | 7 / 13 / 26 | 800 | 5.0 / 6.0 / 5.0 | 5.0 / 6.0 / 5.5 | 5.0 / 6.0 / 5.0 | 91 to 93 |
| `t3` | 2,000 | 7 / 13 / 26 | 800 | 3.0 / 5.5 / 4.0 | 8.5 / 11.5 / 14.0 | 3.0 / 6.0 / 3.5 | 100 |
| D1 | 8,000 | 13 / 20 | 160 | 2.5 / 2.5 | 2.5 / 2.5 | 2.5 / 2.5 | 0 |
| `het` | 8,000 | 13 / 20 | 160 | 2.5 / 2.5 | 7.5 / 8.1 | 2.5 / 2.5 | 100 |
| D2 | 8,000 | 13 / 20 | 160 | 2.5 / 2.5 | 2.5 / 2.5 | 2.5 / 2.5 | 0 |
| D7 | 8,000 | 13 / 20 | 160 | 12.5 / 2.5 | 12.5 / 2.5 | 10.0 / 2.5 | 100 |
| `t3` | 8,000 | 13 / 20 | 160 | 5.0 / 5.0 | 7.5 / 17.5 | 5.0 / 2.5 | 100 |

Where the cap binds in every sample, under the heteroskedastic error and under the $t(3)$ error, the guarded statistic rejects the true form at the true constants in 7.2% to 14.0% of samples at $n = 2{,}000$ and in 7.5% to 17.5% at $n = 8{,}000$, against a nominal 5%; the conventional and the calibrated statistics stay between 2.5% and 6.0% there. The over-rejection under $t(3)$ grows with $K$. The Monte Carlo standard error of a rate of 5% is 0.77 points with 800 samples and 1.7 with 160, so the rows at $n = 8{,}000$ are coarse (the 12.5% of D7 at $K = 13$ is 20 of 160 samples and is the same for the conventional statistic). Minimized over the constants, which is how the report uses it, the guarded statistic leaves the true form out in 0.4% to 8.0% of samples at $n = 2{,}000$ and in up to 10.6% at $n = 8{,}000$ (`t3`, $K = 20$); the size study of §12.16, which found 0.9% to 3.8%, had no design with a heavy-tailed error.

*Power on new samples (pre-specified).* The wrong forms are the templates that cannot reproduce the law, refitted as the report refits a candidate, on the first 10 samples of each design and law at $n = 2{,}000$ and the first 2 at $n = 8{,}000$. At $n = 2{,}000$ the conventional statistic retains 29.7% to 62.8% of the pairs of sample and wrong form, the guarded statistic 7.3% to 24.1% and the calibrated one 18.5% to 49.5%; a wrong form farther than 0.2 sd from the law is retained in 90% to 100% of samples by (i), 22.5% to 62.5% by (ii) and 62.5% to 75% by (iii). The guards are what gives the report its power against wrong forms, and they are also what breaks its level: the conventional statistic has the level and retains wrong forms at constants where the function is far from anything (median distances of the retained forms of 0.68 and above, and of 1e17 and more in some cells at $n = 8{,}000$). The power part has 40 samples per design at $n = 2{,}000$ and 8 at $n = 8{,}000$.

*The set and the verdict on the audit subset (not pre-specified).*

| Statistic | Other forms in the set, mean | Concordant | of which within 0.2 | Rejected |
|---|---|---|---|---|
| (i) conventional | 6.86 | 6 of 215 | 3 of 6 | 27 |
| (ii) guarded, as coded | 4.11 | 125 of 215 | 87 of 125 (70%) | 30 |
| (iii) calibrated | 4.54 | 118 of 215 | 80 of 118 (68%) | 26 |

The set differs between (i) and (ii) in 205 of the 215 runs. Of 4,204 forms, 594 are in the set under the conventional statistic and not under the guarded one, 476 of them farther than 0.2 from the reference function, and none the other way; under the conventional statistic 120 of the 125 concordant verdicts become discordant. The calibrated critical value adds 96 forms, 26 of them farther than 0.2, and turns 11 concordant verdicts discordant and 4 rejected ones concordant. The cap binds at the minimizer for 2,722 of the 4,204 forms (65%). The positive verdict of the report therefore depends on the guards: with the statistic of the proposition there would be almost none.

**The positive verdict at three levels** (`experiments/phase19_fullset.py`, [`experiments/phase19/fullset.md`](experiments/phase19/fullset.md); not pre-specified). Level 1 is the verdict as coded, agreement among representative fits, one per kept form. Level 2 asks for agreement over all the constants of the kept forms that the guarded statistic accepts: for each kept form the largest distance from the reference function over its accepted constants is computed by constrained optimization (`src/symiv/envelope.py`), an inner value, so the true one is at least as large. A third object, uncertainty beyond the candidates searched, is not measured by anything computed from a candidate set.

| | Positive | within 0.2 |
|---|---|---|
| Level 1, representative fits (the report) | 125 of 215 | 87 of 125 (70%) |
| of which the selected form is alone in the set | 4 | 0 of 4 |
| Level 2, functions: reference constants accepted and diameter at most 0.2 | 73 | 52 of 73 (71%) |
| Level 2, functions and constants: also no accepted constant at the bound of the cube | 39 | 27 of 39 (69%) |
| Sampled whole-set verdict of §12.12, as saved by §12.16 | 56 | 39 of 56 (70%) |

The stricter levels withdraw verdicts and do not make the remaining ones more accurate: 70%, 71% and 69%. The 86 verdicts that the strictest level withdraws are within 0.2 in 60 (70%). The four runs in which the selected form is alone in the set, where the report is concordant with nothing compared, are all farther than 0.2. Against the sampling of §12.12 the optimized diameter is larger by more than 10% in 53 of 125 runs and smaller in 3, where the optimization missed accepted constants that the sampling found. The diameter is flagged numerically uncertain for 122 of 690 accepted forms.

**An audit of the two minimizations** (`experiments/phase19_audit.py`, [`experiments/phase19/audit.md`](experiments/phase19/audit.md); not pre-specified as an evaluation). The $J$ that the selection ranks by and the $S$ that decides the set are minima computed by local searches from a few starts. The audit repeats each with a much larger search (40 Latin-hypercube starts, least squares and L-BFGS-B from each, a Nelder–Mead polish, differential evolution); the audited minimum is the lowest value found, the report's included, so it is a better upper bound on the infimum and not the infimum. A minimum is "not reached" when the audited one is lower by more than 0.1.

| | Count |
|---|---|
| Forms with an audited $S$ | 4,035 |
| $S$ minimum not reached | 885 (22%), of which 274 reported infinite and audited finite |
| among the 1,083 forms in the set by either value | 137 |
| Forms that enter the set / leave it | 21 / 0, in 20 runs |
| Candidates with an audited $J$ | 4,117 |
| $J$ minimum not reached | 701 (17%) |
| Runs whose selected form changes | 6 of 215 |
| Runs whose verdict changes | 6 of 215 (positive verdict lost in 3, gained in 2) |
| Runs by the rule fixed in advance: stable / uncertain / unstable | 123 / 81 / 11 |

| Verdict | Concordant | within 0.2 |
|---|---|---|
| As reported | 125 of 215 | 87 of 125 (70%) |
| Audited $S$, selection as reported | 124 of 215 | 87 of 124 (70%) |
| Audited $J$ and $S$ | 124 of 215 | 87 of 124 (70%) |

The search of the report stops above the minimum for 22% of the forms, and most of those are forms far outside the set, for which it does not matter: the set changes in 20 runs, the verdict in 6, and the share of positive verdicts that are right is 70% before and after. Of the 21 forms that enter the set, 5 are farther than 0.2 from the reference function at the audited minimizer. By the rule, 92 of the 215 runs are numerically uncertain or unstable: in them a minimum that matters was not reached, whether or not the output changed. The two-step fit inside the report, the pilot weight and the bisection of the intervals were not audited.

**What this does and does not show.** The set that the report computes is a screen and not a confidence set, for three measured reasons: its statistic rejects the true form at the true constants in up to 14.0% of samples at $n = 2{,}000$ and 17.5% at $n = 8{,}000$ where the errors are heteroskedastic or heavy-tailed; its minimization stops above the minimum for 22% of the forms; and "concordant" compares one fit per form, while 86 of 125 positive verdicts do not survive a comparison over all accepted constants. A calibrated critical value restores the level at the true constants in this study, at the cost of retaining more wrong forms (18.5% to 49.5% of the pairs at $n = 2{,}000$, against 7.3% to 24.1%); it is not used by the method and was not evaluated as a replacement. The accuracy of the positive verdict, about 70% on this subset, is the same under every variant, so none of these corrections would have rescued the expectations that failed in §12.16 and §12.17. The audits are on 216 runs of one evaluation, chosen before they were computed and after its results had been read; the size study does not cover a weak instrument, clustered data or two regressors.

Records: `experiments/phase19/stat_sets.jsonl` (216), `stat_size.jsonl` (4,800 samples in 960 blocks of 5), `fullset.jsonl` (216), `audit.jsonl` (216), and the three `.md` files. Compute, from the records: the size and power study 10.56 worker-hours, the three levels 3.56 worker-hours, the audit 15.89 worker-hours (median 253 s per run).

### 12.19 The two applications under other searches, assumptions and covariances (Phase 20)

§12.9 and §12.11 report one search per run for each application, and §12.16 computes the functionals of the food-at-home Engel curve on ENIGH 2022 from that one search. This phase asks what those results depend on. For the Engel curve of food at home (all 32,007 households, $K = 32$, tests clustered by the 9,003 primary sampling units): the randomness of the search, a bounded violation of the exclusion restriction, the survey weights and the sample design, and four summaries of the uncertainty of the share and of the elasticity at median expenditure. For the orange-juice demand (11 products, two sets of controls, $K = 6$): a covariance of the moments that allows dependence across weeks. For every formula that the applications report: its domain (poles, invalid operations, budget shares outside $[0, 1]$, kinks). And for discrete instruments: a rank safeguard, applied to the schooling application and to saved simulation runs.

**None of this is pre-specified.** Every analysis was written after the results of the applications had been read, on data that had already been analysed, and each record says so in its title. What each script fixed in its docstring before its own first run is its design: the number of searches and the pooling rule; the two directions and the grid of the exclusion exercise; the four weighting cells, the two bootstrap schemes and their seeds; the covariance estimators and their lags; the intervals and the tolerance of the domain check; the rank rule and its tolerance; the four uncertainty summaries. The scripts were committed (`87ee1e2`) before the records (`013d67b`, `8ca4718`, `77abcf2`). Six computations were added after a first report had been read and are not in those lists: the comparison of the quadratic with the Working–Leser line (`phase20_exclusion.py --part quad`), the audit of the rejections in the orange-juice runs (`phase20_oj.py --part audit`), the domain check of the orange-juice selections under the five covariances, the range over the accepted constants for the pooled set, the sieve by its number of splines (units `envp` and `sievej` of `phase20_uncertainty.py`), and two additions to the report of the weighted analysis that use saved records only. The figure first highlighted the selection of the saved single search and was changed when the pooled analysis became the output of the application.

"The saved search" below is the single search of §12.9, whose selection with the candidates of the method (its front and the eleven templates, §12.11) is `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)`, with `x0` log expenditure: $S = 38.9$ against a critical value of 46.2, "concordant", 1 of 18 candidates not rejected, a share at median expenditure of 0.361 and an elasticity of 0.495 (§12.16). The forms that the $S$ test does not reject are called the non-rejected forms; that set is a screened set of the candidates that the searches proposed and is not a confidence set. For a selected formula and for every candidate of its report the $S$ test is the guarded statistic of the report (§12.18) at the value where its local search stops. The tests of the fixed textbook forms are not: in the Engel-curve scripts they are computed with the envelope and without the winsorized weight, and in the orange-juice scripts without either guard.

**Five searches** (`experiments/phase20_stability.py`, [`experiments/phase20/stability.md`](experiments/phase20/stability.md)). The search is stochastic. Protocol: five independent squared-error searches with the settings of the application and no seed; each front analysed with the templates by `phase17_enigh.analyse_one` (selection, report, reduced-form check, non-rejected forms at their $S$ minimizers, functionals); the five fronts pooled with the templates into one candidate set, one candidate per distinct form, analysed the same way. The pooled analysis is the output of the protocol; the five single analyses measure what one search would have given. The saved search is not among the five. The fronts have 8, 8, 8, 11 and 9 formulas, and the pool with the templates has 36 candidates.

| Candidates | Selected formula | S (critical 46.2) | Verdict, before and after the check | Check deviation | Not rejected | Share at the median | Elasticity at the median | Elasticity, range over the non-rejected | f'' at p25, p50, p75 (selected) |
|---|---|---|---|---|---|---|---|---|---|
| saved search (reference) | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 | concordant | 0.026 | 1 of 18 | 0.361 | 0.495 | 0.494 to 0.494 | -, -, - |
| search 1 | `x0/(0.03593*exp(x0) + 4.464)` | 29.7 | concordant | 0.031 | 4 of 18 | 0.354 | 0.444 | 0.355 to 0.444 | -, +, + |
| search 2 | `Max(0.1075, log(0.739609429465532**x0*(x0 + 2.44511521759518)))` | 36.6 | concordant | 0.000 | 1 of 19 | 0.359 | 0.497 | 0.497 to 0.497 | -, -, - |
| search 3 | `Max(0.1267, -0.5178*x0 + 1.917*log(x0))` | 49.0 | rejected | 0.013 | 0 of 18 | 0.365 | 0.486 | – | -, -, - |
| search 4 | `2.111 - log(x0)` | 62.9 | rejected | 0.026 | 1 of 20 | 0.352 | 0.510 | 0.487 to 0.487 | +, +, + |
| search 5 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 | concordant | 0.026 | 2 of 19 | 0.361 | 0.495 | 0.494 to 0.500 | -, -, - |
| five fronts pooled | `x0/(0.03593*exp(x0) + 4.464)` | 29.7 | concordant | 0.031 | 8 of 36 | 0.354 | 0.444 | 0.355 to 0.500 | -, +, + |

- The five searches select five different forms. Three selections are reported as concordant and two fail their own $S$ test; the reduced-form check changes no verdict. One search of five (the fifth) returns the formula of the saved search, and one (the first) the pooled selection.
- Across the five selections the share at the median is 0.352 to 0.365 and the elasticity 0.444 to 0.510; both signs of $f''$ occur at the median. The largest absolute difference of the share between two selections between the 1st and 99th percentiles of expenditure is 0.077.
- By the root mean square difference over the sample, in standard deviations of the pooled selection's fitted values, the selections are 0.000, 0.106, 0.129, 0.183 and 0.099 from the pooled selection (searches 1 to 5), and the saved search 0.099.
- The pooled selection passes its $S$ test with 7 of the 35 other candidates; the farthest is 0.07 standard deviations from it by the report's distance. The eight forms give a share at the median of 0.354 to 0.361 and an elasticity of 0.355 to 0.500, with both signs of $f''$ at each quartile. The verdict "concordant" therefore covers elasticities at the median that differ by 0.14.
- The set of one form that the saved search returned with a positive verdict became a set of eight under five searches. Which narrow set a single search returns is a matter of chance.
- Searches took 28 to 350 s, a single analysis 287 to 977 s and the pooled analysis 680 s.

**The eight non-rejected forms of the pooled set, and all their accepted constants** (stability.md; [`experiments/phase20/uncertainty.md`](experiments/phase20/uncertainty.md), section "The pooled five-search set"; kinks and shares outside $[0, 1]$ from [`experiments/phase20/domain.md`](experiments/phase20/domain.md)). The accepted constants of a form are those in the cube $[-10, 10]^p$ at which its Anderson–Rubin statistic, with the guards of the report, is at most the critical value; the range of a functional over them is computed with `symiv.envelope` by a multistart search and by a continuation, and is an inner approximation: every end is an accepted point that the computation found, so the true range is at least as wide. "B": an end is at the bound of the cube. "?": the two computations of an end disagree.

| Form at its S minimizer | Constants | S | Share at the median: at the minimizer | over the accepted constants | Elasticity: at the minimizer | over the accepted constants | Active kink (percentile of the sample) | Households with a fitted share outside [0, 1] |
|---|---|---|---|---|---|---|---|---|
| `x0/(0.03598*exp(x0) + 4.452)` (the selection) | 2 | 29.68 | 0.354 | 0.349 to 0.359 | 0.444 | 0.413 to 0.474 | – | 0 |
| `x0/(Max(3.759, 0.03673*exp(x0)) + 4.181)` | 3 | 25.76 | 0.354 | 0.348 to 0.360 | 0.427 | 0.361 to 0.474 ? | 4.628 (2.6) | 0 |
| `x0/(0.03479*exp(x0) + Max(4.661, x0 - 1.048))` | 3 | 27.29 | 0.356 | 0.347 to 0.362 | 0.403 | 0.363 to 0.476 ? | 5.709 (43.1) | 0 |
| `x0/(0.03249*exp(x0) + Max(5.045, 2.522*x0 - 9.148))` | 4 | 25.99 | 0.356 | 0.344 to 0.368 B | 0.355 | 0.295 to 0.477 B | 5.627 (37.5) | 0 |
| `Max(0.1068, log(0.739551591586512**x0*(x0 + 2.44851547345486)))` | 3 | 36.64 | 0.359 | 0.356 to 0.362 | 0.497 | 0.469 to 0.523 | 7.138 (97.6) | 0 |
| `2.212 - 1.056*log(Max(4.73272019842707, x0))` | 3 | 42.91 | 0.354 | 0.352 to 0.357 | 0.487 | 0.473 to 0.500 | 4.733 (3.7) | 46 below 0 |
| `Max(0.114, -0.3551*x0 + log(x0) + 0.664)` | 3 | 38.86 | 0.361 | 0.358 to 0.364 | 0.494 | 0.467 to 0.518 | 7.049 (96.9) | 0 |
| `Max(0.1037, -0.009962*x0**2 - 0.3679*log(x0) + 1.341)` | 4 | 37.34 | 0.358 | 0.352 to 0.365 | 0.500 | 0.473 to 0.524 | 7.172 (97.8) | 2 above 1 |
| Union of the eight | | | 0.354 to 0.361 | 0.344 to 0.368 B | 0.355 to 0.500 | 0.295 to 0.524 B ? | | |

- The elasticity at median expenditure is not pinned down. It is 0.444 for the selection, 0.413 to 0.474 over the accepted constants of its form, 0.355 to 0.500 across the eight forms at their $S$ minimizers, and 0.295 to 0.524 (0.30 to 0.52) over all the accepted constants of the eight forms. The lower end comes from the form with four constants, whose range is attained with a constant at the bound of the cube; without that form the union starts at 0.361.
- The share at the median is 0.344 to 0.368 over all the accepted constants of the eight forms.
- For every form the statistic recomputed at the saved $S$ minimizer equals the saved $S$, and no lower minimum was found. The computation ran in five resumable units per form (40 units, 152 minutes in all; 555 to 1,794 s a form).
- Three of the eight forms have a floor that binds at the 96.9th to 97.8th percentile of the sample; between the 1st and 99th percentiles their elasticity runs from -0.826, -0.843 and -0.852 to 1.000 ([`experiments/phase20/figure.md`](experiments/phase20/figure.md)): just below the floor the forms imply that spending on food at home falls as expenditure rises, and above it the share is constant. Both are properties of the form. The selection has no kink, and its elasticity is 0.202 to 0.850 on that interval.

**A bounded violation of the exclusion restriction** (`experiments/phase20_exclusion.py`, [`experiments/phase20/exclusion.md`](experiments/phase20/exclusion.md)). The instrument, log household earnings, is excluded from the share equation by assumption. In the manner of Conley, Hansen and Rossi (2012), $E[u \mid Z] = 0$ is replaced by $E[u \mid Z] = \gamma\,\psi(Z)$ for a known direction $\psi$; each grid point is the unchanged procedure applied to $y - \gamma\,\psi(Z)$, with the candidates of the saved search (its front and the templates; nothing is searched again). Directions: `lin`, log earnings standardized in the sample; `sq`, its square, standardized again. Grid: $\gamma$ of 0, ±0.25, ±0.5, ±1 and ±2 percentage points of the share per standard deviation of $\psi$, 17 analyses. The least-squares slope of the share on $\psi$ is -5.39 points per standard deviation in the first direction and +0.17 in the second, so the two directions are not comparable in these units. The unit $\gamma = 0$ reproduces the saved analysis of §12.16 (same form, verdict and $S$).

| Direction | γ (pp) | γ / reduced-form slope | Selected formula | S (critical 46.2) | Verdict, before and after the check | Not rejected | Share at the median | Elasticity at the median | Working–Leser S | Quadratic S | Sieve: share, elasticity |
|---|---|---|---|---|---|---|---|---|---|---|---|
| lin | -2 | +0.37 | `Max(0.1658, -0.4183*x0 + 1.589*log(x0))` | 144.6 | rejected | 0 of 18 | 0.366 | 0.604 | 192.8 | 192.8 | 0.349, 0.450 |
| lin | -1 | +0.19 | `Max(0.1444, -0.4632*x0 + 1.737*log(x0))` | 66.8 | rejected | 0 of 18 | 0.365 | 0.550 | 106.3 | 103.2 | 0.349, 0.412 |
| lin | -0.5 | +0.09 | `Max(0.1245, -0.3435*x0 + log(x0) + 0.5968)` | 45.8 | concordant | 1 of 18 | 0.362 | 0.526 | 80.1 | 72.1 | 0.350, 0.392 |
| lin | -0.25 | +0.05 | `Max(0.1196, -0.3492*x0 + log(x0) + 0.6301)` | 40.0 | concordant | 1 of 18 | 0.361 | 0.510 | 73.1 | 61.5 | 0.350, 0.383 |
| | 0 | 0 | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 | concordant | 1 of 18 | 0.361 | 0.495 | 70.5 | 54.2 | 0.350, 0.373 |
| lin | +0.25 | -0.05 | `Max(0.1097, -0.3604*x0 + log(x0) + 0.6949)` | 42.0 | concordant | 1 of 18 | 0.361 | 0.479 | 72.1 | 50.1 | 0.350, 0.364 |
| lin | +0.5 | -0.09 | `Max(0.1059, -0.3666*x0 + log(x0) + 0.7309)` | 49.2 | rejected | 0 of 18 | 0.361 | 0.462 | 77.6 | 49.0 | 0.356, 0.439 |
| lin | +1 | -0.19 | `0.02446*x0**2 - 0.486*x0 + 2.345` | 53.8 | rejected | 0 of 18 | 0.348 | 0.420 | 98.1 | 53.2 | 0.355, 0.421 |
| lin | +2 | -0.37 | `0.02963*x0**2 - 0.5675*x0 + 2.642` | 77.9 | rejected | 0 of 18 | 0.346 | 0.355 | 161.3 | 76.3 | 0.353, 0.385 |
| sq | -2 | -11.92 | `3.353*x0*exp(-0.696955647652166*x0)` | 151.8 | rejected | 0 of 18 | 0.340 | 0.475 | 274.1 | 144.4 | 0.352, 0.512 |
| sq | -1 | -5.96 | `0.02585*x0**2 - 0.4816*x0 + 2.272` | 93.3 | rejected | 0 of 18 | 0.347 | 0.478 | 155.4 | 92.2 | 0.355, 0.484 |
| sq | -0.5 | -2.98 | `Max(0.1289, -0.357*x0 + log(x0) + 0.6741)` | 66.7 | rejected | 0 of 18 | 0.360 | 0.487 | 101.2 | 65.9 | 0.349, 0.370 |
| sq | -0.25 | -1.49 | `Max(0.122, -0.356*x0 + log(x0) + 0.6691)` | 48.3 | rejected | 0 of 18 | 0.361 | 0.491 | 81.2 | 56.7 | 0.349, 0.372 |
| sq | +0.25 | +1.49 | `Max(0.1063, -0.3534*x0 + log(x0) + 0.6545)` | 42.1 | concordant | 1 of 18 | 0.362 | 0.499 | 72.4 | 62.0 | 0.351, 0.375 |
| sq | +0.5 | +2.98 | `Max(0.09764, -0.3521*x0 + log(x0) + 0.6475)` | 57.5 | rejected | 0 of 18 | 0.362 | 0.503 | 86.5 | 80.1 | 0.351, 0.376 |
| sq | +1 | +5.96 | `Max(0.08225, -0.3521*x0 + log(x0) + 0.6489)` | 106.1 | rejected | 0 of 18 | 0.363 | 0.505 | 132.3 | 130.0 | 0.353, 0.379 |
| sq | +2 | +11.92 | `Max(0.04792, -0.3542*x0 + log(x0) + 0.6633)` | 208.4 | rejected | 0 of 18 | 0.366 | 0.502 | 227.8 | 227.8 | 0.356, 0.385 |

- What does not change: the $S$ test rejects the Working–Leser line and the quadratic at every point of the grid (every statistic of the two columns is above 46.2). The share at the median of the selected formula is 0.360 to 0.362 for $|\gamma| \le 0.5$ and 0.340 to 0.366 over the 17 analyses.
- What changes: the selected formula passes its own $S$ test, and the verdict is "concordant", at four of the sixteen points with $\gamma \ne 0$ (`lin` -0.5, -0.25 and +0.25; `sq` +0.25), and at each of them the selected form is the only one not rejected. The verdict is no longer "concordant" from $|\gamma|$ of 0.5 (`lin` +), 1 (`lin` -), 0.5 (`sq` +) and 0.25 (`sq` -).
- The elasticity at the median leaves the conditional bootstrap interval of §12.16, [0.478, 0.514], at $|\gamma| = 0.5$ in the linear direction (0.526 and 0.462). It is 0.462 to 0.526 over the 9 analyses with $|\gamma| \le 0.5$, 0.420 to 0.550 over the 13 with $|\gamma| \le 1$, and 0.355 to 0.604 over the 17.
- The selected form differs from that at $\gamma = 0$ from $|\gamma| = 1$ in three of the four cases, in two of them a quadratic that is convex where the selection at $\gamma = 0$ is concave. The sign of $f''$ at the median of the selected formula changes at $|\gamma| = 1$ in `lin` + and `sq` -.
- The deviation of the reduced-form check is 0.015 to 0.033 over the grid: the nuisance space of the check contains a spline in the instrument, which spans the first direction and nearly spans the second, so the check does not detect these violations.
- In two rows (`lin` -2, `sq` +2) the statistic of the quadratic equals that of the line to the digit printed. `--part quad` repeats the two tests and keeps the constants: the difference is 0.000 (192.757 and 192.757) and 0.022 (227.815 and 227.794), the $S$-minimizing coefficient of the squared term is -0.00003 and +0.00066, the constants are interior, and a longer minimization from two starts does not lower the statistic of the quadratic. In the other 15 analyses the quadratic is below the line by at least 2.3. The equality is a property of two nested tests at those points.
- Limits: two directions; the candidates of one search; a rejection at $\gamma \ne 0$ says that none of these 18 candidates satisfies the moments of the shifted outcome, and a new search on each shifted outcome, which is not made, could propose others. A rejection cannot tell a direct effect of earnings from a wrong form. 17 units, 117 minutes in all.

**Survey weights and the sample design** (`experiments/phase20_weighted.py`, `src/symiv/reduced_form_weighted.py`, [`experiments/phase20/weighted.md`](experiments/phase20/weighted.md)). §12.16 puts the expansion factors in the moments, the quantiles and the bootstrap, and leaves the search and the reduced-form check unweighted. Here one new search has the weights (normalized to mean one) in its squared-error loss, with `random_state` 0, and the check has a weighted version (weighted projections and means; the Wald statistic clustered by sampling unit; the threshold 0.10, which was set for the unweighted check and which no simulation has examined for the weighted one). Cells are named by (search, moments), U unweighted and W weighted; UU and UW are the saved analyses of §12.16. The weighted front has 8 formulas, the unweighted 9, and 4 forms are on both.

| Cell (search, moments) | Selected formula | S (critical 46.2) | Verdict | Not rejected | Check, unweighted: deviation (Wald, p) | Check, weighted: deviation (Wald, p) | Verdict after the check of the cell | Share at the median | Elasticity at the median | f'' at p25, p50, p75 |
|---|---|---|---|---|---|---|---|---|---|---|
| UU | `Max(0.1147, -0.3549*x0 + log(x0) + 0.6631)` | 38.9 | concordant | 1 of 18 | 0.026 (23.3, 0.0001) | 0.032 (16.9, 0.0020) | concordant | 0.361 | 0.495 | -, -, - |
| UW | `Max(0.1009, -0.3545*x0 + log(x0) + 0.6684)` | 41.3 | concordant | 2 of 18 | 0.029 (29.7, <0.0001) | 0.036 (21.4, 0.0003) | concordant | 0.363 | 0.496 | -, -, - |
| WU | `2.111 - log(x0)` | 62.9 | rejected | 0 of 18 | 0.026 (54.1, <0.0001) | 0.028 (30.0, <0.0001) | rejected | 0.352 | 0.510 | +, +, + |
| WW | `2.118 - log(x0)` | 69.7 | rejected | 0 of 18 | 0.026 (54.1, <0.0001) | 0.028 (30.0, <0.0001) | rejected | 0.354 | 0.516 | +, +, + |

- With the candidates of the unweighted search, weighting the moments keeps the form and the verdict; two forms are not rejected, with a share of 0.363 to 0.366 and an elasticity of 0.469 to 0.490.
- With the candidates of the weighted search the selection is `c - log(x0)`, which fails its $S$ test with weighted moments (69.7) and with unweighted ones (62.9), and no candidate passes. Between UW and WW the selected form and the verdict differ; the share at the median differs by -0.010 and the elasticity by +0.020. This is one draw of a stochastic search against another: the fourth of the five unweighted searches above selects `2.111 - log(x0)` and rejects it too. The effect of the weights on the search cannot be separated from the randomness of the search on one draw each, and the weighted search was not repeated.
- The weighted check gives deviations of 0.028 to 0.036 and the unweighted one 0.026 to 0.029; no verdict changes. The Wald test rejects a deviation of zero in every row, for both versions (p below 0.01): with 32,007 households a deviation of about 0.03 standard deviations of the fitted function is distinguishable from zero. The rule of the method does not use the Wald test; it withholds a positive verdict when the deviation exceeds 0.10. So none of these formulas is the conditional mean exactly under the control-function condition, and what they miss is small.
- The design in the sample: 9,003 sampling units in 558 strata; units per stratum, median 8 and maximum 138; 12 strata have one unit (36 households) and 57 have two. For the cell UW, with 200 replications each and the constants of the selected form refitted, a bootstrap of the sampling units from the whole sample gives the share at the median [0.358, 0.367] and the elasticity [0.469, 0.522]; a bootstrap of the units within each stratum (strata with one unit kept fixed) gives [0.359, 0.366] and [0.467, 0.527]. The ratio of the bootstrap standard deviations, stratified over unstratified, is 0.89 for the share at the median, 1.04 for the elasticity and 1.05 for the difference of the share between the third and first quartiles.
- The bootstrap of §12.16 for the same cell is the first scheme with another seed and gives [0.359, 0.367] and [0.470, 0.526]. The Monte Carlo standard deviation of an end of a percentile interval from 200 replications is 0.0006 and 0.0003 for the share and 0.003 and 0.004 for the elasticity, so the two agree to within that noise.
- Not done: the stratified scheme does not apply the Rao–Wu rescaling, so with few units in a stratum it understates the variance there by a factor of about $(n_h - 1)/n_h$; neither scheme repeats the calibration of the expansion factors; both intervals are conditional on the selected form; only the cell UW was bootstrapped.

**Four summaries of uncertainty, in the eight cells of §12.16** (`experiments/phase20_uncertainty.py`, uncertainty.md). For the share and the elasticity of food at home at median expenditure: (a) the bootstrap over sampling units within the selected form, from §12.16; (b) the range over the non-rejected forms at their $S$ minimizers, from §12.16; (c) the range over all the accepted constants of all the non-rejected forms, as defined above; (d) three estimators that do not depend on the search, the cross-validated sieve 2SLS, the penalized sieve and the control-function spline (consistent only under the control-function condition), each with the 2.5th and 97.5th percentiles over the same 200 resamples as (a), its tuning repeated on every resample. None of the four accounts for forms that the search did not propose, and none is a confidence interval for the structural function. The elasticity:

| Sample | Weighting | Verdict | Selected | (a) within the form | Forms | (b) across forms | (c) all accepted constants | (d) sieve 2SLS | penalized sieve | control-function spline |
|---|---|---|---|---|---|---|---|---|---|---|
| All households | U | concordant | 0.495 | [0.478, 0.514] | 1 | 0.494 to 0.494 | 0.467 to 0.518 | 0.373 [0.287, 0.577] | 0.749 [-0.788, 1.722] | 0.425 [0.370, 0.464] |
| All households | W | concordant | 0.496 | [0.470, 0.526] | 2 | 0.469 to 0.490 | 0.440 to 0.516 | 0.208 [-0.043, 0.481] | 0.444 [-0.580, 0.840] | 0.417 [0.352, 0.474] |
| Two members, no minor | U | rejected | 0.462 | [0.454, 0.475] | 2 | 0.412 to 0.463 | 0.381 to 0.464 | 0.242 [-1.891, 0.409] | 0.015 [-7.052, 0.917] | 0.297 [0.130, 0.420] |
| Two members, no minor | W | rejected | 0.455 | [0.442, 0.498] | 1 | 0.384 to 0.384 | 0.372 to 0.395 ? | 0.327 [-0.067, 0.447] | -0.045 [-0.604, 1.846] | 0.395 [0.188, 0.553] |
| Three members, one minor | U | concordant | 0.387 | [0.348, 0.434] | 8 | 0.320 to 0.466 | 0.024 to 0.493 ? | 0.341 [0.006, 0.436] | 0.120 [-2.137, 0.450] | 0.250 [0.123, 0.427] |
| Three members, one minor | W | concordant | 0.374 | [0.332, 0.438] | 8 | 0.277 to 0.459 | -0.048 to 0.494 B ? | -3.456 [-0.946, 0.471] | 0.130 [-2.131, 0.571] | 0.123 [-0.072, 0.322] |
| Four members, two minors | U | concordant | 0.446 | [0.386, 0.490] | 5 | 0.415 to 0.480 | 0.119 to 0.537 ? | 0.380 [0.004, 0.465] | 0.303 [0.001, 1.449] | 0.399 [0.256, 0.548] |
| Four members, two minors | W | discordant | 0.487 | [0.472, 0.602] | 8 | 0.376 to 0.477 | -0.367 to 0.531 B ? | 1.496 [-0.105, 0.498] | 0.616 [-0.694, 1.157] | 0.478 [0.286, 0.640] |

and the share:

| Sample | Weighting | Selected | (a) within the form | (b) across forms | (c) all accepted constants | (d) sieve 2SLS | penalized sieve | control-function spline |
|---|---|---|---|---|---|---|---|---|
| All households | U | 0.361 | [0.359, 0.364] | 0.361 to 0.361 | 0.358 to 0.364 | 0.350 [0.345, 0.364] | 0.351 [0.335, 0.424] | 0.355 [0.352, 0.358] |
| All households | W | 0.363 | [0.359, 0.367] | 0.363 to 0.366 | 0.359 to 0.369 | 0.360 [0.354, 0.372] | 0.367 [0.349, 0.397] | 0.357 [0.352, 0.362] |
| Two members, no minor | U | 0.326 | [0.320, 0.334] | 0.321 to 0.326 | 0.316 to 0.327 | 0.318 [0.295, 0.352] | 0.330 [0.194, 0.337] | 0.321 [0.313, 0.331] |
| Two members, no minor | W | 0.318 | [0.311, 0.345] | 0.312 to 0.312 | 0.310 to 0.313 | 0.311 [0.288, 0.330] | 0.312 [0.243, 0.353] | 0.315 [0.302, 0.326] |
| Three members, one minor | U | 0.349 | [0.342, 0.356] | 0.342 to 0.352 | 0.329 to 0.377 ? | 0.350 [0.339, 0.378] | 0.357 [0.314, 0.395] | 0.357 [0.346, 0.366] |
| Three members, one minor | W | 0.352 | [0.342, 0.363] | 0.352 to 0.363 | 0.334 to 0.390 ? | 0.409 [0.348, 0.446] | 0.374 [0.353, 0.459] | 0.359 [0.342, 0.373] |
| Four members, two minors | U | 0.379 | [0.370, 0.383] | 0.362 to 0.382 | 0.353 to 0.410 ? | 0.369 [0.358, 0.415] | 0.389 [0.362, 0.422] | 0.370 [0.359, 0.377] |
| Four members, two minors | W | 0.371 | [0.363, 0.380] | 0.364 to 0.387 | 0.354 to 0.419 ? | 0.449 [0.358, 0.458] | 0.445 [0.361, 0.475] | 0.371 [0.358, 0.383] |

- On all households, unweighted, the accepted constants of the one form move the elasticity over 0.467 to 0.518, about the width of the bootstrap. In the compositions the accepted constants matter more than the choice among the forms at their minimizers: for three members and one minor the elasticity is 0.320 to 0.466 across the eight forms and 0.024 to 0.493 over their accepted constants; for four members and two minors 0.415 to 0.480 and 0.119 to 0.537. Those lower ends are flagged as numerically uncertain, and in the weighted cells of the same compositions the lower ends (-0.048 and -0.367) are at the bound of the cube, so the cube sets them and not the data.
- The estimators of (d) are no better determined. On all households the interval of the elasticity is [0.287, 0.577] for the sieve 2SLS and [-0.788, 1.722] for the penalized sieve. The interval of the control-function spline, [0.370, 0.464], does not overlap the bootstrap interval of the selected formula, [0.478, 0.514]; the records do not say which is closer to the structural elasticity.
- In two weighted cells the point estimate of the sieve 2SLS, -3.456 and 1.496, lies outside its own percentile interval. All 200 replications of the three estimators were used in every cell; none failed.

**The sieve 2SLS by its number of splines** (units `sievej`; uncertainty.md). The sieve of (d) chooses the number $J$ of cubic B-splines among 4 to 10 by cross-validation, on the sample and again on every resample.

| Cell | J chosen on the sample | Elasticity at the median, J = 4, 5, 6, 7, 8, 9, 10 | Loss of the chosen J over the next | Resamples choosing J = 4, …, 10 | Resamples with the J of the sample |
|---|---|---|---|---|---|
| All households, U | 7 | 0.452, 0.456, 0.381, **0.373**, 0.435, 0.548, 0.941 | 0.97 | 50, 57, 56, 24, 10, 3, 0 | 24 of 200 |
| All households, W | 8 | 0.448, 0.458, 0.337, 0.354, **0.208**, 0.102, -1.258 | 0.94 | 44, 46, 77, 15, 15, 2, 1 | 15 of 200 |
| Two members, no minor, U | 6 | 0.348, 0.352, **0.242**, 0.276, -0.960, -0.707, -3.536 | 0.95 | 71, 19, 71, 15, 15, 5, 4 | 71 of 200 |
| Two members, no minor, W | 4 | **0.327**, 0.331, 0.209, 0.200, -0.351, -0.115, 3.520 | 0.73 | 89, 26, 63, 14, 4, 2, 2 | 89 of 200 |
| Three members, one minor, U | 4 | **0.341**, 0.348, 0.311, 0.337, -1.146, -0.913, -3.680 | 1.00 | 110, 27, 43, 17, 3, 0, 0 | 110 of 200 |
| Three members, one minor, W | 10 | 0.357, 0.309, 0.266, 0.309, -0.059, -0.139, **-3.456** | 0.97 | 98, 24, 25, 30, 17, 3, 3 | 3 of 200 |
| Four members, two minors, U | 4 | **0.380**, 0.392, 0.239, 0.282, 1.959, 1.608, 1.692 | 0.67 | 99, 55, 31, 12, 2, 1, 0 | 99 of 200 |
| Four members, two minors, W | 8 | 0.363, 0.358, 0.150, 0.050, **1.496**, 0.656, 1.429 | 0.92 | 92, 49, 29, 17, 4, 8, 1 | 4 of 200 |

- The cross-validation loss is nearly flat in $J$. The two point estimates outside their intervals are the sieve at a dimension that cross-validation chooses on the sample by a small margin and in 3 and 4 of 200 resamples, where the fit oscillates; 122 and 141 resamples choose 4 or 5. They are not an error of the weighted sieve or a derivative taken at a knot.
- On all households, unweighted, $J = 7$ is chosen on the sample (elasticity 0.373) and in 24 of 200 resamples; for $J$ of 4 to 8 the elasticity is 0.373 to 0.456 and the share 0.350 to 0.358; 107 resamples choose 4 or 5, at which it is 0.452 and 0.456. With weights $J = 8$ is chosen (0.208) and in 15 of 200 resamples; for $J$ of 4 to 8 the elasticity is 0.208 to 0.458. The difference between the unweighted and the weighted point estimate is a difference in the $J$ chosen: at equal $J$ the two differ by at most 0.05 for $J$ of 4 to 7.
- The point estimate of the sieve's elasticity is therefore not determined to better than its range over $J$ of 4 to 8, and the percentile interval, which includes the choice of $J$, is the summary to read. The share at the median is not sensitive to $J$ below 9. In every cell the percentile interval recomputed by these units equals that of (d).

**The figure of the forms** (`experiments/phase20_figure.py`, figure.md; `paper/figures/enigh_food_forms.pdf`, copy `experiments/phase20/enigh_food_forms.png`). All households, unweighted, log expenditure from 4.336 to 7.442 (1st to 99th percentile), quartiles at 5.428, 5.806 and 6.207. Upper panel, the share; middle, the elasticity $1 + f'/f$, with a line broken at an active kink; lower, the distribution of log expenditure. Drawn: the pooled selection (thick solid), the selection of the saved search (dotted), 11 other forms in grey (every other form not rejected in an analysis of this sample, at its $S$ minimizer, and the selection of the pool of four sources of §12.9), the sieve 2SLS (dashed) and the control-function spline (dash-dotted). No uncertainty band is drawn. On the interval the share runs from 0.113 to 0.601 for the pooled selection, 0.106 to 0.542 for the sieve and 0.095 to 0.663 for the control-function spline, whose elasticity is -0.166 to 0.656.

**The domain of the reported formulas** (`experiments/phase20_domain.py`, `src/symiv/domain.py`, domain.md). The selection discards a candidate whose residuals are not finite at the sample points; nothing in the criterion or the report keeps a share in $[0, 1]$ or excludes a pole between two sample points. Every formula that the applications report was checked, numerically (a grid of 4,001 points and bisection), on three intervals of its regressor in the sample of its run: central (1st to 99th percentile), sample (minimum to maximum) and wide (the sample range extended by 10% of its length on each side). None is refitted. The check is not a proof that a formula is regular. A formula that appears in two sources is counted in each.

| Source | Formulas | Violation on the central interval | on the sample range | on the wide interval | With an active kink in the sample range | Fitted share outside [0, 1] for at least one household |
|---|---|---|---|---|---|---|
| ENIGH, 24 runs (§12.11), method and pool | 48 | 13 | 22 | 23 | 18 | 22 |
| ENIGH, hold-out | 14 | 4 | 6 | 7 | 4 | 6 |
| ENIGH food at home, cells of §12.16 | 61 | 4 | 43 | 43 | 14 | 43 |
| FES | 42 | 0 | 1 | 11 | 1 | 1 |
| orange juice | 44 | 0 | 0 | 0 | 3 | – |
| schooling | 32 | 2 | 2 | 2 | 1 | – |
| Phase 20, exclusion | 22 | 0 | 4 | 4 | 18 | 4 |
| Phase 20, weighted | 7 | 0 | 2 | 2 | 5 | 2 |
| Phase 20, stability | 22 | 0 | 5 | 5 | 17 | 5 |
| orange juice, covariances of Phase 20 | 128 | 2 | 6 | 9 | 9 | – |
| all | 420 | 25 | 91 | 106 | 90 | 83 |

- Of the 48 selections of the 24 ENIGH runs, 13 give a negative share somewhere between the 1st and 99th percentiles of expenditure. The line selected for food away from home on all households, `0.03758*x0 - 0.1665`, reported as concordant, is negative for 453 of 32,007 households; the selection for communications is negative for 468; the method's concordant selection for public transport among households with minors is negative for 598 of 17,568. Four of the method's eight concordant selections are among the 13. A verdict is about the moment conditions and not about such restrictions.
- For food at home on all households, the selections of the saved search and of four of the five searches stay in $[0, 1]$ over the whole sample; the selection of the fourth search, `2.111 - log(x0)`, is below 0 for 35 households and above 1 for 10. The selection of the pool of four sources, `-0.7655 + 6.486/Max(4.954, x0)`, is negative for 18 households. The textbook forms have the same defect: the Working–Leser line is negative for 93 households and above 1 for one, the quadratic for 25 and 8.
- Poles: two of the 32 scored candidates of the schooling application have a pole between two adjacent values of schooling (neither is selected); on the FES the method's selection for fares among couples without children, `0.004939*x0/(x0 - 3.805)`, has a pole inside the range of the sample, and its selection for fuel in the same sample, `0.1147/(x0 - 3.366)`, the one concordant run there, has one just below the sample. The orange-juice selections are below.
- Kinks: 90 of the 420 formulas have an active kink inside the range of their sample. The convention of `symiv.domain.derivative` is that a derivative within 0.01 of an active kink is undefined and both one-sided values are reported. 0 of the 420 formulas have a quartile of the regressor within 0.01 of an active kink, so every share and elasticity quoted at a quartile in §12.16 and here is an ordinary value.
- Not covered: the non-rejected candidates other than the selection in the 24 ENIGH runs, on the FES and in the orange-juice runs, which were not saved at their $S$ minimizers.

**Orange juice: dependence across weeks** (`experiments/phase20_oj.py`, [`experiments/phase20/oj.md`](experiments/phase20/oj.md)). §12.9 shows that the instrument varies almost only by week and reports the runs with independent store-weeks and with week clusters. Clustering by week allows no dependence between weeks. Here the candidates of the method in the 22 saved runs are scored again, with nothing searched, under five covariances of the moments: independent store-weeks; clusters = weeks; and the Newey–West estimator with the Bartlett kernel over the week sums of the moment contributions, with 4, 8 and 13 lags (weeks on the calendar, sums not centred; with about 120 weeks and $K = 6$, 13 lags is a noisy estimate). The pilot weight, the $J$ statistics of the selection, the $S$ statistics and the report all use the chosen covariance. Under week clustering the computation reproduces the saved selection and verdict in 22 of 22 runs. With $\ln n$ in the BIC term (the method):

| Covariance | Runs | Concordant | Discordant | Rejected | Median number of other candidates not rejected (of the median number checked) | Same selected form as under week clustering | Constant elasticity rejected | Semi-log rejected |
|---|---|---|---|---|---|---|---|---|
| independent store-weeks | 22 | 3 | 1 | 18 | 0 (of 18) | 2 of 22 | 20 | 20 |
| clusters = weeks | 22 | 0 | 21 | 1 | 17 (of 18) | 22 of 22 | 1 | 0 |
| Bartlett, 4 lags | 22 | 0 | 21 | 1 | 17 (of 18) | 20 of 22 | 0 | 0 |
| Bartlett, 8 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 20 of 22 | 0 | 0 |
| Bartlett, 13 lags | 22 | 0 | 22 | 0 | 17 (of 18) | 19 of 22 | 0 | 0 |

- Allowing for serial dependence moves the result of week clustering towards fewer rejections: neither textbook form is rejected in any run at any lag, and at the median 17 of 18 other candidates pass. With $\ln$(number of weeks) in the BIC term the counts of verdicts are the same under the four covariances that allow weekly dependence (under independent store-weeks 4, 1 and 17), and the two conventions select different forms in 4, 2, 4, 5 and 3 of 22 runs under the five covariances.
- The one rejection under 4 lags is a failure of the minimization and not a rejection. For Citrus Hill 64 oz with the first set of controls the selection `3.74/x0**3.71` has $S = 19.9$ against 12.6 in the report, whose search stopped with a constant at the bound of the cube; minimized again from 24 more starts with the same guards, $S$ is at most 2.3, and the run is discordant. With that, the row for 4 lags is 22 discordant and none rejected.
- The audit covers every unit in which a selection under either BIC convention is reported as rejected (20 units). It overturns the rejection above (under both conventions) and no other: all 18 rejections under independent store-weeks (17 with $\ln$ weeks) and the one under week clustering stand. The larger search lowers three of those statistics, 87.7 to 76.0, 352.3 to 229.6 and 445.6 to 417.0, all far above 12.6. A rejection by the report can therefore be an artifact of its minimization, in the direction of rejecting too often; a non-rejection cannot, since it exhibits constants at which the statistic passes (§12.18 audits the same search on the simulations).
- $J$ and $S$ can be far apart under a covariance that the data contradict. For Florida Gold 64 oz with independent store-weeks the selection `-0.0263/(x0 - 1.55)` has $J = 16.2$ and $S = 445.6$: $J$ uses the pilot weight, built on the residuals of the sieve, whose standard deviation is 3.82 times that of the outcome for this product; with the formula's own residuals the statistic at the same constants is 459.2. The criterion can prefer a formula that the test rejects by a wide margin.
- Domain of the 128 selections (22 runs, five covariances, and the second BIC convention where it selects another form). Under week clustering none of the 24 has a violation on the range of prices or on the range extended by 10%. Under independent store-weeks 5 of 26 have a pole inside the range of prices, 2 of them between the 1st and 99th percentiles, with 9 to 1,109 of 9,649 store-weeks below the pole; all five are rejected. Under the Bartlett covariances 4 of 78 have a pole on the extended range, all for one product (Tree Fresh 64 oz) and all reported as discordant: with the first set of controls the selections at 4, 8 and 13 lags are hyperbolas with a pole at 1.419, 1.417 and 1.415, just below the lowest price of the sample (1.42), with no store-week below the pole, 9 within 0.05 of it and fitted values there of up to 23.9, 21.3 and 19.2; with the second set, 8 lags and $\ln$ weeks, `0.04081/(x0 - 1.545)` has its pole inside the range, 9 store-weeks below it and 16 within 0.05. The verdict "discordant" is about the moments and says nothing about the pole: the envelope that would exclude such constants is applied in the $S$ test and not in the criterion.
- Cross-check by a moving-block bootstrap of weeks (blocks of 4, 8 and 13 calendar weeks, 999 draws): the Anderson–Rubin statistic at the constants that minimize $S$ under week clustering, which bounds the $S$ statistic from above, rejects the constant-elasticity form in 1 run under week clustering and in none under the three Bartlett and the three block-bootstrap variances, the semi-log form in none under any, and the selection in 1 run under week clustering, none under the Bartlett variances and 1, 2 and 2 under the block bootstrap. The statistics with 8 lags are at the median 0.83 to 0.86 of those under week clustering; those of the block bootstrap of 8 weeks are 1.17 to 1.26 times those with 8 lags, so the two estimates of the serial dependence do not agree closely.
- 110 units, 87 minutes in all.

**A rank safeguard for discrete instruments** (`experiments/phase20_rank.py`, `src/symiv/rank_guard.py`, [`experiments/phase20/rank.md`](experiments/phase20/rank.md)). With an instrument of few support points, a candidate whose constants move the moments in as many independent directions as there are moments can set them to zero, and "not rejected" then says nothing about its form (§12.4). The rule: a candidate is not testable when the rank of its moment Jacobian at its fit (its effective parameters) is at least the rank of the instruments, both numerical ranks at a relative tolerance of 1e-8; it is then not listed as non-rejected, its distance from the selection does not count for or against the verdict, and a selected formula that is not testable gets the verdict "not testable", which is not a positive verdict.

| Applied to | Rank of the instruments | Candidates | Not testable | Effect |
|---|---|---|---|---|
| Schooling, 30 within-cohort contrasts | 31 | 15, at most 3 effective parameters | 0 | verdict "discordant" unchanged |
| Schooling, 3 overall contrasts | 4 | 15, at most 3 effective parameters | 0 | verdict "rejected" unchanged |
| The wrong four-constant formula of `phase5_discrete.py`, four-point instrument (D4), four laws | 4 | 4 effective parameters | flagged for all four laws | criterion at the fit 2.4e-03, 2.1e-33, 3.3e-33, 5.1e-32 at 1.31, 0.12, 0.15, 0.42 sd from the law |
| The same formula, continuous instrument (D1) | 27 | 4 effective parameters | not flagged | criterion at the fit 3.4e-01 to 6.4e-04 |
| 60 saved runs of design D4 ($K = 4$) | 4 | 1,584 other than the selection | 280, in 48 of 60 runs | 276 of the 954 listed as non-rejected are removed; no verdict changes |

- In the 60 runs the recomputed verdict without the guard equals the saved one in 60 of 60. None of the 276 removed candidates has the true form, no selected formula is flagged, and the verdicts are 38 concordant and 22 discordant with and without the guard; the selected formula is the true form in 30 of the 38 concordant runs either way.
- In the schooling application the candidate with the fewest restrictions left has 28 with the first instrument set and 1 with the second; what the report shows there is weak identification and not an exact fit.
- The guard is not a proof of identification: fewer effective parameters than moments is necessary for the $S$ test to have power against a candidate and is not sufficient for its constants or its form to be identified, and the rank is evaluated at one point, the fit.

**What this does and does not show.**

- *The Engel curve of food at home.* On all households the $S$ test rejects the Working–Leser line and the quadratic, and no violation of the exclusion restriction on the grid removes that rejection. The share at median expenditure is 0.344 to 0.368 over all the accepted constants of the eight forms of the pooled set, and 0.340 to 0.366 over the grid of the exclusion exercise. The elasticity at the median is not pinned down: 0.355 to 0.500 across the eight forms, 0.30 to 0.52 over their accepted constants (the lower end at the bound of the cube), 0.444 to 0.510 across the five single-search selections, 0.420 to 0.550 for the saved search if earnings have a direct effect of up to one point, and 0.373 to 0.456 for the sieve as its number of splines goes from 4 to 8. The curvature is not determined: both signs of $f''$ occur among the five selections and among the eight forms.
- *No formula, and no verdict from one search, is a finding.* Five searches select five forms; two of the five selections fail their own test; the set of one form of §12.16 was narrow because one search proposed few alternatives; the weighted search ends in a rejection that one draw cannot attribute to the weights; and the positive verdict of the saved search holds at 4 of 16 points of the exclusion grid.
- *The bootstrap interval of a selected formula measures sampling error within one form.* On all households its width for the elasticity is 0.04 where the non-rejected forms span 0.15, and the interval of the control-function spline does not overlap it.
- *The screened set is not a confidence set.* It contains only forms that a search proposed; the range (c) is an inner approximation over a cube; none of the summaries accounts for forms that no search proposed or for the selection of the form.
- *The orange-juice result of §12.9 stands under serial dependence*: once the common weekly variation is allowed for, the report says that 121 weeks of cost variation do not determine the shape of demand, with 4, 8 or 13 lags as with week clusters. One rejection of the report was a failure of its own minimization.
- *The verdicts are about moment conditions.* Thirteen of 48 ENIGH selections give negative shares inside the central range, four of them with a positive verdict, and four orange-juice selections reported as discordant have a pole just below or inside the range of prices. The domain check and the rank guard are safeguards applied after the fact to saved formulas and runs; neither is part of the criterion, and no simulation has measured what imposing them in the selection would change.
- *Not examined:* more than five searches, or a repetition of the weighted search; a new search under each shifted outcome of the exclusion exercise, or directions other than the two; the other seven shares and the subsamples of §12.11 under any of these analyses; the Rao–Wu rescaling and the calibration of the weights; the threshold of the weighted check, which no simulation has examined; orange-juice candidates other than those of the saved searches. §12.21 recomputes the reduced-form checks of these analyses with the numerically stable version of the check.

Records: [`experiments/phase20/stability.md`](experiments/phase20/stability.md), [`exclusion.md`](experiments/phase20/exclusion.md), [`weighted.md`](experiments/phase20/weighted.md), [`uncertainty.md`](experiments/phase20/uncertainty.md), [`figure.md`](experiments/phase20/figure.md), [`domain.md`](experiments/phase20/domain.md), [`oj.md`](experiments/phase20/oj.md) and [`rank.md`](experiments/phase20/rank.md), each written by `--part report` of the script named above from the `.jsonl` (or `.json`) records beside it; the saved fronts of the new searches are `experiments/phase20/stability_fronts.json` and `weighted_front.json`. The shared helpers (the ENIGH sample with its design variables, the resumable records) are in `experiments/phase20_common.py`.

### 12.20 A re-analysis of the records of the five evaluations (Phase 21)

The five evaluations specified in advance (§12.11, §12.13, §12.14, §12.15, §12.16) report most of their outcomes as counts pooled over runs, for one candidate set and one verdict at a time. This phase counts their saved records again to answer questions that those counts leave open: what the eleven templates do without a search; how often a positive verdict (the report says concordant) is right by law and not by run; what a withheld verdict says about the formula; what to report when the verdict is withheld; how the counts move with the measure of error; and what each evaluation fixed before its data were drawn. **None of it was specified in advance.** Every script and every output file of the phase says so in its first lines: all of it was written and computed after the results of the five evaluations had been read, no expectation was written down, and the conventions were fixed after those results were known (the docstring of `experiments/phase21_reanalysis.py` lists them). No search is run and no new data are drawn: the samples are those of the evaluations, drawn again from their seeds, the candidates are those of the saved fronts, and the records of the evaluations are read only.

**The runs.** The 3,552 runs with one regressor: 688 of §12.11, 708 of §12.13, 512 of §12.14, 384 of §12.15 and 1,260 of §12.16. The 60 runs of §12.11 on the two-regressor law (no templates, no sieve of this kind, no check) and the 160 second searches of §12.16 (samples already counted) are left out, and enter only the table of failures. Below, "evaluation 1" to "evaluation 5" are these five in order. The method is candidate set (c) of every evaluation; "templates alone" is candidate set (b) of the same records. Errors are RMS$(\hat f - f_0)$ over the sample in sd of the law, "within 0.2" is an error of at most 0.2, and the amended verdict is positive when the report is concordant and the control-function deviation is at most 0.10. For evaluations 3 to 5 the deviation is that of their records. For evaluations 1 and 2 it is that of the exploration in which the check and its threshold were chosen (`experiments/phase15/exploration.jsonl`, §12.14), so their amended counts are development figures and not a test; the tables mark them. Before anything else is read from the script, `--part check` asserts sixteen headline counts of the evaluations from the records (505 of 688, 253 of 688, 292 and 352 of 371, 254 of 440, 82 and 161 of 200, 155 of 201, 98 of 101, 70 of 96, 50 of 53, 420 of 637, 301 of 347, 463 of 960, 46 of 160, 5 of 640).

**The samples share their draws, so the runs are not independent across laws.** `simulate` seeds its generator with the seed alone, so within an evaluation the draws of the instrument and of the two shocks are the same for every law at a given seed, design and sample size. The five evaluations have 20, 10, 8, 6 and 5 seeds, and their records hold 40, 18, 8, 12 and 15 distinct draws of the shocks ([`experiments/phase18/byseed.md`](experiments/phase18/byseed.md), written by `experiments/phase18_byseed.py`; the sixth evaluation has 4 seeds and 8 draws). Every pooled count below, every Wilson interval "runs independent" and every interval that resamples laws treats as separate runs samples that share their noise, and overstates its precision. The intervals are printed as the records give them and should be read with that in mind.

**Templates alone against the search.** The records of every evaluation hold, beside the method's selection, the selection among the eleven templates alone, made by the same criterion in the same call, on the same sample and with the same weight and starting values. For this phase the report and the check were also computed for that selection, with the eleven templates as its candidates (`--part tplreport`, 3,552 records, 0 exceptions), so the comparison is between two complete procedures: the method (M), and a menu of textbook forms with no search (T). "Same" counts the runs in which the two select the same function (errors that differ by at most 1e-9). "Sieve" counts the runs in which the selection is closer to the law than the cross-validated sieve of the run. The last four columns give the positive verdicts within 0.2 over the positive verdicts.

| Evaluation, runs | N | Same | M closer | T closer | Median error: M | T | Within 0.2: M | T | Sieve: M | T | Report positive, within 0.2: M | T | Amended positive, within 0.2: M | T |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1, textbook laws | 320 | 228 | 47 | 45 | 0.052 | 0.041 | 249 | 246 | 263 | 265 | 179/184 | 185/191 | 177/179 (development) | 183/185 |
| 1, held-out laws | 80 | 13 | 49 | 18 | 0.067 | 0.128 | 78 | 56 | 63 | 31 | 50/50 | 23/24 | 50/50 (development) | 22/22 |
| 1, twelve random laws | 288 | 75 | 178 | 35 | 0.124 | 0.325 | 196 | 119 | 179 | 89 | 123/137 | 62/93 | 116/119 (development) | 55/60 |
| 2, outside the class, n = 2,000 | 440 | 101 | 247 | 92 | 0.174 | 0.240 | 258 | 189 | 254 | 197 | 161/200 | 141/196 | 111/113 (development) | 114/114 |
| 2, outside the class, n = 8,000 | 88 | 12 | 59 | 17 | 0.121 | 0.234 | 70 | 40 | 41 | 17 | 46/48 | 27/29 | 42/42 (development) | 27/27 |
| 2, thirty random laws | 180 | 93 | 63 | 24 | 0.176 | 0.244 | 100 | 74 | 119 | 86 | 51/57 | 39/54 | 48/51 (development) | 33/40 |
| 3, textbook laws | 128 | 106 | 5 | 17 | 0.021 | 0.020 | 118 | 122 | 120 | 120 | 77/78 | 77/78 | 67/67 | 67/67 |
| 3, outside the class | 384 | 124 | 210 | 50 | 0.242 | 0.313 | 189 | 160 | 181 | 134 | 155/201 | 145/212 | 98/101 | 87/87 |
| 4, textbook laws | 96 | 81 | 8 | 7 | 0.028 | 0.026 | 76 | 79 | 85 | 84 | 50/50 | 51/52 | 36/36 | 35/36 |
| 4, outside the class | 288 | 87 | 139 | 62 | 0.265 | 0.327 | 119 | 99 | 137 | 115 | 70/96 | 62/94 | 50/53 | 49/51 |
| 5, textbook laws | 140 | 121 | 9 | 10 | 0.016 | 0.016 | 128 | 128 | 130 | 131 | 83/88 | 85/89 | 78/81 | 78/81 |
| 5, outside the class | 1,120 | 291 | 598 | 231 | 0.197 | 0.264 | 566 | 420 | 509 | 295 | 420/637 | 350/649 | 301/347 | 236/280 |

- *On the textbook laws the search adds nothing that these runs can show.* The four textbook laws are on the menu. The two procedures select the same function in 228 of 320, 106 of 128, 81 of 96 and 121 of 140 runs; in the others the method is the closer in 47, 5, 8 and 9 runs and the templates alone in 45, 17, 7 and 10. The method's own selection has the form of a template in 226 of 320, 105 of 128, 77 of 96 and 114 of 140 runs. The count of §12.11, a formula closer than the sieve in 505 of 688 runs, is 263 of 320 on the textbook laws, where the templates alone reach 265, and 242 of 368 on the held-out and random laws, where they reach 120.
- *Off the menu the search adds accuracy.* In every group of laws without a template the method is within 0.2 more often than the templates alone (78 against 56 of 80; 196 against 119 of 288; 258 against 189 of 440; 70 against 40 of 88; 100 against 74 of 180; 189 against 160 of 384; 119 against 99 of 288; 566 against 420 of 1,120). In evaluation 5 the method is the closer in a majority of the runs of 18 of the 32 laws and the templates alone of 5. The size of the gain differs: over the runs in which the selections differ, the median difference in error is 0.072 in evaluation 5 (829 runs; the method better by more than 0.05 in 455, the templates in 29), and 0.008 and 0.009 in evaluations 3 and 4 (107 of 260 and 71 of 201 runs against 3 and 12), where in most runs the search changes the formula and hardly the function. The order is the same on a fresh sample and for the derivative (evaluation 5, laws outside the class: medians 0.203 against 0.265 and 0.511 against 0.553).
- *The search does not make the amended verdict more reliable; it gives it in more runs.* On the laws outside the class of evaluation 5 the templates alone have an amended positive verdict in 280 of 1,120 runs, 236 of them within 0.2 (84%), against 347 and 301 (87%) for the method; by law the mean share within 0.2 is 74.1% over 17 laws against 71.7% over 29. In evaluation 3 the templates alone have 87 of 87 on 5 laws against 98 of 101 on 8, and in evaluation 4, 49 of 51 on 5 laws against 50 of 53 on 8. What the search adds is coverage: 301 against 236 runs with a positive verdict that is right in evaluation 5, 98 against 87 in evaluation 3, 50 against 49 in evaluation 4, and more laws with one. Without the check the menu does worse: the report alone is right in 350 of 649 positive verdicts for the templates alone in evaluation 5 (54%) against 420 of 637 (66%).
- *Two qualifications.* The templates were written with the textbook laws in mind, so the first point measures a menu that contains the law, not a menu in general. And in designs D2, D7 and D8 the refit of the exponential template `0.5*exp(0.5*x0)` has no finite $J$ in 64 runs of evaluation 1, 64 of evaluation 3 and 252 of evaluation 5, so the templates alone select there among ten forms, as does the template part of the method. The search that the templates alone do not need costs a median of 10 to 38 seconds per run at $n = 2000$ and of 64 to 73 at $n = 8000$.

**Verdict accuracy by law, and the verdict as a reject option.** §12.14 and §12.15 specified the share of amended positive verdicts within 0.2 pooled over runs; §12.16 specified in addition the mean over laws of each law's share (its P2), over the laws with at least one such verdict. The table applies the count by law to every evaluation; only the two rows of evaluation 5 "outside the class" hold pre-specified outcomes by law. A procedure that answers in some runs and abstains in the others is described by two numbers that trade against each other: its coverage (the share of runs with a positive verdict) and its selective risk (the share of positive verdicts that are farther than 0.2, the complement of the fourth column). "Runs independent" is the Wilson 95% interval of the pooled share; "laws resampled" is the 2.5th to 97.5th percentile of the pooled share over 2,000 resamples of the laws with replacement (seed 20261221), all runs of a drawn law taken together. The script marks an interval by law over fewer than fifteen laws as not informative, which is every one here but those of evaluation 5. The last column counts the runs within 0.2 that carry no positive verdict, over all runs within 0.2.

| Evaluation, laws | Verdict | Positive (coverage) | Within 0.2, pooled | Runs independent | Laws resampled | Laws with a verdict | Mean over those laws | Laws with every verdict within 0.2 | with none | Within 0.2 and no positive verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| 1, twelve random laws | report | 137/288 (48%) | 123/137 (90%) | 84% to 94% | – | 11 of 12 | 74.0% | 5 | 2 | 73/196 (37%) |
| 2, outside the class, n = 2,000 | report | 200/440 (45%) | 161/200 (80%) | 74% to 85% | 58% to 96% | 11 of 11 | 72.0% | 6 | 0 | 97/258 (38%) |
| 2, thirty random laws | report | 57/180 (32%) | 51/57 (89%) | 79% to 95% | – | 18 of 30 | 80.8% | 12 | 2 | 49/100 (49%) |
| 3, outside the class | report | 201/384 (52%) | 155/201 (77%) | 71% to 82% | 44% to 96% | 10 of 12 | 60.8% | 5 | 3 | 34/189 (18%) |
| 3, outside the class | amended | 101/384 (26%) | 98/101 (97%) | 92% to 99% | 87% to 100% | 8 of 12 | 75.0% | 6 | 2 | 91/189 (48%) |
| 4, outside the class | report | 96/288 (33%) | 70/96 (73%) | 63% to 81% | 46% to 90% | 12 of 12 | 51.8% | 4 | 4 | 49/119 (41%) |
| 4, outside the class | amended | 53/288 (18%) | 50/53 (94%) | 85% to 98% | 83% to 100% | 8 of 12 | 79.7% | 5 | 1 | 69/119 (58%) |
| 5, outside the class | report | 637/1,120 (57%) | 420/637 (66%) | 62% to 70% | 49% to 80% | 32 of 32 | 55.5% | 9 | 4 | 146/566 (26%) |
| 5, outside the class | amended | 347/1,120 (31%) | 301/347 (87%) | 83% to 90% | 72% to 96% | 29 of 32 | 71.7% | 15 | 5 | 265/566 (47%) |
| 3, textbook laws | amended | 67/128 (52%) | 67/67 (100%) | 95% to 100% | – | 3 of 4 | 100.0% | 3 | 0 | 51/118 (43%) |
| 4, textbook laws | amended | 36/96 (38%) | 36/36 (100%) | 90% to 100% | – | 4 of 4 | 100.0% | 4 | 0 | 40/76 (53%) |
| 5, textbook laws | amended | 81/140 (58%) | 78/81 (96%) | 90% to 99% | – | 4 of 4 | 95.0% | 3 | 0 | 50/128 (39%) |

By cell, evaluation 5, the 32 laws outside the class (160 runs per cell; the control-function condition holds in `strong`, `D9`, `D7`, `D8` and `strong8` and fails in `het` and `D2`):

| Cell | Report positive | within 0.2 | Amended positive | within 0.2 | Laws with an amended positive verdict | Mean over those laws | Within 0.2 and no amended positive verdict |
|---|---|---|---|---|---|---|---|
| `strong` | 95/160 (59%) | 68/95 (72%) | 64/160 (40%) | 58/64 (91%) | 18 of 32 | 88.9% | 30/88 (34%) |
| `D9` | 87/160 (54%) | 53/87 (61%) | 48/160 (30%) | 42/48 (88%) | 16 of 32 | 87.5% | 41/83 (49%) |
| `D7` | 57/160 (36%) | 34/57 (60%) | 39/160 (24%) | 30/39 (77%) | 15 of 32 | 60.0% | 27/57 (47%) |
| `D8` | 96/160 (60%) | 64/96 (67%) | 74/160 (46%) | 60/74 (81%) | 22 of 32 | 72.3% | 15/75 (20%) |
| `het` | 94/160 (59%) | 57/94 (61%) | 13/160 (8%) | 12/13 (92%) | 4 of 32 | 75.0% | 67/79 (85%) |
| `D2` | 107/160 (67%) | 69/107 (64%) | 34/160 (21%) | 33/34 (97%) | 13 of 32 | 92.3% | 59/92 (64%) |
| `strong8` | 101/160 (63%) | 75/101 (74%) | 75/160 (47%) | 66/75 (88%) | 23 of 32 | 82.6% | 26/92 (28%) |

- *By law the amended verdict is right less often than by run.* The 97% of §12.14 is 75.0% for the average law with a verdict, and the 94% of §12.15 is 79.7%. The pooled share weights each law by the number of verdicts it receives, and the verdicts are given where the formula is close: in evaluation 3 six laws receive 98 of the 101 amended positive verdicts and all 98 are right, and two laws (`wave_100a`, `wave_150a`) receive the other three, all wrong. In evaluation 4 five laws have every verdict right, `twokinks` has its only verdict wrong, and `wave_150a` and `fastwave` have one wrong of two and of eight. In each of the two, four of the twelve laws have no amended positive verdict and do not enter the mean. The 85% that §12.16 expected of its mean over laws would have failed in both, had it been written for them.
- *Neither count is precise with twelve laws.* The mean over eight laws moves by 12.5 points with one run on a law that has one verdict. Resampling the laws, the interval of the mean over laws is 38% to 100% in evaluation 3, 55% to 100% in evaluation 4 and 57% to 86% in evaluation 5. The laws of an evaluation were not drawn from one population (some were written by hand, the others drawn from families), so these intervals describe the spread over the laws used. In evaluation 5 the interval that resamples laws (72% to 96%) is more than three times as wide as the one that treats runs as independent (83% to 90%), and the shared draws of the paragraph above are in neither.
- *The check buys its lower risk with coverage.* From the report alone to the amended verdict the selective risk on the laws outside the class falls from 46 of 201 (23%) to 3 of 101 (3%) in evaluation 3, from 26 of 96 (27%) to 3 of 53 (6%) in evaluation 4 and from 217 of 637 (34%) to 46 of 347 (13%) in evaluation 5, and the coverage from 52% to 26%, from 33% to 18% and from 57% to 31%.
- *A withheld verdict is often an accurate estimate.* On the laws outside the class about half of the runs within 0.2 carry no amended positive verdict (91 of 189, 69 of 119, 265 of 566); seen from the other side, 91 of the 283, 69 of the 235 and 265 of the 773 runs without one are within 0.2. On the textbook laws most runs without an amended positive verdict are accurate (51 of 61, 40 of 60, 50 of 59). The absence of a positive verdict is not evidence that the formula is wrong.
- *Which abstentions.* The 773 runs of evaluation 5 without an amended positive verdict are 290 in which the report is concordant and the check withholds the verdict, 334 in which the report is discordant and 149 in which the selected formula is rejected; the formula is within 0.2 in 119 (41%), 106 (32%) and 40 (27%) of them. Where the control-function condition fails the check withholds 154 positive verdicts of the report, 81 of them within 0.2 (53%). Under the heteroskedastic error the amended verdict is given in 13 of 160 runs, and 67 of the 79 runs within 0.2 carry none.
- *By law and by cell.* [`experiments/phase21/bylaw.md`](experiments/phase21/bylaw.md) has every law of every evaluation; section 1.2 of the summary has every cell. The laws with no positive verdict are listed under the first table of the summary (for the amended verdict of evaluation 5: `p17_step_5`, `p17_step_6`, `p17_wave_150a`).

**A fallback rule.** If the formula is reported only when the amended verdict is positive, something else has to be reported in the other runs. The records of §12.16 hold three other estimates for every run on the laws outside the class, and the table evaluates the rules that report the selected formula when the amended verdict is positive and one of those estimates otherwise, next to the formula in every run and to each estimate in every run. The rules were written after the results of §12.16 were known and are evaluated on the runs that suggested them. The formula is used in 347 of the 1,120 runs: 225 of the 640 at $n = 2000$ in the cells where the control-function condition holds (`strong`, `D9`, `D7`, `D8`), 47 of the 320 where it fails (`het`, `D2`) and 75 of the 160 at $n = 8000$ (`strong8`). The control-function spline assumes the condition.

| Estimate reported | All 1,120 runs: median error | mean | 90th percentile | within 0.2 | n = 2,000, condition holds (640): median | within 0.2 | n = 2,000, condition fails (320): median | within 0.2 | n = 8,000 (160): median | within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|
| Formula in every run | 0.197 | 0.279 | 0.623 | 566 (51%) | 0.212 | 303 | 0.190 | 171 | 0.164 | 92 |
| Penalized sieve in every run | 0.197 | 0.270 | 0.523 | 570 (51%) | 0.212 | 286 | 0.199 | 161 | 0.131 | 123 |
| Formula, else penalized sieve | 0.176 | 0.240 | 0.490 | 638 (57%) | 0.186 | 337 | 0.186 | 178 | 0.132 | 123 |
| Cross-validated sieve in every run | 0.200 | 0.257 | 0.523 | 561 (50%) | 0.239 | 265 | 0.173 | 187 | 0.141 | 109 |
| Formula, else cross-validated sieve | 0.186 | 0.246 | 0.517 | 603 (54%) | 0.214 | 304 | 0.176 | 187 | 0.139 | 112 |
| Control-function spline in every run | 0.113 | 0.144 | 0.269 | 836 (75%) | 0.080 | 549 | 0.208 | 147 | 0.053 | 140 |
| Formula, else control-function spline | 0.130 | 0.159 | 0.286 | 821 (73%) | 0.111 | 531 | 0.204 | 152 | 0.100 | 138 |

The rule with the penalized sieve by cell (160 runs each):

| Cell | Formula used | Median error: formula in every run | penalized sieve in every run | formula, else penalized sieve | Within 0.2: formula | penalized sieve | rule |
|---|---|---|---|---|---|---|---|
| `strong` | 64/160 (40%) | 0.180 | 0.153 | 0.145 | 88 | 104 | 106 |
| `D9` | 48/160 (30%) | 0.198 | 0.174 | 0.164 | 83 | 104 | 103 |
| `D7` | 39/160 (24%) | 0.261 | 0.269 | 0.253 | 57 | 43 | 57 |
| `D8` | 74/160 (46%) | 0.212 | 0.305 | 0.218 | 75 | 35 | 71 |
| `het` | 13/160 (8%) | 0.206 | 0.218 | 0.212 | 79 | 70 | 74 |
| `D2` | 34/160 (21%) | 0.179 | 0.176 | 0.157 | 92 | 91 | 104 |
| `strong8` | 75/160 (47%) | 0.164 | 0.131 | 0.132 | 92 | 123 | 123 |

- *The formula, else the penalized sieve.* Over the 1,120 runs the rule has a median error of 0.176 where the formula in every run and the penalized sieve in every run both have 0.197, and 638 runs within 0.2 against 566 and 570. Run by run it is closer than the formula in 493 of the 773 runs in which it replaces it and farther in 280, and closer than the penalized sieve in 215 of the 347 runs in which it keeps the formula and farther in 132. The gain is at $n = 2000$. At $n = 8000$ there is none over the penalized sieve alone (0.132 against 0.131; 123 runs within 0.2 for both). By cell, its median is above that of the formula in every run in `D8` (0.218 against 0.212) and `het` (0.212 against 0.206), and where the condition fails the cross-validated sieve alone (0.173, 187 runs) is better than the rule.
- *Why it gains on these runs.* Where the amended verdict is positive the formula has a median error of 0.108 and the penalized sieve of 0.142, and the formula is the closer in 215 of 347 runs (62%); where it is not, the medians are 0.243 and 0.216 and the formula is the closer in 280 of 773 (36%). On these runs the verdict sorts the runs by which of the two estimates is the better one, more often than not.
- *The control-function spline is better than every rule over all cells* (median 0.113, 836 runs within 0.2), and by a wide margin where its condition holds (0.080 and 549 of 640 at $n = 2000$; 0.053 and 140 of 160 at $n = 8000$). Replacing it by the formula where the amended verdict is positive makes it worse: in the 347 runs in which the rule keeps the formula, the formula is the closer in 38 and the spline in 309. Where the condition fails the spline is the least accurate of the four estimates (median 0.208, 147 of 320 within 0.2).
- *On a fresh sample and for the derivative.* The rule with the penalized sieve has the same median on a fresh sample (0.176; 636 runs within 0.2). For the derivative it does not improve on the formula (median relative error 0.511 for both; 0.562 for the penalized sieve, 0.453 for the cross-validated sieve, 0.266 for the control-function spline).
- *A second version* keeps the formula when the deviation alone is at most 0.10, whatever the report says. It keeps the formula in 471 runs and, with the penalized sieve as the fallback, has a median error of 0.171 and 663 runs within 0.2. Both versions were selected on these runs, and the difference between them is within what a selection on the same runs can produce.
- *The rule was then tested, and did not hold.* The rule with the penalized sieve was written into the specification of the sixth evaluation as its third primary expectation (§12.17, P3: outside the class, a lower median error than the formula of the procedure of that section, three searches pooled, and than the penalized sieve, and more runs within 0.2 than either), with the numbers above quoted as its source. On the twenty new laws outside the class of that evaluation it was **not met**: the median error of the rule is 0.260, that of the formula 0.295 and that of the penalized sieve 0.251, and the runs within 0.2 are 126, 108 and 132 of 320 ([`experiments/phase18/expectations.md`](experiments/phase18/expectations.md)). The rule is better than the formula in every run and not better than the penalized sieve in every run; by seed, its median is above that of the sieve in three of the four seeds and equal to three decimals in the fourth, and it has more runs within 0.2 in none (`experiments/phase18/byseed.md`). The gain over the sieve in the table above did not carry over to new laws; the docstring of the script of this phase had said that a rule that looks good here has been selected on these runs and needs new laws and new samples before it is a result.

**The measure of error.** Three checks of whether the counts depend on the yardstick (`--part metrics`, 3,552 records, 0 exceptions).

| Evaluation, laws outside the class | Verdict | Positive | Right by A (untrimmed, sd of the law) | by B (5% dropped, sd of the selected function) | by C (10% dropped) |
|---|---|---|---|---|---|
| 3 | report | 201 | 155 (77%) | 157 (78%) | 159 (79%) |
| 3 | amended | 101 | 98 (97%) | 99 (98%) | 100 (99%) |
| 4 | report | 96 | 70 (73%) | 75 (78%) | 77 (80%) |
| 4 | amended | 53 | 50 (94%) | 52 (98%) | 52 (98%) |
| 5 | report | 637 | 420 (66%) | 473 (74%) | 521 (82%) |
| 5 | amended | 347 | 301 (87%) | 312 (90%) | 318 (92%) |


- *The distance of the report against the measure of the evaluations.* "Right" above is an untrimmed error of at most 0.2 sd of the law (A). The report's own distance drops the 5% largest squared differences and divides by the sd of the selected function (B); the bound of the theory for the trimmed distance is stated with 10% dropped (C; its factor 1.03 is not applied). With the verdicts unchanged, the amended positive verdicts of evaluation 5 on the laws outside the class are right in 301 of 347 by A, 312 by B and 318 by C (87%, 90%, 92%), and those of the report alone in 420, 473 and 521 of 637 (66%, 74%, 82%); in evaluation 3 the amended counts are 98, 99 and 100 of 101, and in evaluation 4, 50, 52 and 52 of 53. Trimming can only lower a distance, so B and C are the more lenient by construction; the counts of the evaluations are the untrimmed ones. Over all 1,120 runs of evaluation 5 outside the class, A and B disagree at 0.2 in 110 runs (108 within by B and not by A, 2 the other way) and A and C in 192.
- *The error by region of the regressor.* For the 46 amended positive verdicts of evaluation 5 that are farther than 0.2, the median error is 0.284 between the 10th and 90th percentiles of $x$, against 0.089 below and 0.090 above, and the middle is the region with the largest error in 30 of the 46: where these verdicts are wrong is the middle of the range and not its tails. Over all runs outside the class the pattern differs by family: the tail above the 90th percentile has the largest error in 221 of the 280 runs of the family `level`, and the middle in 148 of the 280 of the family `bump`.
- *Fresh sample and derivative.* Recomputed with one code path for all five evaluations, for both selections; in every group of laws off the menu the method has the lower median on both measures, as it has for the error over the sample (section 3.2 of the summary).

**Failures that the records show.** Counted over all records, the two-regressor runs and the second searches included. No search record and no scoring record of the five evaluations holds an error, and no analysis record an exception (evaluation 1 kept no analysis file). A candidate has no finite $J$ in 70 of 25,650 refits in evaluation 1, 0 of 13,975 in evaluation 2, 64 of 10,096 in evaluation 3, 0 of 7,607 in evaluation 4 and 253 of 33,992 in evaluation 5; all but 7 are the exponential template in D2, D7 and D8. The selected formula is finite on the sample and on the extrapolation grid in every run, and not finite on the fresh sample in 4 runs of evaluation 2 and 4 of evaluation 5. The check is not computable in 1 run of evaluation 5. The summary also lists what the records cannot show: a start of a refit that fails while another succeeds, a singular weight matrix handled by dropping directions or by a pseudo-inverse, a candidate skipped by the report, and a formula that is not finite at trial constants of the S minimisation leave no trace (§12.18 audits the S statistic; §12.21 the check).

| Evaluation | Search records | with an error | Candidates scored | with no finite $J$ | Selected formula not finite on the fresh sample | Check not computable |
|---|---|---|---|---|---|---|
| 1 | 748 | 0 | 25,650 | 70 | not computed | – |
| 2 | 708 | 0 | 13,975 | 0 | 4 | – |
| 3 | 512 | 0 | 10,096 | 64 | not computed | 0 |
| 4 | 384 | 0 | 7,607 | 0 | not computed | 0 |
| 5 | 1,420 | 0 | 33,992 | 253 | 4 | 1 |

**A chronology of what each evaluation fixed** ([`experiments/phase21/chronology.md`](experiments/phase21/chronology.md), written by `experiments/phase21_chronology.py`). The dates and commits are read from the git history and the run logs when the script runs; what each evaluation fixed, changed and reused is a reading of the docstrings of the specifications and of §11, written by hand in the script.

| | Evaluation 1 (§12.11) | Evaluation 2 (§12.13) | Evaluation 3 (§12.14) | Evaluation 4 (§12.15) | Evaluation 5 (§12.16) |
|---|---|---|---|---|---|
| Commit of the specification | `9d98edd`, 2026-12-06 12:50:38 | `a5fb469`, 2026-12-07 11:16:30 | `a31acce`, 2026-12-07 19:01:03 | `50135b9`, 2026-12-08 09:31:08 | `eac0cc4`, 2026-12-08 16:00:09 |
| Start of the first search | about 12:50 (estimate; the log has no time stamp) | 11:16:44 | 19:01:24 | 09:31:20 | 16:01:03 |
| Later commits that touch the specification | none | none | none | none | none |
| Selection rule and report | fixed in development | unchanged | unchanged | unchanged | unchanged |
| Candidate set of the method | six sets compared; named by this evaluation under a rule committed during its searches | unchanged | unchanged | unchanged | unchanged; three other sets compared in two cells |
| Check and its threshold 0.10 | did not exist | did not exist; designed afterwards on these runs and those of evaluation 1 | fixed in the specification; first test | unchanged | unchanged |
| New laws | 12 random laws, drawn with a screen | 11 outside the class, 30 random | 12 outside the class | none | 32 outside the class, drawn without screening |
| Laws reused | 4 textbook, 4 held-out, the two-regressor law | none | 4 textbook | all 16 of evaluation 3 | 4 textbook |
| Result on the primary outcome | 253 and 242 of 688, p = 0.33; one expectation failed on the random laws | 254 of 440, 6 of 11 laws; 39 of 200 farther than 0.2; two expectations failed | 98 of 101 against at least 95%: met | 50 of 53 against at least 95%: not met, by one run | 301 of 347 against at least 90%, and 72% over 29 laws against at least 85%: neither met |

- The selection rule and the report were not changed after the specification of evaluation 1. Two things were: the candidate set that is called the method, settled by evaluation 1, and the verdict, amended after evaluation 2 with a check designed on the runs of evaluations 1 and 2. Before the sixth evaluation the amended verdict therefore had one first test, one repetition on the same laws and one test on new laws, and it met its primary expectation in the first only.
- Two facts of the history do not show in the table. The script of the exploration on which the check and its threshold were chosen, and its records, entered the repository after evaluation 3 had been run and read (commit `2411370`); the specification of evaluation 3 quotes the counts of that exploration and was committed with the code of the check, but the script that produced the counts was not public before the test. And the report script of evaluation 1 and the rule that names the method were committed after its specification, while its searches were running; the history shows that they precede the commit of the search records, and cannot show that no result had been looked at.
- *Which headline numbers were pre-specified.* Sections 3 to 5 of the chronology classify every number of the abstract and of the introduction of the version of the paper that preceded the sixth evaluation. Most are primary or secondary outcomes of a specification. Those that are not: a rate of "one in twenty-five" that pools evaluations 3 and 4, which share their laws (6 wrong of 154), not marked as descriptive; "about a third of the right positive verdicts" withheld, which matches none of the specified counts (57 of 155, 20 of 70, 119 of 420) and is 196 of 645 pooled; "about three times more accurate" for the control-function regression and 5 of 640 runs, a ratio of medians and a sum over four cells of a secondary outcome whose specification names neither; several counts of evaluation 1 (505 of 688, 292 of 371, none of 80, 46% to 58%), outcomes of scripts committed during its searches under a secondary outcome that the specification names only in general terms; 352 of 371 and the 57% of runs with a true form among the candidates, marked in the text as not pre-specified; and the statements on the Mexican survey, an application. The abstract and the introduction of the paper were rewritten after the sixth evaluation and no longer use the unmarked statements; the classification is a record of what the earlier version claimed.

**What this does and does not show.** It shows, on the records of the five evaluations, that the part of the method's accuracy that comes from laws on the menu is matched by the menu alone and that the search adds accuracy and coverage off the menu, not reliability of the verdict; that the amended verdict is right less often by law than by run, in the two evaluations that did not specify the count by law as well as in the one that did; that about half of the accurate formulas outside the class carry no amended positive verdict; and that the specifications preceded their searches, with the two exceptions stated. It does not test anything. Every table was chosen after the results were known, on runs that share their draws across laws within a seed, with twelve laws or fewer in most groups and laws that were not drawn from one population. The amended counts of evaluations 1 and 2 are on the runs on which the check was designed. The comparison with templates alone uses a menu written with the textbook laws in mind. The one rule that this phase suggested and that was then written down in advance, the fallback on the penalized sieve, did not beat the penalized sieve on new laws (§12.17). The deviations here are those of the check as coded; §12.21 gives the same counts with a numerically stable version of the check (26 of the 3,552 amended verdicts of the templates alone change, and no comparison above changes its direction).

**Records and how they are made.** [`experiments/phase21/summary.md`](experiments/phase21/summary.md) (sections 1 to 5 and 7; there is no section 6) and [`experiments/phase21/bylaw.md`](experiments/phase21/bylaw.md) are written by `experiments/phase21_reanalysis.py --part report` from the records of the evaluations and from `experiments/phase21/metrics.jsonl` (`--part metrics`; 3,552 runs in 335 seconds, `metrics.log`) and `experiments/phase21/tplreport.jsonl` (`--part tplreport`; 3,552 reports in 5.6 hours, `logs/tplreport.log`; the log does not record the number of workers, the script's default is three). `--part check` asserts the headline counts and `--part verify` recomputes the report of the method for a few runs and compares it with the stored record; both print and write nothing. [`experiments/phase21/chronology.md`](experiments/phase21/chronology.md) is written by `experiments/phase21_chronology.py`. The paper uses these records in the section "Re-analysis of the records of the five evaluations" of its supplement and summarizes them in its section on the earlier evaluations.

### 12.21 A numerically stable version of the reduced-form check (Phase 22)

The amended verdict of §12.14 to §12.17 compares one number, the control-function deviation of the selected formula, with the threshold 0.10. A review of the code reported that the arithmetic of that number is fragile: the deviation can move with the rounding of the run. This phase checks the report on saved runs, writes a version of the check that computes the same quantity stably (`src/symiv/reduced_form_stable.py`), and recomputes with it every saved run of the repository that reports the check, to see what the counts of the evaluations would have been. **None of it was specified in advance**: the scripts were written after every result below had been read. No search is run, no data are drawn and no existing file is modified; the samples are drawn again from their seeds and the formulas are those of the saved records. **The committed results of every evaluation use the check as coded.** `src/symiv/reduced_form.py` is as it was committed with the specification of §12.14 (commit `a31acce`; no later commit touches it), the scripts of the evaluations and of the applications import `control_function_deviation` from it, and the counts of the evaluations (§12.14 to §12.17) and of the re-analysis (§12.20) are made with the deviation of the records. The stable version enters only the sensitivity counts of this section and of §12.17.

**The check as coded.** `control_function_deviation` regresses the residual of the formula on a spline in $\log x$ after partialling out a nuisance matrix $N$ that holds the first-stage basis in $z$, a spline in the first-stage residual and the gradient of the formula in its constants, computed by finite differences (§12.14). It projects on the raw columns of $N$ with `numpy.linalg.lstsq`, keeps the directions of the residualized spline whose singular value is above 1e-6 of the largest (their number is the `df` of the check, at most five), and inverts $W'W$ for the last step.

**The defect.** A gradient column often repeats a direction that $N$ already has: the gradient in an additive constant is the vector of ones, which the first-stage basis contains. It repeats it only up to the error of the finite difference, about 1e-11 in relative terms. $N$ then has, besides its true directions, directions made of that rounding error, with singular values of 1e-11 to 1e-7 of the largest. `lstsq` cuts singular values relative to the largest raw one, so it keeps or drops those directions depending on the scale of the columns and on the rounding of the run, and its residuals are then wrong at 1e-7 to 1e-5 in relative terms. That is enough for the residualized spline in $\log x$ to keep a direction just above its own cut of 1e-6, and the deviation moves. A second defect is in the guard for a formula that is constant on the sample: the code tests sd$(f) = 0$, and a formula that is constant up to rounding has an sd of about 1e-16, so the check returns a deviation of about 1e15 where it should return infinity. (Either value is above the threshold, so no verdict depends on this one.)

**How it was checked** (`experiments/phase22_checks/defect_a_cf_deviation.py`, summarized by `defect_a_report.py` in [`experiments/phase22_checks/defect_a_report.txt`](experiments/phase22_checks/defect_a_report.txt)). On all 1,420 saved runs of §12.16 (the 1,260 of the design and the 160 second searches) the check was computed again as coded, as coded with the rows of the sample in another order (a fixed permutation: the same estimand, only the rounding differs), and in re-implementations with the finite-difference or the symbolic gradient and several treatments of the nuisance matrix. In 7 runs the selected formula is a constant (`c0`) and the deviation is between 4.9e14 and 1.2e15 in six and infinite in one; the other 1,413 are used, of which the report is concordant in 824. The check as coded, run again, returns the saved deviation in every run (largest difference 0).

| Variant, against the check as coded | N | Largest change of the deviation | above 0.001 | above 0.01 | `df` differs | Deviation crosses 0.10 | Amended verdict changes |
|---|---|---|---|---|---|---|---|
| As coded, rows of the sample permuted | 1,413 | 0.0032 | 17 | 0 | 36 | 0 | 0 of 824 |
| Re-implementation of the code (finite differences, `lstsq`, cut 1e-6) | 1,413 | 0.0000 | 0 | 0 | 0 | 0 | 0 of 824 |
| Finite differences, QR on all directions of $N$, cut 1e-6 | 1,413 | 0.3082 | 114 | 13 | 280 | 5 | 3 of 824 (1 to positive, 2 to withheld) |
| Finite differences, rounding directions of $N$ dropped, cut 1e-6 (the stable version) | 1,413 | 0.3082 | 211 | 58 | 280 | 7 | 4 of 824 (1 to positive, 3 to withheld) |
| Symbolic gradient, `lstsq`, cut 1e-6 | 1,410 | 0.3128 | 232 | 67 | 280 | 8 | 4 of 823 (1 to positive, 3 to withheld) |

- *The deviation depends on the order of the rows.* Permuting the rows changes the deviation by more than 1e-6 in 284 runs and by more than 0.001 in 17, by at most 0.0032, and changes `df` in 36. No deviation crosses 0.10 under the permutation, but the coded deviation is within 0.005 of the threshold in 67 runs and within 0.02 in 269.
- *Where the extra direction comes from.* As coded, 127 runs have a singular value of the residualized spline in [1e-7, 1e-6], just below the cut, and in 229 the smallest kept value is in (1e-6, 1e-5]; with the rounding directions of $N$ dropped the counts are 0 and 1. The `df` is 3, 4 and 5 in 35, 1,115 and 263 runs as coded, and 3 and 4 in 59 and 1,354 runs with them dropped: no run keeps five directions. The coded check keeps a direction that the stable variant does not have in 280 runs (202 of the 824 concordant), 138 of them with the form `c0 + c1*log(x0)`; the report lists the other eleven forms, each with an additive constant or a constant inside a logarithm. In those 280 the stable deviation minus the coded one has a mean of +0.0046 and a median of +0.0013 (minimum −0.3082, maximum +0.1496; larger in 221, smaller in 54); in the other 1,133 runs the two differ by at most 0.034.
- *The stable variants agree with one another on the verdicts.* The variant with the symbolic gradient, which has no finite-difference error, changes no amended verdict against the stable variant with finite differences (0 of 823; one deviation on the other side of 0.10 in a run whose report is not concordant; 9 deviations differ by more than 0.01, by at most 0.2359). Moving the cut on the residualized spline of the stable variant to 1e-4 or 1e-8 changes no verdict (largest changes 0.0062 and 0.0002). The symbolic gradient cannot be evaluated in 3 runs.

**What the stable version changes** (`control_function_deviation_stable`; its docstring is the statement). The estimand is not changed; three steps of the arithmetic are. (1) The projection on the nuisance space: the columns of $N$ are scaled to unit norm (a column that is zero on the sample is dropped), an orthonormal basis is taken from their singular value decomposition, the directions with a singular value at most 1e-8 of the largest are dropped as rounding error, and the residual is taken twice. The result does not depend on the scale of a column or on the order of the rows. (2) The guard for a constant formula is sd$(f) \le$ 1e-8 sd$(y)$ in place of sd$(f) = 0$. (3) The last step is done in the orthonormal coordinates of the residualized spline, without the inversion of $W'W$, whose condition number is the square of that of the spline. Not changed: the finite-difference gradient and its step, the three spline bases and their knots, the first-stage regression, the cut 1e-6 on the residualized spline, the noise correction and the definition of the deviation. The function also takes survey weights and clusters, by the construction of the weighted check of §12.19. `tests/test_reduced_form_stable.py` has five tests: agreement with the coded check to 1e-6 where no gradient column repeats a nuisance direction; the behaviour of the coded check on its own tests; invariance to the order of the rows (to 1e-9) and to the units of $y$ (to 1e-8) on five cases on which the coded check moves by more than 1e-5; infinity for a formula that is constant exactly or up to rounding; and agreement with the weighted check.

**How many verdicts change.** `experiments/phase22_stable.py` recomputes the check as coded and stable on 9,911 saved computations in eleven groups ([`experiments/phase22_checks/stable.md`](experiments/phase22_checks/stable.md)); `experiments/phase18_expectations.py --part stable` does the same for the 512 samples of §12.17. The check as coded, run again on the regenerated sample, returns the saved deviation in every one of them (largest difference 0), so the records are reproduced exactly and the differences are those of the two versions. An amended verdict changes when the report is concordant and the deviation crosses 0.10. "Positive" is the number of amended positive verdicts and "within" the number of them within 0.2 sd of the law.

| Runs | N | As coded: positive | within | Stable: positive | within | To positive | To withheld |
|---|---|---|---|---|---|---|---|
| Exploration on which the check was chosen, runs of §12.11 | 688 | 348 | 343 (99%) | 348 | 343 (99%) | 0 | 0 |
| Exploration, runs of §12.13: outside the class, n = 2,000 | 440 | 113 | 111 (98%) | 112 | 110 (98%) | 0 | 1 |
| Exploration, runs of §12.13: outside the class, n = 8,000 | 88 | 42 | 42 (100%) | 42 | 42 (100%) | 0 | 0 |
| Exploration, runs of §12.13: thirty random laws | 180 | 51 | 48 (94%) | 51 | 48 (94%) | 0 | 0 |
| §12.14 (third evaluation), outside the class | 384 | 101 | 98 (97%) | 102 | 99 (97%) | 1 | 0 |
| §12.14, textbook laws | 128 | 67 | 67 (100%) | 67 | 67 (100%) | 0 | 0 |
| §12.15 (fourth), outside the class | 288 | 53 | 50 (94%) | 52 | 50 (96%) | 0 | 1 |
| §12.15, textbook laws | 96 | 36 | 36 (100%) | 36 | 36 (100%) | 0 | 0 |
| §12.16 (fifth), outside the class | 1,120 | 347 | 301 (87%) | 345 | 299 (87%) | 1 | 3 |
| §12.16, textbook laws | 140 | 81 | 78 (96%) | 81 | 78 (96%) | 0 | 0 |
| §12.16, second searches | 160 | 60 | 54 (90%) | 60 | 54 (90%) | 0 | 0 |
| §12.17 (sixth), outside the class | 320 | 56 | 43 (76.8%) | 56 | 43 (76.8%) | 0 | 0 |
| §12.17, inside the class | 192 | 83 | 82 (98.8%) | 82 | 81 (98.8%) | 0 | 1 |

In the three evaluations that test the amended verdict and in the exploration on which the check was designed, 7 amended verdicts change, 2 to positive and 5 to withheld; in the sixth evaluation, 1, to withheld. Every one of them:

| Runs | Cell, law, seed | Form of the selected formula | Deviation: saved | stable | `df`: coded | stable | Error of the formula | Change |
|---|---|---|---|---|---|---|---|---|
| Exploration (§12.13) | D1, `smooth_050b`, 203 | `log(x0*(c0 + c1*x0))` | 0.0935 | 0.1153 | 5 | 4 | 0.157 | to withheld |
| §12.14 | D9, `wave_050b`, 301 | `c0 + c1*log(x0)` | 0.1205 | 0.0859 | 5 | 4 | 0.138 | to positive |
| §12.15 | strong8, `twokinks`, 400 | `log(x0*(c0 + c1/Max(c2, x0)))` | 0.0731 | 0.1073 | 4 | 4 | 0.209 | to withheld |
| §12.16 | D7, `p17_step_7`, 500 | `c0*log(c1*x0)` | 0.0999 | 0.1009 | 4 | 4 | 0.140 | to withheld |
| §12.16 | D8, `p17_bump_4`, 500 | `c0*log(c1 + c2*x0)` | 0.0913 | 0.1039 | 5 | 4 | 0.188 | to withheld |
| §12.16 | D9, `p17_bump_5`, 502 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| §12.16 | D9, `p17_wave_025a`, 504 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| §12.17 | strong8, `p18_g02`, 601 | `log(c0*x0 + c1)` | 0.0987 | 0.1347 | 5 | 4 | 0.176 | to withheld |

- *Seven of the eight formulas are within 0.2 sd of the law.* The two verdicts that become positive are right; of the six that are withheld, five were right and one (`twokinks`, error 0.209) was wrong. Six of the eight saved deviations are within 0.01 of the threshold.
- *The fourth evaluation.* Its primary expectation, at least 95% of the amended positive verdicts within 0.2, failed by one run as specified (50 of 53, §12.15). With the stable version the wrong verdict on `twokinks` is withheld and the count is 50 of 52 (96%), which is above the 95%: this is the one expectation on the amended verdict that reads differently under the two versions. The outcome of that evaluation is the one that was specified, with the check as coded; the difference of one run shows how little that comparison with its expectation can bear.
- *The fifth evaluation.* P1 is 301 of 347 as coded and 299 of 345 stable (87% both; at least 90% expected, not met under either). P2, the mean over laws, is 71.7% as coded and 71.6% stable, over the same 29 laws. Where the condition holds the check keeps 256 of the 294 right positive verdicts of the report as coded and 254 stable. The two searches of a pair have the same amended verdict in 148 of 160 pairs under both.
- *The sixth evaluation* ([`experiments/phase18/expectations.md`](experiments/phase18/expectations.md), last section; records in `experiments/phase18/stable_check.jsonl`). For the selected formula of the procedure the stable deviation differs from the saved one by more than 0.01 in 13 of the 512 runs, by at most 0.0585, and the `df` differs in 59. One amended verdict changes, inside the class, and none outside: the count of the second primary expectation stays at 43 of 56, and no expectation of the fifteen changes its verdict. For the other candidate sets of that evaluation one verdict changes for `c3` (the same sample and formula) and one for the variant in normalized units, both to withheld, and none for `c1`, `c2` and the variant in units of 100.

The size of the numerical differences, over all runs of a group whatever the report says:

| Group | Computations | Largest abs(stable − saved) | above 0.001 | above 0.01 | `df` differs | Deviation crosses 0.10 | Amended verdict changes |
|---|---|---|---|---|---|---|---|
| §12.14 | 512 | 0.1644 | 90 | 25 | 117 | 1 | 1 |
| §12.15 | 384 | 0.0382 | 24 | 4 | 35 | 1 | 1 |
| §12.16, with its second searches (7 constant formulas left out of the differences) | 1,420 | 0.3082 | 211 | 58 | 280 | 7 | 4 |
| The exploration on the runs of §12.11 and §12.13 | 1,396 | 0.1602 | 145 | 23 | 242 | 3 | 1 |
| §12.17, the selected formula of the procedure | 512 | 0.0585 | 41 | 13 | 59 | 1 | 1 |
| The tuning constants of §12.16, 320 runs in 8 variants | 2,560 | 0.0587 | 388 | 84 | 551 | 21 | 11 (5 to positive, 6 to withheld) |
| Templates alone in the five evaluations (§12.20) | 3,552 | 0.1644 | 1,025 | 276 | 1,434 | 26 | 26 (11 to positive, 15 to withheld) |
| The applications on ENIGH (§12.14, §12.16, §12.19) | 87 | 0.0000 | 0 | 0 | 0 | 0 | 0 |

- *The tuning constants.* The 11 changes are two samples that recur across variants and three others; the number of amended positive verdicts of a variant changes by at most one (112 to 113 for $K = 7$, 108 to 107 for $C = 5$, 114 to 113 for $C = 20$) and the share within 0.2 stays at 88% or 89%.
- *Templates alone.* Six changes in evaluation 1, all on the random law `r11` with the quadratic in $\log x$ and all to withheld; four in evaluation 3, two each way; sixteen in evaluation 5, nine to positive and seven to withheld; none in evaluations 2 and 4. Over all runs of evaluation 5 the templates alone have 361 amended positive verdicts with 314 within 0.2 as coded and 363 with 312 stable; in evaluation 3, 154 with 154 under both. All 26 are on a template with an additive constant, the line or the quadratic in $\log x$. For the templates alone the deviation differs by more than 0.001 in 1,025 of the 3,552 runs.
- *The applications.* In the 87 computations of the check on the Mexican survey (48 of §12.14, 8 of §12.16 and 31 of §12.19, the weighted check with clusters included) the stable deviation differs from the saved one by more than 1e-6 in none, the `df` is the same in all, and no verdict changes. No script of the repository computes the check for the Family Expenditure Survey, the Angrist–Krueger sample or the orange juice panel.

**A second reported defect, in the S statistic, that the saved runs do not show** (`experiments/phase22_checks/defect_b_ar_pinv.py`). The same review reported that `identification.ar_statistic` falls back on a pseudo-inverse when the solve of the weight matrix fails, and that the pseudo-inverse itself raises an exception when the matrix is not finite. The script wraps the two functions at run time, in its own process, and counts the events; nothing in `src/` is modified. `--part repro` constructs the case (a formula with finite values whose squared residuals overflow) and prints (it saves no record) that the exception is raised only with neither guard of the statistic: with the envelope of the report as run, and with the settings of the unguarded report of §12.12, the statistic returns infinity. On recomputed saved runs the fallback is taken, always on a finite matrix, and no exception leaves the statistic:

| Runs recomputed | Sampling rule | Done | Solves | Fallback on a finite matrix | on a matrix that is not finite | Exceptions | Result against the saved one |
|---|---|---|---|---|---|---|---|
| Unguarded report of §12.12 on runs of §12.11 | every 29th of the 688 from the 5th (24 runs) | 22 | 170,187 | 2,546 | 0 | 0 | the same in 22 of 22 |
| Size study of §12.16 | first sample of block 7 for each of 8 cells and 4 laws | 32 | 43,090 | 0 | 0 | 0 | largest difference 0.0 |
| Unguarded report on runs of §12.16, laws outside the class, n = 2,000 | every 41st from the 3rd | 16 | 159,884 | 1,289 | 0 | 0 | no report crashes |

The samples are small (22, 32 and 16 runs; the first and the third hold fewer runs than the 24 of their sampling rule, and the script stops at a time budget), so this shows that the defect did not occur in those runs and that the saved results of the first two are reproduced, not that it cannot occur. The code of the statistic is unchanged. The fallback on a pseudo-inverse with a finite matrix, which the first and third rows count in 1.5% and 0.8% of the solves, is the intended behaviour and is not logged by the evaluations (§12.20, failures).

**What this does and does not show.** The check as coded is not invariant to the order of the rows or to the scale of the columns, and in the evaluations its deviation differs from the stable one by more than 0.01 in 4 to 58 runs of each. Because a verdict changes only where the report is concordant and the deviation is near 0.10, 8 amended verdicts of the method change in 4,224 computations (7 in the 2,828 of the four evaluations that test the amended verdict, 1 in the 1,396 of the exploration), and no pooled share moves by more than two points. One expectation reads differently: the first of the fourth evaluation, where 50 of 53 (94%, not met) becomes 50 of 52 (96%), a reading against 95% that turns on one run. The other expectations on the amended verdict of §12.14 to §12.16 keep their outcome with the counts of `stable.md`, and none of the fifteen of §12.17 changes. The results of the evaluations stand as committed, with the check as coded, because that is what their specifications fixed. The stable version is a correction of arithmetic and not a validation of the check: what the check estimates, its threshold, its condition and its limits (§12.14) are the same, the choice of the cut 1e-8 for the rounding directions was made after the results were known, and the stable version was tested for agreement with the symbolic gradient on the runs of §12.16 only. A use of the check on new data should call the stable version.

**Records and how they are made.** `experiments/phase22_checks/defect_a_rows_v2.jsonl` (1,420 rows, written in two launches of `defect_a_cf_deviation.py --part run`; `defect_a_run.log`, `defect_a_run2.log`) and `defect_a_report.txt` (the output of `defect_a_report.py`); `defect_b_p13.jsonl`, `defect_b_size.jsonl`, `defect_b_p17.jsonl` (parts `p13`, `size`, `p17` of `defect_b_ar_pinv.py`; parts `repro` and `records` print and save nothing); `experiments/phase22_checks/stable.jsonl` (`phase22_stable.py --part run`, resumable, 22 minutes of computation summed over the 9,911 records; the group of the templates alone needs the records of §12.20 and the application groups the ENIGH extract) and `stable.md` (`--part report`; `stable_report.log` is the same text); `experiments/phase18/stable_check.jsonl` (`phase18_expectations.py --part stable`, 74 seconds) and the last section of `experiments/phase18/expectations.md` (`--part report`). The paper describes the defect and the stable version in the section of its supplement on the reduced-form check and gives the counts under both versions there, in its re-analysis and with the sixth evaluation.

### 12.22 A replication of the sixth evaluation with independent draws (Phase 24)

In every evaluation of §12.11 to §12.17 the simulator seeded its generator with the seed alone, so that within a cell and a seed every law was run on the same draws, and the 512 samples of §12.17 hold four independent sets of draws per cell (§12.17, by seed). This evaluation repeats the sixth on samples that share nothing, with twelve seeds in place of four. Its specification is the docstring of `experiments/phase24.py`, committed with the check of the draws (`experiments/phase24/draws_check.md`) before the first search of the design (commit `7276efb`, 2026-12-11 08:40:03; the run log starts at 08:40:46); nothing in it was changed afterwards. The laws are not new: they are the 32 of §12.17, and their results there were known when the expectations were written, so the replication tests the draws and the seeds, not new laws. Trial runs on seed indices of 1,990,000 and above preceded the commit and are in `experiments/phase24/trial/`; the analysis does not read them.

**The design.** The 32 laws of §12.17 (20 outside the class, 12 inside it) in its three cells at $n = 2000$ (`strong`, `D9`, `het`; not `strong8`), on seed indices 700 to 711, which no earlier experiment used: 32 × 3 × 12 = 1,152 samples and 3,456 searches (`s1`, `s2`, `s3` on every sample). The sample of (seed index, law, cell) is drawn by `symiv.dgp.simulate`, unchanged, with the seed `symiv.derived_seeds.derived_seed("phase24/sample", i, law, cell)`: the SHA-256 digest of the labels is the entropy of a NumPy `SeedSequence`, reduced to an integer between 10,000,000 and 2^31 − 1. The fresh sample has a seed derived from its own labels, and each search is given a `random_state` derived from its labels, which is recorded; PySR runs multithreaded, so a search is not reproducible from it. The candidate sets are `p3`, `c1`, `b`, `s3only` and `o` of §12.17, with `sr` beside them; the baselines are the cross-validated sieve, the penalized sieve, the tuned kernel IV, the RKHS minimax estimator and the control-function spline; the fallback rules `h_pen` and `h_cf` are computed with the check as coded and with the stable check (`h_pen_st`, `h_cf_st`). Left out: `strong8`, kernel IV as coded, the sets `c2`, `c3`, `s1only`, `m`, `e`, `f` and `a`, the picks `ds` and `dc`, the units arm, the whole-set verdict, the Jacobian diagnostics, the stability measure and the bootstrap intervals over laws. New: the elasticity $d \log f / d \log x$ at the three sample quartiles of $x$ (`symiv.elasticity`, a central difference in $\log x$ with step 0.01). A point is skipped for the law, and so for every estimator, where the law is not positive at $x e^{-0.01}$, $x$ or $x e^{0.01}$ or where $f_0(x) \le 0.1\,\mathrm{sd}(f_0)$; where the law's elasticity is defined, an estimate is skipped where it is not finite or not positive at one of the three points. There is no expectation on it.

**The draws** (`--part check`, `draws_check.md`, run before the commit and again at the start of the run). The 5,760 derived seeds (1,152 samples, 1,152 fresh samples, 3,456 searches) are distinct, the smallest 10,593,658, above every seed of an earlier experiment (all below 2,000,000). Among the 2,304 samples and fresh samples no two share $x$, $z$, $(x, z)$, the first-stage shock or the structural error, and over the 662,976 pairs of samples the largest absolute correlation between their instruments is 0.113, and between their structural errors 0.113 (the bound of the check is $6/\sqrt{n} = 0.134$). `simulate` called with the seed index itself would give two laws the same instrument: the property of the earlier designs that this one removes.

**The expectations**, each a boolean function `score` of the records, committed with the specification and evaluated by `--part expectations` (`expectations.md`). The column "sixth" is the same function applied to the records of §12.17 on its three cells at $n = 2000$ (`--part known`), which the specification lists:

| | Expectation (shortened; the docstring has the exact text) | Replication | Sixth, three cells | Verdict |
|---|---|---|---|---|
| R1 | Outside the class `p3` is closer than `b` in more runs than farther for at least 14 of the 20 laws, and has the lower median error over the 720 runs | 15 of 20 laws; medians 0.302 and 0.522; `p3` closer in 433 runs, `b` in 156 | 14 of 20; 0.300 and 0.515 | **met** |
| R2 | Outside the class 65% to 85% of the amended positive verdicts of `p3` (coded check) are within 0.2, and the penalized sieve is closer than `p3` in at least 60% of the 720 runs | 88 of 109 (80.7%); 412 of 720 (57.2%) | 29 of 37 (78.4%); 159 of 240 (66.2%) | **not met**: the second part fails |
| R3 | Outside the class the median error of `h_pen` is not below that of the penalized sieve | 0.295 against 0.291 | 0.272 against 0.267 | **met** |
| R4 | Inside the class `p3` is closer than the penalized sieve in at least 70% of the 432 runs, and at least 95% of its amended positive verdicts are within 0.2 | 330 of 432 (76.4%); 176 of 181 (97.2%) | 116 of 144 (80.6%); 56 of 56 | **met** |
| R5 | Inside the class the median derivative error of `p3` is below half that of the penalized sieve, and the smaller of the two in at least 65% of the runs | 0.166 against 0.632 (ratio 0.262); 365 of 432 (84.5%) | 0.100 against 0.569 (0.175); 123 of 144 (85.4%) | **met** |
| R6 | On the 8 random laws the true form is selected by `p3` in fewer than 30% of the runs and is among its candidates in fewer than 45%; with the true form inserted (`o`) it is selected in 40% to 65% | 52 (18.1%), 73 (25.3%) and 139 (48.3%) of 288 | 18, 31 and 43 of 96 | **met** |
| R7 | The standard deviation across the 12 seed indices of the per-seed share of runs of `p3` within 0.2 outside the class; no expectation | 2.9 points (17 to 23 of 60; pooled 231 of 720, 32.1%) | 4.0 points (four seeds) | reported |

Five of the six expectations were met. The specification notes that two of them held on the records of §12.17 with little to spare (R1 on the three cells, 14 laws against 14, and the last part of R6, 44.8% against 40%); here they have 15 of 20 and 48.3%. The five laws that do not count for R1 are the five that did not count in §12.17 over its four cells (`p18_wave_025`, `p18_bump_2`, `p18_bump_3`, `p18_bump_4`, `p18_xwave_1`). On R2, 18 of the 21 wrong positive verdicts are on `p18_bump_4` (18 positive verdicts, none within 0.2, as 11 and none in §12.17); the penalized sieve is closer than `p3` in 133, 148 and 131 of the 240 runs of `strong`, `D9` and `het`, and in 29 to 41 of the 60 runs of a seed index. With the stable check the amended verdict of `p3` is positive in 110 runs outside the class (89 within 0.2) and in 180 inside it (176), and `h_pen_st` has the median of `h_pen`.

**Errors** (`summary.md`, sections 1 and 2; "closer" counts the runs in which the estimate of the row is closer to the law than `p3`, with the reverse count in parentheses where there are ties):

| | Outside: median | closer than `p3` (of 720) | Inside: median | closer than `p3` (of 432) |
|---|---|---|---|---|
| `p3`, the pooled procedure | 0.302 | | 0.116 | |
| `c1`, one search with the templates | 0.323 | 112 (155) | 0.122 | 24 (62) |
| `b`, the templates alone | 0.522 | 156 (433) | 0.122 | 77 (148) |
| `s3only`, three searches, no templates | 0.301 | 78 (43) | 0.131 | 65 (83) |
| `o`, the true form inserted | | | 0.060 | 102 (9) |
| `h_pen` | 0.295 | 367 (244) | 0.130 | 94 (157) |
| cross-validated sieve | 0.356 | 369 | 0.178 | 117 |
| penalized sieve | 0.291 | 412 | 0.245 | 102 |
| kernel IV, tuned | 0.312 | 477 | 0.265 | 89 |
| RKHS minimax | 0.311 | 376 | 0.169 | 111 |
| control-function spline | 0.198 | 551 | 0.083 | 189 |

Outside the class the penalized sieve is closer than `p3` in 57% of the runs, against 66% on the same cells in §12.17; the tuned kernel IV and the control-function spline are closer in two thirds and three quarters of the runs, and the RKHS estimator and the cross-validated sieve in about half. Where the control-function condition holds (`strong`, `D9`) the spline has a lower median error than `p3` and every other baseline in both classes and is closer than `p3` in 471 of 480 runs outside the class and in 179 of 288 inside it. Under `het`, where it fails, `p3` has the lowest median error outside the class (0.297, as has `s3only`; the RKHS estimator 0.314, the tuned kernel IV 0.318, the penalized sieve and the spline 0.336) and is closer than the spline in 160 of 240 runs outside the class and in 134 of 144 inside it, while the tuned kernel IV is closer than `p3` in 158 of the 240. Of the derivative, `p3` has a median error of 0.166 inside the class (the spline 0.193, the other baselines 0.332 to 0.632) and 0.794 outside it, above every baseline (0.443 to 0.708). On the fresh sample the comparisons are nearly the same (the penalized sieve is again closer than `p3` in 412 runs outside the class).

**The verdict** (`summary.md`, section 4). Outside the class the report alone is positive in 203 of the 720 runs, 129 of them within 0.2; the amended verdict in 109, 88 within 0.2 (37 of 48 in `strong`, 36 of 46 in `D9`, 15 of 15 in `het`), and it is withheld in 143 of the 231 runs within 0.2. Inside the class it is positive in 181 of 432 runs and right in 176; the five others are on `p18_g08` (3), `p18_g02` and `p18_g06` (1 each).

**The elasticity** (`summary.md`, section 6). At the median of $x$ the elasticity of the law is defined in 313 of the 432 runs inside the class and in 496 of the 720 outside it. Inside the class the median absolute error is 0.045 for `p3`, 0.027 for `o`, 0.079 for the spline, 0.124 to 0.158 for the cross-validated sieve, the tuned kernel IV and the RKHS estimator, and 0.511 for the penalized sieve; `p3` is closer than the spline at 177 of the 312 points that both have. Outside the class the median errors run from 0.717 (the spline) to 1.162 (`b`), with 0.996 for `p3`, where the median absolute elasticity of the law is 1.156.

**By seed index** (`summary.md`, section 7). The share of runs of `p3` within 0.2 outside the class is 17 to 23 of 60, with a standard deviation of 2.9 points; the binomial standard deviation of 60 independent runs at the pooled 32.1% would be 6.0 points, a reference and not a test, since runs on different laws are not exchangeable. The median of `h_pen` is below that of the penalized sieve in three seed indices, above it in five and equal to three decimals in four.

**Failures and things a reader should know** (`summary.md`, sections 8 and 9). No search failed, and no scoring, candidate set, baseline, check or analysis raised. A refit has no finite $J$ for 1 of 41,785 candidates and a two-step fit in the report for 2 of 42,726; the $S$ statistic is not finite for 1,998 of 85,450 computations (2.3%); the pilot weight is never rank deficient; the check as coded and the stable check are infinite for 1 of the 5,040 candidate sets. Eleven estimates are not finite on the fresh sample (3 of `p3`, 2 of `c1`, 5 of `s3only`, 1 of `o`), none on the sample itself. The median first-stage $F$ is 166, 168 and 169 in the three cells. The run was interrupted twice (the first time because a worker process terminated) and resumed from its records; each search and each sample has one record.

**What this shows.** On independent draws and three times as many seeds, five of the six forecasts written from §12.17 hold, and so does its reading: inside the class the pooled procedure is accurate and its positive verdict right in 176 of 181 runs, the search improves on the templates, the fallback rule does not beat the penalized sieve, and the selection passes over the true form in about half the runs in which it is given. Two magnitudes differ. Outside the class the penalized sieve is closer than the procedure in 57% of the runs, not 66%, so the advantage of the nonparametric estimators there is smaller than §12.17 counted; and the amended verdict outside the class is right in 81% of its positive verdicts, against 77% in §12.17 over four cells. Where its condition holds at $n = 2000$, the control-function spline has a lower median error than the procedure and every other baseline, inside the class as well as outside.

Records: `experiments/phase24/runs.jsonl` (one line per search, 3,456), `arms.jsonl` (the scoring of every candidate set, 1,152), `analysis.jsonl` (the baselines, the errors, the elasticities and the stable check, 1,152), [`draws_check.md`](experiments/phase24/draws_check.md), [`summary.md`](experiments/phase24/summary.md), [`expectations.md`](experiments/phase24/expectations.md); the trial runs in `experiments/phase24/trial/`. The searches and their scoring took 36.6 h of wall time with 2 workers on a machine that ran other jobs (the times in the records, analysis included, sum to 74.4 worker-hours), and the analysis 34 minutes. The paper reports this evaluation in a subsection of its sixth evaluation and in a section of its supplement, whose tables were set from `summary.md` and `expectations.md`; no committed script writes them.

### 12.23 An evaluation over the number of regressors and the sample size (Phase 26)

This evaluation measures a procedure for one to three regressors against nonparametric IV and parametric 2SLS as curves: over the number of regressors $d$ = 1, 2, 3 and over the sample size $n$ from 250 to 4,000, for the function, its partial derivatives and its elasticities. Its procedure, P, is new. The trials of Phase 25 (§11) found on trial seeds that on laws that are on a list (the templates, or a compositional library of univariate blocks combined by sum, product, CES, minimum or maximum) the procedure finds the true form and is far more accurate than nonparametric IV, more so for derivatives, and that on laws of the class that are on no list no generator of candidates reliably produces the true form; this evaluation measures both sides on new samples. Its specification is the docstring of `experiments/phase26.py`, committed with the laws (`experiments/phase26/laws.json`), the modules for several regressors and their tests before the first sample of the design was drawn (commit `57a384a`, 2026-12-12 01:04:52; the run log starts at 01:05:32). Trial runs on seed indices of 1,990,500 and above preceded the commit and are in `experiments/phase26/trial/`; the analysis does not read them.

**The procedure P.** A first step, the control-function spline (`symiv.baselines.multi.fit_control_function`, with its own tuning rule), whose fitted values at the sample points are the target of the next two sources. The compositional library (`symiv.library_compose`: 73, 245 and 1,715 forms at $d$ = 1, 2 and 3, the last pre-screened in two stages by `symiv.library_screen.FAST`), fitted to that target by least squares, of which the 40 best forms by $n \log(\mathrm{RSS}/n) + p \log n$ are kept. Three squared-error PySR searches on the target (40 iterations, maximum size 15, the operators + − × / ^ max log exp, 2 Julia threads), each with a `random_state` derived from its labels and recorded; PySR runs multithreaded, so a search is not reproducible from it. The templates (`symiv.templates_multi`: eight forms for two or three regressors, the eleven of the one-regressor list for $d = 1$). Every candidate is refitted once by GMM (pilot robust weight, 4 starts, constants bounded by 10, the instruments of `symiv.criteria.multi`), and the formula that minimizes $J$ + BIC + $0.5 \cdot \text{nodes} \cdot \ln(9 + d)$ is selected. The verdict is that of the identification report: for $d = 1$ the amended verdict, with the stable check at most 0.10; for $d > 1$ the report alone, the check for several regressors being computed and recorded only.

**Arms and baselines**, on the same samples: T (the templates alone), LT (the library and the templates), ST (the three searches and the templates), O (the procedure of the earlier evaluations, three squared-error searches on $y$ with the templates and its report and check; at $n = 1000$ only, to keep the cost down) and the oracle (the true form with estimated constants, for the laws inside the class). The baselines, each with its own tuning rule: the cross-validated additive spline sieve and, for $d \ge 2$, the same with products of the standardized regressors added (called the tensor sieve in the code; it is not a full tensor product), the penalized P-spline sieve, tuned kernel IV, RKHS minimax, the control-function spline (P's first step), Cobb–Douglas and translog 2SLS, and for $d = 1$ the penalized sieve of the earlier evaluations.

**The design.** Nine laws for each $d$, in three groups: A, listed (on the template list or in the library: log, power and saturation for $d = 1$; Cobb–Douglas, CES and a Leontief form in logs for $d \ge 2$); B, inside the class and on no list (one hand-chosen economic form, a generalized hump for $d = 1$ and the log of a linear aggregate for $d \ge 2$, and two random laws of the grammar that neither the library nor the templates reproduce and that have the form of no random law of §12.17 or of the trials; that check did not cover the earlier evaluations, and the first random law of $d = 1$, $\exp\{x(2.8 - x)/2.9\}$, has the form of the random law $\exp(-0.357x(x - 2.4))$ of the first evaluation, §12.11); C, outside the class (an additive wave, a step and a bump for $d = 1$; an additive wave, an additive step and a product of two arctangent steps for $d \ge 2$). The random laws were drawn once (`--part laws`, generator seeds 20261211 and 20261212; 70.5 minutes) and committed with the specification. Cells: $n$ = 250, 500, 1,000, 2,000 and 4,000 with homoskedastic errors for each $d$, and a heteroskedastic cell at $n = 1000$, where the condition of the control-function first step fails. Twelve seed indices: 9 × 6 × 12 × 3 = 1,944 samples, and 7,776 searches (three on the first step for every sample, and three on $y$ for arm O on the 648 samples at $n = 1000$). Each sample and its fresh sample are drawn by `symiv.dgp.multi` with a generator seeded by the SHA-256 digest of their labels, so every sample is an independent draw; the refits and the searches have seeds derived from their labels (`symiv.derived_seeds`). The outcomes: the function error in the sample and on the fresh sample, in standard deviations of the law; the derivative error in $\log x$; the elasticity error at the median point and over the interior points; whether the true form is among the candidates and whether it is selected; the verdicts; and the worker-seconds of every arm and baseline.

**The expectations**, each a boolean function of the records, coded in the script and evaluated by `--part expectations` (`expectations.md`). "Positive" is the verdict of P; "closer" counts paired samples, ties within $10^{-9}$ counting against P; the best nonparametric baseline of a set of samples is the one with the smallest median there.

| | Expectation (shortened; the docstring has the exact text) | Outcome |
|---|---|---|
| E1 | Group A at $d$ = 2 and 3, all five $n$ (360 samples): P closer than each of the sieve, the penalized sieve, kernel IV, RKHS minimax, the control-function spline, Cobb–Douglas and translog 2SLS in at least 70% | **Not met.** Closer than the sieve in 322 of the 360, the penalized sieve in 339, kernel IV in 343, RKHS minimax in 277, Cobb–Douglas 2SLS in 352 and translog 2SLS in 335, each above 70%; closer than the control-function spline in 171 (48%) |
| E2 | Group A, pooled over the five $n$ of each $d$: the median derivative error of P below half that of the best nonparametric baseline at $d$ = 2 and at $d$ = 3, and below it at $d = 1$ | **Not met.** $d = 1$: 0.020 against 0.050, below it. $d = 2$: 0.182 against 0.157; $d = 3$: 0.247 against 0.229. The best baseline is the control-function spline at every $d$, and at $d$ = 2 and 3 the median of P is above it |
| E3 | In at least 9 of the 10 cells of group A with $d \ge 2$: the median elasticity error of P (over the interior points) below that of each of the five nonparametric baselines and of translog 2SLS | **Met**, in 10 of the 10 cells |
| E4 | Group A: for every $d$, the median function error of P at $n$ = 4,000 at most half that at $n$ = 250; at $d = 3$, the median of P at $n$ = 250 below that of the best nonparametric baseline at $n$ = 4,000 | **Not met.** The first part holds: 0.065 to 0.013 at $d = 1$, 0.190 to 0.037 at $d = 2$, 0.226 to 0.036 at $d = 3$. The second does not: 0.226 for P at $n$ = 250 against 0.081 for the control-function spline at $n$ = 4,000 |
| E5 | Group A at $n = 1000$: the ratio of the median of the best nonparametric baseline to that of P larger at $d$ = 2 and at $d$ = 3 than at $d = 1$; pooled over $d$, the median function error of P at most that of O, in group A and in group B | **Not met.** The ratio is 1.221 at $d = 1$, 0.626 at $d = 2$ and 0.680 at $d = 3$ (the best baseline is the control-function spline at each). Group A: 0.091 for P against 0.067 for O, which fails; group B: 0.117 against 0.200, which holds |
| E6 | An expected failure off the lists: in group B the control-function spline closer than P in at least 60% of the 540 samples; P selects the true form in fewer than 25% of the samples of group B; in group C at $n$ = 4,000 the spline closer in at least 75% of the 108 samples | **Not met.** The spline is closer in 311 of the 540 samples of group B (58%), below the 60% expected; P selects the true form in 138 of 648 (21%), as expected; in group C at $n$ = 4,000 the spline is closer in 108 of 108, as expected |
| E7 | The heteroskedastic cell, group A: P closer than the control-function spline in at least 60% of the 108 samples, and at $d \ge 2$ closer than each of the sieve, the penalized sieve, kernel IV and RKHS minimax in at least 70% of the 72 | **Met.** Closer than the spline in 90 of 108 (83%); at $d \ge 2$ closer than the sieve in 65 of 72, the penalized sieve in 71, kernel IV in 71 and RKHS minimax in 55 |
| E8 | Of all samples in which P is positive, at least 90% within 0.2; in group A at $n$ = 2,000 and 4,000, P positive in at least 50% of the 216 samples | **Not met.** 469 of the 609 samples in which P is positive are within 0.2 (77%); the second part holds, 160 of 216 (74%) |

Two of the eight expectations were met, E3 and E7. The six that were not are reported below with the part that fails.

**The draws** (`--part check`, [`draws_check.md`](experiments/phase26/draws_check.md)). The 3,888 hashed seeds of the samples and fresh samples are distinct, and so are the 13,608 derived seeds; no two of the 3,888 samples and fresh samples share their regressors, instruments, first-stage shocks or errors. The largest absolute correlation between the first instruments of two samples of one size, and between their errors, is 0.296 and 0.273 at $n$ = 250, 0.198 and 0.203 at 500, 0.152 and 0.149 at 1,000, 0.107 and 0.101 at 2,000 and 0.074 and 0.074 at 4,000, each inside the bound of the check, $6/\sqrt{n}$.

**Listed laws: the function** (`summary.md`, section 1; group A, homoskedastic cells, 36 samples per row). Median error in the sample, in standard deviations of the law, and in parentheses the number of the 36 samples in which P is closer than the baseline. The sieve is the cross-validated additive sieve at $d = 1$ and the one with products at $d \ge 2$; CD is Cobb–Douglas 2SLS.

| $d$ | $n$ | P | oracle | control function | sieve | penalized sieve | kernel IV | RKHS minimax | CD | translog |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 250 | 0.065 | 0.056 | 0.045 (13) | 0.125 (21) | 0.128 (20) | 0.170 (20) | 0.117 (26) | 0.223 (20) | 0.240 (22) |
| 1 | 500 | 0.029 | 0.027 | 0.030 (14) | 0.095 (22) | 0.135 (24) | 0.177 (26) | 0.123 (29) | 0.204 (20) | 0.227 (35) |
| 1 | 1,000 | 0.023 | 0.023 | 0.028 (18) | 0.073 (22) | 0.095 (26) | 0.120 (28) | 0.088 (29) | 0.196 (20) | 0.208 (27) |
| 1 | 2,000 | 0.018 | 0.015 | 0.025 (21) | 0.084 (29) | 0.070 (27) | 0.109 (29) | 0.130 (33) | 0.195 (22) | 0.201 (35) |
| 1 | 4,000 | 0.013 | 0.013 | 0.026 (27) | 0.070 (29) | 0.070 (29) | 0.080 (33) | 0.077 (34) | 0.194 (28) | 0.196 (33) |
| 2 | 250 | 0.190 | 0.097 | 0.130 (9) | 0.232 (28) | 0.365 (31) | 0.349 (32) | 0.205 (22) | 0.533 (33) | 0.260 (30) |
| 2 | 500 | 0.127 | 0.064 | 0.078 (13) | 0.201 (31) | 0.314 (36) | 0.302 (35) | 0.160 (24) | 0.559 (36) | 0.278 (34) |
| 2 | 1,000 | 0.102 | 0.041 | 0.064 (22) | 0.174 (34) | 0.213 (36) | 0.262 (35) | 0.153 (34) | 0.583 (36) | 0.279 (36) |
| 2 | 2,000 | 0.072 | 0.037 | 0.057 (23) | 0.149 (34) | 0.181 (35) | 0.238 (36) | 0.148 (33) | 0.589 (36) | 0.290 (35) |
| 2 | 4,000 | 0.037 | 0.020 | 0.053 (25) | 0.151 (35) | 0.166 (36) | 0.161 (36) | 0.138 (35) | 0.604 (36) | 0.304 (36) |
| 3 | 250 | 0.226 | 0.118 | 0.154 (3) | 0.438 (32) | 0.356 (25) | 0.419 (31) | 0.214 (12) | 0.544 (33) | 0.325 (27) |
| 3 | 500 | 0.191 | 0.097 | 0.130 (6) | 0.381 (33) | 0.373 (33) | 0.361 (32) | 0.207 (21) | 0.574 (34) | 0.324 (31) |
| 3 | 1,000 | 0.124 | 0.066 | 0.084 (19) | 0.223 (30) | 0.335 (35) | 0.286 (34) | 0.185 (27) | 0.577 (36) | 0.292 (34) |
| 3 | 2,000 | 0.061 | 0.040 | 0.078 (24) | 0.215 (31) | 0.275 (36) | 0.268 (36) | 0.176 (34) | 0.588 (36) | 0.303 (36) |
| 3 | 4,000 | 0.036 | 0.028 | 0.081 (27) | 0.190 (34) | 0.236 (36) | 0.236 (36) | 0.173 (35) | 0.601 (36) | 0.319 (36) |

The median of P is below those of the sieve, the penalized sieve, kernel IV, RKHS minimax and both textbook forms in every row but one: at $d = 3$ and $n$ = 250 RKHS minimax has 0.214 against 0.226, and P is closer in 12 of the 36 samples. The control-function spline is another matter. It is P's first step, and its condition holds in these cells. At $d$ = 2 and 3 its median is below that of P up to $n$ = 1,000 at $d = 3$ and up to $n$ = 2,000 at $d = 2$, and P is closer in 12 and 19 of 72 samples at $n$ = 250 and 500, in 41 at 1,000 and in 47 and 52 at 2,000 and 4,000: 171 of 360, where E1 expected 70%. The median of the spline stops falling at about 0.05 ($d = 2$) and 0.08 ($d = 3$), while that of P keeps falling, so P's error at $n$ = 4,000 is 0.70 and 0.44 of the spline's. The error of P at $n$ = 250 with three regressors (0.226) is not below that of the spline at $n$ = 4,000 (0.081), which E4 expected; and at $n$ = 1,000 the ratio of the best nonparametric median to that of P is 1.221 at $d = 1$, 0.626 at $d = 2$ and 0.680 at $d = 3$, so the advantage of P does not grow with the number of regressors, which E5 expected.

**Listed laws: why P is behind its oracle** (`summary.md`, sections 8 and 9). The true form is among P's candidates in every sample of group A. P selects it in 172 of 216 samples at $d = 1$, in 75 of 216 at $d = 2$ and in 89 of 216 at $d = 3$ (at $n$ = 4,000: 33, 19 and 31 of 36). At $d \ge 2$ the selection is a formula of one of the three searches that does not have the true form in 249 of the 432 samples. The arm LT, which has the library and the templates and no search, selects the true form in 153 and 162 of 216 samples at $d$ = 2 and 3 (36 of 36 at $n$ = 4,000 for both) and has a lower median function error than P in 9 of the 10 homoskedastic cells with $d \ge 2$ (at $d = 2$: 0.157, 0.134, 0.058, 0.046 and 0.023 over the five $n$, against 0.190, 0.127, 0.102, 0.072 and 0.037 for P). On listed laws, then, the searches cost accuracy: their formulas fit the first step closely and the criterion prefers them to the true form. In paired counts over the 360 homoskedastic samples with $d \ge 2$, LT is closer to the law than P in 162 and farther in 71, selects the true form in 266 against 138 for P, and is closer than the control-function spline in 241, where P is closer in 171 (by $n$: 32, 38, 53, 56 and 62 of 72 for LT); in elasticity error LT is closer than P in 165 and farther in 68 and closer than the spline in 314. No expectation was stated on these comparisons of arms. They are the paper's Table 2 and the paragraph "The arms" of its Section 6.1 (`experiments/phase36_arms_table.py`, which reads `analysis.jsonl` and refits nothing). The searches are what P has for laws that are on no list (below), where LT has a median error of 0.24 to 0.49 at $d \ge 2$. The procedure of the earlier evaluations, O, at $n$ = 1,000 and pooled over $d$, has a median of 0.067 on listed laws against 0.091 for P, and 0.200 against 0.117 on the laws of group B (E5); by $d$ on the listed laws the two medians are 0.023 and 0.023, 0.099 and 0.102, and 0.216 and 0.124, and O is closer than P in 21 of the 108 samples and farther in 47.

**Listed laws: derivatives and elasticities** (`summary.md`, sections 3, 5 and 6). The derivative error of P, pooled over the five $n$, has a median of 0.020 at $d = 1$, 0.182 at $d = 2$ and 0.247 at $d = 3$, against 0.050, 0.157 and 0.229 for the control-function spline, the best nonparametric baseline at each $d$; E2 expected P below half of the baseline at $d \ge 2$. By cell the two are close up to $n$ = 2,000 (at $d = 2$: 0.299, 0.192, 0.166 and 0.145 for P against 0.221, 0.152, 0.158 and 0.132), and at $n$ = 4,000 P has 0.116 and 0.063 at $d$ = 2 and 3 against 0.117 and 0.180; the oracle has 0.026 and 0.050 there. The elasticity error over the interior points is where P is ahead: its median is below that of every baseline in all ten cells with $d \ge 2$ (E3), and at $d = 1$ as well. At $d = 2$ it is 0.138, 0.099, 0.085, 0.084 and 0.062 over the five $n$, against 0.311, 0.223, 0.173, 0.118 and 0.087 for the control-function spline; at $d = 3$, 0.135, 0.106, 0.115, 0.074 and 0.022 against 0.290, 0.206, 0.192, 0.149 and 0.162. P is closer than the spline on this error in 49, 51, 60, 61 and 62 of the 72 samples at the five $n$. The two errors differ in what they weigh: the derivative error is relative to the root mean square of the true gradient in $\log x$ over the sample, and the elasticity error is in absolute units over the interior points. The error of the returns to scale at the median point is below that of the spline in 9 of the 10 cells (at $n$ = 4,000: 0.009 and 0.012 against 0.041 and 0.101), and Cobb–Douglas 2SLS has a lower median than P in 4 of the 10.

**The heteroskedastic cell** ($n$ = 1,000; E7). Where the condition of the control-function first step fails, P is closer than the spline in 90 of the 108 samples of group A, and at $d \ge 2$ closer than the sieve in 65 of 72, the penalized sieve in 71, kernel IV in 71 and RKHS minimax in 55. Its medians at $d$ = 1, 2 and 3 are 0.022, 0.106 and 0.105, against 0.023, 0.102 and 0.124 in the homoskedastic cell of the same size; those of the spline are 0.127, 0.162 and 0.192, against 0.028, 0.064 and 0.084. The first step proposes candidates and the moment conditions, which do not need its condition, decide among them.

**Laws of the class on no list** (group B; E6). The control-function spline is closer than P in 311 of the 540 homoskedastic samples (58%); 60% had been expected, as a failure of P. P is closer in 39 of 180 samples at $d = 1$, 80 at $d = 2$ and 110 at $d = 3$. Its median at $n$ = 250 and at $n$ = 4,000 is 0.417 and 0.113 at $d = 1$ (the spline: 0.209 and 0.078), 0.247 and 0.102 at $d = 2$ (0.252 and 0.246) and 0.245 and 0.037 at $d = 3$ (0.252 and 0.272); the oracle has 0.066, 0.026 and 0.026 at $n$ = 4,000. P selects the form of the law in 138 of the 648 samples: 28 of 72 on the first random law of $d = 1$, 5 of 72 on the second random law of $d = 2$, and 53 and 52 of 72 on the two random laws of $d = 3$, which are short ratios; never on the generalized hump, the log of a linear aggregate, or the other two random laws. That is a pattern over three laws for each $d$ and not evidence about the class.

**Laws outside the class** (group C). P has no formula for them, and its median error is 0.323 to 0.308 over the five $n$ at $d = 1$, 0.239 to 0.177 at $d = 2$ and 0.351 to 0.289 at $d = 3$, where the control-function spline has 0.130 to 0.170, 0.116 to 0.062 and 0.159 to 0.093. The spline is closer than P in 530 of the 540 homoskedastic samples, and in all 108 at $n$ = 4,000; RKHS minimax is closer in 428.

**The verdict** (`summary.md`, section 10; E8). P is positive in 609 of the 1,944 samples, and its function is within 0.2 of the law in 469 of them (77%), where at least 90% had been expected. On listed laws 305 of 316 positive verdicts are within 0.2, on the laws of group B 119 of 136, and outside the class 45 of 157. Outside the class the verdict carries no information about accuracy: the median error of P there is 0.288 in the samples with a positive verdict and 0.298 in those without. By law, the positive verdicts outside the class are 40 on the bump of $d = 1$ (none within 0.2), 16 on the step of $d = 1$ (16), 22, 19 and 8 on the step, the wave and the product of steps of $d = 2$ (20, 9 and none), and 1, 37 and 14 on those of $d = 3$ (none). In group A at $n$ = 2,000 and 4,000 P is positive in 160 of 216 samples, as expected, and in the small samples it is seldom positive: 1 of 36 at $d = 2$ and none at $d = 3$ at $n$ = 250. A count made after the results had been read, and part of no expectation: for $d \ge 2$ the verdict is that of the report alone, and the control-function check for several regressors is recorded without being used. Had a positive verdict at $d \ge 2$ also required that check, as at $d = 1$, it would have been given in 307 samples in place of 452 and been within 0.2 in 300 of them (180 of 180 on listed laws, 109 of 114 in group B, 11 of 13 outside the class), where the report alone has 352 of 452; it would have withheld 88 of the 101 positive verdicts outside the class and 34 of the 323 right ones inside it.

**Failures and things a reader should know** (`summary.md`, sections 12 and 13). No run record has an error and no analysis record an exception; no estimator raised, and no estimate is non-finite on the sample. The run was started with three workers and continued with four after 376 samples, resumed from its records; every sample has one record. A multithreaded search is not reproducible from its seed, so the fronts of the searches are saved (`search_cache/`) and a rerun of the scoring from them is exact, while a rerun of the searches is not. The median cost of P is 167 to 489 worker-seconds per sample across the cells, most of it in the three searches; the library and the templates alone (LT) take 22 to 81.

**What this shows.** On laws that are on its lists, P is a more accurate estimate of the function than the sieve, kernel and minimax IV estimates at one, two and three regressors, and its elasticities are the most accurate of all the estimates compared, at 0.44 to 0.71 of the median error of the control-function spline in nine of the ten cells with two and three regressors. It is not more accurate in function than that spline, its own first step, until the sample has 1,000 to 2,000 observations, and the advantage that was expected to grow with the number of regressors does not. Part of the gap is the selection: the true form is always among the candidates, and the formulas of the searches displace it in more than half of the samples with two and three regressors. Where the condition of the spline fails, P keeps its accuracy and the spline does not. On laws of the class that are on no list the result depends on the law, and outside the class P fails and its positive verdict cannot be relied on: 45 of 157 are within 0.2.

Records: `experiments/phase26/runs.jsonl`, `analysis.jsonl`, `search_cache/` (the fronts of the searches, one file per sample), `draws_check.md`, `summary.md`, `expectations.md` and the figures of `--part figures` in `experiments/phase26/figures/`, which the repository does not hold (it ignores PDF files outside `paper/figures/`); the trial runs in `experiments/phase26/trial/`. The tables of the paper are written from the records by `experiments/phase26_tables.py`. `runs.jsonl` and `analysis.jsonl` have one line per sample, 1,944 each, and `search_cache/` 1,944 files; the records are in commit `f2f109d`. The run took 74.4 h of wall time, 22.2 h with 3 workers and 52.2 h with 4, on a machine that ran other jobs (274.9 worker-hours in the run records, 179.4 of them in the searches), and the analysis 41 minutes (REPLICATION.md §3.3). The paper reports this evaluation in its Sections 5 and 6 (Tables 1 to 5, Figures 1 and 2) and in Section S5 of its supplement.

### 12.24 An evaluation over the strength of the instruments (Phase 27)

This evaluation adds a third curve to those of §12.23, over the strength of the instruments, at $d = 2$ and $n = 1000$. Instrument strength is where a parametric GMM estimator and nonparametric IV should part ways most: the ill-posed inverse problem of nonparametric IV worsens as the instruments weaken, while a correctly specified parametric form needs only that its few parameters be identified; weak instruments also take power from the $J$ statistic and from the screen of the report, so the selection and the verdict can fail where the estimator would not. Its specification is the docstring of `experiments/phase27.py`, committed with the check of its draws (`experiments/phase27/draws_check.md`) before any search or estimate on its samples (commit `4940279`, 2026-12-13 10:01:49). The run log starts on 2026-12-15 at 04:15:53, after the run of §12.23 had ended. Trial runs on seed indices of 1,990,500 and above are in `experiments/phase27/trial/`; the analysis does not read them.

**The design.** The procedure P, the arms T, LT, ST and the oracle and the baselines of §12.23 at $d = 2$, run by the code of `experiments/phase26.py`: `phase27.py` replaces at start-up only the functions that say which samples exist and how they are drawn, and adds the first-stage coefficient π to every record; arm O is not run. The nine laws of $d = 2$ of §12.23, in the homoskedastic design at $n = 1000$ with π = 0.15, 0.25, 0.4 and 0.6 and every other parameter at its default, so that the first-stage $R^2$ of each regressor on its own instrument is 0.022, 0.059, 0.138 and 0.265 (0.5 in §12.23) and the concentration $n\pi^2$ is 22.5, 62.5, 160 and 360. The variance of $\log x_j$ is $\pi^2 + 1$, so the regressors have a narrower range at the weaker levels; the errors are relative to the standard deviation of the law on each sample. Twelve seed indices: 4 × 9 × 12 = 432 samples and 1,296 searches, each sample drawn from its own hashed seed, independently also of the samples of §12.23. The cell of §12.23 at $d = 2$ and $n = 1000$ is shown as a fifth point, at $R^2 = 0.5$; no expectation uses it.

**The draws** (`--part check`, `draws_check.md`, run before the commit). The 864 hashed seeds of the samples and fresh samples and the 216 of the point at $R^2 = 0.5$ are distinct, and so are the 1,728 derived seeds; no two of the 1,080 samples and fresh samples share their regressors, instruments, first-stage shocks or errors, and the largest absolute correlation between the first instruments of two samples is 0.149 and between their errors 0.141 (the bound of the check is $6/\sqrt{n} = 0.190$). The mean first-stage $R^2$ over the 216 draws of each level is 0.0238, 0.0588, 0.1408, 0.2662 and 0.5010, against $\pi^2/(\pi^2 + 1)$ = 0.0220, 0.0588, 0.1379, 0.2647 and 0.5000.

**The expectations**, each a boolean function of the records, evaluated by `--part expectations` (`expectations.md`); the notation is that of §12.23, and "positive" is the report of P at $d = 2$.

| | Expectation (shortened; the docstring has the exact text) | Outcome |
|---|---|---|
| W1 | Group A pooled over the four levels (144 samples): P closer than each of the sieve, the penalized sieve, kernel IV, RKHS minimax, the control-function spline, Cobb–Douglas and translog 2SLS in at least 70%; at π = 0.15 (36 samples), closer than each of the five nonparametric baselines in at least 60% | **Not met.** Over the four levels P is closer than the sieve in 103 of 144, the penalized sieve in 99, kernel IV in 109, RKHS minimax in 98 (101 were needed for 70%), Cobb–Douglas 2SLS in 113, translog 2SLS in 105, and the control-function spline in 14. At π = 0.15: 20, 19, 25, 24 and 5 of 36 |
| W2 | Group A, at each level: the median derivative error of P below half that of the best nonparametric baseline | **Not met.** At π = 0.15, 0.25, 0.4 and 0.6 the median of P is 0.608, 0.401, 0.364 and 0.305, and that of the best baseline, the control-function spline at every level, 0.457, 0.299, 0.180 and 0.158 |
| W3 | Group A, at each level: the median elasticity error of P (over the interior points) below that of each of the five nonparametric baselines and of translog 2SLS | **Not met.** At π = 0.15 the control-function spline has the lower median (0.460 against 0.653 for P); at π = 0.25, 0.4 and 0.6 P has the lowest (0.149, 0.150 and 0.146, against 0.363, 0.163 and 0.158 for the spline) |
| W4 | Group A: the median function error of P at π = 0.6 at most half that at π = 0.15; the ratio of the median of the best nonparametric baseline to that of P larger at π = 0.6 than at π = 0.15 | **Not met.** The first part holds (0.174 at π = 0.6 against 0.505 at π = 0.15). The ratio is 0.562 at π = 0.6 and 0.621 at π = 0.15, both below one, and it does not increase |
| W5 | Group A: P positive in fewer samples at π = 0.15 than at π = 0.6; over every group and level, at least 90% of the samples in which P is positive within 0.2 | **Met.** Positive in 0 of 36 at π = 0.15 and in 3 of 36 at π = 0.6; P is positive in 3 samples of the 432, all three within 0.2 |
| W6 | At π = 0.15, groups B and C (72 samples): P closer than the control-function spline in at least 50%, the opposite of what §12.23 expects at $R^2 = 0.5$ (E6) | **Not met.** P is closer in 14 of 72 (19%) |

One of the six expectations was met, W5. The five that were not are reported below with the part that fails.

**Listed laws over the levels** (`summary.md`, sections 0, 1 and 8; group A, 36 samples per row). The first-stage $F$ is the median over the 108 samples of a level, for the first and the second regressor; the number of instruments is 16. Median function error in the sample, and in parentheses the number of the 36 samples in which P is closer than the baseline. The last row is the cell of §12.23 at $d = 2$ and $n$ = 1,000, which no expectation uses.

| π | $R^2$ | first-stage $F$ | P | oracle | control function | sieve | penalized sieve | kernel IV | RKHS minimax | CD | translog |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 | 0.022 | 2.4, 2.5 | 0.505 | 0.321 | 0.314 (5) | 0.466 (20) | 0.476 (19) | 0.503 (25) | 0.522 (24) | 0.536 (25) | 0.471 (24) |
| 0.25 | 0.059 | 4.9, 5.0 | 0.335 | 0.193 | 0.197 (1) | 0.438 (26) | 0.420 (21) | 0.430 (24) | 0.397 (21) | 0.472 (25) | 0.410 (27) |
| 0.4 | 0.138 | 12.0, 11.6 | 0.238 | 0.147 | 0.123 (2) | 0.383 (28) | 0.343 (27) | 0.372 (26) | 0.327 (26) | 0.466 (28) | 0.290 (25) |
| 0.6 | 0.265 | 25.2, 25.0 | 0.174 | 0.108 | 0.098 (6) | 0.274 (29) | 0.284 (32) | 0.325 (34) | 0.257 (27) | 0.491 (35) | 0.244 (29) |
| 1 (§12.23) | 0.500 | 67.2, 68.5 | 0.102 | 0.041 | 0.064 (22) | 0.174 (34) | 0.213 (36) | 0.262 (35) | 0.153 (34) | 0.583 (36) | 0.279 (36) |

The control-function spline is closer than P in 130 of the 144 samples of the four levels, and its median is 0.52 to 0.62 of that of P at each of them. Against the sieve, the penalized sieve, kernel IV and RKHS minimax P is closer in 103, 99, 109 and 98 of 144, where 70% (101) had been expected for each (W1), and at the weakest level its median (0.505) is above those of the sieve, the penalized sieve, kernel IV and translog 2SLS (0.466 to 0.503). The error of P falls as the instruments strengthen, from 0.505 to 0.174, but the ratio of the best nonparametric median to that of P does not rise (0.621 at π = 0.15, 0.562 at π = 0.6; W4): the expectation that weak instruments would hurt the nonparametric estimates more than a parametric form is not borne out against the control function.

**Why** (`summary.md`, sections 8 and 9). Two things are at work. The first is the estimate itself: the oracle, the true form with estimated constants, has a median of 0.321, 0.193, 0.147 and 0.108 at the four levels, close to or above the spline's 0.314, 0.197, 0.123 and 0.098, so with these instruments the moment conditions do not determine even the constants of the right form more accurately than the control function determines the function. The second is the selection. The true form is among P's candidates in all 144 samples and is selected in none at π = 0.15, 0.25 and 0.4 and in 5 of 36 at π = 0.6 (15 of 36 in the cell of §12.23). The library and the templates without the searches (LT) select it in 6, 7, 11 and 16 of 36, and their median error (0.482, 0.357, 0.227 and 0.172) is close to that of P. The smallest error among P's candidates has a median of 0.224, 0.155, 0.113 and 0.086, below the spline at every level: a candidate closer than the spline is there, and the criterion does not find it.

**Derivatives and elasticities** (`summary.md`, sections 3 and 5). The median derivative error of P is 0.608, 0.401, 0.364 and 0.305 at the four levels and that of the control-function spline 0.457, 0.299, 0.180 and 0.158 (W2 expected P below half of the best baseline). The elasticity error over the interior points is the one measure on which P is ahead at three levels: 0.149, 0.150 and 0.146 at π = 0.25, 0.4 and 0.6, against 0.363, 0.163 and 0.158 for the spline and more for every other baseline; at π = 0.15 the spline has 0.460 and P 0.653 (W3). The margin at π = 0.4 and 0.6 is small, and P is closer than the spline on this error in 13 of 36 samples at each of the two.

**Off the lists.** On the laws of group B the median of P is 0.818, 0.581, 0.354 and 0.284 at the four levels and that of the spline 0.468, 0.317, 0.214 and 0.239; outside the class, 0.339, 0.310, 0.265 and 0.245 against 0.275, 0.165, 0.121 and 0.104. In the two groups together P is closer than the spline in 14, 8, 2 and 11 of 72 samples; W6 expected at least half at the weakest level, on the reasoning that the spline would lose more than P as the instruments weaken, and it does not.

**The verdict** (`summary.md`, section 10; W5). P is positive in 3 of the 432 samples, all three on listed laws at π = 0.6 and all three within 0.2 of the law; at the three weaker levels it is never positive. In the cell of §12.23 it is positive in 53 of 108. The verdict is therefore not wrong under weak instruments but silent: of the 75 samples in which P is within 0.2 of the law, 72 carry no positive verdict.

**Failures and things a reader should know** (`summary.md`, sections 11 and 12). No run record has an error and no analysis record an exception; no estimator raised. The second pass of the job found no sample to run. The median cost of P is 262 to 304 worker-seconds per sample. The variance of $\log x_j$ falls with π, so the regressors have a narrower range at the weaker levels and the levels differ in more than the first stage; the errors are relative to the standard deviation of the law on each sample.

**What this shows.** With two regressors, 1,000 observations and a first-stage $F$ of about 25 or less, the control-function spline is the better estimate of the function, on the lists and off them, and the expected advantage of a parametric form under weak instruments does not appear: the true form is among the candidates and is not selected, and with its constants estimated it is no closer than the spline. P remains closer than the sieve, kernel and minimax IV estimates in about seven samples of ten on listed laws, and its elasticities have the lowest median error except at the weakest level. Its report gives almost no positive verdict, so it does not mislead; it also says nothing. The procedure needs strong instruments.

Records: `experiments/phase27/runs.jsonl`, `analysis.jsonl`, `search_cache/`, [`draws_check.md`](experiments/phase27/draws_check.md), `summary.md`, `expectations.md` and the figures of `--part figures` in `experiments/phase27/figures/`, which the repository does not hold; the trial runs in `experiments/phase27/trial/`. The table of the paper (`paper/tables/curve_pi.tex`) is written from these records and those of §12.23 by `experiments/phase26_tables.py`. `runs.jsonl` and `analysis.jsonl` have one line per sample, 432 each, and `search_cache/` 432 files; the records are in commit `114835f`. The run took 11.2 h of wall time with 4 workers (44.6 worker-hours in the run records, 30.6 of them in the searches) and the analysis 8 minutes (REPLICATION.md §3.3). The paper reports this evaluation in its Sections 5.6 and 6.4 (Table 6, Figure 3) and in Section S5 of its supplement.

### 12.25 Engel curves with two regressors, specified before the run (Phase 28)

The Engel curves of §12.5, §12.9 and §12.19 are functions of one regressor, log total expenditure. With household size as a second regressor the same survey gives two quantities that a curve in total expenditure confounds: the expenditure elasticity at fixed household size, and the effect of household size on the budget share at fixed per-capita expenditure, the object of Deaton and Paxson (1998, *Journal of Political Economy*). This application runs the procedure P of §12.23 on them. Unlike the applications before it, it was specified before its run: the specification is the docstring of `experiments/phase28_enigh2.py`, committed with `src/symiv/baselines/multi_exog.py`, its tests and two smoke tests before the run on the whole sample (commit `5421435`, 2026-12-13 11:35:10; the run log starts at 11:36:36), and it says that anything else is to be marked as not fixed in advance. The smoke tests, on 3,000 households for food at home, tested the code; their records (`experiments/phase28/smoke/`, `smoke2/`) are not read by the analysis.

**The design.** The 32,007 households of the ENIGH 2022 sample of §12.9, unweighted, and its eight budget shares. The share $w$ is a function of $x_0$, per-capita quarterly monetary expenditure in tens of thousands of pesos (median 0.93; endogenous), and of $x_1$, household size (2 to 12; exogenous). The unit of $x_0$ changes no elasticity but changes what the bound $|c| \le 10$ on the constants means: in the first smoke test, with $x_0$ in hundreds of pesos, 26 of the 75 refitted candidates ended with a constant at the bound, and in the second, in tens of thousands of pesos, the scale of the regressors of the simulations, 8 of 79. The instruments are the logs of per-capita wages and salaries and of household size, whose values enter the basis as dummies ($K = 36$ on all households, 31 on each half); household size is its own instrument (the residual of its log on the instruments has a standard deviation of about $10^{-14}$), and the first-stage $R^2$ of log per-capita expenditure is 0.48. Every moment variance, of P and of the hold-out, is clustered by the 9,003 primary sampling units. P is the procedure of §12.23 at $d = 2$ with one change: its first step keeps the residual spline of $x_0$ only (`symiv.baselines.multi_exog`), since a spline in the residual of household size would be built on rounding noise, and for the same reason the reduced-form check is recorded and not used. P's report is computed on all households; on each half P is run up to its selection. The arms T, LT and ST are selected among P's refitted candidates; O and the oracle are not computed. The baselines are those of §12.23 at $d = 2$: the tensor sieve, the penalized sieve, kernel IV, RKHS minimax, the control-function spline, and two 2SLS forms, the Working–Leser form with a shift in log household size, $w = a + b \log x_0 + c \log x_1$, and the translog. The quantities are the share, the expenditure elasticity $1 + (\partial w/\partial \log x_0)/w$ and the household-size effect $\partial w/\partial \log x_1$, at the median household ($x_0 = 0.9268$, four members) and averaged over the 28,458 households whose two regressors are both between their 5th and 95th percentiles; their range over the forms that the report does not reject, with a count of the distinct functions among them (forms whose fits are within 0.01 standard deviations of the share are one function); and a hold-out in which the sampling units are split at random into two halves (16,087 and 15,920 households) and each estimator fitted on one half is tested on the other by the Anderson–Rubin statistic of its moment conditions. 24 run units (the eight shares on all households and on each half), 72 searches, 16 analysis units and 97 derived seeds, all distinct.

**The selections on all households** (`summary.md`, sections 1, 2 and 4). S is the statistic of the report against its 5% critical value, 51.0; "not rejected" counts the forms that their S tests do not reject, with the distinct functions in parentheses. The elasticity and $\partial w/\partial \log x_1$ are at the median household, for P's selection, then in brackets over the forms not rejected, then over the seven other estimators (the five nonparametric baselines and the two 2SLS forms). The hold-out gives the statistic of P's selection fitted on one half and tested on the other, in both directions, against 45.0, in bold when above it.

| Share | Selected formula (source) | S | Verdict | Not rejected | Elasticity: P [set]; others | $\partial w/\partial \log x_1$: P [set]; others | Hold-out |
|---|---|---|---|---|---|---|---|
| food at home | `Max(0.4762, x1**(-0.3953))/(x0 + x1**(-0.2072))` (c3) | 32.0 | discordant | 38 (18) | 0.447 [0.394, 0.462]; 0.372 to 0.564 | −0.1043 [−0.1105, −0.0932]; −0.1580 to −0.0635 | 33.1, **45.5** |
| food away from home | `0.1385*x0/Max(2.766, x0 + log(x1))` (c2) | 49.8 | concordant | 37 (11) | 2.000 [1.940, 2.000]; 1.719 to 1.923 | 0.0000 [0.0000]; −0.0065 to 0.0025 | **48.4**, 39.3 |
| clothing | `0.05304 - 0.09136/(x1 + x1**x0)` (c2) | 58.4 | rejected | 3 (1) | 1.178 [1.173, 1.180]; 0.825 to 1.503 | 0.0116 [0.0112, 0.0116]; −0.1421 to 0.0273 | **52.7**, 43.3 |
| energy | `0.05557/Max(x0, log(x1))**0.3735` (c2) | 68.7 | rejected | 0 | 1.000; 0.861 to 0.975 | −0.0133; −0.0158 to −0.0010 | **48.8**, **61.0** |
| public transport | `0.4312/(x0**x0*x1 + 4.939)` (c1) | 100.3 | rejected | 0 | 0.632; 0.191 to 1.587 | −0.0214; −0.0269 to 0.0668 | **49.2**, **67.4** |
| vehicle fuel | `0.1251*exp(-7.091/(x0*x1*(x1 + 1.314)**x0))` (c3) | 88.8 | rejected | 0 | 2.036; 1.460 to 2.240 | 0.0575; 0.0172 to 0.0979 | **94.8**, **78.5** |
| communications | `0.1133/Max(exp(Max(0.6168, 1/(x0*x1**0.4338))), log(x0*x1))` (c2) | 78.2 | rejected | 0 | 1.000; 1.019 to 1.299 | 0.0000; −0.0010 to 0.0081 | **108.7**, **75.5** |
| leisure | `0.0008016*x1 + 0.0449 - 0.04734*exp(-0.3416*x0)` (lib) | 55.6 | rejected | 1 (1) | 1.802 [1.937]; 1.726 to 2.153 | 0.0032 [0.0032]; −0.0054 to 0.0049 | 44.2, **69.0** |

c1 to c3 are the three searches and lib the library. Every template is rejected for every share, with S from 52.5 (the translog, for food away from home) to 1,416.6 (the linear form, for food at home); these statistics are in the run records (`sets.P.checks`), not in the summary.

**Food at home.** The selection, $w = \max(0.476, x_1^{-0.395})/(x_0 + x_1^{-0.207})$, passes its S test and is discordant because one of its constants is not determined: the Anderson–Rubin intervals of the two exponents are bounded, $[-0.452, -0.346]$ for that of household size in the numerator and $[-0.320, -0.114]$ in the denominator, while that of the floor, $[-10, 0.545]$, reaches the bound; the floor binds only in households of seven or more, and a floor below the smallest value of $x_1^{-0.395}$ in the sample never binds. Of the 78 refitted candidates (77 with a finite score), 38 forms are not rejected, 18 distinct functions, the farthest 0.085 standard deviations of the selected function from it. The Working–Leser form with a shift in log household size has S = 89.0 and the translog 77.4. At the median household P's share is 0.345 and its household-size effect −0.104: at fixed per-capita expenditure, larger households spend a smaller share of their budget on food at home, about 2.3 points less with a fifth member. Over the forms not rejected the share there is 0.344 to 0.355, the elasticity 0.394 to 0.462 and the effect −0.1105 to −0.0932. Averaged over the interior, P's elasticity is 0.451 and its effect −0.1051; the elasticity is 0.426 to 0.440 for the arm LT, the two sieves, RKHS minimax and the control-function spline, 0.600 for kernel IV and 0.48 for the two 2SLS forms (section 3). On each half P selects the same form, $1/(x_1^{a}(x_0 + x_1^{b}))$ with $(a, b)$ equal to $(0.4123, -0.2451)$ and $(0.386, -0.1915)$, which on all households is one of the 38 forms not rejected (S = 38.0, 0.012 standard deviations from the selection). Tested on the other half, P's selection passes in one direction and fails narrowly in the other, while the two sieves, kernel IV, RKHS minimax, the control-function spline and both 2SLS forms fail in both.

**Food away from home.** The selection, $w = 0.1385\,x_0/\max(2.766, x_0 + \log x_1)$, is concordant, with both Anderson–Rubin intervals bounded ($[0.135, 0.142]$ and $[2.66, 2.87]$). Below its kink, where the median household is, the share is proportional to $x_0$: the elasticity is exactly 2 and household size has no effect, and none of the 37 forms not rejected has a household-size effect at the median household. There the forms not rejected put the elasticity at 1.940 to 2.000, which excludes the seven other estimators (1.719 to 1.923); averaged over the interior, P's elasticity, 1.883, is within the range of the others, 1.875 to 1.960. On the hold-out P's selection fails in one direction (48.4) and passes in the other, while RKHS minimax (38.1 and 36.7) and the control-function spline (41.0 and 34.0) pass in both. The first half selects the form selected on all households, the second half another.

**The other six shares.** P's selection fails its own S test, and for energy, public transport, vehicle fuel and communications no candidate is not rejected, so their entries in the table are rejected point estimates; for energy and communications a `max` has its flat branch at the median household, where the elasticity is then exactly 1. The hold-out rejects P's selection in both directions for exactly those four shares, and in one direction for the other four. For public transport both sieves pass the hold-out in both directions (42.2 and 43.0; 42.0 and 34.6), so a function of the two regressors exists that the candidates miss; for energy, vehicle fuel, communications and leisure every estimator fails it in at least one direction.

**Away from the median household** (not fixed in advance: `experiments/phase28_figure.py`, drawn after the records were read; `paper/figures/enigh2_food.pdf`, with what is drawn in `experiments/phase28/figure.json`). The figure draws, for food at home and for households of two, four and six members, the elasticity and the household-size effect over per-capita expenditure between its 5th and 95th percentiles, for the selected formula, the 18 distinct functions among the forms not rejected and the Working–Leser form. In households of four the forms put the elasticity at 0.68 to 1.00 at the 5th percentile of per-capita expenditure, −0.08 to 0.24 at the 95th, and 0.39 to 0.46 at the median; the household-size effect runs from −15.7 to 0.0 points at the 5th percentile to −10.2 to −4.2 at the 95th, while the Working–Leser form makes it constant at −9.2. The spread over the forms is widest for couples at low expenditure (an effect of −23.7 to +1.2 points) and for households of six at high expenditure (an elasticity of −0.52 to 0.24).

**Failures and things a reader should know** (`summary.md`, sections 1, 5 and 6). No run and no analysis failed (0 of 24 run records with an error, 0 of 16 analysis records with an exception), and no estimator or identification report raised. Twelve of the 38 forms not rejected for food at home, and 17 of the 37 for food away from home, have a constant at the bound $|c| = 10$ at their S minimizer, so the ranges over the forms not rejected are ranges over constants within the bound. A range over the forms not rejected covers only the candidates that the sources proposed, each at one value of its constants; it is not a confidence interval. The reduced-form check is recorded only. The first smoke test was made by an earlier version of the script (per-capita expenditure in hundreds of pesos; its records have no `theta`); the committed script makes the second.

**What this shows.** Where the data determine a form, the procedure finds one, and the two quantities agree across the forms that the data do not reject: for food at home, 18 distinct functions put the elasticity at the median household between 0.39 and 0.46 and the effect of household size between −11.0 and −9.3 points, inside the ranges of the nonparametric estimators and narrower than them, while every textbook form, the Working–Leser form with a shift in household size among them, is rejected. Where the forms that pass are too alike, as for food away from home, their range is narrower than the disagreement among the estimators and excludes all of them. For six of the eight shares the procedure returns no form; for public transport the sieves show that a function exists that the candidates miss.

Records: `experiments/phase28/runs.jsonl` (one line per share and sample, 24), `analysis.jsonl` (16: eight on all households and eight hold-outs), `search_cache/` (the fronts of the 72 searches, 24 files), [`summary.md`](experiments/phase28/summary.md), `figure.json` and `enigh2_food.png` (the figure, not fixed in advance); the smoke tests in `experiments/phase28/smoke/` and `smoke2/`. Records and summary in commit `a61ab72`, the figure in `8087699`. The 24 runs took 14.4 h of wall time with one worker on a machine that ran the evaluation of §12.23 with four workers at the same time (11:36:36 on 13 December to 01:58:50 on 14 December; the run times in section 5 of the summary sum to 51,719 s, of which the eight identification reports on all households take 32,122 s), and the analysis 9 minutes. The paper reports this application in a subsection of its applications and in a subsection of its supplement, with tables written from the records by `experiments/phase28_tables.py` and the figure by `experiments/phase28_figure.py`.

### 12.26 Every candidate with its error, and an exploration of selection rules (Phase 29)

This section is not an evaluation and was not specified in advance. It uses the samples of §12.23 and §12.24 after their results had been read, so nothing in it is evidence for the rule it arrives at; §12.27 and §12.28 are the tests of that rule.

**Why.** §12.23 and §12.24 leave two failures. On listed laws the true form is among the candidates of P and is often not selected (in 15 of 36 samples at $d = 2$ and $n = 1000$, and in 5 of 144 with weak instruments). Outside the formula class the verdict is positive for formulas far from the law (45 of 157 positive verdicts within 0.2). The run records of the two evaluations keep every refitted candidate with its $J$ and its criterion value, but the error against the law of the selected one only, so they cannot say which candidate another rule would have selected and how far it is from the law.

**The candidate records** (`experiments/phase29_candidates.py --part records`; `experiments/phase29/candidates.jsonl.gz`). For each of the 2,376 samples of the two evaluations the script draws the sample again from its seed, fits the control-function first step and the sieve as the analysis did, and writes one line with every candidate of P: the formula as proposed and at its refitted constants, its source, nodes, constants, $J$ and criterion value from the run record, whether it has the true form, its function, derivative and elasticity errors against the law, and its distance from the first-step fit and from the sieve (the root mean square of the difference over the sample, in standard deviations of that fit). No candidate is refitted and no search is run. Four checks are recorded with each line and hold in all 2,376: the seed text of the regenerated sample is that of the run record; the candidate that the criterion selects among the recorded scores is the recorded selection; its function error equals that of the analysis record to $10^{-9}$; and so does the error of the first step. An independent recomputation on 12 samples spread over the two designs (`--part verify`, `verify.jsonl`) refits every candidate from the saved search fronts and finds the candidates and the selection of the run records in all 12.

**The exploration** (`experiments/phase29_rules.py`, which prints its tables and writes no file). Let $\delta$ be the distance of a candidate from the first step. The script adds $\lambda \ln(n)\,\delta^2$ to the criterion $J + p \ln n + 0.5\,\text{nodes}\,\ln(9 + d)$, gives a positive verdict when the $J$ test of the selected formula does not reject at 5% and $\delta \le 0.1$, and reports the formula where the verdict is positive and the spline elsewhere. On the 972 homoskedastic samples of §12.23 with $n$ = 500, 1,000 and 2,000, and on the 432 samples of §12.24:

| | $\lambda = 25$ | $\lambda = 50$ |
|---|---|---|
| Positive verdicts, and those within 0.2 of the law (972 samples) | 250, 240 | 274, 264 |
| – on laws of the formula class (648 samples) | 226, 223 | 248, 245 |
| – outside the class with one regressor (108 samples) | 24, 17 | 26, 19 |
| – outside the class with two or three regressors (216 samples) | 0 | 0 |
| New selection closer / farther than the original (972 samples; a difference below $10^{-6}$ is a tie) | 187 / 21 | 280 / 34 |
| True form selected on laws of the class, new / original (648 samples) | 270 / 233 | 275 / 233 |
| Median error of the new selection (original: 0.164) | 0.142 | 0.135 |
| Weak instruments (432 samples): positive verdicts, and those within 0.2 | 37, 30 | 55, 46 |
| Weak instruments: new selection closer / farther than the original | 206 / 25 | 255 / 32 |

With $\lambda = 50$ and the listed laws with two or three regressors, the verdict is positive in 74 of 216 samples and the formula is closer than the spline in 61 of them. The rule with $\lambda = 50$ and the threshold 0.1 is the one that §12.27 fixes and tests; `experiments/phase30/exploratory.md` has its tables on these samples as the code of §12.27 computes them (there a difference above $10^{-9}$ counts, which gives 314 closer and 34 farther).

**What the exploration already shows against the rule.** Outside the class with one regressor a quarter of the positive verdicts are farther than 0.2 from the law (7 of 26). With the weakest instruments the verdict is unreliable: at first-stage $R^2$ of 0.022 and 0.059 it is positive in 5 and 11 of 108 samples each and within 0.2 in 0 and 7 of them, while at 0.138 and 0.265 all 39 positive verdicts are within 0.2; the design of §12.27 has the two stronger levels only. On laws of the class on no list with three regressors the rule selects the true form less often than the original criterion (48 of 108 samples against 54). The by-level counts are computed from the candidate records with `symiv.selection2`; `phase29_rules.py` prints the pooled ones.

Records: `experiments/phase29/candidates.jsonl.gz` (2,376 lines, 33 MB; the plain file, 104 MB, is not in the repository, and `gzip -dk` restores it where a script wants it), `verify.jsonl` (12 lines) and `reports.jsonl` (one line, a test of the optional part `--part S`, which was not run); in commit `219623e`, with the correction of the tie counts in `0bfb8a3`. The records took 1.7 h with 3 workers. The paper describes this exploration in one paragraph of its Section 7.1 and reports none of its numbers as evidence.

### 12.27 The distance rule on new samples (Phase 30)

This evaluation tests the rule that §12.26 arrived at on samples that no earlier run drew. Its specification is the docstring of `experiments/phase30.py`, committed with the rule as code (`src/symiv/selection2.py`), the exploration (`experiments/phase30/exploratory.md`), the trial and the job files before any sample of the design was drawn (commit `299b481`, 2026-12-15 22:28:48; the job started at 22:29:01). Trial runs on seed index 1,990,530 are in `experiments/phase30/trial/` (11 samples); the analysis does not read them.

**The rule** (the names of the records in parentheses). For a candidate with $J$ statistic $J$, $p$ constants and a tree of that many nodes, in a sample of $n$ observations, $d$ regressors and $K$ moments, let $\delta$ be the root mean square over the sample of the difference between the fitted formula and the fit of the control-function spline that is P's first step, divided by the standard deviation of that fit.
- *Selection* (S2): the candidate that minimizes $J + p \ln n + 0.5\,\text{nodes}\,\ln(9 + d) + 50 \ln(n)\,\delta^2$, the criterion of P with one more term.
- *Verdict* (V2): positive when $J$ of the selected formula is at most the 0.95 quantile of $\chi^2(K - p)$ and $\delta \le 0.1$. It does not use the identification report of P or its screened set.
- *Reported estimate* (R2): the selected formula where the verdict is positive, the control-function spline elsewhere.

The rule needs no computation beyond that of P: the first step and the refitted candidates are P's.

**The design.** The procedure P, the arms T, LT, ST and the oracle and the baselines of §12.23, run by the code of `experiments/phase26.py`: `phase30.py` replaces at start-up only the functions that say which samples exist and how they are drawn, as the script of §12.24 does, and then computes for every sample the candidate records of §12.26. The 27 laws of §12.23, nine for each $d$: three listed (group A), three of the formula class on no list (group B), three outside the class (group C). Main cells: $d$ = 1, 2, 3 by $n$ = 500, 1,000, 2,000, homoskedastic, eight seed indices: 648 samples. Weak cells: $d = 2$, $n = 1000$, first-stage coefficient π = 0.4 and 0.6 (first-stage $R^2$ of 0.138 and 0.265): 144 samples. In all 792 samples and 2,376 searches. The seed indices are 12 to 19 (§12.23 and §12.24 used 0 to 11) under a seed tag that no earlier run used. There is no heteroskedastic cell (§12.28 has one), no cell at $n$ = 250 or 4,000, no level π = 0.15 or 0.25, and the arm O is not run.

**The draws** (`--part check`, [`draws_check.md`](experiments/phase30/draws_check.md), the first step of the job). The 1,606 hashed seeds of the design and the trial are distinct from one another and from the 4,798 of the design and trial units of §12.23 and §12.24, and so are the derived seeds (3,212 and 15,491); no two of the 1,584 samples and fresh samples share their regressors, instruments, first-stage shocks or errors, and none shares one with the 4,752 samples and fresh samples of the two earlier evaluations, regenerated for the comparison. The largest absolute correlation between the first instruments of two samples is 0.187, 0.163 and 0.093 at $n$ = 500, 1,000 and 2,000, and between their errors 0.217, 0.144 and 0.100 (bounds $6/\sqrt{n}$ = 0.268, 0.190 and 0.134). The mean first-stage $R^2$ is 0.1376 at π = 0.4, 0.2617 at π = 0.6 and 0.5002 in the main cells.

**The expectations**, each a boolean function of the candidate records, scored by `--part analysis` (`expectations.md`). "Within 0.2": the function error of the selected formula, in the sample, at most 0.2. "Closer" and "farther": by more than $10^{-9}$. "The spline": the control-function spline.

| | Expectation (shortened; the docstring has the exact text) | Outcome |
|---|---|---|
| C1 | Main cells: of the samples with a positive verdict, at least 90% within 0.2; of those in groups A and B, at least 95% | **Met.** 168 of 171 (98%); 157 of 158 (99%). By group: 114 of 114, 43 of 44 and 11 of 13 |
| C2 | Group C, $d \ge 2$ (144 samples): the verdict positive in at most 5% | **Met.** 0 of 144 |
| C3 | Group A, $d \ge 2$, verdict positive: the formula closer than the spline in at least 70%, and its median error at most 0.6 of that of the spline in the same samples | **Met.** 39 of 54 (72%); 0.037 against 0.064 (0.6 × 0.064 = 0.038) |
| C4 | Group A: the verdict positive in at least 25% of the samples at $d \ge 2$ and in at least 75% at $d = 1$ | **Met.** 54 of 144 (38%); 60 of 72 (83%) |
| C5 | Main cells: the new selection closer than the original one in at least twice as many samples as it is farther; in group A at $d \ge 2$ its median error lower | **Met.** Closer in 191 and farther in 34 of 648; 0.090 against 0.101 |
| C6 | Weak cells: the median error of the new selection lower than that of the original one in group A and in group B at each π; at least 90% of the positive verdicts within 0.2 | **Met.** π = 0.4: 0.141 against 0.195 (A) and 0.231 against 0.386 (B); π = 0.6: 0.130 against 0.150 and 0.178 against 0.263; 23 of 23 |
| C7 | Main cells: the reported estimate no farther than the spline in at least 85% of the samples | **Met.** 578 of 648 (89%) |

All seven were met. Two were met by a small margin: the first part of C3 (39 of 54 where 38 were needed) and its second part (0.037 against a bar of 0.038).

**Main cells by group and number of regressors** (`summary.md`, "Main cells, by group and d"; 72 samples per row). "Form": the samples in which the true form is selected, by the new selection and by the original one. Median function errors in the sample.

| Group, $d$ | Verdict positive | within 0.2 | Form: new / original | New selection | Original | Spline | Reported estimate | Oracle | New closer / farther than original | Estimate closer / farther than spline |
|---|---|---|---|---|---|---|---|---|---|---|
| A, 1 | 60 | 60 | 67 / 54 | 0.023 | 0.029 | 0.027 | 0.023 | 0.023 | 22 / 1 | 38 / 22 |
| A, 2 | 34 | 34 | 28 / 24 | 0.091 | 0.099 | 0.067 | 0.067 | 0.046 | 19 / 3 | 21 / 13 |
| A, 3 | 20 | 20 | 44 / 37 | 0.089 | 0.115 | 0.082 | 0.081 | 0.054 | 15 / 1 | 18 / 2 |
| B, 1 | 18 | 17 | 11 / 18 | 0.135 | 0.169 | 0.127 | 0.128 | 0.126 | 38 / 5 | 7 / 11 |
| B, 2 | 23 | 23 | 3 / 3 | 0.152 | 0.163 | 0.228 | 0.228 | 0.057 | 27 / 12 | 14 / 9 |
| B, 3 | 3 | 3 | 25 / 31 | 0.109 | 0.098 | 0.224 | 0.224 | 0.060 | 12 / 12 | 1 / 2 |
| C, 1 | 13 | 11 | – | 0.298 | 0.314 | 0.130 | 0.130 | – | 22 / 0 | 2 / 11 |
| C, 2 | 0 | – | – | 0.207 | 0.212 | 0.078 | 0.078 | – | 17 / 0 | 0 / 0 |
| C, 3 | 0 | – | – | 0.296 | 0.300 | 0.107 | 0.107 | – | 19 / 0 | 0 / 0 |
| All (648) | 171 | 168 | 178 / 167 | 0.142 | 0.164 | 0.101 | 0.105 | 0.051 | 191 / 34 | 101 / 70 |

**The verdict.** It is positive in 171 of the 648 samples of the main cells (26%), and in 168 of them the selected formula is within 0.2 of the law; the verdict of P in §12.23 had 469 of 609 (77%). The three errors are all at $d = 1$ and $n = 500$ (24 of 27 there; 144 of 144 at every other $d$ and $n$), one on a law of group B and two outside the class. Outside the class the verdict is never positive with two or three regressors and is positive in 13 of 72 samples with one. In the weak cells it is positive in 23 of 144 samples (11 at π = 0.4 and 12 at π = 0.6), all within 0.2, and never outside the class.

**What a positive verdict is worth** (`summary.md`, "Where V2 is positive"). Medians over the samples with a positive verdict, for the formula and for the spline:

| Samples | Positive | Formula closer | Function: formula, spline | Derivative | Elasticity |
|---|---|---|---|---|---|
| A, $d = 1$ | 60 | 38 | 0.022, 0.026 | 0.014, 0.049 | 0.017, 0.070 |
| A, $d \ge 2$ | 54 | 39 | 0.037, 0.064 | 0.036, 0.135 | 0.013, 0.138 |
| B, $d = 1$ | 18 | 7 | 0.084, 0.062 | 0.201, 0.201 | 0.506, 0.523 |
| B, $d \ge 2$ | 26 | 15 | 0.064, 0.068 | 0.076, 0.087 | 0.055, 0.047 |
| C, $d = 1$ | 13 | 2 | 0.105, 0.065 | 0.373, 0.251 | 0.620, 0.419 |
| All main cells | 171 | 101 | 0.046, 0.058 | 0.050, 0.104 | 0.029, 0.090 |
| All weak cells | 23 | 18 | 0.064, 0.080 | 0.062, 0.111 | 0.025, 0.084 |

On listed laws the formula with a positive verdict is closer than the spline, moderately in the function and by far in derivatives and elasticities. For laws of the class on no list the two are level in every measure, and outside the class with one regressor the spline is closer in 11 of 13 samples. A positive verdict therefore says that the formula describes the function about as well as the spline does; that it improves on the spline holds on listed laws.

**The selection.** The new selection is closer to the law than the original one in 191 of the 648 samples of the main cells and farther in 34, and the two select the same candidate in 338 of the 792 samples. On listed laws it returns the form of the law in 139 of 216 samples against 115, and its median error is lower at each $d$. In the weak cells it is closer in 90 of 144 samples and farther in 2, and on listed laws it returns the form of the law in 14 of 48 samples against 5. On laws of the class on no list the picture is mixed: the new selection is closer in 77 samples and farther in 29, but it returns the form of the law in 39 of 216 samples against 52, and with three regressors, where the searches of P recover two random laws (§12.23), its median error is higher (0.109 against 0.098): the distance term draws the selection toward a spline that is far from those laws (median error 0.224).

**The reported estimate.** The formula where the verdict is positive and the spline elsewhere is no farther from the law than the spline in 578 of 648 samples: closer in 101, farther in 70 and the spline itself in the other 477. Its median error over the main cells is 0.105, against 0.101 for the spline alone, 0.142 for the new selection in every sample and 0.164 for the original one. As an estimate of the function it is level with the spline.

**What the test does not cover.**
- *The verdict is positive in a minority of samples.* On listed laws with two and three regressors it is positive in 34 and 20 of 72 samples, and the true form is selected in 72 of those 144; for laws of the class on no list with three regressors it is positive in 3 of 72.
- *The control-function condition.* The distance is from an estimate that is consistent only if the confounding is a function of the first-stage shocks, and the new samples have no cell where that fails. On the 324 heteroskedastic samples of §12.23, which are not new and carry no expectation (the rule of `symiv.selection2` applied to their records of §12.26), the verdict is positive in 22 of 108 samples on listed laws, all within 0.2, and in none of the 216 others; but the new selection is farther from the law than the original one in 63 samples and closer in 34 on laws of the class, and for laws of the class on no list its median error is 0.162 against 0.121 at $d \ge 2$ and 0.520 against 0.312 at $d = 1$. On those used samples the distance term pulls the selection toward a biased first step, and the original criterion, which uses the moment conditions alone, selects better. §12.28 tests the rule on new samples of that cell: the verdict is as on the used samples, and the loss of the selection does not recur.
- *Weaker instruments.* The weak cells have a first-stage $R^2$ of 0.138 and 0.265. At 0.022 and 0.059, on the samples of §12.24 (not new; §12.26), the verdict of the rule is positive in 16 of 216 samples and within 0.2 in 7.
- *One regressor outside the class.* The verdict is positive in 13 of 72 samples, 11 within 0.2, and the spline is closer than the formula in 11 of the 13. The evaluations with one regressor (§12.13 to §12.17, §12.22) are the larger record for this case, and the rule was not run on them.
- *Scope.* Three sample sizes, three laws per group and $d$, two levels of instrument strength and normal errors. The constants 50 and 0.1 were chosen on simulated samples of the same design and are not derived; nothing here says how they behave on data. The applications (§12.19, §12.25) were specified and run with P; the rule was applied to the candidates of §12.25 after the fact only (§12.29), and to no other application.

**Failures and things a reader should know** (`summary.md`, "Records"). No run record has an error, no analysis record an exception and no candidate record an error (0 of 792 each), and the checks of §12.26 hold in all 792 candidate records. Every sample has a selection under the rule. The run made one pass. The expectations are scored on the function error in the sample.

Records: `experiments/phase30/runs.jsonl`, `analysis.jsonl` and `candidates.jsonl` (one line per sample, 792 each), `search_cache/` (the fronts of the searches, 792 files), [`draws_check.md`](experiments/phase30/draws_check.md), [`summary.md`](experiments/phase30/summary.md), [`expectations.md`](experiments/phase30/expectations.md) and `exploratory.md` (the rule on the samples it was chosen on; not evidence); the trial in `experiments/phase30/trial/`. The records are in commit `448c1dc`. The run took 21.8 h of wall time with 3 workers (62.7 worker-hours in the run records, 38.8 of them in the searches; 1.2 in the analysis records and 1.4 in the candidate records; REPLICATION.md §3.3). The paper reports this evaluation in its Sections 7.1 and 7.2 (Tables 7 and 8, set by hand from `expectations.md` and `summary.md`).

### 12.28 The distance rule where the control-function condition fails (Phase 31)

This evaluation tests the rule of §12.27, with its code and its constants unchanged (`src/symiv/selection2.py`), on new samples of a cell that §12.27 does not have. Its specification is the docstring of `experiments/phase31.py`, committed with the background tables (`experiments/phase31/exploratory.md`), the trial and the job files before any sample of the design was drawn (commit `7da503e`, 2026-12-17 13:59:20; the job started at 13:59:30). Trial runs on seed index 1,990,531 are in `experiments/phase31/trial/` (6 samples); the analysis does not read them.

**Why this cell.** In the heteroskedastic cell of §12.23 the error is $u \exp(0.5\,\bar z - 0.25)$, with $\bar z$ the standardised sum of the instruments. $E[u \mid Z] = 0$ holds, so the moment conditions of P are valid, but the confounding is not a function of the first-stage shocks alone, so the control-function spline is not consistent for the law. The rule pulls the selection toward that spline and its verdict requires the formula to be within 0.1 of it. In §12.23 the formula that P selects was closer to the law than the spline in this cell on listed laws (90 of 108 samples).

**Background, not evidence** ([`exploratory.md`](experiments/phase31/exploratory.md), written by `--part exploratory` from the candidate records of §12.26). The rule was not chosen on the 324 heteroskedastic samples of §12.23, but they had been read before the expectations were written, and the thresholds were set with them in view. On them the verdict of the rule is positive in 22 of 108 samples on listed laws and in none of the 216 others, every positive within 0.2 of the law; the selection of the rule is closer to the law than the original selection in 34 samples of laws of the class and farther in 63; and on listed laws the original selection is closer than the spline in 90 of 108.

**The design.** The procedure P, the arms T, LT, ST and the oracle and the baselines of §12.23, run by the code of `experiments/phase26.py` through the loop of `experiments/phase30.py`: `phase31.py` imports `phase30.py` and replaces at start-up only the functions that say which samples exist and how they are drawn, and edits none of the earlier scripts. The 27 laws of §12.23, nine for each $d$ (three in each of groups A, B and C). One cell: heteroskedastic (`het = 0.5`), $n = 1000$, first-stage coefficient 1, $d$ = 1, 2, 3, eight seed indices: 216 samples, 72 in each group, and 648 searches. The seed indices are 20 to 27 (§12.23 and §12.24 used 0 to 11, §12.27 used 12 to 19) under a seed tag that no earlier run used. There is no other sample size, no weaker instrument, and the arm O is not run.

**The draws** (`--part check`, [`draws_check.md`](experiments/phase31/draws_check.md), the first step of the job). The 444 hashed seeds of the design and the trial are distinct from one another and from the 6,404 of the design and trial units of §12.23, §12.24 and §12.27, and so are the derived seeds (888 and 18,703); no two of the 432 samples and fresh samples share their regressors, instruments, first-stage shocks or errors, and none shares one with the 6,336 samples and fresh samples of the three earlier evaluations, regenerated for the comparison. The largest absolute correlation between the first instruments of two samples is 0.142, and between their errors 0.155 (bound $6/\sqrt{n}$ = 0.190). The mean first-stage $R^2$ is 0.5013, and the slope of $\ln|u|$ on $\bar z$ has a mean of 0.5016 over the 432 draws (0.397 to 0.607), where the design has 0.5.

**The expectations**, each a boolean function of the candidate records, scored by `--part analysis` (`expectations.md`). "Within 0.2", "closer", "farther" and "the spline" as in §12.27; "the original selection" is the formula of the criterion of P, which P reports.

| | Expectation (shortened; the docstring has the exact text) | Outcome |
|---|---|---|
| H1 | Of the samples with a positive verdict, at least 90% within 0.2 (not scored with fewer than 5 positives) | **Met.** 11 of 11, all in group A |
| H2 | Group C (72 samples): the verdict positive in at most 5% | **Met.** 0 of 72 |
| H3 | An expected failure of the rule. Groups A and B (144 samples): the selection of the rule farther from the law than the original selection in more samples than it is closer | **Not met.** Closer in 33, farther in 32. Group A: closer in 11, farther in 14; group B: closer in 22, farther in 18 |
| H4 | Group A (72 samples): the verdict positive in at least 10% | **Met.** 11 of 72 (15%) |
| H5 | Group A: the original selection closer than the spline in at least 70% | **Met.** 62 of 72 (86%): 23, 18 and 21 of 24 at $d$ = 1, 2 and 3 |

Four of the five were met. For H3 "met" would have meant that the selection of the rule lost against the original one, as it had on the used samples; on these samples it did not, by one sample (33 against 32). The outcome is not evidence that it gains or that the two are level: on new samples of the same cell in §12.31 the count is 23 closer and 42 farther (below).

**By group and number of regressors** (`summary.md`, "By group and d"; 24 samples per row). "Form": the samples in which the true form is selected, by the selection of the rule and by the original one. Median function errors in the sample. The reported estimate has the median of the spline in every row and is no farther than the spline in every sample, since it is the spline wherever the verdict is not positive and the formula is closer in all 11 positives.

| Group, $d$ | Verdict positive | within 0.2 | Form: rule / original | Selection of the rule | Original | Spline | Oracle | Rule closer / farther than original |
|---|---|---|---|---|---|---|---|---|
| A, 1 | 9 | 9 | 16 / 21 | 0.031 | 0.031 | 0.133 | 0.019 | 3 / 7 |
| A, 2 | 0 | – | 12 / 11 | 0.075 | 0.088 | 0.169 | 0.035 | 4 / 6 |
| A, 3 | 2 | 2 | 7 / 7 | 0.124 | 0.124 | 0.209 | 0.057 | 4 / 1 |
| B, 1 | 0 | – | 1 / 0 | 0.481 | 0.349 | 0.573 | 0.097 | 9 / 7 |
| B, 2 | 0 | – | 0 / 0 | 0.181 | 0.182 | 0.298 | 0.054 | 9 / 4 |
| B, 3 | 0 | – | 9 / 9 | 0.214 | 0.124 | 0.298 | 0.040 | 4 / 7 |
| C, 1 | 0 | – | – | 0.298 | 0.304 | 0.216 | – | 6 / 4 |
| C, 2 | 0 | – | – | 0.224 | 0.223 | 0.207 | – | 7 / 5 |
| C, 3 | 0 | – | – | 0.304 | 0.312 | 0.208 | – | 1 / 2 |
| A (72) | 11 | 11 | 35 / 39 | 0.078 | 0.067 | 0.177 | 0.043 | 11 / 14 |
| B (72) | 0 | – | 10 / 9 | 0.241 | 0.189 | 0.326 | 0.058 | 22 / 18 |
| C (72) | 0 | – | – | 0.294 | 0.298 | 0.214 | – | 14 / 11 |
| All (216) | 11 | 11 | 45 / 48 | 0.205 | 0.190 | 0.217 | 0.051 | 47 / 43 |

**The verdict stays right and becomes rare.** All 11 positive verdicts go with a formula within 0.2 of the law, and none is given outside the formula class or for a law of the class on no list. But the verdict is positive in 11 of the 72 samples of listed laws (15%), against 54 of 144 with two or three regressors and 60 of 72 with one in §12.27: in 9 of 24 samples with one regressor, in none of 24 with two and in 2 of 24 with three. In the 11 samples the formula is closer than the spline in all, with a median function error of 0.034 against 0.088, a median derivative error of 0.021 against 0.115 and a median elasticity error of 0.006 against 0.237 (`summary.md`, "Where V2 is positive").

**The verdict of P on the same samples** (`summary.md`, "The verdict of P on the same samples"; counts that are not expectations). The verdict of P, on the original selection, is positive in 64 of the 216 samples and the formula is within 0.2 in 45 of them (70%): 34 of 38 on listed laws, 9 of 14 on laws of the class on no list and 2 of 12 outside the class. It is given far more often than that of the rule on listed laws (38 of 72 against 11) and is wrong outside the class, where the rule gives none. Both verdicts are positive in 10 samples.

**The selection: not shown worse on these samples, and the count did not repeat.** The distance term had been expected to pull the selection toward a biased first step and to make it worse. On these samples the selection of the rule is closer to the law than the original one in 33 samples of groups A and B and farther in 32, and the two select the same candidate in 93 of the 216 samples. On listed laws it is closer in 11 samples and farther in 14, returns the form of the law in 35 of 72 samples against 39, and has a median error of 0.078 against 0.067; for laws of the class on no list it is closer in 22 and farther in 18, returns the form in 10 against 9, and has a median error of 0.241 against 0.189. The medians favour the original selection. The count did not repeat: on the new samples of the same cell in §12.31 the selection of the rule is closer in 23 samples of groups A and B and farther in 42 of 144, and returns the form of the law in 36 samples against 48, as on the used samples above (34 closer and 63 farther). Taken together the three sets of samples say that the distance term harms the selection in this cell.

**What the rule gives up here.** Where the verdict is not positive the rule reports the spline, and in this cell the spline is the worse estimate on listed laws: the original selection is closer to the law than the spline in 62 of 72 samples, with a median error of 0.067 against 0.177, and the rule reports the spline in 61 of the 72. Over groups A and B the original selection is closer than the spline in 119 of 144 samples; outside the class the spline is closer than the original selection in 58 of 72. Where the control-function condition fails, the verdict of the rule therefore protects against a wrong formula outside the class at the cost of withholding a right one inside it. A reader who doubts the control-function condition and believes the law to be on a list should use the selection of P; the verdict of P does not tell the two cases apart. §12.31 tests another estimate to report where the verdict is withheld, the first step extended with products of its residuals and the instruments and reported where a test of those products rejects: in this cell it was closer to the law than the spline in 211 of 216 new samples, and on listed laws it was farther from the law than the selection of P in 42 samples and closer in 23, so this advice stands.

**What the test does not cover.** One form of failure of the control-function condition, an error whose scale depends on the instruments, at one strength of that dependence, one sample size and one instrument strength; a heteroskedastic first stage and other failures are not tested (§12.31 has half that strength, other sample sizes for the first step alone, and two further forms of the same kind). Three laws per group and $d$ and eight samples per law: the count of H3 turns on one sample and did not repeat in §12.31, and the 11 positive verdicts are too few to bound the share of wrong ones closely. The constants of the rule are those of §12.27 and were not chosen for this cell.

**Failures and things a reader should know** (`summary.md`, "Records"). No run record has an error, no analysis record an exception and no candidate record an error (0 of 216 each), and the checks of §12.26 hold in all 216 candidate records. Every sample has a selection under the rule. The run made one pass. The expectations are scored on the function error in the sample.

Records: `experiments/phase31/runs.jsonl`, `analysis.jsonl` and `candidates.jsonl` (one line per sample, 216 each), `search_cache/` (the fronts of the searches, 216 files), [`draws_check.md`](experiments/phase31/draws_check.md), [`summary.md`](experiments/phase31/summary.md), [`expectations.md`](experiments/phase31/expectations.md) and `exploratory.md` (the rule on the used heteroskedastic samples of §12.23; not evidence); the trial in `experiments/phase31/trial/`. The records are in commit `1b6c955`. The run took 8.7 h of wall time with 3 workers (25.4 worker-hours in the run records, 17.1 of them in the searches; 0.3 in the analysis records and 0.4 in the candidate records; REPLICATION.md §3.3). The paper reports this evaluation in its Section 7.3 (Table 9, set by hand from `expectations.md`).

### 12.29 The distance rule on the Engel curves with two regressors, after the fact (Phase 32)

**This section is post hoc.** Nothing in it was specified before the data were analysed: the application of §12.25 was specified and run with P, the distance rule of §12.27 was chosen afterwards on simulated samples of at most 2,000 observations with independent errors, its constants were never tested on data, and this analysis was written after the results of §12.25 had been read. The application has 32,007 households in clusters. It describes what the rule gives on these data; it is not a test of the rule and not a pre-specified result of the application.

**What is computed** (`experiments/phase32_enigh2_distance.py --part records`, then `--part report`; [`summary.md`](experiments/phase32/summary.md)). No search is run and no candidate set is refitted. For each of the 24 runs of §12.25 (eight budget shares on all households and on each half of the hold-out) the candidates of P, with their $J$, constants and criterion values, are those of `experiments/phase28/runs.jsonl`; the first step is refitted from the work seed of the run, and the distance of each candidate from it is computed on the sample of the run, as in §12.26. The rule is that of `src/symiv/selection2.py`, unchanged; $J$ is the statistic of the run, with the weight clustered by primary sampling unit, and $n$ the number of households. The checks recorded with each run hold in all 24: the criterion of P applied to the recorded candidates returns the recorded selection, the formulas refitted here have the recorded $J$, criterion value and constants, and the functionals (8 of 8) and hold-out statistics (16 of 16) of P and of the spline equal those of the analysis of §12.25.

**All households** (`summary.md` §1, §2, §4, §5; $K = 36$). "Same" in the third column: the rule selects the candidate that P selected.

| Share | Verdict of P's report (§12.25) | Selection of the rule | $J$ p-value | Distance | Verdict of the rule | Candidates: pass $J$ / within 0.1 / both |
|---|---|---|---|---|---|---|
| food at home | discordant | same | 0.514 | 0.076 | **positive** | 19 / 20 / 7 of 77 |
| food away from home | concordant | same | 0.083 | 0.159 | not positive (distance) | 39 / 0 / 0 of 81 |
| clothing | rejected | another formula | 0.0048 | 0.450 | not positive ($J$ and distance) | 0 / 0 / 0 of 76 |
| energy | rejected | another formula | 0.060 | 0.269 | not positive (distance) | 1 / 0 / 0 of 71 |
| public transport | rejected | same | <0.0001 | 0.246 | not positive ($J$ and distance) | 0 / 0 / 0 of 76 |
| vehicle fuel | rejected | another formula | <0.0001 | 0.129 | not positive ($J$ and distance) | 0 / 0 / 0 of 72 |
| communications | rejected | same | 0.0002 | 0.376 | not positive ($J$ and distance) | 0 / 0 / 0 of 69 |
| leisure | rejected | same | 0.045 | 0.204 | not positive ($J$ and distance) | 10 / 0 / 0 of 69 |

- *One positive verdict of eight.* For food at home the rule selects the three-constant formula that P selected, $\max(0.476, x_1^{-0.395})/(x_0 + x_1^{-0.207})$; its $J$ test does not reject and it is 0.076 from the spline. Formula and spline agree on the expenditure elasticity at the median household (0.447 and 0.453) and differ on the effect of household size (−0.104 and −0.064 per unit of log size).
- *The verdict is withheld where the report of P was positive.* For food away from home the rule selects the same formula as P, which passes its $J$ test and is 0.159 from the spline; none of the 81 candidates is within 0.1. The elasticity at the median household is 2.00 by the formula and 1.78 by the spline.
- *The other six shares.* No candidate both passes its $J$ test and is within 0.1 of the spline. The two rules select the same function for five shares of eight.

**The halves of the hold-out** (`summary.md` §3; $K = 31$). The verdict of the rule is positive in none of the 16 runs on a half of the sampling units. For food at home both rules select, on each half, a two-constant form that is within 0.1 of the spline (0.090 and 0.064) and is rejected by its $J$ test ($p$ = 0.047 and 0.004), so the positive verdict on all households does not hold on either half. The two rules select the same function in 8 of the 16 runs.

**What the rule reports where it withholds** (`summary.md` §5, §8). Where the verdict is not positive the rule reports the first-step spline: for seven shares on all households and in all 16 half-sample runs. The application gives no ground to prefer it. Fitted on one half and tested on the other, the spline is rejected in 11 of 16 runs, the formula of P in 12 and the formula that the rule selects in 11; and the spline's effect of household size at the median household changes sign between the halves for five shares of eight (food away from home, clothing, energy, public transport and leisure).

**What this shows, and what it does not.** On these data the rule narrows the positive statement of the application to one formula on the whole sample, drops the one positive verdict that the report of P gave, and does not supply a stable estimate where it withholds one. Nothing here says whether the rule is right to withhold: the law is unknown, the constants 50 and 0.1 were chosen on simulated samples far smaller than this one and with independent errors, and the analysis was made after the results were known.

Records: `experiments/phase32/records.jsonl` (one line per run of §12.25, 24) and [`summary.md`](experiments/phase32/summary.md), with the script in commit `80fd69d`. The records took 95 s (the sum of their `secs`). The paper reports this in its Section 7.5, which has no table.

### 12.30 What to report where the distance verdict is withheld: an exploration on used samples (Phase 33)

**This section is exploratory and is not evidence.** Nothing in it was specified in advance. Its samples are the 3,384 of §12.23, §12.24, §12.27 and §12.28, every one of which had been read; the thresholds of its requirements were set after a first look at its tables; and the split described below guards the constants of a rule, not the choice of which rules to try. What it led to is tested on new samples in §12.31.

**The question.** Where the verdict of the distance rule is not positive, the rule reports the first-step spline. In the heteroskedastic cell that is the worse estimate on listed laws, and the rule withholds its verdict in most samples there (§12.28). Is there a rule that says what to report in those samples: the formula of P, the formula of the distance rule, the spline or the sieve?

**What is computed** (`experiments/phase33_explore.py`; [`exploratory.md`](experiments/phase33/exploratory.md)). No search is run and no earlier record is changed. `--part diag` draws each of the 3,384 samples again from its seed, refits the first step and the sieve with the seed of its candidate record (they reproduce the record in 3,384 of 3,384), and computes diagnostics that do not use the law: the distance between the spline and the sieve; the robust $J$ of each as a function; an LM test of the control-function condition, $n R^2$ of the residual of the control-function regression on the products $v_j z_k$ of first-stage residuals and instruments, with the regression's design partialled out; its robust form; and Koenker's test of the squared residual on the instruments. It also computes three further nonparametric estimates and the distance of every candidate from each: x1, the control-function regression with the products $v_j z_k$ among its controls; x2, the same with $v_j (z_k^2 - 1)$ as well; and the mean of spline and sieve. `--part lm2` adds LM2, the LM test with both sets of products. `--part rules` splits the samples by the parity of the seed index, chooses the constants of each rule on the even half (1,692 samples) and scores it on the odd half (1,692).

**The requirements**, as scored: (1) in the homoskedastic cells with $n$ = 500, 1,000 and 2,000, all groups pooled, the median error of the report at most that of the spline plus 0.01, and the report closer to the law than the spline in at least as many samples as it is farther; (2) in the heteroskedastic cell on listed laws, the report recovers at least half of the gap between the median of the spline and the median of the formula of P; (3) outside the formula class, in each of the homoskedastic, weak-instrument and heteroskedastic samples, a formula farther than 0.2 from the law is reported in at most 5% of the samples and the median of the report is at most 1.1 times the spline's. The thresholds are ours and were set after a first look at the tables.

**Every rule tried** (`exploratory.md`, "Summary: every rule tried"; the odd half, at the constants chosen on the even half). "Gap": the share of the gap of requirement (2) recovered. "Far": the largest share of samples outside the class with a formula beyond 0.2. The first row is the distance rule as tested in §12.27 and §12.28.

| Rule: what is reported where the distance verdict is not positive | (1) median − spline; closer − farther | (2) median on listed laws; gap | (3) far; median / spline | Meets 1 / 2 / 3 |
|---|---|---|---|---|
| the spline (the distance rule) | +0.005; +30 | 0.160; 0% | 1.5%; 1.05 | yes / no / yes |
| the formula of P | +0.044; −228 | 0.081; 100% | 90.0%; 2.77 | no / yes / no |
| the formula of the distance selection, in every sample | +0.034; −160 | 0.096; 82% | 83.3%; 2.69 | no / yes / no |
| the sieve | +0.141; −552 | 0.186; −32% | 1.5%; 2.73 | no / no / no |
| the formula of P if its $J$ test passes at level α (α = 0.7) | +0.002; +45 | 0.108; 67% | 16.7%; 1.30 | yes / yes / no |
| the distance-selected formula if its $J$ test passes at α (0.7) | +0.003; +33 | 0.128; 41% | 18.3%; 1.44 | yes / no / no |
| P's formula if $J$ passes and it is within τ of the spline or of the sieve (0.1) | +0.015; −48 | 0.156; 5% | 24.1%; 1.58 | no / no / no |
| the same, within τ of both (0.1) | +0.005; +30 | 0.160; 0% | 1.5%; 1.05 | yes / no / yes |
| P's formula if the verdict of P is positive | +0.016; −44 | 0.151; 12% | 23.0%; 1.32 | no / no / no |
| P's formula if $J$ passes and at most a share of the candidates pass (0.05) | +0.006; +20 | 0.160; 0% | 4.4%; 1.07 | yes / no / yes |
| P's formula if spline and sieve are far apart and $J$ passes (0.4; 0.05) | −0.003; +42 | 0.154; 8% | 3.0%; 1.07 | yes / no / yes |
| P's formula if $J$ passes and it is close to the sieve relative to the distance between spline and sieve (0.25) | +0.011; −24 | 0.156; 5% | 18.5%; 1.10 | no / no / no |
| P's formula if the spline itself fails the moments and $J$ passes (0.001; 0.5) | +0.005; +30 | 0.150; 13% | 3.3%; 1.05 | yes / no / yes |
| P's formula if a test of the control-function condition rejects and $J$ passes (robust test at $10^{-6}$; α = 0.5) | +0.005; +30 | 0.110; 63% | 4.4%; 1.05 | **yes / yes / yes** |
| the sieve where that test rejects | +0.005; +30 | 0.183; −29% | 1.5%; 1.21 | yes / no / no |
| the extended control function x1, in every sample | +0.014; −443 | 0.096; 81% | 1.5%; 1.45 | no / yes / no |
| the extended control function where the test rejects (LM at 0.001; x2) | +0.005; +1 | 0.090; 90% | 1.5%; 1.06 | **yes / yes / yes** |
| the distance rule on the extended control function, in every sample (x1; 0.1) | +0.016; −461 | 0.095; 82% | 1.5%; 1.45 | no / yes / no |
| the same where the test rejects (LM at 0.001; x2; 0.15) | +0.006; +3 | 0.075; 108% | 2.2%; 1.06 | **yes / yes / yes** |
| where the test rejects, P's formula if $J$ passes and it is near the extended control function, else that function (LM at 0.001; x2; 0.15; 0.05) | +0.005; +5 | 0.081; 100% | 2.2%; 1.06 | **yes / yes / yes** |
| the formula of either distance verdict, else the extended control function where the test rejects (LM at 0.001; x2; 0.1) | +0.007; −4 | 0.092; 87% | 1.5%; 1.07 | no / yes / yes |

- *One rule that chooses among the estimates at hand meets the three requirements on the held-out half, and not on the half that chose its constants.* It is the formula of P where a test of the control-function condition rejects and its $J$ test passes at 50%. It meets them at one setting of the 36 of its grid, and on the even half, where its constants were chosen, it fails (2) and (3) (16% of the gap; a far-off formula in 6.7% of the samples outside the class). No other rule of that kind meets them on the odd half. Outside the class the formula of P follows the sieve, so agreement with a nonparametric estimate does not screen it: that is our reading, not a result.
- *The rules that meet them on both halves use a different first step.* The four other rules that meet the requirements on the odd half report the extended control function where an LM test of the products rejects, and all four meet them on the even half as well. The first of them in the table ("the extended control function where the test rejects") is the plainest: nothing changes but the nonparametric estimate that is reported where the verdict is withheld.
- *Without the test the extended control function is worse than the spline where the condition holds*: reported in every sample it is farther from the law than the spline in 443 more of the 810 homoskedastic samples of the odd half than it is closer.

**The candidate taken to a test** (`exploratory.md`, "Candidates for a pre-registered test, at fixed constants", Q3). Where the distance verdict is not positive and LM2 rejects at a p-value of 0.0001, report x2; elsewhere as before. The level 0.0001 and the squared products in the test are not what the even half chose (it chose the test with the products $v_j z_k$ alone, at 0.001, and x2 as the estimate); they were fixed by hand, the squared products because a variance that is even in the instruments needs them (below). At these constants the rule meets the three requirements on both halves. On all 3,384 samples LM2 rejects in 540 of 540 heteroskedastic samples and in 76 of 2,844 others (53 of 1,620 in the homoskedastic cells of requirement (1)). In the heteroskedastic samples the median error of the report is 0.095 on listed laws, against 0.163 for the spline and 0.077 for the formula of P, and the report is farther from the law than that formula in 92 samples and closer in 55 of 180; for laws of the class on no list it is 0.214 against 0.330 and 0.183; outside the class 0.142 against 0.204 and 0.299, with no formula beyond those of the distance verdict.

**The first step alone under other forms of the error** (`--part nonpar`; `exploratory.md`, the last table of its first part; 756 draws made for this exploration at $n = 1000$, 108 per form, with no formula). The error of a homoskedastic draw is multiplied by a function of the standardised sum $\bar z$ of the instruments: $\exp(h \bar z - h^2)$, the design's heteroskedastic form, at $h$ = 0, 0.1, 0.25, 0.5 and 0.75; $\sqrt{(1 + 2 \bar z^2)/3}$, a variance that is even in the instruments; and $\tanh(2 \bar z)$, normalised, a confounding that changes sign with the instruments. "Estimate": x2 where LM2 rejects at 0.0001, the spline elsewhere.

| Form | LM2 rejects | Median error: spline | x2 in every sample | Estimate |
|---|---|---|---|---|
| $h = 0$ | 2% | 0.098 | 0.114 | 0.098 |
| $h = 0.1$ | 13% | 0.115 | 0.119 | 0.113 |
| $h = 0.25$ | 92% | 0.145 | 0.125 | 0.127 |
| $h = 0.5$ | 100% | 0.213 | 0.142 | 0.142 |
| $h = 0.75$ | 100% | 0.266 | 0.173 | 0.173 |
| even | 99% | 0.173 | 0.158 | 0.158 |
| sign | 100% | 0.374 | 0.146 | 0.146 |

- *A weak dependence is where the test neither fires reliably nor helps.* At $h = 0.1$ LM2 rejects in 14 of the 108 draws, and in those 14 the extended estimate is farther from the law than the spline in 12 and closer in 2 (computed from `nonpar.jsonl`; the table of the file gives the counts for the test and the estimate with the products $v_j z_k$ alone, 22 rejections with 18 farther and 4 closer).
- *The even form needs the squared products.* The test with the products $v_j z_k$ alone rejects in 12% of the draws of the even form and x1 has a median error of 0.189, above the spline's 0.173.

**Limits.** The extended regression has the form by which the heteroskedastic cell breaks the control-function condition: there the error is the structural error times a function of the instruments, so the confounding is the first-stage shocks times a function of the instruments, and products of residuals and instruments are the linear and squared terms of such a function. It was built for that cell after its results had been read. The even and sign forms are of the same kind and were written by us. The pass thresholds were set after a first look. None of this is evidence for the rule; §12.31 is the test.

Records: `experiments/phase33/diag.jsonl` and `lm2.jsonl` (one line per sample, 3,384 each), `nonpar.jsonl` (756) and [`exploratory.md`](experiments/phase33/exploratory.md), with the script in commit `e825d0b`. `--part diag` took about 50 minutes and `--part lm2` about 12 with 2 workers; the other two parts were not timed (REPLICATION.md §3.3). The paper reports this in a paragraph of its Section 7.4.

### 12.31 The extended first step behind a test of the control-function condition, on new samples (Phase 34)

This evaluation tests the candidate Q3 of §12.30 on samples that no earlier run drew. Its specification is the docstring of `experiments/phase34.py`, committed with the code of the rule (`src/symiv/extcf.py`), the exploratory files, the trial and the job files before any sample of the design was drawn (commit `f22e4c1`, 2026-12-18 02:44:26; the job started at 02:44:38). Trial runs on seed index 1,990,534 are in `experiments/phase34/trial/` (15 first-step samples and 6 samples with P); the analysis does not read them.

**The rule** (`src/symiv/extcf.py`; `src/symiv/selection2.py` is not edited). The first step of P regresses $y$ on a basis in the regressors and on a spline in each first-stage residual $v_j$. With $z_k$ the standardised instruments, the *extended* first step, x2, adds to that regression the products $v_j z_k$ and $v_j (z_k^2 - 1)$. The test, LM2, is $n R^2$ of the residual of the original regression on those products, with the regression's design partialled out, referred to a chi-square distribution with one degree of freedom per product; it rejects below a p-value of 0.0001. The reported estimate, R3, is the formula of the distance rule where its verdict is positive, as in §12.27; where it is not, x2 if LM2 rejects and the spline if it does not. The selection and the verdict of the distance rule are unchanged, and no formula is reported that the distance verdict does not report. A variant, Q4, which also applies the distance rule to x2 where LM2 rejects, is recorded and is not the rule under test.

The chi-square reference takes no account of the estimated first stage or of the basis chosen by cross-validation, and the statistic is not robust to heteroskedasticity: 0.0001 is a threshold of the rule and not a size.

**Where the rule comes from, and what that limits.** From §12.30, on samples that had been read. The extension has the form by which the heteroskedastic cell breaks the control-function condition and was built for that cell after its results had been read. The level and the squared products were fixed by hand. The two other forms of failure in the design below, a variance even in the instruments and a confounding that changes sign with them, are of the same kind, a function of the first-stage shocks times a function of the instruments; both were written by us and tried on exploratory draws before the expectations were set (§12.30), and the squared products were added because the even form needs them. The thresholds of the expectations were set with exploratory draws of the same forms and sizes in view ([`exploratory.md`](experiments/phase34/exploratory.md), written by `--part exploratory`: 810 draws of the first step alone made for this purpose on seed indices 0 and 1, and the 1,080 used candidate records of §12.23, §12.27 and §12.28 at $n = 1000$ and first-stage coefficient 1), so the test shows whether those values were accidents of the draws; it does not show the rule under a failure of another kind.

**The design.** *Part N*, the first step alone, with no formula and no search: five forms of the error by $n$ = 500, 1,000 and 2,000, the 27 laws of §12.23 (nine for each $d$ = 1, 2, 3; three in each of groups A, B and C) and eight seed indices: 3,240 samples, 648 per form. With $u$ the structural error of a homoskedastic draw and $\bar z$ the standardised sum of the instruments, the error is $u$ (`hom`); $u \exp(h \bar z - h^2)$ with $h = 0.25$ (`het25`) and $h = 0.5$ (`het50`, the cell of §12.28); $u \sqrt{(1 + 2 \bar z^2)/3}$ (`even`); and $u \tanh(2 \bar z)$, normalised (`sign`). The estimate scored in Part N, "gated", is x2 where LM2 rejects and the spline elsewhere. *Part F*, the procedure P with its searches on the unextended first step, run by the code of `experiments/phase26.py` through the loop of `experiments/phase30.py`, with the distance rule and R3: $n = 1000$, first-stage coefficient 1, the 27 laws and eight seed indices in three cells (`het50`, `het25`, `hom`): 648 samples, 216 per cell and 72 per cell and group, and 1,944 searches. The seed indices are 28 to 35 (§12.23 and §12.24 used 0 to 11, §12.27 12 to 19, §12.28 20 to 27) under seed tags that no earlier run used. `phase34.py` imports the earlier scripts and edits none.

**The draws** (`--part check`, [`draws_check.md`](experiments/phase34/draws_check.md), the first step of the job). The 5,373 hashed seeds of the design, the trial and the exploratory draws are distinct from one another and from the 6,956 of the design and trial units of §12.23, §12.24, §12.27 and §12.28 and of the draws of §12.30, and so are the derived seeds (6,681 and 19,591); no two of the 4,536 samples and fresh samples share their regressors, instruments, first-stage shocks or errors, and none shares one with the 7,686 earlier samples regenerated for the comparison. The largest absolute correlation between the first instruments of two samples is 0.228, 0.171 and 0.111 at $n$ = 500, 1,000 and 2,000, and between their errors 0.217, 0.176 and 0.121 (bounds $7/\sqrt{n}$ = 0.313, 0.221 and 0.157). The mean first-stage $R^2$ is 0.5004. The slope of $\ln|e|$ on $\bar z$ has a mean of 0.0002, 0.2514 and 0.5007 in the draws of `hom`, `het25` and `het50`; in those of `even` it is 0.0005, with a slope of 0.9986 on the log of the factor of the form; in those of `sign` the correlation of the error, signed by $\bar z$, with the sum of the first-stage shocks is 0.789.

**The expectations**, each a boolean function of the records with named thresholds, scored by `--part analysis` ([`expectations.md`](experiments/phase34/expectations.md)). "Closer", "farther" and "within 0.2" as in §12.27, by the function error in the sample; "the original selection" is the formula that P selects.

| | Expectation (shortened; the docstring has the exact text) | Outcome |
|---|---|---|
| N1 | `hom`: LM2 rejects in at most 6% | **Met.** 21 of 648 (3%) |
| N2 | `het50`, $n$ = 1,000 and 2,000: LM2 rejects in at least 95% and the gated estimate is closer than the spline in at least 90%; $n$ = 500: rejects in at least 75%; all $n$: the gated median at most 0.8 of the spline's | **Met.** 432 of 432 and 430 of 432; 210 of 216; 0.143 against 0.219 |
| N3 | `het25`, $n$ = 1,000 and 2,000: LM2 rejects in at least 75% and the gated estimate is closer in at least 70% | **Met.** 400 of 432 (93%) and 375 of 432 (87%) |
| N4 | `hom`: the gated estimate no farther than the spline in at least 94% | **Met.** 628 of 648 (97%) |
| N5 | Weak. `even`: the gated median at most the spline's | **Met.** 0.153 against 0.173; closer in 496, farther in 133 |
| N6 | `sign`: the gated estimate closer than the spline in at least 90% | **Met.** 648 of 648; medians 0.157 against 0.381 |
| F1 | `het50`: R3 closer than the spline in at least 90% | **Met.** 211 of 216 (71, 69 and 71 of 72 in groups A, B and C) |
| F2 | `het50`, group A: the median of R3 at most 0.75 of the spline's, and at least half of the gap between the spline and the original selection recovered | **Met.** 0.090 against 0.178; original selection 0.090 |
| F3 | `het50`, group C: R3 a formula farther than 0.2 in at most 5%, and its median at most the spline's | **Met.** 0 of 72; 0.139 against 0.200 |
| F4 | `hom`: LM2 rejects in at most 8%; the median of R3 at most that of the rule without the test plus 0.005, and at most the spline's plus 0.02 | **Met.** 4 of 216; 0.102, 0.102 and 0.098 |
| F5 | Secondary, about Q4. `het50`, where LM2 rejects: the formulas Q4 reports within 0.2 in at least 90% | **Met.** 35 of 36 |
| F6 | A stated shortfall of the rule. `het50`, group A: R3 farther from the law than the original selection at least as often as closer | **Occurred.** Farther in 42, closer in 23 of 72 |
| F7 | Weak. `het25`, group A: the median of R3 at most the spline's | **Met.** 0.086 against 0.106 |

All thirteen were met, and they are not thirteen independent successes: N4 follows from N1 (the gated estimate is the spline wherever LM2 does not reject); N5 and F7 ask only that the estimate be no worse than the spline; F5 is about a variant; and for F6 "met" means that the shortfall occurred. The numbers below that are not in this table were not fixed in advance.

**The first step alone** (`summary.md`, "Part N"; 216 samples per row). "Closer / farther": the gated estimate against the spline.

| Form | $n$ | LM2 rejects | Median error: spline | x2 in every sample | Gated | Closer / farther |
|---|---|---|---|---|---|---|
| `hom` | 500 | 6 (3%) | 0.117 | 0.136 | 0.120 | 1 / 5 |
| `hom` | 1,000 | 6 (3%) | 0.095 | 0.117 | 0.098 | 0 / 6 |
| `hom` | 2,000 | 9 (4%) | 0.086 | 0.097 | 0.086 | 0 / 9 |
| `het25` | 500 | 103 (48%) | 0.163 | 0.154 | 0.155 | 71 / 32 |
| `het25` | 1,000 | 186 (86%) | 0.141 | 0.117 | 0.123 | 163 / 23 |
| `het25` | 2,000 | 214 (99%) | 0.133 | 0.098 | 0.098 | 212 / 2 |
| `het50` | 500 | 210 (97%) | 0.237 | 0.175 | 0.175 | 194 / 16 |
| `het50` | 1,000 | 216 (100%) | 0.215 | 0.134 | 0.134 | 215 / 1 |
| `het50` | 2,000 | 216 (100%) | 0.209 | 0.107 | 0.107 | 215 / 1 |
| `even` | 500 | 198 (92%) | 0.182 | 0.190 | 0.186 | 121 / 77 |
| `even` | 1,000 | 215 (100%) | 0.169 | 0.147 | 0.147 | 175 / 40 |
| `even` | 2,000 | 216 (100%) | 0.151 | 0.125 | 0.125 | 200 / 16 |
| `sign` | 500 | 216 (100%) | 0.396 | 0.173 | 0.173 | 216 / 0 |
| `sign` | 1,000 | 216 (100%) | 0.377 | 0.145 | 0.145 | 216 / 0 |
| `sign` | 2,000 | 216 (100%) | 0.372 | 0.136 | 0.136 | 216 / 0 |

**The samples with P** (`summary.md`, "Part F"; 72 samples per row). "Reported": how many samples have the formula, x2 and the spline as R3. "Rule without the test": the formula where the distance verdict is positive and the spline elsewhere, the estimate of §12.27.

| Cell, group | Verdict positive | within 0.2 | LM2 rejects | Reported: formula / x2 / spline | Median error: R3 | Rule without the test | Spline | Original selection | R3 closer / farther than spline | R3 closer / farther than original |
|---|---|---|---|---|---|---|---|---|---|---|
| `het50`, A | 11 | 11 | 72 | 11 / 61 / 0 | 0.090 | 0.178 | 0.178 | 0.090 | 71 / 1 | 23 / 42 |
| `het50`, B | 0 | – | 70 | 0 / 70 / 2 | 0.228 | 0.323 | 0.323 | 0.139 | 69 / 1 | 37 / 35 |
| `het50`, C | 0 | – | 72 | 0 / 72 / 0 | 0.139 | 0.200 | 0.200 | 0.288 | 71 / 1 | 69 / 3 |
| `het50`, all (216) | 11 | 11 | 214 | 11 / 203 / 2 | 0.142 | 0.214 | 0.214 | 0.183 | 211 / 3 | 129 / 80 |
| `het25`, A | 27 | 27 | 66 | 27 / 41 / 4 | 0.086 | 0.106 | 0.106 | 0.089 | 63 / 5 | 22 / 28 |
| `het25`, B | 9 | 9 | 57 | 9 / 48 / 15 | 0.222 | 0.298 | 0.298 | 0.136 | 46 / 11 | 28 / 38 |
| `het25`, C | 2 | 1 | 61 | 2 / 61 / 9 | 0.122 | 0.138 | 0.138 | 0.291 | 56 / 7 | 70 / 1 |
| `het25`, all (216) | 38 | 37 | 184 | 38 / 150 / 28 | 0.125 | 0.140 | 0.140 | 0.172 | 165 / 23 | 120 / 67 |
| `hom`, A | 38 | 38 | 0 | 38 / 0 / 34 | 0.065 | 0.065 | 0.065 | 0.064 | 22 / 16 | 23 / 19 |
| `hom`, B | 21 | 21 | 3 | 21 / 3 / 48 | 0.171 | 0.171 | 0.171 | 0.102 | 9 / 15 | 30 / 28 |
| `hom`, C | 4 | 3 | 1 | 4 / 1 / 67 | 0.109 | 0.109 | 0.106 | 0.300 | 0 / 5 | 71 / 0 |
| `hom`, all (216) | 63 | 62 | 4 | 63 / 4 / 149 | 0.102 | 0.102 | 0.098 | 0.157 | 31 / 36 | 124 / 47 |

**Where the condition fails in these ways, the estimate is closer than the spline.** At the strength of §12.28 the reported estimate is closer to the law than the spline in 211 of the 216 samples with P, with a median error of 0.142 against 0.214. On listed laws its median equals that of the original selection (0.090, against 0.178 for the spline), though not with one regressor, where it is 0.061 against 0.029; outside the class it is 0.139 against 0.200 for the spline and 0.288 for the original selection, and no formula beyond 0.2 is reported. At half that strength it is closer than the spline in 165 of 216 samples and farther in 23, with medians of 0.125 against 0.140. With a confounding that changes sign with the instruments the spline is far from the law (median 0.381) and the gated estimate is closer in all 648 samples (0.157).

**Where the condition holds, the cost is small, and the test is needed.** In the homoskedastic first-step samples LM2 rejects in 21 of 648 and in 20 of those the extended estimate is the farther one. In the homoskedastic samples with P it rejects in 4 of 216 and in all 4 the report is the farther one: R3 is farther than the spline in 36 samples and closer in 31, against 32 and 31 for the rule without the test, and its median is unchanged at 0.102, against 0.098 for the spline. The rate of rejection does not fall with $n$ (3%, 3% and 4%) and is 6 of 72 at $n = 2000$ with three regressors. Without the test the extended first step is farther from the law than the spline in 587 of the 648 homoskedastic first-step samples.

**Under a variance that is even in the instruments the gain is thin.** The gated estimate is closer than the spline in 496 samples and farther in 133. At $n = 500$ its median is above the spline's (0.186 against 0.182), and with three regressors at that size it is farther in 34 samples and closer in 27.

**What it does not do.**

- *It does not reach the formula of P where the law is in the formula class.* On listed laws at the strength of §12.28 it is farther from the law than the original selection in 42 samples and closer in 23, as expected (F6); for laws of the class on no list its median is 0.228 against 0.139. At half strength it is farther in 28 samples and closer in 22 on listed laws, and 0.222 against 0.136 for laws on no list. It replaces a biased nonparametric estimate with a less biased one. The advice of §12.28 stands: a reader who doubts the control-function condition and believes the law to be in the formula class should use the selection of P, whose own verdict does not tell the cases apart.
- *It returns no formula.* In the cell of §12.28 the report is a formula in 11 of 216 samples.
- *A weak dependence.* At half strength and $n = 500$ LM2 rejects in 103 of 216 first-step samples and the gated estimate is closer than the spline in 71 and farther in 32, with medians above the spline's at two and three regressors (0.149 against 0.146 and 0.168 against 0.164). A weaker dependence is not in the design; on the exploratory draws of §12.30 at a fifth of the strength of §12.28 the test rejected in 14 of 108 samples and the estimate was farther in 12 of them.
- *Inference.* The estimate is reported after a pre-test, and nothing here addresses inference after it.
- *A rejection where the condition holds.* LM2 treats the first-stage residual as known, and it is estimated with a sieve in the instruments. On a toy design with one endogenous and one exogenous regressor in which the condition holds exactly, run after this test and not specified in advance (§12.32), LM2 rejects in all 40 samples, at $n$ = 1,000 and at 3,000, when the structural noise has a standard deviation of 0.03, about the size of what the sieve leaves of the first-stage shock in the outcome (0.036 and 0.022), and in none at 0.3; in the form adapted to the exogenous regressor it rejects in no sample when the true shock replaces its estimate. On that design half of the products of LM2 are formed with a residual that is rounding noise, so the rule as defined here does not apply to it, and no design in which every regressor is endogenous was run at small noise. The design of this section is not in that regime: where the condition holds LM2 rejects in 21 of 648 first-step samples.
- *Data.* The rule is not defined when a regressor is exogenous, as household size is in §12.25, and no application was specified with it. An adapted form was applied to those Engel curves after the fact (§12.32).

**The distance rule and the verdict of P on the same samples** (`summary.md`, the last tables; counts that are not expectations). Over the 648 samples with P the distance verdict is positive in 112 and the formula is within 0.2 of the law in 110: 11 of 11 in `het50`, 37 of 38 in `het25` and 62 of 63 in `hom`. The two errors are outside the class with one regressor, one in `het25` and one in `hom`. The verdict of P in `het50` is positive in 67 samples with the formula within 0.2 in 46; outside the class there it is positive in 15 of 72 and right in 2.

*The selection of the distance rule in the cell of §12.28.* In `het50` the selection of the distance rule is closer to the law than the original selection in 23 samples of groups A and B and farther in 42 of 144, and returns the form of the law in 36 samples against 48. The count of §12.28 on its own samples of the same cell (33 closer, 32 farther) did not repeat; the samples of §12.23 gave 34 and 63. Taken together the three sets say that the distance term harms the selection where the control-function condition fails in this way. In `het25` it is closer in 30 and farther in 30 of 144 (form: 50 against 56), and in `hom` closer in 43 and farther in 11 (61 against 60).

**The variant Q4** (`summary.md`, "Part F: Q4"). Where LM2 rejects in `het50` the distance rule on the extended first step reports 36 formulas, 35 of them within 0.2 (31 of 31 on listed laws, against 11 for the distance rule on the spline; 2 of 2 on laws of the class on no list; 2 of 3 outside the class). It is recorded only: it was not the rule under test, and one of its three formulas outside the class is far from the law.

**What the test does not cover.** Three forms of one kind of failure, a confounding that is a function of the first-stage shocks times a function of the standardised sum of the instruments, all written by us; an instrument that enters the outcome directly, a heteroskedastic first stage and other failures are not tested. The samples with P are at one sample size and one instrument strength, and none has the even or the sign form. Three laws per group and $d$. The constants of the distance rule are those of §12.27; the level of the test was set by hand on used samples.

**Failures and things a reader should know** (`summary.md`, "Records"). Part N: no record has an error (0 of 3,240) and the regression of `symiv.extcf` reproduces the first step in all 3,240. Part F: no run record has an error, no analysis record an exception and no candidate record an error (0 of 648 each); the checks of §12.26 hold in all 648 candidate records, and the first step fitted for LM2 and x2 is that of the record in all 648. Every sample has a selection under the distance rule. The run made one pass.

Records: `experiments/phase34/partN.jsonl` (one line per first-step sample, 3,240), `runs.jsonl`, `analysis.jsonl` and `candidates.jsonl` (one line per sample with P, 648 each), `search_cache/` (the fronts of the searches, 648 files), [`draws_check.md`](experiments/phase34/draws_check.md), [`summary.md`](experiments/phase34/summary.md), [`expectations.md`](experiments/phase34/expectations.md), and `exploratory.md` with `exploratory_N.jsonl` (the expectation functions on samples that are not new; not evidence); the trial in `experiments/phase34/trial/`. The records are in commit `4cc3444`. Part N took 488 s and Part F 25.0 h of wall time with 3 workers (72.5 worker-hours in the run records, 49.3 of them in the searches; 1.0 in the analysis records and 1.3 in the candidate records; REPLICATION.md §3.3). The paper reports this evaluation in its Section 7.4 (Table 10, set by hand from `expectations.md`).

### 12.32 The extended first step on the Engel curves with two regressors, after the fact and in an adapted form (Phase 35)

**This section is post hoc.** Nothing in it was specified before the data were analysed: the application of §12.25 was specified and run with P; the distance rule of §12.27 and the extended first step of §12.31 were chosen afterwards on simulated samples of 500 to 2,000 independent observations in which every regressor is endogenous; the level 0.0001 and the squared products of the test were never calibrated on data of this size (32,007 households) or with clustering; and this analysis was written after the results of §12.25 and §12.29 had been read. It describes what an adapted form of the rule gives on these data. It is not a test of the rule and not a pre-specified result of the application. What was fixed in advance is internal to it: the adapted form, a calibration and the rule for reading the result were committed (commit `b7fcccd`) before the application was run.

**The rule of §12.31 cannot be applied as it is** (`experiments/phase35_enigh2_extcf.py --part check`; `experiments/phase35/check.jsonl`, which records structure and no value of the test). The rule forms products of the first-stage residual of every regressor with every instrument. In §12.25 household size is exogenous and is its own instrument: in each of the 24 runs its first-stage residual has a standard deviation of about $10^{-14}$, the first step of P has a residual spline for per-capita expenditure only, and `symiv.extcf.fit_extended` would not reproduce that first step (0 of 24 runs) and would form 4 of its 8 products with rounding noise scaled to unit variance.

**The adapted form** (`fit_extended_exog` in the script; it is not `symiv.extcf` and §12.31 did not test it). The residuals are those of the endogenous regressor only, the change that the first step of §12.25 makes to that of §12.23. With $v_0$ the first-stage residual of log per-capita expenditure and $z_k$ the two standardised instrument columns (log per-capita wages and log household size), the products are $v_0 z_k$ and $v_0 (z_k^2 - 1)$: four columns, and LM2 is referred to a chi-square distribution with 4 degrees of freedom. The level 0.0001, the statistic ($n R^2$, not robust to heteroskedasticity or to clustering), the extended regression x2 and R3 are those of the rule. The second instrument column is the exogenous regressor itself and is kept, since the rule says every instrument column. With every regressor endogenous the function returns what `fit_extended` returns (`tests/test_extcf.py`), and it reproduces the first step of the application in 24 of 24 runs. The adaptation was fixed before any statistic of the adapted test was computed on the survey outcomes; the docstring of the script records that the code was tried on the data once before the adaptation was approved, with its output unread and deleted. Recorded beside the rule and not part of it: the same test with the products of the wage instrument only (2 degrees of freedom), and two Wald tests of the four products, one with the variance summed within sampling units and one robust to heteroskedasticity.

**A calibration where the condition holds, and the rule for reading the result** (`--part null --workers 2`; `experiments/phase35/null.jsonl`, [`null.md`](experiments/phase35/null.md)). The adapted test on the application's own regressors, instruments and sampling units, with outcomes generated from the first-step regression of each run, $y = b(t) + g(v_0) + r$, so that the control-function condition holds and $b$ is the truth: 25 draws for each of the eight shares, on all households (32,007 in 9,003 sampling units) and on the first half (16,087 in 4,501), under three schemes, 1,200 draws in all. Scheme A multiplies the residual $r$ by a random sign per sampling unit, which keeps its heteroskedasticity and its dependence within units; scheme B permutes the residuals across households; scheme C also redraws the endogenous regressor from its first-stage fit and a permuted residual and estimates the first stage again, and was added after the toy design below. On each draw the first step is cross-validated again, as the rule does. The reading rule was written before the calibration was run: *if under scheme A on the whole sample the adapted LM2 rejects at 0.0001 in more than 10% of the draws pooled over shares, a rejection on the survey data cannot be read as a failure of the control-function condition, R3 is then not reported as the rule's estimate for the application, and x2 is shown as a description only; if the rate is at most 10%, the application is read with R3 as the rule defines it.* Scheme C is not part of it.

| Outcomes generated by | Sample | Draws | LM2 rejects at 0.0001 | at 1% | at 5% | Median LM2 | Clustered Wald rejects at 5% (not the rule) | x2 farther from the truth than the spline | Median distance from the truth: spline, x2 |
|---|---|---|---|---|---|---|---|---|---|
| A: signs by sampling unit | all households | 200 | 0 | 0 (0.0%) | 18 (9.0%) | 3.77 | 9 (4.5%) | 153 | 0.098, 0.109 |
| B: residuals permuted | all households | 200 | 0 | 2 (1.0%) | 12 (6.0%) | 3.78 | 12 (6.0%) | 161 | 0.090, 0.107 |
| C: regressor redrawn, signs by sampling unit | all households | 200 | 0 | 6 (3.0%) | 16 (8.0%) | 3.34 | 11 (5.5%) | 154 | 0.091, 0.108 |
| A: signs by sampling unit | half 1 | 200 | 1 | 5 (2.5%) | 14 (7.0%) | 4.25 | 12 (6.0%) | 145 | 0.124, 0.140 |
| B: residuals permuted | half 1 | 200 | 0 | 2 (1.0%) | 8 (4.0%) | 3.37 | 10 (5.0%) | 144 | 0.114, 0.130 |
| C: regressor redrawn, signs by sampling unit | half 1 | 200 | 0 | 4 (2.0%) | 17 (8.5%) | 3.84 | 13 (6.5%) | 152 | 0.124, 0.142 |

Distances are root mean squares over the sample in standard deviations of the truth; the reference distribution has a median of 3.36.

- *The reading rule.* Under scheme A on all households the adapted test rejects at 0.0001 in 0 of 200 draws (on the half, 1 of 200). The rate is at most 10%, so the application is read with R3 as the rule defines it. With 200 draws a rate of 0 is bounded by 1.5% at 95%, not by 0.0001.
- *The test is not exact at conventional levels.* At a nominal 5% it rejects in 9.0% of the draws of scheme A on all households (standard error 2.0) and in 7.0% on the half; the Wald test with the variance clustered by sampling unit, which is not the rule, rejects in 4.5% and 6.0%.
- *Where the condition holds the extended regression is the worse estimate.* x2 is farther from the truth than the spline of the same draw in 153 of 200 draws under scheme A on all households (145 on the half; 144 to 161 over the six rows), with a median distance of 0.109 against 0.098. No draw on all households leads the rule to report it.
- *What the calibration does not cover.* The truth of every draw is the application's own first-step fit, which lies in the span of the basis that the test works with. The draws measure what heteroskedasticity, clustering, the cross-validated choice of the basis and, in scheme C, the estimation of the first-stage residual do to the test where the condition holds. They do not measure what a share function outside the span of the basis does to it, so a rejection on the survey data that passes the reading rule can still come from such a misfit and not from the control-function condition. The shock of scheme C is independent of the instruments, which that of the survey need not be. The reading rule was fixed for the whole sample, and the half-sample runs are read with the same branch.

**A toy design: the test can reject where the condition holds** (`--part toy`; `experiments/phase35/toy.jsonl`; `null.md`, section 6; run after the test of §12.31 and not specified in advance). The sample of `tests/test_multi_exog.py`: one endogenous regressor, one discrete exogenous regressor that is its own instrument, and $E[u \mid X, Z] = 0.6 v$ with $v$ the first-stage shock, so that the condition holds exactly; the standard deviation of the structural noise is 0.03 in that file and is varied here; 40 seeds per row, 320 samples. Rejections at 0.0001 of the adapted test (4 degrees of freedom), of `symiv.extcf.fit_extended` given the same first step (8 degrees of freedom, 4 of them products with rounding noise), and of the adapted test with one thing changed.

| $n$ | sd of the structural noise | Adapted test rejects | `fit_extended` (8 df) rejects | Median adapted LM2 | With the true shock: median, rejections | With a three-column first stage: median, rejections | sd of what the sieve leaves of the shock in the outcome |
|---|---|---|---|---|---|---|---|
| 1,000 | 0.03 | 38 of 40 | 40 of 40 | 79.6 | 3.7, 0 | 3.7, 0 | 0.036 |
| 1,000 | 0.06 | 28 of 40 | 30 of 40 | 27.7 | 3.7, 0 | 3.7, 0 | 0.036 |
| 1,000 | 0.1 | 3 of 40 | 5 of 40 | 13.2 | 3.4, 0 | 3.6, 0 | 0.036 |
| 1,000 | 0.3 | 0 of 40 | 0 of 40 | 4.0 | 3.8, 0 | 3.7, 0 | 0.036 |
| 3,000 | 0.03 | 40 of 40 | 40 of 40 | 119.3 | 3.0, 0 | 3.0, 0 | 0.022 |
| 3,000 | 0.06 | 28 of 40 | 33 of 40 | 35.3 | 3.1, 0 | 3.1, 0 | 0.022 |
| 3,000 | 0.1 | 12 of 40 | 9 of 40 | 14.6 | 3.1, 0 | 3.1, 0 | 0.022 |
| 3,000 | 0.3 | 0 of 40 | 0 of 40 | 3.4 | 3.1, 0 | 3.0, 0 | 0.022 |

The first step estimates the first-stage residual with a sieve in the instruments (15 and 18 columns here). The sieve absorbs a part of the shock; the outcome contains 0.6 times the whole shock and the regression controls for the residual, so 0.6 times the absorbed part stays in the residual of the outcome (last column), and the test, which treats the residual as known, rejects when the structural noise is as small as that term. With the true shock in the place of the residual, or with the residual of a least-squares first stage on three columns, no sample of the 320 rejects; a larger basis in the regressors or a longer residual spline does not remove the rejections (at $n = 3000$ and noise 0.03: 39, 39 and 40 of 40). What the test detects there is neither a failure of the condition nor approximation error of the bases. The statistic is that of the rule of §12.31, so the property concerns that rule as well, but the toy design has an exogenous regressor, where that rule is not defined, and no design in which every regressor is endogenous was run at small noise. The samples of §12.31 are not in the regime: where the condition holds the test rejects in 3% of them. On the application's design the estimated residual costs nothing: in scheme C the median LM2 is 3.34 with the estimate and 3.38 with the true shock on all households (3.84 and 3.87 on the half), and no draw is above the threshold with either.

**The application** (`--part records --adapted`, then `--part report`; [`summary.md`](experiments/phase35/summary.md)). No search is run and no candidate is refitted. For each of the 24 runs of §12.25 the first step is refitted from the work seed of the run, as in §12.29, and the adapted LM2 and x2 are computed on the sample of the run; R3 is `symiv.extcf.report3`, unchanged, with the selection and the verdict of the distance rule from §12.29. The checks recorded with each run hold in all 24: the adapted function reproduces the first step, and the refitted first step has the dimensions, the standard deviation, the functionals and, on the 16 halves, the hold-out statistic of the record of §12.29, whose selection and verdict are also found again. All households, $n$ = 32,007; "x2 − spline" is the root mean square of the difference in standard deviations of the spline fit; the elasticity is that of expenditure at the median household of the whole sample; the last column has LM2 on each half ($n$ = 16,087 and 15,920).

| Share | LM2 | p-value | Rejects | Clustered Wald p-value (not the rule) | Distance verdict | Reported | x2 − spline | $R^2$: first step, extended | Elasticity: spline, x2 | Rejects on half 1, half 2 |
|---|---|---|---|---|---|---|---|---|---|---|
| food at home | 21.4 | 2.7e-04 | no | 4.5e-04 | positive | formula | 0.041 | 0.2824, 0.2829 | 0.453, 0.441 | no (18.3), no (6.9) |
| food away from home | 10.7 | 0.030 | no | 0.068 | not positive | spline | 0.068 | 0.0848, 0.0851 | 1.776, 1.765 | no (3.6), no (9.9) |
| clothing | 7.8 | 0.100 | no | 0.179 | not positive | spline | 0.266 | 0.0132, 0.0135 | 1.182, 1.167 | no (4.1), no (8.0) |
| energy | 36.4 | 2.4e-07 | **yes** | 7.6e-06 | not positive | **x2** | 0.167 | 0.0755, 0.0765 | 0.879, 0.908 | yes (25.9), no (13.4) |
| public transport | 25.9 | 3.4e-05 | **yes** | 7.5e-08 | not positive | **x2** | 0.294 | 0.0346, 0.0354 | 0.471, 0.519 | no (9.3), no (18.6) |
| vehicle fuel | 16.0 | 0.0031 | no | 0.0017 | not positive | spline | 0.066 | 0.0884, 0.0888 | 2.063, 2.075 | no (4.0), no (13.5) |
| communications | 63.9 | 4.3e-13 | **yes** | 7.7e-13 | not positive | **x2** | 0.249 | 0.0614, 0.0633 | 1.203, 1.217 | yes (32.5), yes (40.6) |
| leisure | 7.0 | 0.134 | no | 0.207 | not positive | spline | 0.148 | 0.0425, 0.0428 | 1.887, 1.845 | no (13.0), no (6.6) |

LM2 rejects above 23.5.

- *Three rejections of eight on all households.* The test rejects for energy, public transport and communications, and the rule reports x2 for them, the spline for four shares and the formula for food at home. The statistic for public transport, 25.9, is just above the threshold.
- *Food at home.* The test does not reject ($p = 0.0003$, with the threshold at 0.0001) and the distance verdict is positive, so the formula of §12.29 stays the report; where the verdict is positive the rule reports the formula whatever the test says.
- *The halves.* The test rejects in 3 of the 16 half-sample runs: for energy on the first half and for communications on both. It gives the same answer on all three samples for six shares, of which communications is the only one with a rejection; for public transport it rejects on all households and on neither half.
- *The size of what is detected.* Where x2 is reported on all households it is 0.17 to 0.29 standard deviations from the spline (0.20, 0.23 and 0.31 in the three half-sample runs), and the elasticity at the median household moves little: 0.91 against 0.88, 0.52 against 0.47 and 1.22 against 1.20. Over all 24 runs the products explain at most 0.26% of the variance of the first-step residual and raise the $R^2$ of the regression by at most 0.0024. At this sample size a test at a fixed level rejects a small misfit of the control-function form.
- *The tests that are not the rule.* The Wald test with the variance clustered by sampling unit has a p-value below 0.0001 for the same three shares on all households, and for four of the 16 half-sample runs.

**Nothing says that the extended first step is the better estimate** (`summary.md`, sections 3 to 6). The law is unknown, so no distance from it can be computed.

- *Hold-out.* Fitted on one half and tested on the other, x2 is rejected in 12 of 16 runs, the spline in 11, the formula of P in 12 and the formula of the distance selection in 11; the statistic of x2 is below that of the spline in 8 runs and above it in 8. In the three runs in which the test rejects on the fitting half, x2 is rejected on the other half in two and the spline in one.
- *Between the halves.* The elasticity at the median household differs between the halves by less for x2 than for the spline for six shares of eight (median gap 0.040 against 0.058), and the effect of household size for five, with a median gap that is not smaller (0.068 against 0.066). The effect of household size by x2 changes sign between the halves for four shares, against five for the spline.
- *Food at home on all households.* The effect of household size at the median household is +0.010 by x2, where the spline gives −0.064 and the formula −0.104; averaged over the interior households the three give −0.234, −0.194 and −0.105.
- *In the calibration*, where the truth is known and the condition holds, x2 is the farther estimate in about three draws of four (above).

**What this shows, and what it does not.** On these data the adapted test finds a departure from the control-function form for three shares of eight, stable across the samples for one, and small in every case; by the reading rule committed beforehand these rejections are not what the test does on this design when the condition holds. They do not show that the condition fails: a share function outside the span of the first step's basis would also be rejected at this sample size, and the calibration does not cover it. And they do not show that the extended regression is closer to the Engel curve than the spline: the hold-out does not prefer it, and where the condition holds it is the worse estimate. With §12.29, the rules of §12.27 and §12.31 narrow the positive statement of the application to one formula on the whole sample and do not supply a stable estimate where they withhold one. The level 0.0001 is a threshold of the rule and not a size, the households are clustered and the test treats them as independent, the adapted form was not tested on simulated samples, and the analysis was made after the results were known.

Records: `experiments/phase35/check.jsonl` (one line per run of §12.25, 24), `null.jsonl` (one line per draw, 1,200), `toy.jsonl` (one line per sample, 320), `records.jsonl` (one line per run, 24), [`null.md`](experiments/phase35/null.md) and [`summary.md`](experiments/phase35/summary.md). The script, the check, the calibration, the toy design and the unit tests are in commit `b7fcccd`; the records of the application and the summary in commit `60f9909`. The calibration took 3,010 worker-seconds (the sum of the `secs` of its draws; about 25 minutes with 2 workers) and the records of the application 52 s; the check and the toy design were not timed (REPLICATION.md §3.3). The paper reports the application in its Section 7.5, which has no table, the toy design in its Section 7.4 and the limit in its Section 7.6.

### 12.33 Listed forms first, instrument strength in conventional units, and intervals after the selection: explorations on used samples (Phase 36)

**Nothing in this section is evidence.** Every sample of the evaluations used here had been read when the rules of §12.26, §12.27 and §12.30 were chosen or tested; nothing was specified in advance, no search is run and no record of an earlier section is changed. The rules and the intervals below were found or tried on those samples, so their numbers say what a test on new samples and new laws should test, and not how a rule performs. The part on instrument strength is descriptive. The samples are the 4,032 with three searches of §12.23 (1,944), §12.24 (432), §12.27 (792), §12.28 (216) and §12.31 (648), with the laws in the groups of §12.23: A, listed laws; B, laws of the formula class on no list; C, laws outside the class. LT is the selection of P restricted to the library and the templates, without the searches.

**Why the searches hurt on listed laws** (`experiments/phase36_listfirst.py --part pairs` and `--part tables`; `experiments/phase36/listfirst/pairs.jsonl`; [`exploratory.md`](experiments/phase36/listfirst/exploratory.md), Q1, Q2 and Q6). The arms of §12.23 select among the candidates of P by the same criterion, and P, LT, the templates alone, and the templates with the searches, selected again from the candidate records, have the function, derivative and elasticity errors of the analysis records in all 4,032 samples.

- *The mechanism.* In the 552 homoskedastic samples of listed laws with two and three regressors and a first-stage $R^2$ of 0.5, the true form is among the candidates in all; LT selects it in 409 and P in 221. In 316 of them P selects a search formula of another form although the true form is a candidate. That formula has fewer constants than the true form in 308 and a $J$ at least as large in 288, so it wins by the penalty and not by the fit; it is farther from the law in 290. The $J$ test does not reject it at 5% in 256.
- *How far the comparison rests on a few laws.* A bootstrap over laws and, within a law, over samples (2,000 replicates) on the 360 samples of listed laws with two and three regressors of §12.23: the share of samples in which LT is closer to the law than P minus the share in which it is farther is 0.244 (0.158 to 0.322), and the share with the true form selected is higher by 0.356 (0.239 to 0.475). Against the control-function spline LT is closer in 0.669 of the samples (0.428 to 0.892) and P in 0.475 (0.250 to 0.692): an advantage of the listed forms over the spline is not established when the laws are resampled. There are three laws per group and number of regressors, so the intervals are coarse and have no stated coverage.

**The $J$ test of the records** (`exploratory.md`, "The J test of the records and its rejection rate at the true form"). Its weight is the heteroskedasticity-robust weight of a pilot sieve fit, the same for every candidate of a sample. At the true form, refitted, it rejects at a nominal 5% in 40 of 276 homoskedastic samples of listed laws with one regressor (14.5%), 15 of 276 with two (5.4%) and 11 of 276 with three (4.0%).

**The base rates of the distance verdict** (`exploratory.md`, Q4; the 648 main samples of §12.27). The share of positive verdicts that are right has to be read against the share of all the selected formulas that are within 0.2 of the law. The formula that the distance rule selects is within 0.2 in 417 of 648 (64%), and in 249 of the 477 without a positive verdict (52%); the spline is within 0.2 in 496.

| Laws | Selected formula within 0.2 | Positive verdicts, of which within 0.2 | Without a positive verdict, within 0.2 |
|---|---|---|---|
| A, listed | 210 of 216 | 114, 114 | 96 of 102 |
| B, of the class, on no list | 154 of 216 | 44, 43 | 111 of 172 |
| C, outside the class | 53 of 216 | 13, 11 | 42 of 203 |

On listed laws nearly every selected formula is within 0.2 and the verdict adds little; it separates the cases off the lists.

**Rules that try the listed forms first** (`--part tables`; `exploratory.md`, Q3; `experiments/phase36/listfirst/rules.jsonl`). A rule has stages, each of which selects from a pool (listed forms, searches, or all the candidates) and reports the selection if it passes a gate (a level of the $J$ test, a distance from the spline, or both); if no stage reports, the estimate is the spline or, in a second set, the extended first step of §12.31. 34 families were tried, benchmarks included, with 1,306 settings in all. The constants of a family were chosen on the 2,016 samples of even seed index and the family scored on the 2,016 of odd index. The objective is the mean over nine cells (three regimes: homoskedastic with $n$ = 500, 1,000 and 2,000, a first-stage $R^2$ of 0.138 and 0.265, and heteroskedastic; by groups A, B and C) of the median error of the report over that of the spline, under two constraints: outside the class a formula farther than 0.2 is reported in at most 5% of the samples of each regime, and at least 90% of the reported formulas are within 0.2. The objective and the constraints were written before any table of a rule; the levels 0.7 and 0.9 of the $J$ gate were added after the first tables were read. The split guards the constants and not the choice of families. On the odd half:

- *A gate on the $J$ test alone does not protect outside the class.* With the listed form reported wherever its $J$ test does not reject, and the spline elsewhere, a formula farther than 0.2 is reported in 92% of the samples of laws outside the class at a level of 1%, 85% at 5%, 57% at 20%, 32% at 50%, 17% at 70% and 3% at 90%, in the regime in which the share is largest. The selection LT with no gate has an objective of 1.599.
- *With the distance as a second gate.* The listed form where its $J$ test does not reject at 1% and it is within 0.15 of the spline, and the distance rule elsewhere, against the distance rule alone:

| Odd half, three regimes | Listed form first, then the distance rule | Distance rule |
|---|---|---|
| Objective (median error over that of the spline) | 0.996 | 0.993 |
| A formula is reported: A, B, C | 63%, 18%, 9% | 41%, 18%, 4% |
| Reported formulas within 0.2 of the law | 96.8% of 444 | 98.4% of 307 |
| Outside the class, a formula farther than 0.2 reported (largest regime) | 2.6% | 1.3% |
| The true form reported, listed laws | 277 of 492 | 178 of 492 |
| Listed laws, two and three regressors, homoskedastic (204 samples): median function error | 0.067 | 0.080 |
| The same samples: median elasticity error | 0.109 | 0.143 |
| Outside the class: formulas reported, of which farther from the law than the spline | 45, 41 | 19, 16 |

- *What it buys and costs.* The two are level in function error by the objective; the report of the list-first rule is closer to the law than that of the distance rule in 99 samples and farther in 81. The gain is in the form and the elasticities on listed laws. The cost is outside the class, where it reports 26 more formulas, 25 of them farther from the law than the spline.
- *The family chosen on the even half* is another one (templates, then the library, then the searches, with the same two constants): 0.963 on the even half and 0.992 on the odd.

**The distance rule on the one-regressor evaluations** (`--part onereg`; `experiments/phase36/listfirst/onereg.jsonl`; `exploratory.md`, Q7). The distance rule was chosen after the evaluations with one regressor, and its verdict was not computed on them. The refitted formulas of three of them are saved, those of §12.16, §12.17 and §12.22. On their 2,924 samples (1,260, 512 and 1,152; 64 laws, 52 of them outside the class) the samples were drawn again, the first step of P was fitted, and the selection and the verdict of the distance rule, with the constants of §12.27, were computed from the saved candidates. These candidates come from searches on $y$ and the templates, without the library, so this is the distance rule on the candidates of the earlier procedure and not on those of P.

| Laws | Samples | Distance verdict positive, of which within 0.2 | Verdict of those evaluations positive, of which within 0.2 |
|---|---|---|---|
| A, listed | 348 | 227, 227 | 186, 183 |
| B, of the class, on no list | 416 | 108, 108 | 159, 153 |
| C, outside the class | 2,160 | 255, 252 | 512, 432 |
| All | 2,924 | 590, 587 | 857, 768 |

Outside the class the formula with a positive distance verdict is within 0.2 in all but three cases, and the spline is closer to the law than the formula in 239 of the 255. With the control-function baseline of those evaluations in the place of the first step of P, the verdict is positive in 584 samples and right in 584. The evaluations of §12.11 and §12.13 to §12.15 were not recomputed: their records do not hold the refitted constants.

**The strength of the instruments in conventional units** (`experiments/phase36_strength.py`; `experiments/phase36/strength/samples.jsonl`, `cells.jsonl`, [`strength.md`](experiments/phase36/strength/strength.md); descriptive). The $F$ reported in §12.23 to §12.31 is that of $\log X_j$ on the whole instrument basis of P, whose 7 to 34 columns divide the statistic that applied work would report on the linear instruments. The 4,032 samples were drawn again from their seeds; the $F$ on the basis equals that of the records in all. Medians at two regressors and $n = 1000$:

| First-stage $R^2$ | Concentration parameter per regressor | $F$ on the own linear instrument | Cragg–Donald, linear instruments | $F$ on the basis |
|---|---|---|---|---|
| 0.500 | 1,000 | 1,004.1 | 461.3 | 67.9 |
| 0.265 | 360 | 357.9 | 160.6 | 24.9 |
| 0.138 | 160 | 162.3 | 69.5 | 11.8 |
| 0.059 | 62.5 | 61.3 | 24.7 | 5.0 |
| 0.022 | 22.5 | 22.6 | 7.8 | 2.4 |

The evaluations show the procedure to work at the first level and to fail at the four others (§12.24), so it fails at strengths that the usual thresholds call strong, and only the last is near them. With three regressors at $n = 1000$ and an $R^2$ of 0.5 the Cragg–Donald statistic is 291.2 and the $F$ on the basis 40.9. No design has two regressors and a concentration parameter between 500 and 1,000, so where the function of P begins to be more accurate than its first step is not located more closely than that. In the application of §12.25 (`--part enigh`; `enigh.jsonl`; all households, $n$ = 32,007 in 9,003 sampling units), where household size is exogenous and partialled out, the linear wage instrument has a partial $R^2$ of 0.253 and an $F$ of 10,860, or 2,503 with the variance clustered by sampling unit.

**Intervals for an elasticity after the selection** (`experiments/phase36_inference.py`; `experiments/phase36/inference/split.jsonl`, [`results.md`](experiments/phase36/inference/results.md)). One half of a sample selects a form by the criterion of P among the library, short-listed on that half, and the templates; the constants are estimated on the other half, and an elasticity gets a delta-method interval with a variance that is robust to a wrong form and to heteroskedasticity. The search formulas of the records were found on the full sample and are left out, except in a set that is marked as contaminated. 168 samples, drawn again from their seeds: 108 of listed laws ($n$ = 1,000, 2,000 and 4,000, one to three regressors), 27 of group B, 9 of group C and 24 of listed laws under the four weaker levels of the instruments. Each sample gives two directions of the split and one elasticity per regressor. Standard errors, with the samples as clusters, are in parentheses; the intervals are nominal 95% for the elasticity at the median point.

| Samples | Intervals | Cover the elasticity of the law |
|---|---|---|
| Listed laws, all | 432 | 86 (2)% |
| Listed laws, the true form selected, smooth | 199 | 94 (2)% |
| Listed laws, another form selected | 115 | 66 (5)% |
| Laws of the class on no list | 103 | 33 (5)% |
| Laws outside the class | 36 | 17 (10)% |
| Listed laws, first-stage $R^2$ of 0.265 | – | 91 (9)% |
| Listed laws, first-stage $R^2$ of 0.138, 0.059 and 0.022 | – | 68%, 67%, 73% |

- *What the interval is for.* Over all the samples, where the selected form is not the true one the interval covers the value to which that form converges in 93 (2)% of 312 intervals and the elasticity of the law in 49 (4)%. It is an interval for the elasticity of the selected form, and it is one for the law only where the form is the law's, which the data do not show.
- *How often the form is right.* On a half the selection finds the true form in 317 of the 432 intervals of listed laws. Coverage by sample size ($n$ = 1,000, 2,000 and 4,000) is 75, 83 and 88% with one regressor, 94, 96 and 90% with two, and 72, 83 and 92% with three. Averaging the two directions gives 83 (3)%.
- *Forms with a maximum or a minimum.* The elasticity at a point jumps with the constants, the delta method does not apply, and the interval has length zero in most cases.
- *A test on the estimation half.* Over the elasticities at the median point and on average, the intervals of listed laws cover in 88 (2)% where the $J$ test on the estimation half does not reject and in 69 (7)% where it does; over all the samples in 84 (2)% and 49 (4)%. It helps and does not restore the level.
- *The split costs more than it buys on listed laws.* With the selection and the estimate on the same full sample, the listed selection is the true form in 197 of 216 intervals and the interval covers in 91 (2)%, with a median length of 0.052 against 0.075 for the split. With the searches among the candidates it covers in 71 (4)%, and at the true form without selection in 96 (2)%.
- *The variance formula* (`--part verify --reps 200`; `verify.jsonl`; `results.md`, section 11). On 200 new draws in each of five configurations at $n = 1000$ the mean robust standard error is 0.95 to 1.07 of the standard deviation of the estimates for a true form with one, two and three regressors, and the interval covers the law in 92.5, 96.5 and 93.0% of the draws. For a wrong form with one regressor the ratio is 0.98; for a wrong form with two it is 0.78, and the interval covers the mean of its own estimates in 86.5% of the draws, where the usual sandwich variance gives 0.55 and 74.0%.
- *Length.* Against a pairs bootstrap of the control-function spline, on nine samples with 60 resamples each, the split-sample interval is shorter at two and three regressors (0.075 and 0.058 against 0.214 and 0.209) and about as long at one (0.120 against 0.133). The bootstrap intervals are not known to be valid and are a yardstick of length only.

The paper reports no interval for a quantity of a selected formula, and nothing here supports one for the law.

**One procedure with the control function.** The parts above keep the GMM selection of the earlier sections. The last part of the phase replaces it. Under the control-function condition the outcome is a regression on the regressors and the first-stage residuals, so a candidate formula can be fitted by nonlinear least squares with the spline of the residuals beside it. `symiv.formula_cf.fit_formula` does this in six steps: the control-function spline; the candidates (forty library forms, the templates and three searches); the fit of each; the smallest BIC; two tests at 5%, the lack of fit against the spline and a $J$ test of the moments of the instruments; and the report, the formula if neither rejects and the spline otherwise.

- *The estimator* ([`exploratory.md`](experiments/phase36/pcf/exploratory.md)). In the homoskedastic samples of Phase 26, 540 per group, the median function error of the selected formula, before any test, is 0.026 on listed laws, 0.064 on laws of the class on no list and 0.226 outside the class; that of the spline is 0.071, 0.183 and 0.113, and that of P 0.081, 0.139 and 0.293. With a heteroskedastic first stage the control-function condition fails, and both the formula and the spline are biased.
- *The size of the tests* (`lfg_size.txt`). A lack-of-fit test that takes the first-stage residuals as data rejects the true form at a nominal 5% in 19.4% of the 540 homoskedastic samples of listed laws and in 23.5% of those on no list. With the estimation of the first stage in the variance the rates are 4.4% and 2.6%, and those of the $J$ test 3.5% and 3.1%.
- *The rehearsal* ([`exploratory.md`](experiments/phase36/formula/exploratory.md)). In the homoskedastic samples a formula is reported in 133 of 144 samples of listed laws, 103 of 144 on no list and 6 of 144 outside the class, and it is within 0.2 of the law in 132, 97 and 3 of them. In the two designs with strong heteroskedasticity no formula is reported in any of 216 samples; in the design with weak heteroskedasticity one is reported in 23 of 108, within 0.2 in 15.
- *Intervals* ([`boot_pcf.md`](experiments/phase36/inference/boot_pcf.md)). Over the formulas that the two tests let through, the 95% interval for the elasticity at the median point that repeats the selection among five forms in each of 199 resamples covers the law in 119 of 122 cases on listed laws and 96 of 105 on no list; the delta method, which takes the form as given, in 93% and 70%. Where the control-function condition fails neither does.
- *The Engel curves, post hoc* ([`summary.md`](experiments/phase36/enigh/summary.md)). On all 32,007 households a formula is reported for one share of eight, food away from home; for the other seven both tests reject the selected formula. On the halves three of sixteen formulas are reported. The Anderson-Rubin test on the other half rejects 13 of the 16 formulas and 11 of the 16 splines. Over the interior households the seven rejected formulas are 0.07 to 0.37 points of the budget from the spline in root mean square ([`boot.md`](experiments/phase36/enigh/boot.md)). With expenditure per head held at its median, a fifth member lowers the share of food at home by 2.4 points by the formula and 2.9 by the spline ([`size.md`](experiments/phase36/enigh/size.md)).

The procedure was built on these samples, and the levels of its tests and its interval were settled with them in view.

**What this does not show.** Whether a list-first rule, or any interval, works on samples that were not read, or on other laws: the same 27 laws are on both halves of the split by seed index. Whether the thresholds of 1% and 0.15 hold elsewhere. How the intervals behave at $n$ = 250 and 500, with a heteroskedastic error, off the lists under weaker instruments, outside the class at other sizes than 2,000, or on the samples of §12.27, §12.28 and §12.31: none of these was run.

Records: `experiments/phase36/listfirst/` (`pairs.jsonl`, one line per sample of groups A and B, 2,688; `onereg.jsonl`, one line per one-regressor sample, 3,084, of which the 160 of the grid `rep` of §12.16 do not enter the tables; `rules.jsonl`, one line per setting of a rule and fallback, 1,306; `exploratory.md`), `experiments/phase36/strength/` (`samples.jsonl`, 4,032; `cells.jsonl`, 64; `enigh.jsonl`, 3; `strength.md`) and `experiments/phase36/inference/` (`split.jsonl`, one line per sample, 168; `verify.jsonl`, one per draw and configuration, 1,000; `pseudo.jsonl`, 699; `boot.jsonl`, 9; `flags.jsonl`, 168; `results.md`). The first two are in commit `cce9fd4` and the third in `ec53be8`. No record has an error except four of the 699 in `pseudo.jsonl` (searches for the value to which a form converges that failed; the report leaves them out). The run of the intervals took 7,450 s with 2 workers (4.10 worker-hours); the other times are in REPLICATION.md §3.3. The paper reports the mechanism and the bootstrap in its Section 6.1, the strength in its Section 6.4 and Table S101 of the supplement, the $J$ test in its Section 7.1, the base rates in its Section 7.2, and the one-regressor recomputation, the list-first rules and the intervals in its Section 7.6.

## 13. Code

For referees and replicators, [REPLICATION.md](REPLICATION.md) has the exact software versions (`replication/requirements-frozen.txt`, the Julia manifest), the data provenance with checksums, the measured runtime of every step, the seeds and what reproduces exactly, a table-to-script map for every result in §12, and the scripts that rerun the whole chain.

```
src/symiv/
  dgp/            laws and designs D1-D6 and D9 (§8.1, §8.2)
  criteria/       instrument bases, Nystrom features, the criterion ||A'r||^2 / n (§6.2)
  gmm.py          GMM refit with bounded constants; Hansen's J with the pilot robust weight (pilot_weight) or the
                  candidate's own two-step weight (§6.3)
  selection.py    MMSC selection over the Pareto front (defaults: pilot robust weight, structure term 0.5);
                  least-squares selection for plain SR (§6.3)
  selection2.py   the distance rule: the criterion with 50 ln(n) times the squared distance from the control-function
                  first step (select2), its verdict (verdict2) and the original rule on the same records (§12.27 to §12.29)
  extcf.py        the extended first step: the products of first-stage residuals and instruments, the LM test of them
                  in the control-function regression (LEVEL_LM = 1e-4), the regression with them among its controls,
                  and the estimate reported behind the test (report3); a recorded variant (report4) (§12.31); defined
                  when every regressor is endogenous (the form adapted to an exogenous regressor is in
                  experiments/phase35_enigh2_extcf.py, §12.32)
  recovery.py     form recovery, with the constants of a law counted on its tree, and SRBench's SymPy check (§8.1)
  metrics.py      function, extrapolation and elasticity errors; implied constants (§8.1)
  diagnostics.py  success / search failure / statistical failure (§7)
  identification.py  after selection: first-stage F, AR intervals, the formula confidence set and a verdict (§6.4)
  reduced_form.py    a reduced-form check of the selected formula under a control-function condition: the deviation and
                  its Wald statistic; one regressor (§6.4, §12.14)
  reduced_form_stable.py    the same check computed stably (the same estimand, other arithmetic); used for sensitivity
                  counts only, the evaluations use reduced_form.py (§12.21)
  reduced_form_weighted.py  the same check with observation weights (survey expansion factors) (§12.19)
  envelope.py     the range of a functional over the constants of one form that a test does not reject, by constrained
                  optimization; an inner approximation (§12.18, §12.19)
  domain.py       domain checks of a fitted formula on an interval: poles, invalid operations, shares outside [0, 1],
                  kinks of max/min terms (§12.19)
  rank_guard.py   a rank safeguard for discrete instruments: candidates that the moments cannot test (§12.19)
  derived_seeds.py  a seed for each sample, from the SHA-256 digest of its labels (§12.22 to §12.25, §12.27, §12.28)
  elasticity.py   the elasticity by a central difference in log x (§12.22)
  dgp/multi.py, criteria/multi.py, templates_multi.py, metrics_multi.py, reduced_form_multi.py
                  the simulator, the instrument basis, the eight templates, the errors of the function, its derivatives
                  and its elasticities, and the reduced-form check, for one to three regressors (§12.23, §12.24)
  library_compose.py  the compositional library of univariate blocks combined by sum, product, CES, min or max (73,
                  245 and 1,715 forms at d = 1, 2, 3); library_screen.py, its two-stage pre-screen for d = 3 (§12.23)
  procedure.py    fit_p: the procedure P in one call, with exogenous regressors and clustered moments; the selected
                  formula, its verdict, every candidate, the forms not rejected and functionals over them (§12.23, §12.25)
  templates.py    a fixed library of 11 economic shapes, scored as candidates like any formula (§11, §12.6)
  search.py       PySR wrappers; the loss is julia/moment_loss.jl (§6.6)
  baselines/      Phase 3: fixed_form (oracle and wrong-form IV), npiv (sieve 2SLS, KIV), deepiv (torch),
                  library_iv, distill (NPIV -> PySR), control_function (template SR), srit (SRIT-style);
                  Phase 18: mliv (a tuned kernel IV, an RKHS minimax estimator, DeepIV under one signature; §12.17);
                  Phase 25: multi (the baselines for several regressors and the control-function first step of P; §12.23);
                  Phase 28: multi_exog (that first step with exogenous regressors; §12.25)
experiments/
  smoke_pysr.py   one end-to-end run, plain PySR vs. symbolic IV
  phase2.py       Phase 2 Monte Carlo (resumable); phase2_report.py writes phase2/summary.md
  phase3.py       Phase 3 baselines (resumable, shardable); phase3_report.py writes phase3/summary.md
  phase4.py       Phase 4 searches: saves every Pareto front (grids breadth, nscale, nomax, cf, headline; resumable, shardable)
  phase4_analysis.py  selection rules and metrics on the saved fronts (pure Python, parallel); --separation for §7
  phase4_report.py    phase4/summary.md and figures (matplotlib, light and dark)
  phase5_inference.py Phase 5: inference after selection on fresh samples (Theorem 1 (iii)); reuses the Phase 4 fronts
  phase5_split.py     Phase 5: candidates from one sample, selection on another (Corollary 2.3)
  phase5_identification.py  Phase 5: the identification diagnostic on every Phase 4 breadth run (Proposition 5)
  phase5_discrete.py  Phase 5: a four-constant formula against four moments in D4 (Proposition 4); writes phase5/discrete.md
  phase5_report.py    phase5/summary.md
  phase6_simulated.py Phase 6: demand with a cost shifter (D6) and backward-bending labour supply (§8.2): search, analysis, report
  phase6_ak.py        Phase 6: the Angrist–Krueger stress test on the 1980 census extract (§8.3)
  phase6_engel.py     Phase 6: Engel curves on the FES 1995 extract, 7 shares x 3 subsamples; --synthetic runs a self-test (§8.3)
  phase7_budget.py    Before the paper: a larger search budget and the template library on the 3-constant and threshold laws (§12.6)
  phase8_commonscale.py  Phase 8: five versions of the selection statistic on the saved Phase 4 fronts (§12.7)
  phase8_hetero.py    Phase 8: the same comparison under conditionally heteroskedastic errors: search, analysis, report (§12.7)
  phase8_sandwich.py  Phase 8: the estimated weight against its limit on the 360 runs of the heteroskedastic design, no searches (§12.7)
  phase9.py           Phase 9: the method as presented on the main grid, across instrument strengths and on held-out laws and designs: search, analysis, report (§12.8)
  phase10_enigh.py    Phase 10: Engel curves on ENIGH 2022, 8 shares x 3 subsamples, clustered by primary sampling unit; --holdout runs the half-sample check (§12.9)
  phase10_oj.py       Phase 10: the shape of demand for orange juice at Dominick's, 11 products x 2 sets of controls, clustered by week (§12.9)
  phase11_checks.py   Phase 11: the ENIGH figure and the checks of the tests and of the selection on the saved searches of Phase 10 (§12.10)
  phase11_arms.py     Phase 11: five candidate sets under the rule of the method on the saved searches of Phase 9; Wilson intervals (§12.10)
  phase11_calibrated.py  Phase 11: a simulation calibrated to the ENIGH food-at-home sample: the S tests (part A) and the whole method (part B) (§12.10)
  phase11_rerun.py    Phase 11: Phases 2 and 3 again with every front saved and both selection rules; phase11_rerun_report.py writes phase11/rerun.md (§12.10)
  phase11_oj.py       Phase 11: the orange-juice application again with every front and scored candidate saved; both BIC terms (§12.10)
  phase12.py          Phase 12: the confirmatory evaluation, specified before its data: --part laws (the random laws), search, compute (six candidate sets on each saved search), report (§12.11)
  phase12_report.py   Phase 12: the tables of phase12/summary.md (called by phase12.py --part report)
  phase12_inference.py  Phase 12: the selected formula estimated on an independent sample, right or wrong; --report writes phase12/inference.md (§12.11)
  phase12_oracle.py   Phase 12: coverage of the same intervals for the law's own form; writes phase12/oracle.md (§12.11)
  phase12_tables.py   Phase 12: writes the rows of the paper's confirmatory tables into paper/sections/confirmatory.tex, and phase12/facts.json
  phase12_enigh.py    Phase 12: ENIGH food at home across numbers of instruments and household sizes, on the saved candidates (§12.11)
  phase12_apps.py     Phase 12: the applications selected again with the plain front and the templates from the saved searches: --part run, report (§12.11)
  phase12_ak.py       Phase 12: the Angrist–Krueger stress test again with one new plain search and the templates (§12.11)
  phase13_decomp.py   Phase 13: the three outcomes of the confirmatory evaluation kept apart, counted from phase12/arms.jsonl; writes phase13/decomp.md (§12.12)
  phase13_band.py     Phase 13: a uniform band around the sieve-2SLS curve of every one-regressor run of Phase 12: --variant cv, Jplus2 or J10; --report writes phase13/band.md (§12.12)
  phase13_untrimmed.py  Phase 13: the report of Phase 12 with the distance between formulas computed without trimming; --report writes phase13/untrimmed.md (§12.12)
  phase13_selfcheck.py  Phase 13: the S-minimizing fit of the selected form and the fit the selection scored, against the report's reference function; --report writes phase13/selfcheck.md (§12.12)
  phase13_poolreport.py  Phase 13: the identification report computed for the pool on the one-regressor runs of Phase 12; --report writes phase13/poolreport.md (§12.12)
  phase13_plainsr.py  Phase 13: the formula PySR itself picks from its squared-error front, scored against the law on the 748 runs of Phase 12; writes phase13/plainsr.md (§12.12)
  phase13_formulaband.py  Phase 13: the envelope of the formula confidence set as a band for the function; --report writes phase13/formulaband.md (§12.12)
  phase13_weight.py   Phase 13: recovery of the form at other weights of the structure term, recounted from phase12/arms.jsonl; writes phase13/weight.md (§12.12)
  phase13_reruns.py   Phase 13: the plain search of 152 runs of Phase 12 repeated three times and scored as the method; --report writes phase13/reruns.md (§12.12)
  phase13_fullset.py  Phase 13: the verdict of the report over the whole accepted set (every accepted constant of every accepted form, sampled; a grid benchmark for two constants); --report writes phase13/fullset.md (§12.12)
  phase13_conditions.py  Phase 13: conditions of the theory on the runs (--part conditions), the report with the unguarded S statistic (--part unguarded), the rates by law; --report writes phase13/conditions.md (§12.12)
  phase13_guards.py   Phase 13: each guard of the S statistic removed alone on 12 runs; writes phase13/guards.md (§12.12)
  phase13_union.py    Phase 13: the fronts of the four searches of the 152 runs pooled and scored once as the method; --report writes phase13/union.md (§12.12)
  phase14.py          Phase 14: the second evaluation, specified in its docstring before its data: --part laws (the laws), run (708 searches and their scoring), analyse, report; --part count prints the design (§12.13)
  phase14_tables.py   Phase 14: writes the tables of the laws, paper/sections/second-laws.tex and second-newlaws.tex, from phase14/laws.json, and the three tables of the results from phase14/analysis.jsonl
  phase15.py          Phase 15: the third evaluation, specified in its docstring before its data: --part laws (the laws), run (512 searches and their scoring), analyse (the reduced-form check and the errors), report; --part count prints the design (§12.14)
  phase15_tables.py   Phase 15: writes the table of the laws and the table of the results, paper/sections/third-laws.tex and third-results.tex, from phase15/laws.json and phase15/analysis.jsonl
  phase15_exploration.py  Phase 15: the reduced-form check on the saved one-regressor runs of Phases 12 and 14, on which the rule was chosen; exploratory; writes phase15/exploration.jsonl and exploration.md (§12.14)
  phase15_enigh.py    Phase 15: the reduced-form check on the 24 ENIGH selections of phase12/apps_enigh.jsonl; not pre-specified; writes phase15/enigh_check.json and enigh_check.md (§12.14)
  phase16.py          Phase 16: the fourth evaluation, specified in its docstring before its data: --part run (384 searches and their scoring, on the laws of phase15/laws.json), analyse (the reduced-form check and the errors), report; --part count prints the design (§12.15)
  phase16_tables.py   Phase 16: writes the table of the results, paper/sections/fourth-results.tex, from phase16/analysis.jsonl
  phase17.py          Phase 17: the fifth evaluation, specified in its docstring before its data: --part laws (the 32 laws), run (1,420 searches and their scoring, 320 of them with a distilled front), analyse (the reduced-form check, four baselines, the other candidate sets, the whole-set verdict), report; --part count prints the design (§12.16)
  phase17_size.py     Phase 17: the rejection rate of the true form by the statistic of the report, with each guard removed, on 16,000 samples; --part run, report; writes phase17/size.jsonl and size.md (§12.16)
  phase17_sensitivity.py  Phase 17: the saved fronts of 320 runs scored again with K, w or C changed; --part run, report; writes phase17/sensitivity.jsonl and sensitivity.md (§12.16)
  phase17_enigh.py    Phase 17: functionals of the food-at-home Engel curve on ENIGH 2022 across the accepted forms, with survey weights and by household composition; not pre-specified; --part search, analyse, report; writes phase17/enigh_use.json and enigh_use.md (§12.16)
  phase17_tables.py   Phase 17: writes the tables of the laws and of the results, paper/sections/fifth-*.tex, from phase17/laws.json, analysis.jsonl, size.md, sensitivity.md and enigh_use.md
  phase18.py          Phase 18: the sixth evaluation, specified in its docstring before its data: --part laws (the 28 drawn laws), run (2,560 searches and the scoring of every candidate set), analyse (six baselines, the errors, the whole-set verdicts, the stability of three searches), report; --part count prints the design (§12.17)
  phase18_baselines_trial.py  Phase 18: the baselines of symiv.baselines.mliv against those of Phase 17 on trial seeds; not pre-specified, not a result; --part count, run, report; writes phase18/trial/baselines.jsonl and baselines.md
  phase18_expectations.py  Phase 18: the fifteen expectations scored from the records as they are worded, every reading computed; --part stable (the stable check on every sample; phase18/stable_check.jsonl), report (phase18/expectations.md) (§12.17)
  phase18_byseed.py   Phase 18: the three primary outcomes by seed, and the distinct draws in the records of every evaluation; not pre-specified; writes phase18/byseed.md (§12.17)
  phase19_common.py   Phase 19, shared code: the audit subset (216 runs of Phase 17), the report taken apart step by step, the audited minimizations, the calibrated critical value
  phase19_stat.py     Phase 19: the conventional, the guarded and the calibrated statistic; --part sets (the 216 saved runs; not pre-specified), size (size and power on 4,800 new samples; pre-specified), report; writes phase19/stat_sets.jsonl, stat_size.jsonl and stat.md (§12.18)
  phase19_fullset.py  Phase 19: the positive verdict over all accepted constants of the accepted forms, on the 216 runs; not pre-specified; --part run, report; writes phase19/fullset.jsonl and fullset.md (§12.18)
  phase19_audit.py    Phase 19: the minima of S and J searched again with many starts and differential evolution, on the 216 runs; not pre-specified as an evaluation; --part count, run, report; writes phase19/audit.jsonl and audit.md (§12.18)
  phase20_common.py   Phase 20, shared code for the ENIGH food-at-home sample
  phase20_stability.py  Phase 20: five unseeded searches on the ENIGH sample, each analysed, and their pool; --part search, run, report; writes phase20/stability_fronts.json, stability.jsonl and stability.md (§12.19)
  phase20_weighted.py   Phase 20: survey weights in the search, the moments and the check, and two bootstrap schemes; --part search, run, report; writes phase20/weighted_front.json, weighted.jsonl and weighted.md (§12.19)
  phase20_exclusion.py  Phase 20: a bounded violation of the exclusion restriction; --part run, quad, report; writes phase20/exclusion.jsonl, exclusion_quad.jsonl and exclusion.md (§12.19)
  phase20_uncertainty.py  Phase 20: four uncertainty summaries of the share and the elasticity, the range over all accepted constants of the pooled forms, the sieve by its number of splines; --part run, report; writes phase20/uncertainty.jsonl and uncertainty.md (§12.19)
  phase20_domain.py   Phase 20: the domain check of every formula that the applications report; --part run, report; writes phase20/domain.jsonl and domain.md (§12.19)
  phase20_oj.py       Phase 20: the orange-juice demand under five covariance estimators, and an audit of its rejections; --part run, audit, report; writes phase20/oj.jsonl, oj_audit.jsonl and oj.md (§12.19)
  phase20_rank.py     Phase 20: the rank safeguard on the schooling application, a demonstration and 60 saved runs of D4; --part run, report; writes phase20/rank.jsonl and rank.md (§12.19)
  phase20_figure.py   Phase 20: the figure of the non-rejected forms of the Engel curve; --part figure, report; writes paper/figures/enigh_food_forms.pdf, phase20/enigh_food_forms.png, figure.json and figure.md (§12.19)
  phase21_reanalysis.py  Phase 21: the records of the first five evaluations counted again (templates alone, the verdict by law, selective risk, the fallback rule, other error measures); not pre-specified; --part check, metrics, tplreport, verify, report; writes phase21/metrics.jsonl, tplreport.jsonl, summary.md and bylaw.md (§12.20)
  phase21_chronology.py  Phase 21: what each evaluation fixed before its data, and which headline numbers were pre-specified, from the git history and the run logs; writes phase21/chronology.md (§12.20)
  phase22_stable.py   Phase 22: the stable reduced-form check on every saved run that reports the check; --part count, run (stops at a time budget; relaunch until complete), report; writes phase22_checks/stable.jsonl and stable.md (§12.21)
  phase22_checks/     Phase 22: defect_a_cf_deviation.py and defect_a_report.py (the check as coded against permuted rows and stable variants, on the 1,420 runs of Phase 17), defect_b_ar_pinv.py (the pseudo-inverse of the S statistic on saved runs), and their records (§12.21)
  phase24.py          Phase 24: the replication of the sixth evaluation with independent draws, specified in its docstring before its data: --part check, run, analyse, report, expectations, known (the scoring on the records of Phase 18); --part count prints the design (§12.22)
  phase25_*.py        Phase 25: trials on trial seeds, not results: phase25_common.py (shared code), phase25_trial.py, phase25_pensieve.py, phase25_generation.py, phase25_selection.py; they write phase25/trial/
  phase26.py          Phase 26: the evaluation over d and n, specified in its docstring before its data: --part laws, check, run, analyse, report, figures, expectations; --part count prints the design; --trial on trial seeds (§12.23)
  phase27.py          Phase 27: the evaluation over instrument strength, by the code of phase26.py, specified in its docstring before any search: --part check, run, analyse, report, figures, expectations (§12.24)
  phase26_tables.py   Phases 26 and 27: writes the tables of the paper, paper/tables/curves_*.tex, curve_pi.tex and supp_curves_*.tex, from their analysis records
  phase36_arms_table.py  the arms of Phase 26 on listed laws (P, LT, T, the spline, the oracle): writes paper/tables/curves_arms.tex from phase26/analysis.jsonl and prints the pooled counts (§12.23)
  phase28_enigh2.py   Phase 28: Engel curves with two regressors on ENIGH 2022, specified in its docstring before its run: --part count, run, analyse, report; --rows and --out for the smoke tests (§12.25)
  phase28_tables.py   Phase 28: writes the tables of the paper, paper/tables/enigh2_main.tex and supp_enigh2_*.tex, from its records
  phase28_figure.py   Phase 28: the figure of food at home, not fixed in advance; writes paper/figures/enigh2_food.pdf, phase28/enigh2_food.png and phase28/figure.json (§12.25)
  phase29_candidates.py  Phase 29: every candidate of P in the runs of Phases 26 and 27 with its errors and its distance from the first step; not pre-specified; --part records, verify, S; writes phase29/candidates.jsonl (committed as candidates.jsonl.gz) and verify.jsonl (§12.26)
  phase29_rules.py    Phase 29: selection rules and verdicts explored on those records; exploratory, prints its tables and writes no file (§12.26)
  phase30.py          Phase 30: the distance rule (symiv.selection2) on new samples, by the code of phase26.py and phase29_candidates.py, specified in its docstring before its samples were drawn: --part count, exploratory, check, run, analysis; --trial on trial seeds (§12.27)
  phase31.py          Phase 31: the same rule, unchanged, on new samples of the heteroskedastic cell, by the code of phase30.py, specified in its docstring before its samples were drawn: --part count, exploratory, check, run, analysis; --trial on trial seeds (§12.28)
  phase32_enigh2_distance.py  Phase 32: the same rule applied after the fact to the saved candidates of Phase 28; post hoc, not pre-specified; no search; --part records, report (§12.29)
  phase33_explore.py  Phase 33: exploration on the used samples of Phases 26, 27, 30 and 31 of what to report where the distance verdict is withheld; not pre-specified, not evidence; no search; --part diag, lm2, nonpar, rules (§12.30)
  phase34.py          Phase 34: the extended first step behind a test (symiv.extcf) on new samples, the first step alone (Part N) and with P by the code of phase30.py (Part F), specified in its docstring before its samples were drawn: --part count, exploratory, check, runN, run, analysis; --trial on trial seeds (§12.31)
  phase35_enigh2_extcf.py  Phase 35: the extended first step, in a form adapted to an exogenous regressor (fit_extended_exog), applied after the fact to the 24 runs of Phase 28; post hoc, not pre-specified; no search; --part check (whether the rule applies as it is), null (the adapted test where the condition holds, on the application's design), toy (a toy design at small noise), nullreport, records --adapted, report (§12.32)
  phase36_listfirst.py  Phase 36: rules that try the listed forms first, on the candidate records of Phases 26, 27, 30, 31 and 34, and the distance rule on the saved candidates of Phases 17, 18 and 24; not pre-specified, not evidence; no search; --part load, pairs, onereg, tables (§12.33)
  phase36_strength.py  Phase 36: first-stage statistics in conventional units of the 4,032 samples of Phases 26, 27, 30, 31 and 34, drawn again from their seeds, and of the sample of Phase 28; descriptive; --part run, enigh, report (§12.33)
  phase36_strength_table.py  Phase 36: writes paper/tables/supp_strength.tex from phase36/strength/cells.jsonl (§12.33)
  phase36_inference.py  Phase 36: split-sample intervals for elasticities after the selection of a form, on 168 samples of Phases 26 and 27; not pre-specified, not evidence; no search; --part run, verify, pseudo, boot, flags, report; --part count prints the order of the run (§12.33)
  fetch_data.py       downloads the four public application files into data/ (§8.3)
  phase2/ ... phase36/, phase22_checks/  one JSON record per run or unit, and the reports (.md); phase36/ has them in its folders listfirst/, strength/ and inference/; phase12/DECISION.md is the rule that names the method; the trial folders hold runs on trial seeds, and phase25/ holds only trials
tests/            pytest; `pytest -m julia` runs the PySR tests, `pytest -m slow` the two DeepIV training tests and five tests of
                  test_procedure.py; test_extcf.py has the twelve tests of the extended first step (§12.31, §12.32)
THEORY.md         Phase 5: assumptions, theorems and proofs (§7)
lean/             Lean 4 + Mathlib formalization of the deterministic content of the theory: one file per result (except Lemma 2, Corollary 1.1 and Lemma 4(b), and Proposition 1.2 and Lemma 5, which are not machine-checked; §7) under SymbolicIV/, FORMALIZATION_PLAN.md, REPORT.md (the 7 GB build cache under lean/.lake is git-ignored)
data/             third-party application data, downloaded by fetch_data.py and git-ignored: ak91.dta, engel95.csv, enigh2022.csv, orangejuice_yx.csv (§8.3)
paper/            the working paper in two documents that refer to each other: main.tex (the paper) and supplement.tex
                  (numbered with an S), with preamble.tex, sections/*.tex, references.bib; build.cmd / build.sh build
                  main.pdf and supplement.pdf; SUBMISSION.md has the SSRN, MPRA and Zenodo steps; LICENSE.md (CC BY 4.0)
replication/      frozen Python and Julia environments, checksums of every result file, clear_results.py, run_all.cmd / .sh
jobs/             the long jobs of Phases 24 to 31, 34 and 36, each a .cmd chain and a .job.json; resume_all.ps1 starts at logon every
                  job that is neither finished nor running; README.md
REPLICATION.md    the replication guide; LICENSE (MIT), CITATION.cff and .zenodo.json at the root
```

**Setup** (tested with Python 3.12, PySR 2.6.0, SymbolicRegression.jl 2.5.1, Julia 1.11.9, Windows 11):

```
python -m venv .venv
.venv\Scripts\activate            # Windows; elsewhere: source .venv/bin/activate
pip install -e ".[search,dev]"   # add "deep" for DeepIV (torch; CPU wheel: --index-url https://download.pytorch.org/whl/cpu)
python -c "import pysr"           # first run installs Julia and SymbolicRegression.jl (several minutes)
pytest                            # pure-Python tests, minutes
pytest -m julia                   # PySR integration, about a minute
python experiments/smoke_pysr.py --design D1 --law power --n 2000
python experiments/phase2.py --part main          # about 2 hours; then --part sensitivity (about 45 min)
python experiments/phase2_report.py
python experiments/phase3.py --shard 0 --of 2     # and --shard 1 --of 2 in parallel, each with
                                                  # PYTHON_JULIACALL_THREADS=4; about 4 hours of wall time
python experiments/phase3_report.py
python experiments/phase4.py --grid breadth nscale nomax cf --shard 0 --of 2   # and --shard 1 --of 2 in parallel,
                                                  # each with PYTHON_JULIACALL_THREADS=4; about 6 hours of wall time
python experiments/phase4_analysis.py --workers 8               # about 3 h 20 min for all 1,098 fronts
python experiments/phase4_analysis.py --separation --workers 8  # about 25 minutes
python experiments/phase4_report.py
python experiments/phase5_inference.py --workers 8  # about 5 minutes; then phase5_split.py (4 minutes) and phase5_report.py
python experiments/phase5_identification.py --workers 8; python experiments/phase5_report.py           # about 40 minutes
python experiments/phase6_simulated.py --part search; then --part analyze --workers 8; --part report   # about 1.5 hours
python experiments/fetch_data.py                  # ak91.dta and engel95.csv into data/ (needs ".[apps]")
python experiments/phase6_ak.py; python experiments/phase6_engel.py --data data/engel95.csv            # about 45 minutes
python experiments/phase4.py --grid headline      # the paper's cells to 50 seeds: about 8 hours; then phase4_analysis.py,
                                                  # phase4_report.py, phase5_identification.py, phase5_report.py
python experiments/phase7_budget.py --part search; then --part analyze --workers 8; --part report      # about 6.5 hours
python experiments/phase8_commonscale.py --workers 8; then --report                                    # about 1 h 45 min
python experiments/phase8_hetero.py --part search; then --part analyze --workers 8; --part report      # about 3 h 40 min
python experiments/phase8_sandwich.py             # about 1 minute; no searches, regenerates the data of the 360 runs from their seeds
python experiments/phase9.py --part search; then --part analyze --workers 8; --part report             # about 9 hours
python experiments/phase12.py --part laws; then --part search                                          # 748 searches, about 4 h 40 min
python experiments/phase12.py --part compute --workers 6; then --part report                           # about 14 hours summed over the runs
python experiments/phase12_inference.py --workers 6; then --report; python experiments/phase12_oracle.py   # minutes
python experiments/phase12_enigh.py                                                                    # about 1 h 20 min; no searches
python experiments/phase12_apps.py --part run --workers 5; then --part report                          # about 1 h 40 min; no searches
python experiments/phase12_ak.py                                                                       # about 12 minutes; one search
python experiments/phase12_tables.py                                                                   # seconds; rewrites the table rows of the paper
python experiments/phase13_decomp.py                                                                   # seconds; a count over phase12/arms.jsonl
python experiments/phase13_band.py --workers 3; then --variant Jplus2 --workers 2; --variant J10 --workers 2; --report   # about a minute each; no searches
python experiments/phase13_untrimmed.py --workers 2; then --report                                     # 51 minutes; no searches
python experiments/phase13_selfcheck.py --workers 2; then --report                                     # minutes; no searches
python experiments/phase13_poolreport.py --workers 2; then --report                                    # about 1 h 50 min; no searches
python experiments/phase13_plainsr.py                                                                  # about 2 minutes; no searches
python experiments/phase13_formulaband.py --workers 2; then --report                                   # about 1 hour; no searches
python experiments/phase13_weight.py                                                                   # seconds; a recount from phase12/arms.jsonl
python experiments/phase13_reruns.py --workers 2; then --report                                        # 456 searches, 3.2 hours
python experiments/phase13_fullset.py --workers 2; then --report                                       # 1 h 38 min; no searches
python experiments/phase13_conditions.py --part conditions --workers 2; then --part unguarded --workers 2; --report   # 2.5 minutes and 1 hour; no searches
python experiments/phase13_guards.py                                                                   # about 10 minutes; no searches; after --part unguarded
python experiments/phase13_union.py --workers 2; then --report                                         # about 1 h 10 min; no searches; after phase13_reruns.py
python experiments/phase14.py --part laws                                                              # 27 minutes with 4 workers; seeded, gives the committed laws.json
python experiments/phase14.py --part run --workers 3; then --part analyse --workers 3; --part report   # 708 searches; times in REPLICATION.md §3.3
python experiments/phase14_tables.py                                                                   # seconds; writes the two tables of the laws of the paper
python experiments/phase15.py --part laws                                                              # seconds; seeded, gives the committed laws.json
python experiments/phase15.py --part run --workers 3                                                   # 512 searches, 3 h 34 min
python experiments/phase15.py --part analyse --workers 3; then --part report                           # 14 seconds; no searches
python experiments/phase15_tables.py                                                                   # seconds; writes the tables of the laws and of the results of the paper
python experiments/phase15_exploration.py --workers 3                                                  # 57 seconds; no searches; reads the records of phase12/ and phase14/
python experiments/phase15_enigh.py                                                                    # 28 seconds; no searches; needs data/enigh2022.csv and phase12/apps_enigh.jsonl
python experiments/phase16.py --part run --workers 3                                                   # 384 searches, 4 h 18 min; needs phase15/laws.json
python experiments/phase16.py --part analyse --workers 3; then --part report                           # 47 seconds; no searches
python experiments/phase16_tables.py                                                                   # seconds; writes the table of the results of the paper
python experiments/phase17.py --part laws                                                              # seconds; seeded, gives the committed laws.json
python experiments/phase17.py --part run --workers 3                                                   # 1,420 runs (1,740 searches), 15.0 h
python experiments/phase17.py --part analyse --workers 3; then --part report                           # 8 h 23 min; no searches
python experiments/phase17_size.py --part run --workers 1; then --part report                          # 8 h 23 min; no searches; reads no record
python experiments/phase17_sensitivity.py --part run --workers 3; then --part report                   # 1 h 30 min; no searches; reads phase17/runs.jsonl
python experiments/phase17_enigh.py --part search; then --part analyse; --part report                  # 4 min (three searches) and 33 min; needs data/enigh2022.csv, phase10/enigh.json and phase12/apps_enigh.jsonl
python experiments/phase17_tables.py                                                                   # seconds; writes the tables of the fifth evaluation of the paper
python experiments/phase18.py --part laws                                                              # 73 min with 3 workers; seeded, gives the committed laws.json
python experiments/phase18.py --part run --workers 3                                                   # 512 samples, 2,560 searches, 28.0 h
python experiments/phase18.py --part analyse --workers 3; then --part report                           # 68 min; no searches
python experiments/phase18_expectations.py --part stable; then --part report                           # 74 s; the expectations scored (needs symiv.reduced_form_stable)
python experiments/phase18_byseed.py                                                                   # seconds; the primary outcomes by seed
python experiments/phase19_stat.py --part sets --workers 3; --part size --workers 3; --part report     # 1 h and 5 h 17 min (10.56 worker-hours); no searches; sets reads phase17/runs.jsonl
python experiments/phase19_fullset.py --part run --workers 3; then --part report                       # 3.56 worker-hours; no searches
python experiments/phase19_audit.py --part run --workers 3; then --part report                         # 15.89 worker-hours; no searches
python experiments/phase20_stability.py --part search; --part run; --part report                       # five unseeded searches (about 8 min) and their analyses (about 1 h); needs data/enigh2022.csv
python experiments/phase20_weighted.py --part search; --part run --only analyse boot:UW; --part report # one search; the committed record has the bootstrap of one weighting cell
python experiments/phase20_exclusion.py --part run; --part quad --only lin:-1 lin:-2 sq:+1 sq:+2; --part report   # 117 min and 5 min; no searches
python experiments/phase20_uncertainty.py --part run; then --part report                               # 5.9 h summed over its units; after phase20_stability.py
python experiments/phase20_rank.py --part run; then --part report                                      # 24.5 min; needs data/ak91.dta
python experiments/phase20_oj.py --part run; --part audit                                              # 87 min and 4 min; needs data/orangejuice_yx.csv
python experiments/phase20_domain.py --part run; then --part report                                    # seconds; after the four scripts above it
python experiments/phase20_oj.py --part report; python experiments/phase20_figure.py --part figure; then --part report   # the figure of the paper
python experiments/phase21_reanalysis.py --part metrics; --part tplreport; --part report               # 335 s and 5 h 37 min; no searches; reads the records of §12.11 and §12.13 to §12.16
python experiments/phase21_chronology.py                                                               # reads the git history and logs/, so it does not reproduce on a fresh clone
python experiments/phase22_stable.py --part run; then --part report                                    # 22 min of computation; --part run stops at its budget (--budget), relaunch until complete
python experiments/phase24.py --part check; --part run --workers 2; --part analyse --workers 2          # 1,152 samples, 3,456 searches, 36.6 h; then 34 min, no searches
python experiments/phase24.py --part report; then --part expectations                                  # seconds
python experiments/phase26.py --part check; --part run --workers 4; --part analyse --workers 4          # 1,944 samples, 7,776 searches; times in REPLICATION.md §3.3
python experiments/phase26.py --part report; --part figures; --part expectations                       # seconds
python experiments/phase27.py --part check; --part run --workers 4; --part analyse --workers 4          # 432 samples, 1,296 searches; times in REPLICATION.md §3.3
python experiments/phase27.py --part report; --part figures; --part expectations                       # seconds; then phase26_tables.py writes the tables of both
python experiments/phase28_enigh2.py --part run --workers 1; --part analyse --workers 1; --part report # 24 runs, 72 searches, 14.4 h; then 9 min; needs data/enigh2022.csv
python experiments/phase28_tables.py; python experiments/phase28_figure.py                             # seconds; the tables and the figure of the paper
python experiments/phase29_candidates.py --part records --workers 3; python experiments/phase29_rules.py   # 2,376 samples, no searches, 1.7 h; then the exploratory tables, printed
python experiments/phase30.py --part check; --part run --workers 3; --part analysis                    # 792 samples, 2,376 searches, 21.8 h; the check and the analysis take seconds
python experiments/phase31.py --part check; --part run --workers 3; --part analysis                    # 216 samples, 648 searches, 8.7 h; the check and the analysis take seconds
python experiments/phase32_enigh2_distance.py --part records; --part report                             # post hoc; 24 runs of phase28, no searches, 95 s; needs data/enigh2022.csv
python experiments/phase33_explore.py --part diag --workers 2; --part lm2 --workers 2; --part nonpar --workers 2; --part rules   # exploratory, not evidence; 3,384 used samples and 756 draws, no searches; about 50 min and 12 min for the first two, the others not timed
python experiments/phase34.py --part check; --part runN --workers 3; --part run --workers 3; --part analysis   # 3,240 first-step samples in 8 min; 648 samples, 1,944 searches, 25.0 h; the check takes about a minute, the analysis seconds
python experiments/phase35_enigh2_extcf.py --part check; --part null --workers 2; --part toy; --part records --adapted; --part report   # post hoc; no searches; 1,200 calibration draws in about 25 min, 320 toy samples (not timed), then the 24 runs of phase28 in 52 s; needs data/enigh2022.csv and phase32/records.jsonl
python experiments/phase36_arms_table.py                                                               # reads phase26/analysis.jsonl; writes Table 2 of the paper
python experiments/phase36_strength.py --part run; --part enigh; --part report; python experiments/phase36_strength_table.py   # descriptive; 4,032 used samples, no searches; --part enigh needs data/enigh2022.csv; times in REPLICATION.md §3.3
python experiments/phase36_listfirst.py --part load; --part pairs; --part onereg; --part tables        # exploratory, not evidence; no searches; 77 s for the pairs, 1,402 s for the one-regressor samples, 213 s for the tables
python experiments/phase36_inference.py --part verify --reps 200; --part run --workers 2 --blocks 5; --part pseudo; --part boot; --part flags; --part report   # exploratory, not evidence; 168 used samples, no searches, 7,450 s; needs the plain file phase29/candidates.jsonl (gzip -dk)
```

The times are measured with 8 workers on the machine described in REPLICATION.md §3 (those of `phase12*.py`, `phase13*.py`, `phase14*.py`, `phase15*.py`, `phase16*.py`, `phase17*.py`, `phase18*.py`, `phase24.py`, `phase28_enigh2.py`, `phase29_candidates.py`, `phase30.py`, `phase31.py`, `phase33_explore.py`, `phase34.py`, `phase35_enigh2_extcf.py` and `phase36_inference.py` with the workers shown, and `phase36_listfirst.py` with one process; for the scripts of §12.18 to §12.21 the records give seconds per unit or worker-hours and not always the number of workers, as REPLICATION.md §3.3 says row by row), which has every step's time, including the applications and checks of §12.9 and §12.10, which are not listed here. The scripts of §12.1 and §12.2 (`phase2.py`, `phase3.py`) pin the selection rule those experiments were run with, the two-step statistic with BIC and no structure term, so that rerunning them reproduces their tables; every later script uses the defaults of `symiv.selection`.

Phase 4 runs for longer than a terminal session should be trusted with. On Windows, start each search as a detached process with logs, e.g. `Start-Process .venv\Scripts\python.exe -ArgumentList "-u","experiments\phase4.py",... -WindowStyle Hidden -RedirectStandardOutput experiments\phase4\logs\search-0.out.log -RedirectStandardError experiments\phase4\logs\search-0.err.log`; elsewhere use `nohup ... &`. Every script skips finished runs, so an interrupted job resumes where it stopped. `logs/` is git-ignored.

If the Julia install fails with `GitError ... could not find repository at ...\.julia\registries\General`, the user-wide Julia registry is corrupt. Move that folder **outside** `registries/` (Julia reads every folder in it) and rerun; a fresh registry is downloaded.

**Usage: the procedure P in one call** (`symiv.fit_p`, §12.23). The regressors must be positive; scale each so that its median is of order one, since the constants of a formula are bounded by 10. Given the saved searches of a run, `fit_p` reproduces it exactly; `tests/test_procedure.py` checks this on trial runs of the evaluation over $d$ and $n$ (every candidate, the selection, the report and the verdict) and on the selection of a test run of the two-regressor application.

```python
import numpy as np
from symiv import fit_p

# X: (n, d) regressors, y: (n,) outcome, Z: (n, q) instruments (an exogenous regressor is also a column of Z)
res = fit_p(X, y, Z, seed=1)             # exogenous=[j] for exogenous columns of X; cluster=labels for clustered moments
print(res.summary())                     # the selected formula, its verdict and the forms that the report does not reject
x = np.median(X, axis=0)
res.value(x), res.elasticities(x)        # the selected formula at the median point (kind="log" for an outcome in logs)
res.screen_range(lambda f: f.elasticities(x)[0])   # the range over the forms not rejected: a screen, not a confidence interval
saved = res.fronts                       # fit_p(X, y, Z, seed=1, fronts=saved) repeats the fit without searching again
```

**Usage of the components** (the one-regressor search scored by the moments, as in the earlier evaluations):

```python
from symiv import diagnose, gmm_criterion, select_mmsc, simulate
from symiv.search import fit_symbolic_iv, pareto_front

s = simulate("D1", "power", n=2000, seed=0)       # y, X, Z; s.law is the truth
crit = gmm_criterion(s.Z)                          # or mmr_criterion(s.Z)
model = fit_symbolic_iv(s.X, s.y, crit, niterations=40, maxsize=15)
exprs, complexities = pareto_front(model)
best = select_mmsc(exprs, s.X, s.y, crit, complexities=complexities).best
print(best.fitted_expr, diagnose(best, s.law, s.X, s.y, crit).outcome)
```

---

## References

**Nonparametric IV and conditional moments**
- Newey, W. & Powell, J. (2003). Instrumental variable estimation of nonparametric models. *Econometrica*. https://doi.org/10.1111/1468-0262.00459
- Hall, P. & Horowitz, J. (2005). Nonparametric methods for inference in the presence of instrumental variables. *Annals of Statistics*. https://doi.org/10.1214/009053605000000714
- Blundell, R., Chen, X. & Kristensen, D. (2007). Semi-nonparametric IV estimation of shape-invariant Engel curves. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2007.00808.x
- Chen, X. & Pouzo, D. (2012). Estimation of nonparametric conditional moment models with possibly nonsmooth generalized residuals. *Econometrica*. https://doi.org/10.3982/ecta7888
- Ai, C. & Chen, X. (2003). Efficient estimation of models with conditional moment restrictions containing unknown functions. *Econometrica*. https://doi.org/10.1111/1468-0262.00470
- Chen, X. & Christensen, T. (2018). Optimal sup-norm rates and uniform inference on nonlinear functionals of nonparametric IV regression. *Quantitative Economics* 9(1). https://doi.org/10.3982/QE722
- Chen, X. (2007). Large sample sieve estimation of semi-nonparametric models. *Handbook of Econometrics* 6B. https://doi.org/10.1016/S1573-4412(07)06076-X
- Domínguez, M. & Lobato, I. (2004). Consistent estimation of models defined by conditional moment restrictions. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2004.00545.x
- Newey, W., Powell, J. & Vella, F. (1999). Nonparametric estimation of triangular simultaneous equations models. *Econometrica*. https://doi.org/10.1111/1468-0262.00037
- Horowitz, J. (2006). Testing a parametric model against a nonparametric alternative with identification through instrumental variables. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2006.00670.x
- Chetverikov, D. & Wilhelm, D. (2017). Nonparametric instrumental variable estimation under monotonicity. *Econometrica*. https://doi.org/10.3982/ECTA13639
- Chernozhukov, V. & Hansen, C. (2005). An IV model of quantile treatment effects. *Econometrica*. https://doi.org/10.1111/j.1468-0262.2005.00570.x

**Identification and weak identification**
- D'Haultfœuille, X. (2011). On the completeness condition in nonparametric instrumental problems. *Econometric Theory*. https://doi.org/10.1017/s0266466610000368
- Canay, I., Santos, A. & Shaikh, A. (2013). On the testability of identification in some nonparametric models with endogeneity. *Econometrica*. https://doi.org/10.3982/ECTA10851
- Freyberger, J. & Horowitz, J. (2015). Identification and shape restrictions in nonparametric instrumental variables estimation. *Journal of Econometrics*. https://doi.org/10.1016/j.jeconom.2015.06.020
- Staiger, D. & Stock, J. (1997). Instrumental variables regression with weak instruments. *Econometrica*. https://doi.org/10.2307/2171753
- Bound, J., Jaeger, D. & Baker, R. (1995). Problems with instrumental variables estimation when the correlation between the instruments and the endogenous explanatory variable is weak. *JASA*. https://doi.org/10.1080/01621459.1995.10476536
- Stock, J. & Wright, J. (2000). GMM with weak identification. *Econometrica*. https://doi.org/10.1111/1468-0262.00151
- Andrews, D. W. K. & Cheng, X. (2012). Estimation and inference with weak, semi-strong, and strong identification. *Econometrica*. https://doi.org/10.3982/ECTA9456

**GMM: model selection, misspecification, extremum estimation**
- Newey, W. & McFadden, D. (1994). Large sample estimation and hypothesis testing. *Handbook of Econometrics* 4. https://doi.org/10.1016/S1573-4412(05)80005-4
- Andrews, D. W. K. (1999). Consistent moment selection procedures for generalized method of moments estimation. *Econometrica*. https://doi.org/10.1111/1468-0262.00036
- Andrews, D. W. K. & Lu, B. (2001). Consistent model and moment selection procedures for GMM estimation with application to dynamic panel data models. *Journal of Econometrics*. https://doi.org/10.1016/S0304-4076(00)00077-4
- Hong, H., Preston, B. & Shum, M. (2003). Generalized empirical likelihood-based model selection criteria for moment condition models. *Econometric Theory*. https://doi.org/10.1017/S0266466603196028
- Hall, A. & Inoue, A. (2003). The large sample behaviour of the generalized method of moments estimator in misspecified models. *Journal of Econometrics*. https://doi.org/10.1016/S0304-4076(03)00089-7

**High-dimensional and sparse IV**
- Gautier, E. & Rose, C. High-dimensional instrumental variables regression and confidence sets. https://arxiv.org/abs/1105.2454
- Fan, J. & Liao, Y. (2014). Endogeneity in high dimensions. *Annals of Statistics*. https://doi.org/10.1214/13-AOS1202
- Lin, W., Feng, R. & Li, H. (2015). Regularization methods for high-dimensional instrumental variables regression with an application to genetical genomics. *JASA*. https://doi.org/10.1080/01621459.2014.908125
- Caner, M. (2009). Lasso-type GMM estimator. *Econometric Theory*. https://doi.org/10.1017/S0266466608090099

**ML for IV**
- Hartford, J. et al. (2017). Deep IV. *ICML*. https://proceedings.mlr.press/v70/hartford17a.html
- Lewis, G. & Syrgkanis, V. (2018). Adversarial generalized method of moments. https://arxiv.org/abs/1803.07164
- Singh, R., Sahani, M. & Gretton, A. (2019). Kernel instrumental variable regression. *NeurIPS*. https://arxiv.org/abs/1906.00232
- Bennett, A., Kallus, N. & Schnabel, T. (2019). Deep generalized method of moments for IV analysis. *NeurIPS*. https://arxiv.org/abs/1905.12495
- Dikkala, N. et al. (2020). Minimax estimation of conditional moment models. *NeurIPS*. https://arxiv.org/abs/2006.07201
- Zhang, R. et al. (2020). Instrumental variable regression via kernel maximum moment loss. https://arxiv.org/abs/2010.07684
- Xu, L. et al. (2021). Learning deep features in instrumental variable regression. *ICLR*. https://arxiv.org/abs/2010.07154

**Symbolic regression**
- Schmidt, M. & Lipson, H. (2009). Distilling free-form natural laws from experimental data. *Science*. https://doi.org/10.1126/science.1165893
- Brunton, S., Proctor, J. & Kutz, J. N. (2016). Sparse identification of nonlinear dynamical systems (SINDy). *PNAS*. https://doi.org/10.1073/pnas.1517384113
- Udrescu, S.-M. & Tegmark, M. (2020). AI Feynman. *Science Advances*. https://doi.org/10.1126/sciadv.aay2631
- Cranmer, M. et al. (2020). Discovering symbolic models from deep learning with inductive biases. *NeurIPS*. https://arxiv.org/abs/2006.11287
- Petersen, B. et al. (2021). Deep symbolic regression. *ICLR*. https://arxiv.org/abs/1912.04871
- La Cava, W. et al. (2021). Contemporary symbolic regression methods and their relative performance (SRBench). https://arxiv.org/abs/2107.14351
- Cranmer, M. (2023). Interpretable machine learning for science with PySR and SymbolicRegression.jl. https://arxiv.org/abs/2305.01582
- Kronberger, G. et al. (2022). Shape-constrained symbolic regression. *Evolutionary Computation*. https://arxiv.org/abs/2103.15624
- Cornelio, C. et al. (2023). AI-Descartes. *Nature Communications*. https://www.nature.com/articles/s41467-023-37236-y
- Cory-Wright, R. et al. (2024). AI Hilbert. *Nature Communications*. https://www.nature.com/articles/s41467-024-50074-w
- Russeil, E. et al. (2024). Multi-view symbolic regression. https://arxiv.org/abs/2402.04298
- Balla, J. et al. (2025). AI-assisted discovery of quantitative and formal models in social science. *Humanities and Social Sciences Communications*. https://doi.org/10.1057/s41599-025-04405-x
- Camps-Valls, G. et al. (2023). Discovering causal relations and equations from data. *Physics Reports*. https://doi.org/10.1016/j.physrep.2023.10.005

**Inference after selection**
- Leeb, H. & Pötscher, B. (2005). Model selection and inference: facts and fiction. *Econometric Theory*. https://doi.org/10.1017/S0266466605050036
- Berk, R. et al. (2013). Valid post-selection inference. *Annals of Statistics*. https://doi.org/10.1214/12-aos1077
- Belloni, A., Chen, D., Chernozhukov, V. & Hansen, C. (2012). Sparse models and methods for optimal instruments. *Econometrica*. https://doi.org/10.3982/ecta9626
- Chernozhukov, V. et al. (2018). Double/debiased machine learning. *Econometrics Journal*. https://doi.org/10.1111/ectj.12097

**Applications and test environments**
- Angrist, J. & Krueger, A. (1991). Does compulsory school attendance affect schooling and earnings? *QJE*. https://doi.org/10.2307/2937954
- Banks, J., Blundell, R. & Lewbel, A. (1997). Quadratic Engel curves and consumer demand. *Review of Economics and Statistics*. https://doi.org/10.1162/003465397557015
- Blundell, R., Horowitz, J. & Parey, M. (2012). Measuring the price responsiveness of gasoline demand: economic shape restrictions and nonparametric demand estimation. *Quantitative Economics*. https://doi.org/10.3982/QE91
- Hausman, J. & Newey, W. (1995). Nonparametric estimation of exact consumers surplus and deadweight loss. *Econometrica*. https://doi.org/10.2307/2171777
- Kaplan, G. & Violante, G. (2010). How much consumption insurance beyond self-insurance? *AEJ: Macroeconomics*. https://www.aeaweb.org/articles?id=10.1257%2Fmac.2.4.53
- Halvorsen, E., Holter, H., Ozkan, S. & Storesletten, K. (2024). Dissecting idiosyncratic earnings risk. *JEEA*. https://academic.oup.com/jeea/article-abstract/22/2/617/7251473

**Neighbouring IV, causal SR and system identification**
- Kuang, S. & Lin, X. (2026). Instrumental variables system identification with $L^p$ consistency. *Proceedings of Machine Learning Research*, 331. https://arxiv.org/abs/2511.09024
- Kacprzyk, K. et al. (2024). ODE discovery for longitudinal heterogeneous treatment effects inference. *ICLR*. https://arxiv.org/abs/2403.10766
- Yan, B., Yang, G., Wang, J. & Lu, D. Causally constrained symbolic regression for mining interpretable functions from observational data. SSRN 6879831. https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6879831
- Zeiringer, T., Garnier, H. & Horn, M. (2026). Instrumental variable framework for nonlinear continuous-time system identification. *J. Franklin Institute*, 363(7), 108619. https://doi.org/10.1016/j.jfranklin.2026.108619
- Li, R., Feng, Q. & Cui, Y. (2026). Causally guided symbolic regression for basin-scale water balance change in the China–Mongolia arid region. *J. Hydrology: Regional Studies*, 65, 103355. https://doi.org/10.1016/j.ejrh.2026.103355
