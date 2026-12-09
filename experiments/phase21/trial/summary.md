# Phase 21: a re-analysis of the records of the five evaluations

NOT PRE-SPECIFIED. Computed after the results of the five evaluations had been read, from their records (`experiments/phase21_reanalysis.py`; the conventions are in the docstring of that file).

Evaluation 1 is Phase 12 (the runs with one regressor), 2 is Phase 14, 3 is Phase 15, 4 is Phase 16, 5 is Phase 17 (without its second searches). Errors are RMS(f_hat - f0)/sd(f0) over the sample; "within t" is an error of at most t. Runs read: evaluation 2: 12, evaluation 3: 12, evaluation 4: 9, evaluation 5: 15. Records of part `metrics`: 48; of part `tplreport`: 48.

## 1. The positive verdict as a selective procedure: coverage and risk

For each group of runs: how often a positive verdict is given (coverage); among the positive verdicts, the share within 0.2 and within 0.1, pooled over runs; the mean over laws of each law's share within 0.2, over the laws with at least one positive verdict (the number of such laws and of laws with none is given; laws with none do not enter the mean); among the runs within 0.2, the share with no positive verdict (accurate, verdict withheld); and the share of all runs with a positive verdict that is within 0.2. "Report" is the report alone, "amended" the report with the control-function check at 0.10. The amended rows of Evaluations 1 and 2 are marked *development*: the check and its threshold were chosen on those runs (`phase15/exploration.jsonl`), so they are not a test.

### 1.1 By class of law

| Evaluation | Runs | Verdict | N | Laws | Positive (coverage) | Positive within 0.2 (pooled) | Wilson 95%, runs independent | within 0.1 | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with every positive verdict within 0.2 | with none within 0.2 | Runs within 0.2 | of which no positive verdict | All runs: positive and within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | report | 7 | 5 | 3/7 (43%) | 3/3 (100%) | 44% to 100% | 1/3 (33%) | 2 of 5 | 100.0% | 2 | 0 | 5/7 (71%) | 2/5 (40%) | 3/7 (43%) |
| 2 | laws outside the class, n = 8,000 | report | 1 | 1 | 0/1 (0%) | – | – | – | 0 of 1 | – | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) |
| 2 | new random laws of the grammar (30) | report | 4 | 4 | 0/4 (0%) | – | – | – | 0 of 4 | – | 0 | 0 | 1/4 (25%) | 1/1 (100%) | 0/4 (0%) |
| 3 | laws outside the class | report | 12 | 5 | 7/12 (58%) | 7/7 (100%) | 65% to 100% | 3/7 (43%) | 3 of 5 | 100.0% | 3 | 0 | 7/12 (58%) | 0/7 (0%) | 7/12 (58%) |
| 3 | laws outside the class | amended | 12 | 5 | 3/12 (25%) | 3/3 (100%) | 44% to 100% | 1/3 (33%) | 3 of 5 | 100.0% | 3 | 0 | 7/12 (58%) | 4/7 (57%) | 3/12 (25%) |
| 4 | textbook laws | report | 2 | 2 | 1/2 (50%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0 | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) |
| 4 | textbook laws | amended | 2 | 2 | 1/2 (50%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0 | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) |
| 4 | laws outside the class | report | 7 | 7 | 0/7 (0%) | – | – | – | 0 of 7 | – | 0 | 0 | 3/7 (43%) | 3/3 (100%) | 0/7 (0%) |
| 4 | laws outside the class | amended | 7 | 7 | 0/7 (0%) | – | – | – | 0 of 7 | – | 0 | 0 | 3/7 (43%) | 3/3 (100%) | 0/7 (0%) |
| 5 | laws outside the class | report | 15 | 15 | 12/15 (80%) | 10/12 (83%) | 55% to 95% | 6/12 (50%) | 12 of 15 | 83.3% | 10 | 2 | 12/15 (80%) | 2/12 (17%) | 10/15 (67%) |
| 5 | laws outside the class | amended | 15 | 15 | 8/15 (53%) | 8/8 (100%) | 68% to 100% | 6/8 (75%) | 8 of 15 | 100.0% | 8 | 0 | 12/15 (80%) | 4/12 (33%) | 8/15 (53%) |

- Evaluation 2, laws outside the class, n = 2,000, report: laws with no positive verdict (3): arctan, cosroot, threeknots.
- Evaluation 2, laws outside the class, n = 8,000, report: laws with no positive verdict (1): smooth_050a.
- Evaluation 2, new random laws of the grammar (30), report: laws with no positive verdict (4): q05, q14, q18, q27.
- Evaluation 3, laws outside the class, report: laws with no positive verdict (2): wave_150a, wave_150b.
- Evaluation 3, laws outside the class, amended: laws with no positive verdict (2): wave_150a, wave_150b.
- Evaluation 4, textbook laws, report: laws with no positive verdict (1): saturation.
- Evaluation 4, textbook laws, amended: laws with no positive verdict (1): saturation.
- Evaluation 4, laws outside the class, report: laws with no positive verdict (7): atanlog, ratiowave, twokinks, wave_050a, wave_050b, wave_150a, wave_150b.
- Evaluation 4, laws outside the class, amended: laws with no positive verdict (7): atanlog, ratiowave, twokinks, wave_050a, wave_050b, wave_150a, wave_150b.
- Evaluation 5, laws outside the class, report: laws with no positive verdict (3): p17_step_8, p17_wave_050a, p17_wave_100a.
- Evaluation 5, laws outside the class, amended: laws with no positive verdict (7): p17_bump_7, p17_bump_8, p17_level_2, p17_step_6, p17_step_8, p17_wave_050a, p17_wave_100a.

### 1.2 By cell

| Evaluation | Runs, cell | Verdict | N | Laws | Positive (coverage) | Positive within 0.2 (pooled) | Wilson 95%, runs independent | within 0.1 | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with every positive verdict within 0.2 | with none within 0.2 | Runs within 0.2 | of which no positive verdict | All runs: positive and within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000; strong | report | 2 | 1 | 0/2 (0%) | – | – | – | 0 of 1 | – | 0 | 0 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) |
| 2 | laws outside the class, n = 2,000; D9 | report | 1 | 1 | 1/1 (100%) | 1/1 (100%) | 21% to 100% | 0/1 (0%) | 1 of 1 | 100.0% | 1 | 0 | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| 2 | laws outside the class, n = 2,000; medium | report | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 0/2 (0%) | – | 0/2 (0%) |
| 2 | laws outside the class, n = 2,000; het | report | 2 | 2 | 2/2 (100%) | 2/2 (100%) | 34% to 100% | 1/2 (50%) | 2 of 2 | 100.0% | 2 | 0 | 2/2 (100%) | 0/2 (0%) | 2/2 (100%) |
| 2 | laws outside the class, n = 8,000; strong, n = 8,000 | report | 1 | 1 | 0/1 (0%) | – | – | – | 0 of 1 | – | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) |
| 2 | new random laws of the grammar (30); strong | report | 4 | 4 | 0/4 (0%) | – | – | – | 0 of 4 | – | 0 | 0 | 1/4 (25%) | 1/1 (100%) | 0/4 (0%) |
| 3 | laws outside the class; strong | report | 3 | 3 | 2/3 (67%) | 2/2 (100%) | 34% to 100% | 0/2 (0%) | 2 of 3 | 100.0% | 2 | 0 | 2/3 (67%) | 0/2 (0%) | 2/3 (67%) |
| 3 | laws outside the class; strong | amended | 3 | 3 | 1/3 (33%) | 1/1 (100%) | 21% to 100% | 0/1 (0%) | 1 of 3 | 100.0% | 1 | 0 | 2/3 (67%) | 1/2 (50%) | 1/3 (33%) |
| 3 | laws outside the class; D9 | report | 3 | 3 | 2/3 (67%) | 2/2 (100%) | 34% to 100% | 1/2 (50%) | 2 of 3 | 100.0% | 2 | 0 | 2/3 (67%) | 0/2 (0%) | 2/3 (67%) |
| 3 | laws outside the class; D9 | amended | 3 | 3 | 2/3 (67%) | 2/2 (100%) | 34% to 100% | 1/2 (50%) | 2 of 3 | 100.0% | 2 | 0 | 2/3 (67%) | 0/2 (0%) | 2/3 (67%) |
| 3 | laws outside the class; het | report | 3 | 3 | 1/3 (33%) | 1/1 (100%) | 21% to 100% | 0/1 (0%) | 1 of 3 | 100.0% | 1 | 0 | 1/3 (33%) | 0/1 (0%) | 1/3 (33%) |
| 3 | laws outside the class; het | amended | 3 | 3 | 0/3 (0%) | – | – | – | 0 of 3 | – | 0 | 0 | 1/3 (33%) | 1/1 (100%) | 0/3 (0%) |
| 3 | laws outside the class; D2 | report | 3 | 3 | 2/3 (67%) | 2/2 (100%) | 34% to 100% | 2/2 (100%) | 2 of 3 | 100.0% | 2 | 0 | 2/3 (67%) | 0/2 (0%) | 2/3 (67%) |
| 3 | laws outside the class; D2 | amended | 3 | 3 | 0/3 (0%) | – | – | – | 0 of 3 | – | 0 | 0 | 2/3 (67%) | 2/2 (100%) | 0/3 (0%) |
| 4 | textbook laws; strong8 | report | 2 | 2 | 1/2 (50%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0 | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) |
| 4 | textbook laws; strong8 | amended | 2 | 2 | 1/2 (50%) | 1/1 (100%) | 21% to 100% | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0 | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) |
| 4 | laws outside the class; medium2 | report | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) |
| 4 | laws outside the class; medium2 | amended | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) |
| 4 | laws outside the class; medium8 | report | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 0/2 (0%) | – | 0/2 (0%) |
| 4 | laws outside the class; medium8 | amended | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 0/2 (0%) | – | 0/2 (0%) |
| 4 | laws outside the class; strong8 | report | 1 | 1 | 0/1 (0%) | – | – | – | 0 of 1 | – | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) |
| 4 | laws outside the class; strong8 | amended | 1 | 1 | 0/1 (0%) | – | – | – | 0 of 1 | – | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) |
| 4 | laws outside the class; het8 | report | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 0/2 (0%) | – | 0/2 (0%) |
| 4 | laws outside the class; het8 | amended | 2 | 2 | 0/2 (0%) | – | – | – | 0 of 2 | – | 0 | 0 | 0/2 (0%) | – | 0/2 (0%) |
| 5 | laws outside the class; D2 | report | 5 | 5 | 5/5 (100%) | 4/5 (80%) | 38% to 96% | 2/5 (40%) | 5 of 5 | 80.0% | 4 | 1 | 4/5 (80%) | 0/4 (0%) | 4/5 (80%) |
| 5 | laws outside the class; D2 | amended | 5 | 5 | 3/5 (60%) | 3/3 (100%) | 44% to 100% | 2/3 (67%) | 3 of 5 | 100.0% | 3 | 0 | 4/5 (80%) | 1/4 (25%) | 3/5 (60%) |
| 5 | laws outside the class; strong8 | report | 5 | 5 | 4/5 (80%) | 3/4 (75%) | 30% to 95% | 2/4 (50%) | 4 of 5 | 75.0% | 3 | 1 | 4/5 (80%) | 1/4 (25%) | 3/5 (60%) |
| 5 | laws outside the class; strong8 | amended | 5 | 5 | 2/5 (40%) | 2/2 (100%) | 34% to 100% | 2/2 (100%) | 2 of 5 | 100.0% | 2 | 0 | 4/5 (80%) | 2/4 (50%) | 2/5 (40%) |
| 5 | laws outside the class; strong | report | 5 | 5 | 3/5 (60%) | 3/3 (100%) | 44% to 100% | 2/3 (67%) | 3 of 5 | 100.0% | 3 | 0 | 4/5 (80%) | 1/4 (25%) | 3/5 (60%) |
| 5 | laws outside the class; strong | amended | 5 | 5 | 3/5 (60%) | 3/3 (100%) | 44% to 100% | 2/3 (67%) | 3 of 5 | 100.0% | 3 | 0 | 4/5 (80%) | 1/4 (25%) | 3/5 (60%) |

### 1.3 By law

In `phase21/bylaw.md`, section 1: for every law of every evaluation, the runs, the positive verdicts of the report and of the amended verdict with those within 0.1 and 0.2, and the runs within 0.2 whatever the verdict.

## 2. Intervals that resample laws

For each headline comparison: the count, the Wilson 95% interval that treats runs as independent, and the 2.5th to 97.5th percentiles over 2,000 resamples of the laws with replacement (seed 20261221; all runs of a drawn law are taken together). With fewer than 15 laws the interval by law rests on too few units to be informative; it is printed and marked, and the values by law are in `phase21/bylaw.md`, section 2. The laws of an evaluation were not drawn from one population (the textbook laws and the laws fixed by hand were chosen, the others drawn from families), so the interval by law describes the spread across the laws used, not a population of laws.

| Evaluation | Comparison | Count | Runs independent | Laws | Laws resampled | Note |
|---|---|---|---|---|---|---|
| 2 | formula closer than the sieve, laws outside the class, n = 2,000 | 4/7 (57.1%) | 25% to 84% | 5 | 14% to 100% | 5 laws: not informative |
| 2 | formula closer than the penalized sieve, same runs | 2/7 (28.6%) | 8% to 64% | 5 | 0% to 80% | 5 laws: not informative |
| 2 | report positive: within 0.1 | 1/3 (33.3%) | 6% to 79% | 5 | 0% to 100% | 5 laws: not informative; 157 resamples without a denominator dropped |
| 2 | report positive: within 0.2 | 3/3 (100.0%) | 44% to 100% | 5 | 100% to 100% | 5 laws: not informative; 157 resamples without a denominator dropped |
| 3 | report positive: within 0.2, laws outside the class | 7/7 (100.0%) | 65% to 100% | 5 | 100% to 100% | 5 laws: not informative; 22 resamples without a denominator dropped |
| 3 | amended positive: within 0.2 | 3/3 (100.0%) | 44% to 100% | 5 | 100% to 100% | 5 laws: not informative; 22 resamples without a denominator dropped |
| 3 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | mean over 3 laws: 100.0% | – | 5 | 100% to 100% | 5 laws: not informative; 22 resamples without a denominator dropped |
| 3 | amended positive verdict given | 3/12 (25.0%) | 9% to 53% | 5 | 8% to 44% | 5 laws: not informative |
| 3 | right positive verdicts of the report that the check keeps | 3/7 (42.9%) | 16% to 75% | 5 | 33% to 50% | 5 laws: not informative; 22 resamples without a denominator dropped |
| 3 | formula closer than the sieve | 7/12 (58.3%) | 32% to 81% | 5 | 9% to 100% | 5 laws: not informative |
| 4 | report positive: within 0.2, laws outside the class | – | – | 7 | – | 7 laws: not informative; 2000 resamples without a denominator dropped |
| 4 | amended positive: within 0.2 | – | – | 7 | – | 7 laws: not informative; 2000 resamples without a denominator dropped |
| 4 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | – | – | 7 | – | 7 laws: not informative; 2000 resamples without a denominator dropped |
| 4 | amended positive verdict given | 0/7 (0.0%) | 0% to 35% | 7 | 0% to 0% | 7 laws: not informative |
| 4 | right positive verdicts of the report that the check keeps | – | – | 7 | – | 7 laws: not informative; 2000 resamples without a denominator dropped |
| 4 | formula closer than the sieve | 4/7 (57.1%) | 25% to 84% | 7 | 29% to 86% | 7 laws: not informative |
| 5 | report positive: within 0.2, laws outside the class | 10/12 (83.3%) | 55% to 95% | 15 | 58% to 100% |  |
| 5 | amended positive: within 0.2 | 8/8 (100.0%) | 68% to 100% | 15 | 100% to 100% |  |
| 5 | amended positive: within 0.2, mean over laws (P2 of Phase 17) | mean over 8 laws: 100.0% | – | 15 | 100% to 100% |  |
| 5 | amended positive verdict given | 8/15 (53.3%) | 30% to 75% | 15 | 27% to 80% |  |
| 5 | right positive verdicts of the report that the check keeps | 8/10 (80.0%) | 49% to 94% | 15 | 54% to 100% |  |
| 5 | formula closer than the penalized sieve, n = 2,000 | 6/10 (60.0%) | 31% to 83% | 10 | 30% to 90% | 10 laws: not informative |
| 5 | formula closer than the control-function spline, n = 2,000 | 3/10 (30.0%) | 11% to 60% | 10 | 0% to 60% | 10 laws: not informative |
| 5 | formula closer than the cross-validated sieve, n = 2,000 | 4/10 (40.0%) | 17% to 69% | 10 | 10% to 70% | 10 laws: not informative |
| 5 | formula closer than the kernel IV, n = 2,000 | 9/10 (90.0%) | 60% to 98% | 10 | 70% to 100% | 10 laws: not informative |
| 5 | formula closer than the penalized sieve, n = 8,000 | 4/5 (80.0%) | 38% to 96% | 5 | 40% to 100% | 5 laws: not informative |
| 5 | formula closer than the control-function spline, n = 8,000 | 0/5 (0.0%) | 0% to 43% | 5 | 0% to 0% | 5 laws: not informative |
| 5 | formula closer than the cross-validated sieve, n = 8,000 | 2/5 (40.0%) | 12% to 77% | 5 | 0% to 80% | 5 laws: not informative |
| 5 | formula closer than the kernel IV, n = 8,000 | 3/5 (60.0%) | 23% to 88% | 5 | 20% to 100% | 5 laws: not informative |
| 5 | formula closer than the penalized sieve, n = 2,000, the condition holds | 3/5 (60.0%) | 23% to 88% | 5 | 20% to 100% | 5 laws: not informative |
| 5 | formula closer than the control-function spline, n = 2,000, the condition holds | 0/5 (0.0%) | 0% to 43% | 5 | 0% to 0% | 5 laws: not informative |
| 5 | formula closer than the cross-validated sieve, n = 2,000, the condition holds | 1/5 (20.0%) | 4% to 62% | 5 | 0% to 60% | 5 laws: not informative |
| 5 | formula closer than the kernel IV, n = 2,000, the condition holds | 4/5 (80.0%) | 38% to 96% | 5 | 40% to 100% | 5 laws: not informative |
| 5 | formula closer than the penalized sieve, n = 2,000, the condition fails | 3/5 (60.0%) | 23% to 88% | 5 | 20% to 100% | 5 laws: not informative |
| 5 | formula closer than the control-function spline, n = 2,000, the condition fails | 3/5 (60.0%) | 23% to 88% | 5 | 20% to 100% | 5 laws: not informative |
| 5 | formula closer than the cross-validated sieve, n = 2,000, the condition fails | 3/5 (60.0%) | 23% to 88% | 5 | 20% to 100% | 5 laws: not informative |
| 5 | formula closer than the kernel IV, n = 2,000, the condition fails | 5/5 (100.0%) | 57% to 100% | 5 | 100% to 100% | 5 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), laws outside the class, n = 2,000 | 3/7 (42.9%) | 16% to 75% | 5 | 0% to 86% | 5 laws: not informative |
| 2 | templates alone closer than the method, laws outside the class, n = 2,000 | 1/7 (14.3%) | 3% to 51% | 5 | 0% to 50% | 5 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), laws outside the class, n = 8,000 | 1/1 (100.0%) | 21% to 100% | 1 | 100% to 100% | 1 laws: not informative |
| 2 | templates alone closer than the method, laws outside the class, n = 8,000 | 0/1 (0.0%) | 0% to 79% | 1 | 0% to 0% | 1 laws: not informative |
| 2 | method closer than templates alone (by more than 1e-9), new random laws of the grammar (30) | 1/4 (25.0%) | 5% to 70% | 4 | 0% to 75% | 4 laws: not informative |
| 2 | templates alone closer than the method, new random laws of the grammar (30) | 1/4 (25.0%) | 5% to 70% | 4 | 0% to 75% | 4 laws: not informative |
| 3 | method closer than templates alone (by more than 1e-9), laws outside the class | 6/12 (50.0%) | 25% to 75% | 5 | 8% to 92% | 5 laws: not informative |
| 3 | templates alone closer than the method, laws outside the class | 2/12 (16.7%) | 5% to 45% | 5 | 0% to 44% | 5 laws: not informative |
| 4 | method closer than templates alone (by more than 1e-9), textbook laws | 0/2 (0.0%) | 0% to 66% | 2 | 0% to 0% | 2 laws: not informative |
| 4 | templates alone closer than the method, textbook laws | 0/2 (0.0%) | 0% to 66% | 2 | 0% to 0% | 2 laws: not informative |
| 4 | method closer than templates alone (by more than 1e-9), laws outside the class | 4/7 (57.1%) | 25% to 84% | 7 | 29% to 86% | 7 laws: not informative |
| 4 | templates alone closer than the method, laws outside the class | 0/7 (0.0%) | 0% to 35% | 7 | 0% to 0% | 7 laws: not informative |
| 5 | method closer than templates alone (by more than 1e-9), laws outside the class | 8/15 (53.3%) | 30% to 75% | 15 | 27% to 80% |  |
| 5 | templates alone closer than the method, laws outside the class | 5/15 (33.3%) | 15% to 58% | 15 | 13% to 60% |  |

## 3. The eleven templates alone as an estimator

Templates alone is candidate set (b) of the records: the eleven templates refitted by GMM with the pilot weight and one selected by the same criterion, in the same call that scored the method's candidates, so the two selections share the sample, the weight and the starting values. "Method closer" and "templates closer" need a difference of more than 1e-9 in the error; otherwise the two selections are the same function ("same"). "Selected from the search" counts the runs in which the method's selected candidate was proposed by the search and not by the template list (the record's `sets`); a formula of the search can still have the form of a template, which the next column counts where part `metrics` has been run (the canonical form of the selected formula is one of the eleven template forms).

### 3.1 Error over the sample (from the records of the evaluations)

| Evaluation | Runs | N | Selected from the search | Method closer | Templates closer | Same | Laws: method closer in a majority of runs | templates closer in a majority | Median error: method | templates | 90th percentile: method | templates | Within 0.2: method | templates | Within 0.1: method | templates | Closer than the sieve: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 7 | 5/7 (71%) | 3/7 (43%) | 1/7 (14%) | 3 | 2 of 5 | 1 of 5 | 0.110 | 0.372 | 0.430 | 0.430 | 5/7 (71%) | 3/7 (43%) | 2/7 (29%) | 1/7 (14%) | 4/7 (57%) | 2/7 (29%) |
| 2 | laws outside the class, n = 8,000 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0 | 1 of 1 | 0 of 1 | 0.076 | 0.076 | 0.076 | 0.076 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | new random laws of the grammar (30) | 4 | 2/4 (50%) | 1/4 (25%) | 1/4 (25%) | 2 | 1 of 4 | 1 of 4 | 0.459 | 0.665 | 0.968 | 0.750 | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) |
| 3 | laws outside the class | 12 | 9/12 (75%) | 6/12 (50%) | 2/12 (17%) | 4 | 2 of 5 | 0 of 5 | 0.174 | 0.399 | 0.486 | 0.501 | 7/12 (58%) | 4/12 (33%) | 3/12 (25%) | 2/12 (17%) | 7/12 (58%) | 2/12 (17%) |
| 4 | textbook laws | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2 | 0 of 2 | 0 of 2 | 0.031 | 0.031 | 0.034 | 0.034 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| 4 | laws outside the class | 7 | 5/7 (71%) | 4/7 (57%) | 0/7 (0%) | 3 | 4 of 7 | 0 of 7 | 0.404 | 0.404 | 0.501 | 0.565 | 3/7 (43%) | 2/7 (29%) | 0/7 (0%) | 0/7 (0%) | 4/7 (57%) | 4/7 (57%) |
| 5 | laws outside the class | 15 | 13/15 (87%) | 8/15 (53%) | 5/15 (33%) | 2 | 8 of 15 | 5 of 15 | 0.119 | 0.172 | 0.353 | 0.432 | 12/15 (80%) | 10/15 (67%) | 7/15 (47%) | 4/15 (27%) | 6/15 (40%) | 3/15 (20%) |

By cell:

| Evaluation | Runs, cell | N | Selected from the search | Method closer | Templates closer | Same | Median error: method | templates | Within 0.2: method | templates | Closer than the sieve: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000; strong | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0 | 0.087 | 0.373 | 2/2 (100%) | 0/2 (0%) | 2/2 (100%) | 0/2 (0%) |
| 2 | laws outside the class, n = 2,000; D9 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1 | 0.110 | 0.110 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | laws outside the class, n = 2,000; medium | 2 | 2/2 (100%) | 1/2 (50%) | 0/2 (0%) | 1 | 0.393 | 0.403 | 0/2 (0%) | 0/2 (0%) | 1/2 (50%) | 1/2 (50%) |
| 2 | laws outside the class, n = 2,000; het | 2 | 1/2 (50%) | 0/2 (0%) | 1/2 (50%) | 1 | 0.084 | 0.084 | 2/2 (100%) | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) |
| 2 | laws outside the class, n = 8,000; strong, n = 8,000 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0 | 0.076 | 0.076 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) |
| 2 | new random laws of the grammar (30); strong | 4 | 2/4 (50%) | 1/4 (25%) | 1/4 (25%) | 2 | 0.459 | 0.665 | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) | 1/4 (25%) |
| 3 | laws outside the class; strong | 3 | 2/3 (67%) | 1/3 (33%) | 1/3 (33%) | 1 | 0.175 | 0.394 | 2/3 (67%) | 1/3 (33%) | 1/3 (33%) | 1/3 (33%) |
| 3 | laws outside the class; D9 | 3 | 2/3 (67%) | 2/3 (67%) | 0/3 (0%) | 1 | 0.173 | 0.374 | 2/3 (67%) | 1/3 (33%) | 2/3 (67%) | 0/3 (0%) |
| 3 | laws outside the class; het | 3 | 2/3 (67%) | 1/3 (33%) | 0/3 (0%) | 2 | 0.208 | 0.441 | 1/3 (33%) | 1/3 (33%) | 1/3 (33%) | 0/3 (0%) |
| 3 | laws outside the class; D2 | 3 | 3/3 (100%) | 2/3 (67%) | 1/3 (33%) | 0 | 0.094 | 0.403 | 2/3 (67%) | 1/3 (33%) | 3/3 (100%) | 1/3 (33%) |
| 4 | textbook laws; strong8 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2 | 0.031 | 0.031 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| 4 | laws outside the class; medium2 | 2 | 2/2 (100%) | 1/2 (50%) | 0/2 (0%) | 1 | 0.177 | 0.180 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| 4 | laws outside the class; medium8 | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0 | 0.475 | 0.564 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) |
| 4 | laws outside the class; strong8 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0 | 0.136 | 0.365 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) |
| 4 | laws outside the class; het8 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2 | 0.427 | 0.427 | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| 5 | laws outside the class; D2 | 5 | 4/5 (80%) | 2/5 (40%) | 2/5 (40%) | 1 | 0.119 | 0.172 | 4/5 (80%) | 4/5 (80%) | 3/5 (60%) | 2/5 (40%) |
| 5 | laws outside the class; strong8 | 5 | 4/5 (80%) | 4/5 (80%) | 0/5 (0%) | 1 | 0.134 | 0.209 | 4/5 (80%) | 2/5 (40%) | 2/5 (40%) | 0/5 (0%) |
| 5 | laws outside the class; strong | 5 | 5/5 (100%) | 2/5 (40%) | 3/5 (60%) | 0 | 0.090 | 0.090 | 4/5 (80%) | 4/5 (80%) | 1/5 (20%) | 1/5 (20%) |

The size of the difference, error of templates alone minus error of the method, over the runs in which the two selections differ:

| Evaluation | Runs | Selections differ | Median difference | 10th percentile | 90th percentile | Method better by more than 0.05 | Templates better by more than 0.05 | Method within 0.2 and templates not | Templates within 0.2 and method not |
|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 4/7 (57%) | 0.145 | -0.000 | 0.302 | 2 | 0 | 2 | 0 |
| 2 | laws outside the class, n = 8,000 | 1/1 (100%) | 0.000 | 0.000 | 0.000 | 0 | 0 | 0 | 0 |
| 2 | new random laws of the grammar (30) | 2/4 (50%) | 0.098 | -0.218 | 0.414 | 1 | 1 | 0 | 0 |
| 3 | laws outside the class | 8/12 (67%) | 0.210 | -0.002 | 0.312 | 5 | 0 | 3 | 0 |
| 4 | textbook laws | 0/2 (0%) | – | nan | nan | 0 | 0 | 0 | 0 |
| 4 | laws outside the class | 4/7 (57%) | 0.089 | 0.005 | 0.229 | 3 | 0 | 1 | 0 |
| 5 | laws outside the class | 13/15 (87%) | 0.001 | -0.002 | 0.283 | 5 | 1 | 2 | 0 |

Cost, from the records (seconds per run on the machine of the evaluations, which ran several jobs at once): the search that templates alone do not need, and the refit and scoring of all candidates of the run (the six candidate sets of Evaluation 1, the front and the templates elsewhere), of which the eleven templates are a part that the records do not time separately.

| Evaluation | n | Runs | Search, median | 90th percentile | Refit and scoring of all candidates, median | Report of the method, median |
|---|---|---|---|---|---|---|
| 2 | 2,000 | 11 | 24 | 148 | 12 | 5 |
| 2 | 8,000 | 1 | 62 | 62 | 31 | 9 |
| 3 | 2,000 | 12 | 34 | 209 | 53 | 6 |
| 4 | 2,000 | 2 | 122 | 192 | 48 | 7 |
| 4 | 8,000 | 7 | 74 | 206 | 19 | 21 |
| 5 | 2,000 | 10 | 33 | 200 | 69 | 5 |
| 5 | 8,000 | 5 | 63 | 226 | 13 | 46 |

### 3.2 Fresh sample, derivative and form (part `metrics`)

The error on a fresh sample of the design (seed + 100000) and of the derivative with respect to log x on 200 points between the 5th and 95th percentiles, RMS(f_hat' - f0')/RMS(f0'), recomputed here for both selections with one code path for all five evaluations. "Functions within 0.05" counts the runs in which the two selected functions are within 0.05 sd of the law of each other.

| Evaluation | Runs | N with a record | Method's form is a template form | Functions within 0.01 | within 0.05 | Fresh sample, median: method | templates | method closer | templates closer | Derivative, median: method | templates | method closer | templates closer |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 7 of 7 | 2/7 (29%) | 4/7 (57%) | 4/7 (57%) | 0.104 | 0.353 | 3/7 (43%) | 1/7 (14%) | 0.235 | 0.445 | 3/7 (43%) | 1/7 (14%) |
| 2 | laws outside the class, n = 8,000 | 1 of 1 | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.075 | 0.075 | 1/1 (100%) | 0/1 (0%) | 0.132 | 0.132 | 0/1 (0%) | 1/1 (100%) |
| 2 | new random laws of the grammar (30) | 4 of 4 | 2/4 (50%) | 2/4 (50%) | 2/4 (50%) | 0.494 | 0.683 | 1/4 (25%) | 1/4 (25%) | 1.016 | 0.873 | 0/4 (0%) | 2/4 (50%) |
| 3 | laws outside the class | 12 of 12 | 3/12 (25%) | 4/12 (33%) | 7/12 (58%) | 0.176 | 0.391 | 6/12 (50%) | 2/12 (17%) | 0.446 | 0.735 | 5/12 (42%) | 3/12 (25%) |
| 4 | textbook laws | 2 of 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 0.030 | 0.030 | 0/2 (0%) | 0/2 (0%) | 0.086 | 0.086 | 0/2 (0%) | 0/2 (0%) |
| 4 | laws outside the class | 7 of 7 | 2/7 (29%) | 3/7 (43%) | 3/7 (43%) | 0.307 | 0.375 | 4/7 (57%) | 0/7 (0%) | 0.594 | 0.660 | 2/7 (29%) | 2/7 (29%) |
| 5 | laws outside the class | 15 of 15 | 3/15 (20%) | 5/15 (33%) | 9/15 (60%) | 0.121 | 0.168 | 8/15 (53%) | 5/15 (33%) | 0.302 | 0.378 | 9/15 (60%) | 3/15 (20%) |

### 3.3 The verdicts of templates alone (parts `tplreport` and `metrics`)

The report computed for templates alone (the selection of (b), the eleven templates as candidates, the code and defaults of the method) and the control-function deviation of that selection. A row is printed for the runs that have both records; where that is not every run of the group, the method's columns are restricted to the same runs.

| Evaluation | Runs | N with records | Report positive: method | within 0.2 | templates | within 0.2 | Amended positive: method | within 0.2 | templates | within 0.2 | Mean over laws, amended within 0.2: method | templates | All runs, amended positive and within 0.2: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 7 of 7 | 3 | 3/3 (100%) | 3 | 3/3 (100%) | – | – | 2 | 2/2 (100%) | – | 100.0% (1 laws) | – | 2/7 (29%) |
| 2 | laws outside the class, n = 8,000 | 1 of 1 | 0 | – | 0 | – | – | – | 0 | – | – | – | – | 0/1 (0%) |
| 2 | new random laws of the grammar (30) | 4 of 4 | 0 | – | 0 | – | – | – | 0 | – | – | – | – | 0/4 (0%) |
| 3 | laws outside the class | 12 of 12 | 7 | 7/7 (100%) | 6 | 4/6 (67%) | 3 | 3/3 (100%) | 2 | 2/2 (100%) | 100.0% (3 laws) | 100.0% (2 laws) | 3/12 (25%) | 2/12 (17%) |
| 4 | textbook laws | 2 of 2 | 1 | 1/1 (100%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) | 100.0% (1 laws) | 100.0% (1 laws) | 1/2 (50%) | 1/2 (50%) |
| 4 | laws outside the class | 7 of 7 | 0 | – | 1 | 0/1 (0%) | 0 | – | 0 | – | – | – | 0/7 (0%) | 0/7 (0%) |
| 5 | laws outside the class | 15 of 15 | 12 | 10/12 (83%) | 10 | 8/10 (80%) | 8 | 8/8 (100%) | 5 | 5/5 (100%) | 100.0% (8 laws) | 100.0% (5 laws) | 8/15 (53%) | 5/15 (33%) |

Time of the report for templates alone, seconds per run: n = 2,000: median 4.9, 90th percentile 9.3 (35 runs); n = 8,000: median 18.5, 90th percentile 37.3 (13 runs).

## 4. Hybrid rules on the records of Evaluation 5 (laws outside the class)

A hybrid returns the selected formula when the amended verdict is positive and a fallback estimate otherwise. The table gives the error of each rule over the sample. "Formula always" is the method; "X always" is the fallback used in every run. The second block uses the deviation alone (the formula when the deviation is at most 0.10, whatever the report says). These rules were written after the results of Evaluation 5 were known and are evaluated on the runs that suggested them.

Switch: the amended verdict is positive (report concordant and deviation at most 0.10).

| Runs | N | Formula used | Estimate | Median error | Mean | 90th percentile | Within 0.2 | Within 0.1 | Closer than the formula always | Farther | Same | Closer than its fallback always | Farther | Same |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All cells | 15 | 8/15 (53%) | formula always | 0.119 | 0.159 | 0.353 | 12/15 (80%) | 7/15 (47%) | 0 | 0 | 15 | – | – | – |
| All cells | 15 | 8/15 (53%) | penalized sieve always | 0.165 | 0.166 | 0.302 | 11/15 (73%) | 4/15 (27%) | 5 | 10 | 0 | – | – | – |
| All cells | 15 | 8/15 (53%) | hybrid: formula, else penalized sieve | 0.157 | 0.148 | 0.248 | 12/15 (80%) | 6/15 (40%) | 3 | 4 | 8 | 6 | 2 | 7 |
| All cells | 15 | 8/15 (53%) | control-function spline always | 0.080 | 0.095 | 0.165 | 14/15 (93%) | 8/15 (53%) | 12 | 3 | 0 | – | – | – |
| All cells | 15 | 8/15 (53%) | hybrid: formula, else control-function spline | 0.080 | 0.104 | 0.196 | 14/15 (93%) | 10/15 (67%) | 7 | 0 | 8 | 3 | 5 | 7 |
| All cells | 15 | 8/15 (53%) | cross-validated sieve always | 0.120 | 0.147 | 0.296 | 11/15 (73%) | 7/15 (47%) | 9 | 6 | 0 | – | – | – |
| All cells | 15 | 8/15 (53%) | hybrid: formula, else cross-validated sieve | 0.099 | 0.145 | 0.296 | 11/15 (73%) | 8/15 (53%) | 5 | 2 | 8 | 4 | 4 | 7 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | formula always | 0.090 | 0.173 | 0.443 | 4/5 (80%) | 3/5 (60%) | 0 | 0 | 5 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | penalized sieve always | 0.147 | 0.134 | 0.207 | 4/5 (80%) | 2/5 (40%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.157 | 0.139 | 0.207 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | control-function spline always | 0.057 | 0.062 | 0.121 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.065 | 0.091 | 0.196 | 5/5 (100%) | 4/5 (80%) | 2 | 0 | 3 | 0 | 3 | 2 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | cross-validated sieve always | 0.067 | 0.139 | 0.304 | 4/5 (80%) | 3/5 (60%) | 4 | 1 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.070 | 0.141 | 0.304 | 4/5 (80%) | 3/5 (60%) | 2 | 0 | 3 | 1 | 2 | 2 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | formula always | 0.119 | 0.154 | 0.263 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | penalized sieve always | 0.165 | 0.169 | 0.314 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.119 | 0.161 | 0.314 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | control-function spline always | 0.141 | 0.158 | 0.259 | 4/5 (80%) | 0/5 (0%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.119 | 0.144 | 0.259 | 4/5 (80%) | 2/5 (40%) | 2 | 0 | 3 | 3 | 0 | 2 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | cross-validated sieve always | 0.158 | 0.164 | 0.263 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.119 | 0.153 | 0.263 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | formula always | 0.134 | 0.150 | 0.353 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | penalized sieve always | 0.185 | 0.195 | 0.302 | 3/5 (60%) | 1/5 (20%) | 1 | 4 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else penalized sieve | 0.175 | 0.144 | 0.248 | 4/5 (80%) | 2/5 (40%) | 1 | 2 | 2 | 2 | 0 | 3 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | control-function spline always | 0.045 | 0.065 | 0.165 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else control-function spline | 0.069 | 0.078 | 0.165 | 5/5 (100%) | 4/5 (80%) | 3 | 0 | 2 | 0 | 2 | 3 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | cross-validated sieve always | 0.063 | 0.137 | 0.296 | 3/5 (60%) | 3/5 (60%) | 3 | 2 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else cross-validated sieve | 0.069 | 0.142 | 0.296 | 3/5 (60%) | 3/5 (60%) | 2 | 1 | 2 | 1 | 1 | 3 |
| n = 2,000, six cells | 10 | 6/10 (60%) | formula always | 0.109 | 0.164 | 0.443 | 8/10 (80%) | 5/10 (50%) | 0 | 0 | 10 | – | – | – |
| n = 2,000, six cells | 10 | 6/10 (60%) | penalized sieve always | 0.152 | 0.152 | 0.314 | 8/10 (80%) | 3/10 (30%) | 4 | 6 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 6/10 (60%) | hybrid: formula, else penalized sieve | 0.138 | 0.150 | 0.314 | 8/10 (80%) | 4/10 (40%) | 2 | 2 | 6 | 4 | 2 | 4 |
| n = 2,000, six cells | 10 | 6/10 (60%) | control-function spline always | 0.117 | 0.110 | 0.259 | 9/10 (90%) | 4/10 (40%) | 7 | 3 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 6/10 (60%) | hybrid: formula, else control-function spline | 0.096 | 0.117 | 0.259 | 9/10 (90%) | 6/10 (60%) | 4 | 0 | 6 | 3 | 3 | 4 |
| n = 2,000, six cells | 10 | 6/10 (60%) | cross-validated sieve always | 0.139 | 0.152 | 0.304 | 8/10 (80%) | 4/10 (40%) | 6 | 4 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 6/10 (60%) | hybrid: formula, else cross-validated sieve | 0.109 | 0.147 | 0.304 | 8/10 (80%) | 5/10 (50%) | 3 | 1 | 6 | 3 | 3 | 4 |
| Cell strong | 5 | 3/5 (60%) | formula always | 0.090 | 0.173 | 0.443 | 4/5 (80%) | 3/5 (60%) | 0 | 0 | 5 | – | – | – |
| Cell strong | 5 | 3/5 (60%) | penalized sieve always | 0.147 | 0.134 | 0.207 | 4/5 (80%) | 2/5 (40%) | 2 | 3 | 0 | – | – | – |
| Cell strong | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.157 | 0.139 | 0.207 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| Cell strong | 5 | 3/5 (60%) | control-function spline always | 0.057 | 0.062 | 0.121 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| Cell strong | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.065 | 0.091 | 0.196 | 5/5 (100%) | 4/5 (80%) | 2 | 0 | 3 | 0 | 3 | 2 |
| Cell strong | 5 | 3/5 (60%) | cross-validated sieve always | 0.067 | 0.139 | 0.304 | 4/5 (80%) | 3/5 (60%) | 4 | 1 | 0 | – | – | – |
| Cell strong | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.070 | 0.141 | 0.304 | 4/5 (80%) | 3/5 (60%) | 2 | 0 | 3 | 1 | 2 | 2 |
| Cell D2 | 5 | 3/5 (60%) | formula always | 0.119 | 0.154 | 0.263 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | penalized sieve always | 0.165 | 0.169 | 0.314 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.119 | 0.161 | 0.314 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| Cell D2 | 5 | 3/5 (60%) | control-function spline always | 0.141 | 0.158 | 0.259 | 4/5 (80%) | 0/5 (0%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.119 | 0.144 | 0.259 | 4/5 (80%) | 2/5 (40%) | 2 | 0 | 3 | 3 | 0 | 2 |
| Cell D2 | 5 | 3/5 (60%) | cross-validated sieve always | 0.158 | 0.164 | 0.263 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.119 | 0.153 | 0.263 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| Cell strong8 | 5 | 2/5 (40%) | formula always | 0.134 | 0.150 | 0.353 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | penalized sieve always | 0.185 | 0.195 | 0.302 | 3/5 (60%) | 1/5 (20%) | 1 | 4 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else penalized sieve | 0.175 | 0.144 | 0.248 | 4/5 (80%) | 2/5 (40%) | 1 | 2 | 2 | 2 | 0 | 3 |
| Cell strong8 | 5 | 2/5 (40%) | control-function spline always | 0.045 | 0.065 | 0.165 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else control-function spline | 0.069 | 0.078 | 0.165 | 5/5 (100%) | 4/5 (80%) | 3 | 0 | 2 | 0 | 2 | 3 |
| Cell strong8 | 5 | 2/5 (40%) | cross-validated sieve always | 0.063 | 0.137 | 0.296 | 3/5 (60%) | 3/5 (60%) | 3 | 2 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else cross-validated sieve | 0.069 | 0.142 | 0.296 | 3/5 (60%) | 3/5 (60%) | 2 | 1 | 2 | 1 | 1 | 3 |

Switch: the deviation is at most 0.10, whatever the report says.

| Runs | N | Formula used | Estimate | Median error | Mean | 90th percentile | Within 0.2 | Within 0.1 | Closer than the formula always | Farther | Same | Closer than its fallback always | Farther | Same |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All cells | 15 | 9/15 (60%) | formula always | 0.119 | 0.159 | 0.353 | 12/15 (80%) | 7/15 (47%) | 0 | 0 | 15 | – | – | – |
| All cells | 15 | 9/15 (60%) | penalized sieve always | 0.165 | 0.166 | 0.302 | 11/15 (73%) | 4/15 (27%) | 5 | 10 | 0 | – | – | – |
| All cells | 15 | 9/15 (60%) | hybrid: formula, else penalized sieve | 0.119 | 0.144 | 0.248 | 12/15 (80%) | 7/15 (47%) | 3 | 3 | 9 | 7 | 2 | 6 |
| All cells | 15 | 9/15 (60%) | control-function spline always | 0.080 | 0.095 | 0.165 | 14/15 (93%) | 8/15 (53%) | 12 | 3 | 0 | – | – | – |
| All cells | 15 | 9/15 (60%) | hybrid: formula, else control-function spline | 0.090 | 0.106 | 0.196 | 14/15 (93%) | 10/15 (67%) | 6 | 0 | 9 | 3 | 6 | 6 |
| All cells | 15 | 9/15 (60%) | cross-validated sieve always | 0.120 | 0.147 | 0.296 | 11/15 (73%) | 7/15 (47%) | 9 | 6 | 0 | – | – | – |
| All cells | 15 | 9/15 (60%) | hybrid: formula, else cross-validated sieve | 0.099 | 0.146 | 0.296 | 11/15 (73%) | 8/15 (53%) | 4 | 2 | 9 | 4 | 5 | 6 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | formula always | 0.090 | 0.173 | 0.443 | 4/5 (80%) | 3/5 (60%) | 0 | 0 | 5 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | penalized sieve always | 0.147 | 0.134 | 0.207 | 4/5 (80%) | 2/5 (40%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | hybrid: formula, else penalized sieve | 0.090 | 0.126 | 0.207 | 4/5 (80%) | 3/5 (60%) | 1 | 0 | 4 | 3 | 1 | 1 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | control-function spline always | 0.057 | 0.062 | 0.121 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | hybrid: formula, else control-function spline | 0.070 | 0.097 | 0.196 | 5/5 (100%) | 4/5 (80%) | 1 | 0 | 4 | 0 | 4 | 1 |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | cross-validated sieve always | 0.067 | 0.139 | 0.304 | 4/5 (80%) | 3/5 (60%) | 4 | 1 | 0 | – | – | – |
| n = 2,000, the condition holds (strong, D9, D7, D8) | 5 | 4/5 (80%) | hybrid: formula, else cross-validated sieve | 0.090 | 0.145 | 0.304 | 4/5 (80%) | 3/5 (60%) | 1 | 0 | 4 | 1 | 3 | 1 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | formula always | 0.119 | 0.154 | 0.263 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | penalized sieve always | 0.165 | 0.169 | 0.314 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.119 | 0.161 | 0.314 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | control-function spline always | 0.141 | 0.158 | 0.259 | 4/5 (80%) | 0/5 (0%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.119 | 0.144 | 0.259 | 4/5 (80%) | 2/5 (40%) | 2 | 0 | 3 | 3 | 0 | 2 |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | cross-validated sieve always | 0.158 | 0.164 | 0.263 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| n = 2,000, the condition fails (het, D2) | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.119 | 0.153 | 0.263 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | formula always | 0.134 | 0.150 | 0.353 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | penalized sieve always | 0.185 | 0.195 | 0.302 | 3/5 (60%) | 1/5 (20%) | 1 | 4 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else penalized sieve | 0.175 | 0.144 | 0.248 | 4/5 (80%) | 2/5 (40%) | 1 | 2 | 2 | 2 | 0 | 3 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | control-function spline always | 0.045 | 0.065 | 0.165 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else control-function spline | 0.069 | 0.078 | 0.165 | 5/5 (100%) | 4/5 (80%) | 3 | 0 | 2 | 0 | 2 | 3 |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | cross-validated sieve always | 0.063 | 0.137 | 0.296 | 3/5 (60%) | 3/5 (60%) | 3 | 2 | 0 | – | – | – |
| n = 8,000, the condition holds (strong8) | 5 | 2/5 (40%) | hybrid: formula, else cross-validated sieve | 0.069 | 0.142 | 0.296 | 3/5 (60%) | 3/5 (60%) | 2 | 1 | 2 | 1 | 1 | 3 |
| n = 2,000, six cells | 10 | 7/10 (70%) | formula always | 0.109 | 0.164 | 0.443 | 8/10 (80%) | 5/10 (50%) | 0 | 0 | 10 | – | – | – |
| n = 2,000, six cells | 10 | 7/10 (70%) | penalized sieve always | 0.152 | 0.152 | 0.314 | 8/10 (80%) | 3/10 (30%) | 4 | 6 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 7/10 (70%) | hybrid: formula, else penalized sieve | 0.109 | 0.143 | 0.314 | 8/10 (80%) | 5/10 (50%) | 2 | 1 | 7 | 5 | 2 | 3 |
| n = 2,000, six cells | 10 | 7/10 (70%) | control-function spline always | 0.117 | 0.110 | 0.259 | 9/10 (90%) | 4/10 (40%) | 7 | 3 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 7/10 (70%) | hybrid: formula, else control-function spline | 0.096 | 0.120 | 0.259 | 9/10 (90%) | 6/10 (60%) | 3 | 0 | 7 | 3 | 4 | 3 |
| n = 2,000, six cells | 10 | 7/10 (70%) | cross-validated sieve always | 0.139 | 0.152 | 0.304 | 8/10 (80%) | 4/10 (40%) | 6 | 4 | 0 | – | – | – |
| n = 2,000, six cells | 10 | 7/10 (70%) | hybrid: formula, else cross-validated sieve | 0.109 | 0.149 | 0.304 | 8/10 (80%) | 5/10 (50%) | 2 | 1 | 7 | 3 | 4 | 3 |
| Cell strong | 5 | 4/5 (80%) | formula always | 0.090 | 0.173 | 0.443 | 4/5 (80%) | 3/5 (60%) | 0 | 0 | 5 | – | – | – |
| Cell strong | 5 | 4/5 (80%) | penalized sieve always | 0.147 | 0.134 | 0.207 | 4/5 (80%) | 2/5 (40%) | 2 | 3 | 0 | – | – | – |
| Cell strong | 5 | 4/5 (80%) | hybrid: formula, else penalized sieve | 0.090 | 0.126 | 0.207 | 4/5 (80%) | 3/5 (60%) | 1 | 0 | 4 | 3 | 1 | 1 |
| Cell strong | 5 | 4/5 (80%) | control-function spline always | 0.057 | 0.062 | 0.121 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| Cell strong | 5 | 4/5 (80%) | hybrid: formula, else control-function spline | 0.070 | 0.097 | 0.196 | 5/5 (100%) | 4/5 (80%) | 1 | 0 | 4 | 0 | 4 | 1 |
| Cell strong | 5 | 4/5 (80%) | cross-validated sieve always | 0.067 | 0.139 | 0.304 | 4/5 (80%) | 3/5 (60%) | 4 | 1 | 0 | – | – | – |
| Cell strong | 5 | 4/5 (80%) | hybrid: formula, else cross-validated sieve | 0.090 | 0.145 | 0.304 | 4/5 (80%) | 3/5 (60%) | 1 | 0 | 4 | 1 | 3 | 1 |
| Cell D2 | 5 | 3/5 (60%) | formula always | 0.119 | 0.154 | 0.263 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | penalized sieve always | 0.165 | 0.169 | 0.314 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else penalized sieve | 0.119 | 0.161 | 0.314 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| Cell D2 | 5 | 3/5 (60%) | control-function spline always | 0.141 | 0.158 | 0.259 | 4/5 (80%) | 0/5 (0%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else control-function spline | 0.119 | 0.144 | 0.259 | 4/5 (80%) | 2/5 (40%) | 2 | 0 | 3 | 3 | 0 | 2 |
| Cell D2 | 5 | 3/5 (60%) | cross-validated sieve always | 0.158 | 0.164 | 0.263 | 4/5 (80%) | 1/5 (20%) | 2 | 3 | 0 | – | – | – |
| Cell D2 | 5 | 3/5 (60%) | hybrid: formula, else cross-validated sieve | 0.119 | 0.153 | 0.263 | 4/5 (80%) | 2/5 (40%) | 1 | 1 | 3 | 2 | 1 | 2 |
| Cell strong8 | 5 | 2/5 (40%) | formula always | 0.134 | 0.150 | 0.353 | 4/5 (80%) | 2/5 (40%) | 0 | 0 | 5 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | penalized sieve always | 0.185 | 0.195 | 0.302 | 3/5 (60%) | 1/5 (20%) | 1 | 4 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else penalized sieve | 0.175 | 0.144 | 0.248 | 4/5 (80%) | 2/5 (40%) | 1 | 2 | 2 | 2 | 0 | 3 |
| Cell strong8 | 5 | 2/5 (40%) | control-function spline always | 0.045 | 0.065 | 0.165 | 5/5 (100%) | 4/5 (80%) | 5 | 0 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else control-function spline | 0.069 | 0.078 | 0.165 | 5/5 (100%) | 4/5 (80%) | 3 | 0 | 2 | 0 | 2 | 3 |
| Cell strong8 | 5 | 2/5 (40%) | cross-validated sieve always | 0.063 | 0.137 | 0.296 | 3/5 (60%) | 3/5 (60%) | 3 | 2 | 0 | – | – | – |
| Cell strong8 | 5 | 2/5 (40%) | hybrid: formula, else cross-validated sieve | 0.069 | 0.142 | 0.296 | 3/5 (60%) | 3/5 (60%) | 2 | 1 | 2 | 1 | 1 | 3 |

The same on a fresh sample and for the derivative, switch on the amended verdict, all cells and by condition:

| Runs | N | Estimate | Fresh sample: median | 90th percentile | within 0.2 | Derivative: median | 90th percentile |
|---|---|---|---|---|---|---|---|
| All cells | 15 | formula always | 0.121 | 0.371 | 12/15 (80%) | 0.302 | 0.829 |
| All cells | 15 | penalized sieve always | 0.168 | 0.312 | 11/15 (73%) | 0.484 | 1.059 |
| All cells | 15 | hybrid: formula, else penalized sieve | 0.165 | 0.249 | 12/15 (80%) | 0.476 | 0.793 |
| All cells | 15 | control-function spline always | 0.080 | 0.175 | 14/15 (93%) | 0.182 | 0.567 |
| All cells | 15 | hybrid: formula, else control-function spline | 0.080 | 0.198 | 14/15 (93%) | 0.238 | 0.567 |
| All cells | 15 | cross-validated sieve always | 0.122 | 0.317 | 11/15 (73%) | 0.342 | 0.697 |
| All cells | 15 | hybrid: formula, else cross-validated sieve | 0.099 | 0.317 | 11/15 (73%) | 0.245 | 0.697 |
| The condition holds | 10 | formula always | 0.116 | 0.432 | 8/10 (80%) | 0.270 | 2.212 |
| The condition holds | 10 | penalized sieve always | 0.170 | 0.312 | 7/10 (70%) | 0.480 | 1.406 |
| The condition holds | 10 | hybrid: formula, else penalized sieve | 0.170 | 0.249 | 8/10 (80%) | 0.460 | 0.793 |
| The condition holds | 10 | control-function spline always | 0.051 | 0.175 | 10/10 (100%) | 0.118 | 0.567 |
| The condition holds | 10 | hybrid: formula, else control-function spline | 0.070 | 0.198 | 10/10 (100%) | 0.166 | 0.567 |
| The condition holds | 10 | cross-validated sieve always | 0.071 | 0.322 | 7/10 (70%) | 0.226 | 0.697 |
| The condition holds | 10 | hybrid: formula, else cross-validated sieve | 0.071 | 0.322 | 7/10 (70%) | 0.216 | 0.697 |
| The condition fails | 5 | formula always | 0.121 | 0.270 | 4/5 (80%) | 0.509 | 0.829 |
| The condition fails | 5 | penalized sieve always | 0.168 | 0.316 | 4/5 (80%) | 0.602 | 1.059 |
| The condition fails | 5 | hybrid: formula, else penalized sieve | 0.121 | 0.316 | 4/5 (80%) | 0.509 | 1.059 |
| The condition fails | 5 | control-function spline always | 0.139 | 0.257 | 4/5 (80%) | 0.455 | 0.788 |
| The condition fails | 5 | hybrid: formula, else control-function spline | 0.121 | 0.257 | 4/5 (80%) | 0.509 | 0.788 |
| The condition fails | 5 | cross-validated sieve always | 0.181 | 0.270 | 4/5 (80%) | 0.509 | 0.828 |
| The condition fails | 5 | hybrid: formula, else cross-validated sieve | 0.121 | 0.270 | 4/5 (80%) | 0.509 | 0.828 |

Where the formula is used and where it is not (switch on the amended verdict), error over the sample:

| Runs | Amended verdict | N | Formula within 0.2 | Median error: formula | penalized sieve | control-function spline | cross-validated sieve | Formula closer than: penalized sieve | control-function spline | cross-validated sieve |
|---|---|---|---|---|---|---|---|---|---|---|
| All cells | positive | 8 | 8/8 (100%) | 0.082 | 0.102 | 0.079 | 0.079 | 6/8 (75%) | 3/8 (38%) | 4/8 (50%) |
| All cells | not positive | 7 | 4/7 (57%) | 0.199 | 0.185 | 0.080 | 0.235 | 4/7 (57%) | 0/7 (0%) | 2/7 (29%) |
| All cells | not positive: report positive, withheld by the check | 4 | 2/4 (50%) | 0.231 | 0.214 | 0.157 | 0.226 | 2/4 (50%) | 0/4 (0%) | 1/4 (25%) |
| All cells | not positive: report discordant | 1 | 1/1 (100%) | 0.149 | 0.185 | 0.080 | 0.235 | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| All cells | not positive: selected formula rejected | 2 | 1/2 (50%) | 0.267 | 0.182 | 0.061 | 0.186 | 1/2 (50%) | 0/2 (0%) | 0/2 (0%) |
| The condition holds | positive | 5 | 5/5 (100%) | 0.069 | 0.088 | 0.045 | 0.061 | 4/5 (80%) | 0/5 (0%) | 2/5 (40%) |
| The condition holds | not positive | 5 | 3/5 (60%) | 0.149 | 0.185 | 0.065 | 0.235 | 3/5 (60%) | 0/5 (0%) | 1/5 (20%) |
| The condition holds | not positive: report positive, withheld by the check | 2 | 1/2 (50%) | 0.243 | 0.211 | 0.096 | 0.179 | 1/2 (50%) | 0/2 (0%) | 0/2 (0%) |
| The condition holds | not positive: report discordant | 1 | 1/1 (100%) | 0.149 | 0.185 | 0.080 | 0.235 | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) |
| The condition holds | not positive: selected formula rejected | 2 | 1/2 (50%) | 0.267 | 0.182 | 0.061 | 0.186 | 1/2 (50%) | 0/2 (0%) | 0/2 (0%) |
| The condition fails | positive | 3 | 3/3 (100%) | 0.099 | 0.116 | 0.130 | 0.120 | 2/3 (67%) | 3/3 (100%) | 2/3 (67%) |
| The condition fails | not positive | 2 | 1/2 (50%) | 0.231 | 0.247 | 0.204 | 0.226 | 1/2 (50%) | 0/2 (0%) | 1/2 (50%) |
| The condition fails | not positive: report positive, withheld by the check | 2 | 1/2 (50%) | 0.231 | 0.247 | 0.204 | 0.226 | 1/2 (50%) | 0/2 (0%) | 1/2 (50%) |
| The condition fails | not positive: report discordant | 0 | – | – | – | – | – | – | – | – |
| The condition fails | not positive: selected formula rejected | 0 | – | – | – | – | – | – | – | – |

## 5. The distance of the report and the accuracy measure of the evaluations

For the selected function f_hat of the method against the law f0, on the sample of the run. A: the accuracy measure of the evaluations, RMS(f_hat - f0)/sd(f0), no trimming. B: the report's distance applied to the pair (f_hat, f0): the 5% largest squared differences dropped, divided by the sd of f_hat over the sample floored at 0.1 sd(y). C: as B with 10% dropped, the distance in the statement that the verdict carries in the theory (its factor 1.03 on the threshold is not applied). B' and C' use the sd of the law in place of that of f_hat, to separate the trimming from the normalization. The function is the selected formula at the constants of the record; the report's reference is a two-step refit of the same form, which can differ slightly. "Disagree at 0.2" counts the runs in which one measure is at most 0.2 and the other is not; since trimming can only lower a distance, nearly all disagreements are runs that the trimmed measure calls within 0.2 and the untrimmed does not.

| Evaluation | Runs | N | A within 0.2 | B within 0.2 | A and B disagree | B within, A not | A within, B not | C within 0.2 | A and C disagree | C within, A not | A within, C not | B' within 0.2 (5%, sd of the law) | C' within 0.2 (10%, sd of the law) | Median A | B | C | Median sd(f_hat)/sd(f0) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 7 | 5/7 (71%) | 5/7 (71%) | 0/7 (0%) | 0 | 0 | 5/7 (71%) | 0/7 (0%) | 0 | 0 | 5/7 (71%) | 5/7 (71%) | 0.110 | 0.097 | 0.091 | 1.005 |
| 2 | laws outside the class, n = 8,000 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0.076 | 0.062 | 0.057 | 0.993 |
| 2 | new random laws of the grammar (30) | 4 | 1/4 (25%) | 1/4 (25%) | 0/4 (0%) | 0 | 0 | 2/4 (50%) | 1/4 (25%) | 1 | 0 | 1/4 (25%) | 1/4 (25%) | 0.459 | 0.352 | 0.309 | 1.120 |
| 3 | laws outside the class | 12 | 7/12 (58%) | 8/12 (67%) | 1/12 (8%) | 1 | 0 | 8/12 (67%) | 1/12 (8%) | 1 | 0 | 8/12 (67%) | 8/12 (67%) | 0.174 | 0.147 | 0.130 | 0.996 |
| 4 | textbook laws | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0 | 0 | 2/2 (100%) | 0/2 (0%) | 0 | 0 | 2/2 (100%) | 2/2 (100%) | 0.031 | 0.018 | 0.016 | 1.001 |
| 4 | laws outside the class | 7 | 3/7 (43%) | 4/7 (57%) | 1/7 (14%) | 1 | 0 | 4/7 (57%) | 1/7 (14%) | 1 | 0 | 4/7 (57%) | 4/7 (57%) | 0.404 | 0.172 | 0.158 | 0.995 |
| 5 | laws outside the class | 15 | 12/15 (80%) | 12/15 (80%) | 0/15 (0%) | 0 | 0 | 12/15 (80%) | 0/15 (0%) | 0 | 0 | 12/15 (80%) | 12/15 (80%) | 0.119 | 0.104 | 0.094 | 1.004 |
| 5 | laws outside the class; cell strong | 5 | 4/5 (80%) | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 4/5 (80%) | 0.090 | 0.075 | 0.070 | 1.049 |
| 5 | laws outside the class; cell D2 | 5 | 4/5 (80%) | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 4/5 (80%) | 0.119 | 0.104 | 0.094 | 1.010 |
| 5 | laws outside the class; cell strong8 | 5 | 4/5 (80%) | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 0/5 (0%) | 0 | 0 | 4/5 (80%) | 4/5 (80%) | 0.134 | 0.114 | 0.109 | 0.992 |
| 5 | laws outside the class; report positive | 12 | 10/12 (83%) | 10/12 (83%) | 0/12 (0%) | 0 | 0 | 10/12 (83%) | 0/12 (0%) | 0 | 0 | 10/12 (83%) | 10/12 (83%) | 0.109 | 0.095 | 0.086 | 1.002 |
| 5 | laws outside the class; amended positive | 8 | 8/8 (100%) | 8/8 (100%) | 0/8 (0%) | 0 | 0 | 8/8 (100%) | 0/8 (0%) | 0 | 0 | 8/8 (100%) | 8/8 (100%) | 0.082 | 0.076 | 0.071 | 1.013 |

The positive verdicts recounted with each measure of "right" (the verdict is unchanged; only the yardstick for the selected function changes):

| Evaluation | Runs | Verdict | Positive | Right by A (untrimmed, sd of the law) | by B (5%, sd of f_hat) | by C (10%, sd of f_hat) |
|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | report | 3 | 3/3 (100%) | 3/3 (100%) | 3/3 (100%) |
| 3 | laws outside the class | report | 7 | 7/7 (100%) | 7/7 (100%) | 7/7 (100%) |
| 3 | laws outside the class | amended | 3 | 3/3 (100%) | 3/3 (100%) | 3/3 (100%) |
| 4 | textbook laws | report | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |
| 4 | textbook laws | amended | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |
| 5 | laws outside the class | report | 12 | 10/12 (83%) | 10/12 (83%) | 10/12 (83%) |
| 5 | laws outside the class | amended | 8 | 8/8 (100%) | 8/8 (100%) | 8/8 (100%) |

### 5.1 The error by region of the regressor

RMS(f_hat - f0) over the observations with x below the 10th percentile of the sample, between the 10th and the 90th, and above the 90th, each divided by the sd of the law over the whole sample (so the three are on the scale of A, and A squared is 0.1, 0.8 and 0.1 times their squares, summed).

| Evaluation | Runs | N | Median error: whole sample | below the 10th percentile | 10th to 90th | above the 90th | Within 0.2: whole sample | below the 10th | 10th to 90th | above the 90th | Within 0.2 between the 10th and 90th but not on the whole sample | Largest of the three regions: below | middle | above |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | laws outside the class, n = 2,000 | 7 | 0.110 | 0.113 | 0.087 | 0.053 | 5/7 (71%) | 5/7 (71%) | 5/7 (71%) | 4/7 (57%) | 0 | 4 | 1 | 2 |
| 2 | laws outside the class, n = 8,000 | 1 | 0.076 | 0.070 | 0.059 | 0.158 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0 | 0 | 0 | 1 |
| 2 | new random laws of the grammar (30) | 4 | 0.459 | 0.157 | 0.445 | 0.454 | 1/4 (25%) | 3/4 (75%) | 1/4 (25%) | 2/4 (50%) | 0 | 1 | 2 | 1 |
| 3 | laws outside the class | 12 | 0.174 | 0.118 | 0.154 | 0.149 | 7/12 (58%) | 7/12 (58%) | 8/12 (67%) | 7/12 (58%) | 1 | 6 | 2 | 4 |
| 4 | textbook laws | 2 | 0.031 | 0.007 | 0.018 | 0.083 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 0 | 0 | 0 | 2 |
| 4 | laws outside the class | 7 | 0.404 | 0.279 | 0.188 | 0.573 | 3/7 (43%) | 1/7 (14%) | 4/7 (57%) | 3/7 (43%) | 1 | 2 | 1 | 4 |
| 5 | laws outside the class | 15 | 0.119 | 0.096 | 0.113 | 0.128 | 12/15 (80%) | 11/15 (73%) | 11/15 (73%) | 12/15 (80%) | 0 | 5 | 5 | 5 |
| 5 | laws outside the class; family wave | 5 | 0.090 | 0.096 | 0.073 | 0.159 | 4/5 (80%) | 3/5 (60%) | 4/5 (80%) | 4/5 (80%) | 0 | 3 | 1 | 1 |
| 5 | laws outside the class; family step | 3 | 0.149 | 0.243 | 0.141 | 0.060 | 2/3 (67%) | 1/3 (33%) | 2/3 (67%) | 2/3 (67%) | 0 | 1 | 1 | 1 |
| 5 | laws outside the class; family level | 2 | 0.101 | 0.089 | 0.086 | 0.181 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1/2 (50%) | 0 | 1 | 0 | 1 |
| 5 | laws outside the class; family bump | 5 | 0.119 | 0.081 | 0.130 | 0.128 | 4/5 (80%) | 5/5 (100%) | 3/5 (60%) | 5/5 (100%) | 0 | 0 | 3 | 2 |
| 5 | laws outside the class; report positive | 12 | 0.109 | 0.088 | 0.103 | 0.114 | 10/12 (83%) | 10/12 (83%) | 9/12 (75%) | 10/12 (83%) | 0 | 4 | 4 | 4 |
| 5 | laws outside the class; amended positive | 8 | 0.082 | 0.088 | 0.077 | 0.082 | 8/8 (100%) | 7/8 (88%) | 8/8 (100%) | 8/8 (100%) | 0 | 4 | 2 | 2 |

## 7. Failures that the records show

Counted from the records of each evaluation, all runs included (for Evaluation 1 the 60 runs with two regressors, for Evaluation 5 the 160 second searches). A search or a scoring that fails is written to the record with its error and is tried again when the job is resumed, so a failure that was later repaired still shows as a record with an error.

| Evaluation (phase) | Search records | with an error | Scoring records | with an error | Analysis records | with an exception | Candidates scored | with a J that is not finite (refit failed or formula undefined) | Runs with at least one such candidate | Selected formula not finite on the sample | on the extrapolation grid | on the fresh sample | Errors of the other estimates not finite (baselines and other candidate sets; sample, fresh sample, derivative) | Check not computable (deviation not finite) | Whole-set verdict failed |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 (14) | 12 | 0 | 12 | 0 | 12 | 0 | 240 | 0 | 0 | 0 | 0 | 0 | 0 | – | – |
| 3 (15) | 12 | 0 | 12 | 0 | 12 | 0 | 242 | 2 | 2 | 0 | 0 | not computed | 0 | 0 | – |
| 4 (16) | 9 | 0 | 9 | 0 | 9 | 0 | 175 | 0 | 0 | 0 | 0 | not computed | 0 | 0 | – |
| 5 (17) | 15 | 0 | 15 | 0 | 15 | 0 | 372 | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 0 |

The candidates with a J that is not finite, by evaluation, candidate and design: evaluation 3, template 0.5*exp(0.5*x0), D2: 2; evaluation 5, template 0.5*exp(0.5*x0), D2: 4. In the designs listed for the exponential template, templates alone therefore select among ten forms, and so does the template part of the method.

This phase: part `metrics`, 48 records and 0 exceptions; the selection of templates alone is not finite on the sample in 0 runs and its deviation is not finite in 0. Part `tplreport`, 48 records and 0 exceptions; templates left out of the report because their refit is not finite on the sample (10 expected per run, fewer checked): 4 runs.

What the records do not show. (i) A candidate whose refit fails in every start is scored with J = infinity and counted above, but a start that fails while another succeeds leaves no trace (`fit_gmm` keeps the best of the starts that return). (ii) A weight matrix that is singular or nearly so raises nothing: `inverse_sqrt` drops the directions with eigenvalues below 1e-10 of the largest, and the S statistic falls back to a pseudo-inverse when the solve fails; neither event is counted or logged. (iii) In the report, a candidate that cannot be parsed or whose refit is not finite on the sample is skipped without a record; the records of the evaluations keep the number of candidates in the confidence set (`n_in_set`), not the number tested. (iv) A formula that is finite on the sample but not at the trial constants of the S minimisation is given S = infinity at those constants; how often is not recorded. (v) Phase 12 kept no analysis file, so its exceptions, if any, would show only as scoring errors. (vi) The run logs (`logs/phase14_run.log` to `logs/phase17_run.log`, `logs/phase12-search.log`, `logs/phase12-compute.log`) contain no line marked ERROR.

