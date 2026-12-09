# Phase 19: the conventional, the guarded and the calibrated statistic

Written by `experiments/phase19_stat.py --part report`; the definitions and the design are in the docstring of that file. (i) conventional: the Anderson-Rubin statistic without envelope or cap, chi-square critical value. (ii) guarded: the statistic of the report as coded, chi-square critical value. (iii) calibrated: the guarded statistic against the 95% quantile of the weighted chi-square law implied by the cap, evaluated at the minimizer of the guarded statistic. TRIAL records.

## Part 1. The set and the verdict on saved runs (not pre-specified: records already seen)

10 runs (trial runs of Phase 17); the report as coded reproduces the saved diagnostic in 10/10 (100%); the tables use those.

| Runs | N | Other forms in the set, mean: (i) | (ii) | (iii) | Runs whose set differs: (i) against (ii) | (iii) against (ii) | Concordant: (i) | (ii) | (iii) | of which within 0.2 sd of the law: (i) | (ii) | (iii) | Rejected: (i) | (ii) | (iii) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| All | 10 | 7.00 | 5.60 | 5.70 | 7 | 1 | 2 | 8 | 8 | 1/2 (50%) | 7/8 (88%) | 7/8 (88%) | 2 | 2 | 2 |
| Cell D2 | 5 | 7.00 | 6.40 | 6.40 | 3 | 0 | 2 | 5 | 5 | 1/2 (50%) | 4/5 (80%) | 4/5 (80%) | 0 | 0 | 0 |
| Cell strong | 5 | 7.00 | 4.80 | 5.00 | 4 | 1 | 0 | 3 | 3 | – | 3/3 (100%) | 3/3 (100%) | 2 | 2 | 2 |
| Laws: wave | 5 | 7.00 | 4.80 | 5.00 | 4 | 1 | 0 | 3 | 3 | – | 3/3 (100%) | 3/3 (100%) | 2 | 2 | 2 |
| Laws: bump | 5 | 7.00 | 6.40 | 6.40 | 3 | 0 | 2 | 5 | 5 | 1/2 (50%) | 4/5 (80%) | 4/5 (80%) | 0 | 0 | 0 |

Verdict under (ii), in rows, against the verdict under (i), in columns:

| (ii) \ other | concordant | discordant | rejected |
|---|---|---|---|
| concordant | 2 | 6 | 0 |
| discordant | 0 | 0 | 0 |
| rejected | 0 | 0 | 2 |

Verdict under (ii), in rows, against the verdict under (iii), in columns:

| (ii) \ other | concordant | discordant | rejected |
|---|---|---|---|
| concordant | 8 | 0 | 0 |
| discordant | 0 | 0 | 0 |
| rejected | 0 | 0 | 2 |

Forms: 189. The cap binds at the minimizer (some residual above it) for 76/189 (40%); among these the calibrated critical value over the chi-square one has median 1.20. In the set under (i) and not under (ii): 14, of which farther than 0.2 from the reference function: 14. Under (ii) and not under (i): 0. Under (iii) and not under (ii): 1, of which farther than 0.2: 1. Median seconds per run 29.

## Part 2. Size and power on new samples

Rejection of the true form, in percent of samples (nominal 5% at the true constants). The four laws pooled.

n = 2,000:

| Design | K asked (columns) | Samples | At the true constants: (i) | (ii) | (iii) | Minimized over the constants: (i) | (ii) | (iii) | Calibrated over chi-square critical value, mean | Samples in which the cap binds, % |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | 7 (7) | 10 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1 | 13 (13) | 10 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1 | 26 (26) | 10 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| het | 7 (7) | 5 | 40.0 | 40.0 | 20.0 | 0.0 | 0.0 | 0.0 | 1.253 | 100 |
| het | 13 (13) | 5 | 40.0 | 40.0 | 40.0 | 0.0 | 0.0 | 0.0 | 1.162 | 100 |
| het | 26 (26) | 5 | 40.0 | 40.0 | 40.0 | 20.0 | 20.0 | 20.0 | 1.093 | 100 |
| D7 | 7 (7) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.018 | 80 |
| D7 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.020 | 100 |
| D7 | 26 (26) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.021 | 100 |
| t3 | 7 (7) | 5 | 20.0 | 20.0 | 20.0 | 0.0 | 0.0 | 0.0 | 1.079 | 100 |
| t3 | 13 (13) | 5 | 20.0 | 40.0 | 20.0 | 20.0 | 20.0 | 20.0 | 1.096 | 100 |
| t3 | 26 (26) | 5 | 20.0 | 20.0 | 20.0 | 20.0 | 20.0 | 20.0 | 1.106 | 100 |

n = 8,000:

| Design | K asked (columns) | Samples | At the true constants: (i) | (ii) | (iii) | Minimized over the constants: (i) | (ii) | (iii) | Calibrated over chi-square critical value, mean | Samples in which the cap binds, % |
|---|---|---|---|---|---|---|---|---|---|---|
| t3 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.147 | 100 |
| t3 | 20 (20) | 5 | 0.0 | 20.0 | 0.0 | 0.0 | 20.0 | 0.0 | 1.165 | 100 |

By law (same columns):

| Design, law, n | K asked (columns) | Samples | At the true constants: (i) | (ii) | (iii) | Minimized over the constants: (i) | (ii) | (iii) | Calibrated over chi-square critical value, mean | Samples in which the cap binds, % |
|---|---|---|---|---|---|---|---|---|---|---|
| D1, log, n = 2,000 | 7 (7) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1, log, n = 2,000 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1, log, n = 2,000 | 26 (26) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1, power, n = 2,000 | 7 (7) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1, power, n = 2,000 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| D1, power, n = 2,000 | 26 (26) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.000 | 0 |
| het, power, n = 2,000 | 7 (7) | 5 | 40.0 | 40.0 | 20.0 | 0.0 | 0.0 | 0.0 | 1.253 | 100 |
| het, power, n = 2,000 | 13 (13) | 5 | 40.0 | 40.0 | 40.0 | 0.0 | 0.0 | 0.0 | 1.162 | 100 |
| het, power, n = 2,000 | 26 (26) | 5 | 40.0 | 40.0 | 40.0 | 20.0 | 20.0 | 20.0 | 1.093 | 100 |
| D7, log, n = 2,000 | 7 (7) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.018 | 80 |
| D7, log, n = 2,000 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.020 | 100 |
| D7, log, n = 2,000 | 26 (26) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.021 | 100 |
| t3, saturation, n = 2,000 | 7 (7) | 5 | 20.0 | 20.0 | 20.0 | 0.0 | 0.0 | 0.0 | 1.079 | 100 |
| t3, saturation, n = 2,000 | 13 (13) | 5 | 20.0 | 40.0 | 20.0 | 20.0 | 20.0 | 20.0 | 1.096 | 100 |
| t3, saturation, n = 2,000 | 26 (26) | 5 | 20.0 | 20.0 | 20.0 | 20.0 | 20.0 | 20.0 | 1.106 | 100 |
| t3, power, n = 8,000 | 13 (13) | 5 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1.147 | 100 |
| t3, power, n = 8,000 | 20 (20) | 5 | 0.0 | 20.0 | 0.0 | 0.0 | 20.0 | 0.0 | 1.165 | 100 |

Retention of wrong forms (the templates that cannot reproduce the law, refitted). A pair is one wrong form on one sample. Distance: RMS(f - f0)/sd(f0) at the S minimizer of the statistic named.

| Design | n | K asked | Pairs | Retained, %: (i) | (ii) | (iii) | Retained and farther than 0.2, %: (i) | (ii) | (iii) | Median distance of the retained: (i) | (ii) | Samples | with a retained wrong form farther than 0.2, %: (i) | (ii) | (iii) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D1 | 2,000 | 7 | 95 | 30.5 | 4.2 | 14.7 | 30.5 | 4.2 | 13.7 | 87 | 0.291 | 10 | 100.0 | 30.0 | 50.0 |
| D1 | 2,000 | 13 | 95 | 26.3 | 3.2 | 14.7 | 25.3 | 1.1 | 12.6 | 45.1 | 0.199 | 10 | 90.0 | 10.0 | 50.0 |
| D1 | 2,000 | 26 | 95 | 29.5 | 3.2 | 13.7 | 29.5 | 2.1 | 11.6 | 1.97e+17 | 0.206 | 10 | 100.0 | 20.0 | 40.0 |

Samples in the records: 25 at n = 2,000 (design: 4000, of which 200 with the power part), 5 at n = 8,000 (design: 800, of which 40 with the power part). Monte Carlo standard error of a rejection rate of 5% with the design's numbers: n = 2,000: 0.77 percentage points for a design with the four laws pooled (800 samples), 1.54 for one law (200); n = 8,000: 1.72 percentage points for a design with the four laws pooled (160 samples), 3.45 for one law (40); of a rate of 10%: n = 2,000: 1.06; n = 8,000: 2.37. The rows above give the number of samples each rate is computed from. The pairs of the power table are not independent (the wrong forms of one sample share its data); the standard error of a share of samples with 40 samples (n = 2,000), 8 samples (n = 8,000) is at most 7.9 and 17.7 percentage points. Wrong forms by law (of eleven templates): log: 9; power: 10; kink: no record; saturation: no record.

Seconds per sample at n = 2,000 (all its K): size only 6.4 (15 samples), with the power part 47.5 (10).
Seconds per sample at n = 8,000 (all its K): size only 14.9 (5 samples), with the power part nan (0).

Total 0.18 worker-hours for 30 samples. Calibrated quantiles computed by the simulated fallback instead of Imhof's formula: 2.

