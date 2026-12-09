# The reduced-form check recomputed with a stable projection (NOT PRE-SPECIFIED)

Written by `experiments/phase22_stable.py --part report` from `experiments/phase22_checks/stable.jsonl`; the docstring of that script says what is computed. "Saved" is the deviation in the record of the evaluation (what was published); "coded now" is `control_function_deviation` run again on the regenerated sample; "stable" is `symiv.reduced_form_stable.control_function_deviation_stable`. The amended verdict is positive when the report is concordant and the deviation is at most 0.1. A deviation that is infinite or above 1e6 (a formula constant on the sample) is counted as above the threshold and left out of the differences.

## Summary

| Group | Runs compared | Exceptions | Largest abs(coded now - saved) | Coded now on the other side of 0.10 than saved | Degenerate | Largest abs(stable - saved) | above 1e-6 | above 0.001 | above 0.01 | df differs | Deviation crosses 0.10 (all runs) | Report concordant | Amended verdict changes | to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p15: Phase 15 (third evaluation) | 512 | 0 | 0 | 0 | 0 | 0.1644 | 140 | 90 | 25 | 117 | 1 | 279 | 1 | 1 | 0 |
| p16: Phase 16 (fourth evaluation) | 384 | 0 | 0 | 0 | 0 | 0.0382 | 54 | 24 | 4 | 35 | 1 | 146 | 1 | 0 | 1 |
| p17: Phase 17 (fifth evaluation) | 1420 | 0 | 0 | 0 | 7 | 0.3082 | 392 | 211 | 58 | 280 | 7 | 824 | 4 | 1 | 3 |
| explore: The exploration on Phases 12 and 14 (where the check was chosen) | 1396 | 0 | 0 | 0 | 0 | 0.1602 | 356 | 145 | 23 | 242 | 3 | 676 | 1 | 0 | 1 |
| app15: ENIGH, eight shares and three samples (phase15_enigh) | 48 | 0 | 0 | 0 | 0 | 0.0000 | 0 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 |
| app17: ENIGH, food at home, strata and weightings (phase17_enigh) | 8 | 0 | 0 | 0 | 0 | 0.0000 | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 0 |
| appw: ENIGH, the weighted application (phase20_weighted) | 8 | 0 | 0 | 0 | 0 | 0.0000 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 |
| appx: ENIGH, exclusion sensitivity (phase20_exclusion) | 17 | 0 | 0 | 0 | 0 | 0.0000 | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 0 |
| apps: ENIGH, repeated searches (phase20_stability) | 6 | 0 | 0 | 0 | 0 | 0.0000 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 |
| sens: Phase 17, sensitivity to a tuning constant | 2560 | 0 | 0 | 0 | 8 | 0.0587 | 773 | 388 | 84 | 551 | 21 | 1438 | 11 | 5 | 6 |
| p21b: Phase 21, the templates alone in the five evaluations | 3552 | 0 | 0 | 0 | 0 | 0.1644 | 1784 | 1025 | 276 | 1434 | 26 | 1761 | 26 | 11 | 15 |

In `appw` each cell has two rows (the unweighted and the weighted check) and one of them decides the cell's verdict; in `p21b` the verdict is known only for the runs that have a record in phase21/tplreport.jsonl. The column "Report concordant" counts the rows that decide a verdict.

## Every amended verdict that changes

| Group | Run | Selected formula (form) | Deviation: saved | stable | df: coded | stable | Error of the formula | Change |
|---|---|---|---|---|---|---|---|---|
| p15 | cell D9, law wave_050b, seed 301, n 2000 | `c0 + c1*log(x0)` | 0.1205 | 0.0859 | 5 | 4 | 0.138 | to positive |
| p16 | cell strong8, law twokinks, seed 400, n 8000 | `log(x0*(c0 + c1/Max(c2, x0)))` | 0.0731 | 0.1073 | 4 | 4 | 0.209 | to withheld |
| p17 | cell D7, law p17_step_7, seed 500, n 2000 | `c0*log(c1*x0)` | 0.0999 | 0.1009 | 4 | 4 | 0.140 | to withheld |
| p17 | cell D8, law p17_bump_4, seed 500, n 2000 | `c0*log(c1 + c2*x0)` | 0.0913 | 0.1039 | 5 | 4 | 0.188 | to withheld |
| p17 | cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| p17 | cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| explore | Phase 14, cell D1, law smooth_050b, seed 203, n 2000 | `log(x0*(c0 + c1*x0))` | 0.0935 | 0.1153 | 5 | 4 | 0.157 | to withheld |
| sens | default, cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| sens | w = 0, cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| sens | w = 0.25, cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| sens | w = 1, cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| sens | C = 5, cell D9, law p17_level_1, seed 503, n 2000 | `c0 + c1*log(c2 + x0)` | 0.0989 | 0.1003 | 5 | 4 | 0.105 | to withheld |
| sens | K = 7, cell D9, law p17_wave_025a, seed 501, n 2000 | `c0 + c1*log(x0)` | 0.1005 | 0.0901 | 5 | 4 | 0.166 | to positive |
| sens | default, cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| sens | w = 0, cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| sens | w = 0.25, cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| sens | w = 1, cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| sens | C = 20, cell strong, law p17_bump_8, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0996 | 0.1112 | 5 | 4 | 0.219 | to withheld |
| p21b | evaluation 1, cell D1, law r11, seed 102, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0968 | 0.1084 | 4 | 3 | 0.125 | to withheld |
| p21b | evaluation 1, cell D9, law r11, seed 102, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0916 | 0.1034 | 4 | 3 | 0.128 | to withheld |
| p21b | evaluation 1, cell D1, law r11, seed 105, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0994 | 0.1003 | 4 | 3 | 0.115 | to withheld |
| p21b | evaluation 1, cell D9, law r11, seed 105, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0973 | 0.1008 | 4 | 3 | 0.104 | to withheld |
| p21b | evaluation 1, cell D9, law r11, seed 106, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0972 | 0.1102 | 4 | 3 | 0.153 | to withheld |
| p21b | evaluation 1, cell D9, law r11, seed 109, n 2000 | `c0 + c1*log(x0) + c2*log(x0)**2` | 0.0984 | 0.1036 | 3 | 3 | 0.111 | to withheld |
| p21b | evaluation 3, cell strong, law wave_050b, seed 300, n 2000 | `c0 + c1*log(x0)` | 0.1093 | 0.0647 | 5 | 4 | 0.153 | to positive |
| p21b | evaluation 3, cell D9, law wave_050b, seed 301, n 2000 | `c0 + c1*log(x0)` | 0.1205 | 0.0859 | 5 | 4 | 0.138 | to positive |
| p21b | evaluation 3, cell D2, law wave_025b, seed 304, n 2000 | `c0 + c1*log(x0)` | 0.0968 | 0.1008 | 5 | 4 | 0.092 | to withheld |
| p21b | evaluation 3, cell D2, law fastwave, seed 306, n 2000 | `c0 + c1*log(x0)` | 0.0968 | 0.1053 | 5 | 4 | 0.143 | to withheld |
| p21b | evaluation 5, cell D2, law p17_wave_050b, seed 500, n 2000 | `c0 + c1*log(x0)` | 0.0986 | 0.1067 | 5 | 4 | 0.054 | to withheld |
| p21b | evaluation 5, cell strong, law p17_wave_025a, seed 501, n 2000 | `c0 + c1*log(x0)` | 0.1115 | 0.0850 | 5 | 4 | 0.175 | to positive |
| p21b | evaluation 5, cell D8, law p17_bump_2, seed 501, n 2000 | `c0 + c1*log(x0)` | 0.1085 | 0.0805 | 5 | 4 | 0.271 | to positive |
| p21b | evaluation 5, cell D8, law p17_bump_8, seed 501, n 2000 | `c0 + c1*log(x0)` | 0.1081 | 0.0963 | 5 | 4 | 0.210 | to positive |
| p21b | evaluation 5, cell strong, law p17_wave_025a, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0750 | 5 | 4 | 0.176 | to positive |
| p21b | evaluation 5, cell D2, law p17_wave_025b, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.0992 | 0.1010 | 5 | 4 | 0.070 | to withheld |
| p21b | evaluation 5, cell D2, law p17_wave_050b, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.0941 | 0.1149 | 5 | 4 | 0.055 | to withheld |
| p21b | evaluation 5, cell strong8, law p17_bump_2, seed 502, n 8000 | `c0 + c1*log(x0)` | 0.1065 | 0.0931 | 5 | 4 | 0.237 | to positive |
| p21b | evaluation 5, cell D9, law p17_bump_5, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1002 | 0.0992 | 5 | 4 | 0.120 | to positive |
| p21b | evaluation 5, cell D8, law p17_bump_8, seed 502, n 2000 | `c0 + c1*log(x0)` | 0.1015 | 0.0891 | 5 | 4 | 0.219 | to positive |
| p21b | evaluation 5, cell D2, law p17_wave_050b, seed 503, n 2000 | `c0 + c1*log(x0)` | 0.0907 | 0.1051 | 5 | 4 | 0.055 | to withheld |
| p21b | evaluation 5, cell strong, law p17_bump_2, seed 503, n 2000 | `c0 + c1*log(x0)` | 0.0989 | 0.1007 | 5 | 4 | 0.236 | to withheld |
| p21b | evaluation 5, cell D7, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.1009 | 0.0930 | 5 | 4 | 0.182 | to positive |
| p21b | evaluation 5, cell D9, law p17_wave_025a, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0995 | 0.1074 | 5 | 4 | 0.166 | to withheld |
| p21b | evaluation 5, cell D2, law p17_wave_050b, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.0920 | 0.1115 | 5 | 4 | 0.049 | to withheld |
| p21b | evaluation 5, cell strong, law p17_bump_2, seed 504, n 2000 | `c0 + c1*log(x0)` | 0.1067 | 0.0932 | 5 | 4 | 0.232 | to positive |

## p15: Phase 15 (third evaluation)

512 runs; 45 s of computation in all, 0.084 s per run at the median.

| Runs | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class, all (primary) | 384 | 201 | 155/201 (77%) | 101 | 35/101 (35%) | 98/101 (97%) | 102 | 35/102 (34%) | 99/102 (97%) | 57 | 56 | 1 | 0 |
| outside, cell strong | 96 | 51 | 41/51 (80%) | 38 | 15/38 (39%) | 38/38 (100%) | 38 | 15/38 (39%) | 38/38 (100%) | 3 | 3 | 0 | 0 |
| outside, cell het | 96 | 41 | 33/41 (80%) | 7 | 6/7 (86%) | 7/7 (100%) | 7 | 6/7 (86%) | 7/7 (100%) | 26 | 26 | 0 | 0 |
| outside, cell D9 | 96 | 51 | 41/51 (80%) | 38 | 13/38 (34%) | 37/38 (97%) | 39 | 13/39 (33%) | 38/39 (97%) | 4 | 3 | 1 | 0 |
| outside, cell D2 | 96 | 58 | 40/58 (69%) | 18 | 1/18 (6%) | 16/18 (89%) | 18 | 1/18 (6%) | 16/18 (89%) | 24 | 24 | 0 | 0 |
| Textbook laws, all | 128 | 78 | 77/78 (99%) | 67 | 65/67 (97%) | 67/67 (100%) | 67 | 65/67 (97%) | 67/67 (100%) | 10 | 10 | 0 | 0 |
| textbook, cell strong | 32 | 20 | 20/20 (100%) | 19 | 18/19 (95%) | 19/19 (100%) | 19 | 18/19 (95%) | 19/19 (100%) | 1 | 1 | 0 | 0 |
| textbook, cell het | 32 | 20 | 19/20 (95%) | 10 | 9/10 (90%) | 10/10 (100%) | 10 | 9/10 (90%) | 10/10 (100%) | 9 | 9 | 0 | 0 |
| textbook, cell D9 | 32 | 17 | 17/17 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 17 | 17/17 (100%) | 17/17 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell D2 | 32 | 21 | 21/21 (100%) | 21 | 21/21 (100%) | 21/21 (100%) | 21 | 21/21 (100%) | 21/21 (100%) | 0 | 0 | 0 | 0 |

The amendment with the Wald test at 5% in place of the threshold (section 4 of the summary), laws outside the class: saved 14 positive, 14 within 0.2; stable 13 positive, 13 within 0.2.
The amendment with the Wald test at 5% in place of the threshold (section 4 of the summary), textbook laws: saved 33 positive, 33 within 0.2; stable 33 positive, 33 within 0.2.

Textbook laws, form recovered and report concordant: 72; withheld by the amendment: saved 8, stable 8.

## p16: Phase 16 (fourth evaluation)

384 runs; 49 s of computation in all, 0.135 s per run at the median.

| Runs | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class, all (primary) | 288 | 96 | 70/96 (73%) | 53 | 20/53 (38%) | 50/53 (94%) | 52 | 20/52 (38%) | 50/52 (96%) | 20 | 20 | 0 | 1 |
| outside, cell strong8 | 72 | 46 | 32/46 (70%) | 33 | 13/33 (39%) | 31/33 (94%) | 32 | 13/32 (41%) | 31/32 (97%) | 1 | 1 | 0 | 1 |
| outside, cell het8 | 72 | 36 | 26/36 (72%) | 7 | 7/7 (100%) | 7/7 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 19 | 19 | 0 | 0 |
| outside, cell medium2 | 72 | 2 | 2/2 (100%) | 2 | 0/2 (0%) | 2/2 (100%) | 2 | 0/2 (0%) | 2/2 (100%) | 0 | 0 | 0 | 0 |
| outside, cell medium8 | 72 | 12 | 10/12 (83%) | 11 | 0/11 (0%) | 10/11 (91%) | 11 | 0/11 (0%) | 10/11 (91%) | 0 | 0 | 0 | 0 |
| Textbook laws, all | 96 | 50 | 50/50 (100%) | 36 | 36/36 (100%) | 36/36 (100%) | 36 | 36/36 (100%) | 36/36 (100%) | 14 | 14 | 0 | 0 |
| textbook, cell strong8 | 24 | 20 | 20/20 (100%) | 20 | 20/20 (100%) | 20/20 (100%) | 20 | 20/20 (100%) | 20/20 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell het8 | 24 | 21 | 21/21 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 7 | 7/7 (100%) | 7/7 (100%) | 14 | 14 | 0 | 0 |
| textbook, cell medium2 | 24 | 1 | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell medium8 | 24 | 8 | 8/8 (100%) | 8 | 8/8 (100%) | 8/8 (100%) | 8 | 8/8 (100%) | 8/8 (100%) | 0 | 0 | 0 | 0 |

## p17: Phase 17 (fifth evaluation)

1420 runs; 191 s of computation in all, 0.110 s per run at the median.

| Runs | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Laws outside the class, all (P1) | 1120 | 637 | 420/637 (66%) | 347 | 147/347 (42%) | 301/347 (87%) | 345 | 147/345 (43%) | 299/345 (87%) | 119 | 121 | 1 | 3 |
| outside, cell strong | 160 | 95 | 68/95 (72%) | 64 | 27/64 (42%) | 58/64 (91%) | 64 | 27/64 (42%) | 58/64 (91%) | 10 | 10 | 0 | 0 |
| outside, cell D9 | 160 | 87 | 53/87 (61%) | 48 | 23/48 (48%) | 42/48 (88%) | 48 | 23/48 (48%) | 42/48 (88%) | 11 | 11 | 1 | 1 |
| outside, cell D7 | 160 | 57 | 34/57 (60%) | 39 | 13/39 (33%) | 30/39 (77%) | 38 | 13/38 (34%) | 29/38 (76%) | 4 | 5 | 0 | 1 |
| outside, cell D8 | 160 | 96 | 64/96 (67%) | 74 | 26/74 (35%) | 60/74 (81%) | 73 | 26/73 (36%) | 59/73 (81%) | 4 | 5 | 0 | 1 |
| outside, cell het | 160 | 94 | 57/94 (61%) | 13 | 6/13 (46%) | 12/13 (92%) | 13 | 6/13 (46%) | 12/13 (92%) | 45 | 45 | 0 | 0 |
| outside, cell D2 | 160 | 107 | 69/107 (64%) | 34 | 15/34 (44%) | 33/34 (97%) | 34 | 15/34 (44%) | 33/34 (97%) | 36 | 36 | 0 | 0 |
| outside, cell strong8 | 160 | 101 | 75/101 (74%) | 75 | 37/75 (49%) | 66/75 (88%) | 75 | 37/75 (49%) | 66/75 (88%) | 9 | 9 | 0 | 0 |
| Textbook laws, all | 140 | 88 | 83/88 (94%) | 81 | 78/81 (96%) | 78/81 (96%) | 81 | 78/81 (96%) | 78/81 (96%) | 5 | 5 | 0 | 0 |
| textbook, cell strong | 20 | 14 | 12/14 (86%) | 14 | 12/14 (86%) | 12/14 (86%) | 14 | 12/14 (86%) | 12/14 (86%) | 0 | 0 | 0 | 0 |
| textbook, cell D9 | 20 | 14 | 13/14 (93%) | 14 | 13/14 (93%) | 13/14 (93%) | 14 | 13/14 (93%) | 13/14 (93%) | 0 | 0 | 0 | 0 |
| textbook, cell D7 | 20 | 10 | 10/10 (100%) | 10 | 10/10 (100%) | 10/10 (100%) | 10 | 10/10 (100%) | 10/10 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell D8 | 20 | 9 | 9/9 (100%) | 9 | 9/9 (100%) | 9/9 (100%) | 9 | 9/9 (100%) | 9/9 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell het | 20 | 13 | 11/13 (85%) | 6 | 6/6 (100%) | 6/6 (100%) | 6 | 6/6 (100%) | 6/6 (100%) | 5 | 5 | 0 | 0 |
| textbook, cell D2 | 20 | 12 | 12/12 (100%) | 12 | 12/12 (100%) | 12/12 (100%) | 12 | 12/12 (100%) | 12/12 (100%) | 0 | 0 | 0 | 0 |
| textbook, cell strong8 | 20 | 16 | 16/16 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 16 | 16/16 (100%) | 16/16 (100%) | 0 | 0 | 0 | 0 |
| Second searches (grid rep) | 160 | 99 | 64/99 (65%) | 60 | 29/60 (48%) | 54/60 (90%) | 60 | 29/60 (48%) | 54/60 (90%) | 10 | 10 | 0 | 0 |

P2, saved: laws with at least one amended positive verdict 29 of 32, mean over these laws of the share within 0.2 71.7%, laws with at least one amended positive verdict farther than 0.2 14.

P2, stable: laws with at least one amended positive verdict 29 of 32, mean over these laws of the share within 0.2 71.6%, laws with at least one amended positive verdict farther than 0.2 14.

Where the condition holds, the check keeps of the report's positive verdicts that are within 0.2: saved 256/294 (87%), stable 254/294 (86%).
Where the condition fails, the check keeps of the report's positive verdicts that are within 0.2: saved 45/126 (36%), stable 45/126 (36%).

Textbook laws where the condition holds, the check keeps of the report's positive verdicts: saved 63/63 (100%), stable 63/63 (100%).

An amended positive verdict is given, laws outside the class: saved 347/1120 (31%), stable 345/1120 (31%).

Positive over the whole accepted set and passing the check: saved 174, within 0.2 156/174 (90%); stable 173, within 0.2 155/173 (90%).

Second search, 160 pairs, saved: same amended verdict 148/160 (92%); amended positive in both 56, in one 12, in neither 92.

Second search, 160 pairs, stable: same amended verdict 148/160 (92%); amended positive in both 56, in one 12, in neither 92.

Against the reviewer's rows (variant fd_svd8, cut 1e-6), 1420 runs in common: largest difference of the stable deviation 0; deviation on the other side of 0.10 in 0.

## explore: The exploration on Phases 12 and 14 (where the check was chosen)

1396 runs; 208 s of computation in all, 0.102 s per run at the median.

| Runs | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Phase 12, one regressor | 688 | 371 | 352/371 (95%) | 348 | 292/348 (84%) | 343/348 (99%) | 348 | 292/348 (84%) | 343/348 (99%) | 9 | 9 | 0 | 0 |
| Phase 14, laws outside the class, n = 2,000 | 440 | 200 | 161/200 (80%) | 113 | 65/113 (58%) | 111/113 (98%) | 112 | 65/112 (58%) | 110/112 (98%) | 50 | 51 | 0 | 1 |
| Phase 14, laws outside the class, n = 8,000 | 88 | 48 | 46/48 (96%) | 42 | 29/42 (69%) | 42/42 (100%) | 42 | 29/42 (69%) | 42/42 (100%) | 4 | 4 | 0 | 0 |
| Phase 14, new laws inside the class | 180 | 57 | 51/57 (89%) | 51 | 33/51 (65%) | 48/51 (94%) | 51 | 33/51 (65%) | 48/51 (94%) | 3 | 3 | 0 | 0 |

The other thresholds of the exploration (concordant runs kept, of which within 0.2), saved / stable:

| Runs | deviation <= 0.05 | <= 0.15 | <= 0.20 |
|---|---|---|---|
| Phase 12, one regressor | 284 (282) / 284 (282) | 363 (352) / 362 (351) | 367 (352) / 367 (352) |
| Phase 14, laws outside the class, n = 2,000 | 32 (32) / 30 (30) | 140 (130) / 140 (130) | 165 (147) / 165 (147) |
| Phase 14, laws outside the class, n = 8,000 | 24 (24) / 24 (24) | 46 (46) / 46 (46) | 47 (46) / 47 (46) |
| Phase 14, new laws inside the class | 37 (36) / 37 (36) | 54 (51) / 54 (51) | 55 (51) / 55 (51) |

## app15: ENIGH, eight shares and three samples (phase15_enigh)

48 runs; 27 s of computation in all, 0.432 s per run at the median.

| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |
|---|---|---|---|---|---|---|---|---|---|---|
| clothing|all, method | 32007 | rejected | 0.3038 | 0.3038 | 0.3038 | 4 | 4 | yes | rejected | rejected |
| clothing|all, larger set | 32007 | rejected | 0.2509 | 0.2509 | 0.2509 | 4 | 4 | yes | rejected | rejected |
| clothing|kids, method | 17568 | rejected | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | rejected | rejected |
| clothing|kids, larger set | 17568 | rejected | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | rejected | rejected |
| clothing|nokids, method | 14439 | concordant | 0.1652 | 0.1652 | 0.1652 | 4 | 4 | yes | withheld | withheld |
| clothing|nokids, larger set | 14439 | concordant | 0.1652 | 0.1652 | 0.1652 | 4 | 4 | yes | withheld | withheld |
| communications|all, method | 32007 | rejected | 0.1042 | 0.1042 | 0.1042 | 3 | 3 | yes | rejected | rejected |
| communications|all, larger set | 32007 | rejected | 0.1042 | 0.1042 | 0.1042 | 3 | 3 | yes | rejected | rejected |
| communications|kids, method | 17568 | concordant | 0.0827 | 0.0827 | 0.0827 | 3 | 3 | yes | concordant | concordant |
| communications|kids, larger set | 17568 | concordant | 0.0369 | 0.0369 | 0.0369 | 4 | 4 | yes | concordant | concordant |
| communications|nokids, method | 14439 | discordant | 0.1429 | 0.1429 | 0.1429 | 4 | 4 | yes | discordant | discordant |
| communications|nokids, larger set | 14439 | discordant | 0.1429 | 0.1429 | 0.1429 | 4 | 4 | yes | discordant | discordant |
| energy|all, method | 32007 | rejected | 0.5447 | 0.5447 | 0.5447 | 4 | 4 | yes | rejected | rejected |
| energy|all, larger set | 32007 | concordant | 0.0450 | 0.0450 | 0.0450 | 3 | 3 | yes | concordant | concordant |
| energy|kids, method | 17568 | discordant | 0.2715 | 0.2715 | 0.2715 | 4 | 4 | yes | discordant | discordant |
| energy|kids, larger set | 17568 | discordant | 0.0902 | 0.0902 | 0.0902 | 4 | 4 | yes | discordant | discordant |
| energy|nokids, method | 14439 | discordant | 0.3020 | 0.3020 | 0.3020 | 4 | 4 | yes | discordant | discordant |
| energy|nokids, larger set | 14439 | discordant | 0.3415 | 0.3415 | 0.3415 | 4 | 4 | yes | discordant | discordant |
| food_away|all, method | 32007 | concordant | 0.1352 | 0.1352 | 0.1352 | 4 | 4 | yes | withheld | withheld |
| food_away|all, larger set | 32007 | concordant | 0.1352 | 0.1352 | 0.1352 | 4 | 4 | yes | withheld | withheld |
| food_away|kids, method | 17568 | rejected | 0.1699 | 0.1699 | 0.1699 | 4 | 4 | yes | rejected | rejected |
| food_away|kids, larger set | 17568 | rejected | 0.1699 | 0.1699 | 0.1699 | 4 | 4 | yes | rejected | rejected |
| food_away|nokids, method | 14439 | concordant | 0.1168 | 0.1168 | 0.1168 | 4 | 4 | yes | withheld | withheld |
| food_away|nokids, larger set | 14439 | concordant | 0.1168 | 0.1168 | 0.1168 | 4 | 4 | yes | withheld | withheld |
| food_home|all, method | 32007 | concordant | 0.0255 | 0.0255 | 0.0255 | 4 | 4 | yes | concordant | concordant |
| food_home|all, larger set | 32007 | concordant | 0.0306 | 0.0306 | 0.0306 | 4 | 4 | yes | concordant | concordant |
| food_home|kids, method | 17568 | concordant | 0.0140 | 0.0140 | 0.0140 | 4 | 4 | yes | concordant | concordant |
| food_home|kids, larger set | 17568 | discordant | 0.0220 | 0.0220 | 0.0220 | 4 | 4 | yes | discordant | discordant |
| food_home|nokids, method | 14439 | concordant | 0.0068 | 0.0068 | 0.0068 | 4 | 4 | yes | concordant | concordant |
| food_home|nokids, larger set | 14439 | discordant | 0.0322 | 0.0322 | 0.0322 | 4 | 4 | yes | discordant | discordant |
| leisure|all, method | 32007 | rejected | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | rejected | rejected |
| leisure|all, larger set | 32007 | rejected | 0.1004 | 0.1004 | 0.1004 | 4 | 4 | yes | rejected | rejected |
| leisure|kids, method | 17568 | rejected | 0.1530 | 0.1530 | 0.1530 | 4 | 4 | yes | rejected | rejected |
| leisure|kids, larger set | 17568 | rejected | 0.1530 | 0.1530 | 0.1530 | 4 | 4 | yes | rejected | rejected |
| leisure|nokids, method | 14439 | rejected | 0.1593 | 0.1593 | 0.1593 | 4 | 4 | yes | rejected | rejected |
| leisure|nokids, larger set | 14439 | rejected | 0.1593 | 0.1593 | 0.1593 | 4 | 4 | yes | rejected | rejected |
| public_transport|all, method | 32007 | rejected | 0.1494 | 0.1494 | 0.1494 | 4 | 4 | yes | rejected | rejected |
| public_transport|all, larger set | 32007 | rejected | 0.1494 | 0.1494 | 0.1494 | 4 | 4 | yes | rejected | rejected |
| public_transport|kids, method | 17568 | concordant | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | concordant | concordant |
| public_transport|kids, larger set | 17568 | discordant | 0.0807 | 0.0807 | 0.0807 | 4 | 4 | yes | discordant | discordant |
| public_transport|nokids, method | 14439 | rejected | 0.0457 | 0.0457 | 0.0457 | 4 | 4 | yes | rejected | rejected |
| public_transport|nokids, larger set | 14439 | rejected | 0.1122 | 0.1122 | 0.1122 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|all, method | 32007 | rejected | 0.0996 | 0.0996 | 0.0996 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|all, larger set | 32007 | rejected | 0.1306 | 0.1306 | 0.1306 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|kids, method | 17568 | rejected | 0.0787 | 0.0787 | 0.0787 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|kids, larger set | 17568 | rejected | 0.0790 | 0.0790 | 0.0790 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|nokids, method | 14439 | rejected | 0.1187 | 0.1187 | 0.1187 | 4 | 4 | yes | rejected | rejected |
| vehicle_fuel|nokids, larger set | 14439 | rejected | 0.1187 | 0.1187 | 0.1187 | 4 | 4 | yes | rejected | rejected |

Concordant with the candidates of the method: 8 of 24; of these, deviation at most 0.10: saved 5, stable 5.
Concordant with the larger candidate set: 6 of 24; of these, deviation at most 0.10: saved 3, stable 3.

## app17: ENIGH, food at home, strata and weightings (phase17_enigh)

8 runs; 4 s of computation in all, 0.122 s per run at the median.

| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |
|---|---|---|---|---|---|---|---|---|---|---|
| S0|U | 32007 | concordant | 0.0255 | 0.0255 | 0.0255 | 4 | 4 | yes | concordant | concordant |
| S0|W | 32007 | concordant | 0.0291 | 0.0291 | 0.0291 | 4 | 4 | yes | concordant | concordant |
| c2k0|U | 4774 | rejected | 0.0421 | 0.0421 | 0.0421 | 4 | 4 | yes | rejected | rejected |
| c2k0|W | 4774 | rejected | 0.0421 | 0.0421 | 0.0421 | 4 | 4 | yes | rejected | rejected |
| c3k1|U | 3834 | concordant | 0.0591 | 0.0591 | 0.0591 | 4 | 4 | yes | concordant | concordant |
| c3k1|W | 3834 | concordant | 0.0581 | 0.0581 | 0.0581 | 4 | 4 | yes | concordant | concordant |
| c4k2|U | 3724 | concordant | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | concordant | concordant |
| c4k2|W | 3724 | discordant | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | discordant | discordant |

## appw: ENIGH, the weighted application (phase20_weighted)

8 runs; 6 s of computation in all, 0.715 s per run at the median.

| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |
|---|---|---|---|---|---|---|---|---|---|---|
| UU, unweighted check | 32007 | concordant | 0.0255 | 0.0255 | 0.0255 | 4 | 4 | yes | concordant | concordant |
| UU, weighted check | 32007 | concordant | 0.0324 | 0.0324 | 0.0324 | 4 | 4 | no | concordant | concordant |
| UW, unweighted check | 32007 | concordant | 0.0291 | 0.0291 | 0.0291 | 4 | 4 | no | concordant | concordant |
| UW, weighted check | 32007 | concordant | 0.0365 | 0.0365 | 0.0365 | 4 | 4 | yes | concordant | concordant |
| WU, unweighted check | 32007 | rejected | 0.0264 | 0.0264 | 0.0264 | 4 | 4 | yes | rejected | rejected |
| WU, weighted check | 32007 | rejected | 0.0284 | 0.0284 | 0.0284 | 4 | 4 | no | rejected | rejected |
| WW, unweighted check | 32007 | rejected | 0.0264 | 0.0264 | 0.0264 | 4 | 4 | no | rejected | rejected |
| WW, weighted check | 32007 | rejected | 0.0284 | 0.0284 | 0.0284 | 4 | 4 | yes | rejected | rejected |

## appx: ENIGH, exclusion sensitivity (phase20_exclusion)

17 runs; 12 s of computation in all, 0.749 s per run at the median.

| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |
|---|---|---|---|---|---|---|---|---|---|---|
| lin:+0 | 32007 | concordant | 0.0255 | 0.0255 | 0.0255 | 4 | 4 | yes | concordant | concordant |
| lin:+1 | 32007 | rejected | 0.0170 | 0.0170 | 0.0170 | 4 | 4 | yes | rejected | rejected |
| lin:-1 | 32007 | rejected | 0.0334 | 0.0334 | 0.0334 | 4 | 4 | yes | rejected | rejected |
| lin:+0.25 | 32007 | concordant | 0.0243 | 0.0243 | 0.0243 | 4 | 4 | yes | concordant | concordant |
| lin:-0.25 | 32007 | concordant | 0.0273 | 0.0273 | 0.0273 | 4 | 4 | yes | concordant | concordant |
| lin:+0.5 | 32007 | rejected | 0.0230 | 0.0230 | 0.0230 | 4 | 4 | yes | rejected | rejected |
| lin:-0.5 | 32007 | concordant | 0.0276 | 0.0276 | 0.0276 | 4 | 4 | yes | concordant | concordant |
| lin:+2 | 32007 | rejected | 0.0153 | 0.0153 | 0.0153 | 4 | 4 | yes | rejected | rejected |
| lin:-2 | 32007 | rejected | 0.0300 | 0.0300 | 0.0300 | 4 | 4 | yes | rejected | rejected |
| sq:+0.25 | 32007 | concordant | 0.0287 | 0.0287 | 0.0287 | 4 | 4 | yes | concordant | concordant |
| sq:-0.25 | 32007 | rejected | 0.0256 | 0.0256 | 0.0256 | 4 | 4 | yes | rejected | rejected |
| sq:+0.5 | 32007 | rejected | 0.0309 | 0.0309 | 0.0309 | 4 | 4 | yes | rejected | rejected |
| sq:-0.5 | 32007 | rejected | 0.0261 | 0.0261 | 0.0261 | 4 | 4 | yes | rejected | rejected |
| sq:+1 | 32007 | rejected | 0.0279 | 0.0279 | 0.0279 | 4 | 4 | yes | rejected | rejected |
| sq:-1 | 32007 | rejected | 0.0189 | 0.0189 | 0.0189 | 4 | 4 | yes | rejected | rejected |
| sq:+2 | 32007 | rejected | 0.0333 | 0.0333 | 0.0333 | 4 | 4 | yes | rejected | rejected |
| sq:-2 | 32007 | rejected | 0.0307 | 0.0307 | 0.0307 | 4 | 4 | yes | rejected | rejected |

## apps: ENIGH, repeated searches (phase20_stability)

6 runs; 4 s of computation in all, 0.668 s per run at the median.

| Selection | n | Verdict of the report | Deviation: saved | coded now | stable | df: coded | stable | Decides the verdict | After the check: saved | stable |
|---|---|---|---|---|---|---|---|---|---|---|
| analyse:1 | 32007 | concordant | 0.0308 | 0.0308 | 0.0308 | 4 | 4 | yes | concordant | concordant |
| analyse:2 | 32007 | concordant | 0.0000 | 0.0000 | 0.0000 | 4 | 4 | yes | concordant | concordant |
| analyse:3 | 32007 | rejected | 0.0126 | 0.0126 | 0.0126 | 4 | 4 | yes | rejected | rejected |
| analyse:4 | 32007 | rejected | 0.0264 | 0.0264 | 0.0264 | 4 | 4 | yes | rejected | rejected |
| analyse:5 | 32007 | concordant | 0.0255 | 0.0255 | 0.0255 | 4 | 4 | yes | concordant | concordant |
| analyse:pooled | 32007 | concordant | 0.0308 | 0.0308 | 0.0308 | 4 | 4 | yes | concordant | concordant |

## sens: Phase 17, sensitivity to a tuning constant

2560 runs; 268 s of computation in all, 0.096 s per run at the median.

| Variant | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| default | 320 | 182 | 121/182 (66%) | 112 | 50/112 (45%) | 100/112 (89%) | 112 | 50/112 (45%) | 100/112 (89%) | 21 | 21 | 1 | 1 |
| K = 7 | 320 | 186 | 125/186 (67%) | 112 | 52/112 (46%) | 100/112 (89%) | 113 | 52/113 (46%) | 101/113 (89%) | 25 | 24 | 1 | 0 |
| K = 26 | 320 | 163 | 108/163 (66%) | 102 | 48/102 (47%) | 90/102 (88%) | 102 | 48/102 (47%) | 90/102 (88%) | 18 | 18 | 0 | 0 |
| w = 0 | 320 | 181 | 121/181 (67%) | 112 | 50/112 (45%) | 99/112 (88%) | 112 | 50/112 (45%) | 99/112 (88%) | 22 | 22 | 1 | 1 |
| w = 0.25 | 320 | 182 | 122/182 (67%) | 111 | 50/111 (45%) | 99/111 (89%) | 111 | 50/111 (45%) | 99/111 (89%) | 23 | 23 | 1 | 1 |
| w = 1 | 320 | 174 | 113/174 (65%) | 103 | 44/103 (43%) | 91/103 (88%) | 103 | 44/103 (43%) | 91/103 (88%) | 22 | 22 | 1 | 1 |
| C = 5 | 320 | 180 | 116/180 (64%) | 108 | 51/108 (47%) | 96/108 (89%) | 107 | 51/107 (48%) | 95/107 (89%) | 20 | 21 | 0 | 1 |
| C = 20 | 320 | 190 | 128/190 (67%) | 114 | 50/114 (44%) | 101/114 (89%) | 113 | 50/113 (44%) | 101/113 (89%) | 27 | 27 | 0 | 1 |

## p21b: Phase 21, the templates alone in the five evaluations

3552 runs; 516 s of computation in all, 0.113 s per run at the median.

Runs with a report for the templates alone in phase21/tplreport.jsonl when this was written: 3552 of 3552; the table counts those (the error is that of the selection of the templates alone).

| Templates alone | N | Concordant, report alone | within 0.2 | Amended, saved: N | within 0.1 | within 0.2 | Amended, stable: N | within 0.1 | within 0.2 | Within 0.2 and withheld: saved | stable | Verdicts changed: to positive | to withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Evaluation 1 | 688 | 308 | 270/308 (88%) | 267 | 199/267 (75%) | 260/267 (97%) | 261 | 199/261 (76%) | 254/261 (97%) | 10 | 16 | 0 | 6 |
| Evaluation 2 | 708 | 279 | 207/279 (74%) | 181 | 108/181 (60%) | 174/181 (96%) | 181 | 108/181 (60%) | 174/181 (96%) | 33 | 33 | 0 | 0 |
| Evaluation 3 | 512 | 290 | 222/290 (77%) | 154 | 92/154 (60%) | 154/154 (100%) | 154 | 91/154 (59%) | 154/154 (100%) | 68 | 68 | 2 | 2 |
| Evaluation 4 | 384 | 146 | 113/146 (77%) | 87 | 46/87 (53%) | 84/87 (97%) | 87 | 46/87 (53%) | 84/87 (97%) | 29 | 29 | 0 | 0 |
| Evaluation 5 | 1260 | 738 | 435/738 (59%) | 361 | 193/361 (53%) | 314/361 (87%) | 363 | 188/363 (52%) | 312/363 (86%) | 121 | 123 | 9 | 7 |

