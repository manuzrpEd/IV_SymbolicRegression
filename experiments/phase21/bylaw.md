# Phase 21: the tables by law

NOT PRE-SPECIFIED. Computed after the results of the five evaluations had been read, from their records (`experiments/phase21_reanalysis.py`; the conventions are in the docstring of that file).

## 1. Verdicts and errors by law

| Evaluation | Class | Law | N | Within 0.2 | Report positive | of which within 0.1 | within 0.2 | Amended positive | of which within 0.1 | within 0.2 | Within 0.2 with no amended positive verdict | Median error: method | templates alone |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | log | 80 | 76 | 59 | 59 | 59 | 59 (development) | 59 | 59 | 17 | 0.016 | 0.015 |
| 1 | textbook laws | power | 80 | 63 | 58 | 57 | 58 | 58 (development) | 57 | 58 | 5 | 0.019 | 0.019 |
| 1 | textbook laws | kink | 80 | 54 | 46 | 23 | 42 | 42 (development) | 23 | 40 | 14 | 0.145 | 0.149 |
| 1 | textbook laws | saturation | 80 | 56 | 21 | 18 | 20 | 20 (development) | 18 | 20 | 36 | 0.069 | 0.066 |
| 1 | held-out laws | log1p | 20 | 20 | 10 | 10 | 10 | 10 (development) | 10 | 10 | 10 | 0.069 | 0.056 |
| 1 | held-out laws | inverse | 20 | 20 | 19 | 19 | 19 | 19 (development) | 19 | 19 | 1 | 0.006 | 0.531 |
| 1 | held-out laws | expsat | 20 | 18 | 3 | 3 | 3 | 3 (development) | 3 | 3 | 15 | 0.130 | 0.132 |
| 1 | held-out laws | shiftpower | 20 | 20 | 18 | 18 | 18 | 18 (development) | 18 | 18 | 2 | 0.037 | 0.116 |
| 1 | random laws of the grammar (12) | r02 | 24 | 24 | 20 | 14 | 20 | 20 (development) | 14 | 20 | 4 | 0.058 | 0.191 |
| 1 | random laws of the grammar (12) | r01 | 24 | 23 | 4 | 0 | 4 | 4 (development) | 0 | 4 | 19 | 0.152 | 0.156 |
| 1 | random laws of the grammar (12) | r04 | 24 | 21 | 20 | 10 | 18 | 15 (development) | 10 | 15 | 6 | 0.107 | 0.085 |
| 1 | random laws of the grammar (12) | r03 | 24 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.497 | 0.594 |
| 1 | random laws of the grammar (12) | r05 | 24 | 22 | 12 | 7 | 10 | 11 (development) | 7 | 10 | 12 | 0.068 | 0.079 |
| 1 | random laws of the grammar (12) | r06 | 24 | 24 | 16 | 16 | 16 | 16 (development) | 16 | 16 | 8 | 0.048 | 0.397 |
| 1 | random laws of the grammar (12) | r08 | 24 | 7 | 5 | 0 | 0 | 0 (development) | 0 | 0 | 7 | 0.249 | 0.338 |
| 1 | random laws of the grammar (12) | r07 | 24 | 4 | 2 | 0 | 1 | 1 (development) | 0 | 1 | 3 | 0.469 | 0.511 |
| 1 | random laws of the grammar (12) | r09 | 24 | 24 | 13 | 12 | 13 | 13 (development) | 12 | 13 | 11 | 0.070 | 0.514 |
| 1 | random laws of the grammar (12) | r10 | 24 | 1 | 2 | 0 | 0 | 0 (development) | 0 | 0 | 1 | 0.375 | 0.389 |
| 1 | random laws of the grammar (12) | r12 | 24 | 24 | 21 | 20 | 21 | 21 (development) | 20 | 21 | 3 | 0.028 | 0.192 |
| 1 | random laws of the grammar (12) | r11 | 24 | 22 | 22 | 6 | 20 | 18 (development) | 6 | 16 | 6 | 0.129 | 0.125 |
| 2 | laws outside the class, n = 2,000 | arctan | 40 | 26 | 11 | 4 | 11 | 8 (development) | 4 | 8 | 18 | 0.150 | 0.333 |
| 2 | laws outside the class, n = 2,000 | wave | 40 | 1 | 16 | 0 | 1 | 0 (development) | 0 | 0 | 1 | 0.240 | 0.240 |
| 2 | laws outside the class, n = 2,000 | cosroot | 40 | 1 | 8 | 0 | 1 | 1 (development) | 0 | 1 | 0 | 0.250 | 0.326 |
| 2 | laws outside the class, n = 2,000 | localwave | 40 | 30 | 26 | 0 | 26 | 17 (development) | 0 | 17 | 13 | 0.181 | 0.183 |
| 2 | laws outside the class, n = 2,000 | threeknots | 40 | 11 | 17 | 0 | 9 | 5 (development) | 0 | 3 | 8 | 0.253 | 0.755 |
| 2 | laws outside the class, n = 2,000 | smooth_025a | 40 | 40 | 28 | 28 | 28 | 19 (development) | 19 | 19 | 21 | 0.037 | 0.041 |
| 2 | laws outside the class, n = 2,000 | smooth_025b | 40 | 40 | 20 | 20 | 20 | 19 (development) | 19 | 19 | 21 | 0.094 | 0.093 |
| 2 | laws outside the class, n = 2,000 | smooth_050a | 40 | 40 | 24 | 22 | 24 | 19 (development) | 17 | 19 | 21 | 0.078 | 0.079 |
| 2 | laws outside the class, n = 2,000 | smooth_050b | 40 | 39 | 25 | 8 | 25 | 22 (development) | 6 | 22 | 17 | 0.104 | 0.108 |
| 2 | laws outside the class, n = 2,000 | smooth_100a | 40 | 5 | 11 | 0 | 3 | 0 (development) | 0 | 0 | 5 | 0.262 | 0.549 |
| 2 | laws outside the class, n = 2,000 | smooth_100b | 40 | 25 | 14 | 0 | 13 | 3 (development) | 0 | 3 | 22 | 0.176 | 0.294 |
| 2 | laws outside the class, n = 8,000 | arctan | 8 | 8 | 7 | 3 | 7 | 7 (development) | 3 | 7 | 1 | 0.113 | 0.330 |
| 2 | laws outside the class, n = 8,000 | wave | 8 | 0 | 2 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.238 | 0.238 |
| 2 | laws outside the class, n = 8,000 | cosroot | 8 | 2 | 1 | 0 | 1 | 1 (development) | 0 | 1 | 1 | 0.231 | 0.234 |
| 2 | laws outside the class, n = 8,000 | localwave | 8 | 8 | 5 | 0 | 5 | 5 (development) | 0 | 5 | 3 | 0.177 | 0.177 |
| 2 | laws outside the class, n = 8,000 | threeknots | 8 | 6 | 2 | 2 | 2 | 2 (development) | 2 | 2 | 4 | 0.148 | 0.746 |
| 2 | laws outside the class, n = 8,000 | smooth_025a | 8 | 8 | 7 | 7 | 7 | 7 (development) | 7 | 7 | 1 | 0.036 | 0.036 |
| 2 | laws outside the class, n = 8,000 | smooth_025b | 8 | 8 | 7 | 7 | 7 | 7 (development) | 7 | 7 | 1 | 0.067 | 0.071 |
| 2 | laws outside the class, n = 8,000 | smooth_050a | 8 | 8 | 4 | 4 | 4 | 4 (development) | 4 | 4 | 4 | 0.075 | 0.077 |
| 2 | laws outside the class, n = 8,000 | smooth_050b | 8 | 8 | 5 | 4 | 5 | 5 (development) | 4 | 5 | 3 | 0.085 | 0.102 |
| 2 | laws outside the class, n = 8,000 | smooth_100a | 8 | 6 | 3 | 0 | 3 | 0 (development) | 0 | 0 | 6 | 0.192 | 0.546 |
| 2 | laws outside the class, n = 8,000 | smooth_100b | 8 | 8 | 5 | 2 | 5 | 4 (development) | 2 | 4 | 4 | 0.125 | 0.291 |
| 2 | new random laws of the grammar (30) | q01 | 6 | 6 | 4 | 3 | 4 | 4 (development) | 3 | 4 | 2 | 0.013 | 0.092 |
| 2 | new random laws of the grammar (30) | q02 | 6 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.466 | 0.454 |
| 2 | new random laws of the grammar (30) | q03 | 6 | 0 | 1 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.337 | 0.337 |
| 2 | new random laws of the grammar (30) | q04 | 6 | 4 | 1 | 1 | 1 | 1 (development) | 1 | 1 | 3 | 0.102 | 0.102 |
| 2 | new random laws of the grammar (30) | q05 | 6 | 6 | 3 | 3 | 3 | 3 (development) | 3 | 3 | 3 | 0.051 | 0.051 |
| 2 | new random laws of the grammar (30) | q07 | 6 | 4 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 4 | 0.193 | 0.196 |
| 2 | new random laws of the grammar (30) | q06 | 6 | 5 | 4 | 2 | 3 | 4 (development) | 2 | 3 | 2 | 0.113 | 0.192 |
| 2 | new random laws of the grammar (30) | q08 | 6 | 4 | 1 | 0 | 1 | 0 (development) | 0 | 0 | 4 | 0.159 | 0.148 |
| 2 | new random laws of the grammar (30) | q09 | 6 | 1 | 2 | 1 | 1 | 2 (development) | 1 | 1 | 0 | 0.262 | 0.244 |
| 2 | new random laws of the grammar (30) | q10 | 6 | 5 | 5 | 0 | 4 | 3 (development) | 0 | 3 | 2 | 0.128 | 0.172 |
| 2 | new random laws of the grammar (30) | q11 | 6 | 6 | 6 | 5 | 6 | 6 (development) | 5 | 6 | 0 | 0.043 | 0.042 |
| 2 | new random laws of the grammar (30) | q12 | 6 | 2 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 2 | 0.208 | 0.208 |
| 2 | new random laws of the grammar (30) | q13 | 6 | 6 | 5 | 1 | 5 | 5 (development) | 1 | 5 | 1 | 0.120 | 0.160 |
| 2 | new random laws of the grammar (30) | q14 | 6 | 2 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 2 | 0.489 | 0.738 |
| 2 | new random laws of the grammar (30) | q15 | 6 | 6 | 6 | 5 | 6 | 6 (development) | 5 | 6 | 0 | 0.028 | 0.099 |
| 2 | new random laws of the grammar (30) | q16 | 6 | 4 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 4 | 0.128 | 0.123 |
| 2 | new random laws of the grammar (30) | q17 | 6 | 6 | 5 | 5 | 5 | 5 (development) | 5 | 5 | 1 | 0.024 | 0.349 |
| 2 | new random laws of the grammar (30) | q18 | 6 | 1 | 2 | 0 | 1 | 0 (development) | 0 | 0 | 1 | 0.291 | 0.673 |
| 2 | new random laws of the grammar (30) | q19 | 6 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.282 | 0.280 |
| 2 | new random laws of the grammar (30) | q20 | 6 | 3 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 3 | 0.189 | 0.430 |
| 2 | new random laws of the grammar (30) | q21 | 6 | 6 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 6 | 0.157 | 0.159 |
| 2 | new random laws of the grammar (30) | q22 | 6 | 5 | 2 | 0 | 2 | 2 (development) | 0 | 2 | 3 | 0.171 | 0.567 |
| 2 | new random laws of the grammar (30) | q23 | 6 | 5 | 1 | 0 | 1 | 1 (development) | 0 | 1 | 4 | 0.166 | 0.162 |
| 2 | new random laws of the grammar (30) | q24 | 6 | 0 | 1 | 0 | 0 | 1 (development) | 0 | 0 | 0 | 0.310 | 0.274 |
| 2 | new random laws of the grammar (30) | q25 | 6 | 6 | 3 | 3 | 3 | 3 (development) | 3 | 3 | 3 | 0.047 | 0.809 |
| 2 | new random laws of the grammar (30) | q26 | 6 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.285 | 0.285 |
| 2 | new random laws of the grammar (30) | q27 | 6 | 1 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 1 | 0.324 | 0.282 |
| 2 | new random laws of the grammar (30) | q28 | 6 | 6 | 5 | 4 | 5 | 5 (development) | 4 | 5 | 1 | 0.095 | 0.748 |
| 2 | new random laws of the grammar (30) | q29 | 6 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.414 | 0.363 |
| 2 | new random laws of the grammar (30) | q30 | 6 | 0 | 0 | 0 | 0 | 0 (development) | 0 | 0 | 0 | 0.826 | 0.823 |
| 3 | textbook laws | log | 32 | 32 | 31 | 31 | 31 | 24 | 24 | 24 | 8 | 0.012 | 0.012 |
| 3 | textbook laws | power | 32 | 32 | 29 | 29 | 29 | 29 | 29 | 29 | 3 | 0.011 | 0.011 |
| 3 | textbook laws | kink | 32 | 22 | 18 | 13 | 17 | 14 | 12 | 14 | 8 | 0.162 | 0.073 |
| 3 | textbook laws | saturation | 32 | 32 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 0.047 | 0.047 |
| 3 | laws outside the class | atanlog | 32 | 25 | 17 | 0 | 16 | 10 | 0 | 10 | 15 | 0.152 | 0.374 |
| 3 | laws outside the class | fastwave | 32 | 32 | 31 | 0 | 31 | 15 | 0 | 15 | 17 | 0.148 | 0.150 |
| 3 | laws outside the class | ratiowave | 32 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.378 | 0.376 |
| 3 | laws outside the class | twokinks | 32 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.411 | 0.413 |
| 3 | laws outside the class | wave_025a | 32 | 32 | 26 | 18 | 26 | 24 | 18 | 24 | 8 | 0.080 | 0.132 |
| 3 | laws outside the class | wave_025b | 32 | 32 | 28 | 28 | 28 | 16 | 16 | 16 | 16 | 0.090 | 0.091 |
| 3 | laws outside the class | wave_050a | 32 | 32 | 24 | 1 | 24 | 20 | 1 | 20 | 12 | 0.126 | 0.125 |
| 3 | laws outside the class | wave_050b | 32 | 32 | 29 | 0 | 29 | 13 | 0 | 13 | 19 | 0.142 | 0.143 |
| 3 | laws outside the class | wave_100a | 32 | 2 | 7 | 0 | 1 | 2 | 0 | 0 | 2 | 0.435 | 0.456 |
| 3 | laws outside the class | wave_100b | 32 | 0 | 24 | 0 | 0 | 0 | 0 | 0 | 0 | 0.268 | 0.268 |
| 3 | laws outside the class | wave_150a | 32 | 2 | 9 | 0 | 0 | 1 | 0 | 0 | 2 | 0.432 | 0.591 |
| 3 | laws outside the class | wave_150b | 32 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0.414 | 0.491 |
| 4 | textbook laws | log | 24 | 24 | 16 | 16 | 16 | 11 | 11 | 11 | 13 | 0.010 | 0.010 |
| 4 | textbook laws | power | 24 | 21 | 17 | 17 | 17 | 17 | 17 | 17 | 4 | 0.012 | 0.012 |
| 4 | textbook laws | kink | 24 | 11 | 11 | 11 | 11 | 6 | 6 | 6 | 5 | 0.219 | 0.147 |
| 4 | textbook laws | saturation | 24 | 20 | 6 | 6 | 6 | 2 | 2 | 2 | 18 | 0.091 | 0.091 |
| 4 | laws outside the class | atanlog | 24 | 10 | 9 | 1 | 7 | 4 | 1 | 4 | 6 | 0.292 | 0.357 |
| 4 | laws outside the class | fastwave | 24 | 19 | 14 | 0 | 13 | 8 | 0 | 7 | 12 | 0.172 | 0.175 |
| 4 | laws outside the class | ratiowave | 24 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0.440 | 0.433 |
| 4 | laws outside the class | twokinks | 24 | 0 | 2 | 0 | 0 | 1 | 0 | 0 | 0 | 0.498 | 0.498 |
| 4 | laws outside the class | wave_025a | 24 | 23 | 12 | 11 | 12 | 12 | 11 | 12 | 11 | 0.090 | 0.124 |
| 4 | laws outside the class | wave_025b | 24 | 24 | 13 | 7 | 13 | 11 | 5 | 11 | 13 | 0.104 | 0.106 |
| 4 | laws outside the class | wave_050a | 24 | 23 | 11 | 3 | 11 | 10 | 3 | 10 | 13 | 0.166 | 0.149 |
| 4 | laws outside the class | wave_050b | 24 | 16 | 11 | 0 | 11 | 5 | 0 | 5 | 11 | 0.163 | 0.158 |
| 4 | laws outside the class | wave_100a | 24 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | 1 | 0.520 | 0.581 |
| 4 | laws outside the class | wave_100b | 24 | 1 | 9 | 0 | 1 | 0 | 0 | 0 | 1 | 0.291 | 0.291 |
| 4 | laws outside the class | wave_150a | 24 | 2 | 5 | 0 | 2 | 2 | 0 | 1 | 1 | 0.481 | 0.591 |
| 4 | laws outside the class | wave_150b | 24 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0.401 | 0.513 |
| 5 | textbook laws | log | 35 | 35 | 34 | 34 | 34 | 30 | 30 | 30 | 5 | 0.009 | 0.009 |
| 5 | textbook laws | power | 35 | 35 | 35 | 35 | 35 | 35 | 35 | 35 | 0 | 0.008 | 0.008 |
| 5 | textbook laws | kink | 35 | 27 | 18 | 12 | 13 | 15 | 12 | 12 | 15 | 0.045 | 0.045 |
| 5 | textbook laws | saturation | 35 | 31 | 1 | 1 | 1 | 1 | 1 | 1 | 30 | 0.043 | 0.043 |
| 5 | laws outside the class | p17_wave_025a | 35 | 32 | 29 | 0 | 29 | 14 | 0 | 14 | 18 | 0.169 | 0.168 |
| 5 | laws outside the class | p17_wave_025b | 35 | 35 | 29 | 28 | 29 | 25 | 25 | 25 | 10 | 0.072 | 0.070 |
| 5 | laws outside the class | p17_wave_050a | 35 | 35 | 31 | 26 | 31 | 21 | 17 | 21 | 14 | 0.085 | 0.073 |
| 5 | laws outside the class | p17_wave_050b | 35 | 35 | 34 | 34 | 34 | 24 | 24 | 24 | 11 | 0.055 | 0.054 |
| 5 | laws outside the class | p17_wave_100a | 35 | 13 | 10 | 0 | 5 | 3 | 0 | 1 | 12 | 0.215 | 0.356 |
| 5 | laws outside the class | p17_wave_100b | 35 | 5 | 13 | 0 | 2 | 1 | 0 | 0 | 5 | 0.251 | 0.425 |
| 5 | laws outside the class | p17_wave_150a | 35 | 2 | 11 | 0 | 1 | 0 | 0 | 0 | 2 | 0.325 | 0.660 |
| 5 | laws outside the class | p17_wave_150b | 35 | 29 | 23 | 0 | 19 | 12 | 0 | 12 | 17 | 0.154 | 0.306 |
| 5 | laws outside the class | p17_step_1 | 35 | 11 | 18 | 0 | 7 | 6 | 0 | 5 | 6 | 0.268 | 0.288 |
| 5 | laws outside the class | p17_step_2 | 35 | 0 | 17 | 0 | 0 | 1 | 0 | 0 | 0 | 0.255 | 0.382 |
| 5 | laws outside the class | p17_step_3 | 35 | 0 | 6 | 0 | 0 | 1 | 0 | 0 | 0 | 0.476 | 0.754 |
| 5 | laws outside the class | p17_step_4 | 35 | 35 | 35 | 27 | 35 | 25 | 20 | 25 | 10 | 0.092 | 0.092 |
| 5 | laws outside the class | p17_step_5 | 35 | 4 | 6 | 0 | 1 | 0 | 0 | 0 | 4 | 0.530 | 0.639 |
| 5 | laws outside the class | p17_step_6 | 35 | 2 | 10 | 0 | 2 | 0 | 0 | 0 | 2 | 0.374 | 0.778 |
| 5 | laws outside the class | p17_step_7 | 35 | 35 | 24 | 16 | 24 | 24 | 16 | 24 | 11 | 0.093 | 0.133 |
| 5 | laws outside the class | p17_step_8 | 35 | 25 | 2 | 0 | 2 | 1 | 0 | 1 | 24 | 0.181 | 0.438 |
| 5 | laws outside the class | p17_level_1 | 35 | 30 | 22 | 14 | 20 | 22 | 14 | 20 | 10 | 0.084 | 0.188 |
| 5 | laws outside the class | p17_level_2 | 35 | 31 | 20 | 6 | 19 | 11 | 6 | 11 | 20 | 0.137 | 0.157 |
| 5 | laws outside the class | p17_level_3 | 35 | 1 | 11 | 0 | 1 | 2 | 0 | 1 | 0 | 0.794 | 0.728 |
| 5 | laws outside the class | p17_level_4 | 35 | 29 | 26 | 1 | 22 | 20 | 1 | 18 | 11 | 0.143 | 0.140 |
| 5 | laws outside the class | p17_level_5 | 35 | 6 | 4 | 0 | 1 | 1 | 0 | 1 | 5 | 0.526 | 0.970 |
| 5 | laws outside the class | p17_level_6 | 35 | 2 | 11 | 0 | 2 | 2 | 0 | 1 | 1 | 0.837 | 0.902 |
| 5 | laws outside the class | p17_level_7 | 35 | 2 | 8 | 0 | 2 | 4 | 0 | 1 | 1 | 0.771 | 0.991 |
| 5 | laws outside the class | p17_level_8 | 35 | 21 | 21 | 2 | 16 | 2 | 1 | 2 | 19 | 0.167 | 0.227 |
| 5 | laws outside the class | p17_bump_1 | 35 | 3 | 22 | 1 | 2 | 2 | 1 | 2 | 1 | 0.243 | 0.243 |
| 5 | laws outside the class | p17_bump_2 | 35 | 0 | 25 | 0 | 0 | 6 | 0 | 0 | 0 | 0.242 | 0.242 |
| 5 | laws outside the class | p17_bump_3 | 35 | 34 | 29 | 8 | 28 | 23 | 8 | 23 | 11 | 0.113 | 0.113 |
| 5 | laws outside the class | p17_bump_4 | 35 | 31 | 20 | 8 | 17 | 14 | 8 | 13 | 18 | 0.152 | 0.177 |
| 5 | laws outside the class | p17_bump_5 | 35 | 35 | 27 | 7 | 27 | 22 | 6 | 22 | 13 | 0.116 | 0.117 |
| 5 | laws outside the class | p17_bump_6 | 35 | 35 | 34 | 0 | 34 | 29 | 0 | 29 | 6 | 0.128 | 0.128 |
| 5 | laws outside the class | p17_bump_7 | 35 | 0 | 31 | 0 | 0 | 21 | 0 | 0 | 0 | 0.286 | 0.285 |
| 5 | laws outside the class | p17_bump_8 | 35 | 8 | 28 | 0 | 8 | 8 | 0 | 5 | 3 | 0.213 | 0.215 |

## 2. The headline comparisons by law

Each cell is numerator/denominator for the law.

- Evaluation 1, formula closer than the sieve, all one-regressor runs. log: 74/80; power: 71/80; kink: 58/80; saturation: 60/80; log1p: 9/20; inverse: 20/20; expsat: 17/20; shiftpower: 17/20; r02: 22/24; r01: 8/24; r04: 12/24; r03: 11/24; r05: 16/24; r06: 24/24; r08: 9/24; r07: 13/24; r09: 20/24; r10: 10/24; r12: 24/24; r11: 10/24.
- Evaluation 1, formula closer than the sieve, textbook laws. log: 74/80; power: 71/80; kink: 58/80; saturation: 60/80.
- Evaluation 1, formula closer than the sieve, held-out laws. log1p: 9/20; inverse: 20/20; expsat: 17/20; shiftpower: 17/20.
- Evaluation 1, formula closer than the sieve, random laws of the grammar (12). r02: 22/24; r01: 8/24; r04: 12/24; r03: 11/24; r05: 16/24; r06: 24/24; r08: 9/24; r07: 13/24; r09: 20/24; r10: 10/24; r12: 24/24; r11: 10/24.
- Evaluation 1, form recovered. log: 79/80; power: 65/80; kink: 22/80; saturation: 32/80; log1p: 1/20; inverse: 20/20; expsat: 0/20; shiftpower: 18/20; r02: 12/24; r01: 0/24; r04: 2/24; r03: 0/24; r05: 0/24; r06: 0/24; r08: 1/24; r07: 0/24; r09: 0/24; r10: 0/24; r12: 1/24; r11: 0/24.
- Evaluation 1, report positive: within 0.1. log: 59/59; power: 57/58; kink: 23/46; saturation: 18/21; log1p: 10/10; inverse: 19/19; expsat: 3/3; shiftpower: 18/18; r02: 14/20; r01: 0/4; r04: 10/20; r03: 0/0; r05: 7/12; r06: 16/16; r08: 0/5; r07: 0/2; r09: 12/13; r10: 0/2; r12: 20/21; r11: 6/22.
- Evaluation 1, report positive: within 0.2. log: 59/59; power: 58/58; kink: 42/46; saturation: 20/21; log1p: 10/10; inverse: 19/19; expsat: 3/3; shiftpower: 18/18; r02: 20/20; r01: 4/4; r04: 18/20; r03: 0/0; r05: 10/12; r06: 16/16; r08: 0/5; r07: 1/2; r09: 13/13; r10: 0/2; r12: 21/21; r11: 20/22.
- Evaluation 2, formula closer than the sieve, laws outside the class, n = 2,000. arctan: 29/40; wave: 26/40; cosroot: 16/40; localwave: 36/40; threeknots: 17/40; smooth_025a: 37/40; smooth_025b: 22/40; smooth_050a: 18/40; smooth_050b: 25/40; smooth_100a: 11/40; smooth_100b: 17/40.
- Evaluation 2, formula closer than the penalized sieve, same runs. arctan: 6/40; wave: 17/40; cosroot: 26/40; localwave: 27/40; threeknots: 30/40; smooth_025a: 40/40; smooth_025b: 36/40; smooth_050a: 30/40; smooth_050b: 27/40; smooth_100a: 11/40; smooth_100b: 14/40.
- Evaluation 2, report positive: within 0.1. arctan: 4/11; wave: 0/16; cosroot: 0/8; localwave: 0/26; threeknots: 0/17; smooth_025a: 28/28; smooth_025b: 20/20; smooth_050a: 22/24; smooth_050b: 8/25; smooth_100a: 0/11; smooth_100b: 0/14.
- Evaluation 2, report positive: within 0.2. arctan: 11/11; wave: 1/16; cosroot: 1/8; localwave: 26/26; threeknots: 9/17; smooth_025a: 28/28; smooth_025b: 20/20; smooth_050a: 24/24; smooth_050b: 25/25; smooth_100a: 3/11; smooth_100b: 13/14.
- Evaluation 3, report positive: within 0.2, laws outside the class. atanlog: 16/17; fastwave: 31/31; ratiowave: 0/0; twokinks: 0/0; wave_025a: 26/26; wave_025b: 28/28; wave_050a: 24/24; wave_050b: 29/29; wave_100a: 1/7; wave_100b: 0/24; wave_150a: 0/9; wave_150b: 0/6.
- Evaluation 3, amended positive: within 0.2. atanlog: 10/10; fastwave: 15/15; ratiowave: 0/0; twokinks: 0/0; wave_025a: 24/24; wave_025b: 16/16; wave_050a: 20/20; wave_050b: 13/13; wave_100a: 0/2; wave_100b: 0/0; wave_150a: 0/1; wave_150b: 0/0.
- Evaluation 3, amended positive: within 0.2, mean over laws (P2 of Phase 17). atanlog: 10/10; fastwave: 15/15; ratiowave: 0/0; twokinks: 0/0; wave_025a: 24/24; wave_025b: 16/16; wave_050a: 20/20; wave_050b: 13/13; wave_100a: 0/2; wave_100b: 0/0; wave_150a: 0/1; wave_150b: 0/0.
- Evaluation 3, amended positive verdict given. atanlog: 10/32; fastwave: 15/32; ratiowave: 0/32; twokinks: 0/32; wave_025a: 24/32; wave_025b: 16/32; wave_050a: 20/32; wave_050b: 13/32; wave_100a: 2/32; wave_100b: 0/32; wave_150a: 1/32; wave_150b: 0/32.
- Evaluation 3, right positive verdicts of the report that the check keeps. atanlog: 10/16; fastwave: 15/31; ratiowave: 0/0; twokinks: 0/0; wave_025a: 24/26; wave_025b: 16/28; wave_050a: 20/24; wave_050b: 13/29; wave_100a: 0/1; wave_100b: 0/0; wave_150a: 0/0; wave_150b: 0/0.
- Evaluation 3, formula closer than the sieve. atanlog: 17/32; fastwave: 32/32; ratiowave: 18/32; twokinks: 2/32; wave_025a: 15/32; wave_025b: 14/32; wave_050a: 5/32; wave_050b: 29/32; wave_100a: 12/32; wave_100b: 13/32; wave_150a: 11/32; wave_150b: 13/32.
- Evaluation 4, report positive: within 0.2, laws outside the class. atanlog: 7/9; fastwave: 13/14; ratiowave: 0/2; twokinks: 0/2; wave_025a: 12/12; wave_025b: 13/13; wave_050a: 11/11; wave_050b: 11/11; wave_100a: 0/2; wave_100b: 1/9; wave_150a: 2/5; wave_150b: 0/6.
- Evaluation 4, amended positive: within 0.2. atanlog: 4/4; fastwave: 7/8; ratiowave: 0/0; twokinks: 0/1; wave_025a: 12/12; wave_025b: 11/11; wave_050a: 10/10; wave_050b: 5/5; wave_100a: 0/0; wave_100b: 0/0; wave_150a: 1/2; wave_150b: 0/0.
- Evaluation 4, amended positive: within 0.2, mean over laws (P2 of Phase 17). atanlog: 4/4; fastwave: 7/8; ratiowave: 0/0; twokinks: 0/1; wave_025a: 12/12; wave_025b: 11/11; wave_050a: 10/10; wave_050b: 5/5; wave_100a: 0/0; wave_100b: 0/0; wave_150a: 1/2; wave_150b: 0/0.
- Evaluation 4, amended positive verdict given. atanlog: 4/24; fastwave: 8/24; ratiowave: 0/24; twokinks: 1/24; wave_025a: 12/24; wave_025b: 11/24; wave_050a: 10/24; wave_050b: 5/24; wave_100a: 0/24; wave_100b: 0/24; wave_150a: 2/24; wave_150b: 0/24.
- Evaluation 4, right positive verdicts of the report that the check keeps. atanlog: 4/7; fastwave: 7/13; ratiowave: 0/0; twokinks: 0/0; wave_025a: 12/12; wave_025b: 11/13; wave_050a: 10/11; wave_050b: 5/11; wave_100a: 0/0; wave_100b: 0/1; wave_150a: 1/2; wave_150b: 0/0.
- Evaluation 4, formula closer than the sieve. atanlog: 4/24; fastwave: 24/24; ratiowave: 14/24; twokinks: 7/24; wave_025a: 11/24; wave_025b: 12/24; wave_050a: 11/24; wave_050b: 21/24; wave_100a: 7/24; wave_100b: 13/24; wave_150a: 6/24; wave_150b: 7/24.
- Evaluation 5, report positive: within 0.2, laws outside the class. p17_wave_025a: 29/29; p17_wave_025b: 29/29; p17_wave_050a: 31/31; p17_wave_050b: 34/34; p17_wave_100a: 5/10; p17_wave_100b: 2/13; p17_wave_150a: 1/11; p17_wave_150b: 19/23; p17_step_1: 7/18; p17_step_2: 0/17; p17_step_3: 0/6; p17_step_4: 35/35; p17_step_5: 1/6; p17_step_6: 2/10; p17_step_7: 24/24; p17_step_8: 2/2; p17_level_1: 20/22; p17_level_2: 19/20; p17_level_3: 1/11; p17_level_4: 22/26; p17_level_5: 1/4; p17_level_6: 2/11; p17_level_7: 2/8; p17_level_8: 16/21; p17_bump_1: 2/22; p17_bump_2: 0/25; p17_bump_3: 28/29; p17_bump_4: 17/20; p17_bump_5: 27/27; p17_bump_6: 34/34; p17_bump_7: 0/31; p17_bump_8: 8/28.
- Evaluation 5, amended positive: within 0.2. p17_wave_025a: 14/14; p17_wave_025b: 25/25; p17_wave_050a: 21/21; p17_wave_050b: 24/24; p17_wave_100a: 1/3; p17_wave_100b: 0/1; p17_wave_150a: 0/0; p17_wave_150b: 12/12; p17_step_1: 5/6; p17_step_2: 0/1; p17_step_3: 0/1; p17_step_4: 25/25; p17_step_5: 0/0; p17_step_6: 0/0; p17_step_7: 24/24; p17_step_8: 1/1; p17_level_1: 20/22; p17_level_2: 11/11; p17_level_3: 1/2; p17_level_4: 18/20; p17_level_5: 1/1; p17_level_6: 1/2; p17_level_7: 1/4; p17_level_8: 2/2; p17_bump_1: 2/2; p17_bump_2: 0/6; p17_bump_3: 23/23; p17_bump_4: 13/14; p17_bump_5: 22/22; p17_bump_6: 29/29; p17_bump_7: 0/21; p17_bump_8: 5/8.
- Evaluation 5, amended positive: within 0.2, mean over laws (P2 of Phase 17). p17_wave_025a: 14/14; p17_wave_025b: 25/25; p17_wave_050a: 21/21; p17_wave_050b: 24/24; p17_wave_100a: 1/3; p17_wave_100b: 0/1; p17_wave_150a: 0/0; p17_wave_150b: 12/12; p17_step_1: 5/6; p17_step_2: 0/1; p17_step_3: 0/1; p17_step_4: 25/25; p17_step_5: 0/0; p17_step_6: 0/0; p17_step_7: 24/24; p17_step_8: 1/1; p17_level_1: 20/22; p17_level_2: 11/11; p17_level_3: 1/2; p17_level_4: 18/20; p17_level_5: 1/1; p17_level_6: 1/2; p17_level_7: 1/4; p17_level_8: 2/2; p17_bump_1: 2/2; p17_bump_2: 0/6; p17_bump_3: 23/23; p17_bump_4: 13/14; p17_bump_5: 22/22; p17_bump_6: 29/29; p17_bump_7: 0/21; p17_bump_8: 5/8.
- Evaluation 5, amended positive verdict given. p17_wave_025a: 14/35; p17_wave_025b: 25/35; p17_wave_050a: 21/35; p17_wave_050b: 24/35; p17_wave_100a: 3/35; p17_wave_100b: 1/35; p17_wave_150a: 0/35; p17_wave_150b: 12/35; p17_step_1: 6/35; p17_step_2: 1/35; p17_step_3: 1/35; p17_step_4: 25/35; p17_step_5: 0/35; p17_step_6: 0/35; p17_step_7: 24/35; p17_step_8: 1/35; p17_level_1: 22/35; p17_level_2: 11/35; p17_level_3: 2/35; p17_level_4: 20/35; p17_level_5: 1/35; p17_level_6: 2/35; p17_level_7: 4/35; p17_level_8: 2/35; p17_bump_1: 2/35; p17_bump_2: 6/35; p17_bump_3: 23/35; p17_bump_4: 14/35; p17_bump_5: 22/35; p17_bump_6: 29/35; p17_bump_7: 21/35; p17_bump_8: 8/35.
- Evaluation 5, right positive verdicts of the report that the check keeps. p17_wave_025a: 14/29; p17_wave_025b: 25/29; p17_wave_050a: 21/31; p17_wave_050b: 24/34; p17_wave_100a: 1/5; p17_wave_100b: 0/2; p17_wave_150a: 0/1; p17_wave_150b: 12/19; p17_step_1: 5/7; p17_step_2: 0/0; p17_step_3: 0/0; p17_step_4: 25/35; p17_step_5: 0/1; p17_step_6: 0/2; p17_step_7: 24/24; p17_step_8: 1/2; p17_level_1: 20/20; p17_level_2: 11/19; p17_level_3: 1/1; p17_level_4: 18/22; p17_level_5: 1/1; p17_level_6: 1/2; p17_level_7: 1/2; p17_level_8: 2/16; p17_bump_1: 2/2; p17_bump_2: 0/0; p17_bump_3: 23/28; p17_bump_4: 13/17; p17_bump_5: 22/27; p17_bump_6: 29/34; p17_bump_7: 0/0; p17_bump_8: 5/8.
- Evaluation 5, formula closer than the penalized sieve, n = 2,000. p17_wave_025a: 18/30; p17_wave_025b: 24/30; p17_wave_050a: 25/30; p17_wave_050b: 29/30; p17_wave_100a: 12/30; p17_wave_100b: 15/30; p17_wave_150a: 1/30; p17_wave_150b: 13/30; p17_step_1: 14/30; p17_step_2: 8/30; p17_step_3: 6/30; p17_step_4: 19/30; p17_step_5: 3/30; p17_step_6: 8/30; p17_step_7: 11/30; p17_step_8: 18/30; p17_level_1: 27/30; p17_level_2: 21/30; p17_level_3: 11/30; p17_level_4: 22/30; p17_level_5: 15/30; p17_level_6: 12/30; p17_level_7: 12/30; p17_level_8: 18/30; p17_bump_1: 10/30; p17_bump_2: 1/30; p17_bump_3: 12/30; p17_bump_4: 10/30; p17_bump_5: 13/30; p17_bump_6: 20/30; p17_bump_7: 3/30; p17_bump_8: 11/30.
- Evaluation 5, formula closer than the control-function spline, n = 2,000. p17_wave_025a: 10/30; p17_wave_025b: 10/30; p17_wave_050a: 10/30; p17_wave_050b: 11/30; p17_wave_100a: 4/30; p17_wave_100b: 3/30; p17_wave_150a: 1/30; p17_wave_150b: 1/30; p17_step_1: 6/30; p17_step_2: 5/30; p17_step_3: 5/30; p17_step_4: 10/30; p17_step_5: 2/30; p17_step_6: 2/30; p17_step_7: 9/30; p17_step_8: 8/30; p17_level_1: 12/30; p17_level_2: 6/30; p17_level_3: 0/30; p17_level_4: 6/30; p17_level_5: 7/30; p17_level_6: 2/30; p17_level_7: 3/30; p17_level_8: 7/30; p17_bump_1: 7/30; p17_bump_2: 3/30; p17_bump_3: 8/30; p17_bump_4: 6/30; p17_bump_5: 9/30; p17_bump_6: 8/30; p17_bump_7: 2/30; p17_bump_8: 2/30.
- Evaluation 5, formula closer than the cross-validated sieve, n = 2,000. p17_wave_025a: 23/30; p17_wave_025b: 13/30; p17_wave_050a: 14/30; p17_wave_050b: 22/30; p17_wave_100a: 9/30; p17_wave_100b: 17/30; p17_wave_150a: 11/30; p17_wave_150b: 16/30; p17_step_1: 16/30; p17_step_2: 9/30; p17_step_3: 19/30; p17_step_4: 17/30; p17_step_5: 11/30; p17_step_6: 14/30; p17_step_7: 17/30; p17_step_8: 20/30; p17_level_1: 16/30; p17_level_2: 13/30; p17_level_3: 4/30; p17_level_4: 16/30; p17_level_5: 13/30; p17_level_6: 5/30; p17_level_7: 9/30; p17_level_8: 12/30; p17_bump_1: 11/30; p17_bump_2: 12/30; p17_bump_3: 12/30; p17_bump_4: 18/30; p17_bump_5: 10/30; p17_bump_6: 27/30; p17_bump_7: 24/30; p17_bump_8: 13/30.
- Evaluation 5, formula closer than the kernel IV, n = 2,000. p17_wave_025a: 29/30; p17_wave_025b: 30/30; p17_wave_050a: 30/30; p17_wave_050b: 30/30; p17_wave_100a: 16/30; p17_wave_100b: 25/30; p17_wave_150a: 15/30; p17_wave_150b: 18/30; p17_step_1: 26/30; p17_step_2: 22/30; p17_step_3: 19/30; p17_step_4: 30/30; p17_step_5: 10/30; p17_step_6: 11/30; p17_step_7: 30/30; p17_step_8: 18/30; p17_level_1: 30/30; p17_level_2: 30/30; p17_level_3: 25/30; p17_level_4: 28/30; p17_level_5: 24/30; p17_level_6: 20/30; p17_level_7: 18/30; p17_level_8: 30/30; p17_bump_1: 26/30; p17_bump_2: 30/30; p17_bump_3: 29/30; p17_bump_4: 28/30; p17_bump_5: 30/30; p17_bump_6: 30/30; p17_bump_7: 30/30; p17_bump_8: 30/30.
- Evaluation 5, formula closer than the penalized sieve, n = 8,000. p17_wave_025a: 3/5; p17_wave_025b: 3/5; p17_wave_050a: 3/5; p17_wave_050b: 4/5; p17_wave_100a: 2/5; p17_wave_100b: 1/5; p17_wave_150a: 0/5; p17_wave_150b: 0/5; p17_step_1: 1/5; p17_step_2: 2/5; p17_step_3: 1/5; p17_step_4: 3/5; p17_step_5: 1/5; p17_step_6: 0/5; p17_step_7: 4/5; p17_step_8: 3/5; p17_level_1: 4/5; p17_level_2: 2/5; p17_level_3: 0/5; p17_level_4: 2/5; p17_level_5: 0/5; p17_level_6: 1/5; p17_level_7: 1/5; p17_level_8: 1/5; p17_bump_1: 2/5; p17_bump_2: 0/5; p17_bump_3: 2/5; p17_bump_4: 3/5; p17_bump_5: 3/5; p17_bump_6: 1/5; p17_bump_7: 0/5; p17_bump_8: 0/5.
- Evaluation 5, formula closer than the control-function spline, n = 8,000. p17_wave_025a: 0/5; p17_wave_025b: 0/5; p17_wave_050a: 0/5; p17_wave_050b: 0/5; p17_wave_100a: 0/5; p17_wave_100b: 0/5; p17_wave_150a: 0/5; p17_wave_150b: 0/5; p17_step_1: 0/5; p17_step_2: 0/5; p17_step_3: 0/5; p17_step_4: 0/5; p17_step_5: 0/5; p17_step_6: 0/5; p17_step_7: 1/5; p17_step_8: 0/5; p17_level_1: 0/5; p17_level_2: 0/5; p17_level_3: 0/5; p17_level_4: 0/5; p17_level_5: 0/5; p17_level_6: 0/5; p17_level_7: 1/5; p17_level_8: 0/5; p17_bump_1: 0/5; p17_bump_2: 0/5; p17_bump_3: 0/5; p17_bump_4: 0/5; p17_bump_5: 0/5; p17_bump_6: 0/5; p17_bump_7: 0/5; p17_bump_8: 0/5.
- Evaluation 5, formula closer than the cross-validated sieve, n = 8,000. p17_wave_025a: 0/5; p17_wave_025b: 1/5; p17_wave_050a: 0/5; p17_wave_050b: 2/5; p17_wave_100a: 0/5; p17_wave_100b: 2/5; p17_wave_150a: 0/5; p17_wave_150b: 0/5; p17_step_1: 3/5; p17_step_2: 2/5; p17_step_3: 4/5; p17_step_4: 1/5; p17_step_5: 0/5; p17_step_6: 0/5; p17_step_7: 3/5; p17_step_8: 3/5; p17_level_1: 1/5; p17_level_2: 0/5; p17_level_3: 0/5; p17_level_4: 2/5; p17_level_5: 0/5; p17_level_6: 2/5; p17_level_7: 1/5; p17_level_8: 1/5; p17_bump_1: 2/5; p17_bump_2: 2/5; p17_bump_3: 4/5; p17_bump_4: 2/5; p17_bump_5: 4/5; p17_bump_6: 1/5; p17_bump_7: 0/5; p17_bump_8: 3/5.
- Evaluation 5, formula closer than the kernel IV, n = 8,000. p17_wave_025a: 5/5; p17_wave_025b: 5/5; p17_wave_050a: 5/5; p17_wave_050b: 5/5; p17_wave_100a: 2/5; p17_wave_100b: 3/5; p17_wave_150a: 0/5; p17_wave_150b: 4/5; p17_step_1: 5/5; p17_step_2: 4/5; p17_step_3: 3/5; p17_step_4: 5/5; p17_step_5: 1/5; p17_step_6: 0/5; p17_step_7: 5/5; p17_step_8: 2/5; p17_level_1: 5/5; p17_level_2: 5/5; p17_level_3: 3/5; p17_level_4: 5/5; p17_level_5: 2/5; p17_level_6: 4/5; p17_level_7: 1/5; p17_level_8: 5/5; p17_bump_1: 5/5; p17_bump_2: 5/5; p17_bump_3: 5/5; p17_bump_4: 5/5; p17_bump_5: 5/5; p17_bump_6: 5/5; p17_bump_7: 5/5; p17_bump_8: 3/5.
- Evaluation 5, formula closer than the penalized sieve, n = 2,000, the condition holds. p17_wave_025a: 11/20; p17_wave_025b: 16/20; p17_wave_050a: 17/20; p17_wave_050b: 20/20; p17_wave_100a: 7/20; p17_wave_100b: 9/20; p17_wave_150a: 1/20; p17_wave_150b: 10/20; p17_step_1: 10/20; p17_step_2: 6/20; p17_step_3: 5/20; p17_step_4: 14/20; p17_step_5: 1/20; p17_step_6: 6/20; p17_step_7: 6/20; p17_step_8: 10/20; p17_level_1: 17/20; p17_level_2: 13/20; p17_level_3: 8/20; p17_level_4: 16/20; p17_level_5: 7/20; p17_level_6: 7/20; p17_level_7: 8/20; p17_level_8: 11/20; p17_bump_1: 6/20; p17_bump_2: 0/20; p17_bump_3: 7/20; p17_bump_4: 6/20; p17_bump_5: 9/20; p17_bump_6: 15/20; p17_bump_7: 2/20; p17_bump_8: 10/20.
- Evaluation 5, formula closer than the control-function spline, n = 2,000, the condition holds. p17_wave_025a: 0/20; p17_wave_025b: 0/20; p17_wave_050a: 0/20; p17_wave_050b: 1/20; p17_wave_100a: 0/20; p17_wave_100b: 0/20; p17_wave_150a: 0/20; p17_wave_150b: 0/20; p17_step_1: 0/20; p17_step_2: 0/20; p17_step_3: 0/20; p17_step_4: 0/20; p17_step_5: 0/20; p17_step_6: 0/20; p17_step_7: 0/20; p17_step_8: 1/20; p17_level_1: 2/20; p17_level_2: 0/20; p17_level_3: 0/20; p17_level_4: 0/20; p17_level_5: 0/20; p17_level_6: 0/20; p17_level_7: 0/20; p17_level_8: 0/20; p17_bump_1: 0/20; p17_bump_2: 0/20; p17_bump_3: 1/20; p17_bump_4: 0/20; p17_bump_5: 0/20; p17_bump_6: 0/20; p17_bump_7: 0/20; p17_bump_8: 0/20.
- Evaluation 5, formula closer than the cross-validated sieve, n = 2,000, the condition holds. p17_wave_025a: 16/20; p17_wave_025b: 10/20; p17_wave_050a: 10/20; p17_wave_050b: 14/20; p17_wave_100a: 7/20; p17_wave_100b: 14/20; p17_wave_150a: 5/20; p17_wave_150b: 11/20; p17_step_1: 12/20; p17_step_2: 8/20; p17_step_3: 14/20; p17_step_4: 13/20; p17_step_5: 8/20; p17_step_6: 11/20; p17_step_7: 11/20; p17_step_8: 14/20; p17_level_1: 11/20; p17_level_2: 9/20; p17_level_3: 4/20; p17_level_4: 15/20; p17_level_5: 7/20; p17_level_6: 3/20; p17_level_7: 7/20; p17_level_8: 9/20; p17_bump_1: 8/20; p17_bump_2: 8/20; p17_bump_3: 9/20; p17_bump_4: 12/20; p17_bump_5: 6/20; p17_bump_6: 18/20; p17_bump_7: 17/20; p17_bump_8: 10/20.
- Evaluation 5, formula closer than the kernel IV, n = 2,000, the condition holds. p17_wave_025a: 20/20; p17_wave_025b: 20/20; p17_wave_050a: 20/20; p17_wave_050b: 20/20; p17_wave_100a: 12/20; p17_wave_100b: 17/20; p17_wave_150a: 10/20; p17_wave_150b: 13/20; p17_step_1: 18/20; p17_step_2: 17/20; p17_step_3: 14/20; p17_step_4: 20/20; p17_step_5: 6/20; p17_step_6: 8/20; p17_step_7: 20/20; p17_step_8: 12/20; p17_level_1: 20/20; p17_level_2: 20/20; p17_level_3: 18/20; p17_level_4: 20/20; p17_level_5: 15/20; p17_level_6: 12/20; p17_level_7: 12/20; p17_level_8: 20/20; p17_bump_1: 18/20; p17_bump_2: 20/20; p17_bump_3: 20/20; p17_bump_4: 20/20; p17_bump_5: 20/20; p17_bump_6: 20/20; p17_bump_7: 20/20; p17_bump_8: 20/20.
- Evaluation 5, formula closer than the penalized sieve, n = 2,000, the condition fails. p17_wave_025a: 7/10; p17_wave_025b: 8/10; p17_wave_050a: 8/10; p17_wave_050b: 9/10; p17_wave_100a: 5/10; p17_wave_100b: 6/10; p17_wave_150a: 0/10; p17_wave_150b: 3/10; p17_step_1: 4/10; p17_step_2: 2/10; p17_step_3: 1/10; p17_step_4: 5/10; p17_step_5: 2/10; p17_step_6: 2/10; p17_step_7: 5/10; p17_step_8: 8/10; p17_level_1: 10/10; p17_level_2: 8/10; p17_level_3: 3/10; p17_level_4: 6/10; p17_level_5: 8/10; p17_level_6: 5/10; p17_level_7: 4/10; p17_level_8: 7/10; p17_bump_1: 4/10; p17_bump_2: 1/10; p17_bump_3: 5/10; p17_bump_4: 4/10; p17_bump_5: 4/10; p17_bump_6: 5/10; p17_bump_7: 1/10; p17_bump_8: 1/10.
- Evaluation 5, formula closer than the control-function spline, n = 2,000, the condition fails. p17_wave_025a: 10/10; p17_wave_025b: 10/10; p17_wave_050a: 10/10; p17_wave_050b: 10/10; p17_wave_100a: 4/10; p17_wave_100b: 3/10; p17_wave_150a: 1/10; p17_wave_150b: 1/10; p17_step_1: 6/10; p17_step_2: 5/10; p17_step_3: 5/10; p17_step_4: 10/10; p17_step_5: 2/10; p17_step_6: 2/10; p17_step_7: 9/10; p17_step_8: 7/10; p17_level_1: 10/10; p17_level_2: 6/10; p17_level_3: 0/10; p17_level_4: 6/10; p17_level_5: 7/10; p17_level_6: 2/10; p17_level_7: 3/10; p17_level_8: 7/10; p17_bump_1: 7/10; p17_bump_2: 3/10; p17_bump_3: 7/10; p17_bump_4: 6/10; p17_bump_5: 9/10; p17_bump_6: 8/10; p17_bump_7: 2/10; p17_bump_8: 2/10.
- Evaluation 5, formula closer than the cross-validated sieve, n = 2,000, the condition fails. p17_wave_025a: 7/10; p17_wave_025b: 3/10; p17_wave_050a: 4/10; p17_wave_050b: 8/10; p17_wave_100a: 2/10; p17_wave_100b: 3/10; p17_wave_150a: 6/10; p17_wave_150b: 5/10; p17_step_1: 4/10; p17_step_2: 1/10; p17_step_3: 5/10; p17_step_4: 4/10; p17_step_5: 3/10; p17_step_6: 3/10; p17_step_7: 6/10; p17_step_8: 6/10; p17_level_1: 5/10; p17_level_2: 4/10; p17_level_3: 0/10; p17_level_4: 1/10; p17_level_5: 6/10; p17_level_6: 2/10; p17_level_7: 2/10; p17_level_8: 3/10; p17_bump_1: 3/10; p17_bump_2: 4/10; p17_bump_3: 3/10; p17_bump_4: 6/10; p17_bump_5: 4/10; p17_bump_6: 9/10; p17_bump_7: 7/10; p17_bump_8: 3/10.
- Evaluation 5, formula closer than the kernel IV, n = 2,000, the condition fails. p17_wave_025a: 9/10; p17_wave_025b: 10/10; p17_wave_050a: 10/10; p17_wave_050b: 10/10; p17_wave_100a: 4/10; p17_wave_100b: 8/10; p17_wave_150a: 5/10; p17_wave_150b: 5/10; p17_step_1: 8/10; p17_step_2: 5/10; p17_step_3: 5/10; p17_step_4: 10/10; p17_step_5: 4/10; p17_step_6: 3/10; p17_step_7: 10/10; p17_step_8: 6/10; p17_level_1: 10/10; p17_level_2: 10/10; p17_level_3: 7/10; p17_level_4: 8/10; p17_level_5: 9/10; p17_level_6: 8/10; p17_level_7: 6/10; p17_level_8: 10/10; p17_bump_1: 8/10; p17_bump_2: 10/10; p17_bump_3: 9/10; p17_bump_4: 8/10; p17_bump_5: 10/10; p17_bump_6: 10/10; p17_bump_7: 10/10; p17_bump_8: 10/10.
- Evaluation 1, method closer than templates alone (by more than 1e-9), textbook laws. log: 8/80; power: 9/80; kink: 19/80; saturation: 11/80.
- Evaluation 1, templates alone closer than the method, textbook laws. log: 6/80; power: 5/80; kink: 13/80; saturation: 21/80.
- Evaluation 1, method closer than templates alone (by more than 1e-9), held-out laws. log1p: 4/20; inverse: 20/20; expsat: 7/20; shiftpower: 18/20.
- Evaluation 1, templates alone closer than the method, held-out laws. log1p: 16/20; inverse: 0/20; expsat: 1/20; shiftpower: 1/20.
- Evaluation 1, method closer than templates alone (by more than 1e-9), random laws of the grammar (12). r02: 24/24; r01: 1/24; r04: 2/24; r03: 9/24; r05: 11/24; r06: 24/24; r08: 21/24; r07: 11/24; r09: 24/24; r10: 13/24; r12: 24/24; r11: 14/24.
- Evaluation 1, templates alone closer than the method, random laws of the grammar (12). r02: 0/24; r01: 0/24; r04: 10/24; r03: 1/24; r05: 5/24; r06: 0/24; r08: 0/24; r07: 5/24; r09: 0/24; r10: 4/24; r12: 0/24; r11: 10/24.
- Evaluation 2, method closer than templates alone (by more than 1e-9), laws outside the class, n = 2,000. arctan: 32/40; wave: 25/40; cosroot: 7/40; localwave: 20/40; threeknots: 29/40; smooth_025a: 26/40; smooth_025b: 7/40; smooth_050a: 25/40; smooth_050b: 8/40; smooth_100a: 36/40; smooth_100b: 32/40.
- Evaluation 2, templates alone closer than the method, laws outside the class, n = 2,000. arctan: 0/40; wave: 14/40; cosroot: 10/40; localwave: 19/40; threeknots: 1/40; smooth_025a: 13/40; smooth_025b: 9/40; smooth_050a: 13/40; smooth_050b: 3/40; smooth_100a: 3/40; smooth_100b: 7/40.
- Evaluation 2, method closer than templates alone (by more than 1e-9), laws outside the class, n = 8,000. arctan: 8/8; wave: 3/8; cosroot: 2/8; localwave: 3/8; threeknots: 8/8; smooth_025a: 3/8; smooth_025b: 5/8; smooth_050a: 6/8; smooth_050b: 5/8; smooth_100a: 8/8; smooth_100b: 8/8.
- Evaluation 2, templates alone closer than the method, laws outside the class, n = 8,000. arctan: 0/8; wave: 5/8; cosroot: 0/8; localwave: 5/8; threeknots: 0/8; smooth_025a: 5/8; smooth_025b: 0/8; smooth_050a: 2/8; smooth_050b: 0/8; smooth_100a: 0/8; smooth_100b: 0/8.
- Evaluation 2, method closer than templates alone (by more than 1e-9), new random laws of the grammar (30). q01: 5/6; q02: 1/6; q03: 1/6; q04: 0/6; q05: 0/6; q07: 2/6; q06: 4/6; q08: 0/6; q09: 1/6; q10: 4/6; q11: 0/6; q12: 0/6; q13: 4/6; q14: 3/6; q15: 3/6; q16: 0/6; q17: 6/6; q18: 6/6; q19: 0/6; q20: 3/6; q21: 1/6; q22: 6/6; q23: 0/6; q24: 0/6; q25: 6/6; q26: 0/6; q27: 1/6; q28: 6/6; q29: 0/6; q30: 0/6.
- Evaluation 2, templates alone closer than the method, new random laws of the grammar (30). q01: 0/6; q02: 2/6; q03: 0/6; q04: 0/6; q05: 0/6; q07: 1/6; q06: 2/6; q08: 1/6; q09: 1/6; q10: 0/6; q11: 1/6; q12: 2/6; q13: 1/6; q14: 0/6; q15: 0/6; q16: 3/6; q17: 0/6; q18: 0/6; q19: 1/6; q20: 0/6; q21: 0/6; q22: 0/6; q23: 1/6; q24: 1/6; q25: 0/6; q26: 0/6; q27: 3/6; q28: 0/6; q29: 1/6; q30: 3/6.
- Evaluation 3, method closer than templates alone (by more than 1e-9), textbook laws. log: 1/32; power: 2/32; kink: 2/32; saturation: 0/32.
- Evaluation 3, templates alone closer than the method, textbook laws. log: 0/32; power: 4/32; kink: 13/32; saturation: 0/32.
- Evaluation 3, method closer than templates alone (by more than 1e-9), laws outside the class. atanlog: 32/32; fastwave: 32/32; ratiowave: 0/32; twokinks: 1/32; wave_025a: 24/32; wave_025b: 23/32; wave_050a: 4/32; wave_050b: 8/32; wave_100a: 21/32; wave_100b: 10/32; wave_150a: 30/32; wave_150b: 25/32.
- Evaluation 3, templates alone closer than the method, laws outside the class. atanlog: 0/32; fastwave: 0/32; ratiowave: 2/32; twokinks: 3/32; wave_025a: 3/32; wave_025b: 9/32; wave_050a: 21/32; wave_050b: 8/32; wave_100a: 0/32; wave_100b: 3/32; wave_150a: 0/32; wave_150b: 1/32.
- Evaluation 4, method closer than templates alone (by more than 1e-9), textbook laws. log: 1/24; power: 2/24; kink: 5/24; saturation: 0/24.
- Evaluation 4, templates alone closer than the method, textbook laws. log: 0/24; power: 4/24; kink: 2/24; saturation: 1/24.
- Evaluation 4, method closer than templates alone (by more than 1e-9), laws outside the class. atanlog: 16/24; fastwave: 24/24; ratiowave: 3/24; twokinks: 2/24; wave_025a: 15/24; wave_025b: 12/24; wave_050a: 5/24; wave_050b: 3/24; wave_100a: 16/24; wave_100b: 4/24; wave_150a: 22/24; wave_150b: 17/24.
- Evaluation 4, templates alone closer than the method, laws outside the class. atanlog: 6/24; fastwave: 0/24; ratiowave: 7/24; twokinks: 0/24; wave_025a: 0/24; wave_025b: 12/24; wave_050a: 3/24; wave_050b: 13/24; wave_100a: 4/24; wave_100b: 15/24; wave_150a: 2/24; wave_150b: 0/24.
- Evaluation 5, method closer than templates alone (by more than 1e-9), textbook laws. log: 1/35; power: 3/35; kink: 5/35; saturation: 0/35.
- Evaluation 5, templates alone closer than the method, textbook laws. log: 1/35; power: 1/35; kink: 8/35; saturation: 0/35.
- Evaluation 5, method closer than templates alone (by more than 1e-9), laws outside the class. p17_wave_025a: 14/35; p17_wave_025b: 3/35; p17_wave_050a: 2/35; p17_wave_050b: 15/35; p17_wave_100a: 35/35; p17_wave_100b: 35/35; p17_wave_150a: 33/35; p17_wave_150b: 35/35; p17_step_1: 18/35; p17_step_2: 31/35; p17_step_3: 30/35; p17_step_4: 1/35; p17_step_5: 21/35; p17_step_6: 28/35; p17_step_7: 27/35; p17_step_8: 32/35; p17_level_1: 26/35; p17_level_2: 23/35; p17_level_3: 4/35; p17_level_4: 19/35; p17_level_5: 25/35; p17_level_6: 14/35; p17_level_7: 16/35; p17_level_8: 25/35; p17_bump_1: 3/35; p17_bump_2: 4/35; p17_bump_3: 7/35; p17_bump_4: 22/35; p17_bump_5: 13/35; p17_bump_6: 7/35; p17_bump_7: 25/35; p17_bump_8: 5/35.
- Evaluation 5, templates alone closer than the method, laws outside the class. p17_wave_025a: 11/35; p17_wave_025b: 32/35; p17_wave_050a: 14/35; p17_wave_050b: 20/35; p17_wave_100a: 0/35; p17_wave_100b: 0/35; p17_wave_150a: 1/35; p17_wave_150b: 0/35; p17_step_1: 3/35; p17_step_2: 4/35; p17_step_3: 0/35; p17_step_4: 2/35; p17_step_5: 6/35; p17_step_6: 1/35; p17_step_7: 1/35; p17_step_8: 3/35; p17_level_1: 3/35; p17_level_2: 6/35; p17_level_3: 4/35; p17_level_4: 13/35; p17_level_5: 2/35; p17_level_6: 4/35; p17_level_7: 4/35; p17_level_8: 2/35; p17_bump_1: 0/35; p17_bump_2: 24/35; p17_bump_3: 1/35; p17_bump_4: 7/35; p17_bump_5: 5/35; p17_bump_6: 28/35; p17_bump_7: 10/35; p17_bump_8: 20/35.

## 3. The method against templates alone, by law

| Evaluation | Class | Law | N | Selected from the search | Method closer | Templates closer | Same | Median error: method | templates | Within 0.2: method | templates |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | textbook laws | log | 80 | 65 | 8 | 6 | 66 | 0.016 | 0.015 | 76 | 76 |
| 1 | textbook laws | power | 80 | 40 | 9 | 5 | 66 | 0.019 | 0.019 | 63 | 64 |
| 1 | textbook laws | kink | 80 | 34 | 19 | 13 | 48 | 0.145 | 0.149 | 54 | 52 |
| 1 | textbook laws | saturation | 80 | 39 | 11 | 21 | 48 | 0.069 | 0.066 | 56 | 54 |
| 1 | held-out laws | log1p | 20 | 20 | 4 | 16 | 0 | 0.069 | 0.056 | 20 | 19 |
| 1 | held-out laws | inverse | 20 | 20 | 20 | 0 | 0 | 0.006 | 0.531 | 20 | 0 |
| 1 | held-out laws | expsat | 20 | 8 | 7 | 1 | 12 | 0.130 | 0.132 | 18 | 17 |
| 1 | held-out laws | shiftpower | 20 | 19 | 18 | 1 | 1 | 0.037 | 0.116 | 20 | 20 |
| 1 | random laws of the grammar (12) | r02 | 24 | 24 | 24 | 0 | 0 | 0.058 | 0.191 | 24 | 13 |
| 1 | random laws of the grammar (12) | r01 | 24 | 1 | 1 | 0 | 23 | 0.152 | 0.156 | 23 | 23 |
| 1 | random laws of the grammar (12) | r04 | 24 | 12 | 2 | 10 | 12 | 0.107 | 0.085 | 21 | 24 |
| 1 | random laws of the grammar (12) | r03 | 24 | 10 | 9 | 1 | 14 | 0.497 | 0.594 | 0 | 0 |
| 1 | random laws of the grammar (12) | r05 | 24 | 16 | 11 | 5 | 8 | 0.068 | 0.079 | 22 | 22 |
| 1 | random laws of the grammar (12) | r06 | 24 | 24 | 24 | 0 | 0 | 0.048 | 0.397 | 24 | 0 |
| 1 | random laws of the grammar (12) | r08 | 24 | 21 | 21 | 0 | 3 | 0.249 | 0.338 | 7 | 0 |
| 1 | random laws of the grammar (12) | r07 | 24 | 16 | 11 | 5 | 8 | 0.469 | 0.511 | 4 | 0 |
| 1 | random laws of the grammar (12) | r09 | 24 | 24 | 24 | 0 | 0 | 0.070 | 0.514 | 24 | 0 |
| 1 | random laws of the grammar (12) | r10 | 24 | 17 | 13 | 4 | 7 | 0.375 | 0.389 | 1 | 0 |
| 1 | random laws of the grammar (12) | r12 | 24 | 24 | 24 | 0 | 0 | 0.028 | 0.192 | 24 | 13 |
| 1 | random laws of the grammar (12) | r11 | 24 | 24 | 14 | 10 | 0 | 0.129 | 0.125 | 22 | 24 |
| 2 | laws outside the class, n = 2,000 | arctan | 40 | 33 | 32 | 0 | 8 | 0.150 | 0.333 | 26 | 0 |
| 2 | laws outside the class, n = 2,000 | wave | 40 | 39 | 25 | 14 | 1 | 0.240 | 0.240 | 1 | 0 |
| 2 | laws outside the class, n = 2,000 | cosroot | 40 | 17 | 7 | 10 | 23 | 0.250 | 0.326 | 1 | 0 |
| 2 | laws outside the class, n = 2,000 | localwave | 40 | 39 | 20 | 19 | 1 | 0.181 | 0.183 | 30 | 30 |
| 2 | laws outside the class, n = 2,000 | threeknots | 40 | 33 | 29 | 1 | 10 | 0.253 | 0.755 | 11 | 0 |
| 2 | laws outside the class, n = 2,000 | smooth_025a | 40 | 39 | 26 | 13 | 1 | 0.037 | 0.041 | 40 | 40 |
| 2 | laws outside the class, n = 2,000 | smooth_025b | 40 | 29 | 7 | 9 | 24 | 0.094 | 0.093 | 40 | 40 |
| 2 | laws outside the class, n = 2,000 | smooth_050a | 40 | 38 | 25 | 13 | 2 | 0.078 | 0.079 | 40 | 40 |
| 2 | laws outside the class, n = 2,000 | smooth_050b | 40 | 19 | 8 | 3 | 29 | 0.104 | 0.108 | 39 | 39 |
| 2 | laws outside the class, n = 2,000 | smooth_100a | 40 | 39 | 36 | 3 | 1 | 0.262 | 0.549 | 5 | 0 |
| 2 | laws outside the class, n = 2,000 | smooth_100b | 40 | 39 | 32 | 7 | 1 | 0.176 | 0.294 | 25 | 0 |
| 2 | laws outside the class, n = 8,000 | arctan | 8 | 8 | 8 | 0 | 0 | 0.113 | 0.330 | 8 | 0 |
| 2 | laws outside the class, n = 8,000 | wave | 8 | 8 | 3 | 5 | 0 | 0.238 | 0.238 | 0 | 0 |
| 2 | laws outside the class, n = 8,000 | cosroot | 8 | 2 | 2 | 0 | 6 | 0.231 | 0.234 | 2 | 0 |
| 2 | laws outside the class, n = 8,000 | localwave | 8 | 8 | 3 | 5 | 0 | 0.177 | 0.177 | 8 | 8 |
| 2 | laws outside the class, n = 8,000 | threeknots | 8 | 8 | 8 | 0 | 0 | 0.148 | 0.746 | 6 | 0 |
| 2 | laws outside the class, n = 8,000 | smooth_025a | 8 | 8 | 3 | 5 | 0 | 0.036 | 0.036 | 8 | 8 |
| 2 | laws outside the class, n = 8,000 | smooth_025b | 8 | 6 | 5 | 0 | 3 | 0.067 | 0.071 | 8 | 8 |
| 2 | laws outside the class, n = 8,000 | smooth_050a | 8 | 8 | 6 | 2 | 0 | 0.075 | 0.077 | 8 | 8 |
| 2 | laws outside the class, n = 8,000 | smooth_050b | 8 | 7 | 5 | 0 | 3 | 0.085 | 0.102 | 8 | 8 |
| 2 | laws outside the class, n = 8,000 | smooth_100a | 8 | 8 | 8 | 0 | 0 | 0.192 | 0.546 | 6 | 0 |
| 2 | laws outside the class, n = 8,000 | smooth_100b | 8 | 8 | 8 | 0 | 0 | 0.125 | 0.291 | 8 | 0 |
| 2 | new random laws of the grammar (30) | q01 | 6 | 5 | 5 | 0 | 1 | 0.013 | 0.092 | 6 | 6 |
| 2 | new random laws of the grammar (30) | q02 | 6 | 3 | 1 | 2 | 3 | 0.466 | 0.454 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q03 | 6 | 3 | 1 | 0 | 5 | 0.337 | 0.337 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q04 | 6 | 1 | 0 | 0 | 6 | 0.102 | 0.102 | 4 | 4 |
| 2 | new random laws of the grammar (30) | q05 | 6 | 0 | 0 | 0 | 6 | 0.051 | 0.051 | 6 | 6 |
| 2 | new random laws of the grammar (30) | q07 | 6 | 3 | 2 | 1 | 3 | 0.193 | 0.196 | 4 | 4 |
| 2 | new random laws of the grammar (30) | q06 | 6 | 6 | 4 | 2 | 0 | 0.113 | 0.192 | 5 | 4 |
| 2 | new random laws of the grammar (30) | q08 | 6 | 1 | 0 | 1 | 5 | 0.159 | 0.148 | 4 | 5 |
| 2 | new random laws of the grammar (30) | q09 | 6 | 2 | 1 | 1 | 4 | 0.262 | 0.244 | 1 | 2 |
| 2 | new random laws of the grammar (30) | q10 | 6 | 4 | 4 | 0 | 2 | 0.128 | 0.172 | 5 | 4 |
| 2 | new random laws of the grammar (30) | q11 | 6 | 1 | 0 | 1 | 5 | 0.043 | 0.042 | 6 | 6 |
| 2 | new random laws of the grammar (30) | q12 | 6 | 2 | 0 | 2 | 4 | 0.208 | 0.208 | 2 | 2 |
| 2 | new random laws of the grammar (30) | q13 | 6 | 5 | 4 | 1 | 1 | 0.120 | 0.160 | 6 | 6 |
| 2 | new random laws of the grammar (30) | q14 | 6 | 3 | 3 | 0 | 3 | 0.489 | 0.738 | 2 | 0 |
| 2 | new random laws of the grammar (30) | q15 | 6 | 4 | 3 | 0 | 3 | 0.028 | 0.099 | 6 | 5 |
| 2 | new random laws of the grammar (30) | q16 | 6 | 3 | 0 | 3 | 3 | 0.128 | 0.123 | 4 | 4 |
| 2 | new random laws of the grammar (30) | q17 | 6 | 6 | 6 | 0 | 0 | 0.024 | 0.349 | 6 | 0 |
| 2 | new random laws of the grammar (30) | q18 | 6 | 6 | 6 | 0 | 0 | 0.291 | 0.673 | 1 | 0 |
| 2 | new random laws of the grammar (30) | q19 | 6 | 1 | 0 | 1 | 5 | 0.282 | 0.280 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q20 | 6 | 4 | 3 | 0 | 3 | 0.189 | 0.430 | 3 | 1 |
| 2 | new random laws of the grammar (30) | q21 | 6 | 1 | 1 | 0 | 5 | 0.157 | 0.159 | 6 | 6 |
| 2 | new random laws of the grammar (30) | q22 | 6 | 6 | 6 | 0 | 0 | 0.171 | 0.567 | 5 | 0 |
| 2 | new random laws of the grammar (30) | q23 | 6 | 1 | 0 | 1 | 5 | 0.166 | 0.162 | 5 | 6 |
| 2 | new random laws of the grammar (30) | q24 | 6 | 1 | 0 | 1 | 5 | 0.310 | 0.274 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q25 | 6 | 6 | 6 | 0 | 0 | 0.047 | 0.809 | 6 | 0 |
| 2 | new random laws of the grammar (30) | q26 | 6 | 0 | 0 | 0 | 6 | 0.285 | 0.285 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q27 | 6 | 4 | 1 | 3 | 2 | 0.324 | 0.282 | 1 | 3 |
| 2 | new random laws of the grammar (30) | q28 | 6 | 6 | 6 | 0 | 0 | 0.095 | 0.748 | 6 | 0 |
| 2 | new random laws of the grammar (30) | q29 | 6 | 1 | 0 | 1 | 5 | 0.414 | 0.363 | 0 | 0 |
| 2 | new random laws of the grammar (30) | q30 | 6 | 3 | 0 | 3 | 3 | 0.826 | 0.823 | 0 | 0 |
| 3 | textbook laws | log | 32 | 22 | 1 | 0 | 31 | 0.012 | 0.012 | 32 | 32 |
| 3 | textbook laws | power | 32 | 27 | 2 | 4 | 26 | 0.011 | 0.011 | 32 | 32 |
| 3 | textbook laws | kink | 32 | 16 | 2 | 13 | 17 | 0.162 | 0.073 | 22 | 26 |
| 3 | textbook laws | saturation | 32 | 0 | 0 | 0 | 32 | 0.047 | 0.047 | 32 | 32 |
| 3 | laws outside the class | atanlog | 32 | 32 | 32 | 0 | 0 | 0.152 | 0.374 | 25 | 0 |
| 3 | laws outside the class | fastwave | 32 | 32 | 32 | 0 | 0 | 0.148 | 0.150 | 32 | 32 |
| 3 | laws outside the class | ratiowave | 32 | 5 | 0 | 2 | 30 | 0.378 | 0.376 | 0 | 0 |
| 3 | laws outside the class | twokinks | 32 | 10 | 1 | 3 | 28 | 0.411 | 0.413 | 0 | 0 |
| 3 | laws outside the class | wave_025a | 32 | 29 | 24 | 3 | 5 | 0.080 | 0.132 | 32 | 32 |
| 3 | laws outside the class | wave_025b | 32 | 32 | 23 | 9 | 0 | 0.090 | 0.091 | 32 | 32 |
| 3 | laws outside the class | wave_050a | 32 | 26 | 4 | 21 | 7 | 0.126 | 0.125 | 32 | 32 |
| 3 | laws outside the class | wave_050b | 32 | 16 | 8 | 8 | 16 | 0.142 | 0.143 | 32 | 32 |
| 3 | laws outside the class | wave_100a | 32 | 21 | 21 | 0 | 11 | 0.435 | 0.456 | 2 | 0 |
| 3 | laws outside the class | wave_100b | 32 | 13 | 10 | 3 | 19 | 0.268 | 0.268 | 0 | 0 |
| 3 | laws outside the class | wave_150a | 32 | 30 | 30 | 0 | 2 | 0.432 | 0.591 | 2 | 0 |
| 3 | laws outside the class | wave_150b | 32 | 28 | 25 | 1 | 6 | 0.414 | 0.491 | 0 | 0 |
| 4 | textbook laws | log | 24 | 19 | 1 | 0 | 23 | 0.010 | 0.010 | 24 | 24 |
| 4 | textbook laws | power | 24 | 20 | 2 | 4 | 18 | 0.012 | 0.012 | 21 | 23 |
| 4 | textbook laws | kink | 24 | 7 | 5 | 2 | 17 | 0.219 | 0.147 | 11 | 12 |
| 4 | textbook laws | saturation | 24 | 8 | 0 | 1 | 23 | 0.091 | 0.091 | 20 | 20 |
| 4 | laws outside the class | atanlog | 24 | 22 | 16 | 6 | 2 | 0.292 | 0.357 | 10 | 0 |
| 4 | laws outside the class | fastwave | 24 | 24 | 24 | 0 | 0 | 0.172 | 0.175 | 19 | 13 |
| 4 | laws outside the class | ratiowave | 24 | 13 | 3 | 7 | 14 | 0.440 | 0.433 | 0 | 0 |
| 4 | laws outside the class | twokinks | 24 | 4 | 2 | 0 | 22 | 0.498 | 0.498 | 0 | 0 |
| 4 | laws outside the class | wave_025a | 24 | 21 | 15 | 0 | 9 | 0.090 | 0.124 | 23 | 23 |
| 4 | laws outside the class | wave_025b | 24 | 24 | 12 | 12 | 0 | 0.104 | 0.106 | 24 | 24 |
| 4 | laws outside the class | wave_050a | 24 | 17 | 5 | 3 | 16 | 0.166 | 0.149 | 23 | 23 |
| 4 | laws outside the class | wave_050b | 24 | 17 | 3 | 13 | 8 | 0.163 | 0.158 | 16 | 16 |
| 4 | laws outside the class | wave_100a | 24 | 20 | 16 | 4 | 4 | 0.520 | 0.581 | 1 | 0 |
| 4 | laws outside the class | wave_100b | 24 | 19 | 4 | 15 | 5 | 0.291 | 0.291 | 1 | 0 |
| 4 | laws outside the class | wave_150a | 24 | 24 | 22 | 2 | 0 | 0.481 | 0.591 | 2 | 0 |
| 4 | laws outside the class | wave_150b | 24 | 20 | 17 | 0 | 7 | 0.401 | 0.513 | 0 | 0 |
| 5 | textbook laws | log | 35 | 26 | 1 | 1 | 33 | 0.009 | 0.009 | 35 | 35 |
| 5 | textbook laws | power | 35 | 31 | 3 | 1 | 31 | 0.008 | 0.008 | 35 | 35 |
| 5 | textbook laws | kink | 35 | 13 | 5 | 8 | 22 | 0.045 | 0.045 | 27 | 27 |
| 5 | textbook laws | saturation | 35 | 3 | 0 | 0 | 35 | 0.043 | 0.043 | 31 | 31 |
| 5 | laws outside the class | p17_wave_025a | 35 | 25 | 14 | 11 | 10 | 0.169 | 0.168 | 32 | 33 |
| 5 | laws outside the class | p17_wave_025b | 35 | 35 | 3 | 32 | 0 | 0.072 | 0.070 | 35 | 35 |
| 5 | laws outside the class | p17_wave_050a | 35 | 27 | 2 | 14 | 19 | 0.085 | 0.073 | 35 | 35 |
| 5 | laws outside the class | p17_wave_050b | 35 | 35 | 15 | 20 | 0 | 0.055 | 0.054 | 35 | 35 |
| 5 | laws outside the class | p17_wave_100a | 35 | 35 | 35 | 0 | 0 | 0.215 | 0.356 | 13 | 0 |
| 5 | laws outside the class | p17_wave_100b | 35 | 35 | 35 | 0 | 0 | 0.251 | 0.425 | 5 | 0 |
| 5 | laws outside the class | p17_wave_150a | 35 | 34 | 33 | 1 | 1 | 0.325 | 0.660 | 2 | 0 |
| 5 | laws outside the class | p17_wave_150b | 35 | 35 | 35 | 0 | 0 | 0.154 | 0.306 | 29 | 0 |
| 5 | laws outside the class | p17_step_1 | 35 | 21 | 18 | 3 | 14 | 0.268 | 0.288 | 11 | 0 |
| 5 | laws outside the class | p17_step_2 | 35 | 35 | 31 | 4 | 0 | 0.255 | 0.382 | 0 | 0 |
| 5 | laws outside the class | p17_step_3 | 35 | 30 | 30 | 0 | 5 | 0.476 | 0.754 | 0 | 0 |
| 5 | laws outside the class | p17_step_4 | 35 | 22 | 1 | 2 | 32 | 0.092 | 0.092 | 35 | 35 |
| 5 | laws outside the class | p17_step_5 | 35 | 27 | 21 | 6 | 8 | 0.530 | 0.639 | 4 | 0 |
| 5 | laws outside the class | p17_step_6 | 35 | 29 | 28 | 1 | 6 | 0.374 | 0.778 | 2 | 0 |
| 5 | laws outside the class | p17_step_7 | 35 | 32 | 27 | 1 | 7 | 0.093 | 0.133 | 35 | 35 |
| 5 | laws outside the class | p17_step_8 | 35 | 35 | 32 | 3 | 0 | 0.181 | 0.438 | 25 | 0 |
| 5 | laws outside the class | p17_level_1 | 35 | 29 | 26 | 3 | 6 | 0.084 | 0.188 | 30 | 21 |
| 5 | laws outside the class | p17_level_2 | 35 | 30 | 23 | 6 | 6 | 0.137 | 0.157 | 31 | 22 |
| 5 | laws outside the class | p17_level_3 | 35 | 8 | 4 | 4 | 27 | 0.794 | 0.728 | 1 | 0 |
| 5 | laws outside the class | p17_level_4 | 35 | 32 | 19 | 13 | 3 | 0.143 | 0.140 | 29 | 23 |
| 5 | laws outside the class | p17_level_5 | 35 | 27 | 25 | 2 | 8 | 0.526 | 0.970 | 6 | 0 |
| 5 | laws outside the class | p17_level_6 | 35 | 18 | 14 | 4 | 17 | 0.837 | 0.902 | 2 | 0 |
| 5 | laws outside the class | p17_level_7 | 35 | 20 | 16 | 4 | 15 | 0.771 | 0.991 | 2 | 0 |
| 5 | laws outside the class | p17_level_8 | 35 | 28 | 25 | 2 | 8 | 0.167 | 0.227 | 21 | 9 |
| 5 | laws outside the class | p17_bump_1 | 35 | 11 | 3 | 0 | 32 | 0.243 | 0.243 | 3 | 0 |
| 5 | laws outside the class | p17_bump_2 | 35 | 31 | 4 | 24 | 7 | 0.242 | 0.242 | 0 | 0 |
| 5 | laws outside the class | p17_bump_3 | 35 | 20 | 7 | 1 | 27 | 0.113 | 0.113 | 34 | 35 |
| 5 | laws outside the class | p17_bump_4 | 35 | 34 | 22 | 7 | 6 | 0.152 | 0.177 | 31 | 30 |
| 5 | laws outside the class | p17_bump_5 | 35 | 26 | 13 | 5 | 17 | 0.116 | 0.117 | 35 | 34 |
| 5 | laws outside the class | p17_bump_6 | 35 | 35 | 7 | 28 | 0 | 0.128 | 0.128 | 35 | 35 |
| 5 | laws outside the class | p17_bump_7 | 35 | 35 | 25 | 10 | 0 | 0.286 | 0.285 | 0 | 0 |
| 5 | laws outside the class | p17_bump_8 | 35 | 30 | 5 | 20 | 10 | 0.213 | 0.215 | 8 | 3 |

