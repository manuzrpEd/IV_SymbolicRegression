# Phase 41: the expectations

Written by `experiments/phase41_expect.py` from 9600 replications and 15 units of the application.

- **E1**: met. true form rejected (lack of fit u2 / J): E95 wl 0.037 / 0.025; E95 quad 0.045 / 0.033; BDP wl 0.050 / 0.030; BDP quad 0.070 / 0.035; SHIW wl 0.045 / 0.010; SHIW quad 0.043 / 0.025. In band: 6 and 5 of 6.
- **E2**: NOT met. lack of fit against cv without degrees of freedom: E95 0.302, BDP 0.330; against u2 with degrees of freedom in 1.0000 of all replications.

Median function error / elasticity error, arm ns, in-class cells:

| cell | D | cf | cf_u2 | wl | quad | pl | fp | sw |
|---|---|---|---|---|---|---|---|---|
| E95 wl | 0.154 / 0.047 | 0.162 / 0.045 | 0.240 / 0.088 | 0.118 / 0.031 | 0.160 / 0.048 | 0.120 / 0.032 | 0.177 / 0.056 | 0.175 / 0.056 |
| E95 quad | 0.156 / 0.045 | 0.207 / 0.063 | 0.244 / 0.097 | 0.186 / 0.057 | 0.160 / 0.048 | 0.190 / 0.058 | 0.160 / 0.048 | 0.152 / 0.047 |
| E95 lib | 0.151 / 0.046 | 0.184 / 0.056 | 0.238 / 0.091 | 0.156 / 0.049 | 0.163 / 0.048 | 0.158 / 0.050 | 0.161 / 0.047 | 0.156 / 0.048 |
| BDP wl | 0.104 / 0.037 | 0.097 / 0.033 | 0.164 / 0.072 | 0.075 / 0.022 | 0.107 / 0.038 | 0.076 / 0.022 | 0.111 / 0.039 | 0.112 / 0.040 |
| BDP quad | 0.105 / 0.037 | 0.104 / 0.035 | 0.168 / 0.077 | 0.080 / 0.027 | 0.108 / 0.040 | 0.081 / 0.027 | 0.121 / 0.047 | 0.120 / 0.046 |
| BDP lib | 0.106 / 0.037 | 0.117 / 0.043 | 0.163 / 0.077 | 0.099 / 0.036 | 0.112 / 0.040 | 0.100 / 0.037 | 0.116 / 0.042 | 0.116 / 0.042 |
| SHIW wl | 0.137 / 0.141 | 0.139 / 0.144 | 0.152 / 0.171 | 0.117 / 0.130 | 0.131 / 0.136 | 0.121 / 0.132 | 0.134 / 0.146 | 0.143 / 0.145 |
| SHIW quad | 0.134 / 0.107 | 0.147 / 0.131 | 0.147 / 0.158 | 0.194 / 0.176 | 0.126 / 0.104 | 0.142 / 0.127 | 0.133 / 0.113 | 0.127 / 0.100 |
| SHIW lib | 0.141 / 0.142 | 0.151 / 0.135 | 0.147 / 0.159 | 0.157 / 0.154 | 0.133 / 0.125 | 0.151 / 0.137 | 0.159 / 0.139 | 0.133 / 0.114 |

- **E3**: met. D below cf_u2 in 18 of 18 comparisons.
- **E4a**: met. within 1.3 times cf in 9 of 9 cells.
- **E4b**: met. smaller than cf in 3 of 3 SHIW cells.
- **E4c (a predicted loss)**: NOT met. larger than cf on E95 wl: False, BDP wl: True.
- **E5a**: met. ratio to the fixed Working-Leser where it is true: E95 1.30, BDP 1.39, SHIW 1.18.
- **E5b**: met. smaller than Working-Leser on SHIW quad: True, SHIW lib: True.
- **E6**: met. D closer than pl in 1682 of 3549 (47.4%) of the replications in which they differ.
- **E7**: met. coverage of I, elasticity at the median: wl 346 of 360 (96.1%); quad 331 of 360 (91.9%); lib 349 of 360 (96.9%). Per cell: E95 wl 115 of 120 (95.8%); E95 quad 110 of 120 (91.7%); E95 lib 119 of 120 (99.2%); BDP wl 116 of 120 (96.7%); BDP quad 112 of 120 (93.3%); BDP lib 119 of 120 (99.2%); SHIW wl 115 of 120 (95.8%); SHIW quad 109 of 120 (90.8%); SHIW lib 111 of 120 (92.5%) (at least 85% in 9 of 9).
- **E8**: NOT met. gate held 1013 of 1080 (93.8%); I 1026 of 1080 (95.0%); the bootstrap of the earlier procedure 1018 of 1080 (94.3%).

Median length of the intervals of the elasticity at the median, arm ns:

| cell | I | cf_u2 | wl (pairs) | gate held | earlier bootstrap |
|---|---:|---:|---:|---:|---:|
| E95 wl | 0.204 | 0.392 | 0.177 | 0.206 | 0.208 |
| E95 quad | 0.212 | 0.436 | 0.179 | 0.204 | 0.216 |
| E95 lib | 0.203 | 0.387 | 0.178 | 0.205 | 0.211 |
| BDP wl | 0.154 | 0.305 | 0.137 | 0.149 | 0.150 |
| BDP quad | 0.152 | 0.296 | 0.139 | 0.148 | 0.149 |
| BDP lib | 0.151 | 0.309 | 0.135 | 0.147 | 0.153 |
| SHIW wl | 0.457 | 0.530 | 0.424 | 0.437 | 0.439 |
| SHIW quad | 0.451 | 0.706 | 0.399 | 0.408 | 0.426 |
| SHIW lib | 0.471 | 0.656 | 0.407 | 0.440 | 0.456 |

- **E9a**: met. I shorter than the interval of cf_u2 in 9 of 9 cells.
- **E9b**: met. I at least as long as the pairs interval of Working-Leser in 3 of 3 cells where it is true.
- **E10**: met. SHIW quad: Working-Leser 97 of 120 (80.6%), I 108 of 120 (90.0%); SHIW lib: Working-Leser 99 of 120 (82.5%), I 110 of 120 (91.7%) (averaged over the three quartile points).
- **E11**: met. covariate cells, coverage of I: wl 345 of 360 (95.8%); quad 346 of 360 (96.1%).
- **E12**: NOT met. ratio of D to cf: E95 spline 0.92, E95 kink 0.94, BDP spline 1.05, BDP kink 0.86, SHIW spline 0.93, SHIW kink 0.99; coverage of I: spline 207 of 360 (57.5%); kink 300 of 360 (83.5%); an average reported in: E95 spline 0.94, E95 kink 0.95, BDP spline 0.86, BDP kink 0.96, SHIW spline 0.99, SHIW kink 0.93.
- **E13**: NOT met. the check rejects: E95 wl 0.022, E95 quad 0.033, E95 spline 0.035, E95 lib 0.033, E95 kink 0.050, BDP wl 0.033, BDP quad 0.037, BDP spline 0.030, BDP lib 0.035, BDP kink 0.013, SHIW wl 0.013, SHIW quad 0.025, SHIW spline 0.007, SHIW lib 0.010, SHIW kink 0.018; in band in 10 of 15. Cells hetero (no expectation): E95 0.030, BDP 0.037, SHIW 0.013.
- **E14**: met. median ratio of the error with searches to without, in-class: 1.000 (360 replications). Off the class (no expectation): E95 spline 1.00, E95 kink 0.99, BDP spline 0.94, BDP kink 0.94, SHIW spline 1.00, SHIW kink 0.99.

## The application again

| sample | units | covariate | verdict of the earlier rule | D reports | elasticity of D at the median | I | Working-Leser [pairs] | cf_u2 [interval] |
|---|---|---|---|---|---:|---|---|---|
| BDP | file | False | formula | True | 0.635 | [0.569, 0.795] | 0.635 [0.585, 0.693] | 0.544 [0.298, 0.991] |
| BDP | file10 | False | formula | True | 0.651 | [0.586, 0.814] | 0.635 [0.567, 0.708] | 0.544 [0.219, 0.911] |
| BDP | mean | False | formula | True | 0.661 | [0.582, 0.767] | 0.635 [0.569, 0.704] | 0.544 [0.183, 0.940] |
| BDP | median | False | formula | True | 0.662 | [0.586, 0.771] | 0.635 [0.574, 0.685] | 0.544 [0.113, 0.876] |
| BDP | median | True | formula | True | 0.622 | [0.552, 0.804] | 0.617 [0.548, 0.686] | 0.512 [0.094, 0.827] |
| E95 | file | False | spline | True | 0.699 | [0.559, 0.742] | 0.684 [0.586, 0.764] | 0.508 [0.127, 0.901] |
| E95 | file10 | False | formula | True | 0.675 | [0.572, 0.760] | 0.684 [0.603, 0.795] | 0.508 [0.180, 0.998] |
| E95 | mean | False | formula | True | 0.645 | [0.560, 0.749] | 0.684 [0.613, 0.781] | 0.508 [0.189, 0.972] |
| E95 | median | False | formula | True | 0.683 | [0.558, 0.787] | 0.684 [0.599, 0.801] | 0.508 [0.204, 0.822] |
| E95 | median | True | formula | True | 0.573 | [0.062, 0.735] | 0.614 [0.532, 0.680] | 0.647 [-0.356, 1.539] |
| SHIW | file | False | formula | True | 0.149 | [0.020, 0.333] | 0.202 [0.102, 0.364] | 0.094 [-0.237, 0.386] |
| SHIW | file10 | False | formula | True | 0.140 | [-0.001, 0.346] | 0.202 [0.109, 0.383] | 0.094 [-0.268, 0.414] |
| SHIW | mean | False | formula | True | 0.115 | [-0.012, 0.304] | 0.202 [0.103, 0.371] | 0.094 [-0.222, 0.327] |
| SHIW | median | False | formula | True | 0.110 | [-0.041, 0.277] | 0.202 [0.044, 0.335] | 0.094 [-0.165, 0.367] |
| SHIW | median | True | formula | True | 0.228 | [0.082, 0.381] | 0.281 [0.175, 0.418] | 0.225 [-0.044, 0.622] |

- **A1**: NOT met. mean units agree with median units: True; file units differ on some sample (predicted): False. Moves of the elasticity: E95 mean -0.038, file +0.015, file10 -0.008; BDP mean -0.000, file -0.026, file10 -0.011; SHIW mean +0.006, file +0.040, file10 +0.030.
- **A3**: met. length of I over that of Working-Leser: E95 1.13, BDP 1.65, SHIW 1.09; over that of cf_u2: E95 0.37, BDP 0.24, SHIW 0.60.
- **A4**: met. D reports an average: E95 True (k = 5), BDP True (k = 5), SHIW True (k = 5).
- **A2**: met. with the covariate, inside the interval without it: E95 True (0.573), BDP True (0.622), SHIW True (0.228).
