# Phase 39: the units (trial)

Written by `experiments/phase39.py --part trial` from 2 of 2 units of the TRIAL on the development sample: a test of the code. x is total expenditure divided by its median over the sample; the median point is x = 1.

## Whole samples and groups

| sample | share | rows | n | first-stage F | selected formula | constants | p: lack of fit / J | check p | P's J p | verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| GAS | log_q | all | 1203 | 54.3 | 7.17 - log(x0) | 1 | 0.989 / 0.478 | 0.404 | 0.255 | formula |

## The elasticity at the median: the selected formula [delta method] [bootstrap], the spline [u2, centred at the spline with less smoothing], P, and the reported estimate

| sample | share | rows | formula | bootstrap | spline | u2 | P | reported |
|---|---|---|---|---|---|---|---|---|
| GAS | log_q | all | 0.861 [0.860, 0.862] | [0.860, 1.000] | 0.862 | 0.349 [-0.225, 0.910] | 0.861 | 0.861 [0.860, 1.000] |

## The share and the elasticity of the reported estimate at the quartiles of x

| sample | share | rows | verdict | share at 25% | 50% | 75% | elasticity at 25% | 50% | 75% |
|---|---|---|---|---|---|---|---|---|---|
| GAS | log_q | all | formula | 7.208 [7.143, 7.270] | 7.174 [7.143, 7.236] | 7.118 [7.090, 7.199] | 0.861 [0.861, 1.000] | 0.861 [0.860, 1.000] | 0.860 [0.851, 1.000] |

## The textbook forms and the five candidates with the smallest BIC (p values: lack of fit / J; 'passes': neither rejects at 5%)

| sample | share | rows | Working-Leser | passes | quadratic in logs | passes | of the five best, pass |
|---|---|---|---|---|---|---|---|
| GAS | log_q | all | 1.000 / 0.404 | yes | 1.000 / 0.291 | yes | 5 of 5 |

## The splits

| sample | split | half | n | selected formula | verdict | elasticity at the median, reported | Anderson-Rubin on the other half (critical) | H with the candidates of this half: formula | verdict | elasticity [interval] |
|---|---|---|---|---|---|---|---|---|---|---|
| GAS | split1 | a | 501 | 7.17 - log(x0**2) | formula | 0.721 | 9.6 (16.9) | 7.18 | formula | 1.000 [0.861, 1.000] |
| GAS | split1 | b | 702 | 7.18 | formula | 1.000 | 7.1 (15.5) | x0**(-2.8) + 6.17 | formula | 0.610 [0.420, 1.120] |
