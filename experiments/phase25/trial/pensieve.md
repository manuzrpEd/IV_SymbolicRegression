# Phase 25 trial: the penalized sieves against the cross-validated sieves — trial seeds, not evidence

Written by `experiments/phase25_pensieve.py`. 216 trial samples (seed indices 1990100+): laws {1: ('power', 'log1p', 'saturation', 'wave_1', 'step_1', 'bump_1'), 2: ('cobb_douglas', 'satpower', 'ces', 'leontief', 'xstep_1', 'wave_1'), 3: ('cobb_douglas', 'satpower', 'ces', 'leontief', 'xstep_1', 'wave_1')}, n in (250, 1000, 4000), 3 samples per law and n in the homoskedastic cell and one in the heteroskedastic cell. Medians over the samples of a line.

## error of the function, d = 1

| n | group | samples | sieve_add | pen_add | pen_p14 | pen_add better than pen_p14 | pen_add better than sieve_add |
|---|---|---|---|---|---|---|---|
| 250 | in | 12 | 0.164 | 0.136 | 0.154 | 6/12 | 8/12 |
| 250 | out | 12 | 0.304 | 0.268 | 0.214 | 1/12 | 8/12 |
| 1,000 | in | 12 | 0.190 | 0.144 | 0.187 | 8/12 | 8/12 |
| 1,000 | out | 12 | 0.275 | 0.245 | 0.168 | 1/12 | 11/12 |
| 4,000 | in | 12 | 0.077 | 0.069 | 0.164 | 11/12 | 7/12 |
| 4,000 | out | 12 | 0.216 | 0.185 | 0.138 | 2/12 | 8/12 |

## error of the function, d = 2

| n | group | samples | sieve_add | sieve_tensor | pen_add | pen_tensor | pen_add better than sieve_tensor | pen_tensor better than sieve_tensor |
|---|---|---|---|---|---|---|---|---|
| 250 | in | 16 | 0.408 | 0.317 | 0.364 | 0.334 | 2/16 | 9/16 |
| 250 | out | 8 | 0.556 | 0.360 | 0.547 | 0.362 | 3/8 | 5/8 |
| 1,000 | in | 16 | 0.302 | 0.232 | 0.308 | 0.233 | 3/16 | 8/16 |
| 1,000 | out | 8 | 0.582 | 0.365 | 0.557 | 0.350 | 2/8 | 4/8 |
| 4,000 | in | 16 | 0.308 | 0.146 | 0.309 | 0.156 | 0/16 | 5/16 |
| 4,000 | out | 8 | 0.516 | 0.313 | 0.508 | 0.329 | 3/8 | 5/8 |

## error of the function, d = 3

| n | group | samples | sieve_add | sieve_tensor | pen_add | pen_tensor | pen_add better than sieve_tensor | pen_tensor better than sieve_tensor |
|---|---|---|---|---|---|---|---|---|
| 250 | in | 16 | 0.434 | 0.341 | 0.352 | 0.306 | 6/16 | 11/16 |
| 250 | out | 8 | 0.518 | 0.480 | 0.524 | 0.451 | 4/8 | 6/8 |
| 1,000 | in | 16 | 0.393 | 0.232 | 0.387 | 0.210 | 2/16 | 8/16 |
| 1,000 | out | 8 | 0.468 | 0.372 | 0.440 | 0.363 | 4/8 | 6/8 |
| 4,000 | in | 16 | 0.340 | 0.151 | 0.340 | 0.185 | 1/16 | 4/16 |
| 4,000 | out | 8 | 0.438 | 0.352 | 0.425 | 0.338 | 4/8 | 5/8 |

## error of the derivatives, d = 1

| n | group | samples | sieve_add | pen_add | pen_p14 | pen_add better than pen_p14 | pen_add better than sieve_add |
|---|---|---|---|---|---|---|---|
| 250 | in | 12 | 0.244 | 0.235 | 0.216 | 7/12 | 8/12 |
| 250 | out | 12 | 0.551 | 0.523 | 0.416 | 2/12 | 6/12 |
| 1,000 | in | 12 | 0.243 | 0.194 | 0.524 | 9/12 | 8/12 |
| 1,000 | out | 12 | 0.538 | 0.510 | 0.343 | 1/12 | 11/12 |
| 4,000 | in | 12 | 0.124 | 0.102 | 0.649 | 11/12 | 8/12 |
| 4,000 | out | 12 | 0.516 | 0.460 | 0.394 | 5/12 | 8/12 |

## error of the derivatives, d = 2

| n | group | samples | sieve_add | sieve_tensor | pen_add | pen_tensor | pen_add better than sieve_tensor | pen_tensor better than sieve_tensor |
|---|---|---|---|---|---|---|---|---|
| 250 | in | 16 | 0.657 | 0.430 | 0.540 | 0.533 | 2/16 | 7/16 |
| 250 | out | 8 | 0.670 | 0.579 | 0.676 | 0.573 | 4/8 | 5/8 |
| 1,000 | in | 16 | 0.494 | 0.374 | 0.504 | 0.386 | 1/16 | 8/16 |
| 1,000 | out | 8 | 0.657 | 0.543 | 0.643 | 0.535 | 1/8 | 2/8 |
| 4,000 | in | 16 | 0.453 | 0.201 | 0.485 | 0.246 | 0/16 | 8/16 |
| 4,000 | out | 8 | 0.561 | 0.444 | 0.561 | 0.504 | 3/8 | 4/8 |

## error of the derivatives, d = 3

| n | group | samples | sieve_add | sieve_tensor | pen_add | pen_tensor | pen_add better than sieve_tensor | pen_tensor better than sieve_tensor |
|---|---|---|---|---|---|---|---|---|
| 250 | in | 16 | 0.656 | 0.613 | 0.627 | 0.549 | 7/16 | 12/16 |
| 250 | out | 8 | 0.834 | 0.797 | 0.818 | 0.787 | 5/8 | 5/8 |
| 1,000 | in | 16 | 0.626 | 0.418 | 0.618 | 0.368 | 1/16 | 10/16 |
| 1,000 | out | 8 | 0.807 | 0.760 | 0.781 | 0.758 | 4/8 | 4/8 |
| 4,000 | in | 16 | 0.584 | 0.319 | 0.612 | 0.347 | 1/16 | 4/16 |
| 4,000 | out | 8 | 0.812 | 0.720 | 0.767 | 0.721 | 4/8 | 5/8 |

Penalty weight at an end of its grid: pen_add 19 of 216 fits, pen_tensor 7 of 144.
