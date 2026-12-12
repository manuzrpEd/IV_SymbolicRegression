# Phase 24: a replication of the sixth evaluation with independent draws and twelve seed indices

1152 samples analysed of 1152 in the design. Written by `experiments/phase24.py --part report`; the specification is the docstring of that file, and its expectations are evaluated in `expectations.md`. The laws are those of Phase 18; every sample has its own draws (a seed derived from the seed index, the law and the cell). Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample, the derivative or the central 80% of x is named. The amended verdict is positive when the guarded report is concordant and the control-function deviation is at most 0.1: with the check as coded (the verdict of the procedure) or with the stable check, as named. "Equal" counts errors that differ by less than 1e-9; the sign test leaves them out. No intervals are given.

## 1. Errors of every estimator

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3: three searches + templates (final) | 720 | 0.302 | 0.647 | 0.302 | 0.667 | 0.794 | 1.107 | 0.313 | 0.583 | 55/720 (8%) | 231/720 (32%) | 8.0 | 2.0 |
| outside the class | c1: one search + templates | 720 | 0.323 | 0.692 | 0.322 | 0.715 | 0.831 | 1.082 | 0.322 | 0.603 | 48/720 (7%) | 216/720 (30%) | 8.0 | 2.0 |
| outside the class | b: templates alone | 720 | 0.522 | 0.995 | 0.521 | 1.005 | 0.869 | 1.006 | 0.466 | 0.626 | 34/720 (5%) | 167/720 (23%) | 6.0 | 2.0 |
| outside the class | s3only: three searches, no templates | 720 | 0.301 | 0.631 | 0.300 | 0.656 | 0.787 | 1.119 | 0.303 | 0.595 | 54/720 (8%) | 233/720 (32%) | 8.0 | 3.0 |
| outside the class | sr: PySR's pick, squared error | 720 | 0.503 | 1.145 | 0.503 | 1.175 | 0.745 | 0.981 | 0.438 | 0.928 | 0/720 (0%) | 15/720 (2%) | 4.0 | 1.0 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 720 | 0.295 | 0.589 | 0.295 | 0.598 | 0.683 | 1.119 | 0.281 | 0.571 | 58/720 (8%) | 236/720 (33%) | – | – |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 720 | 0.198 | 0.454 | 0.203 | 0.447 | 0.458 | 0.952 | 0.156 | 0.339 | 151/720 (21%) | 366/720 (51%) | – | – |
| outside the class | h_pen_st: the same with the stable check | 720 | 0.295 | 0.589 | 0.295 | 0.598 | 0.683 | 1.119 | 0.281 | 0.571 | 57/720 (8%) | 236/720 (33%) | – | – |
| outside the class | h_cf_st: the same with the stable check | 720 | 0.198 | 0.454 | 0.203 | 0.447 | 0.460 | 0.952 | 0.156 | 0.339 | 150/720 (21%) | 366/720 (51%) | – | – |
| outside the class | cross-validated sieve | 720 | 0.356 | 0.555 | 0.357 | 0.561 | 0.708 | 0.977 | 0.319 | 0.526 | 55/720 (8%) | 215/720 (30%) | – | – |
| outside the class | penalized sieve | 720 | 0.291 | 0.589 | 0.291 | 0.596 | 0.667 | 1.125 | 0.274 | 0.571 | 45/720 (6%) | 238/720 (33%) | – | – |
| outside the class | kernel IV, tuned | 720 | 0.312 | 0.536 | 0.316 | 0.546 | 0.642 | 0.971 | 0.313 | 0.523 | 78/720 (11%) | 252/720 (35%) | – | – |
| outside the class | RKHS minimax | 720 | 0.311 | 0.624 | 0.319 | 0.693 | 0.665 | 1.047 | 0.269 | 0.501 | 56/720 (8%) | 216/720 (30%) | – | – |
| outside the class | control-function spline (assumes the condition) | 720 | 0.198 | 0.454 | 0.199 | 0.443 | 0.443 | 0.951 | 0.152 | 0.339 | 181/720 (25%) | 367/720 (51%) | – | – |
| inside the class | p3: three searches + templates (final) | 432 | 0.116 | 0.415 | 0.122 | 0.420 | 0.166 | 0.652 | 0.069 | 0.317 | 209/432 (48%) | 288/432 (67%) | 6.5 | 2.0 |
| inside the class | c1: one search + templates | 432 | 0.122 | 0.496 | 0.125 | 0.485 | 0.202 | 0.792 | 0.074 | 0.379 | 201/432 (47%) | 282/432 (65%) | 6.5 | 2.0 |
| inside the class | b: templates alone | 432 | 0.122 | 0.512 | 0.124 | 0.516 | 0.214 | 0.870 | 0.077 | 0.404 | 184/432 (43%) | 264/432 (61%) | 6.0 | 2.0 |
| inside the class | s3only: three searches, no templates | 432 | 0.131 | 0.436 | 0.130 | 0.447 | 0.264 | 0.753 | 0.085 | 0.318 | 186/432 (43%) | 283/432 (66%) | 8.0 | 2.0 |
| inside the class | o: p3 + the true form | 432 | 0.060 | 0.289 | 0.062 | 0.294 | 0.063 | 0.452 | 0.039 | 0.183 | 257/432 (59%) | 338/432 (78%) | 6.5 | 2.0 |
| inside the class | sr: PySR's pick, squared error | 432 | 0.399 | 1.173 | 0.412 | 1.128 | 0.525 | 1.060 | 0.223 | 0.965 | 44/432 (10%) | 131/432 (30%) | 5.0 | 1.0 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 432 | 0.130 | 0.551 | 0.130 | 0.569 | 0.280 | 1.850 | 0.108 | 0.496 | 188/432 (44%) | 265/432 (61%) | – | – |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 432 | 0.070 | 0.446 | 0.074 | 0.439 | 0.161 | 0.558 | 0.044 | 0.216 | 267/432 (62%) | 330/432 (76%) | – | – |
| inside the class | h_pen_st: the same with the stable check | 432 | 0.130 | 0.551 | 0.130 | 0.569 | 0.280 | 1.850 | 0.109 | 0.496 | 188/432 (44%) | 265/432 (61%) | – | – |
| inside the class | h_cf_st: the same with the stable check | 432 | 0.070 | 0.446 | 0.074 | 0.440 | 0.161 | 0.559 | 0.044 | 0.218 | 267/432 (62%) | 330/432 (76%) | – | – |
| inside the class | cross-validated sieve | 432 | 0.178 | 0.423 | 0.198 | 0.455 | 0.332 | 0.755 | 0.101 | 0.301 | 117/432 (27%) | 240/432 (56%) | – | – |
| inside the class | penalized sieve | 432 | 0.245 | 0.611 | 0.251 | 0.661 | 0.632 | 2.485 | 0.207 | 0.579 | 70/432 (16%) | 174/432 (40%) | – | – |
| inside the class | kernel IV, tuned | 432 | 0.265 | 0.706 | 0.292 | 0.704 | 0.361 | 0.827 | 0.126 | 0.648 | 67/432 (16%) | 172/432 (40%) | – | – |
| inside the class | RKHS minimax | 432 | 0.169 | 0.500 | 0.189 | 0.547 | 0.374 | 1.122 | 0.112 | 0.358 | 121/432 (28%) | 259/432 (60%) | – | – |
| inside the class | control-function spline (assumes the condition) | 432 | 0.083 | 0.446 | 0.095 | 0.440 | 0.193 | 0.569 | 0.051 | 0.218 | 257/432 (59%) | 330/432 (76%) | – | – |
| outside the class, cell strong | p3: three searches + templates (final) | 240 | 0.304 | 0.615 | 0.311 | 0.638 | 0.780 | 1.002 | 0.320 | 0.565 | 22/240 (9%) | 75/240 (31%) | 8.0 | 2.0 |
| outside the class, cell strong | c1: one search + templates | 240 | 0.326 | 0.653 | 0.322 | 0.669 | 0.835 | 1.016 | 0.330 | 0.601 | 19/240 (8%) | 70/240 (29%) | 8.0 | 2.0 |
| outside the class, cell strong | b: templates alone | 240 | 0.520 | 0.987 | 0.530 | 0.969 | 0.843 | 1.009 | 0.490 | 0.634 | 12/240 (5%) | 61/240 (25%) | 6.0 | 2.0 |
| outside the class, cell strong | s3only: three searches, no templates | 240 | 0.303 | 0.573 | 0.307 | 0.597 | 0.763 | 1.004 | 0.314 | 0.544 | 22/240 (9%) | 75/240 (31%) | 8.0 | 2.0 |
| outside the class, cell strong | sr: PySR's pick, squared error | 240 | 0.506 | 1.193 | 0.506 | 1.198 | 0.715 | 0.988 | 0.432 | 1.116 | 0/240 (0%) | 2/240 (1%) | 4.0 | 1.0 |
| outside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 0.282 | 0.577 | 0.283 | 0.592 | 0.680 | 1.064 | 0.275 | 0.540 | 24/240 (10%) | 85/240 (35%) | – | – |
| outside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 240 | 0.142 | 0.359 | 0.151 | 0.367 | 0.435 | 0.955 | 0.138 | 0.330 | 74/240 (31%) | 166/240 (69%) | – | – |
| outside the class, cell strong | h_pen_st: the same with the stable check | 240 | 0.282 | 0.577 | 0.283 | 0.592 | 0.680 | 1.064 | 0.275 | 0.540 | 23/240 (10%) | 85/240 (35%) | – | – |
| outside the class, cell strong | h_cf_st: the same with the stable check | 240 | 0.142 | 0.359 | 0.151 | 0.367 | 0.436 | 0.955 | 0.138 | 0.330 | 73/240 (30%) | 166/240 (69%) | – | – |
| outside the class, cell strong | cross-validated sieve | 240 | 0.361 | 0.536 | 0.363 | 0.545 | 0.707 | 0.979 | 0.325 | 0.523 | 22/240 (9%) | 74/240 (31%) | – | – |
| outside the class, cell strong | penalized sieve | 240 | 0.270 | 0.577 | 0.276 | 0.592 | 0.647 | 1.067 | 0.269 | 0.540 | 16/240 (7%) | 87/240 (36%) | – | – |
| outside the class, cell strong | kernel IV, tuned | 240 | 0.321 | 0.614 | 0.319 | 0.631 | 0.660 | 0.974 | 0.311 | 0.580 | 29/240 (12%) | 84/240 (35%) | – | – |
| outside the class, cell strong | RKHS minimax | 240 | 0.304 | 0.620 | 0.313 | 0.649 | 0.662 | 1.032 | 0.274 | 0.500 | 18/240 (8%) | 71/240 (30%) | – | – |
| outside the class, cell strong | control-function spline (assumes the condition) | 240 | 0.137 | 0.359 | 0.142 | 0.367 | 0.411 | 0.953 | 0.128 | 0.301 | 91/240 (38%) | 168/240 (70%) | – | – |
| outside the class, cell D9 | p3: three searches + templates (final) | 240 | 0.302 | 0.625 | 0.302 | 0.639 | 0.834 | 1.161 | 0.318 | 0.580 | 20/240 (8%) | 80/240 (33%) | 8.0 | 2.0 |
| outside the class, cell D9 | c1: one search + templates | 240 | 0.311 | 0.628 | 0.306 | 0.653 | 0.797 | 1.111 | 0.321 | 0.591 | 18/240 (8%) | 77/240 (32%) | 8.0 | 2.0 |
| outside the class, cell D9 | b: templates alone | 240 | 0.524 | 0.952 | 0.513 | 0.925 | 0.872 | 1.004 | 0.479 | 0.629 | 12/240 (5%) | 64/240 (27%) | 7.0 | 2.0 |
| outside the class, cell D9 | s3only: three searches, no templates | 240 | 0.302 | 0.628 | 0.303 | 0.633 | 0.818 | 1.168 | 0.317 | 0.603 | 20/240 (8%) | 79/240 (33%) | 8.0 | 2.0 |
| outside the class, cell D9 | sr: PySR's pick, squared error | 240 | 0.501 | 1.050 | 0.495 | 1.060 | 0.775 | 0.973 | 0.433 | 0.785 | 0/240 (0%) | 11/240 (5%) | 4.0 | 1.0 |
| outside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 0.264 | 0.553 | 0.271 | 0.577 | 0.633 | 1.080 | 0.266 | 0.524 | 24/240 (10%) | 91/240 (38%) | – | – |
| outside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 240 | 0.135 | 0.365 | 0.141 | 0.373 | 0.433 | 0.945 | 0.133 | 0.325 | 72/240 (30%) | 161/240 (67%) | – | – |
| outside the class, cell D9 | h_pen_st: the same with the stable check | 240 | 0.264 | 0.553 | 0.271 | 0.577 | 0.633 | 1.080 | 0.266 | 0.524 | 24/240 (10%) | 91/240 (38%) | – | – |
| outside the class, cell D9 | h_cf_st: the same with the stable check | 240 | 0.135 | 0.365 | 0.141 | 0.373 | 0.433 | 0.945 | 0.133 | 0.325 | 72/240 (30%) | 161/240 (67%) | – | – |
| outside the class, cell D9 | cross-validated sieve | 240 | 0.338 | 0.529 | 0.336 | 0.531 | 0.683 | 0.971 | 0.312 | 0.519 | 21/240 (9%) | 78/240 (32%) | – | – |
| outside the class, cell D9 | penalized sieve | 240 | 0.251 | 0.553 | 0.252 | 0.568 | 0.618 | 1.080 | 0.255 | 0.524 | 18/240 (8%) | 92/240 (38%) | – | – |
| outside the class, cell D9 | kernel IV, tuned | 240 | 0.298 | 0.506 | 0.299 | 0.507 | 0.622 | 0.965 | 0.309 | 0.502 | 28/240 (12%) | 86/240 (36%) | – | – |
| outside the class, cell D9 | RKHS minimax | 240 | 0.316 | 0.602 | 0.319 | 0.623 | 0.660 | 1.039 | 0.269 | 0.507 | 24/240 (10%) | 73/240 (30%) | – | – |
| outside the class, cell D9 | control-function spline (assumes the condition) | 240 | 0.132 | 0.365 | 0.139 | 0.371 | 0.409 | 0.945 | 0.128 | 0.306 | 90/240 (38%) | 162/240 (68%) | – | – |
| outside the class, cell het | p3: three searches + templates (final) | 240 | 0.297 | 0.719 | 0.294 | 0.732 | 0.790 | 1.122 | 0.282 | 0.616 | 13/240 (5%) | 76/240 (32%) | 8.0 | 2.0 |
| outside the class, cell het | c1: one search + templates | 240 | 0.331 | 0.767 | 0.342 | 0.751 | 0.835 | 1.088 | 0.318 | 0.616 | 11/240 (5%) | 69/240 (29%) | 8.0 | 2.0 |
| outside the class, cell het | b: templates alone | 240 | 0.520 | 1.110 | 0.522 | 1.142 | 0.905 | 1.014 | 0.457 | 0.607 | 10/240 (4%) | 42/240 (18%) | 6.0 | 2.0 |
| outside the class, cell het | s3only: three searches, no templates | 240 | 0.297 | 0.706 | 0.294 | 0.726 | 0.770 | 1.121 | 0.262 | 0.629 | 12/240 (5%) | 79/240 (33%) | 8.0 | 3.0 |
| outside the class, cell het | sr: PySR's pick, squared error | 240 | 0.507 | 1.174 | 0.508 | 1.281 | 0.740 | 0.982 | 0.451 | 0.797 | 0/240 (0%) | 2/240 (1%) | 4.0 | 1.0 |
| outside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 0.336 | 0.637 | 0.337 | 0.634 | 0.745 | 1.427 | 0.307 | 0.606 | 10/240 (4%) | 60/240 (25%) | – | – |
| outside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 240 | 0.336 | 0.716 | 0.344 | 0.712 | 0.504 | 0.950 | 0.221 | 0.398 | 5/240 (2%) | 39/240 (16%) | – | – |
| outside the class, cell het | h_pen_st: the same with the stable check | 240 | 0.336 | 0.637 | 0.337 | 0.634 | 0.745 | 1.427 | 0.307 | 0.606 | 10/240 (4%) | 60/240 (25%) | – | – |
| outside the class, cell het | h_cf_st: the same with the stable check | 240 | 0.336 | 0.716 | 0.344 | 0.712 | 0.504 | 0.950 | 0.221 | 0.398 | 5/240 (2%) | 39/240 (16%) | – | – |
| outside the class, cell het | cross-validated sieve | 240 | 0.382 | 0.624 | 0.390 | 0.615 | 0.740 | 0.990 | 0.319 | 0.546 | 12/240 (5%) | 63/240 (26%) | – | – |
| outside the class, cell het | penalized sieve | 240 | 0.336 | 0.637 | 0.337 | 0.634 | 0.757 | 1.427 | 0.307 | 0.606 | 11/240 (5%) | 59/240 (25%) | – | – |
| outside the class, cell het | kernel IV, tuned | 240 | 0.318 | 0.555 | 0.323 | 0.562 | 0.650 | 0.969 | 0.318 | 0.519 | 21/240 (9%) | 82/240 (34%) | – | – |
| outside the class, cell het | RKHS minimax | 240 | 0.314 | 0.685 | 0.327 | 0.787 | 0.684 | 1.124 | 0.267 | 0.502 | 14/240 (6%) | 72/240 (30%) | – | – |
| outside the class, cell het | control-function spline (assumes the condition) | 240 | 0.336 | 0.716 | 0.344 | 0.712 | 0.504 | 0.950 | 0.221 | 0.398 | 0/240 (0%) | 37/240 (15%) | – | – |
| inside the class, cell strong | p3: three searches + templates (final) | 144 | 0.111 | 0.422 | 0.123 | 0.447 | 0.158 | 0.651 | 0.071 | 0.325 | 69/144 (48%) | 99/144 (69%) | 6.0 | 2.0 |
| inside the class, cell strong | c1: one search + templates | 144 | 0.127 | 0.512 | 0.128 | 0.485 | 0.179 | 0.872 | 0.084 | 0.407 | 64/144 (44%) | 95/144 (66%) | 6.0 | 2.0 |
| inside the class, cell strong | b: templates alone | 144 | 0.122 | 0.512 | 0.124 | 0.504 | 0.220 | 0.870 | 0.096 | 0.407 | 60/144 (42%) | 91/144 (63%) | 6.0 | 2.0 |
| inside the class, cell strong | s3only: three searches, no templates | 144 | 0.127 | 0.488 | 0.127 | 0.469 | 0.166 | 0.753 | 0.074 | 0.320 | 65/144 (45%) | 99/144 (69%) | 7.0 | 2.0 |
| inside the class, cell strong | o: p3 + the true form | 144 | 0.063 | 0.245 | 0.063 | 0.250 | 0.069 | 0.445 | 0.041 | 0.222 | 84/144 (58%) | 114/144 (79%) | 6.0 | 2.0 |
| inside the class, cell strong | sr: PySR's pick, squared error | 144 | 0.344 | 1.103 | 0.355 | 1.104 | 0.414 | 1.012 | 0.228 | 0.996 | 14/144 (10%) | 43/144 (30%) | 5.5 | 2.0 |
| inside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.128 | 0.499 | 0.128 | 0.481 | 0.278 | 1.513 | 0.105 | 0.478 | 63/144 (44%) | 90/144 (62%) | – | – |
| inside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.064 | 0.171 | 0.064 | 0.155 | 0.127 | 0.280 | 0.042 | 0.111 | 107/144 (74%) | 134/144 (93%) | – | – |
| inside the class, cell strong | h_pen_st: the same with the stable check | 144 | 0.128 | 0.499 | 0.128 | 0.481 | 0.278 | 1.513 | 0.105 | 0.478 | 63/144 (44%) | 90/144 (62%) | – | – |
| inside the class, cell strong | h_cf_st: the same with the stable check | 144 | 0.064 | 0.171 | 0.064 | 0.155 | 0.127 | 0.280 | 0.042 | 0.111 | 107/144 (74%) | 134/144 (93%) | – | – |
| inside the class, cell strong | cross-validated sieve | 144 | 0.194 | 0.392 | 0.196 | 0.415 | 0.337 | 0.755 | 0.113 | 0.307 | 41/144 (28%) | 74/144 (51%) | – | – |
| inside the class, cell strong | penalized sieve | 144 | 0.233 | 0.607 | 0.237 | 0.600 | 0.603 | 2.689 | 0.207 | 0.560 | 25/144 (17%) | 58/144 (40%) | – | – |
| inside the class, cell strong | kernel IV, tuned | 144 | 0.235 | 0.712 | 0.271 | 0.708 | 0.316 | 0.842 | 0.121 | 0.660 | 27/144 (19%) | 63/144 (44%) | – | – |
| inside the class, cell strong | RKHS minimax | 144 | 0.171 | 0.485 | 0.191 | 0.577 | 0.388 | 1.137 | 0.124 | 0.358 | 38/144 (26%) | 85/144 (59%) | – | – |
| inside the class, cell strong | control-function spline (assumes the condition) | 144 | 0.061 | 0.113 | 0.070 | 0.181 | 0.152 | 0.295 | 0.039 | 0.085 | 118/144 (82%) | 136/144 (94%) | – | – |
| inside the class, cell D9 | p3: three searches + templates (final) | 144 | 0.124 | 0.417 | 0.127 | 0.493 | 0.256 | 0.671 | 0.086 | 0.349 | 68/144 (47%) | 97/144 (67%) | 6.5 | 2.0 |
| inside the class, cell D9 | c1: one search + templates | 144 | 0.124 | 0.500 | 0.127 | 0.515 | 0.256 | 0.792 | 0.099 | 0.377 | 66/144 (46%) | 96/144 (67%) | 6.0 | 2.0 |
| inside the class, cell D9 | b: templates alone | 144 | 0.118 | 0.512 | 0.125 | 0.516 | 0.217 | 0.891 | 0.096 | 0.406 | 63/144 (44%) | 89/144 (62%) | 6.0 | 2.0 |
| inside the class, cell D9 | s3only: three searches, no templates | 144 | 0.128 | 0.420 | 0.129 | 0.494 | 0.277 | 0.854 | 0.102 | 0.370 | 61/144 (42%) | 98/144 (68%) | 6.5 | 2.0 |
| inside the class, cell D9 | o: p3 + the true form | 144 | 0.068 | 0.312 | 0.071 | 0.325 | 0.070 | 0.520 | 0.051 | 0.221 | 83/144 (58%) | 111/144 (77%) | 6.0 | 2.0 |
| inside the class, cell D9 | sr: PySR's pick, squared error | 144 | 0.408 | 1.158 | 0.420 | 1.109 | 0.502 | 1.040 | 0.207 | 0.844 | 20/144 (14%) | 47/144 (33%) | 5.0 | 1.0 |
| inside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.125 | 0.431 | 0.129 | 0.471 | 0.278 | 1.284 | 0.108 | 0.393 | 64/144 (44%) | 92/144 (64%) | – | – |
| inside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.060 | 0.153 | 0.063 | 0.191 | 0.104 | 0.271 | 0.038 | 0.108 | 110/144 (76%) | 136/144 (94%) | – | – |
| inside the class, cell D9 | h_pen_st: the same with the stable check | 144 | 0.125 | 0.431 | 0.129 | 0.471 | 0.278 | 1.284 | 0.108 | 0.393 | 64/144 (44%) | 92/144 (64%) | – | – |
| inside the class, cell D9 | h_cf_st: the same with the stable check | 144 | 0.060 | 0.153 | 0.063 | 0.191 | 0.104 | 0.271 | 0.038 | 0.108 | 110/144 (76%) | 136/144 (94%) | – | – |
| inside the class, cell D9 | cross-validated sieve | 144 | 0.160 | 0.402 | 0.185 | 0.424 | 0.312 | 0.635 | 0.100 | 0.268 | 46/144 (32%) | 85/144 (59%) | – | – |
| inside the class, cell D9 | penalized sieve | 144 | 0.237 | 0.551 | 0.243 | 0.622 | 0.578 | 2.151 | 0.221 | 0.497 | 25/144 (17%) | 61/144 (42%) | – | – |
| inside the class, cell D9 | kernel IV, tuned | 144 | 0.266 | 0.711 | 0.279 | 0.700 | 0.369 | 0.831 | 0.126 | 0.490 | 23/144 (16%) | 56/144 (39%) | – | – |
| inside the class, cell D9 | RKHS minimax | 144 | 0.168 | 0.500 | 0.202 | 0.505 | 0.376 | 1.279 | 0.105 | 0.367 | 44/144 (31%) | 85/144 (59%) | – | – |
| inside the class, cell D9 | control-function spline (assumes the condition) | 144 | 0.060 | 0.132 | 0.067 | 0.168 | 0.148 | 0.257 | 0.038 | 0.089 | 117/144 (81%) | 138/144 (96%) | – | – |
| inside the class, cell het | p3: three searches + templates (final) | 144 | 0.099 | 0.394 | 0.114 | 0.361 | 0.102 | 0.622 | 0.045 | 0.230 | 72/144 (50%) | 92/144 (64%) | 8.0 | 2.0 |
| inside the class, cell het | c1: one search + templates | 144 | 0.107 | 0.414 | 0.117 | 0.410 | 0.129 | 0.671 | 0.053 | 0.305 | 71/144 (49%) | 91/144 (63%) | 8.0 | 2.0 |
| inside the class, cell het | b: templates alone | 144 | 0.130 | 0.538 | 0.133 | 0.549 | 0.187 | 0.802 | 0.065 | 0.389 | 61/144 (42%) | 84/144 (58%) | 8.0 | 2.0 |
| inside the class, cell het | s3only: three searches, no templates | 144 | 0.165 | 0.395 | 0.155 | 0.361 | 0.285 | 0.670 | 0.079 | 0.230 | 60/144 (42%) | 86/144 (60%) | 8.0 | 3.0 |
| inside the class, cell het | o: p3 + the true form | 144 | 0.054 | 0.289 | 0.056 | 0.289 | 0.056 | 0.440 | 0.035 | 0.159 | 90/144 (62%) | 113/144 (78%) | 8.0 | 2.0 |
| inside the class, cell het | sr: PySR's pick, squared error | 144 | 0.416 | 1.193 | 0.429 | 1.210 | 0.561 | 1.142 | 0.221 | 0.977 | 10/144 (7%) | 41/144 (28%) | 5.0 | 2.0 |
| inside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.152 | 0.667 | 0.154 | 0.714 | 0.320 | 2.485 | 0.131 | 0.611 | 61/144 (42%) | 83/144 (58%) | – | – |
| inside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.258 | 0.724 | 0.260 | 0.716 | 0.384 | 0.816 | 0.130 | 0.403 | 50/144 (35%) | 60/144 (42%) | – | – |
| inside the class, cell het | h_pen_st: the same with the stable check | 144 | 0.152 | 0.667 | 0.154 | 0.714 | 0.323 | 2.485 | 0.131 | 0.611 | 61/144 (42%) | 83/144 (58%) | – | – |
| inside the class, cell het | h_cf_st: the same with the stable check | 144 | 0.258 | 0.724 | 0.260 | 0.716 | 0.390 | 0.816 | 0.133 | 0.403 | 50/144 (35%) | 60/144 (42%) | – | – |
| inside the class, cell het | cross-validated sieve | 144 | 0.183 | 0.505 | 0.208 | 0.520 | 0.344 | 0.898 | 0.098 | 0.320 | 30/144 (21%) | 81/144 (56%) | – | – |
| inside the class, cell het | penalized sieve | 144 | 0.266 | 0.677 | 0.282 | 0.735 | 0.712 | 2.706 | 0.198 | 0.659 | 20/144 (14%) | 55/144 (38%) | – | – |
| inside the class, cell het | kernel IV, tuned | 144 | 0.301 | 0.704 | 0.337 | 0.705 | 0.400 | 0.806 | 0.135 | 0.633 | 17/144 (12%) | 53/144 (37%) | – | – |
| inside the class, cell het | RKHS minimax | 144 | 0.167 | 0.551 | 0.179 | 0.547 | 0.347 | 0.970 | 0.103 | 0.345 | 39/144 (27%) | 89/144 (62%) | – | – |
| inside the class, cell het | control-function spline (assumes the condition) | 144 | 0.258 | 0.724 | 0.277 | 0.716 | 0.399 | 0.816 | 0.135 | 0.403 | 22/144 (15%) | 56/144 (39%) | – | – |
| family wave | p3: three searches + templates (final) | 144 | 0.129 | 0.201 | 0.129 | 0.201 | 0.332 | 0.453 | 0.093 | 0.153 | 55/144 (38%) | 129/144 (90%) | 8.0 | 3.0 |
| family wave | c1: one search + templates | 144 | 0.131 | 0.202 | 0.131 | 0.203 | 0.332 | 0.438 | 0.093 | 0.152 | 48/144 (33%) | 126/144 (88%) | 8.0 | 3.0 |
| family wave | b: templates alone | 144 | 0.177 | 0.212 | 0.178 | 0.224 | 0.337 | 0.414 | 0.110 | 0.151 | 34/144 (24%) | 109/144 (76%) | 6.0 | 2.0 |
| family wave | s3only: three searches, no templates | 144 | 0.127 | 0.201 | 0.129 | 0.201 | 0.330 | 0.531 | 0.091 | 0.156 | 54/144 (38%) | 128/144 (89%) | 8.0 | 3.0 |
| family wave | sr: PySR's pick, squared error | 144 | 0.336 | 0.411 | 0.337 | 0.409 | 0.404 | 0.543 | 0.211 | 0.290 | 0/144 (0%) | 5/144 (3%) | 4.0 | 1.0 |
| family wave | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.129 | 0.254 | 0.133 | 0.255 | 0.362 | 0.946 | 0.115 | 0.261 | 47/144 (33%) | 109/144 (76%) | – | – |
| family wave | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.073 | 0.228 | 0.074 | 0.227 | 0.217 | 0.338 | 0.049 | 0.112 | 95/144 (66%) | 118/144 (82%) | – | – |
| family wave | h_pen_st: the same with the stable check | 144 | 0.129 | 0.254 | 0.133 | 0.255 | 0.362 | 0.946 | 0.115 | 0.261 | 47/144 (33%) | 109/144 (76%) | – | – |
| family wave | h_cf_st: the same with the stable check | 144 | 0.073 | 0.228 | 0.074 | 0.227 | 0.217 | 0.338 | 0.049 | 0.112 | 95/144 (66%) | 118/144 (82%) | – | – |
| family wave | cross-validated sieve | 144 | 0.129 | 0.178 | 0.128 | 0.176 | 0.318 | 0.384 | 0.097 | 0.147 | 54/144 (38%) | 136/144 (94%) | – | – |
| family wave | penalized sieve | 144 | 0.137 | 0.254 | 0.138 | 0.253 | 0.410 | 0.946 | 0.131 | 0.261 | 25/144 (17%) | 108/144 (75%) | – | – |
| family wave | kernel IV, tuned | 144 | 0.105 | 0.156 | 0.104 | 0.155 | 0.259 | 0.377 | 0.076 | 0.125 | 67/144 (47%) | 144/144 (100%) | – | – |
| family wave | RKHS minimax | 144 | 0.139 | 0.219 | 0.138 | 0.264 | 0.342 | 0.669 | 0.096 | 0.150 | 45/144 (31%) | 126/144 (88%) | – | – |
| family wave | control-function spline (assumes the condition) | 144 | 0.053 | 0.228 | 0.057 | 0.224 | 0.161 | 0.310 | 0.038 | 0.111 | 96/144 (67%) | 117/144 (81%) | – | – |
| family step | p3: three searches + templates (final) | 144 | 0.328 | 0.571 | 0.329 | 0.577 | 0.771 | 1.208 | 0.308 | 0.580 | 0/144 (0%) | 48/144 (33%) | 10.0 | 2.0 |
| family step | c1: one search + templates | 144 | 0.356 | 0.634 | 0.350 | 0.645 | 0.794 | 1.260 | 0.319 | 0.642 | 0/144 (0%) | 40/144 (28%) | 10.0 | 2.0 |
| family step | b: templates alone | 144 | 0.614 | 0.952 | 0.612 | 0.945 | 0.858 | 1.005 | 0.500 | 0.656 | 0/144 (0%) | 36/144 (25%) | 7.0 | 2.0 |
| family step | s3only: three searches, no templates | 144 | 0.328 | 0.571 | 0.329 | 0.577 | 0.771 | 1.208 | 0.308 | 0.580 | 0/144 (0%) | 48/144 (33%) | 10.0 | 2.0 |
| family step | sr: PySR's pick, squared error | 144 | 0.508 | 0.733 | 0.505 | 0.733 | 0.725 | 0.895 | 0.421 | 0.726 | 0/144 (0%) | 0/144 (0%) | 6.5 | 2.0 |
| family step | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.224 | 0.429 | 0.224 | 0.419 | 0.547 | 0.804 | 0.224 | 0.443 | 4/144 (3%) | 57/144 (40%) | – | – |
| family step | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.149 | 0.373 | 0.157 | 0.364 | 0.454 | 0.505 | 0.138 | 0.211 | 5/144 (3%) | 101/144 (70%) | – | – |
| family step | h_pen_st: the same with the stable check | 144 | 0.224 | 0.429 | 0.224 | 0.419 | 0.547 | 0.804 | 0.224 | 0.443 | 3/144 (2%) | 57/144 (40%) | – | – |
| family step | h_cf_st: the same with the stable check | 144 | 0.149 | 0.373 | 0.157 | 0.364 | 0.454 | 0.505 | 0.138 | 0.211 | 4/144 (3%) | 101/144 (70%) | – | – |
| family step | cross-validated sieve | 144 | 0.362 | 0.538 | 0.368 | 0.535 | 0.695 | 0.797 | 0.299 | 0.473 | 1/144 (1%) | 34/144 (24%) | – | – |
| family step | penalized sieve | 144 | 0.227 | 0.429 | 0.225 | 0.419 | 0.561 | 0.823 | 0.228 | 0.443 | 12/144 (8%) | 55/144 (38%) | – | – |
| family step | kernel IV, tuned | 144 | 0.302 | 0.701 | 0.312 | 0.699 | 0.593 | 0.892 | 0.302 | 0.739 | 8/144 (6%) | 39/144 (27%) | – | – |
| family step | RKHS minimax | 144 | 0.282 | 0.482 | 0.281 | 0.498 | 0.607 | 1.053 | 0.238 | 0.406 | 5/144 (3%) | 37/144 (26%) | – | – |
| family step | control-function spline (assumes the condition) | 144 | 0.150 | 0.373 | 0.160 | 0.364 | 0.435 | 0.502 | 0.133 | 0.211 | 24/144 (17%) | 101/144 (70%) | – | – |
| family level | p3: three searches + templates (final) | 144 | 0.341 | 0.622 | 0.347 | 0.668 | 0.790 | 1.503 | 0.315 | 0.524 | 0/144 (0%) | 12/144 (8%) | 11.0 | 3.0 |
| family level | c1: one search + templates | 144 | 0.396 | 0.921 | 0.421 | 0.887 | 0.877 | 1.352 | 0.354 | 0.587 | 0/144 (0%) | 9/144 (6%) | 11.0 | 3.0 |
| family level | b: templates alone | 144 | 0.852 | 2.064 | 0.837 | 6.307 | 0.973 | 1.249 | 0.553 | 0.760 | 0/144 (0%) | 0/144 (0%) | 10.0 | 3.0 |
| family level | s3only: three searches, no templates | 144 | 0.333 | 0.586 | 0.336 | 0.621 | 0.782 | 1.503 | 0.300 | 0.491 | 0/144 (0%) | 12/144 (8%) | 11.0 | 3.0 |
| family level | sr: PySR's pick, squared error | 144 | 0.770 | 1.369 | 0.815 | 1.429 | 0.750 | 0.981 | 0.662 | 1.302 | 0/144 (0%) | 0/144 (0%) | 7.0 | 2.0 |
| family level | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.376 | 0.778 | 0.381 | 0.785 | 0.727 | 1.935 | 0.358 | 0.733 | 0/144 (0%) | 12/144 (8%) | – | – |
| family level | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.179 | 0.539 | 0.183 | 0.534 | 0.478 | 0.649 | 0.183 | 0.291 | 13/144 (9%) | 92/144 (64%) | – | – |
| family level | h_pen_st: the same with the stable check | 144 | 0.376 | 0.778 | 0.381 | 0.785 | 0.727 | 1.935 | 0.358 | 0.733 | 0/144 (0%) | 12/144 (8%) | – | – |
| family level | h_cf_st: the same with the stable check | 144 | 0.179 | 0.539 | 0.183 | 0.534 | 0.478 | 0.649 | 0.183 | 0.291 | 13/144 (9%) | 92/144 (64%) | – | – |
| family level | cross-validated sieve | 144 | 0.388 | 0.555 | 0.393 | 0.569 | 0.731 | 0.855 | 0.353 | 0.450 | 0/144 (0%) | 2/144 (1%) | – | – |
| family level | penalized sieve | 144 | 0.378 | 0.778 | 0.386 | 0.785 | 0.725 | 1.935 | 0.358 | 0.733 | 0/144 (0%) | 12/144 (8%) | – | – |
| family level | kernel IV, tuned | 144 | 0.381 | 0.901 | 0.381 | 0.905 | 0.685 | 0.958 | 0.356 | 0.919 | 0/144 (0%) | 2/144 (1%) | – | – |
| family level | RKHS minimax | 144 | 0.383 | 0.750 | 0.397 | 0.794 | 0.718 | 1.373 | 0.322 | 0.574 | 0/144 (0%) | 2/144 (1%) | – | – |
| family level | control-function spline (assumes the condition) | 144 | 0.178 | 0.539 | 0.183 | 0.534 | 0.474 | 0.649 | 0.182 | 0.275 | 13/144 (9%) | 93/144 (65%) | – | – |
| family bump | p3: three searches + templates (final) | 144 | 0.278 | 0.482 | 0.282 | 0.482 | 0.774 | 0.939 | 0.270 | 0.536 | 0/144 (0%) | 42/144 (29%) | 4.0 | 1.0 |
| family bump | c1: one search + templates | 144 | 0.271 | 0.482 | 0.272 | 0.481 | 0.834 | 0.939 | 0.270 | 0.536 | 0/144 (0%) | 41/144 (28%) | 4.0 | 1.0 |
| family bump | b: templates alone | 144 | 0.286 | 0.482 | 0.285 | 0.481 | 0.695 | 0.939 | 0.305 | 0.535 | 0/144 (0%) | 22/144 (15%) | 6.0 | 2.0 |
| family bump | s3only: three searches, no templates | 144 | 0.280 | 0.482 | 0.283 | 0.483 | 0.774 | 0.939 | 0.269 | 0.536 | 0/144 (0%) | 45/144 (31%) | 4.0 | 1.0 |
| family bump | sr: PySR's pick, squared error | 144 | 0.428 | 0.536 | 0.426 | 0.536 | 0.647 | 0.948 | 0.389 | 0.555 | 0/144 (0%) | 10/144 (7%) | 4.0 | 1.0 |
| family bump | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.278 | 0.420 | 0.280 | 0.413 | 0.692 | 0.922 | 0.273 | 0.440 | 7/144 (5%) | 58/144 (40%) | – | – |
| family bump | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.254 | 0.330 | 0.265 | 0.344 | 0.497 | 0.835 | 0.212 | 0.320 | 38/144 (26%) | 55/144 (38%) | – | – |
| family bump | h_pen_st: the same with the stable check | 144 | 0.278 | 0.420 | 0.280 | 0.413 | 0.692 | 0.922 | 0.273 | 0.440 | 7/144 (5%) | 58/144 (40%) | – | – |
| family bump | h_cf_st: the same with the stable check | 144 | 0.254 | 0.330 | 0.265 | 0.344 | 0.497 | 0.835 | 0.212 | 0.320 | 38/144 (26%) | 55/144 (38%) | – | – |
| family bump | cross-validated sieve | 144 | 0.288 | 0.485 | 0.292 | 0.489 | 0.747 | 0.943 | 0.304 | 0.535 | 0/144 (0%) | 43/144 (30%) | – | – |
| family bump | penalized sieve | 144 | 0.219 | 0.420 | 0.221 | 0.413 | 0.621 | 0.943 | 0.224 | 0.443 | 8/144 (6%) | 63/144 (44%) | – | – |
| family bump | kernel IV, tuned | 144 | 0.219 | 0.467 | 0.221 | 0.468 | 0.555 | 0.937 | 0.219 | 0.514 | 3/144 (2%) | 67/144 (47%) | – | – |
| family bump | RKHS minimax | 144 | 0.248 | 0.457 | 0.260 | 0.477 | 0.571 | 0.942 | 0.209 | 0.484 | 6/144 (4%) | 51/144 (35%) | – | – |
| family bump | control-function spline (assumes the condition) | 144 | 0.241 | 0.330 | 0.249 | 0.343 | 0.433 | 0.746 | 0.191 | 0.265 | 48/144 (33%) | 56/144 (39%) | – | – |
| family xwave | p3: three searches + templates (final) | 144 | 0.592 | 0.762 | 0.615 | 0.789 | 0.978 | 1.121 | 0.540 | 0.653 | 0/144 (0%) | 0/144 (0%) | 6.0 | 2.0 |
| family xwave | c1: one search + templates | 144 | 0.598 | 0.763 | 0.620 | 0.803 | 0.977 | 1.080 | 0.536 | 0.653 | 0/144 (0%) | 0/144 (0%) | 6.0 | 2.0 |
| family xwave | b: templates alone | 144 | 0.614 | 0.774 | 0.633 | 0.829 | 0.974 | 1.000 | 0.544 | 0.612 | 0/144 (0%) | 0/144 (0%) | 5.0 | 2.0 |
| family xwave | s3only: three searches, no templates | 144 | 0.564 | 0.747 | 0.566 | 0.766 | 0.986 | 1.122 | 0.531 | 0.674 | 0/144 (0%) | 0/144 (0%) | 7.0 | 3.0 |
| family xwave | sr: PySR's pick, squared error | 144 | 1.022 | 1.290 | 1.039 | 1.424 | 0.971 | 1.020 | 0.693 | 1.121 | 0/144 (0%) | 0/144 (0%) | 3.0 | 1.0 |
| family xwave | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.510 | 0.776 | 0.508 | 0.831 | 0.972 | 1.180 | 0.451 | 0.802 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.380 | 0.730 | 0.385 | 0.736 | 0.950 | 0.998 | 0.338 | 0.433 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | h_pen_st: the same with the stable check | 144 | 0.510 | 0.776 | 0.508 | 0.831 | 0.972 | 1.180 | 0.451 | 0.802 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | h_cf_st: the same with the stable check | 144 | 0.380 | 0.730 | 0.385 | 0.736 | 0.950 | 0.998 | 0.338 | 0.433 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | cross-validated sieve | 144 | 0.511 | 0.717 | 0.519 | 0.769 | 0.969 | 1.009 | 0.466 | 0.582 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | penalized sieve | 144 | 0.510 | 0.776 | 0.508 | 0.831 | 0.972 | 1.180 | 0.451 | 0.802 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | kernel IV, tuned | 144 | 0.483 | 0.564 | 0.491 | 0.562 | 0.965 | 0.999 | 0.418 | 0.498 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | RKHS minimax | 144 | 0.558 | 0.894 | 0.565 | 0.934 | 0.977 | 1.080 | 0.437 | 0.640 | 0/144 (0%) | 0/144 (0%) | – | – |
| family xwave | control-function spline (assumes the condition) | 144 | 0.380 | 0.730 | 0.385 | 0.736 | 0.950 | 0.998 | 0.338 | 0.433 | 0/144 (0%) | 0/144 (0%) | – | – |
| family textbook | p3: three searches + templates (final) | 144 | 0.026 | 0.208 | 0.029 | 0.234 | 0.021 | 0.428 | 0.017 | 0.121 | 106/144 (74%) | 123/144 (85%) | 6.0 | 2.0 |
| family textbook | c1: one search + templates | 144 | 0.026 | 0.208 | 0.028 | 0.234 | 0.020 | 0.428 | 0.016 | 0.122 | 106/144 (74%) | 123/144 (85%) | 6.0 | 2.0 |
| family textbook | b: templates alone | 144 | 0.024 | 0.205 | 0.024 | 0.209 | 0.018 | 0.428 | 0.016 | 0.129 | 112/144 (78%) | 127/144 (88%) | 6.0 | 2.0 |
| family textbook | s3only: three searches, no templates | 144 | 0.036 | 0.240 | 0.036 | 0.266 | 0.037 | 0.443 | 0.022 | 0.144 | 80/144 (56%) | 110/144 (76%) | 6.0 | 2.0 |
| family textbook | o: p3 + the true form | 144 | 0.026 | 0.208 | 0.029 | 0.234 | 0.021 | 0.428 | 0.017 | 0.121 | 106/144 (74%) | 123/144 (85%) | 6.0 | 2.0 |
| family textbook | sr: PySR's pick, squared error | 144 | 0.283 | 0.849 | 0.282 | 0.860 | 0.449 | 0.917 | 0.138 | 0.517 | 19/144 (13%) | 66/144 (46%) | 5.0 | 2.0 |
| family textbook | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 0.067 | 0.444 | 0.067 | 0.483 | 0.181 | 1.986 | 0.052 | 0.385 | 92/144 (64%) | 106/144 (74%) | – | – |
| family textbook | h_cf: p3 if amended positive (coded), else CF spline | 144 | 0.039 | 0.253 | 0.045 | 0.331 | 0.069 | 0.415 | 0.025 | 0.140 | 115/144 (80%) | 122/144 (85%) | – | – |
| family textbook | h_pen_st: the same with the stable check | 144 | 0.067 | 0.444 | 0.067 | 0.483 | 0.181 | 1.986 | 0.052 | 0.385 | 92/144 (64%) | 106/144 (74%) | – | – |
| family textbook | h_cf_st: the same with the stable check | 144 | 0.039 | 0.253 | 0.045 | 0.331 | 0.069 | 0.415 | 0.025 | 0.140 | 115/144 (80%) | 122/144 (85%) | – | – |
| family textbook | cross-validated sieve | 144 | 0.093 | 0.285 | 0.102 | 0.369 | 0.158 | 0.764 | 0.054 | 0.196 | 76/144 (53%) | 118/144 (82%) | – | – |
| family textbook | penalized sieve | 144 | 0.185 | 0.551 | 0.198 | 0.596 | 0.605 | 2.471 | 0.153 | 0.493 | 47/144 (33%) | 76/144 (53%) | – | – |
| family textbook | kernel IV, tuned | 144 | 0.150 | 0.381 | 0.157 | 0.422 | 0.209 | 0.554 | 0.076 | 0.150 | 50/144 (35%) | 90/144 (62%) | – | – |
| family textbook | RKHS minimax | 144 | 0.131 | 0.338 | 0.148 | 0.382 | 0.250 | 0.861 | 0.071 | 0.213 | 62/144 (43%) | 110/144 (76%) | – | – |
| family textbook | control-function spline (assumes the condition) | 144 | 0.062 | 0.253 | 0.072 | 0.386 | 0.108 | 0.447 | 0.041 | 0.140 | 108/144 (75%) | 121/144 (84%) | – | – |
| family random | p3: three searches + templates (final) | 288 | 0.157 | 0.512 | 0.160 | 0.503 | 0.273 | 0.773 | 0.114 | 0.379 | 103/288 (36%) | 165/288 (57%) | 8.0 | 2.0 |
| family random | c1: one search + templates | 288 | 0.160 | 0.528 | 0.161 | 0.533 | 0.277 | 0.945 | 0.123 | 0.418 | 95/288 (33%) | 159/288 (55%) | 8.0 | 2.0 |
| family random | b: templates alone | 288 | 0.221 | 0.538 | 0.236 | 0.546 | 0.271 | 1.192 | 0.144 | 0.454 | 72/288 (25%) | 137/288 (48%) | 8.0 | 2.0 |
| family random | s3only: three searches, no templates | 288 | 0.140 | 0.526 | 0.141 | 0.514 | 0.278 | 0.927 | 0.108 | 0.384 | 106/288 (37%) | 173/288 (60%) | 8.0 | 2.0 |
| family random | o: p3 + the true form | 288 | 0.093 | 0.379 | 0.099 | 0.329 | 0.084 | 0.545 | 0.059 | 0.230 | 151/288 (52%) | 215/288 (75%) | 8.0 | 2.0 |
| family random | sr: PySR's pick, squared error | 288 | 0.447 | 1.610 | 0.444 | 1.607 | 0.525 | 1.281 | 0.301 | 1.004 | 25/288 (9%) | 65/288 (23%) | 6.0 | 1.0 |
| family random | h_pen: p3 if amended positive (coded), else penalized sieve | 288 | 0.169 | 0.611 | 0.168 | 0.636 | 0.363 | 1.850 | 0.137 | 0.584 | 96/288 (33%) | 159/288 (55%) | – | – |
| family random | h_cf: p3 if amended positive (coded), else CF spline | 288 | 0.092 | 0.567 | 0.098 | 0.557 | 0.191 | 0.633 | 0.059 | 0.277 | 152/288 (53%) | 208/288 (72%) | – | – |
| family random | h_pen_st: the same with the stable check | 288 | 0.169 | 0.611 | 0.168 | 0.636 | 0.366 | 1.850 | 0.137 | 0.584 | 96/288 (33%) | 159/288 (55%) | – | – |
| family random | h_cf_st: the same with the stable check | 288 | 0.092 | 0.573 | 0.098 | 0.565 | 0.191 | 0.638 | 0.060 | 0.277 | 152/288 (53%) | 208/288 (72%) | – | – |
| family random | cross-validated sieve | 288 | 0.229 | 0.469 | 0.230 | 0.487 | 0.399 | 0.755 | 0.143 | 0.322 | 41/288 (14%) | 122/288 (42%) | – | – |
| family random | penalized sieve | 288 | 0.254 | 0.677 | 0.265 | 0.726 | 0.634 | 2.663 | 0.225 | 0.641 | 23/288 (8%) | 98/288 (34%) | – | – |
| family random | kernel IV, tuned | 288 | 0.368 | 0.854 | 0.395 | 0.821 | 0.453 | 0.906 | 0.153 | 0.826 | 17/288 (6%) | 82/288 (28%) | – | – |
| family random | RKHS minimax | 288 | 0.195 | 0.633 | 0.217 | 0.629 | 0.426 | 1.376 | 0.142 | 0.424 | 59/288 (20%) | 149/288 (52%) | – | – |
| family random | control-function spline (assumes the condition) | 288 | 0.097 | 0.573 | 0.114 | 0.565 | 0.209 | 0.650 | 0.060 | 0.277 | 149/288 (52%) | 209/288 (73%) | – | – |

## 2. The final procedure against each other estimator

### 2.1 Error, in the sample

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 720 | 155/720 (22%) | 0.01 | 112/720 (16%) | 453 | 11 of 20 | 0.302 | 0.323 | 0.647 | 0.692 |
| outside the class | b: templates alone | 720 | 433/720 (60%) | 4.25e-31 | 156/720 (22%) | 131 | 15 of 20 | 0.302 | 0.522 | 0.647 | 0.995 |
| outside the class | s3only: three searches, no templates | 720 | 43/720 (6%) | 0.00187 | 78/720 (11%) | 599 | 2 of 20 | 0.302 | 0.301 | 0.647 | 0.631 |
| outside the class | sr: PySR's pick, squared error | 720 | 665/720 (92%) | 3.66e-146 | 41/720 (6%) | 14 | 20 of 20 | 0.302 | 0.503 | 0.647 | 1.145 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 720 | 244/720 (34%) | 7.36e-07 | 367/720 (51%) | 109 | 9 of 20 | 0.302 | 0.295 | 0.647 | 0.589 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 720 | 155/720 (22%) | 2.52e-35 | 456/720 (63%) | 109 | 3 of 20 | 0.302 | 0.198 | 0.647 | 0.454 |
| outside the class | h_pen_st: the same with the stable check | 720 | 244/720 (34%) | 8.89e-07 | 366/720 (51%) | 110 | 9 of 20 | 0.302 | 0.295 | 0.647 | 0.589 |
| outside the class | h_cf_st: the same with the stable check | 720 | 155/720 (22%) | 3.77e-35 | 455/720 (63%) | 110 | 3 of 20 | 0.302 | 0.198 | 0.647 | 0.454 |
| outside the class | cross-validated sieve | 720 | 351/720 (49%) | 0.526 | 369/720 (51%) | 0 | 8 of 20 | 0.302 | 0.356 | 0.647 | 0.555 |
| outside the class | penalized sieve | 720 | 308/720 (43%) | 0.000121 | 412/720 (57%) | 0 | 7 of 20 | 0.302 | 0.291 | 0.647 | 0.589 |
| outside the class | kernel IV, tuned | 720 | 243/720 (34%) | 1.93e-18 | 477/720 (66%) | 0 | 5 of 20 | 0.302 | 0.312 | 0.647 | 0.536 |
| outside the class | RKHS minimax | 720 | 344/720 (48%) | 0.248 | 376/720 (52%) | 0 | 7 of 20 | 0.302 | 0.311 | 0.647 | 0.624 |
| outside the class | control-function spline (assumes the condition) | 720 | 169/720 (23%) | 4.51e-48 | 551/720 (77%) | 0 | 0 of 20 | 0.302 | 0.198 | 0.647 | 0.454 |
| inside the class | c1: one search + templates | 432 | 62/432 (14%) | 5.08e-05 | 24/432 (6%) | 346 | 6 of 12 | 0.116 | 0.122 | 0.415 | 0.496 |
| inside the class | b: templates alone | 432 | 148/432 (34%) | 2.55e-06 | 77/432 (18%) | 207 | 7 of 12 | 0.116 | 0.122 | 0.415 | 0.512 |
| inside the class | s3only: three searches, no templates | 432 | 83/432 (19%) | 0.162 | 65/432 (15%) | 284 | 5 of 12 | 0.116 | 0.131 | 0.415 | 0.436 |
| inside the class | o: p3 + the true form | 432 | 9/432 (2%) | 4.26e-21 | 102/432 (24%) | 321 | 0 of 12 | 0.116 | 0.060 | 0.415 | 0.289 |
| inside the class | sr: PySR's pick, squared error | 432 | 420/432 (97%) | 1.4e-107 | 12/432 (3%) | 0 | 12 of 12 | 0.116 | 0.399 | 0.415 | 1.173 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 432 | 157/432 (36%) | 8.41e-05 | 94/432 (22%) | 181 | 10 of 12 | 0.116 | 0.130 | 0.415 | 0.551 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 432 | 107/432 (25%) | 0.0229 | 144/432 (33%) | 181 | 5 of 12 | 0.116 | 0.070 | 0.415 | 0.446 |
| inside the class | h_pen_st: the same with the stable check | 432 | 157/432 (36%) | 0.000113 | 95/432 (22%) | 180 | 10 of 12 | 0.116 | 0.130 | 0.415 | 0.551 |
| inside the class | h_cf_st: the same with the stable check | 432 | 108/432 (25%) | 0.0273 | 144/432 (33%) | 180 | 5 of 12 | 0.116 | 0.070 | 0.415 | 0.446 |
| inside the class | cross-validated sieve | 432 | 315/432 (73%) | 4.72e-22 | 117/432 (27%) | 0 | 9 of 12 | 0.116 | 0.178 | 0.415 | 0.423 |
| inside the class | penalized sieve | 432 | 330/432 (76%) | 4.09e-29 | 102/432 (24%) | 0 | 10 of 12 | 0.116 | 0.245 | 0.415 | 0.611 |
| inside the class | kernel IV, tuned | 432 | 343/432 (79%) | 3.08e-36 | 89/432 (21%) | 0 | 11 of 12 | 0.116 | 0.265 | 0.415 | 0.706 |
| inside the class | RKHS minimax | 432 | 321/432 (74%) | 9.79e-25 | 111/432 (26%) | 0 | 9 of 12 | 0.116 | 0.169 | 0.415 | 0.500 |
| inside the class | control-function spline (assumes the condition) | 432 | 243/432 (56%) | 0.0107 | 189/432 (44%) | 0 | 6 of 12 | 0.116 | 0.083 | 0.415 | 0.446 |
| outside the class, cell strong | c1: one search + templates | 240 | 53/240 (22%) | 0.0399 | 33/240 (14%) | 154 | 10 of 20 | 0.304 | 0.326 | 0.615 | 0.653 |
| outside the class, cell strong | b: templates alone | 240 | 152/240 (63%) | 4.16e-14 | 47/240 (20%) | 41 | 14 of 20 | 0.304 | 0.520 | 0.615 | 0.987 |
| outside the class, cell strong | s3only: three searches, no templates | 240 | 12/240 (5%) | 0.0652 | 24/240 (10%) | 204 | 0 of 20 | 0.304 | 0.303 | 0.615 | 0.573 |
| outside the class, cell strong | sr: PySR's pick, squared error | 240 | 233/240 (97%) | 9.72e-60 | 7/240 (3%) | 0 | 20 of 20 | 0.304 | 0.506 | 0.615 | 1.193 |
| outside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 78/240 (32%) | 0.0113 | 114/240 (48%) | 48 | 6 of 20 | 0.304 | 0.282 | 0.615 | 0.577 |
| outside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 240 | 3/240 (1%) | 3.76e-52 | 189/240 (79%) | 48 | 0 of 20 | 0.304 | 0.142 | 0.615 | 0.359 |
| outside the class, cell strong | h_pen_st: the same with the stable check | 240 | 78/240 (32%) | 0.0137 | 113/240 (47%) | 49 | 7 of 20 | 0.304 | 0.282 | 0.615 | 0.577 |
| outside the class, cell strong | h_cf_st: the same with the stable check | 240 | 3/240 (1%) | 7.4e-52 | 188/240 (78%) | 49 | 0 of 20 | 0.304 | 0.142 | 0.615 | 0.359 |
| outside the class, cell strong | cross-validated sieve | 240 | 114/240 (48%) | 0.478 | 126/240 (52%) | 0 | 8 of 20 | 0.304 | 0.361 | 0.615 | 0.536 |
| outside the class, cell strong | penalized sieve | 240 | 107/240 (45%) | 0.106 | 133/240 (55%) | 0 | 7 of 20 | 0.304 | 0.270 | 0.615 | 0.577 |
| outside the class, cell strong | kernel IV, tuned | 240 | 84/240 (35%) | 3.91e-06 | 156/240 (65%) | 0 | 5 of 20 | 0.304 | 0.321 | 0.615 | 0.614 |
| outside the class, cell strong | RKHS minimax | 240 | 119/240 (50%) | 0.949 | 121/240 (50%) | 0 | 9 of 20 | 0.304 | 0.304 | 0.615 | 0.620 |
| outside the class, cell strong | control-function spline (assumes the condition) | 240 | 3/240 (1%) | 2.61e-66 | 237/240 (99%) | 0 | 0 of 20 | 0.304 | 0.137 | 0.615 | 0.359 |
| outside the class, cell D9 | c1: one search + templates | 240 | 43/240 (18%) | 0.657 | 38/240 (16%) | 159 | 7 of 20 | 0.302 | 0.311 | 0.625 | 0.628 |
| outside the class, cell D9 | b: templates alone | 240 | 140/240 (58%) | 8.77e-11 | 51/240 (21%) | 49 | 14 of 20 | 0.302 | 0.524 | 0.625 | 0.952 |
| outside the class, cell D9 | s3only: three searches, no templates | 240 | 20/240 (8%) | 0.312 | 28/240 (12%) | 192 | 4 of 20 | 0.302 | 0.302 | 0.625 | 0.628 |
| outside the class, cell D9 | sr: PySR's pick, squared error | 240 | 218/240 (91%) | 4.16e-52 | 10/240 (4%) | 12 | 19 of 20 | 0.302 | 0.501 | 0.625 | 1.050 |
| outside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 66/240 (28%) | 1.01e-05 | 128/240 (53%) | 46 | 5 of 20 | 0.302 | 0.264 | 0.625 | 0.553 |
| outside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 240 | 5/240 (2%) | 1.78e-49 | 189/240 (79%) | 46 | 0 of 20 | 0.302 | 0.135 | 0.625 | 0.365 |
| outside the class, cell D9 | h_pen_st: the same with the stable check | 240 | 66/240 (28%) | 1.01e-05 | 128/240 (53%) | 46 | 5 of 20 | 0.302 | 0.264 | 0.625 | 0.553 |
| outside the class, cell D9 | h_cf_st: the same with the stable check | 240 | 5/240 (2%) | 1.78e-49 | 189/240 (79%) | 46 | 0 of 20 | 0.302 | 0.135 | 0.625 | 0.365 |
| outside the class, cell D9 | cross-validated sieve | 240 | 101/240 (42%) | 0.0167 | 139/240 (58%) | 0 | 7 of 20 | 0.302 | 0.338 | 0.625 | 0.529 |
| outside the class, cell D9 | penalized sieve | 240 | 92/240 (38%) | 0.000364 | 148/240 (62%) | 0 | 5 of 20 | 0.302 | 0.251 | 0.625 | 0.553 |
| outside the class, cell D9 | kernel IV, tuned | 240 | 77/240 (32%) | 2.94e-08 | 163/240 (68%) | 0 | 6 of 20 | 0.302 | 0.298 | 0.625 | 0.506 |
| outside the class, cell D9 | RKHS minimax | 240 | 119/240 (50%) | 0.949 | 121/240 (50%) | 0 | 7 of 20 | 0.302 | 0.316 | 0.625 | 0.602 |
| outside the class, cell D9 | control-function spline (assumes the condition) | 240 | 6/240 (2%) | 2.89e-61 | 234/240 (98%) | 0 | 0 of 20 | 0.302 | 0.132 | 0.625 | 0.365 |
| outside the class, cell het | c1: one search + templates | 240 | 59/240 (25%) | 0.0886 | 41/240 (17%) | 140 | 9 of 20 | 0.297 | 0.331 | 0.719 | 0.767 |
| outside the class, cell het | b: templates alone | 240 | 141/240 (59%) | 3.68e-09 | 58/240 (24%) | 41 | 13 of 20 | 0.297 | 0.520 | 0.719 | 1.110 |
| outside the class, cell het | s3only: three searches, no templates | 240 | 11/240 (5%) | 0.0201 | 26/240 (11%) | 203 | 1 of 20 | 0.297 | 0.297 | 0.719 | 0.706 |
| outside the class, cell het | sr: PySR's pick, squared error | 240 | 214/240 (89%) | 2.7e-39 | 24/240 (10%) | 2 | 18 of 20 | 0.297 | 0.507 | 0.719 | 1.174 |
| outside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 240 | 100/240 (42%) | 0.109 | 125/240 (52%) | 15 | 8 of 20 | 0.297 | 0.336 | 0.719 | 0.637 |
| outside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 240 | 147/240 (61%) | 4.94e-06 | 78/240 (32%) | 15 | 15 of 20 | 0.297 | 0.336 | 0.719 | 0.716 |
| outside the class, cell het | h_pen_st: the same with the stable check | 240 | 100/240 (42%) | 0.109 | 125/240 (52%) | 15 | 8 of 20 | 0.297 | 0.336 | 0.719 | 0.637 |
| outside the class, cell het | h_cf_st: the same with the stable check | 240 | 147/240 (61%) | 4.94e-06 | 78/240 (32%) | 15 | 15 of 20 | 0.297 | 0.336 | 0.719 | 0.716 |
| outside the class, cell het | cross-validated sieve | 240 | 136/240 (57%) | 0.0452 | 104/240 (43%) | 0 | 9 of 20 | 0.297 | 0.382 | 0.719 | 0.624 |
| outside the class, cell het | penalized sieve | 240 | 109/240 (45%) | 0.175 | 131/240 (55%) | 0 | 7 of 20 | 0.297 | 0.336 | 0.719 | 0.637 |
| outside the class, cell het | kernel IV, tuned | 240 | 82/240 (34%) | 1.06e-06 | 158/240 (66%) | 0 | 5 of 20 | 0.297 | 0.318 | 0.719 | 0.555 |
| outside the class, cell het | RKHS minimax | 240 | 106/240 (44%) | 0.0811 | 134/240 (56%) | 0 | 5 of 20 | 0.297 | 0.314 | 0.719 | 0.685 |
| outside the class, cell het | control-function spline (assumes the condition) | 240 | 160/240 (67%) | 2.67e-07 | 80/240 (33%) | 0 | 16 of 20 | 0.297 | 0.336 | 0.719 | 0.716 |
| inside the class, cell strong | c1: one search + templates | 144 | 26/144 (18%) | 0.00294 | 8/144 (6%) | 110 | 6 of 12 | 0.111 | 0.127 | 0.422 | 0.512 |
| inside the class, cell strong | b: templates alone | 144 | 45/144 (31%) | 0.314 | 35/144 (24%) | 64 | 5 of 12 | 0.111 | 0.122 | 0.422 | 0.512 |
| inside the class, cell strong | s3only: three searches, no templates | 144 | 24/144 (17%) | 0.652 | 20/144 (14%) | 100 | 4 of 12 | 0.111 | 0.127 | 0.422 | 0.488 |
| inside the class, cell strong | o: p3 + the true form | 144 | 4/144 (3%) | 6.04e-07 | 34/144 (24%) | 106 | 1 of 12 | 0.111 | 0.063 | 0.422 | 0.245 |
| inside the class, cell strong | sr: PySR's pick, squared error | 144 | 142/144 (99%) | 9.36e-40 | 2/144 (1%) | 0 | 12 of 12 | 0.111 | 0.344 | 0.422 | 1.103 |
| inside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 44/144 (31%) | 0.254 | 33/144 (23%) | 67 | 7 of 12 | 0.111 | 0.128 | 0.422 | 0.499 |
| inside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 144 | 15/144 (10%) | 6.08e-08 | 62/144 (43%) | 67 | 3 of 12 | 0.111 | 0.064 | 0.422 | 0.171 |
| inside the class, cell strong | h_pen_st: the same with the stable check | 144 | 44/144 (31%) | 0.254 | 33/144 (23%) | 67 | 7 of 12 | 0.111 | 0.128 | 0.422 | 0.499 |
| inside the class, cell strong | h_cf_st: the same with the stable check | 144 | 15/144 (10%) | 6.08e-08 | 62/144 (43%) | 67 | 3 of 12 | 0.111 | 0.064 | 0.422 | 0.171 |
| inside the class, cell strong | cross-validated sieve | 144 | 103/144 (72%) | 2.45e-07 | 41/144 (28%) | 0 | 9 of 12 | 0.111 | 0.194 | 0.422 | 0.392 |
| inside the class, cell strong | penalized sieve | 144 | 107/144 (74%) | 4.44e-09 | 37/144 (26%) | 0 | 9 of 12 | 0.111 | 0.233 | 0.422 | 0.607 |
| inside the class, cell strong | kernel IV, tuned | 144 | 108/144 (75%) | 1.5e-09 | 36/144 (25%) | 0 | 9 of 12 | 0.111 | 0.235 | 0.422 | 0.712 |
| inside the class, cell strong | RKHS minimax | 144 | 106/144 (74%) | 1.27e-08 | 38/144 (26%) | 0 | 9 of 12 | 0.111 | 0.171 | 0.422 | 0.485 |
| inside the class, cell strong | control-function spline (assumes the condition) | 144 | 58/144 (40%) | 0.0241 | 86/144 (60%) | 0 | 6 of 12 | 0.111 | 0.061 | 0.422 | 0.113 |
| inside the class, cell D9 | c1: one search + templates | 144 | 16/144 (11%) | 0.0931 | 7/144 (5%) | 121 | 5 of 12 | 0.124 | 0.124 | 0.417 | 0.500 |
| inside the class, cell D9 | b: templates alone | 144 | 49/144 (34%) | 0.00294 | 23/144 (16%) | 72 | 5 of 12 | 0.124 | 0.118 | 0.417 | 0.512 |
| inside the class, cell D9 | s3only: three searches, no templates | 144 | 25/144 (17%) | 0.659 | 21/144 (15%) | 98 | 3 of 12 | 0.124 | 0.128 | 0.417 | 0.420 |
| inside the class, cell D9 | o: p3 + the true form | 144 | 0/144 (0%) | 1.16e-10 | 34/144 (24%) | 110 | 0 of 12 | 0.124 | 0.068 | 0.417 | 0.312 |
| inside the class, cell D9 | sr: PySR's pick, squared error | 144 | 136/144 (94%) | 3.58e-31 | 8/144 (6%) | 0 | 11 of 12 | 0.124 | 0.408 | 0.417 | 1.158 |
| inside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 46/144 (32%) | 0.266 | 35/144 (24%) | 63 | 7 of 12 | 0.124 | 0.125 | 0.417 | 0.431 |
| inside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 144 | 9/144 (6%) | 2.46e-13 | 72/144 (50%) | 63 | 2 of 12 | 0.124 | 0.060 | 0.417 | 0.153 |
| inside the class, cell D9 | h_pen_st: the same with the stable check | 144 | 46/144 (32%) | 0.266 | 35/144 (24%) | 63 | 7 of 12 | 0.124 | 0.125 | 0.417 | 0.431 |
| inside the class, cell D9 | h_cf_st: the same with the stable check | 144 | 9/144 (6%) | 2.46e-13 | 72/144 (50%) | 63 | 2 of 12 | 0.124 | 0.060 | 0.417 | 0.153 |
| inside the class, cell D9 | cross-validated sieve | 144 | 96/144 (67%) | 7.8e-05 | 48/144 (33%) | 0 | 8 of 12 | 0.124 | 0.160 | 0.417 | 0.402 |
| inside the class, cell D9 | penalized sieve | 144 | 106/144 (74%) | 1.27e-08 | 38/144 (26%) | 0 | 9 of 12 | 0.124 | 0.237 | 0.417 | 0.551 |
| inside the class, cell D9 | kernel IV, tuned | 144 | 117/144 (81%) | 1.49e-14 | 27/144 (19%) | 0 | 11 of 12 | 0.124 | 0.266 | 0.417 | 0.711 |
| inside the class, cell D9 | RKHS minimax | 144 | 110/144 (76%) | 1.52e-10 | 34/144 (24%) | 0 | 10 of 12 | 0.124 | 0.168 | 0.417 | 0.500 |
| inside the class, cell D9 | control-function spline (assumes the condition) | 144 | 51/144 (35%) | 0.000585 | 93/144 (65%) | 0 | 4 of 12 | 0.124 | 0.060 | 0.417 | 0.132 |
| inside the class, cell het | c1: one search + templates | 144 | 20/144 (14%) | 0.0614 | 9/144 (6%) | 115 | 6 of 12 | 0.099 | 0.107 | 0.394 | 0.414 |
| inside the class, cell het | b: templates alone | 144 | 54/144 (38%) | 5.06e-05 | 19/144 (13%) | 71 | 8 of 12 | 0.099 | 0.130 | 0.394 | 0.538 |
| inside the class, cell het | s3only: three searches, no templates | 144 | 34/144 (24%) | 0.237 | 24/144 (17%) | 86 | 4 of 12 | 0.099 | 0.165 | 0.394 | 0.395 |
| inside the class, cell het | o: p3 + the true form | 144 | 5/144 (3%) | 2.43e-06 | 34/144 (24%) | 105 | 0 of 12 | 0.099 | 0.054 | 0.394 | 0.289 |
| inside the class, cell het | sr: PySR's pick, squared error | 144 | 142/144 (99%) | 9.36e-40 | 2/144 (1%) | 0 | 12 of 12 | 0.099 | 0.416 | 0.394 | 1.193 |
| inside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 144 | 67/144 (47%) | 2.53e-05 | 26/144 (18%) | 51 | 7 of 12 | 0.099 | 0.152 | 0.394 | 0.667 |
| inside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 144 | 83/144 (58%) | 1.85e-15 | 10/144 (7%) | 51 | 9 of 12 | 0.099 | 0.258 | 0.394 | 0.724 |
| inside the class, cell het | h_pen_st: the same with the stable check | 144 | 67/144 (47%) | 4.5e-05 | 27/144 (19%) | 50 | 7 of 12 | 0.099 | 0.152 | 0.394 | 0.667 |
| inside the class, cell het | h_cf_st: the same with the stable check | 144 | 84/144 (58%) | 1.03e-15 | 10/144 (7%) | 50 | 9 of 12 | 0.099 | 0.258 | 0.394 | 0.724 |
| inside the class, cell het | cross-validated sieve | 144 | 116/144 (81%) | 6.3e-14 | 28/144 (19%) | 0 | 10 of 12 | 0.099 | 0.183 | 0.394 | 0.505 |
| inside the class, cell het | penalized sieve | 144 | 117/144 (81%) | 1.49e-14 | 27/144 (19%) | 0 | 9 of 12 | 0.099 | 0.266 | 0.394 | 0.677 |
| inside the class, cell het | kernel IV, tuned | 144 | 118/144 (82%) | 3.36e-15 | 26/144 (18%) | 0 | 11 of 12 | 0.099 | 0.301 | 0.394 | 0.704 |
| inside the class, cell het | RKHS minimax | 144 | 105/144 (73%) | 3.53e-08 | 39/144 (27%) | 0 | 9 of 12 | 0.099 | 0.167 | 0.394 | 0.551 |
| inside the class, cell het | control-function spline (assumes the condition) | 144 | 134/144 (93%) | 7.43e-29 | 10/144 (7%) | 0 | 12 of 12 | 0.099 | 0.258 | 0.394 | 0.724 |

### 2.2 Error, on a fresh sample

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 720 | 153/720 (21%) | 0.0199 | 114/720 (16%) | 453 | 11 of 20 | 0.302 | 0.322 | 0.667 | 0.715 |
| outside the class | b: templates alone | 720 | 433/720 (60%) | 4.25e-31 | 156/720 (22%) | 131 | 15 of 20 | 0.302 | 0.521 | 0.667 | 1.005 |
| outside the class | s3only: three searches, no templates | 720 | 44/720 (6%) | 0.00345 | 77/720 (11%) | 599 | 3 of 20 | 0.302 | 0.300 | 0.667 | 0.656 |
| outside the class | sr: PySR's pick, squared error | 720 | 660/720 (92%) | 2.88e-140 | 46/720 (6%) | 14 | 20 of 20 | 0.302 | 0.503 | 0.667 | 1.175 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 720 | 248/720 (34%) | 3.75e-06 | 363/720 (50%) | 109 | 10 of 20 | 0.302 | 0.295 | 0.667 | 0.598 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 720 | 147/720 (20%) | 3.34e-39 | 464/720 (64%) | 109 | 2 of 20 | 0.302 | 0.203 | 0.667 | 0.447 |
| outside the class | h_pen_st: the same with the stable check | 720 | 248/720 (34%) | 4.48e-06 | 362/720 (50%) | 110 | 10 of 20 | 0.302 | 0.295 | 0.667 | 0.598 |
| outside the class | h_cf_st: the same with the stable check | 720 | 147/720 (20%) | 5.08e-39 | 463/720 (64%) | 110 | 2 of 20 | 0.302 | 0.203 | 0.667 | 0.447 |
| outside the class | cross-validated sieve | 720 | 363/720 (50%) | 0.852 | 357/720 (50%) | 0 | 9 of 20 | 0.302 | 0.357 | 0.667 | 0.561 |
| outside the class | penalized sieve | 720 | 308/720 (43%) | 0.000121 | 412/720 (57%) | 0 | 8 of 20 | 0.302 | 0.291 | 0.667 | 0.596 |
| outside the class | kernel IV, tuned | 720 | 236/720 (33%) | 1.43e-20 | 484/720 (67%) | 0 | 5 of 20 | 0.302 | 0.316 | 0.667 | 0.546 |
| outside the class | RKHS minimax | 720 | 334/720 (46%) | 0.0573 | 386/720 (54%) | 0 | 7 of 20 | 0.302 | 0.319 | 0.667 | 0.693 |
| outside the class | control-function spline (assumes the condition) | 720 | 159/720 (22%) | 2.22e-53 | 561/720 (78%) | 0 | 0 of 20 | 0.302 | 0.199 | 0.667 | 0.443 |
| inside the class | c1: one search + templates | 432 | 63/432 (15%) | 9.81e-06 | 22/432 (5%) | 347 | 6 of 12 | 0.122 | 0.125 | 0.420 | 0.485 |
| inside the class | b: templates alone | 432 | 153/432 (35%) | 7.04e-08 | 72/432 (17%) | 207 | 7 of 12 | 0.122 | 0.124 | 0.420 | 0.516 |
| inside the class | s3only: three searches, no templates | 432 | 84/432 (19%) | 0.14 | 65/432 (15%) | 283 | 5 of 12 | 0.122 | 0.130 | 0.420 | 0.447 |
| inside the class | o: p3 + the true form | 432 | 9/432 (2%) | 4.26e-21 | 102/432 (24%) | 321 | 0 of 12 | 0.122 | 0.062 | 0.420 | 0.294 |
| inside the class | sr: PySR's pick, squared error | 432 | 410/432 (95%) | 9.41e-94 | 22/432 (5%) | 0 | 12 of 12 | 0.122 | 0.412 | 0.420 | 1.128 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 432 | 157/432 (36%) | 8.41e-05 | 94/432 (22%) | 181 | 9 of 12 | 0.122 | 0.130 | 0.420 | 0.569 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 432 | 110/432 (25%) | 0.0581 | 141/432 (33%) | 181 | 6 of 12 | 0.122 | 0.074 | 0.420 | 0.439 |
| inside the class | h_pen_st: the same with the stable check | 432 | 157/432 (36%) | 0.000113 | 95/432 (22%) | 180 | 9 of 12 | 0.122 | 0.130 | 0.420 | 0.569 |
| inside the class | h_cf_st: the same with the stable check | 432 | 111/432 (26%) | 0.0675 | 141/432 (33%) | 180 | 6 of 12 | 0.122 | 0.074 | 0.420 | 0.440 |
| inside the class | cross-validated sieve | 432 | 312/432 (72%) | 8.85e-21 | 120/432 (28%) | 0 | 9 of 12 | 0.122 | 0.198 | 0.420 | 0.455 |
| inside the class | penalized sieve | 432 | 328/432 (76%) | 4.19e-28 | 104/432 (24%) | 0 | 9 of 12 | 0.122 | 0.251 | 0.420 | 0.661 |
| inside the class | kernel IV, tuned | 432 | 341/432 (79%) | 4.46e-35 | 91/432 (21%) | 0 | 11 of 12 | 0.122 | 0.292 | 0.420 | 0.704 |
| inside the class | RKHS minimax | 432 | 324/432 (75%) | 3.79e-26 | 108/432 (25%) | 0 | 9 of 12 | 0.122 | 0.189 | 0.420 | 0.547 |
| inside the class | control-function spline (assumes the condition) | 432 | 252/432 (58%) | 0.000619 | 180/432 (42%) | 0 | 6 of 12 | 0.122 | 0.095 | 0.420 | 0.440 |

### 2.3 Error, derivative

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 720 | 136/720 (19%) | 0.622 | 127/720 (18%) | 457 | 11 of 20 | 0.794 | 0.831 | 1.107 | 1.082 |
| outside the class | b: templates alone | 720 | 322/720 (45%) | 0.0232 | 266/720 (37%) | 132 | 11 of 20 | 0.794 | 0.869 | 1.107 | 1.006 |
| outside the class | s3only: three searches, no templates | 720 | 60/720 (8%) | 1 | 61/720 (8%) | 599 | 5 of 20 | 0.794 | 0.787 | 1.107 | 1.119 |
| outside the class | sr: PySR's pick, squared error | 720 | 458/720 (64%) | 2.3e-15 | 248/720 (34%) | 14 | 12 of 20 | 0.794 | 0.745 | 1.107 | 0.981 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 720 | 253/720 (35%) | 2.47e-05 | 358/720 (50%) | 109 | 7 of 20 | 0.794 | 0.683 | 1.107 | 1.119 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 720 | 58/720 (8%) | 2.66e-102 | 553/720 (77%) | 109 | 1 of 20 | 0.794 | 0.458 | 1.107 | 0.952 |
| outside the class | h_pen_st: the same with the stable check | 720 | 253/720 (35%) | 2.92e-05 | 357/720 (50%) | 110 | 7 of 20 | 0.794 | 0.683 | 1.107 | 1.119 |
| outside the class | h_cf_st: the same with the stable check | 720 | 58/720 (8%) | 4.82e-102 | 552/720 (77%) | 110 | 1 of 20 | 0.794 | 0.460 | 1.107 | 0.952 |
| outside the class | cross-validated sieve | 720 | 291/720 (40%) | 3.04e-07 | 429/720 (60%) | 0 | 6 of 20 | 0.794 | 0.708 | 1.107 | 0.977 |
| outside the class | penalized sieve | 720 | 318/720 (44%) | 0.00196 | 402/720 (56%) | 0 | 6 of 20 | 0.794 | 0.667 | 1.107 | 1.125 |
| outside the class | kernel IV, tuned | 720 | 204/720 (28%) | 4.81e-32 | 516/720 (72%) | 0 | 4 of 20 | 0.794 | 0.642 | 1.107 | 0.971 |
| outside the class | RKHS minimax | 720 | 302/720 (42%) | 1.75e-05 | 418/720 (58%) | 0 | 5 of 20 | 0.794 | 0.665 | 1.107 | 1.047 |
| outside the class | control-function spline (assumes the condition) | 720 | 60/720 (8%) | 1.05e-128 | 660/720 (92%) | 0 | 0 of 20 | 0.794 | 0.443 | 1.107 | 0.951 |
| inside the class | c1: one search + templates | 432 | 63/432 (15%) | 9.81e-06 | 22/432 (5%) | 347 | 8 of 12 | 0.166 | 0.202 | 0.652 | 0.792 |
| inside the class | b: templates alone | 432 | 155/432 (36%) | 8.97e-09 | 69/432 (16%) | 208 | 8 of 12 | 0.166 | 0.214 | 0.652 | 0.870 |
| inside the class | s3only: three searches, no templates | 432 | 91/432 (21%) | 0.00487 | 56/432 (13%) | 285 | 6 of 12 | 0.166 | 0.264 | 0.652 | 0.753 |
| inside the class | o: p3 + the true form | 432 | 12/432 (3%) | 1.87e-19 | 104/432 (24%) | 316 | 1 of 12 | 0.166 | 0.063 | 0.652 | 0.452 |
| inside the class | sr: PySR's pick, squared error | 432 | 387/432 (90%) | 6.27e-69 | 45/432 (10%) | 0 | 11 of 12 | 0.166 | 0.525 | 0.652 | 1.060 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 432 | 190/432 (44%) | 1.33e-16 | 61/432 (14%) | 181 | 10 of 12 | 0.166 | 0.280 | 0.652 | 1.850 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 432 | 94/432 (22%) | 8.41e-05 | 157/432 (36%) | 181 | 5 of 12 | 0.166 | 0.161 | 0.652 | 0.558 |
| inside the class | h_pen_st: the same with the stable check | 432 | 191/432 (44%) | 8.79e-17 | 61/432 (14%) | 180 | 10 of 12 | 0.166 | 0.280 | 0.652 | 1.850 |
| inside the class | h_cf_st: the same with the stable check | 432 | 95/432 (22%) | 0.000113 | 157/432 (36%) | 180 | 5 of 12 | 0.166 | 0.161 | 0.652 | 0.559 |
| inside the class | cross-validated sieve | 432 | 301/432 (70%) | 1.73e-16 | 131/432 (30%) | 0 | 8 of 12 | 0.166 | 0.332 | 0.652 | 0.755 |
| inside the class | penalized sieve | 432 | 365/432 (84%) | 1.03e-50 | 67/432 (16%) | 0 | 11 of 12 | 0.166 | 0.632 | 0.652 | 2.485 |
| inside the class | kernel IV, tuned | 432 | 317/432 (73%) | 6.31e-23 | 115/432 (27%) | 0 | 10 of 12 | 0.166 | 0.361 | 0.652 | 0.827 |
| inside the class | RKHS minimax | 432 | 331/432 (77%) | 1.25e-29 | 101/432 (23%) | 0 | 11 of 12 | 0.166 | 0.374 | 0.652 | 1.122 |
| inside the class | control-function spline (assumes the condition) | 432 | 247/432 (57%) | 0.00329 | 185/432 (43%) | 0 | 6 of 12 | 0.166 | 0.193 | 0.652 | 0.569 |

### 2.4 Error, central 80% of x

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 720 | 143/720 (20%) | 0.121 | 117/720 (16%) | 460 | 12 of 20 | 0.313 | 0.322 | 0.583 | 0.603 |
| outside the class | b: templates alone | 720 | 378/720 (52%) | 5.76e-12 | 211/720 (29%) | 131 | 12 of 20 | 0.313 | 0.466 | 0.583 | 0.626 |
| outside the class | s3only: three searches, no templates | 720 | 59/720 (8%) | 0.856 | 62/720 (9%) | 599 | 6 of 20 | 0.313 | 0.303 | 0.583 | 0.595 |
| outside the class | sr: PySR's pick, squared error | 720 | 641/720 (89%) | 5.7e-120 | 65/720 (9%) | 14 | 20 of 20 | 0.313 | 0.438 | 0.583 | 0.928 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 720 | 263/720 (37%) | 0.000666 | 348/720 (48%) | 109 | 8 of 20 | 0.313 | 0.281 | 0.583 | 0.571 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 720 | 63/720 (9%) | 1.62e-97 | 548/720 (76%) | 109 | 1 of 20 | 0.313 | 0.156 | 0.583 | 0.339 |
| outside the class | h_pen_st: the same with the stable check | 720 | 263/720 (37%) | 0.000765 | 347/720 (48%) | 110 | 8 of 20 | 0.313 | 0.281 | 0.583 | 0.571 |
| outside the class | h_cf_st: the same with the stable check | 720 | 63/720 (9%) | 2.91e-97 | 547/720 (76%) | 110 | 1 of 20 | 0.313 | 0.156 | 0.583 | 0.339 |
| outside the class | cross-validated sieve | 720 | 312/720 (43%) | 0.000392 | 408/720 (57%) | 0 | 6 of 20 | 0.313 | 0.319 | 0.583 | 0.526 |
| outside the class | penalized sieve | 720 | 329/720 (46%) | 0.0229 | 391/720 (54%) | 0 | 7 of 20 | 0.313 | 0.274 | 0.583 | 0.571 |
| outside the class | kernel IV, tuned | 720 | 252/720 (35%) | 6.85e-16 | 468/720 (65%) | 0 | 5 of 20 | 0.313 | 0.313 | 0.583 | 0.523 |
| outside the class | RKHS minimax | 720 | 272/720 (38%) | 5.61e-11 | 448/720 (62%) | 0 | 4 of 20 | 0.313 | 0.269 | 0.583 | 0.501 |
| outside the class | control-function spline (assumes the condition) | 720 | 71/720 (10%) | 1e-117 | 649/720 (90%) | 0 | 0 of 20 | 0.313 | 0.152 | 0.583 | 0.339 |
| inside the class | c1: one search + templates | 432 | 62/432 (14%) | 7.51e-06 | 21/432 (5%) | 349 | 8 of 12 | 0.069 | 0.074 | 0.317 | 0.379 |
| inside the class | b: templates alone | 432 | 174/432 (40%) | 2.96e-17 | 50/432 (12%) | 208 | 8 of 12 | 0.069 | 0.077 | 0.317 | 0.404 |
| inside the class | s3only: three searches, no templates | 432 | 84/432 (19%) | 0.14 | 65/432 (15%) | 283 | 5 of 12 | 0.069 | 0.085 | 0.317 | 0.318 |
| inside the class | o: p3 + the true form | 432 | 23/432 (5%) | 6.04e-10 | 87/432 (20%) | 322 | 1 of 12 | 0.069 | 0.039 | 0.317 | 0.183 |
| inside the class | sr: PySR's pick, squared error | 432 | 422/432 (98%) | 1.04e-110 | 10/432 (2%) | 0 | 12 of 12 | 0.069 | 0.223 | 0.317 | 0.965 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 432 | 183/432 (42%) | 2.35e-13 | 68/432 (16%) | 181 | 10 of 12 | 0.069 | 0.108 | 0.317 | 0.496 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 432 | 100/432 (23%) | 0.00155 | 151/432 (35%) | 181 | 5 of 12 | 0.069 | 0.044 | 0.317 | 0.216 |
| inside the class | h_pen_st: the same with the stable check | 432 | 184/432 (43%) | 1.61e-13 | 68/432 (16%) | 180 | 10 of 12 | 0.069 | 0.109 | 0.317 | 0.496 |
| inside the class | h_cf_st: the same with the stable check | 432 | 101/432 (23%) | 0.00196 | 151/432 (35%) | 180 | 5 of 12 | 0.069 | 0.044 | 0.317 | 0.218 |
| inside the class | cross-validated sieve | 432 | 300/432 (69%) | 3.98e-16 | 132/432 (31%) | 0 | 9 of 12 | 0.069 | 0.101 | 0.317 | 0.301 |
| inside the class | penalized sieve | 432 | 358/432 (83%) | 9.51e-46 | 74/432 (17%) | 0 | 10 of 12 | 0.069 | 0.207 | 0.317 | 0.579 |
| inside the class | kernel IV, tuned | 432 | 334/432 (77%) | 3.34e-31 | 98/432 (23%) | 0 | 11 of 12 | 0.069 | 0.126 | 0.317 | 0.648 |
| inside the class | RKHS minimax | 432 | 328/432 (76%) | 4.19e-28 | 104/432 (24%) | 0 | 12 of 12 | 0.069 | 0.112 | 0.317 | 0.358 |
| inside the class | control-function spline (assumes the condition) | 432 | 229/432 (53%) | 0.229 | 203/432 (47%) | 0 | 6 of 12 | 0.069 | 0.051 | 0.317 | 0.218 |

### 2.5 The fallback rule against its two parts, error in the sample

| Runs | Other | N | h_pen closer | Sign test over runs, p | Other closer | Equal | Laws with h_pen closer in more runs than farther | Median: h_pen | other | 90th percentile: h_pen | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | penalized sieve | 720 | 64/720 (9%) | 0.0842 | 45/720 (6%) | 611 | 7 of 20 | 0.295 | 0.291 | 0.589 | 0.589 |
| outside the class | p3: three searches + templates (final) | 720 | 367/720 (51%) | 7.36e-07 | 244/720 (34%) | 109 | 11 of 20 | 0.295 | 0.302 | 0.589 | 0.647 |
| inside the class | penalized sieve | 432 | 173/432 (40%) | 1.67e-41 | 8/432 (2%) | 251 | 8 of 12 | 0.130 | 0.245 | 0.551 | 0.611 |
| inside the class | p3: three searches + templates (final) | 432 | 94/432 (22%) | 8.41e-05 | 157/432 (36%) | 181 | 2 of 12 | 0.130 | 0.116 | 0.551 | 0.415 |
| outside the class, cell strong | penalized sieve | 240 | 29/240 (12%) | 0.193 | 19/240 (8%) | 192 | 4 of 20 | 0.282 | 0.270 | 0.577 | 0.577 |
| outside the class, cell strong | p3: three searches + templates (final) | 240 | 114/240 (48%) | 0.0113 | 78/240 (32%) | 48 | 11 of 20 | 0.282 | 0.304 | 0.577 | 0.615 |
| outside the class, cell D9 | penalized sieve | 240 | 26/240 (11%) | 0.461 | 20/240 (8%) | 194 | 5 of 20 | 0.264 | 0.251 | 0.553 | 0.553 |
| outside the class, cell D9 | p3: three searches + templates (final) | 240 | 128/240 (53%) | 1.01e-05 | 66/240 (28%) | 46 | 12 of 20 | 0.264 | 0.302 | 0.553 | 0.625 |
| outside the class, cell het | penalized sieve | 240 | 9/240 (4%) | 0.607 | 6/240 (2%) | 225 | 2 of 20 | 0.336 | 0.336 | 0.637 | 0.637 |
| outside the class, cell het | p3: three searches + templates (final) | 240 | 125/240 (52%) | 0.109 | 100/240 (42%) | 15 | 9 of 20 | 0.336 | 0.297 | 0.637 | 0.719 |
| inside the class, cell strong | penalized sieve | 144 | 63/144 (44%) | 1.11e-14 | 4/144 (3%) | 77 | 9 of 12 | 0.128 | 0.233 | 0.499 | 0.607 |
| inside the class, cell strong | p3: three searches + templates (final) | 144 | 33/144 (23%) | 0.254 | 44/144 (31%) | 67 | 2 of 12 | 0.128 | 0.111 | 0.499 | 0.422 |
| inside the class, cell D9 | penalized sieve | 144 | 60/144 (42%) | 9.05e-15 | 3/144 (2%) | 81 | 7 of 12 | 0.125 | 0.237 | 0.431 | 0.551 |
| inside the class, cell D9 | p3: three searches + templates (final) | 144 | 35/144 (24%) | 0.266 | 46/144 (32%) | 63 | 2 of 12 | 0.125 | 0.124 | 0.431 | 0.417 |
| inside the class, cell het | penalized sieve | 144 | 50/144 (35%) | 4.62e-14 | 1/144 (1%) | 93 | 6 of 12 | 0.152 | 0.266 | 0.667 | 0.677 |
| inside the class, cell het | p3: three searches + templates (final) | 144 | 26/144 (18%) | 2.53e-05 | 67/144 (47%) | 51 | 1 of 12 | 0.152 | 0.099 | 0.667 | 0.394 |

| Runs | Other | N | h_cf closer | Sign test over runs, p | Other closer | Equal | Laws with h_cf closer in more runs than farther | Median: h_cf | other | 90th percentile: h_cf | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | control-function spline (assumes the condition) | 720 | 14/720 (2%) | 5.77e-16 | 95/720 (13%) | 611 | 1 of 20 | 0.198 | 0.198 | 0.454 | 0.454 |
| outside the class | p3: three searches + templates (final) | 720 | 456/720 (63%) | 2.52e-35 | 155/720 (22%) | 109 | 17 of 20 | 0.198 | 0.302 | 0.454 | 0.647 |
| inside the class | control-function spline (assumes the condition) | 432 | 136/432 (31%) | 8.02e-12 | 45/432 (10%) | 251 | 6 of 12 | 0.070 | 0.083 | 0.446 | 0.446 |
| inside the class | p3: three searches + templates (final) | 432 | 144/432 (33%) | 0.0229 | 107/432 (25%) | 181 | 6 of 12 | 0.070 | 0.116 | 0.446 | 0.415 |
| outside the class, cell strong | control-function spline (assumes the condition) | 240 | 0/240 (0%) | 7.11e-15 | 48/240 (20%) | 192 | 0 of 20 | 0.142 | 0.137 | 0.359 | 0.359 |
| outside the class, cell strong | p3: three searches + templates (final) | 240 | 189/240 (79%) | 3.76e-52 | 3/240 (1%) | 48 | 19 of 20 | 0.142 | 0.304 | 0.359 | 0.615 |
| outside the class, cell D9 | control-function spline (assumes the condition) | 240 | 1/240 (0%) | 1.34e-12 | 45/240 (19%) | 194 | 1 of 20 | 0.135 | 0.132 | 0.365 | 0.365 |
| outside the class, cell D9 | p3: three searches + templates (final) | 240 | 189/240 (79%) | 1.78e-49 | 5/240 (2%) | 46 | 20 of 20 | 0.135 | 0.302 | 0.365 | 0.625 |
| outside the class, cell het | control-function spline (assumes the condition) | 240 | 13/240 (5%) | 0.00739 | 2/240 (1%) | 225 | 3 of 20 | 0.336 | 0.336 | 0.716 | 0.716 |
| outside the class, cell het | p3: three searches + templates (final) | 240 | 78/240 (32%) | 4.94e-06 | 147/240 (61%) | 15 | 5 of 20 | 0.336 | 0.297 | 0.716 | 0.719 |
| inside the class, cell strong | control-function spline (assumes the condition) | 144 | 43/144 (30%) | 0.0271 | 24/144 (17%) | 77 | 4 of 12 | 0.064 | 0.061 | 0.171 | 0.113 |
| inside the class, cell strong | p3: three searches + templates (final) | 144 | 62/144 (43%) | 6.08e-08 | 15/144 (10%) | 67 | 7 of 12 | 0.064 | 0.111 | 0.171 | 0.422 |
| inside the class, cell D9 | control-function spline (assumes the condition) | 144 | 42/144 (29%) | 0.0111 | 21/144 (15%) | 81 | 5 of 12 | 0.060 | 0.060 | 0.153 | 0.132 |
| inside the class, cell D9 | p3: three searches + templates (final) | 144 | 72/144 (50%) | 2.46e-13 | 9/144 (6%) | 63 | 8 of 12 | 0.060 | 0.124 | 0.153 | 0.417 |
| inside the class, cell het | control-function spline (assumes the condition) | 144 | 51/144 (35%) | 8.88e-16 | 0/144 (0%) | 93 | 7 of 12 | 0.258 | 0.258 | 0.724 | 0.724 |
| inside the class, cell het | p3: three searches + templates (final) | 144 | 10/144 (7%) | 1.85e-15 | 83/144 (58%) | 51 | 1 of 12 | 0.258 | 0.099 | 0.724 | 0.394 |

## 3. By law

| Law | Family | N | Median error: p3 | b | penalized sieve | p3 closer than b | b closer | Ties | p3 closer than the penalized sieve | Amended positive (coded) | of which within 0.2 | Amended positive (stable) | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p18_wave_025 | wave | 36 | 0.068 | 0.067 | 0.112 | 4 | 29 | 3 | 30/36 (83%) | 22 | 22/22 (100%) | 22 | 22/22 (100%) |
| p18_wave_050 | wave | 36 | 0.087 | 0.197 | 0.111 | 35 | 1 | 0 | 25/36 (69%) | 33 | 33/33 (100%) | 33 | 33/33 (100%) |
| p18_wave_100 | wave | 36 | 0.132 | 0.142 | 0.211 | 30 | 5 | 1 | 32/36 (89%) | 0 | – | 0 | – |
| p18_wave_150 | wave | 36 | 0.185 | 0.201 | 0.139 | 12 | 5 | 19 | 9/36 (25%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |
| p18_step_1 | step | 36 | 0.488 | 0.621 | 0.367 | 31 | 5 | 0 | 6/36 (17%) | 0 | – | 0 | – |
| p18_step_2 | step | 36 | 0.330 | 0.620 | 0.228 | 36 | 0 | 0 | 6/36 (17%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |
| p18_step_3 | step | 36 | 0.134 | 0.133 | 0.125 | 22 | 13 | 1 | 16/36 (44%) | 22 | 22/22 (100%) | 23 | 23/23 (100%) |
| p18_step_4 | step | 36 | 0.351 | 0.699 | 0.224 | 36 | 0 | 0 | 12/36 (33%) | 1 | 0/1 (0%) | 1 | 0/1 (0%) |
| p18_level_1 | level | 36 | 0.252 | 0.667 | 0.333 | 33 | 0 | 3 | 25/36 (69%) | 0 | – | 0 | – |
| p18_level_2 | level | 36 | 0.444 | 0.539 | 0.331 | 24 | 5 | 7 | 9/36 (25%) | 0 | – | 0 | – |
| p18_level_3 | level | 36 | 0.326 | 1.143 | 0.337 | 36 | 0 | 0 | 20/36 (56%) | 1 | 0/1 (0%) | 1 | 0/1 (0%) |
| p18_level_4 | level | 36 | 0.407 | 1.030 | 0.549 | 31 | 1 | 4 | 24/36 (67%) | 0 | – | 0 | – |
| p18_bump_1 | bump | 36 | 0.145 | 0.250 | 0.148 | 32 | 1 | 3 | 18/36 (50%) | 9 | 8/9 (89%) | 9 | 8/9 (89%) |
| p18_bump_2 | bump | 36 | 0.200 | 0.198 | 0.133 | 6 | 24 | 6 | 8/36 (22%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |
| p18_bump_3 | bump | 36 | 0.482 | 0.481 | 0.385 | 12 | 19 | 5 | 3/36 (8%) | 0 | – | 0 | – |
| p18_bump_4 | bump | 36 | 0.296 | 0.295 | 0.282 | 11 | 24 | 1 | 16/36 (44%) | 18 | 0/18 (0%) | 18 | 0/18 (0%) |
| p18_xwave_1 | xwave | 36 | 0.693 | 0.656 | 0.517 | 2 | 13 | 21 | 7/36 (19%) | 0 | – | 0 | – |
| p18_xwave_2 | xwave | 36 | 0.469 | 0.509 | 0.496 | 18 | 1 | 17 | 20/36 (56%) | 0 | – | 0 | – |
| p18_xwave_3 | xwave | 36 | 0.649 | 0.663 | 0.539 | 14 | 6 | 16 | 13/36 (36%) | 0 | – | 0 | – |
| p18_xwave_4 | xwave | 36 | 0.572 | 0.589 | 0.495 | 8 | 4 | 24 | 9/36 (25%) | 0 | – | 0 | – |
| p18_g01 | random | 36 | 0.012 | 0.122 | 0.363 | 35 | 0 | 1 | 36/36 (100%) | 34 | 34/34 (100%) | 34 | 34/34 (100%) |
| p18_g02 | random | 36 | 0.243 | 0.248 | 0.220 | 6 | 4 | 26 | 17/36 (47%) | 2 | 1/2 (50%) | 1 | 1/1 (100%) |
| p18_g03 | random | 36 | 0.379 | 0.542 | 0.246 | 26 | 3 | 7 | 14/36 (39%) | 0 | – | 0 | – |
| p18_g04 | random | 36 | 0.021 | 0.094 | 0.121 | 30 | 5 | 1 | 34/36 (94%) | 30 | 30/30 (100%) | 30 | 30/30 (100%) |
| p18_g05 | random | 36 | 0.500 | 0.498 | 0.496 | 3 | 3 | 30 | 20/36 (56%) | 0 | – | 0 | – |
| p18_g06 | random | 36 | 0.056 | 0.044 | 0.443 | 1 | 9 | 26 | 36/36 (100%) | 25 | 24/25 (96%) | 25 | 24/25 (96%) |
| p18_g07 | random | 36 | 0.128 | 0.118 | 0.138 | 2 | 28 | 6 | 21/36 (58%) | 16 | 16/16 (100%) | 16 | 16/16 (100%) |
| p18_g08 | random | 36 | 0.251 | 0.402 | 0.252 | 28 | 1 | 7 | 19/36 (53%) | 3 | 0/3 (0%) | 3 | 0/3 (0%) |
| log | textbook | 36 | 0.011 | 0.011 | 0.083 | 8 | 3 | 25 | 36/36 (100%) | 32 | 32/32 (100%) | 32 | 32/32 (100%) |
| power | textbook | 36 | 0.012 | 0.012 | 0.237 | 4 | 2 | 30 | 36/36 (100%) | 31 | 31/31 (100%) | 31 | 31/31 (100%) |
| kink | textbook | 36 | 0.189 | 0.184 | 0.485 | 5 | 19 | 12 | 36/36 (100%) | 8 | 8/8 (100%) | 8 | 8/8 (100%) |
| saturation | textbook | 36 | 0.059 | 0.059 | 0.100 | 0 | 0 | 36 | 25/36 (69%) | 0 | – | 0 | – |

## 4. The verdict as a selective prediction

| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Runs within 0.2 | of which the verdict is withheld |
|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | report alone | 720 | 203/720 (28%) | 46/203 (23%) | 129/203 (64%) | 19 of 20 | 37.5% | 231 | 102/231 (44%) |
| outside the class | p3 | amended, check as coded | 720 | 109/720 (15%) | 43/109 (39%) | 88/109 (81%) | 10 of 20 | 68.9% | 231 | 143/231 (62%) |
| outside the class | p3 | amended, stable check | 720 | 110/720 (15%) | 43/110 (39%) | 89/110 (81%) | 10 of 20 | 68.9% | 231 | 142/231 (61%) |
| outside the class | c1 | report alone | 720 | 236/720 (33%) | 35/236 (15%) | 116/236 (49%) | 19 of 20 | 29.4% | 216 | 100/216 (46%) |
| outside the class | c1 | amended, check as coded | 720 | 100/720 (14%) | 32/100 (32%) | 78/100 (78%) | 10 of 20 | 69.1% | 216 | 138/216 (64%) |
| outside the class | c1 | amended, stable check | 720 | 100/720 (14%) | 32/100 (32%) | 78/100 (78%) | 9 of 20 | 65.7% | 216 | 138/216 (64%) |
| inside the class | p3 | report alone | 432 | 213/432 (49%) | 164/213 (77%) | 194/213 (91%) | 11 of 12 | 73.4% | 288 | 94/288 (33%) |
| inside the class | p3 | amended, check as coded | 432 | 181/432 (42%) | 155/181 (86%) | 176/181 (97%) | 9 of 12 | 82.9% | 288 | 112/288 (39%) |
| inside the class | p3 | amended, stable check | 432 | 180/432 (42%) | 155/180 (86%) | 176/180 (98%) | 9 of 12 | 88.4% | 288 | 112/288 (39%) |
| inside the class | c1 | report alone | 432 | 212/432 (49%) | 153/212 (72%) | 190/212 (90%) | 11 of 12 | 71.4% | 282 | 92/282 (33%) |
| inside the class | c1 | amended, check as coded | 432 | 167/432 (39%) | 140/167 (84%) | 164/167 (98%) | 9 of 12 | 82.9% | 282 | 118/282 (42%) |
| inside the class | c1 | amended, stable check | 432 | 166/432 (38%) | 140/166 (84%) | 164/166 (99%) | 9 of 12 | 88.4% | 282 | 118/282 (42%) |
| outside the class, cell strong | p3 | report alone | 240 | 74/240 (31%) | 21/74 (28%) | 47/74 (64%) | 14 of 20 | 45.1% | 75 | 28/75 (37%) |
| outside the class, cell strong | p3 | amended, check as coded | 240 | 48/240 (20%) | 21/48 (44%) | 37/48 (77%) | 6 of 20 | 63.3% | 75 | 38/75 (51%) |
| outside the class, cell strong | p3 | amended, stable check | 240 | 49/240 (20%) | 21/49 (43%) | 38/49 (78%) | 6 of 20 | 63.3% | 75 | 37/75 (49%) |
| outside the class, cell strong | c1 | report alone | 240 | 80/240 (33%) | 16/80 (20%) | 42/80 (52%) | 15 of 20 | 34.0% | 70 | 28/70 (40%) |
| outside the class, cell strong | c1 | amended, check as coded | 240 | 46/240 (19%) | 16/46 (35%) | 34/46 (74%) | 8 of 20 | 60.4% | 70 | 36/70 (51%) |
| outside the class, cell strong | c1 | amended, stable check | 240 | 46/240 (19%) | 16/46 (35%) | 34/46 (74%) | 7 of 20 | 54.8% | 70 | 36/70 (51%) |
| outside the class, cell D9 | p3 | report alone | 240 | 62/240 (26%) | 17/62 (27%) | 44/62 (71%) | 14 of 20 | 53.0% | 80 | 36/80 (45%) |
| outside the class, cell D9 | p3 | amended, check as coded | 240 | 46/240 (19%) | 17/46 (37%) | 36/46 (78%) | 9 of 20 | 77.8% | 80 | 44/80 (55%) |
| outside the class, cell D9 | p3 | amended, stable check | 240 | 46/240 (19%) | 17/46 (37%) | 36/46 (78%) | 9 of 20 | 77.8% | 80 | 44/80 (55%) |
| outside the class, cell D9 | c1 | report alone | 240 | 74/240 (31%) | 13/74 (18%) | 41/74 (55%) | 16 of 20 | 39.1% | 77 | 36/77 (47%) |
| outside the class, cell D9 | c1 | amended, check as coded | 240 | 41/240 (17%) | 13/41 (32%) | 31/41 (76%) | 6 of 20 | 83.3% | 77 | 46/77 (60%) |
| outside the class, cell D9 | c1 | amended, stable check | 240 | 41/240 (17%) | 13/41 (32%) | 31/41 (76%) | 6 of 20 | 83.3% | 77 | 46/77 (60%) |
| outside the class, cell het | p3 | report alone | 240 | 67/240 (28%) | 8/67 (12%) | 38/67 (57%) | 15 of 20 | 47.1% | 76 | 38/76 (50%) |
| outside the class, cell het | p3 | amended, check as coded | 240 | 15/240 (6%) | 5/15 (33%) | 15/15 (100%) | 3 of 20 | 100.0% | 76 | 61/76 (80%) |
| outside the class, cell het | p3 | amended, stable check | 240 | 15/240 (6%) | 5/15 (33%) | 15/15 (100%) | 3 of 20 | 100.0% | 76 | 61/76 (80%) |
| outside the class, cell het | c1 | report alone | 240 | 82/240 (34%) | 6/82 (7%) | 33/82 (40%) | 18 of 20 | 31.3% | 69 | 36/69 (52%) |
| outside the class, cell het | c1 | amended, check as coded | 240 | 13/240 (5%) | 3/13 (23%) | 13/13 (100%) | 3 of 20 | 100.0% | 69 | 56/69 (81%) |
| outside the class, cell het | c1 | amended, stable check | 240 | 13/240 (5%) | 3/13 (23%) | 13/13 (100%) | 3 of 20 | 100.0% | 69 | 56/69 (81%) |
| inside the class, cell strong | p3 | report alone | 144 | 73/144 (51%) | 52/73 (71%) | 68/73 (93%) | 10 of 12 | 86.1% | 99 | 31/99 (31%) |
| inside the class, cell strong | p3 | amended, check as coded | 144 | 67/144 (47%) | 52/67 (78%) | 65/67 (97%) | 9 of 12 | 87.3% | 99 | 34/99 (34%) |
| inside the class, cell strong | p3 | amended, stable check | 144 | 67/144 (47%) | 52/67 (78%) | 65/67 (97%) | 9 of 12 | 87.3% | 99 | 34/99 (34%) |
| inside the class, cell strong | c1 | report alone | 144 | 70/144 (49%) | 46/70 (66%) | 64/70 (91%) | 10 of 12 | 76.1% | 95 | 31/95 (33%) |
| inside the class, cell strong | c1 | amended, check as coded | 144 | 63/144 (44%) | 46/63 (73%) | 62/63 (98%) | 8 of 12 | 98.2% | 95 | 33/95 (35%) |
| inside the class, cell strong | c1 | amended, stable check | 144 | 63/144 (44%) | 46/63 (73%) | 62/63 (98%) | 8 of 12 | 98.2% | 95 | 33/95 (35%) |
| inside the class, cell D9 | p3 | report alone | 144 | 69/144 (48%) | 54/69 (78%) | 63/69 (91%) | 9 of 12 | 73.6% | 97 | 34/97 (35%) |
| inside the class, cell D9 | p3 | amended, check as coded | 144 | 63/144 (44%) | 54/63 (86%) | 61/63 (97%) | 8 of 12 | 87.5% | 97 | 36/97 (37%) |
| inside the class, cell D9 | p3 | amended, stable check | 144 | 63/144 (44%) | 54/63 (86%) | 61/63 (97%) | 8 of 12 | 87.5% | 97 | 36/97 (37%) |
| inside the class, cell D9 | c1 | report alone | 144 | 66/144 (46%) | 50/66 (76%) | 59/66 (89%) | 9 of 12 | 71.6% | 96 | 37/96 (39%) |
| inside the class, cell D9 | c1 | amended, check as coded | 144 | 58/144 (40%) | 50/58 (86%) | 57/58 (98%) | 8 of 12 | 87.5% | 96 | 39/96 (41%) |
| inside the class, cell D9 | c1 | amended, stable check | 144 | 58/144 (40%) | 50/58 (86%) | 57/58 (98%) | 8 of 12 | 87.5% | 96 | 39/96 (41%) |
| inside the class, cell het | p3 | report alone | 144 | 71/144 (49%) | 58/71 (82%) | 63/71 (89%) | 11 of 12 | 68.2% | 92 | 29/92 (32%) |
| inside the class, cell het | p3 | amended, check as coded | 144 | 51/144 (35%) | 49/51 (96%) | 50/51 (98%) | 7 of 12 | 85.7% | 92 | 42/92 (46%) |
| inside the class, cell het | p3 | amended, stable check | 144 | 50/144 (35%) | 49/50 (98%) | 50/50 (100%) | 6 of 12 | 100.0% | 92 | 42/92 (46%) |
| inside the class, cell het | c1 | report alone | 144 | 76/144 (53%) | 57/76 (75%) | 67/76 (88%) | 11 of 12 | 77.3% | 91 | 24/91 (26%) |
| inside the class, cell het | c1 | amended, check as coded | 144 | 46/144 (32%) | 44/46 (96%) | 45/46 (98%) | 7 of 12 | 85.7% | 91 | 46/91 (51%) |
| inside the class, cell het | c1 | amended, stable check | 144 | 45/144 (31%) | 44/45 (98%) | 45/45 (100%) | 6 of 12 | 100.0% | 91 | 46/91 (51%) |
| family wave | p3 | report alone | 144 | 87/144 (60%) | 46/87 (53%) | 81/87 (93%) | 4 of 4 | 90.8% | 129 | 48/129 (37%) |
| family wave | p3 | amended, check as coded | 144 | 56/144 (39%) | 43/56 (77%) | 56/56 (100%) | 3 of 4 | 100.0% | 129 | 73/129 (57%) |
| family wave | p3 | amended, stable check | 144 | 56/144 (39%) | 43/56 (77%) | 56/56 (100%) | 3 of 4 | 100.0% | 129 | 73/129 (57%) |
| family wave | c1 | report alone | 144 | 78/144 (54%) | 35/78 (45%) | 70/78 (90%) | 4 of 4 | 88.1% | 126 | 56/126 (44%) |
| family wave | c1 | amended, check as coded | 144 | 47/144 (33%) | 32/47 (68%) | 47/47 (100%) | 4 of 4 | 100.0% | 126 | 79/126 (63%) |
| family wave | c1 | amended, stable check | 144 | 46/144 (32%) | 32/46 (70%) | 46/46 (100%) | 3 of 4 | 100.0% | 126 | 80/126 (63%) |
| family step | p3 | report alone | 144 | 32/144 (22%) | 0/32 (0%) | 30/32 (94%) | 4 of 4 | 50.0% | 48 | 18/48 (38%) |
| family step | p3 | amended, check as coded | 144 | 24/144 (17%) | 0/24 (0%) | 23/24 (96%) | 3 of 4 | 66.7% | 48 | 25/48 (52%) |
| family step | p3 | amended, stable check | 144 | 25/144 (17%) | 0/25 (0%) | 24/25 (96%) | 3 of 4 | 66.7% | 48 | 24/48 (50%) |
| family step | c1 | report alone | 144 | 38/144 (26%) | 0/38 (0%) | 26/38 (68%) | 4 of 4 | 25.0% | 40 | 14/40 (35%) |
| family step | c1 | amended, check as coded | 144 | 20/144 (14%) | 0/20 (0%) | 20/20 (100%) | 1 of 4 | 100.0% | 40 | 20/40 (50%) |
| family step | c1 | amended, stable check | 144 | 21/144 (15%) | 0/21 (0%) | 21/21 (100%) | 1 of 4 | 100.0% | 40 | 19/40 (48%) |
| family level | p3 | report alone | 144 | 8/144 (6%) | 0/8 (0%) | 1/8 (12%) | 4 of 4 | 8.3% | 12 | 11/12 (92%) |
| family level | p3 | amended, check as coded | 144 | 1/144 (1%) | 0/1 (0%) | 0/1 (0%) | 1 of 4 | 0.0% | 12 | 12/12 (100%) |
| family level | p3 | amended, stable check | 144 | 1/144 (1%) | 0/1 (0%) | 0/1 (0%) | 1 of 4 | 0.0% | 12 | 12/12 (100%) |
| family level | c1 | report alone | 144 | 22/144 (15%) | 0/22 (0%) | 0/22 (0%) | 4 of 4 | 0.0% | 9 | 9/9 (100%) |
| family level | c1 | amended, check as coded | 144 | 2/144 (1%) | 0/2 (0%) | 0/2 (0%) | 2 of 4 | 0.0% | 9 | 9/9 (100%) |
| family level | c1 | amended, stable check | 144 | 2/144 (1%) | 0/2 (0%) | 0/2 (0%) | 2 of 4 | 0.0% | 9 | 9/9 (100%) |
| family bump | p3 | report alone | 144 | 70/144 (49%) | 0/70 (0%) | 17/70 (24%) | 4 of 4 | 29.2% | 42 | 25/42 (60%) |
| family bump | p3 | amended, check as coded | 144 | 28/144 (19%) | 0/28 (0%) | 9/28 (32%) | 3 of 4 | 63.0% | 42 | 33/42 (79%) |
| family bump | p3 | amended, stable check | 144 | 28/144 (19%) | 0/28 (0%) | 9/28 (32%) | 3 of 4 | 63.0% | 42 | 33/42 (79%) |
| family bump | c1 | report alone | 144 | 85/144 (59%) | 0/85 (0%) | 20/85 (24%) | 4 of 4 | 26.7% | 41 | 21/41 (51%) |
| family bump | c1 | amended, check as coded | 144 | 31/144 (22%) | 0/31 (0%) | 11/31 (35%) | 3 of 4 | 63.6% | 41 | 30/41 (73%) |
| family bump | c1 | amended, stable check | 144 | 31/144 (22%) | 0/31 (0%) | 11/31 (35%) | 3 of 4 | 63.6% | 41 | 30/41 (73%) |
| family xwave | p3 | report alone | 144 | 6/144 (4%) | 0/6 (0%) | 0/6 (0%) | 3 of 4 | 0.0% | 0 | – |
| family xwave | p3 | amended, check as coded | 144 | 0/144 (0%) | – | – | 0 of 4 | – | 0 | – |
| family xwave | p3 | amended, stable check | 144 | 0/144 (0%) | – | – | 0 of 4 | – | 0 | – |
| family xwave | c1 | report alone | 144 | 13/144 (9%) | 0/13 (0%) | 0/13 (0%) | 3 of 4 | 0.0% | 0 | – |
| family xwave | c1 | amended, check as coded | 144 | 0/144 (0%) | – | – | 0 of 4 | – | 0 | – |
| family xwave | c1 | amended, stable check | 144 | 0/144 (0%) | – | – | 0 of 4 | – | 0 | – |
| family textbook | p3 | report alone | 144 | 95/144 (66%) | 77/95 (81%) | 84/95 (88%) | 4 of 4 | 77.9% | 123 | 39/123 (32%) |
| family textbook | p3 | amended, check as coded | 144 | 71/144 (49%) | 70/71 (99%) | 71/71 (100%) | 3 of 4 | 100.0% | 123 | 52/123 (42%) |
| family textbook | p3 | amended, stable check | 144 | 71/144 (49%) | 70/71 (99%) | 71/71 (100%) | 3 of 4 | 100.0% | 123 | 52/123 (42%) |
| family textbook | c1 | report alone | 144 | 96/144 (67%) | 77/96 (80%) | 83/96 (86%) | 4 of 4 | 76.4% | 123 | 40/123 (33%) |
| family textbook | c1 | amended, check as coded | 144 | 67/144 (47%) | 66/67 (99%) | 67/67 (100%) | 3 of 4 | 100.0% | 123 | 56/123 (46%) |
| family textbook | c1 | amended, stable check | 144 | 67/144 (47%) | 66/67 (99%) | 67/67 (100%) | 3 of 4 | 100.0% | 123 | 56/123 (46%) |
| family random | p3 | report alone | 288 | 118/288 (41%) | 87/118 (74%) | 110/118 (93%) | 7 of 8 | 70.9% | 165 | 55/165 (33%) |
| family random | p3 | amended, check as coded | 288 | 110/288 (38%) | 85/110 (77%) | 105/110 (95%) | 6 of 8 | 74.3% | 165 | 60/165 (36%) |
| family random | p3 | amended, stable check | 288 | 109/288 (38%) | 85/109 (78%) | 105/109 (96%) | 6 of 8 | 82.7% | 165 | 60/165 (36%) |
| family random | c1 | report alone | 288 | 116/288 (40%) | 76/116 (66%) | 107/116 (92%) | 7 of 8 | 68.5% | 159 | 52/159 (33%) |
| family random | c1 | amended, check as coded | 288 | 100/288 (35%) | 74/100 (74%) | 97/100 (97%) | 6 of 8 | 74.3% | 159 | 62/159 (39%) |
| family random | c1 | amended, stable check | 288 | 99/288 (34%) | 74/99 (75%) | 97/99 (98%) | 6 of 8 | 82.7% | 159 | 62/159 (39%) |

The check as coded against the stable check, on the runs with a concordant guarded report:

| Runs | Set | Report concordant | Passed by both | by the coded check only | by the stable check only | by neither | Stable check not computed | Largest absolute difference of the two deviations (finite ones) |
|---|---|---|---|---|---|---|---|---|
| outside the class | c1 | 236 | 99 | 1 | 1 | 135 | 0 | 0.071 |
| outside the class | p3 | 203 | 109 | 0 | 1 | 93 | 0 | 0.054 |
| outside the class | b | 283 | 78 | 1 | 6 | 198 | 0 | 0.042 |
| outside the class | s3only | 215 | 110 | 0 | 0 | 105 | 0 | 0.054 |
| inside the class | c1 | 212 | 166 | 1 | 0 | 45 | 0 | 0.076 |
| inside the class | p3 | 213 | 180 | 1 | 0 | 32 | 0 | 0.084 |
| inside the class | b | 199 | 146 | 1 | 0 | 52 | 0 | 0.008 |
| inside the class | s3only | 232 | 185 | 2 | 0 | 45 | 0 | 0.084 |
| inside the class | o | 221 | 186 | 1 | 0 | 34 | 0 | 0.084 |

## 5. Laws inside the class: the true form

"True form" is the test of `symiv.recovery.form_recovered` without the bound on the number of constants; "with the bound" adds that the candidate has no more constants than the law. Set o holds the true form by construction; the textbook laws are on the menu of templates.

| Runs | Set | N | A candidate has the true form | with the bound | The selected formula has the true form | with the bound | Selected within 0.1 | within 0.2 | Smallest error among the candidates: median |
|---|---|---|---|---|---|---|---|---|---|
| inside the class | c1 | 432 | 193/432 (45%) | 181/432 (42%) | 142/432 (33%) | 134/432 (31%) | 201/432 (47%) | 282/432 (65%) | 0.043 |
| inside the class | p3 | 432 | 217/432 (50%) | 196/432 (45%) | 159/432 (37%) | 147/432 (34%) | 209/432 (48%) | 288/432 (67%) | 0.037 |
| inside the class | b | 432 | 144/432 (33%) | 144/432 (33%) | 114/432 (26%) | 114/432 (26%) | 184/432 (43%) | 264/432 (61%) | 0.073 |
| inside the class | s3only | 432 | 162/432 (38%) | 131/432 (30%) | 130/432 (30%) | 115/432 (27%) | 186/432 (43%) | 283/432 (66%) | 0.084 |
| inside the class | o | 432 | 432/432 (100%) | 432/432 (100%) | 246/432 (57%) | 243/432 (56%) | 257/432 (59%) | 338/432 (78%) | 0.031 |
| family textbook | c1 | 144 | 144/144 (100%) | 144/144 (100%) | 107/144 (74%) | 105/144 (73%) | 106/144 (74%) | 123/144 (85%) | 0.021 |
| family textbook | p3 | 144 | 144/144 (100%) | 144/144 (100%) | 107/144 (74%) | 105/144 (73%) | 106/144 (74%) | 123/144 (85%) | 0.020 |
| family textbook | b | 144 | 144/144 (100%) | 144/144 (100%) | 114/144 (79%) | 114/144 (79%) | 112/144 (78%) | 127/144 (88%) | 0.021 |
| family textbook | s3only | 144 | 89/144 (62%) | 79/144 (55%) | 77/144 (53%) | 72/144 (50%) | 80/144 (56%) | 110/144 (76%) | 0.030 |
| family textbook | o | 144 | 144/144 (100%) | 144/144 (100%) | 107/144 (74%) | 105/144 (73%) | 106/144 (74%) | 123/144 (85%) | 0.020 |
| family random | c1 | 288 | 49/288 (17%) | 37/288 (13%) | 35/288 (12%) | 29/288 (10%) | 95/288 (33%) | 159/288 (55%) | 0.103 |
| family random | p3 | 288 | 73/288 (25%) | 52/288 (18%) | 52/288 (18%) | 42/288 (15%) | 103/288 (36%) | 165/288 (57%) | 0.075 |
| family random | b | 288 | 0/288 (0%) | 0/288 (0%) | 0/288 (0%) | 0/288 (0%) | 72/288 (25%) | 137/288 (48%) | 0.150 |
| family random | s3only | 288 | 73/288 (25%) | 52/288 (18%) | 53/288 (18%) | 43/288 (15%) | 106/288 (37%) | 173/288 (60%) | 0.111 |
| family random | o | 288 | 288/288 (100%) | 288/288 (100%) | 139/288 (48%) | 138/288 (48%) | 151/288 (52%) | 215/288 (75%) | 0.037 |
| random laws, cell strong | c1 | 96 | 8/96 (8%) | 5/96 (5%) | 4/96 (4%) | 4/96 (4%) | 30/96 (31%) | 55/96 (57%) | 0.109 |
| random laws, cell strong | p3 | 96 | 19/96 (20%) | 12/96 (12%) | 11/96 (11%) | 10/96 (10%) | 35/96 (36%) | 59/96 (61%) | 0.078 |
| random laws, cell strong | b | 96 | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 24/96 (25%) | 49/96 (51%) | 0.129 |
| random laws, cell strong | s3only | 96 | 19/96 (20%) | 12/96 (12%) | 11/96 (11%) | 10/96 (10%) | 36/96 (38%) | 61/96 (64%) | 0.106 |
| random laws, cell strong | o | 96 | 96/96 (100%) | 96/96 (100%) | 46/96 (48%) | 46/96 (48%) | 50/96 (52%) | 74/96 (77%) | 0.037 |
| random laws, cell D9 | c1 | 96 | 19/96 (20%) | 13/96 (14%) | 13/96 (14%) | 9/96 (9%) | 32/96 (33%) | 56/96 (58%) | 0.122 |
| random laws, cell D9 | p3 | 96 | 25/96 (26%) | 15/96 (16%) | 19/96 (20%) | 11/96 (11%) | 34/96 (35%) | 57/96 (59%) | 0.101 |
| random laws, cell D9 | b | 96 | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 27/96 (28%) | 49/96 (51%) | 0.137 |
| random laws, cell D9 | s3only | 96 | 25/96 (26%) | 15/96 (16%) | 20/96 (21%) | 12/96 (12%) | 35/96 (36%) | 61/96 (64%) | 0.109 |
| random laws, cell D9 | o | 96 | 96/96 (100%) | 96/96 (100%) | 42/96 (44%) | 42/96 (44%) | 49/96 (51%) | 71/96 (74%) | 0.045 |
| random laws, cell het | c1 | 96 | 22/96 (23%) | 19/96 (20%) | 18/96 (19%) | 16/96 (17%) | 33/96 (34%) | 48/96 (50%) | 0.075 |
| random laws, cell het | p3 | 96 | 29/96 (30%) | 25/96 (26%) | 22/96 (23%) | 21/96 (22%) | 34/96 (35%) | 49/96 (51%) | 0.053 |
| random laws, cell het | b | 96 | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 0/96 (0%) | 21/96 (22%) | 39/96 (41%) | 0.153 |
| random laws, cell het | s3only | 96 | 29/96 (30%) | 25/96 (26%) | 22/96 (23%) | 21/96 (22%) | 35/96 (36%) | 51/96 (53%) | 0.126 |
| random laws, cell het | o | 96 | 96/96 (100%) | 96/96 (100%) | 51/96 (53%) | 50/96 (52%) | 52/96 (54%) | 70/96 (73%) | 0.032 |

Where the selected formula of p3 comes from:

| Runs | N | Selected from a search and not a template | Selected formula in s1 | s2 | s3 | Median candidates |
|---|---|---|---|---|---|---|
| outside the class | 720 | 595/720 (83%) | 265/720 (37%) | 209/720 (29%) | 175/720 (24%) | 37.000 |
| inside the class | 432 | 281/432 (65%) | 142/432 (33%) | 92/432 (21%) | 47/432 (11%) | 35.000 |

## 6. The elasticity

The elasticity d log f / d log x by a central difference of log f in log x with step 0.01, at the sample quartiles of x. A point is skipped for the law where the law is not positive on the window or f0(x) <= 0.1 sd(f0); where the law's elasticity is defined, an estimate is skipped where it is not finite or not positive on the window. The error is the absolute difference of the two elasticities. A hybrid is the estimate it selects.

| Runs | Point | Runs with a record | Skipped for the law | Law's elasticity defined: N | median of its absolute value |
|---|---|---|---|---|---|
| outside the class | 25% of x | 720 | 396/720 (55%) | 324 | 0.076 |
| outside the class | 50% of x | 720 | 224/720 (31%) | 496 | 1.156 |
| outside the class | 75% of x | 720 | 181/720 (25%) | 539 | 1.253 |
| outside the class | three points pooled | 720 | 801/2160 (37%) | 1359 | 0.968 |
| inside the class | 25% of x | 432 | 144/432 (33%) | 288 | 0.572 |
| inside the class | 50% of x | 432 | 119/432 (28%) | 313 | 0.585 |
| inside the class | 75% of x | 432 | 146/432 (34%) | 286 | 0.322 |
| inside the class | three points pooled | 432 | 409/1296 (32%) | 887 | 0.585 |
| outside the class, cell strong | 25% of x | 240 | 132/240 (55%) | 108 | 0.071 |
| outside the class, cell strong | 50% of x | 240 | 74/240 (31%) | 166 | 1.143 |
| outside the class, cell strong | 75% of x | 240 | 60/240 (25%) | 180 | 1.271 |
| outside the class, cell strong | three points pooled | 240 | 266/720 (37%) | 454 | 1.006 |
| outside the class, cell D9 | 25% of x | 240 | 132/240 (55%) | 108 | 0.080 |
| outside the class, cell D9 | 50% of x | 240 | 77/240 (32%) | 163 | 1.137 |
| outside the class, cell D9 | 75% of x | 240 | 61/240 (25%) | 179 | 1.252 |
| outside the class, cell D9 | three points pooled | 240 | 270/720 (38%) | 450 | 0.960 |
| outside the class, cell het | 25% of x | 240 | 132/240 (55%) | 108 | 0.077 |
| outside the class, cell het | 50% of x | 240 | 73/240 (30%) | 167 | 1.172 |
| outside the class, cell het | 75% of x | 240 | 60/240 (25%) | 180 | 1.244 |
| outside the class, cell het | three points pooled | 240 | 265/720 (37%) | 455 | 0.959 |
| inside the class, cell strong | 25% of x | 144 | 48/144 (33%) | 96 | 0.572 |
| inside the class, cell strong | 50% of x | 144 | 40/144 (28%) | 104 | 0.586 |
| inside the class, cell strong | 75% of x | 144 | 49/144 (34%) | 95 | 0.319 |
| inside the class, cell strong | three points pooled | 144 | 137/432 (32%) | 295 | 0.585 |
| inside the class, cell D9 | 25% of x | 144 | 48/144 (33%) | 96 | 0.557 |
| inside the class, cell D9 | 50% of x | 144 | 40/144 (28%) | 104 | 0.587 |
| inside the class, cell D9 | 75% of x | 144 | 48/144 (33%) | 96 | 0.458 |
| inside the class, cell D9 | three points pooled | 144 | 136/432 (31%) | 296 | 0.587 |
| inside the class, cell het | 25% of x | 144 | 48/144 (33%) | 96 | 0.564 |
| inside the class, cell het | 50% of x | 144 | 39/144 (27%) | 105 | 0.585 |
| inside the class, cell het | 75% of x | 144 | 49/144 (34%) | 95 | 0.310 |
| inside the class, cell het | three points pooled | 144 | 136/432 (31%) | 296 | 0.584 |

| Runs | Point | Estimator | Points with the law's elasticity defined | Estimate skipped | N | Median absolute error | 90th pct | Within 0.1 | Within 0.25 |
|---|---|---|---|---|---|---|---|---|---|
| outside the class | 50% of x | p3: three searches + templates (final) | 496 | 55/496 (11%) | 441 | 0.996 | 10.147 | 52/441 (12%) | 103/441 (23%) |
| outside the class | 50% of x | c1: one search + templates | 496 | 56/496 (11%) | 440 | 0.996 | 10.626 | 50/440 (11%) | 96/440 (22%) |
| outside the class | 50% of x | b: templates alone | 496 | 29/496 (6%) | 467 | 1.162 | 13.427 | 30/467 (6%) | 72/467 (15%) |
| outside the class | 50% of x | s3only: three searches, no templates | 496 | 56/496 (11%) | 440 | 0.928 | 11.633 | 46/440 (10%) | 105/440 (24%) |
| outside the class | 50% of x | sr: PySR's pick, squared error | 496 | 97/496 (20%) | 399 | 1.385 | 28.175 | 35/399 (9%) | 72/399 (18%) |
| outside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 496 | 45/496 (9%) | 451 | 1.041 | 6.119 | 24/451 (5%) | 81/451 (18%) |
| outside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 496 | 50/496 (10%) | 446 | 0.718 | 7.363 | 25/446 (6%) | 63/446 (14%) |
| outside the class | 50% of x | h_pen_st: the same with the stable check | 496 | 45/496 (9%) | 451 | 1.041 | 6.119 | 24/451 (5%) | 81/451 (18%) |
| outside the class | 50% of x | h_cf_st: the same with the stable check | 496 | 50/496 (10%) | 446 | 0.718 | 7.363 | 25/446 (6%) | 63/446 (14%) |
| outside the class | 50% of x | cross-validated sieve | 496 | 22/496 (4%) | 474 | 1.022 | 7.268 | 29/474 (6%) | 58/474 (12%) |
| outside the class | 50% of x | penalized sieve | 496 | 30/496 (6%) | 466 | 1.085 | 5.393 | 25/466 (5%) | 81/466 (17%) |
| outside the class | 50% of x | kernel IV, tuned | 496 | 20/496 (4%) | 476 | 1.112 | 5.995 | 41/476 (9%) | 86/476 (18%) |
| outside the class | 50% of x | RKHS minimax | 496 | 22/496 (4%) | 474 | 0.948 | 5.265 | 47/474 (10%) | 88/474 (19%) |
| outside the class | 50% of x | control-function spline (assumes the condition) | 496 | 33/496 (7%) | 463 | 0.717 | 6.257 | 24/463 (5%) | 61/463 (13%) |
| outside the class | three points pooled | p3: three searches + templates (final) | 1359 | 66/1359 (5%) | 1293 | 0.431 | 4.163 | 201/1293 (16%) | 477/1293 (37%) |
| outside the class | three points pooled | c1: one search + templates | 1359 | 63/1359 (5%) | 1296 | 0.426 | 4.068 | 184/1296 (14%) | 461/1296 (36%) |
| outside the class | three points pooled | b: templates alone | 1359 | 29/1359 (2%) | 1330 | 0.542 | 4.947 | 128/1330 (10%) | 468/1330 (35%) |
| outside the class | three points pooled | s3only: three searches, no templates | 1359 | 67/1359 (5%) | 1292 | 0.420 | 4.260 | 219/1292 (17%) | 484/1292 (37%) |
| outside the class | three points pooled | sr: PySR's pick, squared error | 1359 | 118/1359 (9%) | 1241 | 0.505 | 4.567 | 160/1241 (13%) | 372/1241 (30%) |
| outside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 1359 | 66/1359 (5%) | 1293 | 0.681 | 4.427 | 112/1293 (9%) | 345/1293 (27%) |
| outside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 1359 | 50/1359 (4%) | 1309 | 0.398 | 2.833 | 184/1309 (14%) | 505/1309 (39%) |
| outside the class | three points pooled | h_pen_st: the same with the stable check | 1359 | 66/1359 (5%) | 1293 | 0.686 | 4.427 | 112/1293 (9%) | 346/1293 (27%) |
| outside the class | three points pooled | h_cf_st: the same with the stable check | 1359 | 50/1359 (4%) | 1309 | 0.398 | 2.833 | 183/1309 (14%) | 505/1309 (39%) |
| outside the class | three points pooled | cross-validated sieve | 1359 | 23/1359 (2%) | 1336 | 0.549 | 3.994 | 136/1336 (10%) | 349/1336 (26%) |
| outside the class | three points pooled | penalized sieve | 1359 | 51/1359 (4%) | 1308 | 0.742 | 4.427 | 125/1308 (10%) | 319/1308 (24%) |
| outside the class | three points pooled | kernel IV, tuned | 1359 | 20/1359 (1%) | 1339 | 0.461 | 3.638 | 152/1339 (11%) | 400/1339 (30%) |
| outside the class | three points pooled | RKHS minimax | 1359 | 33/1359 (2%) | 1326 | 0.573 | 3.647 | 138/1326 (10%) | 331/1326 (25%) |
| outside the class | three points pooled | control-function spline (assumes the condition) | 1359 | 33/1359 (2%) | 1326 | 0.400 | 2.833 | 231/1326 (17%) | 508/1326 (38%) |
| inside the class | 50% of x | p3: three searches + templates (final) | 313 | 0/313 (0%) | 313 | 0.045 | 0.362 | 180/313 (58%) | 253/313 (81%) |
| inside the class | 50% of x | c1: one search + templates | 313 | 0/313 (0%) | 313 | 0.072 | 0.365 | 167/313 (53%) | 254/313 (81%) |
| inside the class | 50% of x | b: templates alone | 313 | 0/313 (0%) | 313 | 0.093 | 0.377 | 161/313 (51%) | 268/313 (86%) |
| inside the class | 50% of x | s3only: three searches, no templates | 313 | 0/313 (0%) | 313 | 0.073 | 0.345 | 188/313 (60%) | 253/313 (81%) |
| inside the class | 50% of x | o: p3 + the true form | 313 | 0/313 (0%) | 313 | 0.027 | 0.365 | 205/313 (65%) | 258/313 (82%) |
| inside the class | 50% of x | sr: PySR's pick, squared error | 313 | 1/313 (0%) | 312 | 0.287 | 0.548 | 83/312 (27%) | 138/312 (44%) |
| inside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 313 | 4/313 (1%) | 309 | 0.107 | 0.979 | 148/309 (48%) | 206/309 (67%) |
| inside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 313 | 0/313 (0%) | 313 | 0.047 | 0.281 | 231/313 (74%) | 278/313 (89%) |
| inside the class | 50% of x | h_pen_st: the same with the stable check | 313 | 4/313 (1%) | 309 | 0.108 | 0.979 | 147/309 (48%) | 205/309 (66%) |
| inside the class | 50% of x | h_cf_st: the same with the stable check | 313 | 0/313 (0%) | 313 | 0.047 | 0.281 | 230/313 (73%) | 277/313 (88%) |
| inside the class | 50% of x | cross-validated sieve | 313 | 6/313 (2%) | 307 | 0.124 | 0.941 | 110/307 (36%) | 226/307 (74%) |
| inside the class | 50% of x | penalized sieve | 313 | 18/313 (6%) | 295 | 0.511 | 4.077 | 50/295 (17%) | 109/295 (37%) |
| inside the class | 50% of x | kernel IV, tuned | 313 | 7/313 (2%) | 306 | 0.149 | 0.541 | 107/306 (35%) | 197/306 (64%) |
| inside the class | 50% of x | RKHS minimax | 313 | 4/313 (1%) | 309 | 0.158 | 0.744 | 97/309 (31%) | 206/309 (67%) |
| inside the class | 50% of x | control-function spline (assumes the condition) | 313 | 1/313 (0%) | 312 | 0.079 | 0.357 | 182/312 (58%) | 256/312 (82%) |
| inside the class | three points pooled | p3: three searches + templates (final) | 887 | 0/887 (0%) | 887 | 0.043 | 0.324 | 563/887 (63%) | 752/887 (85%) |
| inside the class | three points pooled | c1: one search + templates | 887 | 0/887 (0%) | 887 | 0.048 | 0.326 | 561/887 (63%) | 751/887 (85%) |
| inside the class | three points pooled | b: templates alone | 887 | 0/887 (0%) | 887 | 0.063 | 0.355 | 558/887 (63%) | 752/887 (85%) |
| inside the class | three points pooled | s3only: three searches, no templates | 887 | 0/887 (0%) | 887 | 0.063 | 0.321 | 519/887 (59%) | 744/887 (84%) |
| inside the class | three points pooled | o: p3 + the true form | 887 | 0/887 (0%) | 887 | 0.023 | 0.298 | 626/887 (71%) | 774/887 (87%) |
| inside the class | three points pooled | sr: PySR's pick, squared error | 887 | 18/887 (2%) | 869 | 0.172 | 0.565 | 323/869 (37%) | 517/869 (59%) |
| inside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 887 | 13/887 (1%) | 874 | 0.095 | 1.155 | 451/874 (52%) | 606/874 (69%) |
| inside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 887 | 0/887 (0%) | 887 | 0.043 | 0.268 | 639/887 (72%) | 795/887 (90%) |
| inside the class | three points pooled | h_pen_st: the same with the stable check | 887 | 13/887 (1%) | 874 | 0.096 | 1.155 | 448/874 (51%) | 604/874 (69%) |
| inside the class | three points pooled | h_cf_st: the same with the stable check | 887 | 0/887 (0%) | 887 | 0.044 | 0.269 | 636/887 (72%) | 793/887 (89%) |
| inside the class | three points pooled | cross-validated sieve | 887 | 15/887 (2%) | 872 | 0.111 | 0.798 | 397/872 (46%) | 649/872 (74%) |
| inside the class | three points pooled | penalized sieve | 887 | 47/887 (5%) | 840 | 0.393 | 3.946 | 176/840 (21%) | 337/840 (40%) |
| inside the class | three points pooled | kernel IV, tuned | 887 | 10/887 (1%) | 877 | 0.134 | 0.684 | 355/877 (40%) | 611/877 (70%) |
| inside the class | three points pooled | RKHS minimax | 887 | 7/887 (1%) | 880 | 0.141 | 0.794 | 334/880 (38%) | 592/880 (67%) |
| inside the class | three points pooled | control-function spline (assumes the condition) | 887 | 1/887 (0%) | 886 | 0.083 | 0.479 | 491/886 (55%) | 725/886 (82%) |

p3 against each other estimator, at the points where both elasticities are defined:

| Runs | Point | Other | N | p3 closer | Sign test, p | Other closer | Equal | Median absolute error: p3 | other |
|---|---|---|---|---|---|---|---|---|---|
| outside the class | 50% of x | c1: one search + templates | 439 | 87/439 (20%) | 0.201 | 70/439 (16%) | 282 | 0.996 | 0.996 |
| outside the class | 50% of x | b: templates alone | 440 | 219/440 (50%) | 9.27e-11 | 103/440 (23%) | 118 | 0.996 | 1.111 |
| outside the class | 50% of x | s3only: three searches, no templates | 440 | 35/440 (8%) | 4.61e-05 | 79/440 (18%) | 326 | 0.996 | 0.928 |
| outside the class | 50% of x | sr: PySR's pick, squared error | 396 | 271/396 (68%) | 9.77e-25 | 82/396 (21%) | 43 | 0.970 | 1.397 |
| outside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 426 | 214/426 (50%) | 0.0963 | 180/426 (42%) | 32 | 0.983 | 0.985 |
| outside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 425 | 210/425 (49%) | 0.19 | 183/425 (43%) | 32 | 0.981 | 0.700 |
| outside the class | 50% of x | h_pen_st: the same with the stable check | 426 | 214/426 (50%) | 0.0862 | 179/426 (42%) | 33 | 0.983 | 1.009 |
| outside the class | 50% of x | h_cf_st: the same with the stable check | 425 | 210/425 (49%) | 0.173 | 182/425 (43%) | 33 | 0.981 | 0.700 |
| outside the class | 50% of x | cross-validated sieve | 434 | 203/434 (47%) | 0.195 | 231/434 (53%) | 0 | 0.995 | 0.947 |
| outside the class | 50% of x | penalized sieve | 424 | 222/424 (52%) | 0.356 | 202/424 (48%) | 0 | 0.982 | 0.972 |
| outside the class | 50% of x | kernel IV, tuned | 441 | 195/441 (44%) | 0.0172 | 246/441 (56%) | 0 | 0.996 | 0.925 |
| outside the class | 50% of x | RKHS minimax | 432 | 200/432 (46%) | 0.136 | 232/432 (54%) | 0 | 0.987 | 0.832 |
| outside the class | 50% of x | control-function spline (assumes the condition) | 425 | 217/425 (51%) | 0.698 | 208/425 (49%) | 0 | 0.981 | 0.670 |
| outside the class | three points pooled | c1: one search + templates | 1289 | 211/1289 (16%) | 0.37 | 192/1289 (15%) | 886 | 0.431 | 0.425 |
| outside the class | three points pooled | b: templates alone | 1292 | 529/1292 (41%) | 0.00137 | 429/1292 (33%) | 334 | 0.431 | 0.508 |
| outside the class | three points pooled | s3only: three searches, no templates | 1292 | 119/1292 (9%) | 1.07e-05 | 198/1292 (15%) | 975 | 0.431 | 0.420 |
| outside the class | three points pooled | sr: PySR's pick, squared error | 1227 | 607/1227 (49%) | 2.9e-10 | 406/1227 (33%) | 214 | 0.420 | 0.497 |
| outside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 1260 | 643/1260 (51%) | 7.85e-07 | 477/1260 (38%) | 140 | 0.422 | 0.642 |
| outside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 1277 | 510/1277 (40%) | 0.000576 | 627/1277 (49%) | 140 | 0.425 | 0.376 |
| outside the class | three points pooled | h_pen_st: the same with the stable check | 1260 | 642/1260 (51%) | 7.68e-07 | 476/1260 (38%) | 142 | 0.422 | 0.643 |
| outside the class | three points pooled | h_cf_st: the same with the stable check | 1277 | 510/1277 (40%) | 0.000708 | 625/1277 (49%) | 142 | 0.425 | 0.376 |
| outside the class | three points pooled | cross-validated sieve | 1285 | 637/1285 (50%) | 0.78 | 648/1285 (50%) | 0 | 0.428 | 0.521 |
| outside the class | three points pooled | penalized sieve | 1258 | 719/1258 (57%) | 4.3e-07 | 539/1258 (43%) | 0 | 0.421 | 0.691 |
| outside the class | three points pooled | kernel IV, tuned | 1293 | 570/1293 (44%) | 2.32e-05 | 723/1293 (56%) | 0 | 0.431 | 0.434 |
| outside the class | three points pooled | RKHS minimax | 1273 | 658/1273 (52%) | 0.239 | 615/1273 (48%) | 0 | 0.425 | 0.554 |
| outside the class | three points pooled | control-function spline (assumes the condition) | 1277 | 551/1277 (43%) | 1.08e-06 | 726/1277 (57%) | 0 | 0.425 | 0.370 |
| inside the class | 50% of x | c1: one search + templates | 313 | 36/313 (12%) | 0.000717 | 12/313 (4%) | 265 | 0.045 | 0.072 |
| inside the class | 50% of x | b: templates alone | 313 | 92/313 (29%) | 6.53e-08 | 32/313 (10%) | 189 | 0.045 | 0.093 |
| inside the class | 50% of x | s3only: three searches, no templates | 313 | 73/313 (23%) | 0.221 | 58/313 (19%) | 182 | 0.045 | 0.073 |
| inside the class | 50% of x | o: p3 + the true form | 313 | 21/313 (7%) | 1.13e-05 | 61/313 (19%) | 231 | 0.045 | 0.027 |
| inside the class | 50% of x | sr: PySR's pick, squared error | 312 | 247/312 (79%) | 1.65e-28 | 59/312 (19%) | 6 | 0.045 | 0.287 |
| inside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 309 | 131/309 (42%) | 1.47e-09 | 50/309 (16%) | 128 | 0.043 | 0.107 |
| inside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 313 | 76/313 (24%) | 0.0184 | 109/313 (35%) | 128 | 0.045 | 0.047 |
| inside the class | 50% of x | h_pen_st: the same with the stable check | 309 | 132/309 (43%) | 1.01e-09 | 50/309 (16%) | 127 | 0.043 | 0.108 |
| inside the class | 50% of x | h_cf_st: the same with the stable check | 313 | 77/313 (25%) | 0.0228 | 109/313 (35%) | 127 | 0.045 | 0.047 |
| inside the class | 50% of x | cross-validated sieve | 307 | 213/307 (69%) | 9.08e-12 | 94/307 (31%) | 0 | 0.043 | 0.124 |
| inside the class | 50% of x | penalized sieve | 295 | 243/295 (82%) | 1.12e-30 | 52/295 (18%) | 0 | 0.045 | 0.511 |
| inside the class | 50% of x | kernel IV, tuned | 306 | 219/306 (72%) | 2.76e-14 | 87/306 (28%) | 0 | 0.043 | 0.149 |
| inside the class | 50% of x | RKHS minimax | 309 | 223/309 (72%) | 3.57e-15 | 86/309 (28%) | 0 | 0.045 | 0.158 |
| inside the class | 50% of x | control-function spline (assumes the condition) | 312 | 177/312 (57%) | 0.0201 | 135/312 (43%) | 0 | 0.045 | 0.079 |
| inside the class | three points pooled | c1: one search + templates | 887 | 87/887 (10%) | 0.00142 | 49/887 (6%) | 751 | 0.043 | 0.048 |
| inside the class | three points pooled | b: templates alone | 887 | 240/887 (27%) | 2.45e-10 | 120/887 (14%) | 527 | 0.043 | 0.063 |
| inside the class | three points pooled | s3only: three searches, no templates | 887 | 227/887 (26%) | 0.000173 | 153/887 (17%) | 507 | 0.043 | 0.063 |
| inside the class | three points pooled | o: p3 + the true form | 887 | 44/887 (5%) | 1.36e-25 | 203/887 (23%) | 640 | 0.043 | 0.023 |
| inside the class | three points pooled | sr: PySR's pick, squared error | 869 | 678/869 (78%) | 3.63e-70 | 176/869 (20%) | 15 | 0.041 | 0.172 |
| inside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 874 | 390/874 (45%) | 1.26e-25 | 150/874 (17%) | 334 | 0.042 | 0.095 |
| inside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 887 | 252/887 (28%) | 0.0411 | 301/887 (34%) | 334 | 0.043 | 0.043 |
| inside the class | three points pooled | h_pen_st: the same with the stable check | 874 | 393/874 (45%) | 4.14e-26 | 150/874 (17%) | 331 | 0.042 | 0.096 |
| inside the class | three points pooled | h_cf_st: the same with the stable check | 887 | 255/887 (29%) | 0.0562 | 301/887 (34%) | 331 | 0.043 | 0.044 |
| inside the class | three points pooled | cross-validated sieve | 872 | 583/872 (67%) | 1.26e-23 | 289/872 (33%) | 0 | 0.042 | 0.111 |
| inside the class | three points pooled | penalized sieve | 840 | 688/840 (82%) | 3.89e-82 | 152/840 (18%) | 0 | 0.041 | 0.393 |
| inside the class | three points pooled | kernel IV, tuned | 877 | 597/877 (68%) | 3.81e-27 | 280/877 (32%) | 0 | 0.042 | 0.134 |
| inside the class | three points pooled | RKHS minimax | 880 | 643/880 (73%) | 5.3e-44 | 237/880 (27%) | 0 | 0.043 | 0.141 |
| inside the class | three points pooled | control-function spline (assumes the condition) | 886 | 539/886 (61%) | 1.18e-10 | 347/886 (39%) | 0 | 0.043 | 0.083 |

## 7. By seed index

Each seed index has one run per law and cell: 60 outside the class and 36 inside it. The samples of a seed index share nothing.

| Seed index | Runs outside | p3 within 0.2 | Median error p3 | b | penalized sieve | h_pen | p3 closer than b | Penalized sieve closer than p3 | Amended positive (coded) | of which within 0.2 | Runs inside | p3 closer than the penalized sieve | Amended positive (coded) | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 700 | 60 | 19/60 (32%) | 0.297 | 0.520 | 0.311 | 0.311 | 35/60 (58%) | 35/60 (58%) | 10 | 9/10 (90%) | 36 | 27/36 (75%) | 15 | 15/15 (100%) |
| 701 | 60 | 20/60 (33%) | 0.303 | 0.499 | 0.240 | 0.242 | 41/60 (68%) | 37/60 (62%) | 10 | 7/10 (70%) | 36 | 28/36 (78%) | 12 | 12/12 (100%) |
| 702 | 60 | 19/60 (32%) | 0.300 | 0.522 | 0.292 | 0.298 | 36/60 (60%) | 36/60 (60%) | 11 | 8/11 (73%) | 36 | 27/36 (75%) | 15 | 15/15 (100%) |
| 703 | 60 | 23/60 (38%) | 0.296 | 0.515 | 0.328 | 0.328 | 32/60 (53%) | 38/60 (63%) | 6 | 6/6 (100%) | 36 | 29/36 (81%) | 15 | 15/15 (100%) |
| 704 | 60 | 17/60 (28%) | 0.342 | 0.520 | 0.321 | 0.303 | 35/60 (58%) | 29/60 (48%) | 9 | 7/9 (78%) | 36 | 25/36 (69%) | 15 | 15/15 (100%) |
| 705 | 60 | 18/60 (30%) | 0.295 | 0.510 | 0.282 | 0.282 | 32/60 (53%) | 41/60 (68%) | 8 | 7/8 (88%) | 36 | 27/36 (75%) | 15 | 14/15 (93%) |
| 706 | 60 | 22/60 (37%) | 0.292 | 0.541 | 0.302 | 0.298 | 41/60 (68%) | 31/60 (52%) | 10 | 8/10 (80%) | 36 | 29/36 (81%) | 17 | 16/17 (94%) |
| 707 | 60 | 18/60 (30%) | 0.302 | 0.552 | 0.301 | 0.305 | 37/60 (62%) | 35/60 (58%) | 9 | 7/9 (78%) | 36 | 29/36 (81%) | 16 | 16/16 (100%) |
| 708 | 60 | 19/60 (32%) | 0.316 | 0.502 | 0.336 | 0.334 | 39/60 (65%) | 30/60 (50%) | 10 | 8/10 (80%) | 36 | 25/36 (69%) | 14 | 14/14 (100%) |
| 709 | 60 | 18/60 (30%) | 0.305 | 0.499 | 0.293 | 0.293 | 37/60 (62%) | 31/60 (52%) | 7 | 6/7 (86%) | 36 | 26/36 (72%) | 15 | 14/15 (93%) |
| 710 | 60 | 18/60 (30%) | 0.308 | 0.523 | 0.274 | 0.298 | 37/60 (62%) | 33/60 (55%) | 10 | 8/10 (80%) | 36 | 31/36 (86%) | 18 | 17/18 (94%) |
| 711 | 60 | 20/60 (33%) | 0.302 | 0.525 | 0.241 | 0.267 | 31/60 (52%) | 36/60 (60%) | 9 | 7/9 (78%) | 36 | 27/36 (75%) | 14 | 13/14 (93%) |
| all | 720 | 231/720 (32%) | 0.302 | 0.522 | 0.291 | 0.295 | 433/720 (60%) | 412/720 (57%) | 109 | 88/109 (81%) | 432 | 330/432 (76%) | 181 | 176/181 (97%) |

- per-seed share of runs of p3 within 0.2 outside the class: 700: 19/60, 701: 20/60, 702: 19/60, 703: 23/60, 704: 17/60, 705: 18/60, 706: 22/60, 707: 18/60, 708: 19/60, 709: 18/60, 710: 18/60, 711: 20/60
- standard deviation across 12 seed indices: 2.9 points; pooled share 231/720 (32.1%)
- binomial standard deviation of a share of 60 independent runs at the pooled share: 6.0 points (runs on one law are not exchangeable with runs on another, so this is a reference and not a test)

## 8. Failures and wall times

| Failure | Count | Out of |
|---|---|---|
| Search failed (records with an error; a failed search is repeated) | 0 | 3456 searches |
| Sample whose scoring raised | 0 | 1152 scoring records |
| Candidate set that raised | 0 | 5040 sets |
| Refit without a finite J | 1 | 41785 refits |
| Two-step fit inside the report without a finite J | 2 | 42726 fits |
| S statistic not finite | 1998 | 85450 S statistics (guarded and unguarded) |
| Pilot weight rank deficient | 0 | 1152 samples |
| Sample whose analysis raised | 0 | 1152 analysis records |
| Baseline that raised | 0 | 1152 samples |
| Formula that could not be evaluated | 0 | 1152 samples |
| Stable check that raised | 0 | 1152 samples |
| Estimate not finite, p3: three searches + templates (final): in the sample 0, on a fresh sample 3, derivative 0, central 80% of x 0 | 3 | 1152 runs |
| Estimate not finite, c1: one search + templates: in the sample 0, on a fresh sample 2, derivative 0, central 80% of x 0 | 2 | 1152 runs |
| Estimate not finite, s3only: three searches, no templates: in the sample 0, on a fresh sample 5, derivative 0, central 80% of x 0 | 5 | 1152 runs |
| Estimate not finite, o: p3 + the true form: in the sample 0, on a fresh sample 1, derivative 0, central 80% of x 0 | 1 | 432 runs |
| Coded check not computable (deviation infinite) | 1 | 5040 sets |
| Stable check infinite | 1 | 5040 sets |

Wall times in seconds per sample, as run (the machine ran other jobs; a search is multithreaded, so its wall time is not its processor time).

| Stage | N | Median | 90th percentile | Sum |
|---|---|---|---|---|
| search s1 | 1152 | 43.5 | 69.7 | 52841 |
| search s2 | 1152 | 42.8 | 67.5 | 53175 |
| search s3 | 1152 | 44.8 | 70.0 | 53488 |
| c1: refit and selection (the set scored alone) | 1152 | 18.9 | 62.8 | 32076 |
| c1: report (the set scored alone) | 1152 | 6.7 | 12.9 | 8884 |
| c1: report, unguarded (the set scored alone) | 1152 | 7.2 | 13.6 | 9546 |
| c1: check (the set scored alone) | 1152 | 0.0 | 0.1 | 28 |
| p3: refit and selection (the set scored alone) | 1152 | 35.8 | 110.2 | 59117 |
| p3: report (the set scored alone) | 1152 | 11.9 | 21.9 | 15204 |
| p3: report, unguarded (the set scored alone) | 1152 | 12.4 | 22.8 | 15912 |
| p3: check (the set scored alone) | 1152 | 0.0 | 0.1 | 28 |
| b: refit and selection (the set scored alone) | 1152 | 9.9 | 38.8 | 18190 |
| b: report (the set scored alone) | 1152 | 3.6 | 6.5 | 4638 |
| b: report, unguarded (the set scored alone) | 1152 | 4.1 | 7.7 | 5389 |
| b: check (the set scored alone) | 1152 | 0.0 | 0.0 | 23 |
| s3only: refit and selection (the set scored alone) | 1152 | 35.5 | 109.9 | 58868 |
| s3only: report (the set scored alone) | 1152 | 8.9 | 18.0 | 11925 |
| s3only: report, unguarded (the set scored alone) | 1152 | 9.1 | 18.8 | 12248 |
| s3only: check (the set scored alone) | 1152 | 0.0 | 0.1 | 29 |
| scoring of all sets of a sample, as run | 1152 | 77.8 | 159.6 | 104144 |
| o: refit and selection (the set scored alone) | 432 | 22.9 | 41.1 | 11072 |
| o: report (the set scored alone) | 432 | 10.7 | 17.8 | 4977 |
| o: report, unguarded (the set scored alone) | 432 | 11.2 | 18.5 | 5216 |
| o: check (the set scored alone) | 432 | 0.0 | 0.0 | 9 |
| analysis: sieve | 1152 | 0.2 | 0.2 | 226 |
| analysis: pen | 1152 | 0.2 | 0.3 | 268 |
| analysis: kiv_tuned | 1152 | 1.2 | 1.3 | 1350 |
| analysis: rkhs | 1152 | 1.0 | 1.1 | 1146 |
| analysis: cf | 1152 | 0.0 | 0.0 | 19 |
| analysis: stable_check | 1152 | 0.7 | 1.0 | 797 |
| analysis of a sample, as run | 1152 | 3.5 | 4.1 | 4050 |
| ALL: searches + scoring + analysis of a sample (worker-seconds) | 1152 | 216.8 | 342.9 | 267697 |

## 9. The laws and the first stage

| Name | Class | Family | Formula |
|---|---|---|---|
| p18_wave_025 | out | wave | `0.992*log(x0) + -0.251*sin(0.8*log(x0) + 2.924) + -0.050*sin(1.6*log(x0) + 1.287) + 0.085*sin(2.4*log(x0) + 2.316)` |
| p18_wave_050 | out | wave | `1.381*log(x0) + -1.646*sin(0.8*log(x0) + 3.046) + 0.021*sin(1.6*log(x0) + 5.652) + -0.345*sin(2.4*log(x0) + 5.581)` |
| p18_wave_100 | out | wave | `1.460*log(x0) + -0.881*sin(0.8*log(x0) + 0.856) + -0.410*sin(1.6*log(x0) + 4.199) + 0.140*sin(2.4*log(x0) + 6.191)` |
| p18_wave_150 | out | wave | `0.890*log(x0) + 0.483*sin(0.8*log(x0) + 0.404) + -0.207*sin(1.6*log(x0) + 4.708) + -0.279*sin(2.4*log(x0) + 0.120)` |
| p18_step_1 | out | step | `1.062*log(x0) + -0.780*atan(3.874*(log(x0) - -0.810)) + -1.103*atan(4.599*(log(x0) - -0.988))` |
| p18_step_2 | out | step | `0.874*log(x0) + 1.083*atan(4.222*(log(x0) - 1.378)) + -1.035*atan(3.233*(log(x0) - -0.141))` |
| p18_step_3 | out | step | `1.108*log(x0) + 1.163*atan(3.512*(log(x0) - -1.041)) + -0.970*atan(3.173*(log(x0) - -1.309))` |
| p18_step_4 | out | step | `0.465*log(x0) + -0.855*atan(4.157*(log(x0) - 0.620)) + -0.603*atan(1.623*(log(x0) - -0.378))` |
| p18_level_1 | out | level | `0.348*sqrt(x0) + -1.458*atan(2.743*(x0 - 2.685))` |
| p18_level_2 | out | level | `0.391*sqrt(x0) + -0.981*atan(1.729*(x0 - 1.277))` |
| p18_level_3 | out | level | `0.913*sqrt(x0) + -1.161*atan(2.764*(x0 - 1.236))` |
| p18_level_4 | out | level | `0.837*sqrt(x0) + -0.834*atan(1.527*(x0 - 0.939))` |
| p18_bump_1 | out | bump | `1.278*log(x0) + 1.470*cos(1.336*log(x0) + 0.468)/(1 + (log(x0) - -0.968)**2)` |
| p18_bump_2 | out | bump | `1.004*log(x0) + -0.706*cos(2.225*log(x0) + 4.312)/(1 + (log(x0) - -0.941)**2)` |
| p18_bump_3 | out | bump | `0.811*log(x0) + -1.381*cos(3.443*log(x0) + 4.831)/(1 + (log(x0) - 0.147)**2)` |
| p18_bump_4 | out | bump | `1.111*log(x0) + -1.106*cos(3.802*log(x0) + 2.342)/(1 + (log(x0) - 0.096)**2)` |
| p18_xwave_1 | out | xwave | `0.434*sqrt(x0) + 0.585*sin(1.057*x0 + 2.621)` |
| p18_xwave_2 | out | xwave | `0.869*sqrt(x0) + 0.699*sin(1.628*x0 + 0.173)` |
| p18_xwave_3 | out | xwave | `0.548*sqrt(x0) + -0.595*sin(1.740*x0 + 4.829)` |
| p18_xwave_4 | out | xwave | `0.508*sqrt(x0) + -0.503*sin(1.217*x0 + 5.252)` |
| p18_g01 | in | random | `x0**0.4 - x0 + 2.2` |
| p18_g02 | in | random | `exp((x0 - 2.6)/(x0 + 1.7))` |
| p18_g03 | in | random | `2.5 + 1.06471073699243/x0**x0` |
| p18_g04 | in | random | `log((x0 + 1.7)**(-2.9))` |
| p18_g05 | in | random | `(x0 + 0.693147180559945)**(0.434782608695652/x0**1.2)` |
| p18_g06 | in | random | `1.49182469764127/(x0*(2.6**x0 + 2.22554092849247))` |
| p18_g07 | in | random | `-1.4*(x0 + 2.2)**(1.1 - x0)` |
| p18_g08 | in | random | `0.8**x0*(1.9 - x0) - 1.4` |
| log | in | textbook | `2.0*log(x0) + 1.0` |
| power | in | textbook | `2.0*x0**0.7` |
| kink | in | textbook | `1.0*x0 - 0.8*Max(0, x0 - 1.5)` |
| saturation | in | textbook | `3.0*x0/(x0 + 1.0)` |

| Cell | N | Median first-stage F |
|---|---|---|
| cell strong | 384 | 166 |
| cell D9 | 384 | 168 |
| cell het | 384 | 169 |
