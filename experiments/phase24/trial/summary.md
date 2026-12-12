# Phase 24: a replication of the sixth evaluation with independent draws and twelve seed indices

3 samples analysed of 3 in the trial. Written by `experiments/phase24.py --part report`; the specification is the docstring of that file, and its expectations are evaluated in `expectations.md`. The laws are those of Phase 18; every sample has its own draws (a seed derived from the seed index, the law and the cell). Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample, the derivative or the central 80% of x is named. The amended verdict is positive when the guarded report is concordant and the control-function deviation is at most 0.1: with the check as coded (the verdict of the procedure) or with the stable check, as named. "Equal" counts errors that differ by less than 1e-9; the sign test leaves them out. No intervals are given.

THIS IS A TRIAL on seed indices outside the design. Its numbers test the code and are not results.

## 1. Errors of every estimator

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3: three searches + templates (final) | 2 | 0.427 | 0.785 | 0.433 | 0.797 | 0.537 | 0.927 | 0.361 | 0.669 | 1/2 (50%) | 1/2 (50%) | 5.5 | 2.0 |
| outside the class | c1: one search + templates | 2 | 0.427 | 0.785 | 0.433 | 0.797 | 0.537 | 0.927 | 0.361 | 0.669 | 1/2 (50%) | 1/2 (50%) | 5.5 | 2.0 |
| outside the class | b: templates alone | 2 | 0.422 | 0.779 | 0.438 | 0.810 | 0.532 | 0.918 | 0.305 | 0.572 | 1/2 (50%) | 1/2 (50%) | 8.0 | 2.5 |
| outside the class | s3only: three searches, no templates | 2 | 0.427 | 0.785 | 0.433 | 0.797 | 0.537 | 0.927 | 0.361 | 0.669 | 1/2 (50%) | 1/2 (50%) | 5.5 | 2.0 |
| outside the class | sr: PySR's pick, squared error | 2 | 0.610 | 0.964 | 0.624 | 0.998 | 0.609 | 0.947 | 0.454 | 0.767 | 0/2 (0%) | 0/2 (0%) | 4.0 | 1.0 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 2 | 0.338 | 0.608 | 0.344 | 0.620 | 0.536 | 0.925 | 0.265 | 0.477 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 2 | 0.422 | 0.777 | 0.419 | 0.770 | 0.527 | 0.907 | 0.238 | 0.424 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | h_pen_st: the same with the stable check | 2 | 0.338 | 0.608 | 0.344 | 0.620 | 0.536 | 0.925 | 0.265 | 0.477 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | h_cf_st: the same with the stable check | 2 | 0.422 | 0.777 | 0.419 | 0.770 | 0.527 | 0.907 | 0.238 | 0.424 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | cross-validated sieve | 2 | 0.307 | 0.567 | 0.306 | 0.565 | 0.509 | 0.911 | 0.229 | 0.426 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | penalized sieve | 2 | 0.345 | 0.608 | 0.350 | 0.620 | 0.595 | 0.925 | 0.280 | 0.477 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | kernel IV, tuned | 2 | 0.281 | 0.513 | 0.291 | 0.532 | 0.524 | 0.913 | 0.210 | 0.371 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | RKHS minimax | 2 | 0.350 | 0.650 | 0.359 | 0.668 | 0.519 | 0.908 | 0.255 | 0.464 | 1/2 (50%) | 1/2 (50%) | – | – |
| outside the class | control-function spline (assumes the condition) | 2 | 0.405 | 0.777 | 0.401 | 0.770 | 0.494 | 0.907 | 0.224 | 0.424 | 1/2 (50%) | 1/2 (50%) | – | – |
| inside the class | p3: three searches + templates (final) | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | c1: one search + templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | b: templates alone | 1 | 0.143 | 0.143 | 0.521 | 0.521 | 0.110 | 0.110 | 0.024 | 0.024 | 0/1 (0%) | 1/1 (100%) | 10 | 3 |
| inside the class | s3only: three searches, no templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | o: p3 + the true form | 1 | 0.007 | 0.007 | 0.005 | 0.005 | 0.008 | 0.008 | 0.003 | 0.003 | 1/1 (100%) | 1/1 (100%) | 8 | 2 |
| inside the class | sr: PySR's pick, squared error | 1 | 0.150 | 0.150 | 0.108 | 0.108 | 0.311 | 0.311 | 0.151 | 0.151 | 0/1 (0%) | 1/1 (100%) | 7 | 2 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class | h_pen_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class | h_cf_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class | cross-validated sieve | 1 | 0.144 | 0.144 | 0.148 | 0.148 | 0.494 | 0.494 | 0.122 | 0.122 | 0/1 (0%) | 1/1 (100%) | – | – |
| inside the class | penalized sieve | 1 | 0.544 | 0.544 | 0.553 | 0.553 | 2.578 | 2.578 | 0.545 | 0.545 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class | kernel IV, tuned | 1 | 0.242 | 0.242 | 0.442 | 0.442 | 0.230 | 0.230 | 0.054 | 0.054 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class | RKHS minimax | 1 | 0.127 | 0.127 | 0.248 | 0.248 | 0.281 | 0.281 | 0.067 | 0.067 | 0/1 (0%) | 1/1 (100%) | – | – |
| inside the class | control-function spline (assumes the condition) | 1 | 0.041 | 0.041 | 0.179 | 0.179 | 0.126 | 0.126 | 0.020 | 0.020 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | p3: three searches + templates (final) | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| outside the class, cell D9 | c1: one search + templates | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| outside the class, cell D9 | b: templates alone | 1 | 0.065 | 0.065 | 0.067 | 0.067 | 0.147 | 0.147 | 0.038 | 0.038 | 1/1 (100%) | 1/1 (100%) | 6 | 2 |
| outside the class, cell D9 | s3only: three searches, no templates | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| outside the class, cell D9 | sr: PySR's pick, squared error | 1 | 0.256 | 0.256 | 0.251 | 0.251 | 0.270 | 0.270 | 0.141 | 0.141 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| outside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | h_pen_st: the same with the stable check | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | h_cf_st: the same with the stable check | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | cross-validated sieve | 1 | 0.046 | 0.046 | 0.048 | 0.048 | 0.107 | 0.107 | 0.032 | 0.032 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | penalized sieve | 1 | 0.082 | 0.082 | 0.080 | 0.080 | 0.265 | 0.265 | 0.084 | 0.084 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | kernel IV, tuned | 1 | 0.050 | 0.050 | 0.050 | 0.050 | 0.134 | 0.134 | 0.049 | 0.049 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | RKHS minimax | 1 | 0.050 | 0.050 | 0.050 | 0.050 | 0.131 | 0.131 | 0.046 | 0.046 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell D9 | control-function spline (assumes the condition) | 1 | 0.034 | 0.034 | 0.033 | 0.033 | 0.080 | 0.080 | 0.025 | 0.025 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell het | p3: three searches + templates (final) | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| outside the class, cell het | c1: one search + templates | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| outside the class, cell het | b: templates alone | 1 | 0.779 | 0.779 | 0.810 | 0.810 | 0.918 | 0.918 | 0.572 | 0.572 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| outside the class, cell het | s3only: three searches, no templates | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| outside the class, cell het | sr: PySR's pick, squared error | 1 | 0.964 | 0.964 | 0.998 | 0.998 | 0.947 | 0.947 | 0.767 | 0.767 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| outside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | h_pen_st: the same with the stable check | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | h_cf_st: the same with the stable check | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | cross-validated sieve | 1 | 0.567 | 0.567 | 0.565 | 0.565 | 0.911 | 0.911 | 0.426 | 0.426 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | penalized sieve | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | kernel IV, tuned | 1 | 0.513 | 0.513 | 0.532 | 0.532 | 0.913 | 0.913 | 0.371 | 0.371 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | RKHS minimax | 1 | 0.650 | 0.650 | 0.668 | 0.668 | 0.908 | 0.908 | 0.464 | 0.464 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell het | control-function spline (assumes the condition) | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | p3: three searches + templates (final) | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | c1: one search + templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | b: templates alone | 1 | 0.143 | 0.143 | 0.521 | 0.521 | 0.110 | 0.110 | 0.024 | 0.024 | 0/1 (0%) | 1/1 (100%) | 10 | 3 |
| inside the class, cell strong | s3only: three searches, no templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | o: p3 + the true form | 1 | 0.007 | 0.007 | 0.005 | 0.005 | 0.008 | 0.008 | 0.003 | 0.003 | 1/1 (100%) | 1/1 (100%) | 8 | 2 |
| inside the class, cell strong | sr: PySR's pick, squared error | 1 | 0.150 | 0.150 | 0.108 | 0.108 | 0.311 | 0.311 | 0.151 | 0.151 | 0/1 (0%) | 1/1 (100%) | 7 | 2 |
| inside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | h_pen_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | h_cf_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | cross-validated sieve | 1 | 0.144 | 0.144 | 0.148 | 0.148 | 0.494 | 0.494 | 0.122 | 0.122 | 0/1 (0%) | 1/1 (100%) | – | – |
| inside the class, cell strong | penalized sieve | 1 | 0.544 | 0.544 | 0.553 | 0.553 | 2.578 | 2.578 | 0.545 | 0.545 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | kernel IV, tuned | 1 | 0.242 | 0.242 | 0.442 | 0.442 | 0.230 | 0.230 | 0.054 | 0.054 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | RKHS minimax | 1 | 0.127 | 0.127 | 0.248 | 0.248 | 0.281 | 0.281 | 0.067 | 0.067 | 0/1 (0%) | 1/1 (100%) | – | – |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 0.041 | 0.041 | 0.179 | 0.179 | 0.126 | 0.126 | 0.020 | 0.020 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | p3: three searches + templates (final) | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| family wave | c1: one search + templates | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| family wave | b: templates alone | 1 | 0.065 | 0.065 | 0.067 | 0.067 | 0.147 | 0.147 | 0.038 | 0.038 | 1/1 (100%) | 1/1 (100%) | 6 | 2 |
| family wave | s3only: three searches, no templates | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | 4 | 1 |
| family wave | sr: PySR's pick, squared error | 1 | 0.256 | 0.256 | 0.251 | 0.251 | 0.270 | 0.270 | 0.141 | 0.141 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| family wave | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | h_pen_st: the same with the stable check | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | h_cf_st: the same with the stable check | 1 | 0.068 | 0.068 | 0.068 | 0.068 | 0.147 | 0.147 | 0.053 | 0.053 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | cross-validated sieve | 1 | 0.046 | 0.046 | 0.048 | 0.048 | 0.107 | 0.107 | 0.032 | 0.032 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | penalized sieve | 1 | 0.082 | 0.082 | 0.080 | 0.080 | 0.265 | 0.265 | 0.084 | 0.084 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | kernel IV, tuned | 1 | 0.050 | 0.050 | 0.050 | 0.050 | 0.134 | 0.134 | 0.049 | 0.049 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | RKHS minimax | 1 | 0.050 | 0.050 | 0.050 | 0.050 | 0.131 | 0.131 | 0.046 | 0.046 | 1/1 (100%) | 1/1 (100%) | – | – |
| family wave | control-function spline (assumes the condition) | 1 | 0.034 | 0.034 | 0.033 | 0.033 | 0.080 | 0.080 | 0.025 | 0.025 | 1/1 (100%) | 1/1 (100%) | – | – |
| family xwave | p3: three searches + templates (final) | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| family xwave | c1: one search + templates | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| family xwave | b: templates alone | 1 | 0.779 | 0.779 | 0.810 | 0.810 | 0.918 | 0.918 | 0.572 | 0.572 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| family xwave | s3only: three searches, no templates | 1 | 0.785 | 0.785 | 0.797 | 0.797 | 0.927 | 0.927 | 0.669 | 0.669 | 0/1 (0%) | 0/1 (0%) | 7 | 3 |
| family xwave | sr: PySR's pick, squared error | 1 | 0.964 | 0.964 | 0.998 | 0.998 | 0.947 | 0.947 | 0.767 | 0.767 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| family xwave | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | h_pen_st: the same with the stable check | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | h_cf_st: the same with the stable check | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | cross-validated sieve | 1 | 0.567 | 0.567 | 0.565 | 0.565 | 0.911 | 0.911 | 0.426 | 0.426 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | penalized sieve | 1 | 0.608 | 0.608 | 0.620 | 0.620 | 0.925 | 0.925 | 0.477 | 0.477 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | kernel IV, tuned | 1 | 0.513 | 0.513 | 0.532 | 0.532 | 0.913 | 0.913 | 0.371 | 0.371 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | RKHS minimax | 1 | 0.650 | 0.650 | 0.668 | 0.668 | 0.908 | 0.908 | 0.464 | 0.464 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | control-function spline (assumes the condition) | 1 | 0.777 | 0.777 | 0.770 | 0.770 | 0.907 | 0.907 | 0.424 | 0.424 | 0/1 (0%) | 0/1 (0%) | – | – |
| family random | p3: three searches + templates (final) | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| family random | c1: one search + templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| family random | b: templates alone | 1 | 0.143 | 0.143 | 0.521 | 0.521 | 0.110 | 0.110 | 0.024 | 0.024 | 0/1 (0%) | 1/1 (100%) | 10 | 3 |
| family random | s3only: three searches, no templates | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| family random | o: p3 + the true form | 1 | 0.007 | 0.007 | 0.005 | 0.005 | 0.008 | 0.008 | 0.003 | 0.003 | 1/1 (100%) | 1/1 (100%) | 8 | 2 |
| family random | sr: PySR's pick, squared error | 1 | 0.150 | 0.150 | 0.108 | 0.108 | 0.311 | 0.311 | 0.151 | 0.151 | 0/1 (0%) | 1/1 (100%) | 7 | 2 |
| family random | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| family random | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| family random | h_pen_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| family random | h_cf_st: the same with the stable check | 1 | 0.018 | 0.018 | 0.017 | 0.017 | 0.024 | 0.024 | 0.013 | 0.013 | 1/1 (100%) | 1/1 (100%) | – | – |
| family random | cross-validated sieve | 1 | 0.144 | 0.144 | 0.148 | 0.148 | 0.494 | 0.494 | 0.122 | 0.122 | 0/1 (0%) | 1/1 (100%) | – | – |
| family random | penalized sieve | 1 | 0.544 | 0.544 | 0.553 | 0.553 | 2.578 | 2.578 | 0.545 | 0.545 | 0/1 (0%) | 0/1 (0%) | – | – |
| family random | kernel IV, tuned | 1 | 0.242 | 0.242 | 0.442 | 0.442 | 0.230 | 0.230 | 0.054 | 0.054 | 0/1 (0%) | 0/1 (0%) | – | – |
| family random | RKHS minimax | 1 | 0.127 | 0.127 | 0.248 | 0.248 | 0.281 | 0.281 | 0.067 | 0.067 | 0/1 (0%) | 1/1 (100%) | – | – |
| family random | control-function spline (assumes the condition) | 1 | 0.041 | 0.041 | 0.179 | 0.179 | 0.126 | 0.126 | 0.020 | 0.020 | 1/1 (100%) | 1/1 (100%) | – | – |

## 2. The final procedure against each other estimator

### 2.1 Error, in the sample

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.427 | 0.427 | 0.785 | 0.785 |
| outside the class | b: templates alone | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.427 | 0.422 | 0.785 | 0.779 |
| outside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.427 | 0.427 | 0.785 | 0.785 |
| outside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 2 of 2 | 0.427 | 0.610 | 0.785 | 0.964 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.427 | 0.338 | 0.785 | 0.608 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.427 | 0.422 | 0.785 | 0.777 |
| outside the class | h_pen_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.427 | 0.338 | 0.785 | 0.608 |
| outside the class | h_cf_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.427 | 0.422 | 0.785 | 0.777 |
| outside the class | cross-validated sieve | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.427 | 0.307 | 0.785 | 0.567 |
| outside the class | penalized sieve | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.427 | 0.345 | 0.785 | 0.608 |
| outside the class | kernel IV, tuned | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.427 | 0.281 | 0.785 | 0.513 |
| outside the class | RKHS minimax | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.427 | 0.350 | 0.785 | 0.650 |
| outside the class | control-function spline (assumes the condition) | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.427 | 0.405 | 0.785 | 0.777 |
| inside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.143 | 0.018 | 0.143 |
| inside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.018 | 0.007 | 0.018 | 0.007 |
| inside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.150 | 0.018 | 0.150 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.144 | 0.018 | 0.144 |
| inside the class | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.544 | 0.018 | 0.544 |
| inside the class | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.242 | 0.018 | 0.242 |
| inside the class | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.127 | 0.018 | 0.127 |
| inside the class | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.041 | 0.018 | 0.041 |
| outside the class, cell D9 | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | b: templates alone | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.065 | 0.068 | 0.065 |
| outside the class, cell D9 | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.068 | 0.256 | 0.068 | 0.256 |
| outside the class, cell D9 | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell D9 | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.046 | 0.068 | 0.046 |
| outside the class, cell D9 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.068 | 0.082 | 0.068 | 0.082 |
| outside the class, cell D9 | kernel IV, tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.050 | 0.068 | 0.050 |
| outside the class, cell D9 | RKHS minimax | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.050 | 0.068 | 0.050 |
| outside the class, cell D9 | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.034 | 0.068 | 0.034 |
| outside the class, cell het | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.785 | 0.785 | 0.785 | 0.785 |
| outside the class, cell het | b: templates alone | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.779 | 0.785 | 0.779 |
| outside the class, cell het | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.785 | 0.785 | 0.785 | 0.785 |
| outside the class, cell het | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.785 | 0.964 | 0.785 | 0.964 |
| outside the class, cell het | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.608 | 0.785 | 0.608 |
| outside the class, cell het | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.777 | 0.785 | 0.777 |
| outside the class, cell het | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.608 | 0.785 | 0.608 |
| outside the class, cell het | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.777 | 0.785 | 0.777 |
| outside the class, cell het | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.567 | 0.785 | 0.567 |
| outside the class, cell het | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.608 | 0.785 | 0.608 |
| outside the class, cell het | kernel IV, tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.513 | 0.785 | 0.513 |
| outside the class, cell het | RKHS minimax | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.650 | 0.785 | 0.650 |
| outside the class, cell het | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.785 | 0.777 | 0.785 | 0.777 |
| inside the class, cell strong | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.143 | 0.018 | 0.143 |
| inside the class, cell strong | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.018 | 0.007 | 0.018 | 0.007 |
| inside the class, cell strong | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.150 | 0.018 | 0.150 |
| inside the class, cell strong | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class, cell strong | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.144 | 0.018 | 0.144 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.544 | 0.018 | 0.544 |
| inside the class, cell strong | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.242 | 0.018 | 0.242 |
| inside the class, cell strong | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.127 | 0.018 | 0.127 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.041 | 0.018 | 0.041 |

### 2.2 Error, on a fresh sample

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.433 | 0.433 | 0.797 | 0.797 |
| outside the class | b: templates alone | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.433 | 0.438 | 0.797 | 0.810 |
| outside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.433 | 0.433 | 0.797 | 0.797 |
| outside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 2 of 2 | 0.433 | 0.624 | 0.797 | 0.998 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.433 | 0.344 | 0.797 | 0.620 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.433 | 0.419 | 0.797 | 0.770 |
| outside the class | h_pen_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.433 | 0.344 | 0.797 | 0.620 |
| outside the class | h_cf_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.433 | 0.419 | 0.797 | 0.770 |
| outside the class | cross-validated sieve | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.433 | 0.306 | 0.797 | 0.565 |
| outside the class | penalized sieve | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.433 | 0.350 | 0.797 | 0.620 |
| outside the class | kernel IV, tuned | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.433 | 0.291 | 0.797 | 0.532 |
| outside the class | RKHS minimax | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.433 | 0.359 | 0.797 | 0.668 |
| outside the class | control-function spline (assumes the condition) | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.433 | 0.401 | 0.797 | 0.770 |
| inside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.521 | 0.017 | 0.521 |
| inside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.017 | 0.005 | 0.017 | 0.005 |
| inside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.108 | 0.017 | 0.108 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.148 | 0.017 | 0.148 |
| inside the class | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.553 | 0.017 | 0.553 |
| inside the class | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.442 | 0.017 | 0.442 |
| inside the class | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.248 | 0.017 | 0.248 |
| inside the class | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.179 | 0.017 | 0.179 |

### 2.3 Error, derivative

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.537 | 0.537 | 0.927 | 0.927 |
| outside the class | b: templates alone | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.537 | 0.532 | 0.927 | 0.918 |
| outside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.537 | 0.537 | 0.927 | 0.927 |
| outside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 2 of 2 | 0.537 | 0.609 | 0.927 | 0.947 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.537 | 0.536 | 0.927 | 0.925 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.537 | 0.527 | 0.927 | 0.907 |
| outside the class | h_pen_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.537 | 0.536 | 0.927 | 0.925 |
| outside the class | h_cf_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.537 | 0.527 | 0.927 | 0.907 |
| outside the class | cross-validated sieve | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.537 | 0.509 | 0.927 | 0.911 |
| outside the class | penalized sieve | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.537 | 0.595 | 0.927 | 0.925 |
| outside the class | kernel IV, tuned | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.537 | 0.524 | 0.927 | 0.913 |
| outside the class | RKHS minimax | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.537 | 0.519 | 0.927 | 0.908 |
| outside the class | control-function spline (assumes the condition) | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.537 | 0.494 | 0.927 | 0.907 |
| inside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.110 | 0.024 | 0.110 |
| inside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.024 | 0.008 | 0.024 | 0.008 |
| inside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.311 | 0.024 | 0.311 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.024 | 0.024 | 0.024 | 0.024 |
| inside the class | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.494 | 0.024 | 0.494 |
| inside the class | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 2.578 | 0.024 | 2.578 |
| inside the class | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.230 | 0.024 | 0.230 |
| inside the class | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.281 | 0.024 | 0.281 |
| inside the class | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.024 | 0.126 | 0.024 | 0.126 |

### 2.4 Error, central 80% of x

| Runs | Other | N | p3 closer | Sign test over runs, p | Other closer | Equal | Laws with p3 closer in more runs than farther | Median: p3 | other | 90th percentile: p3 | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.361 | 0.361 | 0.669 | 0.669 |
| outside the class | b: templates alone | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.361 | 0.305 | 0.669 | 0.572 |
| outside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 2 | 0.361 | 0.361 | 0.669 | 0.669 |
| outside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 2 of 2 | 0.361 | 0.454 | 0.669 | 0.767 |
| outside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.361 | 0.265 | 0.669 | 0.477 |
| outside the class | h_cf: p3 if amended positive (coded), else CF spline | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.361 | 0.238 | 0.669 | 0.424 |
| outside the class | h_pen_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.361 | 0.265 | 0.669 | 0.477 |
| outside the class | h_cf_st: the same with the stable check | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.361 | 0.238 | 0.669 | 0.424 |
| outside the class | cross-validated sieve | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.361 | 0.229 | 0.669 | 0.426 |
| outside the class | penalized sieve | 2 | 1/2 (50%) | 1 | 1/2 (50%) | 0 | 1 of 2 | 0.361 | 0.280 | 0.669 | 0.477 |
| outside the class | kernel IV, tuned | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.361 | 0.210 | 0.669 | 0.371 |
| outside the class | RKHS minimax | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.361 | 0.255 | 0.669 | 0.464 |
| outside the class | control-function spline (assumes the condition) | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 2 | 0.361 | 0.224 | 0.669 | 0.424 |
| inside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.024 | 0.013 | 0.024 |
| inside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.013 | 0.003 | 0.013 | 0.003 |
| inside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.151 | 0.013 | 0.151 |
| inside the class | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.013 | 0.013 | 0.013 | 0.013 |
| inside the class | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.122 | 0.013 | 0.122 |
| inside the class | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.545 | 0.013 | 0.545 |
| inside the class | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.054 | 0.013 | 0.054 |
| inside the class | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.067 | 0.013 | 0.067 |
| inside the class | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.013 | 0.020 | 0.013 | 0.020 |

### 2.5 The fallback rule against its two parts, error in the sample

| Runs | Other | N | h_pen closer | Sign test over runs, p | Other closer | Equal | Laws with h_pen closer in more runs than farther | Median: h_pen | other | 90th percentile: h_pen | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | penalized sieve | 2 | 1/2 (50%) | 1 | 0/2 (0%) | 1 | 1 of 2 | 0.338 | 0.345 | 0.608 | 0.608 |
| outside the class | p3: three searches + templates (final) | 2 | 1/2 (50%) | 1 | 0/2 (0%) | 1 | 1 of 2 | 0.338 | 0.427 | 0.608 | 0.785 |
| inside the class | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.544 | 0.018 | 0.544 |
| inside the class | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| outside the class, cell D9 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.068 | 0.082 | 0.068 | 0.082 |
| outside the class, cell D9 | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell het | penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.608 | 0.608 | 0.608 | 0.608 |
| outside the class, cell het | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.608 | 0.785 | 0.608 | 0.785 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.544 | 0.018 | 0.544 |
| inside the class, cell strong | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |

| Runs | Other | N | h_cf closer | Sign test over runs, p | Other closer | Equal | Laws with h_cf closer in more runs than farther | Median: h_cf | other | 90th percentile: h_cf | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | control-function spline (assumes the condition) | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 0 of 2 | 0.422 | 0.405 | 0.777 | 0.777 |
| outside the class | p3: three searches + templates (final) | 2 | 1/2 (50%) | 1 | 0/2 (0%) | 1 | 1 of 2 | 0.422 | 0.427 | 0.777 | 0.785 |
| inside the class | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.041 | 0.018 | 0.041 |
| inside the class | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| outside the class, cell D9 | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.068 | 0.034 | 0.068 | 0.034 |
| outside the class, cell D9 | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.068 | 0.068 | 0.068 | 0.068 |
| outside the class, cell het | control-function spline (assumes the condition) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.777 | 0.777 | 0.777 | 0.777 |
| outside the class, cell het | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.777 | 0.785 | 0.777 | 0.785 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.041 | 0.018 | 0.041 |
| inside the class, cell strong | p3: three searches + templates (final) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |

## 3. By law

| Law | Family | N | Median error: p3 | b | penalized sieve | p3 closer than b | b closer | Ties | p3 closer than the penalized sieve | Amended positive (coded) | of which within 0.2 | Amended positive (stable) | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p18_wave_025 | wave | 1 | 0.068 | 0.065 | 0.082 | 0 | 1 | 0 | 1/1 (100%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |
| p18_xwave_1 | xwave | 1 | 0.785 | 0.779 | 0.608 | 0 | 1 | 0 | 0/1 (0%) | 0 | – | 0 | – |
| p18_g01 | random | 1 | 0.018 | 0.143 | 0.544 | 1 | 0 | 0 | 1/1 (100%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |

## 4. The verdict as a selective prediction

| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Runs within 0.2 | of which the verdict is withheld |
|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | report alone | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| outside the class | p3 | amended, check as coded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| outside the class | p3 | amended, stable check | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| outside the class | c1 | report alone | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| outside the class | c1 | amended, check as coded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| outside the class | c1 | amended, stable check | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 2 | 100.0% | 1 | 0/1 (0%) |
| inside the class | p3 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class | p3 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class | p3 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class | c1 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class | c1 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class | c1 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | p3 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | p3 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | p3 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | c1 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | c1 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell D9 | c1 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| outside the class, cell het | p3 | report alone | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| outside the class, cell het | p3 | amended, check as coded | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| outside the class, cell het | p3 | amended, stable check | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| outside the class, cell het | c1 | report alone | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| outside the class, cell het | c1 | amended, check as coded | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| outside the class, cell het | c1 | amended, stable check | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| inside the class, cell strong | p3 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class, cell strong | p3 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class, cell strong | p3 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class, cell strong | c1 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class, cell strong | c1 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| inside the class, cell strong | c1 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | p3 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | p3 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | p3 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | c1 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | c1 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family wave | c1 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family xwave | p3 | report alone | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family xwave | p3 | amended, check as coded | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family xwave | p3 | amended, stable check | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family xwave | c1 | report alone | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family xwave | c1 | amended, check as coded | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family xwave | c1 | amended, stable check | 1 | 0/1 (0%) | – | – | 0 of 1 | – | 0 | – |
| family random | p3 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family random | p3 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family random | p3 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family random | c1 | report alone | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family random | c1 | amended, check as coded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |
| family random | c1 | amended, stable check | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 | 100.0% | 1 | 0/1 (0%) |

The check as coded against the stable check, on the runs with a concordant guarded report:

| Runs | Set | Report concordant | Passed by both | by the coded check only | by the stable check only | by neither | Stable check not computed | Largest absolute difference of the two deviations (finite ones) |
|---|---|---|---|---|---|---|---|---|
| outside the class | c1 | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| outside the class | p3 | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| outside the class | b | 2 | 1 | 0 | 0 | 1 | 0 | 0.001 |
| outside the class | s3only | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| inside the class | c1 | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| inside the class | p3 | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| inside the class | b | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| inside the class | s3only | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |
| inside the class | o | 1 | 1 | 0 | 0 | 0 | 0 | 0.000 |

## 5. Laws inside the class: the true form

"True form" is the test of `symiv.recovery.form_recovered` without the bound on the number of constants; "with the bound" adds that the candidate has no more constants than the law. Set o holds the true form by construction; the textbook laws are on the menu of templates.

| Runs | Set | N | A candidate has the true form | with the bound | The selected formula has the true form | with the bound | Selected within 0.1 | within 0.2 | Smallest error among the candidates: median |
|---|---|---|---|---|---|---|---|---|---|
| inside the class | c1 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| inside the class | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| inside the class | b | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0.114 |
| inside the class | s3only | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| inside the class | o | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| family random | c1 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| family random | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| family random | b | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0.114 |
| family random | s3only | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| family random | o | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| random laws, cell strong | c1 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| random laws, cell strong | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| random laws, cell strong | b | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 0.114 |
| random laws, cell strong | s3only | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) | 0.007 |
| random laws, cell strong | o | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0.007 |

Where the selected formula of p3 comes from:

| Runs | N | Selected from a search and not a template | Selected formula in s1 | s2 | s3 | Median candidates |
|---|---|---|---|---|---|---|
| outside the class | 2 | 2/2 (100%) | 1/2 (50%) | 0/2 (0%) | 1/2 (50%) | 34.500 |
| inside the class | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 40.000 |

## 6. The elasticity

The elasticity d log f / d log x by a central difference of log f in log x with step 0.01, at the sample quartiles of x. A point is skipped for the law where the law is not positive on the window or f0(x) <= 0.1 sd(f0); where the law's elasticity is defined, an estimate is skipped where it is not finite or not positive on the window. The error is the absolute difference of the two elasticities. A hybrid is the estimate it selects.

| Runs | Point | Runs with a record | Skipped for the law | Law's elasticity defined: N | median of its absolute value |
|---|---|---|---|---|---|
| outside the class | 25% of x | 2 | 1/2 (50%) | 1 | 0.294 |
| outside the class | 50% of x | 2 | 1/2 (50%) | 1 | 2.135 |
| outside the class | 75% of x | 2 | 0/2 (0%) | 2 | 3.521 |
| outside the class | three points pooled | 2 | 2/6 (33%) | 4 | 1.699 |
| inside the class | 25% of x | 1 | 0/1 (0%) | 1 | 0.043 |
| inside the class | 50% of x | 1 | 0/1 (0%) | 1 | 0.272 |
| inside the class | 75% of x | 1 | 0/1 (0%) | 1 | 1.970 |
| inside the class | three points pooled | 1 | 0/3 (0%) | 3 | 0.272 |
| outside the class, cell D9 | 25% of x | 1 | 1/1 (100%) | 0 | – |
| outside the class, cell D9 | 50% of x | 1 | 1/1 (100%) | 0 | – |
| outside the class, cell D9 | 75% of x | 1 | 0/1 (0%) | 1 | 1.262 |
| outside the class, cell D9 | three points pooled | 1 | 2/3 (67%) | 1 | 1.262 |
| outside the class, cell het | 25% of x | 1 | 0/1 (0%) | 1 | 0.294 |
| outside the class, cell het | 50% of x | 1 | 0/1 (0%) | 1 | 2.135 |
| outside the class, cell het | 75% of x | 1 | 0/1 (0%) | 1 | 5.781 |
| outside the class, cell het | three points pooled | 1 | 0/3 (0%) | 3 | 2.135 |
| inside the class, cell strong | 25% of x | 1 | 0/1 (0%) | 1 | 0.043 |
| inside the class, cell strong | 50% of x | 1 | 0/1 (0%) | 1 | 0.272 |
| inside the class, cell strong | 75% of x | 1 | 0/1 (0%) | 1 | 1.970 |
| inside the class, cell strong | three points pooled | 1 | 0/3 (0%) | 3 | 0.272 |

| Runs | Point | Estimator | Points with the law's elasticity defined | Estimate skipped | N | Median absolute error | 90th pct | Within 0.1 | Within 0.25 |
|---|---|---|---|---|---|---|---|---|---|
| outside the class | 50% of x | p3: three searches + templates (final) | 1 | 0/1 (0%) | 1 | 2.135 | 2.135 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | c1: one search + templates | 1 | 0/1 (0%) | 1 | 2.135 | 2.135 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | b: templates alone | 1 | 0/1 (0%) | 1 | 2.264 | 2.264 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 2.135 | 2.135 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 0 | – | – | – | – |
| outside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | 1 | 30.124 | 30.124 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 1 | 1/1 (100%) | 0 | – | – | – | – |
| outside the class | 50% of x | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | 1 | 30.124 | 30.124 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | h_cf_st: the same with the stable check | 1 | 1/1 (100%) | 0 | – | – | – | – |
| outside the class | 50% of x | cross-validated sieve | 1 | 0/1 (0%) | 1 | 2.316 | 2.316 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | penalized sieve | 1 | 0/1 (0%) | 1 | 30.124 | 30.124 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | kernel IV, tuned | 1 | 0/1 (0%) | 1 | 1.942 | 1.942 | 0/1 (0%) | 0/1 (0%) |
| outside the class | 50% of x | RKHS minimax | 1 | 0/1 (0%) | 1 | 0.238 | 0.238 | 0/1 (0%) | 1/1 (100%) |
| outside the class | 50% of x | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 0 | – | – | – | – |
| outside the class | three points pooled | p3: three searches + templates (final) | 4 | 0/4 (0%) | 4 | 1.214 | 5.781 | 0/4 (0%) | 1/4 (25%) |
| outside the class | three points pooled | c1: one search + templates | 4 | 0/4 (0%) | 4 | 1.214 | 5.781 | 0/4 (0%) | 1/4 (25%) |
| outside the class | three points pooled | b: templates alone | 4 | 0/4 (0%) | 4 | 1.304 | 5.444 | 0/4 (0%) | 1/4 (25%) |
| outside the class | three points pooled | s3only: three searches, no templates | 4 | 0/4 (0%) | 4 | 1.214 | 5.781 | 0/4 (0%) | 1/4 (25%) |
| outside the class | three points pooled | sr: PySR's pick, squared error | 4 | 2/4 (50%) | 2 | 2.460 | 4.721 | 0/2 (0%) | 1/2 (50%) |
| outside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 4 | 0/4 (0%) | 4 | 1.708 | 30.124 | 0/4 (0%) | 2/4 (50%) |
| outside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 4 | 1/4 (25%) | 3 | 0.199 | 0.506 | 1/3 (33%) | 2/3 (67%) |
| outside the class | three points pooled | h_pen_st: the same with the stable check | 4 | 0/4 (0%) | 4 | 1.708 | 30.124 | 0/4 (0%) | 2/4 (50%) |
| outside the class | three points pooled | h_cf_st: the same with the stable check | 4 | 1/4 (25%) | 3 | 0.199 | 0.506 | 1/3 (33%) | 2/3 (67%) |
| outside the class | three points pooled | cross-validated sieve | 4 | 0/4 (0%) | 4 | 1.415 | 4.532 | 1/4 (25%) | 1/4 (25%) |
| outside the class | three points pooled | penalized sieve | 4 | 0/4 (0%) | 4 | 1.738 | 30.124 | 0/4 (0%) | 1/4 (25%) |
| outside the class | three points pooled | kernel IV, tuned | 4 | 0/4 (0%) | 4 | 1.531 | 3.919 | 1/4 (25%) | 1/4 (25%) |
| outside the class | three points pooled | RKHS minimax | 4 | 0/4 (0%) | 4 | 0.286 | 3.197 | 1/4 (25%) | 2/4 (50%) |
| outside the class | three points pooled | control-function spline (assumes the condition) | 4 | 1/4 (25%) | 3 | 0.059 | 0.506 | 2/3 (67%) | 2/3 (67%) |
| inside the class | 50% of x | p3: three searches + templates (final) | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | c1: one search + templates | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | b: templates alone | 1 | 0/1 (0%) | 1 | 0.066 | 0.066 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 0.004 | 0.004 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | sr: PySR's pick, squared error | 1 | 0/1 (0%) | 1 | 0.272 | 0.272 | 0/1 (0%) | 0/1 (0%) |
| inside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | 1 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) |
| inside the class | 50% of x | cross-validated sieve | 1 | 0/1 (0%) | 1 | 0.190 | 0.190 | 0/1 (0%) | 1/1 (100%) |
| inside the class | 50% of x | penalized sieve | 1 | 1/1 (100%) | 0 | – | – | – | – |
| inside the class | 50% of x | kernel IV, tuned | 1 | 0/1 (0%) | 1 | 0.163 | 0.163 | 0/1 (0%) | 1/1 (100%) |
| inside the class | 50% of x | RKHS minimax | 1 | 0/1 (0%) | 1 | 0.386 | 0.386 | 0/1 (0%) | 0/1 (0%) |
| inside the class | 50% of x | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 0.140 | 0.140 | 0/1 (0%) | 1/1 (100%) |
| inside the class | three points pooled | p3: three searches + templates (final) | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | c1: one search + templates | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | b: templates alone | 3 | 0/3 (0%) | 3 | 0.066 | 0.123 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | s3only: three searches, no templates | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | o: p3 + the true form | 3 | 0/3 (0%) | 3 | 0.004 | 0.042 | 3/3 (100%) | 3/3 (100%) |
| inside the class | three points pooled | sr: PySR's pick, squared error | 3 | 0/3 (0%) | 3 | 0.272 | 1.970 | 1/3 (33%) | 1/3 (33%) |
| inside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | h_pen_st: the same with the stable check | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | h_cf_st: the same with the stable check | 3 | 0/3 (0%) | 3 | 0.026 | 0.202 | 2/3 (67%) | 3/3 (100%) |
| inside the class | three points pooled | cross-validated sieve | 3 | 0/3 (0%) | 3 | 0.513 | 16.203 | 0/3 (0%) | 1/3 (33%) |
| inside the class | three points pooled | penalized sieve | 3 | 1/3 (33%) | 2 | 2.674 | 3.013 | 0/2 (0%) | 0/2 (0%) |
| inside the class | three points pooled | kernel IV, tuned | 3 | 0/3 (0%) | 3 | 0.144 | 0.163 | 1/3 (33%) | 3/3 (100%) |
| inside the class | three points pooled | RKHS minimax | 3 | 0/3 (0%) | 3 | 0.232 | 0.386 | 1/3 (33%) | 2/3 (67%) |
| inside the class | three points pooled | control-function spline (assumes the condition) | 3 | 0/3 (0%) | 3 | 0.140 | 0.785 | 1/3 (33%) | 2/3 (67%) |

p3 against each other estimator, at the points where both elasticities are defined:

| Runs | Point | Other | N | p3 closer | Sign test, p | Other closer | Equal | Median absolute error: p3 | other |
|---|---|---|---|---|---|---|---|---|---|
| outside the class | 50% of x | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 2.135 | 2.135 |
| outside the class | 50% of x | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 2.135 | 2.264 |
| outside the class | 50% of x | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 2.135 | 2.135 |
| outside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 2.135 | 30.124 |
| outside the class | 50% of x | h_pen_st: the same with the stable check | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 2.135 | 30.124 |
| outside the class | 50% of x | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 2.135 | 2.316 |
| outside the class | 50% of x | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 2.135 | 30.124 |
| outside the class | 50% of x | kernel IV, tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 2.135 | 1.942 |
| outside the class | 50% of x | RKHS minimax | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 2.135 | 0.238 |
| outside the class | three points pooled | c1: one search + templates | 4 | 0/4 (0%) | nan | 0/4 (0%) | 4 | 1.214 | 1.214 |
| outside the class | three points pooled | b: templates alone | 4 | 2/4 (50%) | 1 | 2/4 (50%) | 0 | 1.214 | 1.304 |
| outside the class | three points pooled | s3only: three searches, no templates | 4 | 0/4 (0%) | nan | 0/4 (0%) | 4 | 1.214 | 1.214 |
| outside the class | three points pooled | sr: PySR's pick, squared error | 2 | 0/2 (0%) | 1 | 1/2 (50%) | 1 | 2.990 | 2.460 |
| outside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 4 | 1/4 (25%) | 1 | 2/4 (50%) | 1 | 1.214 | 1.708 |
| outside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 3 | 1/3 (33%) | 1 | 1/3 (33%) | 1 | 0.294 | 0.199 |
| outside the class | three points pooled | h_pen_st: the same with the stable check | 4 | 1/4 (25%) | 1 | 2/4 (50%) | 1 | 1.214 | 1.708 |
| outside the class | three points pooled | h_cf_st: the same with the stable check | 3 | 1/3 (33%) | 1 | 1/3 (33%) | 1 | 0.294 | 0.199 |
| outside the class | three points pooled | cross-validated sieve | 4 | 2/4 (50%) | 1 | 2/4 (50%) | 0 | 1.214 | 1.415 |
| outside the class | three points pooled | penalized sieve | 4 | 2/4 (50%) | 1 | 2/4 (50%) | 0 | 1.214 | 1.738 |
| outside the class | three points pooled | kernel IV, tuned | 4 | 1/4 (25%) | 0.625 | 3/4 (75%) | 0 | 1.214 | 1.531 |
| outside the class | three points pooled | RKHS minimax | 4 | 1/4 (25%) | 0.625 | 3/4 (75%) | 0 | 1.214 | 0.286 |
| outside the class | three points pooled | control-function spline (assumes the condition) | 3 | 1/3 (33%) | 1 | 2/3 (67%) | 0 | 0.294 | 0.059 |
| inside the class | 50% of x | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.066 |
| inside the class | 50% of x | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0.026 | 0.004 |
| inside the class | 50% of x | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.272 |
| inside the class | 50% of x | h_pen: p3 if amended positive (coded), else penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | h_cf: p3 if amended positive (coded), else CF spline | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | h_pen_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | h_cf_st: the same with the stable check | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0.026 | 0.026 |
| inside the class | 50% of x | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.190 |
| inside the class | 50% of x | kernel IV, tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.163 |
| inside the class | 50% of x | RKHS minimax | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.386 |
| inside the class | 50% of x | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 0.026 | 0.140 |
| inside the class | three points pooled | c1: one search + templates | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | b: templates alone | 3 | 2/3 (67%) | 1 | 1/3 (33%) | 0 | 0.026 | 0.066 |
| inside the class | three points pooled | s3only: three searches, no templates | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | o: p3 + the true form | 3 | 0/3 (0%) | 0.25 | 3/3 (100%) | 0 | 0.026 | 0.004 |
| inside the class | three points pooled | sr: PySR's pick, squared error | 3 | 3/3 (100%) | 0.25 | 0/3 (0%) | 0 | 0.026 | 0.272 |
| inside the class | three points pooled | h_pen: p3 if amended positive (coded), else penalized sieve | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | h_cf: p3 if amended positive (coded), else CF spline | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | h_pen_st: the same with the stable check | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | h_cf_st: the same with the stable check | 3 | 0/3 (0%) | nan | 0/3 (0%) | 3 | 0.026 | 0.026 |
| inside the class | three points pooled | cross-validated sieve | 3 | 3/3 (100%) | 0.25 | 0/3 (0%) | 0 | 0.026 | 0.513 |
| inside the class | three points pooled | penalized sieve | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 0.106 | 2.674 |
| inside the class | three points pooled | kernel IV, tuned | 3 | 2/3 (67%) | 1 | 1/3 (33%) | 0 | 0.026 | 0.144 |
| inside the class | three points pooled | RKHS minimax | 3 | 2/3 (67%) | 1 | 1/3 (33%) | 0 | 0.026 | 0.232 |
| inside the class | three points pooled | control-function spline (assumes the condition) | 3 | 3/3 (100%) | 0.25 | 0/3 (0%) | 0 | 0.026 | 0.140 |

## 7. By seed index

Each seed index has one run per law and cell: 60 outside the class and 36 inside it. The samples of a seed index share nothing.

| Seed index | Runs outside | p3 within 0.2 | Median error p3 | b | penalized sieve | h_pen | p3 closer than b | Penalized sieve closer than p3 | Amended positive (coded) | of which within 0.2 | Runs inside | p3 closer than the penalized sieve | Amended positive (coded) | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1990000 | 0 | – | – | – | – | – | – | – | 0 | – | 1 | 1/1 (100%) | 1 | 1/1 (100%) |
| 1990001 | 1 | 0/1 (0%) | 0.785 | 0.779 | 0.608 | 0.608 | 0/1 (0%) | 1/1 (100%) | 0 | – | 0 | – | 0 | – |
| 1990002 | 1 | 1/1 (100%) | 0.068 | 0.065 | 0.082 | 0.068 | 0/1 (0%) | 0/1 (0%) | 1 | 1/1 (100%) | 0 | – | 0 | – |
| all | 2 | 1/2 (50%) | 0.427 | 0.422 | 0.345 | 0.338 | 0/2 (0%) | 1/2 (50%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) | 1 | 1/1 (100%) |

- per-seed share of runs of p3 within 0.2 outside the class: 1990001: 0/1, 1990002: 1/1
- standard deviation across 2 seed indices: 70.7 points; pooled share 1/2 (50.0%)
- binomial standard deviation of a share of 1 independent runs at the pooled share: 50.0 points (runs on one law are not exchangeable with runs on another, so this is a reference and not a test)

## 8. Failures and wall times

| Failure | Count | Out of |
|---|---|---|
| Search failed (records with an error; a failed search is repeated) | 0 | 9 searches |
| Sample whose scoring raised | 0 | 3 scoring records |
| Candidate set that raised | 0 | 13 sets |
| Refit without a finite J | 0 | 110 refits |
| Two-step fit inside the report without a finite J | 0 | 115 fits |
| S statistic not finite | 5 | 230 S statistics (guarded and unguarded) |
| Pilot weight rank deficient | 0 | 3 samples |
| Sample whose analysis raised | 0 | 3 analysis records |
| Baseline that raised | 0 | 3 samples |
| Formula that could not be evaluated | 0 | 3 samples |
| Stable check that raised | 0 | 3 samples |
| Coded check not computable (deviation infinite) | 0 | 13 sets |
| Stable check infinite | 0 | 13 sets |

Wall times in seconds per sample, as run (the machine ran other jobs; a search is multithreaded, so its wall time is not its processor time).

| Stage | N | Median | 90th percentile | Sum |
|---|---|---|---|---|
| search s1 | 3 | 53.1 | 188.8 | 278 |
| search s2 | 3 | 36.8 | 61.2 | 128 |
| search s3 | 3 | 32.8 | 60.5 | 118 |
| c1: refit and selection (the set scored alone) | 3 | 19.4 | 43.2 | 73 |
| c1: report (the set scored alone) | 3 | 5.2 | 6.0 | 16 |
| c1: report, unguarded (the set scored alone) | 3 | 5.7 | 7.3 | 18 |
| c1: check (the set scored alone) | 3 | 0.0 | 0.0 | 0 |
| p3: refit and selection (the set scored alone) | 3 | 39.9 | 74.9 | 135 |
| p3: report (the set scored alone) | 3 | 10.5 | 14.7 | 35 |
| p3: report, unguarded (the set scored alone) | 3 | 10.2 | 17.1 | 37 |
| p3: check (the set scored alone) | 3 | 0.0 | 0.0 | 0 |
| b: refit and selection (the set scored alone) | 3 | 12.1 | 31.0 | 48 |
| b: report (the set scored alone) | 3 | 4.2 | 4.6 | 13 |
| b: report, unguarded (the set scored alone) | 3 | 4.9 | 5.2 | 15 |
| b: check (the set scored alone) | 3 | 0.0 | 0.0 | 0 |
| s3only: refit and selection (the set scored alone) | 3 | 39.7 | 74.8 | 134 |
| s3only: report (the set scored alone) | 3 | 8.4 | 13.0 | 28 |
| s3only: report, unguarded (the set scored alone) | 3 | 7.2 | 15.1 | 28 |
| s3only: check (the set scored alone) | 3 | 0.0 | 0.0 | 0 |
| o: refit and selection (the set scored alone) | 1 | 19.9 | 19.9 | 20 |
| o: report (the set scored alone) | 1 | 10.8 | 10.8 | 11 |
| o: report, unguarded (the set scored alone) | 1 | 10.4 | 10.4 | 10 |
| o: check (the set scored alone) | 1 | 0.0 | 0.0 | 0 |
| scoring of all sets of a sample, as run | 3 | 89.1 | 97.7 | 236 |
| analysis: sieve | 3 | 0.2 | 0.2 | 1 |
| analysis: pen | 3 | 0.2 | 0.2 | 1 |
| analysis: kiv_tuned | 3 | 1.1 | 1.2 | 3 |
| analysis: rkhs | 3 | 0.9 | 1.8 | 4 |
| analysis: cf | 3 | 0.0 | 0.0 | 0 |
| analysis: stable_check | 3 | 0.7 | 0.8 | 2 |
| analysis of a sample, as run | 3 | 3.6 | 4.3 | 11 |
| ALL: searches + scoring + analysis of a sample (worker-seconds) | 3 | 276.8 | 295.8 | 771 |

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
| cell strong | 1 | 174 |
| cell D9 | 1 | 178 |
| cell het | 1 | 172 |
