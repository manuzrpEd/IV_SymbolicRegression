# Phase 18: the final procedure (three searches pooled) against its simpler competitors

3 samples analysed of 4 in the trial. Written by `experiments/phase18.py --part report`; the specification is the docstring of that file. Errors are RMS(f_hat - f0)/sd(f0) over the sample unless a fresh sample, the derivative or the central 80% of x is named. The amended verdict is positive when the report is concordant and the control-function deviation is at most 0.1. Intervals in brackets are 95% percentile intervals of a bootstrap over laws (2000 resamples). "Equal" counts errors that differ by less than 1e-9 (the same formula selected); the sign test leaves them out.

THIS IS A TRIAL on a seed outside the design. Its numbers test the code and are not results.

## 1. Attribution: what each source of candidates adds

### 1.1 Errors of every estimator

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | c1: one search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | b: templates alone | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | s1only: one search, no templates | 1 | 0.727 | 0.727 | 0.674 | 0.674 | 0.920 | 0.920 | 0.633 | 0.633 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| outside the class | s3only: three searches, no templates | 1 | 0.527 | 0.527 | 0.508 | 0.508 | 0.936 | 0.936 | 0.482 | 0.482 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| outside the class | m: moment-loss search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | e: distilled sieve + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | f: distilled CF spline + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | a: six fronts + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0.512 | 0.512 | 0.478 | 0.478 | 0.930 | 0.930 | 0.492 | 0.492 | 0/1 (0%) | 0/1 (0%) | 10 | 4 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0.398 | 0.398 | 0.410 | 0.410 | 0.924 | 0.924 | 0.300 | 0.300 | 0/1 (0%) | 0/1 (0%) | 12 | 4 |
| outside the class | sr: PySR's pick, squared error | 1 | 1.291 | 1.291 | 1.219 | 1.219 | 0.969 | 0.969 | 1.048 | 1.048 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| inside the class | p3: three searches + templates (final) | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| inside the class | c1: one search + templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| inside the class | b: templates alone | 2 | 0.120 | 0.159 | 0.223 | 0.229 | 0.105 | 0.110 | 0.024 | 0.027 | 1/2 (50%) | 2/2 (100%) | 10.0 | 3.0 |
| inside the class | s1only: one search, no templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| inside the class | s3only: three searches, no templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| inside the class | m: moment-loss search + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| inside the class | e: distilled sieve + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| inside the class | f: distilled CF spline + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | a: six fronts + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | o: p3 + the true form | 2 | 0.008 | 0.009 | 0.006 | 0.007 | 0.010 | 0.012 | 0.006 | 0.006 | 2/2 (100%) | 2/2 (100%) | 8.0 | 2.0 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 0.184 | 0.184 | 0.128 | 0.128 | 1.215 | 1.215 | 0.189 | 0.189 | 0/1 (0%) | 1/1 (100%) | 21 | 4 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 0.049 | 0.049 | 0.312 | 0.312 | 0.106 | 0.106 | 0.022 | 0.022 | 1/1 (100%) | 1/1 (100%) | 13 | 4 |
| inside the class | sr: PySR's pick, squared error | 2 | 0.138 | 0.143 | 0.106 | 0.114 | 0.251 | 0.299 | 0.114 | 0.132 | 0/2 (0%) | 2/2 (100%) | 7.5 | 1.5 |
| outside the class, cell strong | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | c1: one search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | b: templates alone | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | s1only: one search, no templates | 1 | 0.727 | 0.727 | 0.674 | 0.674 | 0.920 | 0.920 | 0.633 | 0.633 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| outside the class, cell strong | s3only: three searches, no templates | 1 | 0.527 | 0.527 | 0.508 | 0.508 | 0.936 | 0.936 | 0.482 | 0.482 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| outside the class, cell strong | m: moment-loss search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | e: distilled sieve + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | f: distilled CF spline + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | a: six fronts + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 0.512 | 0.512 | 0.478 | 0.478 | 0.930 | 0.930 | 0.492 | 0.492 | 0/1 (0%) | 0/1 (0%) | 10 | 4 |
| outside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 0.398 | 0.398 | 0.410 | 0.410 | 0.924 | 0.924 | 0.300 | 0.300 | 0/1 (0%) | 0/1 (0%) | 12 | 4 |
| outside the class, cell strong | sr: PySR's pick, squared error | 1 | 1.291 | 1.291 | 1.219 | 1.219 | 0.969 | 0.969 | 1.048 | 1.048 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| inside the class, cell strong | p3: three searches + templates (final) | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | c1: one search + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | b: templates alone | 1 | 0.080 | 0.080 | 0.229 | 0.229 | 0.100 | 0.100 | 0.027 | 0.027 | 1/1 (100%) | 1/1 (100%) | 10 | 3 |
| inside the class, cell strong | s1only: one search, no templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | s3only: three searches, no templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | m: moment-loss search + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| inside the class, cell strong | e: distilled sieve + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| inside the class, cell strong | f: distilled CF spline + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | a: six fronts + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | o: p3 + the true form | 1 | 0.009 | 0.009 | 0.007 | 0.007 | 0.012 | 0.012 | 0.006 | 0.006 | 1/1 (100%) | 1/1 (100%) | 8 | 2 |
| inside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 0.184 | 0.184 | 0.128 | 0.128 | 1.215 | 1.215 | 0.189 | 0.189 | 0/1 (0%) | 1/1 (100%) | 21 | 4 |
| inside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 0.049 | 0.049 | 0.312 | 0.312 | 0.106 | 0.106 | 0.022 | 0.022 | 1/1 (100%) | 1/1 (100%) | 13 | 4 |
| inside the class, cell strong | sr: PySR's pick, squared error | 1 | 0.143 | 0.143 | 0.097 | 0.097 | 0.204 | 0.204 | 0.096 | 0.096 | 0/1 (0%) | 1/1 (100%) | 8 | 1 |
| inside the class, cell strong8 | p3: three searches + templates (final) | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong8 | c1: one search + templates | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong8 | b: templates alone | 1 | 0.159 | 0.159 | 0.217 | 0.217 | 0.110 | 0.110 | 0.020 | 0.020 | 0/1 (0%) | 1/1 (100%) | 10 | 3 |
| inside the class, cell strong8 | s1only: one search, no templates | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong8 | s3only: three searches, no templates | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong8 | o: p3 + the true form | 1 | 0.007 | 0.007 | 0.006 | 0.006 | 0.007 | 0.007 | 0.005 | 0.005 | 1/1 (100%) | 1/1 (100%) | 8 | 2 |
| inside the class, cell strong8 | sr: PySR's pick, squared error | 1 | 0.132 | 0.132 | 0.114 | 0.114 | 0.299 | 0.299 | 0.132 | 0.132 | 0/1 (0%) | 1/1 (100%) | 7 | 2 |
| family xwave | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | c1: one search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | b: templates alone | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | s1only: one search, no templates | 1 | 0.727 | 0.727 | 0.674 | 0.674 | 0.920 | 0.920 | 0.633 | 0.633 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| family xwave | s3only: three searches, no templates | 1 | 0.527 | 0.527 | 0.508 | 0.508 | 0.936 | 0.936 | 0.482 | 0.482 | 0/1 (0%) | 0/1 (0%) | 10 | 3 |
| family xwave | m: moment-loss search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | e: distilled sieve + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | f: distilled CF spline + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | a: six fronts + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | ds: PySR's pick, distilled sieve | 1 | 0.512 | 0.512 | 0.478 | 0.478 | 0.930 | 0.930 | 0.492 | 0.492 | 0/1 (0%) | 0/1 (0%) | 10 | 4 |
| family xwave | dc: PySR's pick, distilled CF spline | 1 | 0.398 | 0.398 | 0.410 | 0.410 | 0.924 | 0.924 | 0.300 | 0.300 | 0/1 (0%) | 0/1 (0%) | 12 | 4 |
| family xwave | sr: PySR's pick, squared error | 1 | 1.291 | 1.291 | 1.219 | 1.219 | 0.969 | 0.969 | 1.048 | 1.048 | 0/1 (0%) | 0/1 (0%) | 4 | 1 |
| family random | p3: three searches + templates (final) | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| family random | c1: one search + templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| family random | b: templates alone | 2 | 0.120 | 0.159 | 0.223 | 0.229 | 0.105 | 0.110 | 0.024 | 0.027 | 1/2 (50%) | 2/2 (100%) | 10.0 | 3.0 |
| family random | s1only: one search, no templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| family random | s3only: three searches, no templates | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| family random | m: moment-loss search + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| family random | e: distilled sieve + templates | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |
| family random | f: distilled CF spline + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| family random | a: six fronts + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| family random | o: p3 + the true form | 2 | 0.008 | 0.009 | 0.006 | 0.007 | 0.010 | 0.012 | 0.006 | 0.006 | 2/2 (100%) | 2/2 (100%) | 8.0 | 2.0 |
| family random | ds: PySR's pick, distilled sieve | 1 | 0.184 | 0.184 | 0.128 | 0.128 | 1.215 | 1.215 | 0.189 | 0.189 | 0/1 (0%) | 1/1 (100%) | 21 | 4 |
| family random | dc: PySR's pick, distilled CF spline | 1 | 0.049 | 0.049 | 0.312 | 0.312 | 0.106 | 0.106 | 0.022 | 0.022 | 1/1 (100%) | 1/1 (100%) | 13 | 4 |
| family random | sr: PySR's pick, squared error | 2 | 0.138 | 0.143 | 0.106 | 0.114 | 0.251 | 0.299 | 0.114 | 0.132 | 0/2 (0%) | 2/2 (100%) | 7.5 | 1.5 |

### 1.2 p3 against each competitor, error in the sample

| Runs | Competitor | N | p3 closer | Sign test over runs, p | Competitor closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | competitor | 90th percentile: p3 | competitor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| outside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| outside the class | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| outside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| inside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| inside the class | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.120 | 0.021 | 0.159 |
| inside the class | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| inside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| inside the class | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.019 | 0.008 | 0.021 | 0.009 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| inside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.138 | 0.021 | 0.143 |
| outside the class, cell strong | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| outside the class, cell strong | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| outside the class, cell strong | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| outside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| outside the class, cell strong | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| inside the class, cell strong | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.080 | 0.021 | 0.080 |
| inside the class, cell strong | s1only: one search, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class, cell strong | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class, cell strong | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.009 | 0.021 | 0.009 |
| inside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| inside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| inside the class, cell strong | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.143 | 0.021 | 0.143 |
| inside the class, cell strong8 | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class, cell strong8 | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.159 | 0.017 | 0.159 |
| inside the class, cell strong8 | s1only: one search, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class, cell strong8 | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class, cell strong8 | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.017 | 0.007 | 0.017 | 0.007 |
| inside the class, cell strong8 | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.132 | 0.017 | 0.132 |
| family xwave | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| family xwave | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| family xwave | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| family xwave | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| family xwave | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| family random | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| family random | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.120 | 0.021 | 0.159 |
| family random | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| family random | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| family random | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| family random | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| family random | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| family random | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| family random | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.019 | 0.008 | 0.021 | 0.009 |
| family random | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| family random | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| family random | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.138 | 0.021 | 0.143 |

### 1.3 c1 against each competitor, error in the sample

| Runs | Competitor | N | c1 closer | Sign test over runs, p | Competitor closer | Equal | Laws with c1 closer in a majority of runs | Median: c1 | competitor | 90th percentile: c1 | competitor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| outside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| outside the class | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| outside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| inside the class | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.120 | 0.021 | 0.159 |
| inside the class | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| inside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| inside the class | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.019 | 0.008 | 0.021 | 0.009 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| inside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.138 | 0.021 | 0.143 |
| outside the class, cell strong | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| outside the class, cell strong | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| outside the class, cell strong | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| outside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| outside the class, cell strong | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| inside the class, cell strong | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.080 | 0.021 | 0.080 |
| inside the class, cell strong | s1only: one search, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class, cell strong | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| inside the class, cell strong | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| inside the class, cell strong | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.009 | 0.021 | 0.009 |
| inside the class, cell strong | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| inside the class, cell strong | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| inside the class, cell strong | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.143 | 0.021 | 0.143 |
| inside the class, cell strong8 | b: templates alone | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.159 | 0.017 | 0.159 |
| inside the class, cell strong8 | s1only: one search, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class, cell strong8 | s3only: three searches, no templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class, cell strong8 | o: p3 + the true form | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.017 | 0.007 | 0.017 | 0.007 |
| inside the class, cell strong8 | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.132 | 0.017 | 0.132 |
| family xwave | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.727 | 0.575 | 0.727 |
| family xwave | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.527 | 0.575 | 0.527 |
| family xwave | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| family xwave | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.512 | 0.575 | 0.512 |
| family xwave | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.398 | 0.575 | 0.398 |
| family xwave | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 1.291 | 0.575 | 1.291 |
| family random | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.120 | 0.021 | 0.159 |
| family random | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| family random | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| family random | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| family random | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |
| family random | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| family random | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.021 | 0.021 | 0.021 | 0.021 |
| family random | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.019 | 0.008 | 0.021 | 0.009 |
| family random | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.184 | 0.021 | 0.184 |
| family random | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.049 | 0.021 | 0.049 |
| family random | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.138 | 0.021 | 0.143 |

### 1.4 p3 against each competitor, the other errors (by class of law)

Error, on a fresh sample:

| Runs | Competitor | N | p3 closer | Sign test over runs, p | Competitor closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | competitor | 90th percentile: p3 | competitor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.545 | 0.674 | 0.545 | 0.674 |
| outside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.508 | 0.545 | 0.508 |
| outside the class | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.545 | 0.545 | 0.545 | 0.545 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.478 | 0.545 | 0.478 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.410 | 0.545 | 0.410 |
| outside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.545 | 1.219 | 0.545 | 1.219 |
| inside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.018 | 0.223 | 0.018 | 0.229 |
| inside the class | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.048 | 0.018 | 0.048 |
| inside the class | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.048 | 0.018 | 0.048 |
| inside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.018 | 0.018 | 0.018 | 0.018 |
| inside the class | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.018 | 0.006 | 0.018 | 0.007 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.128 | 0.018 | 0.128 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.312 | 0.018 | 0.312 |
| inside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.018 | 0.106 | 0.018 | 0.114 |

Error, derivative:

| Runs | Competitor | N | p3 closer | Sign test over runs, p | Competitor closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | competitor | 90th percentile: p3 | competitor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | s1only: one search, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.920 | 0.937 | 0.920 |
| outside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.936 | 0.937 | 0.936 |
| outside the class | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.937 | 0.937 | 0.937 | 0.937 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.930 | 0.937 | 0.930 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.924 | 0.937 | 0.924 |
| outside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.937 | 0.969 | 0.937 | 0.969 |
| inside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.026 | 0.026 | 0.031 | 0.031 |
| inside the class | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.026 | 0.105 | 0.031 | 0.110 |
| inside the class | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.026 | 0.026 | 0.031 | 0.031 |
| inside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.026 | 0.026 | 0.031 | 0.031 |
| inside the class | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.111 | 0.031 | 0.111 |
| inside the class | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.111 | 0.031 | 0.111 |
| inside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.031 | 0.031 | 0.031 | 0.031 |
| inside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.031 | 0.031 | 0.031 | 0.031 |
| inside the class | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.026 | 0.010 | 0.031 | 0.012 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 1.215 | 0.031 | 1.215 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.106 | 0.031 | 0.106 |
| inside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.026 | 0.251 | 0.031 | 0.299 |

Error, central 80% of x:

| Runs | Competitor | N | p3 closer | Sign test over runs, p | Competitor closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | competitor | 90th percentile: p3 | competitor |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | b: templates alone | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | s1only: one search, no templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.540 | 0.633 | 0.540 | 0.633 |
| outside the class | s3only: three searches, no templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.482 | 0.540 | 0.482 |
| outside the class | m: moment-loss search + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | e: distilled sieve + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.540 | 0.540 | 0.540 | 0.540 |
| outside the class | ds: PySR's pick, distilled sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.492 | 0.540 | 0.492 |
| outside the class | dc: PySR's pick, distilled CF spline | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.300 | 0.540 | 0.300 |
| outside the class | sr: PySR's pick, squared error | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.540 | 1.048 | 0.540 | 1.048 |
| inside the class | c1: one search + templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.012 | 0.012 | 0.017 | 0.017 |
| inside the class | b: templates alone | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.012 | 0.024 | 0.017 | 0.027 |
| inside the class | s1only: one search, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.012 | 0.012 | 0.017 | 0.017 |
| inside the class | s3only: three searches, no templates | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.012 | 0.012 | 0.017 | 0.017 |
| inside the class | m: moment-loss search + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.031 | 0.017 | 0.031 |
| inside the class | e: distilled sieve + templates | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.031 | 0.017 | 0.031 |
| inside the class | f: distilled CF spline + templates | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | a: six fronts + templates | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.017 | 0.017 | 0.017 | 0.017 |
| inside the class | o: p3 + the true form | 2 | 0/2 (0%) | 0.5 | 2/2 (100%) | 0 | 0 of 1 | 0.012 | 0.006 | 0.017 | 0.006 |
| inside the class | ds: PySR's pick, distilled sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.189 | 0.017 | 0.189 |
| inside the class | dc: PySR's pick, distilled CF spline | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.022 | 0.017 | 0.022 |
| inside the class | sr: PySR's pick, squared error | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.012 | 0.114 | 0.017 | 0.132 |

### 1.5 Where the selected formula comes from, and whether a candidate has the true form

| Runs | Set | N | Selected from a search and not a template | Selected formula in s1 | s2 | s3 | Median candidates | Smallest error among the candidates: median | within 0.2 | Selected: within 0.2 |
|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 43.000 | 0.490 | 0/1 (0%) | 0/1 (0%) |
| outside the class | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 24.000 | 0.562 | 0/1 (0%) | 0/1 (0%) |
| outside the class | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 73.000 | 0.442 | 0/1 (0%) | 0/1 (0%) |
| inside the class | p3 | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 34.000 | 0.010 | 2/2 (100%) | 2/2 (100%) |
| inside the class | c1 | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 19.000 | 0.016 | 2/2 (100%) | 2/2 (100%) |
| inside the class | a | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 60.000 | 0.014 | 1/1 (100%) | 1/1 (100%) |
| outside the class, cell strong | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 43.000 | 0.490 | 0/1 (0%) | 0/1 (0%) |
| outside the class, cell strong | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 24.000 | 0.562 | 0/1 (0%) | 0/1 (0%) |
| outside the class, cell strong | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 73.000 | 0.442 | 0/1 (0%) | 0/1 (0%) |
| inside the class, cell strong | p3 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 34.000 | 0.014 | 1/1 (100%) | 1/1 (100%) |
| inside the class, cell strong | c1 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 19.000 | 0.021 | 1/1 (100%) | 1/1 (100%) |
| inside the class, cell strong | a | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 60.000 | 0.014 | 1/1 (100%) | 1/1 (100%) |
| inside the class, cell strong8 | p3 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 34.000 | 0.006 | 1/1 (100%) | 1/1 (100%) |
| inside the class, cell strong8 | c1 | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 19.000 | 0.011 | 1/1 (100%) | 1/1 (100%) |
| family xwave | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 43.000 | 0.490 | 0/1 (0%) | 0/1 (0%) |
| family xwave | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 24.000 | 0.562 | 0/1 (0%) | 0/1 (0%) |
| family xwave | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 73.000 | 0.442 | 0/1 (0%) | 0/1 (0%) |
| family random | p3 | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 34.000 | 0.010 | 2/2 (100%) | 2/2 (100%) |
| family random | c1 | 2 | 2/2 (100%) | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 19.000 | 0.016 | 2/2 (100%) | 2/2 (100%) |
| family random | a | 1 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 60.000 | 0.014 | 1/1 (100%) | 1/1 (100%) |

Laws inside the class. "True form" is the test of `symiv.recovery.form_recovered` without the bound on the number of constants; "with the bound" adds that the candidate has no more constants than the law. Set o holds the true form by construction, so its row measures estimation and selection alone; the textbook laws are on the menu of templates, so every set with templates holds their form.

| Runs | Set | N | A candidate has the true form | with the bound | The selected formula has the true form | with the bound | Selected within 0.1 | within 0.2 |
|---|---|---|---|---|---|---|---|---|
| inside the class | c1 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | p3 | 2 | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | c2 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | c3 | 2 | 2/2 (100%) | 0/2 (0%) | 1/2 (50%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | b | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 1/2 (50%) | 2/2 (100%) |
| inside the class | s1only | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | s3only | 2 | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| inside the class | m | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside the class | e | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside the class | f | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside the class | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside the class | o | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| family random | c1 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | p3 | 2 | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | c2 | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | c3 | 2 | 2/2 (100%) | 0/2 (0%) | 1/2 (50%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | b | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 1/2 (50%) | 2/2 (100%) |
| family random | s1only | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | s3only | 2 | 2/2 (100%) | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 2/2 (100%) | 2/2 (100%) |
| family random | m | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| family random | e | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| family random | f | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| family random | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| family random | o | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) |
| inside, cell strong | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | c2 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | c3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | b | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | s1only | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | s3only | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | m | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | e | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | f | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | a | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong | o | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | c2 | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | c3 | 1 | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | b | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) |
| inside, cell strong8 | s1only | 1 | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | s3only | 1 | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0/1 (0%) | 1/1 (100%) | 1/1 (100%) |
| inside, cell strong8 | o | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) |

### 1.6 By law: median error in the sample

| Law | Family | N | p3 | c1 | b | s1only | s3only | m | e | f | a | o | ds | dc | sr | p3 closer than b | p3 closer than c1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| p18_xwave_1 | xwave | 1 | 0.575 | 0.575 | 0.575 | 0.727 | 0.527 | 0.575 | 0.575 | 0.575 | 0.575 | – | 0.512 | 0.398 | 1.291 | 0/1 (0%) | 0/1 (0%) |
| p18_g01 | random | 2 | 0.019 | 0.019 | 0.120 | 0.019 | 0.019 | 0.042 | 0.042 | 0.021 | 0.021 | 0.008 | 0.184 | 0.049 | 0.138 | 2/2 (100%) | 0/2 (0%) |

## 2. The final procedure against one search

Errors: the rows of c1 in section 1.2. Verdicts and stability:

| Runs | N | Amended positive: p3 | c1 | both | p3 only | c1 only | Same form selected by p3 and c1 | Three single searches: one form | Largest pairwise distance: median | 90th pct | at most 0.1 | at most 0.2 | Three amended verdicts agree | Three report verdicts agree | c1 amended positive | of which positive in all three | of which p3 positive |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0.000 | 0.000 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0 | – | – |
| inside the class | 2 | 2/2 (100%) | 2/2 (100%) | 2 | 0 | 0 | 2/2 (100%) | 0/2 (0%) | 0.022 | 0.027 | 2/2 (100%) | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) | 2 | 1/2 (50%) | 2/2 (100%) |
| outside the class, cell strong | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0.000 | 0.000 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0 | – | – |
| inside the class, cell strong | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 0 | 0 | 1/1 (100%) | 0/1 (0%) | 0.027 | 0.027 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 | 1/1 (100%) | 1/1 (100%) |
| inside the class, cell strong8 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 0 | 0 | 1/1 (100%) | 0/1 (0%) | 0.016 | 0.016 | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 1 | 0/1 (0%) | 1/1 (100%) |
| family xwave | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 1/1 (100%) | 1/1 (100%) | 0.000 | 0.000 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0 | – | – |
| family random | 2 | 2/2 (100%) | 2/2 (100%) | 2 | 0 | 0 | 2/2 (100%) | 0/2 (0%) | 0.022 | 0.027 | 2/2 (100%) | 2/2 (100%) | 1/2 (50%) | 1/2 (50%) | 2 | 1/2 (50%) | 2/2 (100%) |

## 3. The verdict as a selective prediction

### 3.1 By class of law, by cell and by family

| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with a positive verdict farther than 0.2 | Runs within 0.2 | of which the verdict is withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | p3 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | p3 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | p3 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | c1 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | c1 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | c1 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class | c1 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| inside the class | p3 | report alone, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| inside the class | p3 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| inside the class | p3 | report alone, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| inside the class | p3 | amended, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| inside the class | c1 | report alone, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| inside the class | c1 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| inside the class | c1 | report alone, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| inside the class | c1 | amended, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| outside the class, cell strong | p3 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | p3 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | p3 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | p3 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | c1 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | c1 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | c1 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| outside the class, cell strong | c1 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| inside the class, cell strong | p3 | report alone, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong | p3 | amended, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong | p3 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 1 | 1/1 (100%) |
| inside the class, cell strong | p3 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 1 | 1/1 (100%) |
| inside the class, cell strong | c1 | report alone, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong | c1 | amended, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong | c1 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 1 | 1/1 (100%) |
| inside the class, cell strong | c1 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 1 | 1/1 (100%) |
| inside the class, cell strong8 | p3 | report alone, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | p3 | amended, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | p3 | report alone, unguarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | p3 | amended, unguarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | c1 | report alone, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | c1 | amended, guarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | c1 | report alone, unguarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| inside the class, cell strong8 | c1 | amended, unguarded | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 1 | 0/1 (0%) |
| family xwave | p3 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | p3 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | p3 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | p3 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | c1 | report alone, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | c1 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | c1 | report alone, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family xwave | c1 | amended, unguarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| family random | p3 | report alone, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| family random | p3 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| family random | p3 | report alone, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| family random | p3 | amended, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| family random | c1 | report alone, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| family random | c1 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| family random | c1 | report alone, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |
| family random | c1 | amended, unguarded | 2 | 1/2 (50%) | 1/1 (100%) | 1/1 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 1/2 (50%) |

### 3.2 By law (p3, amended, guarded; and c1)

| Runs | Set | Verdict | N | Positive | of which within 0.1 | within 0.2 (pooled over runs) | Laws with a positive verdict | Mean over those laws of the share within 0.2 | Laws with a positive verdict farther than 0.2 | Runs within 0.2 | of which the verdict is withheld |
|---|---|---|---|---|---|---|---|---|---|---|---|
| p18_xwave_1 | p3 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| p18_xwave_1 | c1 | amended, guarded | 1 | 0/1 (0%) | – | – | 0 of 1 (1 with none) | – | 0 | 0 | – |
| p18_g01 | p3 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |
| p18_g01 | c1 | amended, guarded | 2 | 2/2 (100%) | 2/2 (100%) | 2/2 (100%) | 1 of 1 (0 with none) | 100.0% | 0 | 2 | 0/2 (0%) |

### 3.3 Verdicts against errors

p3, guarded report, laws outside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Positive, withheld by the check | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Discordant | 1/1 (100%) | 0 | 0 | 1 |
| Rejected | 0/1 (0%) | 0 | 0 | 0 |
| All | 1/1 (100%) | 0 | 0 | 1 |

p3, guarded report, laws inside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 2/2 (100%) | 2 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 2/2 (100%) | 2 | 0 | 0 |
| Positive, withheld by the check | 0/2 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
| Discordant | 0/2 (0%) | 0 | 0 | 0 |
| Rejected | 0/2 (0%) | 0 | 0 | 0 |
| All | 2/2 (100%) | 2 | 0 | 0 |

p3, unguarded report, laws outside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Positive, withheld by the check | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Discordant | 1/1 (100%) | 0 | 0 | 1 |
| Rejected | 0/1 (0%) | 0 | 0 | 0 |
| All | 1/1 (100%) | 0 | 0 | 1 |

p3, unguarded report, laws inside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 1/2 (50%) | 1 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 1/2 (50%) | 1 | 0 | 0 |
| Positive, withheld by the check | 0/2 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
| Discordant | 1/2 (50%) | 1 | 0 | 0 |
| Rejected | 0/2 (0%) | 0 | 0 | 0 |
| All | 2/2 (100%) | 2 | 0 | 0 |

c1, guarded report, laws outside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Positive, withheld by the check | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Discordant | 1/1 (100%) | 0 | 0 | 1 |
| Rejected | 0/1 (0%) | 0 | 0 | 0 |
| All | 1/1 (100%) | 0 | 0 | 1 |

c1, guarded report, laws inside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 2/2 (100%) | 2 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 2/2 (100%) | 2 | 0 | 0 |
| Positive, withheld by the check | 0/2 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
| Discordant | 0/2 (0%) | 0 | 0 | 0 |
| Rejected | 0/2 (0%) | 0 | 0 | 0 |
| All | 2/2 (100%) | 2 | 0 | 0 |

c1, unguarded report, laws outside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Positive, withheld by the check | 0/1 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/1 (0%) | 0 | 0 | 0 |
| Discordant | 1/1 (100%) | 0 | 0 | 1 |
| Rejected | 0/1 (0%) | 0 | 0 | 0 |
| All | 1/1 (100%) | 0 | 0 | 1 |

c1, unguarded report, laws inside the class:

| Verdict | Runs | Within 0.1 | Between 0.1 and 0.2 | Farther than 0.2 |
|---|---|---|---|---|
| Amended positive | 1/2 (50%) | 1 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
|   of which other forms are not rejected | 1/2 (50%) | 1 | 0 | 0 |
| Positive, withheld by the check | 0/2 (0%) | 0 | 0 | 0 |
|   of which the selected form alone is not rejected | 0/2 (0%) | 0 | 0 | 0 |
| Discordant | 1/2 (50%) | 1 | 0 | 0 |
| Rejected | 0/2 (0%) | 0 | 0 | 0 |
| All | 2/2 (100%) | 2 | 0 | 0 |

### 3.4 The guards, side by side

| Runs | Set | N | Concordant: guarded | unguarded | both | Rejected: guarded | unguarded | Median forms not rejected besides the selected: guarded | unguarded | Only the selected form not rejected: guarded | unguarded |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 15.000 | 17.000 | 0/1 (0%) | 0/1 (0%) |
| outside the class | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 9.000 | 11.000 | 0/1 (0%) | 0/1 (0%) |
| inside the class | p3 | 2 | 2/2 (100%) | 1/2 (50%) | 1 | 0 | 0 | 7.500 | 9.000 | 0/2 (0%) | 0/2 (0%) |
| inside the class | c1 | 2 | 2/2 (100%) | 1/2 (50%) | 1 | 0 | 0 | 2.500 | 4.000 | 0/2 (0%) | 0/2 (0%) |
| outside the class, cell strong | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 15.000 | 17.000 | 0/1 (0%) | 0/1 (0%) |
| outside the class, cell strong | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 9.000 | 11.000 | 0/1 (0%) | 0/1 (0%) |
| inside the class, cell strong | p3 | 1 | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 0 | 8.000 | 10.000 | 0/1 (0%) | 0/1 (0%) |
| inside the class, cell strong | c1 | 1 | 1/1 (100%) | 0/1 (0%) | 0 | 0 | 0 | 2.000 | 4.000 | 0/1 (0%) | 0/1 (0%) |
| inside the class, cell strong8 | p3 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 0 | 0 | 7.000 | 8.000 | 0/1 (0%) | 0/1 (0%) |
| inside the class, cell strong8 | c1 | 1 | 1/1 (100%) | 1/1 (100%) | 1 | 0 | 0 | 3.000 | 4.000 | 0/1 (0%) | 0/1 (0%) |
| family xwave | p3 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 15.000 | 17.000 | 0/1 (0%) | 0/1 (0%) |
| family xwave | c1 | 1 | 0/1 (0%) | 0/1 (0%) | 0 | 0 | 0 | 9.000 | 11.000 | 0/1 (0%) | 0/1 (0%) |
| family random | p3 | 2 | 2/2 (100%) | 1/2 (50%) | 1 | 0 | 0 | 7.500 | 9.000 | 0/2 (0%) | 0/2 (0%) |
| family random | c1 | 2 | 2/2 (100%) | 1/2 (50%) | 1 | 0 | 0 | 2.500 | 4.000 | 0/2 (0%) | 0/2 (0%) |

### 3.5 The verdict over the whole accepted set (computed where the report is concordant)

| Runs | Set | Report concordant | Whole set computed | Whole set concordant | of which within 0.2 | Whole set concordant and the check passed | of which within 0.2 |
|---|---|---|---|---|---|---|---|
| outside the class | p3 | 0 | 0 | 0 | – | 0 | – |
| outside the class | c1 | 0 | 0 | 0 | – | 0 | – |
| inside the class | p3 | 2 | 2 | 2 | 2/2 (100%) | 2 | 2/2 (100%) |
| inside the class | c1 | 2 | 2 | 2 | 2/2 (100%) | 2 | 2/2 (100%) |

## 4. Hybrids: the formula where the amended verdict is positive, a nonparametric estimate elsewhere

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | h_pen: p3 if amended positive, else penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class | penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class | h_cf: p3 if amended positive, else CF spline | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class | control-function spline (assumes the condition) | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class | p3: three searches + templates (final) | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| inside the class | h_pen: p3 if amended positive, else penalized sieve | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | – | – |
| inside the class | penalized sieve | 2 | 0.372 | 0.471 | 0.397 | 0.498 | 1.961 | 2.978 | 0.309 | 0.455 | 0/2 (0%) | 0/2 (0%) | – | – |
| inside the class | h_cf: p3 if amended positive, else CF spline | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | – | – |
| inside the class | control-function spline (assumes the condition) | 2 | 0.064 | 0.070 | 0.120 | 0.172 | 0.208 | 0.236 | 0.030 | 0.032 | 2/2 (100%) | 2/2 (100%) | – | – |
| outside the class, cell strong | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class, cell strong | h_pen: p3 if amended positive, else penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | h_cf: p3 if amended positive, else CF spline | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | p3: three searches + templates (final) | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong | h_pen: p3 if amended positive, else penalized sieve | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | penalized sieve | 1 | 0.471 | 0.471 | 0.498 | 0.498 | 2.978 | 2.978 | 0.455 | 0.455 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | h_cf: p3 if amended positive, else CF spline | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 0.070 | 0.070 | 0.172 | 0.172 | 0.236 | 0.236 | 0.032 | 0.032 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | p3: three searches + templates (final) | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class, cell strong8 | h_pen: p3 if amended positive, else penalized sieve | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | penalized sieve | 1 | 0.274 | 0.274 | 0.296 | 0.296 | 0.945 | 0.945 | 0.163 | 0.163 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong8 | h_cf: p3 if amended positive, else CF spline | 1 | 0.017 | 0.017 | 0.017 | 0.017 | 0.021 | 0.021 | 0.007 | 0.007 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 0.057 | 0.057 | 0.067 | 0.067 | 0.180 | 0.180 | 0.028 | 0.028 | 1/1 (100%) | 1/1 (100%) | – | – |
| family xwave | p3: three searches + templates (final) | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| family xwave | h_pen: p3 if amended positive, else penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | h_cf: p3 if amended positive, else CF spline | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| family xwave | control-function spline (assumes the condition) | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| family random | p3: three searches + templates (final) | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | 9.0 | 2.0 |
| family random | h_pen: p3 if amended positive, else penalized sieve | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | – | – |
| family random | penalized sieve | 2 | 0.372 | 0.471 | 0.397 | 0.498 | 1.961 | 2.978 | 0.309 | 0.455 | 0/2 (0%) | 0/2 (0%) | – | – |
| family random | h_cf: p3 if amended positive, else CF spline | 2 | 0.019 | 0.021 | 0.018 | 0.018 | 0.026 | 0.031 | 0.012 | 0.017 | 2/2 (100%) | 2/2 (100%) | – | – |
| family random | control-function spline (assumes the condition) | 2 | 0.064 | 0.070 | 0.120 | 0.172 | 0.208 | 0.236 | 0.030 | 0.032 | 2/2 (100%) | 2/2 (100%) | – | – |

| Runs | Other | N | h_pen closer | Sign test over runs, p | Other closer | Equal | Laws with h_pen closer in a majority of runs | Median: h_pen | other | 90th percentile: h_pen | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.430 | 0.430 | 0.430 | 0.430 |
| outside the class | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.430 | 0.575 | 0.430 | 0.575 |
| inside the class | penalized sieve | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.372 | 0.021 | 0.471 |
| inside the class | p3: three searches + templates (final) | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| outside, cell strong | penalized sieve | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.430 | 0.430 | 0.430 | 0.430 |
| outside, cell strong | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.430 | 0.575 | 0.430 | 0.575 |

| Runs | Other | N | h_cf closer | Sign test over runs, p | Other closer | Equal | Laws with h_cf closer in a majority of runs | Median: h_cf | other | 90th percentile: h_cf | other |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | control-function spline (assumes the condition) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.372 | 0.372 | 0.372 | 0.372 |
| outside the class | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.372 | 0.575 | 0.372 | 0.575 |
| inside the class | control-function spline (assumes the condition) | 2 | 2/2 (100%) | 0.5 | 0/2 (0%) | 0 | 1 of 1 | 0.019 | 0.064 | 0.021 | 0.070 |
| inside the class | p3: three searches + templates (final) | 2 | 0/2 (0%) | nan | 0/2 (0%) | 2 | 0 of 1 | 0.019 | 0.019 | 0.021 | 0.021 |
| outside, cell strong | control-function spline (assumes the condition) | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.372 | 0.372 | 0.372 | 0.372 |
| outside, cell strong | p3: three searches + templates (final) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.372 | 0.575 | 0.372 | 0.575 |

## 5. The baselines against p3

Error, in the sample:

| Runs | Baseline | N | p3 closer | Sign test over runs, p | Baseline closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | baseline | 90th percentile: p3 | baseline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.510 | 0.575 | 0.510 |
| outside the class, n = 2,000, three cells | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.430 | 0.575 | 0.430 |
| outside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.624 | 0.575 | 0.624 |
| outside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.372 | 0.575 | 0.372 |
| outside the class, n = 2,000, three cells | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.506 | 0.575 | 0.506 |
| outside the class, n = 2,000, three cells | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.499 | 0.575 | 0.499 |
| inside the class, n = 2,000, three cells | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.280 | 0.021 | 0.280 |
| inside the class, n = 2,000, three cells | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.471 | 0.021 | 0.471 |
| inside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.752 | 0.021 | 0.752 |
| inside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.070 | 0.021 | 0.070 |
| inside the class, n = 2,000, three cells | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.380 | 0.021 | 0.380 |
| inside the class, n = 2,000, three cells | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.064 | 0.021 | 0.064 |
| outside the class, cell strong | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.510 | 0.575 | 0.510 |
| outside the class, cell strong | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.430 | 0.575 | 0.430 |
| outside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.624 | 0.575 | 0.624 |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.372 | 0.575 | 0.372 |
| outside the class, cell strong | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.506 | 0.575 | 0.506 |
| outside the class, cell strong | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.575 | 0.499 | 0.575 | 0.499 |
| inside the class, cell strong | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.280 | 0.021 | 0.280 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.471 | 0.021 | 0.471 |
| inside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.752 | 0.021 | 0.752 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.070 | 0.021 | 0.070 |
| inside the class, cell strong | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.380 | 0.021 | 0.380 |
| inside the class, cell strong | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.064 | 0.021 | 0.064 |
| inside the class, cell strong8 | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.115 | 0.017 | 0.115 |
| inside the class, cell strong8 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.274 | 0.017 | 0.274 |
| inside the class, cell strong8 | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.513 | 0.017 | 0.513 |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.057 | 0.017 | 0.057 |
| inside the class, cell strong8 | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.387 | 0.017 | 0.387 |
| inside the class, cell strong8 | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.046 | 0.017 | 0.046 |

Error, on a fresh sample:

| Runs | Baseline | N | p3 closer | Sign test over runs, p | Baseline closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | baseline | 90th percentile: p3 | baseline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.474 | 0.545 | 0.474 |
| outside the class, n = 2,000, three cells | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.447 | 0.545 | 0.447 |
| outside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.545 | 0.654 | 0.545 | 0.654 |
| outside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.351 | 0.545 | 0.351 |
| outside the class, n = 2,000, three cells | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.483 | 0.545 | 0.483 |
| outside the class, n = 2,000, three cells | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.496 | 0.545 | 0.496 |
| inside the class, n = 2,000, three cells | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.209 | 0.018 | 0.209 |
| inside the class, n = 2,000, three cells | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.498 | 0.018 | 0.498 |
| inside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.787 | 0.018 | 0.787 |
| inside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.172 | 0.018 | 0.172 |
| inside the class, n = 2,000, three cells | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.501 | 0.018 | 0.501 |
| inside the class, n = 2,000, three cells | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.152 | 0.018 | 0.152 |
| outside the class, cell strong | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.474 | 0.545 | 0.474 |
| outside the class, cell strong | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.447 | 0.545 | 0.447 |
| outside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.545 | 0.654 | 0.545 | 0.654 |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.351 | 0.545 | 0.351 |
| outside the class, cell strong | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.483 | 0.545 | 0.483 |
| outside the class, cell strong | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.545 | 0.496 | 0.545 | 0.496 |
| inside the class, cell strong | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.209 | 0.018 | 0.209 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.498 | 0.018 | 0.498 |
| inside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.787 | 0.018 | 0.787 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.172 | 0.018 | 0.172 |
| inside the class, cell strong | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.501 | 0.018 | 0.501 |
| inside the class, cell strong | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.018 | 0.152 | 0.018 | 0.152 |
| inside the class, cell strong8 | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.135 | 0.017 | 0.135 |
| inside the class, cell strong8 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.296 | 0.017 | 0.296 |
| inside the class, cell strong8 | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.554 | 0.017 | 0.554 |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.067 | 0.017 | 0.067 |
| inside the class, cell strong8 | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.414 | 0.017 | 0.414 |
| inside the class, cell strong8 | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.054 | 0.017 | 0.054 |

Error, derivative:

| Runs | Baseline | N | p3 closer | Sign test over runs, p | Baseline closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | baseline | 90th percentile: p3 | baseline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.931 | 0.937 | 0.931 |
| outside the class, n = 2,000, three cells | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.918 | 0.937 | 0.918 |
| outside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.937 | 0.939 | 0.937 | 0.939 |
| outside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.917 | 0.937 | 0.917 |
| outside the class, n = 2,000, three cells | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.926 | 0.937 | 0.926 |
| outside the class, n = 2,000, three cells | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.932 | 0.937 | 0.932 |
| inside the class, n = 2,000, three cells | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 1.761 | 0.031 | 1.761 |
| inside the class, n = 2,000, three cells | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 2.978 | 0.031 | 2.978 |
| inside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 2.258 | 0.031 | 2.258 |
| inside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.236 | 0.031 | 0.236 |
| inside the class, n = 2,000, three cells | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.825 | 0.031 | 0.825 |
| inside the class, n = 2,000, three cells | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.102 | 0.031 | 0.102 |
| outside the class, cell strong | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.931 | 0.937 | 0.931 |
| outside the class, cell strong | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.918 | 0.937 | 0.918 |
| outside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.937 | 0.939 | 0.937 | 0.939 |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.917 | 0.937 | 0.917 |
| outside the class, cell strong | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.926 | 0.937 | 0.926 |
| outside the class, cell strong | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.937 | 0.932 | 0.937 | 0.932 |
| inside the class, cell strong | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 1.761 | 0.031 | 1.761 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 2.978 | 0.031 | 2.978 |
| inside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 2.258 | 0.031 | 2.258 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.236 | 0.031 | 0.236 |
| inside the class, cell strong | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.825 | 0.031 | 0.825 |
| inside the class, cell strong | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.031 | 0.102 | 0.031 | 0.102 |
| inside the class, cell strong8 | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.199 | 0.021 | 0.199 |
| inside the class, cell strong8 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.945 | 0.021 | 0.945 |
| inside the class, cell strong8 | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 1.517 | 0.021 | 1.517 |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.180 | 0.021 | 0.180 |
| inside the class, cell strong8 | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.457 | 0.021 | 0.457 |
| inside the class, cell strong8 | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.142 | 0.021 | 0.142 |

Error, central 80% of x:

| Runs | Baseline | N | p3 closer | Sign test over runs, p | Baseline closer | Equal | Laws with p3 closer in a majority of runs | Median: p3 | baseline | 90th percentile: p3 | baseline |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.493 | 0.540 | 0.493 |
| outside the class, n = 2,000, three cells | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.336 | 0.540 | 0.336 |
| outside the class, n = 2,000, three cells | kernel IV | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.443 | 0.540 | 0.443 |
| outside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.266 | 0.540 | 0.266 |
| outside the class, n = 2,000, three cells | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.444 | 0.540 | 0.444 |
| outside the class, n = 2,000, three cells | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.458 | 0.540 | 0.458 |
| inside the class, n = 2,000, three cells | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.279 | 0.017 | 0.279 |
| inside the class, n = 2,000, three cells | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.455 | 0.017 | 0.455 |
| inside the class, n = 2,000, three cells | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.589 | 0.017 | 0.589 |
| inside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.032 | 0.017 | 0.032 |
| inside the class, n = 2,000, three cells | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.173 | 0.017 | 0.173 |
| inside the class, n = 2,000, three cells | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.026 | 0.017 | 0.026 |
| outside the class, cell strong | cross-validated sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.493 | 0.540 | 0.493 |
| outside the class, cell strong | penalized sieve | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.336 | 0.540 | 0.336 |
| outside the class, cell strong | kernel IV | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.443 | 0.540 | 0.443 |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.266 | 0.540 | 0.266 |
| outside the class, cell strong | kiv_tuned | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.444 | 0.540 | 0.444 |
| outside the class, cell strong | rkhs | 1 | 0/1 (0%) | 1 | 1/1 (100%) | 0 | 0 of 1 | 0.540 | 0.458 | 0.540 | 0.458 |
| inside the class, cell strong | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.279 | 0.017 | 0.279 |
| inside the class, cell strong | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.455 | 0.017 | 0.455 |
| inside the class, cell strong | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.589 | 0.017 | 0.589 |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.032 | 0.017 | 0.032 |
| inside the class, cell strong | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.173 | 0.017 | 0.173 |
| inside the class, cell strong | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.017 | 0.026 | 0.017 | 0.026 |
| inside the class, cell strong8 | cross-validated sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.046 | 0.007 | 0.046 |
| inside the class, cell strong8 | penalized sieve | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.163 | 0.007 | 0.163 |
| inside the class, cell strong8 | kernel IV | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.337 | 0.007 | 0.337 |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.028 | 0.007 | 0.028 |
| inside the class, cell strong8 | kiv_tuned | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.161 | 0.007 | 0.161 |
| inside the class, cell strong8 | rkhs | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.007 | 0.037 | 0.007 | 0.037 |

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0.510 | 0.510 | 0.474 | 0.474 | 0.931 | 0.931 | 0.493 | 0.493 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, n = 2,000, three cells | penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, n = 2,000, three cells | kernel IV | 1 | 0.624 | 0.624 | 0.654 | 0.654 | 0.939 | 0.939 | 0.443 | 0.443 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, n = 2,000, three cells | kiv_tuned | 1 | 0.506 | 0.506 | 0.483 | 0.483 | 0.926 | 0.926 | 0.444 | 0.444 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, n = 2,000, three cells | rkhs | 1 | 0.499 | 0.499 | 0.496 | 0.496 | 0.932 | 0.932 | 0.458 | 0.458 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, n = 2,000, three cells | cross-validated sieve | 1 | 0.280 | 0.280 | 0.209 | 0.209 | 1.761 | 1.761 | 0.279 | 0.279 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, n = 2,000, three cells | penalized sieve | 1 | 0.471 | 0.471 | 0.498 | 0.498 | 2.978 | 2.978 | 0.455 | 0.455 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, n = 2,000, three cells | kernel IV | 1 | 0.752 | 0.752 | 0.787 | 0.787 | 2.258 | 2.258 | 0.589 | 0.589 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, n = 2,000, three cells | control-function spline (assumes the condition) | 1 | 0.070 | 0.070 | 0.172 | 0.172 | 0.236 | 0.236 | 0.032 | 0.032 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, n = 2,000, three cells | kiv_tuned | 1 | 0.380 | 0.380 | 0.501 | 0.501 | 0.825 | 0.825 | 0.173 | 0.173 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, n = 2,000, three cells | rkhs | 1 | 0.064 | 0.064 | 0.152 | 0.152 | 0.102 | 0.102 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) | – | – |
| outside the class, cell strong | cross-validated sieve | 1 | 0.510 | 0.510 | 0.474 | 0.474 | 0.931 | 0.931 | 0.493 | 0.493 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | penalized sieve | 1 | 0.430 | 0.430 | 0.447 | 0.447 | 0.918 | 0.918 | 0.336 | 0.336 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | kernel IV | 1 | 0.624 | 0.624 | 0.654 | 0.654 | 0.939 | 0.939 | 0.443 | 0.443 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | control-function spline (assumes the condition) | 1 | 0.372 | 0.372 | 0.351 | 0.351 | 0.917 | 0.917 | 0.266 | 0.266 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | kiv_tuned | 1 | 0.506 | 0.506 | 0.483 | 0.483 | 0.926 | 0.926 | 0.444 | 0.444 | 0/1 (0%) | 0/1 (0%) | – | – |
| outside the class, cell strong | rkhs | 1 | 0.499 | 0.499 | 0.496 | 0.496 | 0.932 | 0.932 | 0.458 | 0.458 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | cross-validated sieve | 1 | 0.280 | 0.280 | 0.209 | 0.209 | 1.761 | 1.761 | 0.279 | 0.279 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | penalized sieve | 1 | 0.471 | 0.471 | 0.498 | 0.498 | 2.978 | 2.978 | 0.455 | 0.455 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | kernel IV | 1 | 0.752 | 0.752 | 0.787 | 0.787 | 2.258 | 2.258 | 0.589 | 0.589 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | control-function spline (assumes the condition) | 1 | 0.070 | 0.070 | 0.172 | 0.172 | 0.236 | 0.236 | 0.032 | 0.032 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong | kiv_tuned | 1 | 0.380 | 0.380 | 0.501 | 0.501 | 0.825 | 0.825 | 0.173 | 0.173 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong | rkhs | 1 | 0.064 | 0.064 | 0.152 | 0.152 | 0.102 | 0.102 | 0.026 | 0.026 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | cross-validated sieve | 1 | 0.115 | 0.115 | 0.135 | 0.135 | 0.199 | 0.199 | 0.046 | 0.046 | 0/1 (0%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | penalized sieve | 1 | 0.274 | 0.274 | 0.296 | 0.296 | 0.945 | 0.945 | 0.163 | 0.163 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong8 | kernel IV | 1 | 0.513 | 0.513 | 0.554 | 0.554 | 1.517 | 1.517 | 0.337 | 0.337 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong8 | control-function spline (assumes the condition) | 1 | 0.057 | 0.057 | 0.067 | 0.067 | 0.180 | 0.180 | 0.028 | 0.028 | 1/1 (100%) | 1/1 (100%) | – | – |
| inside the class, cell strong8 | kiv_tuned | 1 | 0.387 | 0.387 | 0.414 | 0.414 | 0.457 | 0.457 | 0.161 | 0.161 | 0/1 (0%) | 0/1 (0%) | – | – |
| inside the class, cell strong8 | rkhs | 1 | 0.046 | 0.046 | 0.054 | 0.054 | 0.142 | 0.142 | 0.037 | 0.037 | 1/1 (100%) | 1/1 (100%) | – | – |

## 6. Units

Cell strong. The same sample searched and scored with x and y multiplied by 100 (u100) and with x divided by its median and y standardized (unorm); the selected formula is carried back to the original units before its error is computed. c1 is the single search in the original units; c2 is a second search in the original units, so the row of c2 shows what a repetition of the search alone changes.

| Runs | Estimator | N | Median, in the sample | 90th pct | Median, on a fresh sample | 90th pct | Median, derivative | 90th pct | Median, central 80% of x | 90th pct | Within 0.1 | Within 0.2 | Median nodes | constants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c1: one search + templates | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | c2 | 1 | 0.575 | 0.575 | 0.545 | 0.545 | 0.937 | 0.937 | 0.540 | 0.540 | 0/1 (0%) | 0/1 (0%) | 5 | 2 |
| outside the class | u100: x and y times 100 | 1 | 0.598 | 0.598 | 0.594 | 0.594 | 0.933 | 0.933 | 0.537 | 0.537 | 0/1 (0%) | 0/1 (0%) | 3 | 1 |
| outside the class | unorm: x / median, y standardized | 1 | 0.620 | 0.620 | 0.590 | 0.590 | 0.995 | 0.995 | 0.603 | 0.603 | 0/1 (0%) | 0/1 (0%) | 11 | 2 |
| inside the class | c1: one search + templates | 1 | 0.021 | 0.021 | 0.018 | 0.018 | 0.031 | 0.031 | 0.017 | 0.017 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | c2 | 1 | 0.034 | 0.034 | 0.025 | 0.025 | 0.051 | 0.051 | 0.019 | 0.019 | 1/1 (100%) | 1/1 (100%) | 9 | 2 |
| inside the class | u100: x and y times 100 | 1 | 0.146 | 0.146 | 0.101 | 0.101 | 0.176 | 0.176 | 0.119 | 0.119 | 0/1 (0%) | 1/1 (100%) | 16 | 4 |
| inside the class | unorm: x / median, y standardized | 1 | 0.042 | 0.042 | 0.048 | 0.048 | 0.111 | 0.111 | 0.031 | 0.031 | 1/1 (100%) | 1/1 (100%) | 7 | 3 |

| Runs | Variant | N | c1 closer | Sign test over runs, p | Variant closer | Equal | Laws with c1 closer in a majority of runs | Median: c1 | variant | 90th percentile: c1 | variant |
|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c2 | 1 | 0/1 (0%) | nan | 0/1 (0%) | 1 | 0 of 1 | 0.575 | 0.575 | 0.575 | 0.575 |
| outside the class | u100: x and y times 100 | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.598 | 0.575 | 0.598 |
| outside the class | unorm: x / median, y standardized | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.575 | 0.620 | 0.575 | 0.620 |
| inside the class | c2 | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.034 | 0.021 | 0.034 |
| inside the class | u100: x and y times 100 | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.146 | 0.021 | 0.146 |
| inside the class | unorm: x / median, y standardized | 1 | 1/1 (100%) | 1 | 0/1 (0%) | 0 | 1 of 1 | 0.021 | 0.042 | 0.021 | 0.042 |

| Runs | Variant | N | Report concordant: c1 | variant | Same report verdict | Amended positive: c1 | variant | Same amended verdict | Amended positive within 0.2: c1 | variant | A constant at the bound: c1 | variant | Variant not finite on the sample |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| outside the class | c2 | 1 | 0 | 0 | 1/1 (100%) | 0 | 0 | 1/1 (100%) | – | – | 0/1 (0%) | 0/1 (0%) | 0 |
| outside the class | u100 | 1 | 0 | 0 | 1/1 (100%) | 0 | 0 | 1/1 (100%) | – | – | 0/1 (0%) | 0/1 (0%) | 0 |
| outside the class | unorm | 1 | 0 | 0 | 1/1 (100%) | 0 | 0 | 1/1 (100%) | – | – | 0/1 (0%) | 0/1 (0%) | 0 |
| inside the class | c2 | 1 | 1 | 1 | 1/1 (100%) | 1 | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0 |
| inside the class | u100 | 1 | 1 | 0 | 0/1 (0%) | 1 | 0 | 0/1 (0%) | 1/1 (100%) | – | 0/1 (0%) | 1/1 (100%) | 0 |
| inside the class | unorm | 1 | 1 | 1 | 1/1 (100%) | 1 | 1 | 1/1 (100%) | 1/1 (100%) | 1/1 (100%) | 0/1 (0%) | 0/1 (0%) | 0 |

## 7. Jacobian diagnostics and domain flags

Terciles of the smallest singular value of the standardized moment Jacobian of the selected formula (`jacobian_diagnostics`), within each group of runs; formulas without constants or with a Jacobian that is not finite are counted apart.

| Runs | Set | Diagnostic | Tercile | N | Range | Median error | Within 0.2 | Amended positive | of which within 0.2 |
|---|---|---|---|---|---|---|---|---|---|
| outside the class | p3 | columns scaled | highest | 1 | 0.336 to 0.336 | 0.575 | 0/1 (0%) | 0 | – |
| outside the class | p3 | unscaled | highest | 1 | 0.554 to 0.554 | 0.575 | 0/1 (0%) | 0 | – |
| outside the class | p3 | condition number, columns scaled | highest | 1 | 4.08 to 4.08 | 0.575 | 0/1 (0%) | 0 | – |
| outside the class | c1 | columns scaled | highest | 1 | 0.336 to 0.336 | 0.575 | 0/1 (0%) | 0 | – |
| outside the class | c1 | unscaled | highest | 1 | 0.554 to 0.554 | 0.575 | 0/1 (0%) | 0 | – |
| outside the class | c1 | condition number, columns scaled | highest | 1 | 4.08 to 4.08 | 0.575 | 0/1 (0%) | 0 | – |
| inside the class | p3 | columns scaled | middle | 1 | 0.188 to 0.188 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | p3 | columns scaled | highest | 1 | 0.271 to 0.271 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | p3 | unscaled | middle | 1 | 0.101 to 0.101 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | p3 | unscaled | highest | 1 | 0.107 to 0.107 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | p3 | condition number, columns scaled | middle | 1 | 5.12 to 5.12 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | p3 | condition number, columns scaled | highest | 1 | 7.45 to 7.45 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | columns scaled | middle | 1 | 0.188 to 0.188 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | columns scaled | highest | 1 | 0.271 to 0.271 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | unscaled | middle | 1 | 0.101 to 0.101 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | unscaled | highest | 1 | 0.107 to 0.107 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | condition number, columns scaled | middle | 1 | 5.12 to 5.12 | 0.021 | 1/1 (100%) | 1 | 1/1 (100%) |
| inside the class | c1 | condition number, columns scaled | highest | 1 | 7.45 to 7.45 | 0.017 | 1/1 (100%) | 1 | 1/1 (100%) |

Domain flags of the selected or picked formula between the sample minimum and maximum of x (`domain_flags`):

| Estimator | N | Not finite somewhere on the grid | Denominator changes sign on the grid | Either, among amended positive verdicts | Not finite on the sample |
|---|---|---|---|---|---|
| p3: three searches + templates (final) | 3 | 0/3 (0%) | 0/3 (0%) | 0/2 (0%) | 0 |
| c1: one search + templates | 3 | 0/3 (0%) | 0/3 (0%) | 0/2 (0%) | 0 |
| b: templates alone | 3 | 0/3 (0%) | 0/3 (0%) | – | 0 |
| s1only: one search, no templates | 3 | 0/3 (0%) | 0/3 (0%) | 0/2 (0%) | 0 |
| s3only: three searches, no templates | 3 | 0/3 (0%) | 0/3 (0%) | 0/2 (0%) | 0 |
| m: moment-loss search + templates | 2 | 0/2 (0%) | 0/2 (0%) | 0/1 (0%) | 0 |
| e: distilled sieve + templates | 2 | 0/2 (0%) | 0/2 (0%) | 0/1 (0%) | 0 |
| f: distilled CF spline + templates | 2 | 0/2 (0%) | 0/2 (0%) | 0/1 (0%) | 0 |
| a: six fronts + templates | 2 | 0/2 (0%) | 0/2 (0%) | 0/1 (0%) | 0 |
| o: p3 + the true form | 2 | 0/2 (0%) | 0/2 (0%) | 0/2 (0%) | 0 |
| ds: PySR's pick, distilled sieve | 2 | 0/2 (0%) | 0/2 (0%) | – | 0 |
| dc: PySR's pick, distilled CF spline | 2 | 0/2 (0%) | 0/2 (0%) | – | 0 |
| sr: PySR's pick, squared error | 3 | 0/3 (0%) | 0/3 (0%) | – | 0 |
| u100: x and y times 100 | 2 | 0/2 (0%) | 0/2 (0%) | – | 0 |
| unorm: x / median, y standardized | 2 | 0/2 (0%) | 0/2 (0%) | 0/1 (0%) | 0 |

## 8. Failures and wall times

| Failure | Count | Out of |
|---|---|---|
| Search `plain` failed (records with an error; a failed squared-error search is repeated) | 0 | 9 searches |
| Search `onestep` failed (records with an error; a failed squared-error search is repeated) | 0 | 2 searches |
| Search `distill` failed (records with an error; a failed squared-error search is repeated) | 0 | 2 searches |
| Search `cf` failed (records with an error; a failed squared-error search is repeated) | 0 | 2 searches |
| Search `u100` failed (records with an error; a failed squared-error search is repeated) | 0 | 2 searches |
| Search `unorm` failed (records with an error; a failed squared-error search is repeated) | 0 | 2 searches |
| Sample whose scoring raised | 0 | 3 scoring records |
| Candidate set that raised | 0 | 35 sets |
| Refit without a finite J | 2 | 248 refits |
| Two-step fit inside the report without a finite J | 2 | 259 fits |
| S statistic not finite | 4 | 514 S statistics (guarded and unguarded) |
| Pilot weight rank deficient | 0 | 3 samples |
| Samples with a search m, e, f, u100 or unorm missing | 0 | 3 samples |
| Sample whose analysis raised | 0 | 3 analysis records |
| Baseline that raised | 0 | 3 samples |
| Formula that could not be evaluated | 0 | 3 samples |
| Whole-set verdict that raised | 0 | 3 samples |
| Check not computable (deviation infinite) | 0 | 35 sets |

Wall times in seconds, per sample. The time of a candidate set is that of the set scored alone (the time saved by reusing refits and S statistics across sets is added back). The machine ran other jobs.

| Stage | n | N | Median | 90th percentile |
|---|---|---|---|---|
| search s1 (plain) | 2000 | 2 | 429.5 | 429.5 |
| search s2 (plain) | 2000 | 2 | 440.0 | 455.1 |
| search s3 (plain) | 2000 | 2 | 433.2 | 436.1 |
| search m (onestep) | 2000 | 2 | 492.5 | 558.1 |
| search e (distill) | 2000 | 2 | 78.9 | 82.7 |
| search f (cf) | 2000 | 2 | 70.7 | 76.5 |
| search u100 (u100) | 2000 | 2 | 79.0 | 85.6 |
| search unorm (unorm) | 2000 | 2 | 72.1 | 82.2 |
| c1: refit and selection | 2000 | 2 | 26.1 | 36.7 |
| c1: report | 2000 | 2 | 7.3 | 7.5 |
| c1: report, unguarded | 2000 | 2 | 7.4 | 8.1 |
| c1: check | 2000 | 2 | 0.0 | 0.0 |
| p3: refit and selection | 2000 | 2 | 42.6 | 61.2 |
| p3: report | 2000 | 2 | 12.3 | 13.1 |
| p3: report, unguarded | 2000 | 2 | 12.2 | 12.5 |
| p3: check | 2000 | 2 | 0.0 | 0.0 |
| b: refit and selection | 2000 | 2 | 13.2 | 16.8 |
| b: report | 2000 | 2 | 4.1 | 4.2 |
| b: report, unguarded | 2000 | 2 | 5.8 | 8.0 |
| b: check | 2000 | 2 | 0.0 | 0.0 |
| a: refit and selection | 2000 | 2 | 85.7 | 114.2 |
| a: report | 2000 | 2 | 27.4 | 32.9 |
| a: report, unguarded | 2000 | 2 | 27.9 | 33.2 |
| a: check | 2000 | 2 | 0.0 | 0.0 |
| u100: refit and selection | 2000 | 2 | 35.8 | 49.4 |
| u100: report | 2000 | 2 | 7.4 | 7.8 |
| u100: report, unguarded | 2000 | 2 | 7.4 | 7.5 |
| u100: check | 2000 | 2 | 0.0 | 0.0 |
| scoring of all sets of a sample, as run | 2000 | 2 | 280.9 | 340.0 |
| search s1 (plain) | 8000 | 1 | 473.2 | 473.2 |
| search s2 (plain) | 8000 | 1 | 468.1 | 468.1 |
| search s3 (plain) | 8000 | 1 | 485.5 | 485.5 |
| c1: refit and selection | 8000 | 1 | 20.0 | 20.0 |
| c1: report | 8000 | 1 | 32.6 | 32.6 |
| c1: report, unguarded | 8000 | 1 | 34.9 | 34.9 |
| c1: check | 8000 | 1 | 0.1 | 0.1 |
| p3: refit and selection | 8000 | 1 | 30.6 | 30.6 |
| p3: report | 8000 | 1 | 50.8 | 50.8 |
| p3: report, unguarded | 8000 | 1 | 52.2 | 52.2 |
| p3: check | 8000 | 1 | 0.0 | 0.0 |
| b: refit and selection | 8000 | 1 | 11.3 | 11.3 |
| b: report | 8000 | 1 | 16.6 | 16.6 |
| b: report, unguarded | 8000 | 1 | 37.4 | 37.4 |
| b: check | 8000 | 1 | 0.1 | 0.1 |
| scoring of all sets of a sample, as run | 8000 | 1 | 342.4 | 342.4 |
| analysis: sieve | 2000 | 2 | 0.2 | 0.3 |
| analysis: pen | 2000 | 2 | 0.3 | 0.3 |
| analysis: kiv | 2000 | 2 | 12.3 | 13.8 |
| analysis: cf | 2000 | 2 | 0.0 | 0.0 |
| analysis: kiv_tuned | 2000 | 2 | 1.3 | 1.5 |
| analysis: rkhs | 2000 | 2 | 1.1 | 1.3 |
| analysis: fullset_p3 | 2000 | 1 | 35.7 | 35.7 |
| analysis: fullset_c1 | 2000 | 1 | 12.2 | 12.2 |
| analysis of a sample, as run | 2000 | 2 | 41.9 | 67.9 |
| analysis: sieve | 8000 | 1 | 0.5 | 0.5 |
| analysis: pen | 8000 | 1 | 0.6 | 0.6 |
| analysis: kiv | 8000 | 1 | 485.1 | 485.1 |
| analysis: cf | 8000 | 1 | 0.0 | 0.0 |
| analysis: kiv_tuned | 8000 | 1 | 2.8 | 2.8 |
| analysis: rkhs | 8000 | 1 | 2.4 | 2.4 |
| analysis: fullset_p3 | 8000 | 1 | 112.6 | 112.6 |
| analysis: fullset_c1 | 8000 | 1 | 60.2 | 60.2 |
| analysis of a sample, as run | 8000 | 1 | 665.8 | 665.8 |

## 9. The laws and the first stage

| Name | Class | Family | Formula | sd over the reference regressor of D1 |
|---|---|---|---|---|
| p18_wave_025 | out | wave | `0.992*log(x0) + -0.251*sin(0.8*log(x0) + 2.924) + -0.050*sin(1.6*log(x0) + 1.287) + 0.085*sin(2.4*log(x0) + 2.316)` | 1.550 |
| p18_wave_050 | out | wave | `1.381*log(x0) + -1.646*sin(0.8*log(x0) + 3.046) + 0.021*sin(1.6*log(x0) + 5.652) + -0.345*sin(2.4*log(x0) + 5.581)` | 2.990 |
| p18_wave_100 | out | wave | `1.460*log(x0) + -0.881*sin(0.8*log(x0) + 0.856) + -0.410*sin(1.6*log(x0) + 4.199) + 0.140*sin(2.4*log(x0) + 6.191)` | 1.788 |
| p18_wave_150 | out | wave | `0.890*log(x0) + 0.483*sin(0.8*log(x0) + 0.404) + -0.207*sin(1.6*log(x0) + 4.708) + -0.279*sin(2.4*log(x0) + 0.120)` | 1.549 |
| p18_step_1 | out | step | `1.062*log(x0) + -0.780*atan(3.874*(log(x0) - -0.810)) + -1.103*atan(4.599*(log(x0) - -0.988))` | 1.116 |
| p18_step_2 | out | step | `0.874*log(x0) + 1.083*atan(4.222*(log(x0) - 1.378)) + -1.035*atan(3.233*(log(x0) - -0.141))` | 1.318 |
| p18_step_3 | out | step | `1.108*log(x0) + 1.163*atan(3.512*(log(x0) - -1.041)) + -0.970*atan(3.173*(log(x0) - -1.309))` | 1.858 |
| p18_step_4 | out | step | `0.465*log(x0) + -0.855*atan(4.157*(log(x0) - 0.620)) + -0.603*atan(1.623*(log(x0) - -0.378))` | 0.928 |
| p18_level_1 | out | level | `0.348*sqrt(x0) + -1.458*atan(2.743*(x0 - 2.685))` | 1.385 |
| p18_level_2 | out | level | `0.391*sqrt(x0) + -0.981*atan(1.729*(x0 - 1.277))` | 0.726 |
| p18_level_3 | out | level | `0.913*sqrt(x0) + -1.161*atan(2.764*(x0 - 1.236))` | 0.848 |
| p18_level_4 | out | level | `0.837*sqrt(x0) + -0.834*atan(1.527*(x0 - 0.939))` | 0.517 |
| p18_bump_1 | out | bump | `1.278*log(x0) + 1.470*cos(1.336*log(x0) + 0.468)/(1 + (log(x0) - -0.968)**2)` | 1.781 |
| p18_bump_2 | out | bump | `1.004*log(x0) + -0.706*cos(2.225*log(x0) + 4.312)/(1 + (log(x0) - -0.941)**2)` | 1.425 |
| p18_bump_3 | out | bump | `0.811*log(x0) + -1.381*cos(3.443*log(x0) + 4.831)/(1 + (log(x0) - 0.147)**2)` | 1.266 |
| p18_bump_4 | out | bump | `1.111*log(x0) + -1.106*cos(3.802*log(x0) + 2.342)/(1 + (log(x0) - 0.096)**2)` | 1.653 |
| p18_xwave_1 | out | xwave | `0.434*sqrt(x0) + 0.585*sin(1.057*x0 + 2.621)` | 0.532 |
| p18_xwave_2 | out | xwave | `0.869*sqrt(x0) + 0.699*sin(1.628*x0 + 0.173)` | 0.823 |
| p18_xwave_3 | out | xwave | `0.548*sqrt(x0) + -0.595*sin(1.740*x0 + 4.829)` | 0.587 |
| p18_xwave_4 | out | xwave | `0.508*sqrt(x0) + -0.503*sin(1.217*x0 + 5.252)` | 0.528 |
| p18_g01 | in | random | `x0**0.4 - x0 + 2.2` | 5.330 |
| p18_g02 | in | random | `exp((x0 - 2.6)/(x0 + 1.7))` | 0.527 |
| p18_g03 | in | random | `2.5 + 1.06471073699243/x0**x0` | 0.622 |
| p18_g04 | in | random | `log((x0 + 1.7)**(-2.9))` | 1.815 |
| p18_g05 | in | random | `(x0 + 0.693147180559945)**(0.434782608695652/x0**1.2)` | 0.309 |
| p18_g06 | in | random | `1.49182469764127/(x0*(2.6**x0 + 2.22554092849247))` | 3.005 |
| p18_g07 | in | random | `-1.4*(x0 + 2.2)**(1.1 - x0)` | 1.229 |
| p18_g08 | in | random | `0.8**x0*(1.9 - x0) - 1.4` | 0.936 |
| log | in | textbook | `2.0*log(x0) + 1.0` | – |
| power | in | textbook | `2.0*x0**0.7` | – |
| kink | in | textbook | `1.0*x0 - 0.8*Max(0, x0 - 1.5)` | – |
| saturation | in | textbook | `3.0*x0/(x0 + 1.0)` | – |

| Cell | N | Median first-stage F |
|---|---|---|
| cell strong | 2 | 172 |
| cell strong8 | 1 | 408 |
